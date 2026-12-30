//! Rigid STEP assembly occurrences with explicitly located B-rep parts.
use super::*;
use crate::fxhash::FxSet;
use std::{hash::Hasher, rc::Rc};

/// Time for each part; an assembly may take as long as its parts need together.
pub(super) const PART_MS: u64 = 10_000;

/// A solid as the file writes it, whatever ids and names it uses there: two solids with the same text
/// here are the same solid. Many systems write a screw anew for each place it is used in.
/// With it all the entities it is made of, itself first.
fn written(file: &File, root: u32, units: [f64; 2]) -> (Vec<u8>, Vec<u32>) {
    let mut out: Vec<u8> = units.iter().flat_map(|u| u.to_bits().to_le_bytes()).collect();
    let mut order = FxMap::from_iter([(root, 0u32)]);
    let mut next = vec![root];
    let mut at = 0;
    while let Some(&id) = next.get(at) {
        at += 1;
        file.pieces(id, |p| match p {
            step::Piece::Text(t) => out.extend_from_slice(t),
            step::Piece::Ref(r) => {
                let new = order.len() as u32;
                out.push(b'#');
                out.extend(order.entry(r).or_insert_with(|| { next.push(r); new }).to_le_bytes());
            }
        });
    }
    (out, next)
}

fn rotate(frame: Ax, v: P3) -> P3 {
    add(
        mul(frame.x, v[0]),
        add(mul(frame.y, v[1]), mul(frame.z, v[2])),
    )
}

fn compose(parent: Ax, local: Ax) -> Ax {
    Ax {
        o: add(parent.o, rotate(parent, local.o)),
        x: rotate(parent, local.x),
        y: rotate(parent, local.y),
        z: rotate(parent, local.z),
    }
}

// Express the target axes and displacement in the source coordinates.
fn relative(a: Ax, b: Ax) -> Ax {
    let dir = |v| [dot(v, a.x), dot(v, a.y), dot(v, a.z)];
    Ax {
        o: a.local(b.o),
        x: dir(b.x),
        y: dir(b.y),
        z: dir(b.z),
    }
}

const BREP: &str = "ADVANCED_BREP_SHAPE_REPRESENTATION";
const SHEETS: &str = "MANIFOLD_SURFACE_SHAPE_REPRESENTATION";

fn lists(rep: &Ent, axis: &Val) -> R<bool> {
    let items = rep
        .args()
        .get(1)
        .and_then(Val::list)
        .ok_or("STEP: missing representation items")?;
    Ok(axis.r().is_some() && items.iter().any(|v| v.r() == axis.r()))
}

fn frame(im: &Imp, rep: &Ent, axis: &Val) -> R<Ax> {
    if !lists(rep, axis)? {
        return Err("STEP: placement outside its representation".into());
    }
    placement(im, rep, axis)
}

// Convert the origin in the frame's own units before composing rigid motions.
// Directions are dimensionless and the prototype is already in millimetres.
fn placement(im: &Imp, rep: &Ent, axis: &Val) -> R<Ax> {
    let (len_scale, angle_scale) = units::representation_units(im.f, rep)?;
    let im = Imp::new(im.f, len_scale, angle_scale, im.tol);
    let a = args(im.ent(axis)?, "AXIS2_PLACEMENT_3D")?;
    let [_, o, z, x] = a else {
        return Err("STEP: incomplete placement".into());
    };
    let o = im.point(o)?;
    let z = if matches!(z, Val::Null) {
        [0., 0., 1.]
    } else {
        im.dir(z)?
    };
    // Omitted reference directions on coordinate planes follow the STEP
    // reader's signed frame convention. A tilted frame needs an explicit X.
    let x = if matches!(x, Val::Null) {
        match z {
            [0., 0., sign] => [sign, 0., 0.],
            [sign, 0., 0.] | [0., sign, 0.] => [0., 0., sign],
            _ => return Err("STEP: tilted placement needs reference direction".into()),
        }
    } else {
        im.dir(x)?
    };
    if len(cross(z, x)) <= 1e-12 {
        return Err("STEP: parallel placement axes".into());
    }
    Ok(Ax::new(o, z, Some(x)))
}

// Unlike two axis placements, a Cartesian mapping target already
// describes the full motion. Its origin is in the receiving context.
fn cartesian(im: &Imp, parent: &Ent, operator: &Ent) -> R<Ax> {
    let [_, _, _, x, y, origin, scale, z] = operator.args() else {
        return Err("STEP: incomplete Cartesian operator".into());
    };
    if !matches!(scale, Val::Null) && scale.num() != Some(1.) {
        return Err("STEP: non-unit Cartesian scale".into());
    }
    let (length, angle) = units::representation_units(im.f, parent)?;
    let reader = Imp::new(im.f, length, angle, im.tol);
    let o = reader.point(origin)?;
    if matches!((x, y, z), (Val::Null, Val::Null, Val::Null)) {
        return Ok(Ax::new(o, [0., 0., 1.], Some([1., 0., 0.])));
    }
    let x = reader.dir(x)?;
    // Two perpendicular directions determine the remaining axis of a
    // proper rotation. Check the supplied pair before normalising it.
    let complete = |a, b| {
        if dot(a, b).abs() > 1e-12 {
            return Err("STEP: non-orthogonal Cartesian axes");
        }
        Ok(unit(cross(a, b)))
    };
    let (y, z) = match (y, z) {
        (Val::Null, z) => {
            let z = reader.dir(z)?;
            (complete(z, x)?, z)
        }
        (y, Val::Null) => {
            let y = reader.dir(y)?;
            (y, complete(x, y)?)
        }
        _ => (reader.dir(y)?, reader.dir(z)?),
    };
    let frame = Ax::new(o, z, Some(x));
    if dist(frame.x, x) > 1e-12 || dist(frame.y, y) > 1e-12 {
        return Err("STEP: expected right-handed orthogonal Cartesian axes".into());
    }
    Ok(frame)
}

pub(super) fn place(
    im: &Imp,
    shells: &[Vec<(u32, bool)>],
    groups: &[std::ops::Range<usize>],
    mut sources: Option<&mut Vec<u32>>,
    hand: &mut shares::Hand,
) -> R<GBrep> {
    let mut parts = FxMap::default();
    let mut usages = FxMap::default();
    let mut relations = FxMap::default();
    let mut links = Vec::new();
    let mut shapes = Vec::new();
    let mut maps = FxSet::default();
    let mut styled = FxSet::default();
    let mut parents = Vec::new();
    let mut definitions = Vec::new();
    // Numeric order is the order used to gather shells in the reader.
    for (id, e) in im.f.numbered() {
        if e.has("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") {
            relations.insert(id, ());
        }
        // A drawing view shows a part again, for its colours and notes, and places nothing.
        if e.has("DRAUGHTING_MODEL") {
            let items = e.part("REPRESENTATION").unwrap_or(e.args()).get(1).and_then(Val::list);
            styled.extend(items.unwrap_or(&[]).iter().filter_map(Val::r));
        }
        match e.name() {
            "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS" => {
                parts.insert(id, parts.len());
            }
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE" => {
                usages.insert(id, ());
            }
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" => links.push(e),
            "SHAPE_REPRESENTATION_RELATIONSHIP" => shapes.push(e),
            "MAPPED_ITEM" => {
                maps.insert(id);
            }
            "STYLED_ITEM" => styled.extend(e.args().get(2).and_then(Val::r)),
            "SHAPE_REPRESENTATION" => parents.push((id, e)),
            "SHAPE_DEFINITION_REPRESENTATION" => definitions.push(e.args()),
            _ => {}
        }
    }
    let mut children: FxMap<u32, Vec<(u32, Ax)>> = FxMap::default();
    let mut placed = FxSet::default();
    for link in links {
        crate::budget::check("STEP assembly")?;
        let [rel, shape] = link.args() else {
            return Err("STEP: incomplete assembly link".into());
        };
        let usage = args(im.ent(shape)?, "PRODUCT_DEFINITION_SHAPE")?
            .get(2)
            .and_then(Val::r)
            .ok_or("STEP: missing usage")?;
        usages
            .remove(&usage)
            .ok_or("STEP: unknown or repeated assembly usage")?;
        relations
            .remove(&rel.r().ok_or("STEP: missing relationship")?)
            .ok_or("STEP: unlinked or repeated transformation")?;
        let rel = im.ent(rel)?;
        let [_, _, source, target] = args(rel, "REPRESENTATION_RELATIONSHIP")? else {
            return Err("STEP: incomplete relationship".into());
        };
        let [transform] = args(rel, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")? else {
            return Err("STEP: missing transform".into());
        };
        let [_, _, from, to] = args(im.ent(transform)?, "ITEM_DEFINED_TRANSFORMATION")? else {
            return Err("STEP: incomplete transform".into());
        };
        let parent = im.ent(target)?;
        let target_id = target.r().ok_or("STEP: missing parent representation")?;
        if parent.name() != "SHAPE_REPRESENTATION" {
            return Err("STEP: unsupported assembly parent".into());
        }
        let child = im.ent(source)?;
        let source_id = source.r().ok_or("STEP: missing part representation")?;
        // HOOPS Exchange writes the two placements the other way round. Only the representations
        // that list them tell: the file's order holds wherever it can.
        let (from, to) = if !(lists(child, from)? && lists(parent, to)?) && lists(child, to)? && lists(parent, from)? {
            (to, from)
        } else {
            (from, to)
        };
        let local = relative(frame(im, child, from)?, frame(im, parent, to)?);
        children
            .entry(target_id)
            .or_default()
            .push((source_id, local));
        placed.insert(source_id);
    }
    if !usages.is_empty() || !relations.is_empty() {
        return Err("STEP: unlinked assembly component".into());
    }
    // Many exporters give a product a plain representation holding only its axes and relate the
    // B-rep to it, without a motion. A B-rep that an occurrence places directly keeps that place.
    let mut related = FxSet::default();
    for shape in shapes {
        let [_, _, a, b] = shape.args() else {
            return Err("STEP: incomplete shape relationship".into());
        };
        let (Some(first), Some(second)) = (a.r(), b.r()) else {
            return Err("STEP: missing related representation".into());
        };
        let (holder, brep) = match (im.ent(a)?.name(), im.ent(b)?.name()) {
            ("SHAPE_REPRESENTATION", BREP | SHEETS) => (first, second),
            (BREP | SHEETS, "SHAPE_REPRESENTATION") => (second, first),
            _ => continue,
        };
        if !placed.contains(&brep) && related.insert((holder, brep)) {
            let identity = Ax::new([0.; 3], [0., 0., 1.], Some([1., 0., 0.]));
            children.entry(holder).or_default().push((brep, identity));
        }
    }
    placed.extend(related.into_iter().map(|(_, brep)| brep));
    // A mapped item's target is referenced directly and need not be
    // listed separately among the parent representation's items.
    let mut used = FxSet::default();
    for (parent_id, parent) in parents {
        let Some(items) = parent.args().get(1).and_then(Val::list) else {
            continue;
        };
        for item in items {
            let Some(id) = item.r().filter(|id| maps.contains(id)) else {
                continue;
            };
            used.insert(id);
            let [_, map, target] = im.ent(item)?.args() else {
                return Err("STEP: incomplete mapped item".into());
            };
            let [origin, source] = args(im.ent(map)?, "REPRESENTATION_MAP")? else {
                return Err("STEP: incomplete representation map".into());
            };
            let child = im.ent(source)?;
            let source_id = source.r().ok_or("STEP: missing mapped source")?;
            let source_frame = frame(im, child, origin)?;
            let target_item = im.ent(target)?;
            let local = match target_item.name() {
                "CARTESIAN_TRANSFORMATION_OPERATOR_3D" => cartesian(im, parent, target_item)?,
                _ => relative(source_frame, placement(im, parent, target)?),
            };
            children
                .entry(parent_id)
                .or_default()
                .push((source_id, local));
            placed.insert(source_id);
        }
        if children.contains_key(&parent_id) {
            for item in items {
                if !matches!(im.ent(item)?.name(), "AXIS2_PLACEMENT_3D" | "MAPPED_ITEM") {
                    return Err("STEP: unsupported assembly root item".into());
                }
            }
        }
    }
    // An item that no representation lists and that only carries a colour (Autodesk writes one for
    // the whole assembly) places nothing.
    if maps.iter().any(|id| !used.contains(id) && !styled.contains(id)) {
        return Err("STEP: unplaced mapped item".into());
    }
    let mut roots: Vec<_> = children
        .keys()
        .copied()
        .filter(|id| !placed.contains(id))
        .collect();
    if roots.is_empty() {
        return Err("STEP: missing assembly root".into());
    }
    // A file can contain independent products alongside an assembly. Follow only
    // explicit product definitions, never orphaned geometry or usage styles.
    let mut independent = FxSet::default();
    let mut ordered = Vec::new();
    let mut declared = FxSet::default();
    for definition in definitions {
        let [shape, rep] = definition else { continue };
        let Some(id) = rep.r() else { continue };
        if placed.contains(&id) {
            continue;
        }
        let Some(def) = shape
            .r()
            .and_then(|s| im.f.get(s))
            .and_then(|s| s.part("PRODUCT_DEFINITION_SHAPE"))
            .and_then(|a| a.get(2))
            .and_then(Val::r)
            .and_then(|d| im.f.get(d))
        else {
            continue;
        };
        if !def.has("PRODUCT_DEFINITION") {
            continue;
        }
        if !children.contains_key(&id) {
            if !im
                .f
                .get(id)
                .is_some_and(|r| r.name() == "ADVANCED_BREP_SHAPE_REPRESENTATION")
            {
                continue;
            }
            independent.insert(id);
        }
        if declared.insert(id) {
            ordered.push(id);
        }
    }
    if !independent.is_empty() || roots.len() > 1 {
        if roots.iter().any(|id| !declared.contains(id)) {
            return Err("STEP: ambiguous assembly roots".into());
        }
        roots = ordered;
    }
    let mut free_parts = FxSet::default();
    let mut out = GBrep::default();
    let mut prototypes: FxMap<u32, Option<Rc<GBrep>>> = FxMap::default();
    // The parts read so far by a hash of their text, each with its units.
    let mut alike: FxMap<u64, Vec<(u32, [f64; 2])>> = FxMap::default();
    let mut last = String::from("STEP: the assembly has no solids");
    let mut expanded = FxSet::default();
    let mut path = FxSet::default();
    let identity = Ax::new([0.; 3], [0., 0., 1.], Some([1., 0., 0.]));
    // Track the active path separately from visited definitions. A shared
    // subassembly can appear on many paths but never twice on the same one.
    let mut stack: Vec<_> = roots
        .into_iter()
        .rev()
        .map(|root| (root, identity, 0usize))
        .collect();
    while let Some((id, world, next)) = stack.pop() {
        crate::budget::check("STEP assembly")?;
        if let Some(edges) = children.get(&id) {
            if next == 0 {
                if !path.insert(id) {
                    return Err("STEP: cyclic assembly".into());
                }
                expanded.insert(id);
            }
            if let Some(&(child, local)) = edges.get(next) {
                stack.push((id, world, next + 1));
                stack.push((child, compose(world, local), 0));
            } else {
                path.remove(&id);
            }
            continue;
        }
        let child = im.f.get(id).ok_or("STEP: missing part definition")?;
        // Some systems list the solids of a part with several in a plain representation, and write
        // a part without a body as one that holds nothing but its axes.
        let brep = child.name() == BREP;
        let items = if matches!(child.name(), "SHAPE_REPRESENTATION" | SHEETS) { child.args() } else { args(child, BREP)? };
        let items = items
            .get(1)
            .and_then(Val::list)
            .ok_or("STEP: missing part items")?;
        let dir = |v| rotate(world, v);
        let pt = |p| add(world.o, dir(p));
        let free = independent.contains(&id);
        let mut count = 0;
        for item in items {
            let id = item.r().ok_or("STEP: missing part reference")?;
            let Some(&index) = parts.get(&id) else {
                match im.ent(item)?.name() {
                    "AXIS2_PLACEMENT_3D" => continue,
                    // An open sheet is no solid; it must not cost the assembly its parts.
                    "SHELL_BASED_SURFACE_MODEL" => {
                        eprintln!("STEP: surface #{id} left out: it is no solid");
                        continue;
                    }
                    _ => return Err("STEP: unsupported assembly item".into()),
                }
            };
            if free_parts.contains(&id) || (free && prototypes.contains_key(&id)) {
                return Err("STEP: ambiguous standalone solid".into());
            }
            if free {
                free_parts.insert(id);
            }
            // Build each definition once. Every occurrence has its own topology,
            // including the face indices of its parameter curves.
            if !prototypes.contains_key(&id) {
                let (length, angle) = units::representation_units(im.f, child)?;
                let part = &shells[groups[index].clone()];
                let local = 0..part.len();
                crate::budget::extend(PART_MS);
                let units = [length, angle];
                let mut told = hand.part(id);
                let same = match told {
                    Some(shares::Part::As(other)) if prototypes.contains_key(&other) => Some(other),
                    Some(shares::Part::Read(_)) => None,
                    _ => {
                        told = None;
                        let (text, made_of) = written(im.f, id, units);
                        let mut hash = crate::fxhash::Fx::default();
                        hash.write(&text);
                        let known = alike.entry(hash.finish()).or_default();
                        let same = known.iter().find(|(other, units)| written(im.f, *other, *units).0 == text).map(|k| k.0);
                        known.push((id, units));
                        hand.asked(id, units, same, made_of);
                        same
                    }
                };
                let read = if let Some(same) = same {
                    let read = prototypes[&same].clone();
                    if read.is_none() {
                        eprintln!("STEP: part #{id} left out, as part #{same}");
                    }
                    read
                } else {
                    let from = std::time::Instant::now();
                    let read = match told {
                        Some(shares::Part::Read(read)) => read,
                        _ if hand.asks() => Ok(GBrep::default()),
                        _ => read_groups(Imp::new(im.f, length, angle, im.tol), part, std::slice::from_ref(&local)),
                    };
                    if std::env::var_os("BZK_DEBUG_PARTS").is_some() {
                        let faces: usize = part.iter().map(Vec::len).sum();
                        eprintln!("part #{id}: {:.0} ms, {faces} faces, read {}", 1e3 * from.elapsed().as_secs_f64(), read.is_ok());
                    }
                    // One part that cannot be read must not cost the assembly all the others.
                    if let Err(e) = &read {
                        eprintln!("STEP: part #{id} left out: {e}");
                        last = e.clone();
                    }
                    crate::budget::extend(PART_MS);
                    read.ok().map(Rc::new)
                };
                prototypes.insert(id, read);
            }
            count += 1;
            let Some(prototype) = &prototypes[&id] else {
                continue;
            };
            crate::gprim::append(
                &mut out,
                prototype,
                Some(&Motion { pt: &pt, dir: &dir }),
            );
            if let Some(ids) = &mut sources {
                ids.push(id);
            }
        }
        if count == 0 && brep {
            return Err("STEP: empty assembly part".into());
        }
    }
    if prototypes.len() != parts.len() || expanded.len() != children.len() {
        return Err("STEP: unplaced assembly component".into());
    }
    if out.solids.is_empty() && !hand.asks() {
        return Err(last);
    }
    Ok(out)
}
