//! One assembly level with rigid, explicitly located B-rep parts.
use super::*;

fn frame(im: &Imp, rep: &Ent, axis: &Val) -> R<Ax> {
    let items = rep
        .args()
        .get(1)
        .and_then(Val::list)
        .ok_or("STEP: missing representation items")?;
    if axis.r().is_none() || !items.iter().any(|v| v.r() == axis.r()) {
        return Err("STEP: placement outside its representation".into());
    }
    let ctx = im.ent(
        rep.args()
            .get(2)
            .ok_or("STEP: missing representation context")?,
    )?;
    if units::context(im.f, ctx)? != (im.len, im.ang) {
        return Err("STEP: mixed placement units".into());
    }
    let a = args(im.ent(axis)?, "AXIS2_PLACEMENT_3D")?;
    let [_, o, z, x] = a else {
        return Err("STEP: incomplete placement".into());
    };
    let (o, z, x) = (im.point(o)?, im.dir(z)?, im.dir(x)?);
    if len(cross(z, x)) <= 1e-12 {
        return Err("STEP: parallel placement axes".into());
    }
    Ok(Ax::new(o, z, Some(x)))
}

pub(super) fn place(im: &Imp, shells: &[Vec<(u32, bool)>]) -> R<GBrep> {
    let mut parts = FxMap::default();
    let mut usages = FxMap::default();
    let mut relations = FxMap::default();
    let mut links = Vec::new();
    // Numeric order is the order used to gather shells in the reader.
    for id in im.f.ids() {
        let e = im.f.get(id).unwrap();
        if e.has("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") {
            relations.insert(id, ());
        }
        match e.name() {
            "MANIFOLD_SOLID_BREP" => {
                parts.insert(id, parts.len());
            }
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE" => {
                usages.insert(id, ());
            }
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" => links.push(e),
            _ => {}
        }
    }
    let mut prototypes = FxMap::default();
    let mut out = GBrep::default();
    let mut root = None;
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
        if parent.name() != "SHAPE_REPRESENTATION"
            || root.replace(target_id).is_some_and(|id| id != target_id)
        {
            return Err("STEP: expected one assembly root".into());
        }
        let child = im.ent(source)?;
        let items = args(child, "ADVANCED_BREP_SHAPE_REPRESENTATION")?
            .get(1)
            .and_then(Val::list)
            .ok_or("STEP: missing part items")?;
        let a = frame(im, child, from)?;
        let b = frame(im, parent, to)?;
        // Express the target frame in the source coordinate system.
        // Transform directions without the displacement of either origin.
        let dir = |v: P3| {
            let w = add(mul(b.x, v[0]), add(mul(b.y, v[1]), mul(b.z, v[2])));
            [dot(w, a.x), dot(w, a.y), dot(w, a.z)]
        };
        let offset = a.local(b.o);
        let pt = |p| add(offset, dir(p));
        let mut count = 0;
        for item in items {
            let id = item.r().ok_or("STEP: missing part reference")?;
            let Some(&index) = parts.get(&id) else {
                if im.ent(item)?.name() == "AXIS2_PLACEMENT_3D" {
                    continue;
                }
                return Err("STEP: unsupported assembly item".into());
            };
            // Build each definition once. Every occurrence has its own topology,
            // including the face indices of its parameter curves.
            if !prototypes.contains_key(&id) {
                let reader = Imp::new(im.f, im.len, im.ang, im.tol);
                prototypes.insert(
                    id,
                    read_shells(reader, std::slice::from_ref(&shells[index]))?,
                );
            }
            let body = prototypes[&id].moved(&Motion { pt: &pt, dir: &dir });
            crate::gprim::append(&mut out, &body);
            count += 1;
        }
        if count == 0 {
            return Err("STEP: empty assembly part".into());
        }
    }
    if prototypes.len() != parts.len() || !usages.is_empty() || !relations.is_empty() {
        return Err("STEP: unplaced assembly component".into());
    }
    Ok(out)
}
