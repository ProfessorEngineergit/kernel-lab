//! The calls Bezier makes, with numeric arguments or file bytes and a numeric result.
//! Shapes stay here between calls and are named by id.

mod bounds;
mod by_part;
mod cubic_outline;
mod stl;
mod edit;
mod sections;
mod extrude;
mod transform;
mod revolve;
mod history;
mod mesh;
mod measure;

use bzk::gbool::BoolOp;
use bzk::gbrep::*;
use bzk::geom::*;
use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

/// Face hashes are body serial times this plus the face index.
const SPAN: f64 = 1_000_000.0;

#[derive(Clone)]
enum Item {
    Body(Rc<GBrep>, u64),
    Partition(Rc<GBrep>, u64, Rc<ParentPicks>),
    Pull(Rc<GBrep>, u64, u64, usize, f64),
    Face(Rc<GBrep>, u64, usize),
    Edge(Rc<GBrep>, u64, usize),
    Vertex(Rc<GBrep>, u64, usize),
}

#[derive(Default)]
struct Store {
    items: Vec<Option<Item>>,
    kept: Option<Rc<GBrep>>,
    file: Vec<u8>,
    serial: u64,
    out: Vec<f64>,
}

thread_local! {
    static STORE: RefCell<Store> = RefCell::new(Store::default());
}

fn put(item: Item) -> f64 {
    STORE.with(|s| {
        let mut s = s.borrow_mut();
        s.items.push(Some(item));
        s.items.len() as f64
    })
}

fn next_serial() -> u64 {
    STORE.with(|s| {
        let mut s = s.borrow_mut();
        s.serial += 1;
        s.serial
    })
}

fn new_body(g: GBrep) -> (f64, u64) {
    let serial = next_serial();
    (put(Item::Body(Rc::new(g), serial)), serial)
}

fn get(id: f64) -> Result<Item, String> {
    STORE.with(|s| {
        s.borrow()
            .items
            .get((id as usize).wrapping_sub(1))
            .and_then(|x| x.clone())
            .ok_or_else(|| "that shape no longer exists".to_string())
    })
}

fn body(id: f64) -> Result<(Rc<GBrep>, u64), String> {
    match get(id)? {
        Item::Body(g, s) | Item::Partition(g, s, _) | Item::Pull(g, s, ..) => Ok((g, s)),
        _ => Err("not a solid".into()),
    }
}

struct In<'a> {
    v: &'a [f64],
    i: usize,
}

impl In<'_> {
    fn num(&mut self) -> Result<f64, String> {
        let x = self.v.get(self.i).copied().ok_or("short call")?;
        self.i += 1;
        Ok(x)
    }
    fn count(&mut self) -> Result<usize, String> {
        Ok(self.num()? as usize)
    }
    fn step_part(&mut self) -> Result<bzk::stepout::StepPart, String> {
        let rgb = self.num()?;
        let colour = if rgb == -1. {
            None
        } else if (0.0..=16777215.0).contains(&rgb) && rgb.fract() == 0. {
            let [_, r, g, b] = (rgb as u32).to_be_bytes();
            Some([r, g, b])
        } else {
            return Err("invalid STEP colour".into());
        };
        let n = self.count()?;
        let bytes = self.v[self.i..].get(..n).ok_or("short STEP name")?;
        self.i += n;
        let name = String::from_utf8(bytes.iter().map(|&v| v as u8).collect())
            .map_err(|_| "invalid STEP name")?;
        Ok(bzk::stepout::StepPart { name, colour })
    }
    fn p3(&mut self) -> Result<P3, String> {
        Ok([self.num()?, self.num()?, self.num()?])
    }
    fn p2(&mut self) -> Result<[f64; 2], String> {
        Ok([self.num()?, self.num()?])
    }
}

fn push3(out: &mut Vec<f64>, p: P3) {
    out.extend_from_slice(&p);
}

fn evolution(out: &mut Vec<f64>, h: history::History) {
    out.push(h.modified.len() as f64);
    for (from, to) in h.modified {
        out.push(from);
        out.push(to.len() as f64);
        out.extend(to);
    }
    out.push(h.generated.len() as f64);
    out.extend(h.generated);
    out.push(h.deleted.len() as f64);
    out.extend(h.deleted);
}

/// The source of a new wall or cap is the feature, so it has no parent.
fn single_history(out: &mut Vec<f64>, g: GBrep, serial: u64, count: usize, parents: Vec<Option<usize>>) -> Result<(), String> {
    if parents.len() != g.faces.len() { return Err("missing face history".into()); }
    let parents: Vec<_> = parents.into_iter().map(|f| f.map(|i| (0, i))).collect();
    let (id, next) = new_body(g);
    out.push(id);
    evolution(out, history::traced(&[(serial, count)], &parents, next));
    Ok(())
}

fn read_profile(i: &mut In) -> Result<(P3, P3, P3, f64, Vec<Vec<extrude::Seg>>), String> {
    let start = i.i;
    let (origin, normal, x) = (i.p3()?, i.p3()?, i.p3()?);
    let distance = i.num()?;
    let mut loops = Vec::new();
    for _ in 0..i.count()? {
        let mut segs = Vec::new();
        for _ in 0..i.count()? {
            segs.push(match i.count()? {
                0 => extrude::Seg::Line { a: i.p2()?, b: i.p2()? },
                1 => extrude::Seg::arc_through(i.p2()?, i.p2()?, i.p2()?)?,
                2 => extrude::Seg::Circle { c: i.p2()?, r: i.num()? },
                3 => extrude::Seg::ellipse(i.p2()?, i.p2()?, i.num()?, i.num()?, i.num()?)?,
                4 => {
                    let points = (0..i.count()?).map(|_| i.p2()).collect::<Result<Vec<_>,_>>()?;
                    for p in points.windows(4).step_by(3) {
                        segs.push(extrude::Seg::Cubic([p[0],p[1],p[2],p[3]]));
                    }
                    continue;
                }
                _ => return Err("unknown profile curve".into()),
            });
        }
        loops.push(segs);
    }
    if !i.v[start..i.i].iter().all(|v| v.is_finite()) {
        return Err("non-finite profile input".into());
    }
    Ok((origin, normal, x, distance, loops))
}

fn surface_kind(s: &Surface) -> f64 {
    match s {
        Surface::Plane(_) => 0.0,
        Surface::Cyl(..) => 1.0,
        Surface::Cone(..) => 2.0,
        Surface::Sphere(..) => 3.0,
        Surface::Torus(..) => 4.0,
        Surface::Nurbs(_) => 5.0,
        Surface::Extrusion(..) => 6.0,
        Surface::Revolution(..) => 7.0,
    }
}

/// Area, area-weighted centre and signed volume with its centre, from a mesh.
struct Moments {
    area: f64,
    centre: P3,
    volume: f64,
    body_centre: P3,
}

fn moments(d: &mesh::Display, face: Option<usize>) -> Moments {
    let (mut area, mut volume) = (0.0, 0.0);
    let (mut c, mut vc) = ([0.0; 3], [0.0; 3]);
    for t in 0..d.face.len() {
        if face.is_some_and(|f| d.face[t] as usize != f) {
            continue;
        }
        let p: Vec<P3> = (0..3).map(|k| d.pos[d.idx[3 * t + k] as usize]).collect();
        let n = cross(sub(p[1], p[0]), sub(p[2], p[0]));
        let a = 0.5 * dot(n, n).sqrt();
        let mid = mul(add(add(p[0], p[1]), p[2]), 1.0 / 3.0);
        area += a;
        c = add(c, mul(mid, a));
        let v = dot(p[0], cross(p[1], p[2])) / 6.0;
        volume += v;
        vc = add(vc, mul(add(add(p[0], p[1]), p[2]), v / 4.0));
    }
    Moments {
        area,
        centre: if area > 0.0 { mul(c, 1.0 / area) } else { c },
        volume,
        body_centre: if volume.abs() > 1e-12 { mul(vc, 1.0 / volume) } else { c },
    }
}

/// The faces of `g` as a solid of its own, everything renumbered.
fn subset(g: &GBrep, keep: &[usize]) -> GBrep {
    subset_with_picks(g, keep, 0).0
}

// Partitioning renumbers both faces and edges. A pick from the parent is
// valid only on the piece that actually copied that entity.
struct ParentPicks {
    serial: u64,
    faces: HashMap<usize, usize>,
    edges: HashMap<usize, usize>,
}

fn local_pick(id: f64, serial: u64, owner: u64, index: usize, edge: bool) -> Result<usize, String> {
    if serial == owner {
        return Ok(index);
    }
    if let Item::Partition(_, _, picks) = get(id)? {
        if picks.serial == owner {
            let map = if edge { &picks.edges } else { &picks.faces };
            if let Some(&local) = map.get(&index) {
                return Ok(local);
            }
        }
    }
    Err(if edge { "an edge of another shape" } else { "a face of another shape" }.into())
}

fn subset_with_picks(g: &GBrep, keep: &[usize], serial: u64) -> (GBrep, ParentPicks) {
    let mut out = GBrep::default();
    let mut faces: HashMap<usize, usize> = HashMap::new();
    for (i, &f) in keep.iter().enumerate() {
        faces.insert(f, i);
    }
    let mut edges: HashMap<usize, usize> = HashMap::new();
    let mut verts: HashMap<usize, usize> = HashMap::new();
    for &f in keep {
        let mut face = g.faces[f].clone();
        for u in face.wires.iter_mut().flatten() {
            let old = u.0;
            u.0 = *edges.entry(old).or_insert_with(|| {
                let mut e = g.edges[old].clone();
                for v in [&mut e.v0, &mut e.v1] {
                    let was = *v;
                    *v = *verts.entry(was).or_insert_with(|| {
                        out.verts.push(g.verts[was].clone());
                        out.verts.len() - 1
                    });
                }
                e.pcs.retain(|p| faces.contains_key(&p.0));
                for p in e.pcs.iter_mut() {
                    p.0 = faces[&p.0];
                }
                out.edges.push(e);
                out.edges.len() - 1
            });
        }
        out.faces.push(face);
    }
    out.shells.push((0..out.faces.len()).collect());
    out.solids.push(vec![0]);
    (out, ParentPicks { serial, faces, edges })
}

fn solid_faces(g: &GBrep) -> Vec<Vec<usize>> {
    g.solids
        .iter()
        .map(|shells| shells.iter().flat_map(|&s| g.shells[s].iter().copied()).collect())
        .collect()
}

fn run(op: u32, i: &mut In, out: &mut Vec<f64>) -> Result<(), String> {
    match op {
        0 => {
            let n = STORE.with(|s| s.borrow().items.iter().filter(|x| x.is_some()).count());
            out.push(n as f64);
        }
        1 => {
            let (origin, normal, x, distance, loops) = read_profile(i)?;
            let g = extrude::extrude(origin, normal, x, distance, loops)?;
            out.push(new_body(g).0);
        }
        2 => {
            let kind = match i.count()? {
                0 => BoolOp::Fuse,
                1 => BoolOp::Cut,
                _ => BoolOp::Common,
            };
            let target = i.num()?;
            let (a, sa) = body(target)?;
            let tool = i.num()?;
            if let Item::Pull(_, _, source, face, distance) = get(tool)? {
                if matches!(kind, BoolOp::Fuse) {
                    if i.num()? != 0.0 {
                        let face = local_pick(target, sa, source, face, false)?;
                        let g = extrude::extend(&a, face, distance)?;
                        let parents = (0..a.faces.len()).map(|i| (i != face).then_some(i)).collect();
                        single_history(out, g, sa, a.faces.len(), parents)?;
                        return Ok(());
                    }
                }
            }
            let (b, sb) = body(tool)?;
            if matches!(kind, BoolOp::Fuse) {
                for (body, plug, left, right) in [(&a, &b, sa, sb), (&b, &a, sb, sa)] {
                    if let Some(join) = measure::overlap(body, plug) {
                        let (id, serial) = new_body(join.shape);
                        let mut history = history::traced(
                            &[(left, body.faces.len()), (right, plug.faces.len())],
                            &join.parents, serial,
                        );
                        // The annular overlap on the end cap belongs to both inputs.
                        for (source, children) in &mut history.modified {
                            if *source == right as f64 * SPAN + join.plug_end as f64 {
                                children.push(serial as f64 * SPAN + join.shared as f64);
                            }
                        }
                        out.push(id);
                        evolution(out, history);
                        return Ok(());
                    }
                }
            }
            let (g, origins) = if let Some(joined) = matches!(kind, BoolOp::Fuse).then(|| measure::rim_contact(&a, &b)).flatten() {
                let parents = (0..a.faces.len()).map(|f| (0, f))
                    .chain((0..b.faces.len()).map(|f| (1, f))).collect();
                (joined, parents)
            } else {
                bzk::gbool::boolean_with_origins(&a, &b, kind)?
            };
            if g.faces.is_empty() {
                return Err("nothing would be left".into());
            }
            let (id, serial) = new_body(g);
            out.push(id);
            let parents: Vec<_> = origins.into_iter().map(Some).collect();
            evolution(out, history::traced(&[(sa, a.faces.len()), (sb, b.faces.len())], &parents, serial));
        }
        3 => {
            let (a, sa) = body(i.num()?)?;
            let by = i.p3()?;
            if !by.iter().all(|v| v.is_finite()) { return Err("invalid translation".into()); }
            let g = transform::rigid(&a, Motion { pt: &|q| add(q, by), dir: &|d| d })?;
            with_history_in_order(out, &a, sa, g);
        }
        4 | 5 | 37 | 38 => mesh::display(op, i, out)?,
        6 => {
            let (g, serial) = body(i.num()?)?;
            out.push(g.faces.len() as f64);
            for f in 0..g.faces.len() {
                out.push(put(Item::Face(g.clone(), serial, f)));
                out.push(serial as f64 * SPAN + f as f64);
                out.push(surface_kind(&g.faces[f].surf));
            }
        }
        7 => {
            let (g, serial) = body(i.num()?)?;
            out.extend((0..g.faces.len()).map(|f| serial as f64 * SPAN + f as f64));
        }
        8 => {
            let (g, _) = body(i.num()?)?;
            if let Some((lo, hi)) = bounds::analytic(&g) {
                push3(out, lo);
                push3(out, hi);
                return Ok(());
            }
            let d = mesh::triangles(&g, 0.02, 0.2)?;
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for p in &d.pos {
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
            push3(out, lo);
            push3(out, hi);
        }
        9 => {
            let (g, _) = body(i.num()?)?;
            if let Some((volume, area, centre)) = measure::sweep_mass(&g) {
                out.extend([volume, area]);
                push3(out, centre);
                return Ok(());
            }
            let m = moments(&mesh::triangles(&g, 0.005, 0.1)?, None);
            out.push(bzk::gmass::volume(&g).map(f64::abs).unwrap_or(m.volume.abs()));
            out.push(m.area);
            push3(out, m.body_centre);
        }
        10 => {
            let (g, serial) = body(i.num()?)?;
            let ids: Vec<f64> = match i.count()? {
                0 => (0..g.faces.len()).map(|f| put(Item::Face(g.clone(), serial, f))).collect(),
                1 => {
                    let around = mesh::edge_faces(&g);
                    (0..g.edges.len()).filter(|&e| mesh::sharp(&g, &around, e)).map(|e| put(Item::Edge(g.clone(), serial, e))).collect()
                }
                _ => (0..g.verts.len()).map(|v| put(Item::Vertex(g.clone(), serial, v))).collect(),
            };
            out.extend(ids);
        }
        11 => {
            let Item::Face(g, _, f) = get(i.num()?)? else { return Err("not a face".into()) };
            let face = &g.faces[f];
            let Surface::Plane(a) = &face.surf else { return Err("that face is not flat".into()) };
            let centre = match measure::properties(&g, f) {
                Some((_, p)) => p,
                None => moments(&mesh::triangles(&g, 0.02, 0.2)?, Some(f)).centre,
            };
            push3(out, centre);
            push3(out, mul(a.z, if face.rev { -1.0 } else { 1.0 }));
        }
        12 => {
            let n = i.count()?;
            let mut meshed: Option<(*const GBrep, mesh::Display)> = None;
            for _ in 0..n {
                let Item::Face(g, _, f) = get(i.num()?)? else { return Err("not a face".into()) };
                if let Some((area, centre)) = measure::properties(&g, f) {
                    out.push(area);
                    push3(out, centre);
                    continue;
                }
                if meshed.as_ref().is_none_or(|m| m.0 != Rc::as_ptr(&g)) {
                    meshed = Some((Rc::as_ptr(&g), mesh::triangles(&g, 0.02, 0.2)?));
                }
                let m = moments(&meshed.as_ref().unwrap().1, Some(f));
                out.push(m.area);
                push3(out, m.centre);
            }
        }
        13 => {
            let id = i.count()?;
            STORE.with(|s| {
                if let Some(slot) = s.borrow_mut().items.get_mut(id.wrapping_sub(1)) {
                    *slot = None;
                }
            });
        }
        14 | 52 => {
            let target = i.num()?;
            let (g, serial) = body(target)?;
            let fillet = op == 14 && i.count()? == 1;
            let size = i.num()?;
            let other = if op == 52 { Some(i.num()?) } else { None };
            let mut edges = Vec::new();
            for _ in 0..i.count()? {
                let Item::Edge(_, s, e) = get(i.num()?)? else { return Err("not an edge".into()) };
                edges.push(local_pick(target, serial, s, e, true)?);
            }
            if let Some(other) = other {
                let (r, parents) = by_part::apply(&g, &edges, true, |part, picks| {
                    edit::bevel(part, picks, size, other)
                })?;
                return single_history(out, r, serial, g.faces.len(), parents);
            }
            let r = bzk::gfillet::blend(&g, &edges, size, fillet)?;
            // blend edits faces in place and appends the blend and corner faces.
            let parents = (0..r.faces.len()).map(|i| (i < g.faces.len()).then_some(i)).collect();
            single_history(out, r, serial, g.faces.len(), parents)?;
        }
        15 => {
            let target = i.num()?;
            let (g, serial) = body(target)?;
            let t = i.num()?;
            let mut open = Vec::new();
            for _ in 0..i.count()? {
                let Item::Face(_, s, f) = get(i.num()?)? else { return Err("not a face".into()) };
                open.push(local_pick(target, serial, s, f, false)?);
            }
            let (r, parents) = by_part::apply(&g, &open, false, |part, picks| {
                by_part::shell(part, picks, t)
            })?;
            single_history(out, r, serial, g.faces.len(), parents)?;
        }
        16 => {
            let (Item::Face(g, sa, fa), Item::Face(_, sb, fb)) = (get(i.num()?)?, get(i.num()?)?) else { return Err("not faces".into()) };
            let around = mesh::edge_faces(&g);
            let shared: Vec<usize> = (0..g.edges.len())
                .filter(|&e| sa == sb && fa != fb && around[e].contains(&fa) && around[e].contains(&fb))
                .collect();
            out.push(if shared.len() == 1 { put(Item::Edge(g.clone(), sa, shared[0])) } else { 0.0 });
        }
        19 => {
            let (g, _) = body(i.num()?)?;
            out.push(new_body((*g).clone()).0);
        }
        20 => {
            let (a, sa) = body(i.num()?)?;
            let copy = i.num()?;
            if matches!(get(copy)?, Item::Pull(..)) {
                return Err("cannot share the pulled face between solids".into());
            }
            let (b, sb) = body(copy)?;
            let g = bzk::gprim::merge(&a, &b);
            let (id, serial) = new_body(g);
            out.push(id);
            let base = serial as f64 * SPAN;
            let na = a.faces.len();
            let modified = (0..na)
                .map(|f| (sa as f64 * SPAN + f as f64, vec![base + f as f64]))
                .chain((0..b.faces.len()).map(|f| (sb as f64 * SPAN + f as f64, vec![base + (na + f) as f64])))
                .collect();
            evolution(out, history::History { modified, generated: Vec::new(), deleted: Vec::new() });
        }
        21 => {
            let (g, serial) = body(i.num()?)?;
            let groups = solid_faces(&g);
            out.push(groups.len() as f64);
            for faces in groups {
                out.push(faces.len() as f64);
                out.extend(faces.into_iter().map(|f| serial as f64 * SPAN + f as f64));
            }
        }
        22 => {
            let target = i.num()?;
            let (g, serial) = body(target)?;
            let mut wanted = std::collections::HashSet::new();
            for _ in 0..i.count()? {
                let hash = i.num()?;
                if !hash.is_finite() || hash.fract() != 0.0 || hash < SPAN {
                    return Err("invalid face hash".into());
                }
                let owner = (hash / SPAN) as u64;
                let index = (hash % SPAN) as usize;
                let local = local_pick(target, serial, owner, index, false)?;
                if local >= g.faces.len() {
                    return Err("a face of another body".into());
                }
                wanted.insert(local);
            }
            let (chosen, rest): (Vec<_>, Vec<_>) = g.solids.iter().partition(|shells| {
                shells.iter().any(|&s| g.shells[s].iter().any(|f| wanted.contains(f)))
            });
            if chosen.is_empty() { return Err("no solid selected".into()); }
            if rest.is_empty() {
                // A preview owns a separate handle, but uses the original
                // edge picks and face hashes until it commits the edit.
                let selected = match get(target)? {
                    part @ Item::Partition(..) => part,
                    _ => Item::Body(g, serial),
                };
                out.extend([put(selected), 0.0]);
                return Ok(());
            }
            let mut origins = Vec::with_capacity(g.faces.len() * 2);
            for part in [chosen, rest] {
                let faces: Vec<_> = part.iter().flat_map(|shells| shells.iter())
                    .flat_map(|&s| g.shells[s].iter().copied()).collect();
                let (mut piece, picks) = subset_with_picks(&g, &faces, serial);
                // Keep each void shell attached to its own outer shell.
                let mut at = 0;
                piece.shells.clear();
                piece.solids.clear();
                for shells in part {
                    let first = piece.shells.len();
                    for &s in shells {
                        let end = at + g.shells[s].len();
                        piece.shells.push((at..end).collect());
                        at = end;
                    }
                    piece.solids.push((first..piece.shells.len()).collect());
                }
                let next = next_serial();
                let id = put(Item::Partition(Rc::new(piece), next, Rc::new(picks)));
                out.push(id);
                for (to, from) in faces.into_iter().enumerate() {
                    origins.extend([next as f64 * SPAN + to as f64, serial as f64 * SPAN + from as f64]);
                }
            }
            out.extend(origins);
        }
        23 => {
            let n = i.count()?;
            let mut common: Option<Vec<usize>> = None;
            let mut owner: Option<(Rc<GBrep>, u64)> = None;
            for _ in 0..n {
                let Item::Face(g, s, f) = get(i.num()?)? else { return Err("not a face".into()) };
                // Vertex indices are local to the owning body, even for coincident copies.
                if owner.as_ref().is_some_and(|(_, serial)| *serial != s) {
                    out.push(0.0);
                    return Ok(());
                }
                let mut here: Vec<usize> = g.faces[f].wires.iter().flatten().flat_map(|&(e, _)| [g.edges[e].v0, g.edges[e].v1]).collect();
                here.sort_unstable();
                here.dedup();
                common = Some(match common {
                    None => here,
                    Some(c) => c.into_iter().filter(|v| here.contains(v)).collect(),
                });
                owner = Some((g, s));
            }
            match (common.as_deref(), owner) {
                (Some([v]), Some((g, s))) => out.push(put(Item::Vertex(g, s, *v))),
                _ => out.push(0.0),
            }
        }
        24 => {
            let (a, sa) = body(i.num()?)?;
            let (o, axis, angle) = (i.p3()?, transform::axis(i.p3()?)?, i.num()?);
            if !angle.is_finite() || !o.iter().all(|v| v.is_finite()) {
                return Err("invalid rotation".into());
            }
            let (s, c) = angle.sin_cos();
            let turn = move |v: P3| {
                add(add(mul(v, c), mul(cross(axis, v), s)), mul(axis, dot(axis, v) * (1.0 - c)))
            };
            let g = transform::rigid(&a, Motion { pt: &|q| add(o, turn(sub(q, o))), dir: &turn })?;
            with_history_in_order(out, &a, sa, g);
        }
        25 => {
            let Item::Face(g, source, f) = get(i.num()?)? else { return Err("not a face".into()) };
            let distance = i.num()?;
            let tool = extrude::pull(&g, f, distance)?;
            out.push(put(Item::Pull(Rc::new(tool), next_serial(), source, f, distance)));
        }
        26 => {
            let (g, serial) = body(i.num()?)?;
            let (o, n) = (i.p3()?, transform::axis(i.p3()?)?);
            if !o.iter().all(|v| v.is_finite()) { return Err("invalid plane".into()); }
            let (a, b, origins) = bzk::gsplit::split_with_origins(&g, o, n)?;
            if a.solids.is_empty() || b.solids.is_empty() {
                return Err("plane misses body".into());
            }
            single_history(out, bzk::gprim::merge(&a, &b), serial, g.faces.len(), origins)?;
        }
        27 | 28 => {
            let (g, serial) = body(i.num()?)?;
            let (o, v) = (i.p3()?, i.p3()?);
            let result = if op == 27 {
                transform::transform(&g, o, [1.0; 3], Some(transform::axis(v)?))?
            } else {
                transform::transform(&g, o, v, None)?
            };
            with_history_in_order(out, &g, serial, result);
        }
        29 => {
            let (origin, normal, x, angle, loops) = read_profile(i)?;
            let frame = transform::profile_frame(origin, normal, x)?;
            let (o, axis) = (i.p3()?, transform::axis(i.p3()?)?);
            if !o.iter().all(|v| v.is_finite()) { return Err("invalid axis origin".into()); }
            out.push(new_body(revolve::turn(frame, loops, o, axis, angle)?).0);
        }
        30 => match get(i.num()?)? {
            Item::Face(g, _, f) => measure::face(&g, f, out)?,
            Item::Edge(g, _, e) => measure::edge(&g, e, out)?,
            _ => return Err("expected a face or edge".into()),
        },
        31 => {
            let Item::Face(g, _, f) = get(i.num()?)? else { return Err("not a face".into()) };
            if let Some(w) = measure::wall(&g, f) { w.write(out); }
        }
        32 => {
            let ((a, _), (b, _)) = (body(i.num()?)?, body(i.num()?)?);
            out.push(measure::contact(&a, &b, i.num()?)?);
        }
        33..=36 => edit::run(op, i, out)?,
        39 => measure::nearby(i, out)?,
        40 => edit::resize(i, out)?,
        41 => out.push(new_body(sections::loft(i)?).0),
        42 => out.push(new_body(sections::sweep(i)?).0),
        43 => sections::outlines(&body(i.num()?)?.0, out)?,
        44 => sections::section(&body(i.num()?)?.0, i.p3()?, i.p3()?, out)?,
        45 => {
            let Item::Face(g, _, f) = get(i.num()?)? else { return Err("not a face".into()) };
            out.push(new_body(sections::band(&g, f, i.num()?, i.num()?)?).0);
        }
        46 => sections::project(&body(i.num()?)?.0, i.p3()?, out)?,
        47 => sections::horizontal(&body(i.num()?)?.0, i.num()?, out)?,
        48 => {
            let Item::Face(g, _, f) = get(i.num()?)? else { return Err("not a face".into()) };
            let wall = measure::wall(&g,f).ok_or("expected a full cylinder")?;
            let (o,n,x,d,loops) = read_profile(i)?;
            let frame = transform::profile_frame(o, n, x)?;
            out.push(new_body(revolve::wrap(wall,frame,loops,d)?).0);
        }
        49 => edit::picked_planes(i, out)?,
        50 => edit::move_planes(i, out)?,
        51 => out.push(new_body(sections::taper(i)?).0),
        54 => {
            let g = STORE.with(|s| s.borrow().kept.clone()).ok_or("no kept import")?;
            out.push(put(Item::Body(g, next_serial())));
        }
        55 => STORE.with(|s| s.borrow_mut().kept = None),
        57 | 58 => {
            let (g, _) = body(i.num()?)?;
            let bytes = if op == 57 {
                bzk::stepout::export(&g)
            } else {
                let parts = g.solids.iter().map(|_| i.step_part()).collect::<Result<Vec<_>, _>>()?;
                if i.i != i.v.len() {
                    return Err("unexpected extra STEP products".into());
                }
                bzk::stepout::export_parts(&g, &parts)?
            }.into_bytes();
            // The caller copies the file before releasing it. Only the span uses numbers.
            out.extend([bytes.as_ptr() as usize as f64, bytes.len() as f64]);
            STORE.with(|s| s.borrow_mut().file = bytes);
        }
        _ => return Err("unknown call".into()),
    }
    Ok(())
}

/// A moved copy keeps its faces in order.
fn with_history_in_order(out: &mut Vec<f64>, from: &GBrep, serial: u64, g: GBrep) {
    let n = from.faces.len();
    let (id, next) = new_body(g);
    out.push(id);
    let modified = (0..n).map(|f| (serial as f64 * SPAN + f as f64, vec![next as f64 * SPAN + f as f64])).collect();
    evolution(out, history::History { modified, generated: Vec::new(), deleted: Vec::new() });
}

#[unsafe(no_mangle)]
pub extern "C" fn bz_alloc(n: usize) -> *mut f64 {
    let mut v = Vec::<f64>::with_capacity(n);
    let p = v.as_mut_ptr();
    std::mem::forget(v);
    p
}

/// Runs call `op` on the `n` numbers at `ptr` (from `bz_alloc`, freed here). Returns a pointer to
/// [length, status, ...]: status 0 is the result, 1 a refusal with its message as character codes.
#[unsafe(no_mangle)]
pub extern "C" fn bz_call(op: u32, ptr: *mut f64, n: usize) -> *const f64 {
    let input = unsafe { Vec::from_raw_parts(ptr, n, n) };
    let mut out = vec![0.0, 0.0];
    let result = run(op, &mut In { v: &input, i: 0 }, &mut out);
    finish(result, out)
}

#[unsafe(no_mangle)]
pub extern "C" fn bz_release_file() {
    STORE.with(|s| s.borrow_mut().file = Vec::new());
}

/// File input uses one byte per element. The caller fills the entire
/// allocation before handing ownership back to bz_read.
#[unsafe(no_mangle)]
pub extern "C" fn bz_alloc_bytes(n: usize) -> *mut u8 {
    Box::into_raw(Box::<[u8]>::new_uninit_slice(n)) as *mut u8
}

/// # Safety
/// The pointer must be from bz_alloc_bytes(n), initialized and passed only once.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bz_read(op: u32, ptr: *mut u8, n: usize) -> *const f64 {
    let bytes = unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(ptr, n)) };
    let mut out = vec![0.0, 0.0];
    if matches!(op, 53 | 56) {
        let result = bzk::stepin::import_with_sources(&bytes).map(|(g, sources)| {
            let g = Rc::new(g);
            if op == 53 {
                STORE.with(|s| s.borrow_mut().kept = Some(g.clone()));
                out.push(put(Item::Body(g.clone(), next_serial())));
            }
            for (id, shells) in sources.iter().zip(&g.solids) {
                let faces: usize = shells.iter().map(|&s| g.shells[s].len()).sum();
                out.extend([*id as f64, faces as f64]);
            }
        });
        return finish(result, out);
    }
    let result = match op {
        17 => bzk::stepin::import(&bytes),
        51 => stl::read(&bytes),
        _ => Err("unknown file type".into()),
    };
    finish(result.map(|g| out.push(new_body(g).0)), out)
}

fn finish(result: Result<(), String>, mut out: Vec<f64>) -> *const f64 {
    if let Err(message) = result {
        out = vec![0.0, 1.0];
        out.extend(message.chars().map(|c| c as u32 as f64));
    }
    out[0] = (out.len() - 1) as f64;
    STORE.with(|s| {
        let mut s = s.borrow_mut();
        s.out = out;
        s.out.as_ptr()
    })
}
