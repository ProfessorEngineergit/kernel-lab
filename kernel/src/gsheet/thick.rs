//! Faces given a thickness.
//!
//! The picked faces are moved along their normals to two distances, and along their open edges
//! walls stand between the two: a wall is made of the normals of its face along the edge. Where
//! two picked faces meet smoothly their moved ones do so too. Where they meet at an angle the
//! moved ones are taken as far as they meet, outside of the corner as well as inside of it.
//!
//! Where such a sharp edge ends at the border, the walls of its two faces have different
//! directions. If they lie in one another's continuation (two faces cut off by one plane) they
//! meet along the line from the corner to the moved corner. Else, on the outside of the corner,
//! the gap between them is closed by a flat face square to the edge. On its inside the walls cross
//! somewhere: there the faces are thickened one by one and the solids fused, which gives the same
//! where the faces meet at a right angle or a wider one.

use crate::fxhash::FxMap;
use crate::gbrep::*;
use crate::geom::*;
use crate::gshell::{Con, Kind, moved_section, n_out, offset_surface, poly_in, sdist, solve_point, wire_polys, wires_clear};
use crate::gshell_free::{Moved, distance, fit, free, measure, normal, pin_poles};

type R<T> = Result<T, String>;

fn debug() -> bool { crate::budget::env_on!("BZK_DEBUG_SHEET") }

/// How far p is from a surface, with its sign.
fn off(s: &Surface, p: P3) -> f64 { sdist(s, p).unwrap_or_else(|| distance(s, p, None).0) }

/// The faces `faces` of a solid or sheet as solids: what lies between `from` and `to` from them,
/// measured along their outward normals (`from` < `to`; 0 is the faces themselves). Faces that hang
/// together become one solid.
pub fn thicken(g: &GBrep, faces: &[usize], from: f64, to: f64) -> R<GBrep> {
    let _budget = crate::budget::guard();
    if !(from < to) || !from.is_finite() || !to.is_finite() {
        return Err("thicken: needs a thickness".into());
    }
    if from > 0.0 || to < 0.0 {
        return Err("thicken: the solid would not stand on the faces".into());
    }
    let mut faces = faces.to_vec();
    faces.sort_unstable();
    faces.dedup();
    if faces.is_empty() || faces.iter().any(|&f| f >= g.faces.len()) {
        return Err("thicken: needs a face".into());
    }
    let mut parts = Vec::new();
    for set in together(g, &faces)? {
        parts.push(any(g, &set, from, to)?);
    }
    let many = parts.len();
    let mut r = joined(parts)?;
    if r.solids.len() < many {
        settle(&mut r, from.abs().max(to.abs()))?;
        holds(g, &faces, from, to, &r)?;
    }
    Ok(r)
}

/// The tolerances of a fused solid as measured on it.
fn settle(g: &mut GBrep, t: f64) -> R<()> {
    tolerances(g, 6e-5 * t)?;
    g.fix_tolerances();
    Ok(())
}

/// The edges' tolerances as measured, `most` at most; also from flat faces, and all along the edges
/// of a fitted face, which wavers between places where a straight parameter curve is checked.
pub(crate) fn tolerances(g: &mut GBrep, most: f64) -> R<()> {
    measure(g, 0, |_| most).map_err(own)?;
    let mut used = vec![false; g.edges.len()];
    g.faces.iter().flat_map(|f| f.wires.iter().flatten()).for_each(|u| used[u.0] = true);
    for ed in g.edges.iter_mut().zip(&used).filter(|x| *x.1).map(|x| x.0) {
        let Some(c) = &ed.curve else { continue };
        let mut far: f64 = 0.0;
        for (f, pc, pc2) in &ed.pcs {
            let s @ Surface::Nurbs(n) = &g.faces[*f].surf else { continue };
            let k = (8 * n.ku.k.len().max(n.kv.k.len())).clamp(32, 400);
            for pc in std::iter::once(pc).chain(pc2.iter()).filter(|p| !matches!(p, PCurve::Spline { .. })) {
                for x in 0..=k {
                    let t = ed.t0 + (ed.t1 - ed.t0) * x as f64 / k as f64;
                    let q = pc.at(t);
                    far = far.max(dist(c.at(t), s.at(q[0], q[1])));
                }
            }
        }
        if far > most {
            return Err("thicken: an edge is off its face".into());
        }
        ed.tol = ed.tol.max(1.05 * far);
    }
    for f in &g.faces {
        // Flat faces have no parameter curves to measure.
        let Surface::Plane(_) = f.surf else { continue };
        for &(e, _) in f.wires.iter().flatten() {
            let ed = &mut g.edges[e];
            let Some(c) = &ed.curve else { continue };
            let d = (0..=16).map(|k| off(&f.surf, c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0)).abs()).fold(0.0, f64::max);
            if d > most {
                return Err("thicken: an edge is off its face".into());
            }
            ed.tol = ed.tol.max(1.01 * d);
        }
    }
    Ok(())
}

/// The faces in sets that hang together by edges.
fn together(g: &GBrep, faces: &[usize]) -> R<Vec<Vec<usize>>> {
    let mut by: FxMap<usize, Vec<usize>> = FxMap::default();
    for &f in faces {
        for &(e, _) in g.faces[f].wires.iter().flatten() {
            by.entry(e).or_default().push(f);
        }
    }
    if by.values().any(|v| v.len() > 2) {
        return Err("thicken: an edge with more than two faces".into());
    }
    let mut left: Vec<usize> = faces.to_vec();
    let mut out = Vec::new();
    while let Some(f) = left.pop() {
        let mut set = vec![f];
        let mut i = 0;
        while i < set.len() {
            for &(e, _) in g.faces[set[i]].wires.iter().flatten() {
                for &h in &by[&e] {
                    if let Some(k) = left.iter().position(|&x| x == h) {
                        set.push(left.swap_remove(k));
                    }
                }
            }
            i += 1;
        }
        set.sort_unstable();
        out.push(set);
    }
    out.sort();
    Ok(out)
}

/// Solids that do not touch, as one body; those that share a volume or touch are fused.
fn joined(parts: Vec<GBrep>) -> R<GBrep> {
    use crate::gcontact::{Contact, contact};
    let mut out: Vec<GBrep> = Vec::new();
    for mut p in parts {
        let mut i = 0;
        while i < out.len() {
            let size = crate::gextent::bounds(&p);
            let near = 1e-7 * dist(size.lo, size.hi).max(1.0);
            if contact(&p, &out[i], near).map_err(|e| format!("thicken: {e}"))? == Contact::Apart {
                i += 1;
                continue;
            }
            p = crate::gbool::boolean(&p, &out[i], crate::gbool::BoolOp::Fuse).map_err(|e| format!("thicken: solids that run into each other: {e}"))?;
            out.swap_remove(i);
            i = 0;
        }
        out.push(p);
    }
    Ok(crate::gprim::merge_all(&out))
}

/// Faces that hang together, in one go, in pieces or as a shell.
fn any(g: &GBrep, set: &[usize], from: f64, to: f64) -> R<GBrep> {
    let e = match one(g, set, from, to) {
        Ok(r) => return holds(g, set, from, to, &r).map(|_| r),
        Err(e) if crate::budget::env_on!("BZK_NO_THICK_PIECES") => return Err(e),
        Err(e) => e,
    };
    let said = |way: &str, x: &String| if debug() { eprintln!("{way}: {x}") };
    in_pieces(g, set, from, to)
        .inspect_err(|x| said("in pieces", x))
        .or_else(|_| if to == 0.0 { as_shell(g, set, -from) } else { Err(e.clone()) })
        .inspect_err(|x| said("as a shell", x))
        .and_then(|mut r| {
            settle(&mut r, from.abs().max(to.abs()))?;
            holds(g, set, from, to, &r).map(|_| r)
        })
        .inspect_err(|x| said("not kept", x))
        .map_err(|_| e)
}

/// Whether a solid made in another way is the one asked for, judged at points on the normals of the
/// faces: all up to the distances are inside, those beyond them that no other face reaches outside.
fn holds(g: &GBrep, set: &[usize], from: f64, to: f64, r: &GBrep) -> R<()> {
    let (t, b) = (to - from, crate::gextent::bounds(g));
    let rays = crate::gxsect::RayClass::new(r, dist(b.lo, b.hi)).ok_or("thicken: no way to tell inside from outside")?;
    let fine = (1e-3 * dist(b.lo, b.hi)).min(0.1 * t);
    let mut tris: Vec<(usize, [P3; 3])> = Vec::new();
    // The rims of the faces' meshes: a triangle beside one may reach over the edge.
    let mut rims: Vec<(usize, P3, P3)> = Vec::new();
    for &f in set {
        let m = crate::tess::tessellate(&super::sheet(g, &[f]), fine, 0.3).map_err(|e| format!("thicken: {e}"))?;
        tris.extend(m.idx.chunks_exact(3).map(|c| (f, [0, 1, 2].map(|k| m.pos[c[k] as usize]))));
        let mut sides: FxMap<(u32, u32), u32> = FxMap::default();
        for c in m.idx.chunks_exact(3) {
            for k in 0..3 {
                let (a, b) = (c[k], c[(k + 1) % 3]);
                *sides.entry((a.min(b), a.max(b))).or_default() += 1;
            }
        }
        rims.extend(sides.iter().filter(|x| *x.1 == 1).map(|x| (f, m.pos[x.0.0 as usize], m.pos[x.0.1 as usize])));
    }
    // A second opinion, by the winding of a fine mesh, before a solid is turned down.
    let mesh = std::cell::OnceCell::new();
    let wound = |p: P3| -> bool {
        let m = mesh.get_or_init(|| crate::tess::tessellate(r, 0.01 * t, 0.2).ok());
        let Some(m) = m.as_ref() else { return false };
        let w: f64 = m.idx.chunks_exact(3).map(|c| {
            let [a, b, c] = [0, 1, 2].map(|k| sub(m.pos[c[k] as usize], p));
            let (la, lb, lc) = (len(a), len(b), len(c));
            2.0 * dot(a, cross(b, c)).atan2(la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb)
        }).sum();
        w > 2.0 * std::f64::consts::PI
    };
    for &f in set {
        let own: Vec<&[P3; 3]> = tris.iter().filter(|x| x.0 == f).map(|x| &x.1).collect();
        let step = own.len().div_ceil(24).max(1);
        for v in own.iter().step_by(step) {
            // Three places in the triangle, brought onto the surface.
            for w in [[0.6, 0.2, 0.2], [0.15, 0.7, 0.15], [0.1, 0.1, 0.8]] {
                let p = madd(madd(mul(v[0], w[0]), v[1], w[1]), v[2], w[2]);
                let n = n_out(&g.faces[f], p, None);
                let s = off(&g.faces[f].surf, p);
                let p = [madd(p, n, s), madd(p, n, -s)].into_iter().min_by(|a, b| off(&g.faces[f].surf, *a).abs().total_cmp(&off(&g.faces[f].surf, *b).abs())).unwrap();
                if rims.iter().any(|(k, a, b)| *k == f && crate::gbool::point_tri_dist(p, &[*a, *b, *b]) < 3.0 * fine) {
                    continue;
                }
                for x in [from + 0.07 * t, from + 0.52 * t, from + 0.93 * t] {
                    if x.abs() > 1e-3 * t && rays.inside(madd(p, n, x)) == Some(false) && !wound(madd(p, n, x)) {
                        if debug() { eprintln!("left out: {:?}, face {f}, {x} from {p:?}", madd(p, n, x)); }
                        return Err("thicken: a point near the faces is left out".into());
                    }
                }
                for x in [from - 0.07 * t, to + 0.07 * t] {
                    let q = madd(p, n, x);
                    let reach = 1.02 * from.abs().max(to.abs()) + 2.0 * fine;
                    let near = tris.iter().any(|y| (y.0 != f || x.abs() > reach) && crate::gbool::point_tri_dist(q, &y.1) < reach);
                    if !near && rays.inside(q) == Some(true) && wound(q) {
                        if debug() { eprintln!("inside: {q:?}, face {f}, {x} from {p:?}"); }
                        return Err("thicken: a point far from the faces is inside".into());
                    }
                }
            }
        }
    }
    Ok(())
}

/// Inwards, the shell of the solid with all its other faces opened: what is left where a face shrinks to
/// nothing on the way. It is cut off by the opened faces, so it will do only where those that border
/// on it stand square to the picked ones, as the walls here do, and no other is left in it.
fn as_shell(g: &GBrep, set: &[usize], t: f64) -> R<GBrep> {
    if g.solids.len() != 1 || g.shells.len() != 1 || g.solids[0].len() != 1 {
        return Err("thicken: not of one solid".into());
    }
    let open: Vec<usize> = (0..g.faces.len()).filter(|f| !set.contains(f)).collect();
    let mut h = g.clone();
    h.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let mut r = crate::gshell::shell(&h, &open, t).map_err(own)?;
    let ef = crate::gshell::edge_faces(g);
    let b = crate::gextent::bounds(g);
    let tol = 1e-9 * dist(b.lo, b.hi).max(1.0);
    let ends: Vec<Option<[P3; 3]>> = r.edges.iter().map(|e| e.curve.as_ref().map(|c| [0.0, 0.37, 1.0].map(|x| c.at(e.t0 + (e.t1 - e.t0) * x)))).collect();
    for f in &mut r.faces {
        let k = (f.tag as usize).wrapping_sub(1);
        f.tag = if set.contains(&k) { g.faces[k].tag } else { 0 };
        if set.contains(&k) {
            continue;
        }
        if k >= g.faces.len() {
            // A moved face, not one rounded about an edge: all of it as far from its own.
            let at: Vec<P3> = f.wires.iter().flatten().filter_map(|&(e, _)| ends.get(e).copied().flatten()).flatten().collect();
            if !set.iter().any(|&p| at.iter().all(|&q| (off(&g.faces[p].surf, q).abs() - t).abs() < 1e-6 * t + tol)) {
                return Err("thicken: a face that is none of the moved ones".into());
            }
            continue;
        }
        let mut beside = false;
        for &(e, _) in g.faces[k].wires.iter().flatten() {
            let Some(p) = ef[e].iter().map(|u| u.0).find(|x| set.contains(x)) else { continue };
            let (ed, Some(c)) = (&g.edges[e], &g.edges[e].curve) else { continue };
            beside = true;
            for x in 0..=8 {
                let q = c.at(ed.t0 + (ed.t1 - ed.t0) * x as f64 / 8.0);
                let n = n_out(&g.faces[p], q, None);
                if [0.5, 1.0].iter().any(|x| off(&g.faces[k].surf, madd(q, n, -t * x)).abs() > tol) {
                    return Err("thicken: a neighbour that is not square to the face".into());
                }
            }
        }
        if !beside {
            return Err("thicken: thicker than the solid".into());
        }
    }
    Ok(r)
}

/// The faces parted at the edges in whose inside the solid lies, each part thickened, and all fused.
fn in_pieces(g: &GBrep, set: &[usize], from: f64, to: f64) -> R<GBrep> {
    use crate::gbool::{BoolOp, boolean};
    let fuse = |a: &GBrep, b: &GBrep| -> R<GBrep> {
        let v = |g: &GBrep| crate::gmass::props(g).map(|p| p.volume).ok_or("thicken: a volume that cannot be told");
        let r = boolean(a, b, BoolOp::Fuse)?;
        let (x, y, z) = (v(a)?, v(b)?, v(&r)?);
        // Two that touch or overlap are one, no smaller than either and no larger than both.
        if r.solids.len() != 1 || !(z > x.max(y) * (1.0 - 1e-9) && z < (x + y) * (1.0 + 1e-7)) {
            return Err("thicken: the pieces do not join".into());
        }
        Ok(r)
    };
    if from < 0.0 && to > 0.0 {
        return fuse(&any(g, set, from, 0.0)?, &any(g, set, 0.0, to)?);
    }
    let mut by: FxMap<usize, Vec<(usize, bool)>> = FxMap::default();
    for &f in set {
        g.faces[f].wires.iter().flatten().for_each(|u| by.entry(u.0).or_default().push((f, u.1)));
    }
    let mut left = set.to_vec();
    let mut parts: Vec<Vec<usize>> = Vec::new();
    let mut inside: Vec<[usize; 2]> = Vec::new();
    for (&e, u) in by.iter().filter(|x| x.1.len() == 2) {
        if matches!((meets(g, &g.edges[e], u)?, to > 0.0), (Kind::Concave, true) | (Kind::Convex, false)) {
            let c = g.edges[e].curve.as_ref().unwrap();
            for k in 0..=8 {
                let p = c.at(g.edges[e].t0 + (g.edges[e].t1 - g.edges[e].t0) * k as f64 / 8.0);
                if dot(n_out(&g.faces[u[0].0], p, None), n_out(&g.faces[u[1].0], p, None)) < -1e-9 {
                    return Err("thicken: faces that meet at less than a right angle".into());
                }
            }
            inside.push([u[0].0, u[1].0]);
        }
    }
    let shut = |a: usize, b: usize| inside.iter().any(|x| *x == [a, b] || *x == [b, a]);
    while let Some(f) = left.pop() {
        let mut p = vec![f];
        let mut i = 0;
        while i < p.len() {
            for u in g.faces[p[i]].wires.iter().flatten() {
                for &(h, _) in &by[&u.0] {
                    if let Some(k) = left.iter().position(|&x| x == h).filter(|_| !shut(p[i], h)) {
                        p.push(left.swap_remove(k));
                    }
                }
            }
            i += 1;
        }
        parts.push(p);
    }
    if parts.len() < 2 || parts.iter().any(|p| inside.iter().any(|x| p.contains(&x[0]) && p.contains(&x[1]))) {
        return Err("thicken: faces that do not come apart".into());
    }
    let mut made = parts.iter().map(|p| Ok((p.clone(), one(g, p, from, to)?))).collect::<R<Vec<_>>>()?;
    let (mut has, mut r) = made.swap_remove(0);
    while !made.is_empty() {
        let k = made.iter().position(|(p, _)| p.iter().any(|&a| has.iter().any(|&b| shut(a, b)))).ok_or("thicken: the pieces do not join")?;
        let (p, h) = made.swap_remove(k);
        r = fuse(&r, &h)?;
        has.extend(p);
    }
    Ok(r)
}

/// One set of faces that hang together.
fn one(g: &GBrep, faces: &[usize], from: f64, to: f64) -> R<GBrep> {
    let mut p = part(g, faces);
    if let Some(q) = crate::gshell_free::plain_revolved(&p) {
        p = q;
    }
    // Parts that touch in a point get a corner each.
    let second = p.second_fans();
    p.split_fans(second);
    let b = crate::gextent::bounds(&p);
    let scale = dist(b.lo, b.hi).max(1e-9);
    let base = Base::new(p, scale)?;
    let mut m = Made { g: GBrep::default(), scale, tol: (1e-9 * scale).max(1e-7) };
    let lo = base.layer(&mut m, from, true)?;
    let hi = base.layer(&mut m, to, false)?;
    base.sides(&mut m, &lo, &hi)?;
    let walls = lo.faces.len() + hi.faces.len();
    finish(m, walls, to - from, [from, to])
}

/// What stands on one side of an edge or all round a corner.
struct Place {
    /// The faces at the corner, those together that meet smoothly there.
    groups: Vec<Vec<usize>>,
    sharp: Vec<usize>,
    smooth: Vec<usize>,
    /// Open edges that end there, a ring twice.
    open: Vec<(usize, usize)>,
}

struct Base {
    g: GBrep,
    scale: f64,
    tol: f64,
    uses: Vec<Vec<(usize, bool)>>,
    kinds: Vec<Kind>,
    places: Vec<Place>,
}

/// Where a corner goes in a layer.
#[derive(Clone, Debug)]
enum Spot {
    One(usize),
    /// Each of the two groups of faces has a place of its own, and the sharp edge between them ends in
    /// a third.
    Two { own: [usize; 2], at: usize },
}

struct Layer {
    d: f64,
    /// For each face, edge and corner of the picked ones what it became.
    faces: Vec<usize>,
    edges: Vec<usize>,
    spots: Vec<Spot>,
    /// The parameter of an open edge at which its moved one ends, where that is not its own end.
    trims: FxMap<(usize, usize), f64>,
    /// Between the places of a corner: the edges in the two groups' faces, from the own place to the shared one.
    links: FxMap<usize, [usize; 2]>,
}

/// The solid while it is made. Loops are given as seen from outside the solid.
struct Made {
    g: GBrep,
    scale: f64,
    tol: f64,
}

impl Made {
    fn vert(&mut self, p: P3) -> usize {
        self.g.verts.push(GVert { p, tol: self.tol });
        self.g.verts.len() - 1
    }
    fn edge(&mut self, c: Curve, t0: f64, t1: f64, v0: usize, v1: usize) -> usize {
        self.g.edges.push(GEdge { curve: Some(c), t0, t1, v0, v1, tol: 1e-7, pcs: Vec::new().into() });
        self.g.edges.len() - 1
    }
    /// The straight edge between two corners, one that is there already or a new one, and whether it
    /// runs from a to b.
    fn line(&mut self, a: usize, b: usize, from: usize) -> R<(usize, bool)> {
        for (k, e) in self.g.edges.iter().enumerate().skip(from) {
            if matches!(e.curve, Some(Curve::Line { .. })) && ((e.v0, e.v1) == (a, b) || (e.v0, e.v1) == (b, a)) {
                return Ok((k, e.v0 == a));
            }
        }
        let (p, q) = (self.g.verts[a].p, self.g.verts[b].p);
        let l = dist(p, q);
        if !(l > 10.0 * self.tol) {
            return Err("thicken: a side shrinks to nothing".into());
        }
        Ok((self.edge(Curve::Line { p, d: mul(sub(q, p), 1.0 / l) }, 0.0, l, a, b), true))
    }
    /// The parameters on s of the curve's point at t1, going there from t0 with parameters uv.
    fn walk(s: &Surface, c: &Curve, t0: f64, t1: f64, mut uv: P2) -> P2 {
        for k in 1..=16 {
            uv = s.invert(c.at(t0 + (t1 - t0) * k as f64 / 16.0), Some(uv));
        }
        uv
    }
    /// A wall with its loops; `start`: the parameters at which the first one begins.
    fn face(&mut self, surf: Surface, rev: bool, mut wires: Vec<Vec<(usize, bool)>>, start: Option<P2>) -> R<usize> {
        let fi = self.g.faces.len();
        if rev {
            for w in &mut wires {
                w.reverse();
                w.iter_mut().for_each(|u| u.1 = !u.1);
            }
        }
        if !matches!(surf, Surface::Plane(_)) {
            for w in &wires {
                // The loop's first edge is the last one when it runs the other way: from its end back.
                let mut cur = start;
                let order: Vec<(usize, bool)> = if rev { w.iter().rev().copied().collect() } else { w.clone() };
                let first = cur;
                for (e, fw) in order {
                    let ed = &self.g.edges[e];
                    let c = ed.curve.as_ref().ok_or("thicken: a wall that ends in a point")?;
                    let ahead = fw != rev;
                    let (ta, tb) = if ahead { (ed.t0, ed.t1) } else { (ed.t1, ed.t0) };
                    let a = surf.invert(c.at(ta), cur);
                    let at0 = if ahead { a } else { Self::walk(&surf, c, ta, tb, a) };
                    let (pc, dev) = pcurve(c, ed.t0, ed.t1, &surf, 1e-9 * self.scale, Some(at0));
                    if !(dev < 1e-3 * self.scale) {
                        return Err("thicken: an edge that is not on its wall".into());
                    }
                    cur = Some(pc.at(tb));
                    let ed = &mut self.g.edges[e];
                    match ed.pcs.iter_mut().find(|x| x.0 == fi) {
                        None => ed.pcs.push((fi, pc, None)),
                        // A seam: the curve of the use along the edge comes first.
                        Some(x) if fw => (x.1, x.2) = (pc, Some(x.1.clone())),
                        Some(x) => x.2 = Some(pc),
                    }
                }
                if let (Some(a), Some(b)) = (first, cur) {
                    let (pa, pb) = (surf.at(a[0], a[1]), surf.at(b[0], b[1]));
                    let round = |k: usize, w: Option<f64>| w.is_some_and(|w| (a[k] - b[k]).abs() > 0.5 * w);
                    if dist(pa, pb) > 1e-4 * self.scale || round(0, surf.uperiod()) || round(1, surf.vperiod()) {
                        return Err("thicken: a wall that does not close".into());
                    }
                }
            }
        }
        self.g.faces.push(GFace { surf, rev, wires: wires.into(), tol: 1e-7, tag: 0 });
        Ok(fi)
    }
}

impl Base {
    fn new(g: GBrep, scale: f64) -> R<Base> {
        let uses = crate::gshell::edge_faces(&g);
        let mut kinds = Vec::with_capacity(g.edges.len());
        for (e, ed) in g.edges.iter().enumerate() {
            kinds.push(match uses[e].len() {
                1 => Kind::Seam,
                2 => meets(&g, ed, &uses[e])?,
                _ => return Err("thicken: an edge with more than two faces".into()),
            });
            if ed.curve.is_some() && !(ed.t1 > ed.t0) {
                return Err("thicken: an edge that runs backwards".into());
            }
        }
        let mut places: Vec<Place> = (0..g.verts.len()).map(|_| Place { groups: Vec::new(), sharp: Vec::new(), smooth: Vec::new(), open: Vec::new() }).collect();
        for (e, ed) in g.edges.iter().enumerate() {
            for (end, v) in [ed.v0, ed.v1].into_iter().enumerate() {
                let p = &mut places[v];
                for &(f, _) in &uses[e] {
                    if !p.groups.iter().flatten().any(|&x| x == f) {
                        p.groups.push(vec![f]);
                    }
                }
                if ed.curve.is_none() {
                    continue;
                }
                if uses[e].len() == 1 {
                    p.open.push((e, end));
                    continue;
                }
                let list = if matches!(kinds[e], Kind::Convex | Kind::Concave) { &mut p.sharp } else { &mut p.smooth };
                if !list.contains(&e) {
                    list.push(e);
                }
            }
        }
        for p in &mut places {
            for &e in &p.smooth {
                let at = |f: usize| p.groups.iter().position(|x| x.contains(&f)).unwrap();
                let (a, b) = (at(uses[e][0].0), at(uses[e][1].0));
                if a != b {
                    let more = p.groups.remove(a.max(b));
                    p.groups[a.min(b)].extend(more);
                }
            }
        }
        Ok(Base { g, scale, tol: (1e-9 * scale).max(1e-7), uses, kinds, places })
    }

    /// What a moved smooth edge may be off the faces it joins: they meet at a small angle.
    fn slack(&self, e: usize, d: f64) -> f64 { self.tol + self.g.edges[e].tol + 6e-5 * d.abs() }

    /// The faces moved by d, with their edges and corners. `inner`: the solid lies on the outer side of them.
    fn layer(&self, m: &mut Made, d: f64, inner: bool) -> R<Layer> {
        let g = &self.g;
        let first = m.g.faces.len();
        let faces: Vec<usize> = (0..g.faces.len()).map(|f| first + f).collect();
        let surfs = g.faces.iter().map(|f| self.moved(f, d)).collect::<R<Vec<_>>>()?;
        for (f, s) in g.faces.iter().zip(&surfs) {
            // The outer side of a layer looks away from the solid between the two.
            m.g.faces.push(GFace { surf: s.clone(), rev: f.rev ^ inner, wires: Vec::new().into(), tol: f.tol, tag: if d == 0.0 { f.tag } else { 0 } });
        }
        let mut l = Layer { d, faces, edges: Vec::new(), spots: Vec::new(), trims: FxMap::default(), links: FxMap::default() };
        if d == 0.0 {
            for v in &g.verts {
                m.g.verts.push(v.clone());
                l.spots.push(Spot::One(m.g.verts.len() - 1));
            }
            let v0 = m.g.verts.len() - g.verts.len();
            for ed in &g.edges {
                m.g.edges.push(GEdge { v0: v0 + ed.v0, v1: v0 + ed.v1, pcs: ed.pcs.iter().map(|x| (first + x.0, x.1.clone(), x.2.clone())).collect(), ..ed.clone() });
                l.edges.push(m.g.edges.len() - 1);
            }
        } else {
            for v in 0..g.verts.len() {
                let s = self.spot(m, &mut l, v, &surfs)?;
                l.spots.push(s);
            }
            for e in 0..g.edges.len() {
                let x = self.edge(m, &l, e, &surfs)?;
                l.edges.push(x);
            }
        }
        for (fi, f) in g.faces.iter().enumerate() {
            let mut wires = Vec::new();
            for w in &f.wires {
                let mut out = Vec::new();
                for (i, &(e, fw)) in w.iter().enumerate() {
                    out.push((l.edges[e], fw));
                    let e1 = w[(i + 1) % w.len()].0;
                    let v = if fw { g.edges[e].v1 } else { g.edges[e].v0 };
                    let Some(link) = l.links.get(&v) else { continue };
                    // At a corner in two the way leads from the face's own place to the shared one or back.
                    let k = self.group(v, fi);
                    match (self.places[v].sharp.contains(&e), self.places[v].sharp.contains(&e1)) {
                        (false, true) => out.push((link[k], true)),
                        (true, false) => out.push((link[k], false)),
                        _ => {}
                    }
                }
                wires.push(out);
            }
            m.g.faces[l.faces[fi]].wires = wires.into();
        }
        Ok(l)
    }

    fn group(&self, v: usize, f: usize) -> usize { self.places[v].groups.iter().position(|x| x.contains(&f)).unwrap_or(0) }

    /// The surface of a face moved by d.
    fn moved(&self, f: &GFace, d: f64) -> R<Surface> {
        if d == 0.0 {
            return Ok(f.surf.clone());
        }
        let e = f.wires.iter().flatten().find(|u| self.g.edges[u.0].curve.is_some()).ok_or("thicken: a face without edges")?.0;
        let ed = &self.g.edges[e];
        let uv = f.surf.invert(ed.curve.as_ref().unwrap().at(0.5 * (ed.t0 + ed.t1)), None);
        let p = f.surf.at(uv[0], uv[1]);
        let polys = wire_polys(&self.g, f, f64::INFINITY);
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for q in polys.iter().flatten() {
            for k in 0..2 {
                (lo[k], hi[k]) = (lo[k].min(q[k]), hi[k].max(q[k]));
            }
        }
        if !matches!(f.surf, Surface::Plane(_)) && !free(&f.surf) && sdist(&f.surf, p).is_none() {
            return Err("thicken: a face of this kind cannot be moved yet".into());
        }
        let n = n_out(f, p, Some(uv));
        let s = offset_surface(&f.surf, p, n, d, 1e-7 * self.scale, (lo, hi), 1e-10 * self.scale).map_err(own)?;
        if !(off(&s, madd(p, n, d)).abs() < 1e-8 * self.scale) {
            return Err("thicken: a moved face is not where it should be".into());
        }
        // Past the axis the surface turns inside out: the ring's inner side, the cone's other half.
        let folds = match (&f.surf, &s) {
            (Surface::Cone(_, r, a), Surface::Cone(_, q, _)) => {
                let side = |r: f64, v: f64| r + v * a.sin();
                polys.iter().flatten().any(|x| { let y = side(*r, x[1]); y.abs() > self.tol && side(*q, x[1]) * y < 0.0 })
            }
            (Surface::Torus(..), Surface::Torus(_, rr, r)) => (0..=64).any(|k| rr + r * (lo[1] + (hi[1] - lo[1]) * k as f64 / 64.0).cos() < self.tol),
            _ => false,
        };
        if folds { Err("thicken: a face turns inside out when moved".into()) } else { Ok(s) }
    }

    /// The normal of a group of faces at a corner.
    fn normal_at(&self, v: usize, k: usize) -> P3 {
        let p = self.g.verts[v].p;
        let s = self.places[v].groups[k].iter().fold([0.0; 3], |a, &f| {
            let hint = self.corner_uv(v, f);
            add(a, n_out(&self.g.faces[f], p, hint))
        });
        unit(s)
    }

    /// A corner's parameters on one of its faces, where an edge there tells them.
    fn corner_uv(&self, v: usize, f: usize) -> Option<P2> {
        self.g.faces[f].wires.iter().flatten().find_map(|&(e, _)| {
            let ed = &self.g.edges[e];
            let pc = &ed.pcs.iter().find(|x| x.0 == f)?.1;
            if ed.v0 == v { Some(pc.at(ed.t0)) } else if ed.v1 == v { Some(pc.at(ed.t1)) } else { None }
        })
    }

    fn end(&self, e: usize, v: usize) -> f64 { let ed = &self.g.edges[e]; if ed.v0 == v { ed.t0 } else { ed.t1 } }

    fn along(&self, e: usize, d: f64) -> R<Moved<'_>> {
        let u = &self.uses[e];
        Moved::new(&self.g, e, [u[0].0, u[u.len() - 1].0], d).map_err(own)
    }

    /// Where a corner goes when the faces move by d.
    fn spot(&self, m: &mut Made, l: &mut Layer, v: usize, surfs: &[Surface]) -> R<Spot> {
        let (g, pl, p, d) = (&self.g, &self.places[v], self.g.verts[v].p, l.d);
        if pl.groups.is_empty() {
            return Err("thicken: a corner without faces".into());
        }
        if !matches!(pl.open.len(), 0 | 2) {
            return Err("thicken: a face that touches itself in a corner".into());
        }
        let points = g.edges.iter().any(|e| e.curve.is_none() && e.v0 == v);
        if points && pl.groups.iter().flatten().any(|&f| matches!(g.faces[f].surf, Surface::Cone(..))) {
            // The tip of a cone moves along its axis.
            if !pl.open.is_empty() || pl.groups.len() != 1 {
                return Err("thicken: an open edge at the tip of a cone".into());
            }
            let tip = |s: &Surface| if let Surface::Cone(a, r, ang) = s { Some(madd(a.o, a.z, -r / ang.tan())) } else { None };
            let q = pl.groups[0].iter().map(|&f| tip(&surfs[f])).collect::<Option<Vec<_>>>().ok_or("thicken: another face at the tip of a cone")?;
            if q.iter().any(|x| dist(*x, q[0]) > self.tol) {
                return Err("thicken: cones of different tips meet".into());
            }
            return Ok(Spot::One(m.vert(q[0])));
        }
        if let [_] = pl.groups.as_slice() {
            if !pl.sharp.is_empty() {
                return Err("thicken: a sharp edge that fades out".into());
            }
            // Smooth all round: straight up.
            let q = madd(p, self.normal_at(v, 0), d);
            let most = pl.smooth.iter().map(|&e| self.slack(e, d)).fold(self.tol + g.verts[v].tol, f64::max);
            if pl.groups[0].iter().any(|&f| !(off(&surfs[f], q).abs() <= most)) {
                return Err("thicken: smooth faces part at a corner".into());
            }
            return Ok(Spot::One(m.vert(q)));
        }
        if pl.open.is_empty() {
            return Ok(Spot::One(m.vert(self.inner_corner(v, d, surfs)?)));
        }
        let ([s], 2) = (pl.sharp.as_slice(), pl.groups.len()) else {
            return Err("thicken: more than one sharp edge ends in a corner of the border".into());
        };
        // One sharp edge runs out at the border.
        let s = *s;
        let sides = [self.uses[s][0].0, self.uses[s][1].0];
        let k0 = self.group(v, sides[0]);
        let (fa, fb) = if k0 == 0 { (sides[0], sides[1]) } else { (sides[1], sides[0]) };
        if let Some((q, trims)) = self.in_line(v, d, [fa, fb], surfs)? {
            trims.into_iter().for_each(|(e, end, t)| { l.trims.insert((e, end), t); });
            return Ok(Spot::One(m.vert(q)));
        }
        if (self.kinds[s] == Kind::Convex) != (d > 0.0) {
            return Err("thicken: walls that cross on the inside of a corner".into());
        }
        let tan = unit(g.edges[s].curve.as_ref().unwrap().d1(self.end(s, v)).1);
        let n = [self.normal_at(v, 0), self.normal_at(v, 1)];
        // The flat face between the walls must have room: no border edge may run out over the edge's side.
        let back = if g.edges[s].v0 == v { tan } else { mul(tan, -1.0) };
        for &(e, end) in &pl.open {
            let ed = &g.edges[e];
            let u = mul(unit(ed.curve.as_ref().unwrap().d1(if end == 0 { ed.t0 } else { ed.t1 }).1), if end == 0 { 1.0 } else { -1.0 });
            let k = self.group(v, self.uses[e][0].0);
            // Straight across the edge, out of the group's face.
            let out = cross(n[k], back);
            let out = mul(out, dot(out, n[1 - k]).signum() * d.signum());
            if dot(u, out) > 1e-6 && dot(u, back) > -0.02 {
                return Err("thicken: walls that cross at the end of a corner".into());
            }
        }
        let c = 1.0 + dot(n[0], n[1]);
        if c < 0.02 {
            return Err("thicken: faces that meet in an edge like a knife's".into());
        }
        let guess = madd(p, add(n[0], n[1]), d / c);
        let cons = [Con::Surf(&surfs[fa]), Con::Surf(&surfs[fb]), Con::Plane(p, tan)];
        let (q, _) = solve_point(&cons, guess, self.scale).filter(|x| x.1 > 1e-10 && dist(x.0, p) < 20.0 * d.abs()).ok_or("thicken: a moved corner is not found")?;
        let own = [0, 1].map(|k| madd(p, n[k], d));
        let at = m.vert(q);
        let own_v = own.map(|x| m.vert(x));
        let mut link = [0; 2];
        for (k, f) in [fa, fb].into_iter().enumerate() {
            let hint = self.corner_uv(v, f);
            link[k] = self.link(m, &surfs[f], l.faces[f], (p, tan), [own_v[k], at], hint)?;
        }
        l.links.insert(v, link);
        Ok(Spot::Two { own: own_v, at })
    }

    /// The corner inside the picked faces where some of them meet at an angle.
    fn inner_corner(&self, v: usize, d: f64, surfs: &[Surface]) -> R<P3> {
        let (g, pl, p) = (&self.g, &self.places[v], self.g.verts[v].p);
        let all: Vec<usize> = pl.groups.concat();
        let ns: Vec<P3> = all.iter().map(|&f| n_out(&g.faces[f], p, self.corner_uv(v, f))).collect();
        let near = |q: &P3, lim: f64| all.iter().all(|&f| off(&surfs[f], *q).abs() <= lim) && dist(*q, p) < 20.0 * d.abs();
        // A smooth edge there ends at another face: its moved one does at the moved face.
        for &e in &pl.smooth {
            let k = self.group(v, self.uses[e][0].0);
            let n = self.normal_at(v, k);
            let Some(i) = (0..all.len()).filter(|&i| !pl.groups[k].contains(&all[i])).min_by(|a, b| dot(ns[*a], n).abs().total_cmp(&dot(ns[*b], n).abs())) else { continue };
            let m = self.along(e, d)?;
            let ed = &g.edges[e];
            let q = m.meet(self.end(e, v), ed.t1 - ed.t0, |q| off(&surfs[all[i]], q), 1e-11 * self.scale).map(|t| m.at(t));
            if let Some(q) = q.filter(|q| near(q, self.slack(e, d))) {
                return Ok(q);
            }
        }
        let mut cons: Vec<Con> = all.iter().map(|&f| Con::Surf(&surfs[f])).collect();
        // A corner that only divides an edge between two faces, or where a ring begins.
        let tan = |e: usize| unit(g.edges[e].curve.as_ref().unwrap().d1(self.end(e, v)).1);
        if all.len() == 2 && pl.smooth.is_empty() && pl.sharp.iter().all(|&e| dot(tan(e), tan(pl.sharp[0])).abs() > 1.0 - 1e-6) {
            cons.push(Con::Plane(p, tan(pl.sharp[0])));
        }
        let guess = ns.iter().fold(p, |a, n| madd(a, *n, d / ns.len() as f64));
        let (q, c) = solve_point(&cons, guess, self.scale).ok_or("thicken: the moved faces have no common corner")?;
        if c < 1e-10 || !near(&q, 1e-8 * self.scale) {
            return Err("thicken: the moved faces have no common corner".into());
        }
        Ok(q)
    }

    /// The moved corner where the walls of the two faces go on in each other or meet in a straight
    /// line, with the parameters at which the moved border edges end there.
    #[allow(clippy::type_complexity)]
    fn in_line(&self, v: usize, d: f64, f: [usize; 2], surfs: &[Surface]) -> R<Option<(P3, [(usize, usize, f64); 2])>> {
        let pl = &self.places[v];
        let p = self.g.verts[v].p;
        let mut found = Vec::new();
        for k in 0..2 {
            let Some(&(e, end)) = pl.open.iter().find(|x| self.uses[x.0][0].0 == f[k]) else { return Ok(None) };
            let ed = &self.g.edges[e];
            let m = self.along(e, d)?;
            let t = if end == 0 { ed.t0 } else { ed.t1 };
            let Some(t) = m.meet(t, ed.t1 - ed.t0, |q| off(&surfs[f[1 - k]], q), 1e-11 * self.scale) else { return Ok(None) };
            found.push((m.at(t), (e, end, t)));
        }
        let (q, near) = (found[0].0, 2.0 * self.tol);
        if dist(q, found[1].0) > near || dist(q, p) > 20.0 * d.abs() {
            return Ok(None);
        }
        // The line up to it lies in both walls: below its places are points of the edges.
        for x in [0.25, 0.5, 0.75] {
            let w = madd(p, sub(q, p), x);
            for k in 0..2 {
                let s = &self.g.faces[f[k]].surf;
                let uv = s.invert(w, self.corner_uv(v, f[k]));
                let foot = s.at(uv[0], uv[1]);
                let (e, _, t) = found[k].1;
                let c = self.g.edges[e].curve.as_ref().unwrap();
                if dist(c.at(c.project(foot, Some(t))), foot) > near || len(cross(unit(sub(w, foot)), normal(s, uv))) > 1e-6 {
                    return Ok(None);
                }
            }
        }
        Ok(Some((q, [found[0].1, found[1].1])))
    }

    /// The edge in a moved face, across the end of a sharp edge, from the face's own corner to the shared one.
    fn link(&self, m: &mut Made, s: &Surface, face: usize, plane: (P3, P3), v: [usize; 2], hint: Option<P2>) -> R<usize> {
        let (a, b) = (m.g.verts[v[0]].p, m.g.verts[v[1]].p);
        let l = dist(a, b);
        if !(l > 10.0 * self.tol) {
            return Err("thicken: a moved corner without width".into());
        }
        let x = mul(sub(b, a), 1.0 / l);
        let mut qs = vec![a];
        for k in 1..16 {
            let g = madd(a, x, l * k as f64 / 16.0);
            qs.push(solve_point(&[Con::Surf(s), Con::Plane(plane.0, plane.1), Con::Plane(g, x)], g, self.scale).ok_or("thicken: a moved face ends before its corner")?.0);
        }
        qs.push(b);
        let e = if qs.iter().all(|q| len(cross(sub(*q, a), x)) < 1e-10 * self.scale) {
            m.edge(Curve::Line { p: a, d: x }, 0.0, l, v[0], v[1])
        } else if let Some((c, t1)) = arc(&qs, plane.1, 1e-10 * self.scale) {
            m.edge(c, 0.0, t1, v[0], v[1])
        } else {
            let flat = Surface::Plane(Ax::new(plane.0, plane.1, None));
            let mut near = hint;
            let xs = qs.iter().enumerate().map(|(k, &q)| {
                let ua = s.invert(q, near);
                near = Some(ua);
                let t = unit(cross(normal(s, ua), plane.1));
                let ahead = sub(qs[(k + 1).min(16)], qs[k.saturating_sub(1)]);
                crate::gbool::XS { p: q, ua, ub: flat.invert(q, None), d: mul(t, dot(t, ahead).signum()) }
            }).collect();
            let c = crate::gbool::build_edge(s, &flat, xs, 1e-7_f64.max(1e-10 * self.scale), self.scale).map_err(own)?;
            m.edge(c.curve, 0.0, c.t1, v[0], v[1])
        };
        if !matches!(s, Surface::Plane(_)) {
            let ed = &m.g.edges[e];
            let c = ed.curve.as_ref().unwrap();
            let uv = s.invert(a, hint);
            let pc = pcurve(c, ed.t0, ed.t1, s, 1e-9 * self.scale, Some(uv)).0;
            m.g.edges[e].pcs.push((face, pc, None));
        }
        Ok(e)
    }

    /// The corner in which an edge ends in a layer.
    fn corner(&self, l: &Layer, e: usize, v: usize) -> usize {
        match &l.spots[v] {
            Spot::One(x) => *x,
            Spot::Two { at, .. } if self.places[v].sharp.contains(&e) => *at,
            Spot::Two { own, .. } => own[self.group(v, self.uses[e][0].0)],
        }
    }

    /// An edge moved with its faces.
    fn edge(&self, m: &mut Made, l: &Layer, e: usize, surfs: &[Surface]) -> R<usize> {
        let (g, d) = (&self.g, l.d);
        let ed = &g.edges[e];
        let ends = [self.corner(l, e, ed.v0), self.corner(l, e, ed.v1)];
        let at = ends.map(|v| m.g.verts[v].p);
        let Some(c) = &ed.curve else {
            // A point in which a face comes together stays one.
            let (f, pc, _) = ed.pcs.first().ok_or("thicken: a point without parameters")?;
            let s = &surfs[*f];
            let pc = if free(s) { pc.clone() } else { pc.shifted(0.0, s.invert(at[0], Some(pc.at(ed.t0)))[1] - pc.at(ed.t0)[1]) };
            if (0..=8).any(|k| { let uv = pc.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0); !(dist(s.at(uv[0], uv[1]), at[0]) <= self.slack(e, d)) }) {
                return Err("thicken: the point of a face opens up when moved".into());
            }
            m.g.edges.push(GEdge { curve: None, t0: ed.t0, t1: ed.t1, v0: ends[0], v1: ends[1], tol: ed.tol, pcs: vec![(l.faces[*f], pc, None)].into() });
            return Ok(m.g.edges.len() - 1);
        };
        let (l0, u) = (ed.t1 - ed.t0, &self.uses[e]);
        let mut known: Option<[PCurve; 2]> = None;
        let mut tol = self.tol;
        let (c, t0, t1) = if u.len() == 1 || matches!(self.kinds[e], Kind::Seam | Kind::Tangent) {
            let w = self.along(e, d)?;
            // Where it ends at a moved face, or runs straight up from its old end.
            let t = [(ed.v0, ed.t0, 0), (ed.v1, ed.t1, 1)].map(|(v, t, end)| {
                let straight = matches!(l.spots[v], Spot::Two { .. }) || self.places[v].groups.len() == 1;
                l.trims.get(&(e, end)).copied().unwrap_or_else(|| if straight || ed.v0 == ed.v1 { t } else { w.nearest(t, l0, at[end]) })
            });
            if !(t[1] - t[0] > 1e-3 * l0) {
                return Err("thicken: an edge shrinks to nothing when moved".into());
            }
            tol = tol.max(ed.tol);
            // With one normal all along it is the same curve elsewhere.
            let n = [0.0, 0.13, 0.37, 0.5, 0.71, 0.89, 1.0].map(|x| sub(w.at(ed.t0 + l0 * x), c.at(ed.t0 + l0 * x)));
            if n.iter().all(|x| dist(*x, n[3]) < 1e-11 * self.scale) && u.iter().all(|x| matches!(g.faces[x.0].surf, Surface::Plane(_))) {
                (c.mapped(&|p| add(p, n[3]), &|x| x), t[0], t[1])
            } else {
                w.curve(t[0], t[1], self.tol).map_err(own)?
            }
        } else {
            let f = [u[0].0, u[1].0];
            let s = [&surfs[f[0]], &surfs[f[1]]];
            let mut qs = vec![at[0]];
            for k in 1..8 {
                let (p, tan) = c.d1(ed.t0 + l0 * k as f64 / 8.0);
                let n = f.map(|f| n_out(&g.faces[f], p, None));
                let guess = madd(p, add(n[0], n[1]), d / (1.0 + dot(n[0], n[1])).max(0.02));
                qs.push(solve_point(&[Con::Surf(s[0]), Con::Surf(s[1]), Con::Plane(p, unit(tan))], guess, self.scale).ok_or("thicken: a moved edge is not found")?.0);
            }
            qs.push(at[1]);
            let plain = match c {
                Curve::Line { d: x, .. } if ed.v0 != ed.v1 => {
                    let l = dist(at[0], at[1]);
                    if dot(sub(at[1], at[0]), *x) < 10.0 * self.tol {
                        return Err("thicken: an edge shrinks to nothing when moved".into());
                    }
                    let y = mul(sub(at[1], at[0]), 1.0 / l);
                    qs.iter().all(|q| len(cross(sub(*q, at[0]), y)) < self.tol).then_some((Curve::Line { p: at[0], d: y }, 0.0, l))
                }
                Curve::Circle { ax, .. } => {
                    let o = madd(ax.o, ax.z, dot(sub(qs[4], ax.o), ax.z));
                    let r = dist(qs[4], o);
                    if r > 10.0 * self.tol && qs.iter().all(|q| dot(sub(*q, o), ax.z).abs() < self.tol && (dist(*q, o) - r).abs() < self.tol) {
                        let c = Curve::Circle { ax: Ax { o, ..*ax }, r };
                        let t0 = c.project(at[0], Some(ed.t0));
                        let t1 = if ed.v0 == ed.v1 { t0 + l0 } else { c.project(at[1], Some(ed.t1)) };
                        if !(t1 - t0 > 1e-6) || dot(sub(qs[4], o), sub(c.at(0.5 * (ed.t0 + ed.t1)), o)) <= 0.0 {
                            return Err("thicken: an edge shrinks to nothing when moved".into());
                        }
                        Some((c, t0, t1))
                    } else {
                        None
                    }
                }
                _ => None,
            };
            match plain {
                Some(x) => x,
                None => {
                    let (c, t1, pcs, dev) = moved_section(g, e, f, s, [d, d], at, self.tol, self.scale).map_err(own)?;
                    known = Some(pcs);
                    tol = tol.max(1.1 * dev);
                    (c, 0.0, t1)
                }
            }
        };
        let mut pcs = Vec::new();
        for (f, pc, twin) in &ed.pcs {
            if matches!(surfs[*f], Surface::Plane(_)) {
                continue;
            }
            if let Some(k) = known.as_ref() {
                pcs.push((l.faces[*f], k[(u[0].0 != *f) as usize].clone(), None));
                continue;
            }
            let start = pc.at(ed.t0);
            let new = pcurve(&c, t0, t1, &surfs[*f], 1e-9 * self.scale, Some(start)).0;
            let twin = twin.as_ref().map(|p| { let a = p.at(ed.t0); new.shifted(a[0] - start[0], a[1] - start[1]) });
            pcs.push((l.faces[*f], new, twin));
        }
        let x = m.edge(c, t0, t1, ends[0], ends[1]);
        (m.g.edges[x].tol, m.g.edges[x].pcs) = (tol, pcs.into());
        Ok(x)
    }

    /// The way up from the lower to the upper layer at a corner, for the walls of a face there.
    fn up(&self, m: &mut Made, lo: &Layer, hi: &Layer, v: usize, f: usize, foot: &mut FxMap<usize, usize>, from: usize) -> R<Vec<(usize, bool)>> {
        let at = |l: &Layer| match &l.spots[v] {
            Spot::One(x) => *x,
            Spot::Two { own, .. } => own[self.group(v, f)],
        };
        let (a, b) = (at(lo), at(hi));
        // At a sharp edge's end the way may bend in the corner itself.
        if self.places[v].groups.len() > 1 && lo.d != 0.0 && hi.d != 0.0 {
            let c = *foot.entry(v).or_insert_with(|| m.vert(self.g.verts[v].p));
            return Ok(vec![m.line(a, c, from)?, m.line(c, b, from)?]);
        }
        Ok(vec![m.line(a, b, from)?])
    }

    /// The walls along the open edges and the flat faces at the ends of sharp ones.
    fn sides(&self, m: &mut Made, lo: &Layer, hi: &Layer) -> R<()> {
        let g = &self.g;
        let from = m.g.edges.len();
        let mut foot = FxMap::default();
        for e in 0..g.edges.len() {
            let (ed, &[(f, fw)]) = (&g.edges[e], self.uses[e].as_slice()) else { continue };
            if ed.curve.is_none() {
                continue;
            }
            // Seen from outside, the edge below runs as in the lower layer's face turned over.
            let ahead = fw ^ g.faces[f].rev;
            let (surf, out) = self.wall(lo, hi, e, f, fw)?;
            let (below, above) = (lo.edges[e], hi.edges[e]);
            let ring = ed.v0 == ed.v1;
            let flat = matches!(surf, Surface::Plane(_));
            if ring && flat {
                let mut w = vec![vec![(below, ahead)], vec![(above, !ahead)]];
                let size = |g: &GBrep, e: usize| crate::gextent::edge_length(&g.edges[e]);
                if size(&m.g, above) > size(&m.g, below) {
                    w.swap(0, 1);
                }
                m.face(surf, false, w, None)?;
                continue;
            }
            let mut w = vec![(below, ahead)];
            let (v0, v1) = if ahead { (ed.v0, ed.v1) } else { (ed.v1, ed.v0) };
            w.extend(self.up(m, lo, hi, v1, f, &mut foot, from)?);
            w.push((above, !ahead));
            w.extend(self.up(m, lo, hi, v0, f, &mut foot, from)?.into_iter().rev().map(|(e, x)| (e, !x)));
            let (p, uv) = {
                let x = &m.g.edges[below];
                let c = x.curve.as_ref().unwrap();
                let t = 0.5 * (x.t0 + x.t1);
                let uv = surf.invert(c.at(t), None);
                (c.at(t), Made::walk(&surf, c, t, if ahead { x.t0 } else { x.t1 }, uv))
            };
            let mid = surf.invert(p, None);
            let rev = dot(normal(&surf, mid), out) < 0.0;
            m.face(surf, rev, vec![w], Some(uv))?;
        }
        // Between the walls of a corner in two.
        for l in [lo, hi] {
            for (&v, link) in &l.links {
                let Spot::Two { own, at } = &l.spots[v] else { continue };
                let foot = match &(if l.d == lo.d { hi } else { lo }).spots[v] {
                    Spot::One(x) if lo.d == 0.0 || hi.d == 0.0 => *x,
                    _ => *foot.get(&v).ok_or("thicken: a corner without walls")?,
                };
                let s = self.places[v].sharp[0];
                let fa = self.uses[s].iter().find(|u| self.group(v, u.0) == 0).unwrap().0;
                // Which way the edge from the first own place to the shared one runs in the moved face, seen from outside.
                let of = &m.g.faces[l.faces[fa]];
                let u = of.wires.iter().flatten().find(|u| u.0 == link[0]).ok_or("thicken: a corner's edge is lost")?;
                let runs = u.1 ^ of.rev;
                // Round it: foot, first place, shared one, second place.
                let mut w = vec![m.line(foot, own[0], from)?, (link[0], true), (link[1], false), m.line(own[1], foot, from)?];
                let mut ps = [foot, own[0], *at, own[1]].map(|v| m.g.verts[v].p).to_vec();
                if runs {
                    w.reverse();
                    w.iter_mut().for_each(|u| u.1 = !u.1);
                    ps.reverse();
                }
                let n = (0..4).fold([0.0; 3], |a, i| add(a, cross(sub(ps[i], ps[0]), sub(ps[(i + 1) % 4], ps[0]))));
                let tan = unit(g.edges[s].curve.as_ref().unwrap().d1(self.end(s, v)).1);
                m.face(Surface::Plane(Ax::new(ps[0], mul(tan, dot(tan, n).signum()), None)), false, vec![w], None)?;
            }
        }
        Ok(())
    }

    /// The wall along an open edge, and the way out of the solid there.
    fn wall(&self, lo: &Layer, hi: &Layer, e: usize, f: usize, fw: bool) -> R<(Surface, P3)> {
        let g = &self.g;
        let ed = &g.edges[e];
        let c = ed.curve.as_ref().unwrap();
        let face = &g.faces[f];
        // As far as the longer of its two edges reaches.
        let mut r = [ed.t0, ed.t1];
        for l in [lo, hi] {
            for end in 0..2 {
                if let Some(&t) = l.trims.get(&(e, end)) {
                    r[end] = if end == 0 { r[0].min(t) } else { r[1].max(t) };
                }
            }
        }
        let (at0, up) = (self.along(e, 0.0)?, self.along(e, 1.0)?);
        let at = |t: f64| { let p = at0.at(t); (p, sub(up.at(t), p)) };
        let n = 12;
        let ps: Vec<(P3, P3)> = (0..=n).map(|k| at(r[0] + (r[1] - r[0]) * k as f64 / n as f64)).collect();
        let tm = 0.5 * (ed.t0 + ed.t1);
        let (pm, nm) = at(tm);
        // The solid lies to the left of the edge on its face.
        let t = mul(unit(c.d1(tm).1), if fw ^ face.rev { 1.0 } else { -1.0 });
        let out = unit(cross(t, nm));
        let tol = 1e-10 * self.scale.max(1.0);
        if ps.iter().all(|(p, n)| dot(sub(*p, pm), out).abs() < tol && dot(*n, out).abs() < 1e-9) {
            return Ok((Surface::Plane(Ax::new(pm, out, Some(t))), out));
        }
        if let Curve::Circle { ax, r: rad } = c {
            let of = |(p, n): &(P3, P3)| { let x = unit(sub(*p, ax.o)); (dot(*n, x), dot(*n, ax.z), dist(*p, madd(ax.o, x, *rad))) };
            let (a, b, _) = of(&ps[0]);
            if ps.iter().all(|x| { let y = of(x); (y.0 - a).abs() < 1e-9 && (y.1 - b).abs() < 1e-9 && y.2 < self.tol && (y.0.hypot(y.1) - 1.0).abs() < 1e-9 }) {
                if a.abs() < 1e-9 {
                    return Ok((Surface::Cyl(Ax::new(ax.o, mul(ax.z, b.signum()), Some(ax.x)), *rad), out));
                }
                // Its lines meet on the axis; a cone opens towards its own z.
                if [lo.d, hi.d].iter().any(|d| rad + a * d < self.tol) {
                    return Err("thicken: a wall runs together in a point".into());
                }
                let z = mul(ax.z, (a * b).signum());
                return Ok((Surface::Cone(Ax::new(ax.o, z, Some(ax.x)), *rad, (a.abs() / b.abs()).atan()), out));
            }
        }
        if matches!(c, Curve::Nurbs(_)) && ps.iter().all(|x| dist(x.1, nm) < 1e-10) && r == [ed.t0, ed.t1] {
            return Ok((Surface::Extrusion(Box::new(c.clone()), nm), out));
        }
        let breaks = match c {
            Curve::Nurbs(n) => { let (x, m) = n.kn.distinct(); x.into_iter().zip(m).map(|(x, m)| (x, n.kn.deg.saturating_sub(m))).collect() }
            _ => Vec::new(),
        };
        let point = |t: f64, v: f64| { let (p, n) = at(t); madd(p, n, v) };
        let s = fit(&point, [breaks, Vec::new()], [r, [lo.d, hi.d]], self.tol, &|_, _, _| Ok(())).map_err(own)?;
        Ok((Surface::Nurbs(Shared::new(s)), out))
    }
}

/// How two faces meet along an edge, the same way all along it.
fn meets(g: &GBrep, ed: &GEdge, uses: &[(usize, bool)]) -> R<Kind> {
    if uses[0].0 == uses[1].0 {
        return Ok(Kind::Seam);
    }
    let Some(c) = &ed.curve else { return Err("thicken: faces that meet in a point only".into()) };
    let mut found = None;
    for x in [0.02, 0.25, 0.5, 0.75, 0.98] {
        let t = ed.t0 + (ed.t1 - ed.t0) * x;
        let (p, tan) = c.d1(t);
        let mut n = [[0.0; 3]; 2];
        let mut into = [0.0; 3];
        for (k, &(f, fw)) in uses.iter().enumerate() {
            let face = &g.faces[f];
            let hint = ed.pcs.iter().find(|x| x.0 == f).map(|x| x.1.at(t));
            let s = normal(&face.surf, face.surf.invert(p, hint));
            if k == 0 {
                into = cross(s, mul(unit(tan), if fw { 1.0 } else { -1.0 }));
            }
            n[k] = if face.rev { mul(s, -1.0) } else { s };
        }
        let a = len(cross(n[0], n[1]));
        let k = if dot(n[0], n[1]) > 0.0 && a < 5e-5 {
            Kind::Tangent
        } else if dot(n[0], n[1]) < 0.0 && a < 0.02 {
            return Err("thicken: faces that meet in an edge like a knife's".into());
        } else if a < 1.5e-3 {
            return Err("thicken: faces that meet almost smoothly".into());
        } else if dot(into, n[1]) < 0.0 {
            Kind::Convex
        } else {
            Kind::Concave
        };
        if found.is_some_and(|x| x != k) {
            return Err("thicken: an edge that is sharp only in part".into());
        }
        found = Some(k);
    }
    Ok(found.unwrap())
}

/// The arc through the points, in the plane across z, where they lie on one.
fn arc(qs: &[P3], z: P3, tol: f64) -> Option<(Curve, f64)> {
    let n = qs.len() - 1;
    let (a, m, b) = (qs[0], qs[n / 2], qs[n]);
    let (u, w) = (sub(m, a), sub(b, a));
    let k = cross(u, w);
    let kk = dot(k, k);
    if !(kk.sqrt() > 1e-9 * dot(w, w)) {
        return None;
    }
    let o = madd(a, add(mul(cross(k, u), dot(w, w)), mul(cross(w, k), dot(u, u))), 0.5 / kk);
    let r = dist(o, a);
    if !qs.iter().all(|q| (dist(*q, o) - r).abs() < tol) {
        return None;
    }
    // The plane of the three points themselves: a frame must be square whatever they are off by.
    let k = unit(k);
    if len(cross(k, z)) * r > 10.0 * tol {
        return None;
    }
    let z = k;
    let x = unit(sub(a, o));
    let c = Curve::Circle { ax: Ax { o, z, x, y: cross(z, x) }, r };
    let t1 = c.project(b, None);
    Some((c, t1))
}

/// Messages of the shell's helpers, as ours.
fn own(e: String) -> String { e.replacen("shell: ", "thicken: ", 1) }

/// The finished solid: walls that go on in each other joined, tolerances measured, and checked.
/// `layers`: how many of its faces are the moved ones.
fn finish(m: Made, layers: usize, t: f64, d: [f64; 2]) -> R<GBrep> {
    let (scale, tol) = (m.scale, m.tol);
    let mut g = m.g;
    pin_poles(&mut g);
    let most = 20.0 * tol + 6e-5 * d[0].abs().max(d[1].abs());
    tolerances(&mut g, most)?;
    // Every edge joins two faces that run along it in opposite directions.
    let mut runs = vec![[0u32; 2]; g.edges.len()];
    for f in &g.faces {
        for &(e, fw) in f.wires.iter().flatten() {
            runs[e][(fw ^ f.rev) as usize] += 1;
        }
    }
    if let Some(e) = (0..g.edges.len()).find(|&e| if g.edges[e].curve.is_some() { runs[e] != [1, 1] } else { runs[e] != [1, 0] && runs[e] != [0, 1] }) {
        if debug() {
            eprintln!("edge {e} used {:?}: {:?}", runs[e], g.edges[e]);
        }
        return Err("thicken: the solid does not close".into());
    }
    shells(&mut g)?;
    g.fix_tolerances();
    // The moved faces' boundaries still run round them, holes inside.
    for f in 0..layers {
        let polys = wire_polys(&g, &g.faces[f], 0.05 * t);
        if !wires_clear(&polys) || matches!(g.faces[f].surf, Surface::Plane(_)) && strays(&polys) {
            return Err("thicken: the boundaries of a moved face cross".into());
        }
    }
    // No boundary turns back on itself.
    for w in g.faces.iter().flat_map(|f| &f.wires) {
        for (i, &(a, fa)) in w.iter().enumerate() {
            let (b, fb) = w[(i + 1) % w.len()];
            let away = |e: usize, at_end: bool| g.edges[e].curve.as_ref().map(|c| if at_end { mul(unit(c.d1(g.edges[e].t1).1), -1.0) } else { unit(c.d1(g.edges[e].t0).1) });
            if let (true, Some(x), Some(y)) = (a != b, away(a, fa), away(b, !fb)) {
                if dist(x, y) < 1e-6 {
                    return Err("thicken: a boundary that turns back on itself".into());
                }
            }
        }
    }
    let all: Vec<usize> = (0..g.faces.len()).collect();
    let mut pairs = crate::gcheck::near_pairs(&g, &all, &all, 1e-9 * scale);
    pairs.retain(|p| p.0 < p.1);
    let fine = (0.04 * t).min(2e-3 * scale);
    if crate::gcheck::pairs_cross(&g, &pairs, fine).map_err(|e| format!("thicken: {e}"))? {
        return Err("thicken: the solid runs into itself".into());
    }
    let v = crate::gmass::volume(&g).or_else(|| crate::gmass::props(&g).map(|p| p.volume)).ok_or("thicken: a volume that cannot be told")?;
    if !(v > 0.0) {
        return Err("thicken: the solid is inside out".into());
    }
    // Walls of two faces cut off by one plane are one face.
    let (g, _) = crate::gunify::unify_where(&g, &|a, b| a >= layers && b >= layers);
    Ok(g)
}

/// Whether a hole of a flat face has left it, or has outgrown the outer boundary: that runs against
/// the clock about the normal, holes the other way.
fn strays(polys: &[Vec<P2>]) -> bool {
    let size: Vec<f64> = polys.iter().map(|p| (0..p.len()).map(|i| { let (a, b) = (p[i], p[(i + 1) % p.len()]); 0.5 * (a[0] * b[1] - a[1] * b[0]) }).sum()).collect();
    let k = (0..polys.len()).max_by(|&a, &b| size[a].abs().total_cmp(&size[b].abs())).unwrap();
    polys.iter().enumerate().any(|(i, p)| (size[i] > 0.0) != (i == k) || i != k && !p.is_empty() && !poly_in(&polys[k], p[0]))
}

/// The shells of the solid, the outer one first. Closed faces make two.
fn shells(g: &mut GBrep) -> R<()> {
    let n = g.faces.len();
    let mut of = vec![usize::MAX; n];
    let mut by = vec![Vec::new(); g.edges.len()];
    for (f, x) in g.faces.iter().enumerate() {
        x.wires.iter().flatten().for_each(|u| by[u.0].push(f));
    }
    let mut out: Vec<Vec<usize>> = Vec::new();
    for f in 0..n {
        if of[f] != usize::MAX {
            continue;
        }
        of[f] = out.len();
        let mut list = vec![f];
        let mut i = 0;
        while i < list.len() {
            for u in g.faces[list[i]].wires.iter().flatten() {
                for &h in &by[u.0] {
                    if of[h] == usize::MAX {
                        of[h] = out.len();
                        list.push(h);
                    }
                }
            }
            i += 1;
        }
        list.sort_unstable();
        out.push(list);
    }
    if out.len() > 2 {
        return Err("thicken: the solid falls into pieces".into());
    }
    g.shells = out;
    if g.shells.len() == 2 {
        let v = |g: &GBrep, s: usize| crate::gmass::props(&part(g, &g.shells[s])).map(|p| p.volume).ok_or("thicken: a volume that cannot be told");
        let (a, b) = (v(g, 0)?, v(g, 1)?);
        if a < b {
            g.shells.swap(0, 1);
        }
        if !(a.max(b) > 0.0 && a.min(b) < 0.0 && a + b > 0.0) {
            return Err("thicken: closed faces turn inside out when moved".into());
        }
    }
    g.solids = vec![(0..g.shells.len()).collect()];
    Ok(())
}
