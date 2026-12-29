//! A flat face put onto another plane by the space between its old place and the new one.
//!
//! The usual way solves the corners and edges beside a moved face again and needs the solid's
//! arrangement to stay as it is. Here it may change: edges can go, corners come apart, the face
//! can lose or gain neighbours. The space over the face (or below it) between the two planes is
//! divided by the surfaces of all its neighbours, continued. The cells that stand on the face are what
//! comes on, or goes, whatever the walls do further up.
//!
//! That holds as long as every wall of that space starts at an edge of the face. A wall that comes in
//! from elsewhere means that the space meets itself or another part of the arrangement: refused.

use super::*;
use crate::gbool::{BoolOp, boolean, boolean_pair};

/// Closed bodies to divide by: inside is one side of the surface, as far as the ball round `o` goes.
fn body(s: &Surface, o: P3, reach: f64) -> R<GBrep> {
    let along = |a: &Ax| { let h = dot(sub(o, a.o), a.z); (h - reach, h + reach) };
    match s {
        Surface::Cyl(a, r) => {
            let (lo, _) = along(a);
            Ok(crate::gprim::cylinder_brep(madd(a.o, a.z, lo), a.z, a.x, *r, 2.0 * reach))
        }
        Surface::Sphere(a, r) => Ok(crate::gprim::sphere_brep(a.o, a.z, a.x, *r)),
        Surface::Torus(a, major, minor) if major > minor => Ok(crate::gprim::torus_brep(*a, *major, *minor)),
        Surface::Cone(a, r, t) => {
            // The side of its tip on which the surface is.
            let k = t.tan();
            if k.abs() < 1e-6 {
                return no("a wall that is nearly straight");
            }
            let tip = -r / k;
            let (lo, hi) = along(a);
            let end = if k > 0.0 { hi.max(tip + reach) } else { lo.min(tip - reach) };
            let q = |h: f64| [r + k * h, h];
            use crate::gcreate::{Profile, Seg2};
            let l = |a: P2, b: P2| Seg2::Line { a, b };
            let (p0, p1, p2) = ([0.0, tip], q(end), [0.0, end]);
            let ring = if k > 0.0 { vec![l(p0, p1), l(p1, p2), l(p2, p0)] } else { vec![l(p0, p2), l(p2, p1), l(p1, p0)] };
            let p = Profile { o: a.o, n: mul(cross(a.x, a.z), 1.0), x: a.x, loops: vec![ring] };
            crate::gcreate::revolve(&p, a.o, a.z, TAU, 0.0)
        }
        _ => no("a wall of this kind"),
    }
}

/// A point well inside an area with holes.
fn inner(polys: &[Vec<P2>]) -> Option<P2> {
    let (lo, hi) = polys.iter().flatten().fold((f64::INFINITY, f64::NEG_INFINITY), |m, p| (m.0.min(p[1]), m.1.max(p[1])));
    let mut best = (0.0, None);
    for k in 1..24 {
        let y = lo + (hi - lo) * (k as f64 + 0.017) / 24.0;
        let mut x: Vec<f64> = polys.iter().flat_map(|p| (0..p.len()).filter_map(move |i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            ((a[1] > y) != (b[1] > y)).then(|| a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1]))
        })).collect();
        x.sort_by(f64::total_cmp);
        for w in x.chunks_exact(2) {
            if w[1] - w[0] > best.0 {
                best = (w[1] - w[0], Some([0.5 * (w[0] + w[1]), y]));
            }
        }
    }
    best.1
}

fn within(polys: &[Vec<P2>], q: P2) -> bool {
    polys.iter().filter(|p| poly_in(p, q)).count() % 2 == 1
}

/// The face's boundary seen in a plane's frame.
fn outline(g: &GBrep, f: usize, ax: &Ax, dev: f64) -> Vec<Vec<P2>> {
    wire_polys(g, &g.faces[f], dev).iter().map(|w| w.iter().map(|q| crate::gbool::local2(ax, g.faces[f].surf.at(q[0], q[1]))).collect()).collect()
}

struct Job<'a> {
    g: &'a GBrep,
    f: usize,
    /// The old plane, its normal out of the solid.
    base: Ax,
    /// The face's edges with the neighbours there.
    sides: Vec<(usize, Option<usize>, usize)>,
    /// The neighbours' surfaces, each once.
    walls: Vec<Surface>,
    shape: Vec<Vec<P2>>,
    /// Points inside the face.
    spots: Vec<P2>,
    area: f64,
    sz: Size,
}

impl Job<'_> {
    fn height(&self, p: P3) -> f64 {
        dot(sub(p, self.base.o), self.base.z)
    }

    /// The faces of a body that lie in the old plane.
    fn on_base(&self, b: &GBrep) -> Vec<usize> {
        let flat = |f: &GFace| matches!(&f.surf, Surface::Plane(a) if len(cross(a.z, self.base.z)) < 1e-9 && self.height(a.o).abs() < 1e-7 * self.sz.scale);
        (0..b.faces.len()).filter(|&k| flat(&b.faces[k])).collect()
    }

    /// The space on one side of the face, up to the plane `to`, or None where that is on the other.
    fn space(&self, to: &Ax, up: bool, sure: bool) -> R<Option<GBrep>> {
        let s = if up { 1.0 } else { -1.0 };
        let dir = mul(self.base.z, s);
        // Over the whole face and as far beside it as the walls may lean.
        let (lo, hi) = self.shape.iter().flatten().fold(([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]), |m, p| ([m.0[0].min(p[0]), m.0[1].min(p[1])], [m.1[0].max(p[0]), m.1[1].max(p[1])]));
        let high = |x: f64, y: f64| {
            let p = add(self.base.o, add(mul(self.base.x, x), mul(self.base.y, y)));
            dot(sub(to.o, p), to.z) / dot(dir, to.z)
        };
        let most = [lo[0], hi[0]].iter().flat_map(|&x| [lo[1], hi[1]].map(|y| high(x, y))).fold(0.0, f64::max);
        if most < 1e-7 * self.sz.scale {
            return Ok(None);
        }
        let more = 6.0 * most + 0.1 * (hi[0] - lo[0]).max(hi[1] - lo[1]);
        let (lo, hi) = (lo.map(|x| x - more), hi.map(|x| x + more));
        let top = [lo[0], hi[0]].iter().flat_map(|&x| [lo[1], hi[1]].map(|y| high(x, y))).fold(0.0, f64::max) * 1.25 + 1e-3 * more;
        let o = add(self.base.o, add(mul(self.base.x, lo[0]), mul(self.base.y, lo[1])));
        let l = [hi[0] - lo[0], hi[1] - lo[1], top];
        let block = if up {
            crate::gprim::box_brep(o, self.base.x, self.base.y, self.base.z, l)
        } else {
            crate::gprim::box_brep(madd(o, dir, top), self.base.x, self.base.y, self.base.z, l)
        };
        let middle = madd(add(self.base.o, add(mul(self.base.x, 0.5 * (lo[0] + hi[0])), mul(self.base.y, 0.5 * (lo[1] + hi[1])))), dir, 0.5 * top);
        let reach = l[0] + l[1] + l[2];
        let stands = |b: &GBrep| {
            let on = self.on_base(b);
            if on.is_empty() || sure {
                return !on.is_empty();
            }
            on.iter().any(|&k| { let p = outline(b, k, &self.base, 1e-3 * self.sz.scale); self.spots.iter().any(|&q| within(&p, q)) })
        };
        // Up to the new plane first: what is beyond it does not stand on the old one, or on the wrong side.
        let (below, above) = crate::gsplit::split_plane(&block, to.o, to.z)?;
        let mut parts = vec![if up { below } else { above }];
        parts.retain(|p| !p.faces.is_empty() && stands(p));
        for w in &self.walls {
            let mut next = Vec::new();
            for p in &parts {
                let two = match w {
                    Surface::Plane(a) => crate::gsplit::split_plane(p, a.o, a.z)?,
                    _ => boolean_pair(p, &body(w, middle, reach)?, [BoolOp::Common, BoolOp::Cut])?,
                };
                next.extend([two.0, two.1].into_iter().filter(|q| !q.faces.is_empty()).flat_map(|q| solids(&q)).filter(&stands));
            }
            parts = next;
            if parts.len() > 48 {
                return no("too many cells over a face");
            }
        }
        // Those that stand on the face, and all of it.
        let mut area = 0.0;
        let mut kept: Option<GBrep> = None;
        for p in parts {
            let on = self.on_base(&p);
            let &[k] = &on[..] else { return no("a cell that stands on the face twice") };
            let Some(q) = inner(&outline(&p, k, &self.base, 1e-4 * self.sz.scale)) else { continue };
            if !within(&self.shape, q) {
                continue;
            }
            area += crate::gmass::face_props(&p, k).ok_or("face edit: a face without an area")?.area.abs();
            kept = Some(match kept {
                None => p,
                Some(k) => boolean(&k, &p, BoolOp::Fuse)?,
            });
        }
        // A tilted face has space on this side only over a part of it.
        let over = if len(cross(to.z, self.base.z)) < 1e-12 { self.area } else { self.over(to, s)? };
        debug(|| format!("cells {}: stand on {area} of {over}", if up { "over the face" } else { "below it" }));
        if over < 1e-9 * self.area {
            return Ok(None);
        }
        if (area - over).abs() > 1e-6 * self.area {
            return no("the cells do not cover the face");
        }
        Ok(kept)
    }

    /// The part of the face over which the new plane lies on that side: its area.
    fn over(&self, to: &Ax, s: f64) -> R<f64> {
        let alone = crate::gcreate::extrude_face(self.g, self.f, self.sz.scale * 1e-2)?;
        // Cut by the upright plane through the line in which the two planes meet.
        let line = cross(to.z, self.base.z);
        let n = unit(cross(line, self.base.z));
        let w = sub(to.o, self.base.o);
        let slope = dot(n, to.z);
        if slope.abs() < 1e-12 {
            return no("a plane that does not lean");
        }
        // On the old plane, along n, where the new one comes through.
        let o = madd(self.base.o, n, dot(w, to.z) / slope);
        let (a, b) = crate::gsplit::split_plane(&alone, o, n)?;
        // The new plane is over the old one on the side of n where its normal leans back.
        let side = if (slope < 0.0) == (s > 0.0) { b } else { a };
        Ok(self.on_base(&side).iter().filter_map(|&k| crate::gmass::face_props(&side, k)).map(|p| p.area.abs()).sum())
    }

    /// Marks the space's faces by the solid's faces they go on from; its walls have to start at them.
    fn mark(&self, b: GBrep, to: &Ax) -> R<GBrep> {
        // Joined first: cells side by side share walls.
        let tol = 1e-7 * self.sz.scale;
        let on = |s: &Surface, f: &GFace, b: &GBrep| f.wires.iter().flatten().all(|&(e, _)| {
            let ed = &b.edges[e];
            ed.curve.as_ref().is_none_or(|c| [0.0, 0.31, 0.5, 0.83].iter().all(|x| sdist(s, c.at(ed.t0 + (ed.t1 - ed.t0) * x)).is_some_and(|d| d.abs() < tol)))
        });
        let kind = |b: &GBrep, k: usize| -> u32 {
            let f = &b.faces[k];
            if matches!(f.surf, Surface::Plane(_)) && (on(&Surface::Plane(self.base), f, b) || on(&Surface::Plane(*to), f, b)) {
                return if on(&Surface::Plane(*to), f, b) { 1 } else { 2 };
            }
            self.walls.iter().position(|w| std::mem::discriminant(w) == std::mem::discriminant(&f.surf) && on(w, f, b)).map_or(0, |x| x as u32 + 3)
        };
        let kinds: Vec<u32> = (0..b.faces.len()).map(|k| kind(&b, k)).collect();
        if kinds.contains(&0) {
            return no("the walls beside a face do not close over it");
        }
        let mut b = crate::gunify::unify_where(&b, &|x, y| kinds[x] == kinds[y]).0;
        crate::gunify::edges(&mut b, self.sz.scale);
        for k in 0..b.faces.len() {
            let q = kind(&b, k);
            b.faces[k].tag = self.f as u32 + 1;
            if q <= 2 {
                continue;
            }
            // Its edges in the old plane, each along one of the face's.
            let mut from = None;
            for &(e, _) in b.faces[k].wires.iter().flatten() {
                let ed = &b.edges[e];
                let Some(c) = &ed.curve else { continue };
                let p = [0.21, 0.5, 0.79].map(|x| c.at(ed.t0 + (ed.t1 - ed.t0) * x));
                if p.iter().any(|&p| self.height(p).abs() > tol) {
                    continue;
                }
                let off = |e: usize| {
                    let ed = &self.g.edges[e];
                    crate::gbool::near_curve(ed.curve.as_ref().unwrap(), ed.t0, ed.t1, p[1]).0
                };
                let near = self.sides.iter().filter(|s| s.2 == q as usize - 3).map(|s| (off(s.0), s.1)).min_by(|a, b| a.0.total_cmp(&b.0));
                match near {
                    Some((d, q)) if d < 1e-4 * self.sz.scale => from = from.or(Some(q)),
                    _ => return no("a wall over a face comes in from elsewhere"),
                }
            }
            let Some(q) = from else { return no("a wall over a face does not start at it") };
            b.faces[k].tag = q.map_or(0, |q| q as u32 + 1);
        }
        Ok(b)
    }
}

/// Every solid by itself.
fn solids(g: &GBrep) -> Vec<GBrep> {
    if g.solids.len() < 2 {
        return vec![g.clone()];
    }
    (0..g.solids.len()).map(|k| {
        let mut h = g.clone();
        h.solids = vec![(0..g.solids[k].len()).collect()];
        h.shells = g.solids[k].iter().map(|&s| g.shells[s].clone()).collect();
        let keep: Vec<usize> = h.shells.iter().flatten().copied().collect();
        let mut at = vec![usize::MAX; g.faces.len()];
        keep.iter().enumerate().for_each(|(n, &f)| at[f] = n);
        h.faces = keep.iter().map(|&f| g.faces[f].clone()).collect();
        h.shells.iter_mut().flatten().for_each(|f| *f = at[*f]);
        // Their curves in faces that are gone, or have another number now.
        for e in &mut h.edges {
            e.pcs.retain_mut(|p| { let n = at[p.0]; p.0 = n; n != usize::MAX });
        }
        clean(&h)
    }).collect()
}

/// The solid with its flat face f on the plane `to` (its normal out of the solid). With `steps`, a neighbour
/// into which the face goes over smoothly stays, and an upright wall stands between.
pub(super) fn put(g: &GBrep, f: usize, to: &Ax, steps: bool) -> Option<R<GBrep>> {
    let face = &g.faces[f];
    let Surface::Plane(ax) = &face.surf else { return None };
    if crate::budget::env_on!("BZK_NO_CELLS") {
        return None;
    }
    let z = if face.rev { mul(ax.z, -1.0) } else { ax.z };
    let base = Ax { o: ax.o, z, x: ax.x, y: cross(z, ax.x) };
    if dot(to.z, z) < 0.3 {
        return None;
    }
    Some(run(g, f, base, to, steps))
}

/// The wall upright on a face along an edge of it from which a neighbour goes on smoothly.
fn upright(g: &GBrep, e: usize, q: usize, base: &Ax, to: &Ax, sz: &Size) -> R<Surface> {
    let ed = &g.edges[e];
    let c = ed.curve.as_ref().ok_or("face edit: a corner without an edge")?;
    // Pushed in beside a neighbour that falls away, the wall would be one of a thin ridge.
    let (p, t) = c.d1(0.5 * (ed.t0 + ed.t1));
    let by = dot(sub(to.o, p), base.z);
    if by < 0.0 {
        let s = &g.faces[q].surf;
        let across = unit(cross(t, base.z));
        let side = |k: f64| {
            let uv = s.invert(madd(p, across, k * by), None);
            dot(sub(s.at(uv[0], uv[1]), p), base.z)
        };
        if side(0.5).min(side(-0.5)) < 1e-3 * by {
            return no("cut down there it would leave a ridge");
        }
    }
    match c {
        Curve::Line { p, d } => {
            let z = unit(cross(*d, base.z));
            let x = unit(*d);
            Ok(Surface::Plane(Ax { o: *p, z, x, y: cross(z, x) }))
        }
        Curve::Circle { ax, r } if len(cross(ax.z, base.z)) < 1e-9 && dot(sub(ax.o, base.o), base.z).abs() < 1e-6 * sz.scale => Ok(Surface::Cyl(Ax { z: base.z, y: cross(base.z, ax.x), ..*ax }, *r)),
        _ => no("a step along an edge of this kind"),
    }
}

fn run(g: &GBrep, f: usize, base: Ax, to: &Ax, steps: bool) -> R<GBrep> {
    let sz = size(g);
    let ef = edge_faces(g);
    let mut sides = Vec::new();
    let mut walls: Vec<Surface> = Vec::new();
    for &(e, _) in g.faces[f].wires.iter().flatten() {
        let ed = &g.edges[e];
        let c = ed.curve.as_ref().ok_or("face edit: a corner without an edge")?;
        let &[(a, _), (b, _)] = ef[e].as_slice() else { return no("an edge with one face") };
        let q = if a == f { b } else { a };
        let s = &g.faces[q].surf;
        // Beside a wall that lies along the face there is no saying where the space ends.
        let along = [0.2, 0.5, 0.8].iter().any(|x| {
            let uv = s.invert(c.at(ed.t0 + (ed.t1 - ed.t0) * x), None);
            len(cross(s.normal(uv[0], uv[1]), base.z)) < 1e-3
        });
        if q == f || along && !steps {
            return no("a face tangent to one that stays");
        }
        let (s, q) = if along { (upright(g, e, q, &base, to, &sz)?, None) } else { (s.clone(), Some(q)) };
        let k = walls.iter().position(|w| same(w, &s)).unwrap_or(walls.len());
        if k == walls.len() {
            walls.push(s);
        }
        sides.push((e, q, k));
    }
    if walls.len() > 40 {
        return no("too many walls round a face");
    }
    let shape = outline(g, f, &base, 1e-4 * sz.scale);
    let (lo, hi) = shape.iter().flatten().fold(([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]), |m, p| ([m.0[0].min(p[0]), m.0[1].min(p[1])], [m.1[0].max(p[0]), m.1[1].max(p[1])]));
    const N: usize = 48;
    let spots = (0..N * N).map(|k| [lo[0] + (hi[0] - lo[0]) * ((k % N) as f64 + 0.47) / N as f64, lo[1] + (hi[1] - lo[1]) * ((k / N) as f64 + 0.53) / N as f64]).filter(|&q| within(&shape, q)).collect();
    let area = crate::gmass::face_props(g, f).ok_or("face edit: a face without an area")?.area.abs();
    let job = Job { g, f, base, sides, walls, shape, spots, area, sz };
    let mut h = g.clone();
    h.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let mut none = true;
    for up in [true, false] {
        let space = match job.space(to, up, false) {
            Err(e) => {
                debug(|| format!("cells: {e}; again with all of them"));
                job.space(to, up, true)?
            }
            Ok(s) => s,
        };
        let Some(space) = space else { continue };
        let space = job.mark(space, to)?;
        none = false;
        h = boolean(&h, &space, if up { BoolOp::Fuse } else { BoolOp::Cut })?;
        if h.faces.is_empty() {
            return no("nothing would be left");
        }
    }
    if none {
        return no("the face would not move");
    }
    let tags: Vec<u32> = h.faces.iter().map(|f| f.tag).collect();
    h = crate::gunify::unify_where(&h, &|a, b| tags[a] > 0 && tags[a] == tags[b]).0;
    crate::gunify::edges(&mut h, job.sz.scale);
    // The face is there, and nothing of it stayed behind.
    let mine: Vec<&GFace> = h.faces.iter().filter(|q| q.tag == f as u32 + 1).collect();
    let there = |q: &GFace| matches!(&q.surf, Surface::Plane(a) if dot(if q.rev { mul(a.z, -1.0) } else { a.z }, to.z) > 1.0 - 1e-12 && dot(sub(a.o, to.o), to.z).abs() < 1e-7 * job.sz.scale);
    if mine.is_empty() {
        return no("a face shrinks to nothing");
    }
    if !mine.iter().all(|q| there(q)) {
        return no("a part of the face would stay behind");
    }
    for f in &mut h.faces {
        f.tag = if f.tag == 0 { 0 } else { g.faces[f.tag as usize - 1].tag };
    }
    Ok(h)
}
