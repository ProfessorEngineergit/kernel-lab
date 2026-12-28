//! Primitive solids as general B-reps (box, cylinder) and joining B-reps, so that operations on
//! general B-reps can take them as tools (split by a half-space, holes cut at once).

use crate::fxhash::FxMap;
use crate::gbrep::*;
use crate::geom::*;

const TOL: f64 = 1e-7;

/// A box: corner o, right-handed orthonormal axes, extents.
pub fn box_brep(o: P3, ex: P3, ey: P3, ez: P3, l: [f64; 3]) -> GBrep {
    let mut g = GBrep::default();
    let corner = |i: usize, j: usize, k: usize| add(o, add(add(mul(ex, l[0] * i as f64), mul(ey, l[1] * j as f64)), mul(ez, l[2] * k as f64)));
    for k in 0..2 {
        for j in 0..2 {
            for i in 0..2 {
                g.verts.push(GVert { p: corner(i, j, k), tol: TOL });
            }
        }
    }
    let vid = |i: usize, j: usize, k: usize| i + 2 * j + 4 * k;
    let mut edges: FxMap<(usize, usize), usize> = FxMap::default();
    // Faces: outward normal and corners counter-clockwise seen from outside.
    let faces: [(P3, [usize; 4]); 6] = [
        (mul(ez, -1.0), [vid(0, 0, 0), vid(0, 1, 0), vid(1, 1, 0), vid(1, 0, 0)]),
        (ez, [vid(0, 0, 1), vid(1, 0, 1), vid(1, 1, 1), vid(0, 1, 1)]),
        (mul(ey, -1.0), [vid(0, 0, 0), vid(1, 0, 0), vid(1, 0, 1), vid(0, 0, 1)]),
        (ey, [vid(0, 1, 0), vid(0, 1, 1), vid(1, 1, 1), vid(1, 1, 0)]),
        (mul(ex, -1.0), [vid(0, 0, 0), vid(0, 0, 1), vid(0, 1, 1), vid(0, 1, 0)]),
        (ex, [vid(1, 0, 0), vid(1, 1, 0), vid(1, 1, 1), vid(1, 0, 1)]),
    ];
    for (n, c) in faces {
        let mut w = Vec::new();
        for k in 0..4 {
            let (a, b) = (c[k], c[(k + 1) % 4]);
            let key = (a.min(b), a.max(b));
            let e = *edges.entry(key).or_insert_with(|| {
                let (p, q) = (g.verts[key.0].p, g.verts[key.1].p);
                g.edges.push(GEdge { curve: Some(Curve::Line { p, d: unit(sub(q, p)) }), t0: 0.0, t1: dist(p, q), v0: key.0, v1: key.1, tol: TOL, pcs: Vec::new().into() });
                g.edges.len() - 1
            });
            w.push((e, a == key.0));
        }
        let x = unit(sub(g.verts[c[1]].p, g.verts[c[0]].p));
        g.faces.push(GFace { surf: Surface::Plane(Ax::new(g.verts[c[0]].p, n, Some(x))), rev: false, wires: vec![w].into(), tol: TOL, tag: 0 });
    }
    g.shells.push((0..6).collect());
    g.solids.push(vec![0]);
    g
}

/// A cylinder on a base circle (centre, unit axis, radius) of height h, the seam along x.
pub fn cylinder_brep(base: P3, axis: P3, x: P3, r: f64, h: f64) -> GBrep {
    let ax = Ax::new(base, axis, Some(x));
    let top = add(base, mul(ax.z, h));
    let mut g = GBrep::default();
    g.verts.push(GVert { p: add(base, mul(ax.x, r)), tol: TOL });
    g.verts.push(GVert { p: add(top, mul(ax.x, r)), tol: TOL });
    let tau = std::f64::consts::TAU;
    let ax_top = Ax { o: top, ..ax };
    // Edges: bottom circle, top circle, seam.
    g.edges.push(GEdge { curve: Some(Curve::Circle { ax, r }), t0: 0.0, t1: tau, v0: 0, v1: 0, tol: TOL, pcs: vec![(0, PCurve::Line { o: [0.0, 0.0], d: [1.0, 0.0] }, None)].into() });
    g.edges.push(GEdge { curve: Some(Curve::Circle { ax: ax_top, r }), t0: 0.0, t1: tau, v0: 1, v1: 1, tol: TOL, pcs: vec![(0, PCurve::Line { o: [0.0, h], d: [1.0, 0.0] }, None)].into() });
    g.edges.push(GEdge {
        curve: Some(Curve::Line { p: g.verts[0].p, d: ax.z }),
        t0: 0.0,
        t1: h,
        v0: 0,
        v1: 1,
        tol: TOL,
        // Forward use at u = 2π (going up), reversed use at u = 0.
        pcs: vec![(0, PCurve::Line { o: [tau, 0.0], d: [0.0, 1.0] }, Some(PCurve::Line { o: [0.0, 0.0], d: [0.0, 1.0] }))].into(),
    });
    // Lateral face: rectangle [0, 2π] x [0, h], counter-clockwise.
    g.faces.push(GFace { surf: Surface::Cyl(ax, r), rev: false, wires: vec![vec![(0, true), (2, true), (1, false), (2, false)]].into(), tol: TOL, tag: 0 });
    // Bottom disc faces -axis (the circle reversed), top disc faces +axis.
    g.faces.push(GFace { surf: Surface::Plane(Ax::new(base, mul(ax.z, -1.0), Some(ax.x))), rev: false, wires: vec![vec![(0, false)]].into(), tol: TOL, tag: 0 });
    g.faces.push(GFace { surf: Surface::Plane(Ax::new(top, ax.z, Some(ax.x))), rev: false, wires: vec![vec![(1, true)]].into(), tol: TOL, tag: 0 });
    g.shells.push(vec![0, 1, 2]);
    g.solids.push(vec![0]);
    g
}

/// A sphere about c of radius r, the axis along z and the seam meridian toward x; the poles
/// are degenerate edges.
pub fn sphere_brep(c: P3, z: P3, x: P3, r: f64) -> GBrep {
    let ax = Ax::new(c, z, Some(x));
    let tau = std::f64::consts::TAU;
    let h = 0.5 * std::f64::consts::PI;
    let mut g = GBrep::default();
    g.verts.push(GVert { p: sub(c, mul(ax.z, r)), tol: TOL });
    g.verts.push(GVert { p: add(c, mul(ax.z, r)), tol: TOL });
    // Seam: the meridian in the x-z plane (its parameter is the latitude), south to north.
    let mer = Ax::new(c, mul(ax.y, -1.0), Some(ax.x));
    g.edges.push(GEdge {
        curve: Some(Curve::Circle { ax: mer, r }),
        t0: -h,
        t1: h,
        v0: 0,
        v1: 1,
        tol: TOL,
        // Forward use at u = 2π (going north), reversed use at u = 0.
        pcs: vec![(0, PCurve::Line { o: [tau, 0.0], d: [0.0, 1.0] }, Some(PCurve::Line { o: [0.0, 0.0], d: [0.0, 1.0] }))].into(),
    });
    // Poles: degenerate edges along u.
    g.edges.push(GEdge { curve: None, t0: 0.0, t1: tau, v0: 0, v1: 0, tol: TOL, pcs: vec![(0, PCurve::Line { o: [0.0, -h], d: [1.0, 0.0] }, None)].into() });
    g.edges.push(GEdge { curve: None, t0: 0.0, t1: tau, v0: 1, v1: 1, tol: TOL, pcs: vec![(0, PCurve::Line { o: [0.0, h], d: [1.0, 0.0] }, None)].into() });
    g.faces.push(GFace { surf: Surface::Sphere(ax, r), rev: false, wires: vec![vec![(1, true), (0, true), (2, false), (0, false)]].into(), tol: TOL, tag: 0 });
    g.shells.push(vec![0]);
    g.solids.push(vec![0]);
    g
}

/// Both B-reps in one (their solids side by side).
pub fn merge(a: &GBrep, b: &GBrep) -> GBrep {
    let mut g = a.clone();
    add_to(&mut g, b);
    g
}

/// The second B-rep's solids beside those of the first.
pub fn add_to(g: &mut GBrep, b: &GBrep) {
    append(g, b, None);
}

/// Many B-reps in one, in order.
pub fn merge_all<'a>(parts: impl IntoIterator<Item = &'a GBrep>) -> GBrep {
    let mut g = GBrep::default();
    parts.into_iter().for_each(|p| append(&mut g, p, None));
    g
}

/// The same from bodies that are not needed any more: the first grows, nothing is copied.
pub fn merge_owned(parts: impl IntoIterator<Item = GBrep>) -> GBrep {
    let mut parts = parts.into_iter();
    let mut g = parts.next().unwrap_or_default();
    for b in parts {
        let (nv, ne, nf, ns) = (g.verts.len(), g.edges.len(), g.faces.len(), g.shells.len());
        g.verts.extend(b.verts);
        g.edges.extend(b.edges.into_iter().map(|mut e| {
            e.v0 += nv;
            e.v1 += nv;
            e.pcs.iter_mut().for_each(|pc| pc.0 += nf);
            e
        }));
        g.faces.extend(b.faces.into_iter().map(|mut f| {
            f.wires.iter_mut().flatten().for_each(|u| u.0 += ne);
            f
        }));
        g.shells.extend(b.shells.iter().map(|s| s.iter().map(|x| x + nf).collect()));
        g.solids.extend(b.solids.iter().map(|s| s.iter().map(|x| x + ns).collect()));
    }
    g
}

/// Place an occurrence while rebasing indices. The rigid motion leaves
/// parameter curves and surface coordinates unchanged.
pub(crate) fn append(g: &mut GBrep, b: &GBrep, motion: Option<&Motion>) {
    let (nv, ne, nf, ns) = (g.verts.len(), g.edges.len(), g.faces.len(), g.shells.len());
    g.verts.extend(b.verts.iter().map(|v| GVert {
        p: motion.map_or(v.p, |m| (m.pt)(v.p)), ..*v
    }));
    g.edges.extend(b.edges.iter().map(|e| {
        let mut e = GEdge {
            curve: e.curve.as_ref().map(|c| motion.map_or_else(|| c.clone(), |m| c.moved(m))),
            pcs: e.pcs.clone(),
            ..*e
        };
        e.v0 += nv;
        e.v1 += nv;
        for pc in &mut e.pcs {
            pc.0 += nf;
        }
        e
    }));
    g.faces.extend(b.faces.iter().map(|f| {
        let mut f = GFace {
            surf: motion.map_or_else(|| f.surf.clone(), |m| f.surf.moved(m)),
            wires: f.wires.clone(),
            ..*f
        };
        for w in &mut f.wires {
            for u in w {
                u.0 += ne;
            }
        }
        f
    }));
    g.shells.extend(b.shells.iter().map(|s| s.iter().map(|x| x + nf).collect()));
    g.solids.extend(b.solids.iter().map(|s| s.iter().map(|x| x + ns).collect()));
}

/// Corners of a B-rep's vertex box. Round faces reach out of it (a cylinder's two vertices lie on a line):
/// good for the size of things, not for telling solids apart. That is `gextent::bounds`. A torus has one
/// vertex, which has no size: there places along the edges count too.
pub fn bbox(g: &GBrep) -> (P3, P3) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for v in &g.verts {
        for k in 0..3 {
            lo[k] = lo[k].min(v.p[k]);
            hi[k] = hi[k].max(v.p[k]);
        }
    }
    if lo == hi {
        for (c, e) in g.edges.iter().filter_map(|e| e.curve.as_ref().map(|c| (c, e))) {
            for i in 1..4 {
                let p = c.at(e.t0 + (e.t1 - e.t0) * i as f64 / 4.0);
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
        }
    }
    (lo, hi)
}

/// A polyhedral solid (planar faces, loops of points) as a general B-rep: vertices shared by
/// equal points, one line edge per pair of vertices, one shell.
pub fn from_poly(s: &crate::poly::Solid) -> GBrep {
    let mut g = GBrep::default();
    let mut vid: FxMap<[u64; 3], usize> = FxMap::default();
    let mut edges: FxMap<(usize, usize), usize> = FxMap::default();
    for f in &s.faces {
        let mut wires = Vec::new();
        for l in &f.loops {
            let ids: Vec<usize> = l
                .iter()
                .map(|p| {
                    let key = [p[0].to_bits(), p[1].to_bits(), p[2].to_bits()];
                    *vid.entry(key).or_insert_with(|| {
                        g.verts.push(GVert { p: *p, tol: TOL });
                        g.verts.len() - 1
                    })
                })
                .collect();
            let mut w = Vec::new();
            for k in 0..ids.len() {
                let (a, b) = (ids[k], ids[(k + 1) % ids.len()]);
                let key = (a.min(b), a.max(b));
                let e = *edges.entry(key).or_insert_with(|| {
                    let (p, q) = (g.verts[key.0].p, g.verts[key.1].p);
                    g.edges.push(GEdge { curve: Some(Curve::Line { p, d: unit(sub(q, p)) }), t0: 0.0, t1: dist(p, q), v0: key.0, v1: key.1, tol: TOL, pcs: Vec::new().into() });
                    g.edges.len() - 1
                });
                w.push((e, a == key.0));
            }
            wires.push(w);
        }
        let l0 = &f.loops[0];
        let x = unit(sub(l0[1], l0[0]));
        g.faces.push(GFace { surf: Surface::Plane(Ax::new(l0[0], f.n, Some(x))), rev: false, wires: wires.into(), tol: TOL, tag: 0 });
    }
    g.shells.push((0..g.faces.len()).collect());
    g.solids.push(vec![0]);
    g
}

/// The two closed seams meet at the outside equator. Each appears in
/// both directions on the boundary of the parameter square.
pub fn torus_brep(ax: Ax, major: f64, minor: f64) -> GBrep {
    use std::f64::consts::TAU;
    let mut g = GBrep::default();
    let tol = TOL;
    g.verts.push(GVert {
        p: madd(ax.o, ax.x, major + minor),
        tol,
    });
    let seam = |ax, r, a, b, d| GEdge {
        curve: Some(Curve::Circle { ax, r }),
        v0: 0,
        v1: 0,
        t0: 0.,
        t1: TAU,
        tol,
        pcs: vec![(0, PCurve::Line { o: a, d }, Some(PCurve::Line { o: b, d }))].into(),
    };
    g.edges
        .push(seam(ax, major + minor, [0., 0.], [0., TAU], [1., 0.]));
    let meridian = Ax::new(madd(ax.o, ax.x, major), mul(ax.y, -1.), Some(ax.x));
    g.edges
        .push(seam(meridian, minor, [TAU, 0.], [0., 0.], [0., 1.]));
    g.faces.push(GFace {
        surf: Surface::Torus(ax, major, minor),
        rev: false,
        wires: vec![vec![(0, true), (1, true), (0, false), (1, false)]].into(),
        tol,
        tag: 0,
    });
    g.shells.push(vec![0]);
    g.solids.push(vec![0]);
    g
}

#[test]
fn placing_a_seamed_occurrence_matches_moving_then_merging() {
    let z = [0., 0., 1.];
    let x = [1., 0., 0.];
    let part = cylinder_brep([1., 2., 3.], z, x, 2., 4.);
    let dir = |p: P3| [-p[1], p[0], p[2]];
    let pt = |p| add(dir(p), [10., 0., 5.]);
    let motion = Motion { pt: &pt, dir: &dir };
    let expected = merge(&part, &part.moved(&motion));
    let mut placed = part.clone();
    append(&mut placed, &part, Some(&motion));
    assert_eq!(placed.to_occt(), expected.to_occt());
}
