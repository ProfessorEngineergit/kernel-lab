//! Planes that cut round and freeform faces along general curves, against closed-form volumes.

use bzk::{
    gbrep::{GBrep, GEdge, GFace, GVert},
    geom::*,
    gmass::volume,
    gprim::{sphere_brep, torus_brep},
    gsplit::split_plane,
    tess::tessellate,
};
use std::f64::consts::PI;

const Z: P3 = [0., 0., 1.];

fn close(a: f64, b: f64, rel: f64, what: &str) {
    assert!((a - b).abs() <= rel * b.abs().max(1e-12), "{what}: {a} against {b}");
}

/// Volume of a mesh of the solid.
fn meshed(g: &GBrep, d: f64) -> f64 {
    let m = tessellate(g, d, 0.05).unwrap();
    let p = |i: u32| m.pos[i as usize];
    m.idx.chunks_exact(3).map(|t| dot(p(t[0]), cross(p(t[1]), p(t[2])))).sum::<f64>().abs() / 6.
}

/// Every edge used twice, once each way (poles aside).
fn closed(g: &GBrep) {
    let mut n = vec![[0; 2]; g.edges.len()];
    for f in &g.faces {
        for &(e, fw) in f.wires.iter().flatten().filter(|x| g.edges[x.0].curve.is_some()) {
            n[e][(fw != f.rev) as usize] += 1;
        }
    }
    assert!(n.iter().zip(&g.edges).all(|(x, e)| *x == [1, 1] || e.curve.is_none()));
}

#[test]
fn sphere_cut_at_an_angle() {
    let r = 5.0;
    let ball = sphere_brep([1., 2., 3.], Z, [1., 0., 0.], r);
    for n in [[1., 0., 0.], [0.3, -0.4, 1.0], [1., 1., 0.1], [-0.05, 0.02, 1.]] {
        let n = unit(n);
        for d in [-4.2, -1.0, 0.7, 4.9] {
            let (below, above) = split_plane(&ball, add([1., 2., 3.], mul(n, d)), n).unwrap();
            let h = r - d;
            let cap = PI * h * h * (3. * r - h) / 3.;
            close(volume(&above).unwrap(), cap, 1e-6, "above");
            close(volume(&below).unwrap(), 4. / 3. * PI * r * r * r - cap, 1e-6, "below");
            closed(&above);
            closed(&below);
        }
    }
}

#[test]
fn torus_cut_at_an_angle_and_beside_its_axis() {
    let (big, r) = (10.0, 3.0f64);
    let ring = torus_brep(Ax::new([0.; 3], Z, None), big, r);
    // Through the centre: halves. (Below and above the angle of the double tangent, asin(r / R).)
    for tilt in [0.1f64, 0.25, 0.4, 1.2] {
        let n = [tilt.sin() * 0.6, tilt.sin() * 0.8, tilt.cos()];
        let (a, b) = split_plane(&ring, [0.; 3], n).unwrap();
        close(volume(&a).unwrap(), PI * PI * big * r * r, 1e-6, "half");
        close(volume(&b).unwrap(), PI * PI * big * r * r, 1e-6, "half");
        closed(&a);
        closed(&b);
    }
    // Parallel to the axis at x = c, also through the outside of the tube only.
    let seg = |q: f64, c: f64| if c >= q { 0. } else if c <= -q { PI * q * q } else { q * q * (c / q).acos() - c * (q * q - c * c).sqrt() };
    for c in [0.5, 6.5, 8.0, 11.0, 12.5] {
        let n = 200_000;
        let slice = |k: usize| {
            // z = r sin w takes the square root out of the integrand.
            let w = PI * ((k as f64 + 0.5) / n as f64 - 0.5);
            (seg(big + r * w.cos(), c) - seg(big - r * w.cos(), c)) * r * w.cos()
        };
        let want = (0..n).map(slice).sum::<f64>() * PI / n as f64;
        let t = 0.3f64;
        let x = [t.cos(), t.sin(), 0.];
        let (below, above) = split_plane(&ring, mul(x, c), x).unwrap();
        close(volume(&above).unwrap(), want, 2e-6, "outside");
        close(volume(&below).unwrap(), 2. * PI * PI * big * r * r - want, 2e-6, "inside");
        closed(&above);
        closed(&below);
    }
}

#[test]
fn plane_tangent_to_a_torus_at_two_points_is_refused() {
    let (big, r) = (10.0, 3.0f64);
    let ring = torus_brep(Ax::new([0.; 3], Z, None), big, r);
    let t = (r / big).asin();
    assert!(split_plane(&ring, [0.; 3], [t.sin() * 0.6, t.sin() * 0.8, t.cos()]).is_err());
}

/// A block over [-1, 1]^2 from z = -2 to the surface z = a x^2 + b y^2.
fn block(a: f64, b: f64) -> GBrep {
    block_from(-1., a, b)
}

/// The same over [lo, 1]^2.
fn block_from(lo: f64, a: f64, b: f64) -> GBrep {
    let mut g = GBrep::default();
    let tol = 1e-7;
    let c = [[lo, lo], [1., lo], [1., 1.], [lo, 1.]];
    g.verts.extend(c.iter().map(|q| GVert { p: [q[0], q[1], -2.], tol }));
    g.verts.extend(c.iter().map(|q| GVert { p: [q[0], q[1], a * q[0] * q[0] + b * q[1] * q[1]], tol }));
    let line = |g: &GBrep, i: usize, j: usize| GEdge { curve: Some(Curve::Line { p: g.verts[i].p, d: unit(sub(g.verts[j].p, g.verts[i].p)) }), t0: 0., t1: dist(g.verts[i].p, g.verts[j].p), v0: i, v1: j, tol, pcs: vec![].into() };
    for i in 0..4 {
        let e = line(&g, i, (i + 1) % 4);
        g.edges.push(e);
    }
    for i in 0..4 {
        let e = line(&g, i, i + 4);
        g.edges.push(e);
    }
    // A parabola along each top side: its middle pole at the height of the tangents' crossing.
    for i in 0..4 {
        let (p, q) = (g.verts[i + 4].p, g.verts[(i + 1) % 4 + 4].p);
        let low = [a * lo + b * lo * lo, a + b * lo, a * lo + b, a * lo * lo + b * lo][i];
        let m = [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), low];
        let c = Curve::Nurbs(Shared::new(Nurbs::new(2, &[p, m, q], None, &[0., 1.], &[3, 3])));
        g.edges.push(GEdge { curve: Some(c), t0: 0., t1: 1., v0: i + 4, v1: (i + 1) % 4 + 4, tol, pcs: vec![].into() });
    }
    let k = || Knots::from_mults(2, &[0., 1.], &[3, 3]);
    let x = [lo, 0.5 * (lo + 1.), 1.];
    let sq = [lo * lo, lo, 1.];
    let pw = (0..9).map(|n| [x[n / 3], x[n % 3], a * sq[n / 3] + b * sq[n % 3], 1.]).collect();
    let top = Surface::Nurbs(Shared::new(NurbsS::new(k(), k(), pw, false, 1e-9)));
    let bottom = Surface::Plane(Ax::new([0., 0., -2.], [0., 0., -1.], None));
    g.faces.push(GFace { tag: 0, surf: bottom, rev: false, wires: vec![(0..4).rev().map(|i| (i, false)).collect()].into(), tol });
    for i in 0..4 {
        let (p, q) = (c[i], c[(i + 1) % 4]);
        let m = [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 0.];
        let n = [[0., -1., 0.], [1., 0., 0.], [0., 1., 0.], [-1., 0., 0.]][i];
        let w = vec![(i, true), (4 + (i + 1) % 4, true), (8 + i, false), (4 + i, false)];
        g.faces.push(GFace { tag: 0, surf: Surface::Plane(Ax::new(m, n, None)), rev: false, wires: vec![w].into(), tol });
    }
    g.faces.push(GFace { tag: 0, surf: top, rev: false, wires: vec![(8..12).map(|e| (e, true)).collect()].into(), tol });
    let uv = [([0., 0.], [1., 0.]), ([1., 0.], [0., 1.]), ([1., 1.], [-1., 0.]), ([0., 1.], [0., -1.])];
    for (i, (o, d)) in uv.into_iter().enumerate() {
        g.edges[8 + i].pcs.push((5, PCurve::Line { o, d }, None));
    }
    g.shells = vec![(0..6).collect()];
    g.solids = vec![vec![0]];
    g
}

#[test]
fn a_loop_inside_a_freeform_face() {
    // z = -k (x^2 + y^2): the part above z = -c is a cap of volume pi c^2 / (2 k).
    let k = 0.5;
    let g = block(-k, -k);
    let all = 4. * 2. - 8. * k / 3.;
    close(meshed(&g, 1e-5), all, 1e-4, "block");
    // From almost the whole height of the face to a dimple a display mesh would miss.
    for c in [0.49, 0.2, 1e-3] {
        let (below, above) = split_plane(&g, [0., 0., -c], Z).unwrap();
        let cap = PI * c * c / (2. * k);
        close(meshed(&above, 1e-4 * c.sqrt() * c.sqrt()), cap, 1e-3, "cap");
        close(meshed(&below, 1e-5), all - cap, 1e-4, "rest");
        closed(&above);
        closed(&below);
        assert_eq!((above.faces.len(), below.faces.len()), (2, 7));
    }
    // A bowl: the part above keeps the face with a hole, the cap is a ring.
    let g = block(k, k);
    let (below, above) = split_plane(&g, [0., 0., 0.3], Z).unwrap();
    let want = 8. + 8. * k / 3. - (4. * 2.3 - PI * 0.09 / (2. * k));
    close(meshed(&above, 1e-5), want, 1e-3, "corners");
    closed(&above);
    closed(&below);
}

#[test]
fn a_saddle_beside_and_at_its_centre() {
    let g = block(0.5, -0.5);
    // Volume above z = c > 0 of z = (x^2 - y^2) / 2: both wings, by slices along y.
    for c in [0.1, -0.1, 0.004, -0.004] {
        let (below, above) = split_plane(&g, [0., 0., c], Z).unwrap();
        let n = 4000;
        let mut want = 0.;
        for i in 0..n {
            for j in 0..n {
                let q = |i: usize| 2. * (i as f64 + 0.5) / n as f64 - 1.;
                want += (0.5 * (q(i).powi(2) - q(j).powi(2)) - c).max(0.) * 4. / (n * n) as f64;
            }
        }
        close(meshed(&above, 1e-5), want, 1e-3, "above");
        close(meshed(&below, 1e-5), 8. - want, 1e-3, "below");
        closed(&above);
        closed(&below);
    }
    // Through the centre two branches cross: no manifold pieces.
    assert!(split_plane(&g, [0.; 3], Z).is_err());
    // The top of a dome: the block hangs below the plane, touching it.
    let (a, b) = split_plane(&block(-0.5, -0.5), [0.; 3], Z).unwrap();
    assert!(b.faces.is_empty());
    assert_eq!(a.faces.len(), 6);
    // The bottom of a bowl: the cap would touch the face in one point.
    assert!(split_plane(&block(0.5, 0.5), [0.; 3], Z).is_err());
}

/// A round part about z from walls stacked upwards, each (r, z) at its foot, (r, z) at its top and
/// the surface between; where the next wall is narrower a flat shoulder faces up.
fn turned(walls: &[([f64; 2], [f64; 2], Surface)]) -> GBrep {
    let (tol, tau) = (1e-7, 2. * PI);
    let mut g = GBrep::default();
    let at = |z: f64| Ax::new([0., 0., z], Z, Some([1., 0., 0.]));
    let ring = |g: &mut GBrep, r: f64, z: f64| {
        g.verts.push(GVert { p: [r, 0., z], tol });
        let v = g.verts.len() - 1;
        g.edges.push(GEdge { curve: Some(Curve::Circle { ax: at(z), r }), t0: 0., t1: tau, v0: v, v1: v, tol, pcs: vec![].into() });
        (v, g.edges.len() - 1)
    };
    let flat = |z: f64, up: bool| Surface::Plane(Ax::new([0., 0., z], [0., 0., if up { 1. } else { -1. }], None));
    let mut last = None;
    for (a, b, s) in walls {
        let foot = match last {
            None => {
                let c = ring(&mut g, a[0], a[1]);
                g.faces.push(GFace { tag: 0, surf: flat(a[1], false), rev: false, wires: vec![vec![(c.1, false)]].into(), tol });
                c
            }
            Some((c, r)) if r == a[0] => c,
            Some((c, _)) => {
                let n = ring(&mut g, a[0], a[1]);
                let c: (usize, usize) = c;
                g.faces.push(GFace { tag: 0, surf: flat(a[1], true), rev: false, wires: vec![vec![(c.1, true)], vec![(n.1, false)]].into(), tol });
                n
            }
        };
        let top = ring(&mut g, b[0], b[1]);
        let fi = g.faces.len();
        let (va, vb) = (s.invert(g.verts[foot.0].p, Some([0., 0.]))[1], s.invert(g.verts[top.0].p, Some([0., 0.]))[1]);
        let curve = match s {
            Surface::Torus(t, big, r) => Curve::Circle { ax: Ax { o: add(t.o, [*big, 0., 0.]), z: [0., -1., 0.], x: [1., 0., 0.], y: Z }, r: *r },
            _ => {
                let d = mul(sub(g.verts[top.0].p, g.verts[foot.0].p), 1. / (vb - va));
                Curve::Line { p: sub(g.verts[foot.0].p, mul(d, va)), d }
            }
        };
        g.edges.push(GEdge {
            curve: Some(curve),
            t0: va,
            t1: vb,
            v0: foot.0,
            v1: top.0,
            tol,
            pcs: vec![(fi, PCurve::Line { o: [tau, 0.], d: [0., 1.] }, Some(PCurve::Line { o: [0., 0.], d: [0., 1.] }))].into(),
        });
        let seam = g.edges.len() - 1;
        g.edges[foot.1].pcs.push((fi, PCurve::Line { o: [0., va], d: [1., 0.] }, None));
        g.edges[top.1].pcs.push((fi, PCurve::Line { o: [0., vb], d: [1., 0.] }, None));
        g.faces.push(GFace { tag: 0, surf: s.clone(), rev: false, wires: vec![vec![(foot.1, true), (seam, true), (top.1, false), (seam, false)]].into(), tol });
        last = Some((top, b[0]));
    }
    let (c, _) = last.unwrap();
    let z = g.verts[c.0].p[2];
    g.faces.push(GFace { tag: 0, surf: flat(z, true), rev: false, wires: vec![vec![(c.1, true)]].into(), tol });
    g.shells = vec![(0..g.faces.len()).collect()];
    g.solids = vec![vec![0]];
    g
}

#[test]
fn plane_along_a_shoulder_that_a_fillet_runs_into() {
    let o = |z: f64| Ax::new([0., 0., z], Z, Some([1., 0., 0.]));
    let g = turned(&[
        ([3., 0.], [3., 0.5], Surface::Cyl(o(0.), 3.)),
        ([3., 0.5], [2.5, 1.], Surface::Torus(o(0.5), 2.5, 0.5)),
        ([2., 1.], [2., 2.], Surface::Cyl(o(1.), 2.)),
    ]);
    let (r, big) = (0.5f64, 2.5);
    let round = PI * (big * big * r + big * PI * r * r / 2. + 2. / 3. * r * r * r);
    let (low, high) = (PI * 9. * 0.5 + round, PI * 4.);
    close(volume(&g).unwrap(), low + high, 1e-9, "whole");
    // The plane is tangent to the fillet along the edge that bounds it.
    let (a, b) = split_plane(&g, [0., 0., 1.], Z).unwrap();
    close(volume(&a).unwrap(), low, 1e-9, "below");
    close(volume(&b).unwrap(), high, 1e-9, "above");
}

#[test]
fn plane_through_the_apex_a_cone_would_have() {
    let o = |z: f64| Ax::new([0., 0., z], Z, Some([1., 0., 0.]));
    let g = turned(&[
        ([2., 0.], [1., 1.], Surface::Cone(o(0.), 2., -PI / 4.)),
        ([0.5, 1.], [0.5, 3.], Surface::Cyl(o(1.), 0.5)),
    ]);
    let (a, b) = split_plane(&g, [0., 0., 2.], Z).unwrap();
    close(volume(&a).unwrap(), PI * 7. / 3. + PI * 0.25, 1e-9, "below");
    close(volume(&b).unwrap(), PI * 0.25, 1e-9, "above");
}

#[test]
fn a_tangency_at_a_vertex_or_along_an_edge_is_settled_by_the_height_beside_it() {
    // The saddle's centre at a corner: one branch, x = y, leaves the vertex into the face.
    let g = block_from(0., 0.5, -0.5);
    let (a, b) = split_plane(&g, [0.; 3], Z).unwrap();
    close(meshed(&b, 1e-5), 1. / 12., 1e-4, "above");
    close(meshed(&a, 1e-5), 2. - 1. / 12., 1e-4, "below");
    closed(&a);
    closed(&b);
    // A dome's top at a corner, and a ridge along an edge: nothing above.
    for (x, y) in [(-0.5, -0.5), (-0.5, 0.)] {
        let g = block_from(0., x, y);
        let (a, b) = split_plane(&g, [0.; 3], Z).unwrap();
        assert!(b.faces.is_empty());
        assert_eq!(a.faces.len(), 6);
    }
    // A bowl's bottom at a corner: the plane bounds the lower part all over.
    let (a, b) = split_plane(&block_from(0., 0.5, 0.5), [0.; 3], Z).unwrap();
    close(meshed(&a, 1e-5), 2., 1e-6, "below");
    close(meshed(&b, 1e-5), 1. / 3., 1e-4, "above");
    // A trough's bottom along an edge: the upper part runs out to nothing there.
    let (a, b) = split_plane(&block_from(0., 0.5, 0.), [0.; 3], Z).unwrap();
    close(meshed(&a, 1e-5), 2., 1e-6, "below");
    close(meshed(&b, 1e-5), 1. / 6., 1e-4, "above");
}

#[test]
fn plane_along_the_seam_of_a_dome() {
    // A cap whose pole and seam lie on the plane; the other way it cuts the cap off the seam.
    let r = 5.0f64;
    let ball = sphere_brep([0.; 3], Z, [1., 0., 0.], r);
    let h = 1.5;
    let dome = split_plane(&ball, [0., 0., r - h], Z).unwrap().1;
    let cap = PI * h * h * (3. * r - h) / 3.;
    for n in [[0., 1., 0.], [0., -1., 0.], [1., 0., 0.], [0.6, 0.8, 0.]] {
        for g in [&dome, &ball] {
            let v = if std::ptr::eq(g, &dome) { cap } else { 4. / 3. * PI * r * r * r };
            let (a, b) = split_plane(g, [0.; 3], n).unwrap();
            close(volume(&a).unwrap(), 0.5 * v, 1e-9, "below");
            close(volume(&b).unwrap(), 0.5 * v, 1e-9, "above");
            closed(&a);
            closed(&b);
        }
    }
}

#[test]
fn plane_through_the_pole_of_a_ball() {
    // The section runs through the pole, where the surface's parameters collapse.
    let r = 5.0f64;
    let ball = sphere_brep([0.; 3], Z, [1., 0., 0.], r);
    for (az, tilt) in [(0.7f64, 0.3f64), (2.0, 0.9), (4.4, 1.3), (5.5, 0.15)] {
        let n = [tilt.sin() * az.cos(), tilt.sin() * az.sin(), tilt.cos()];
        let (a, b) = split_plane(&ball, [0., 0., r], n).unwrap();
        let h = r - r * tilt.cos();
        let cap = PI * h * h * (3. * r - h) / 3.;
        close(volume(&b).unwrap(), cap, 1e-6, "above");
        close(volume(&a).unwrap(), 4. / 3. * PI * r * r * r - cap, 1e-6, "below");
        closed(&a);
        closed(&b);
    }
}

#[test]
fn plane_along_a_meridian_that_bounds_a_sphere_face() {
    // One eighth of a ball: the plane holds a flat side, the pole and a bounding meridian.
    let mut g = sphere_brep([0.; 3], Z, [1., 0., 0.], 1.);
    for n in [[1., 0., 0.], [0., 1., 0.], Z] {
        g = split_plane(&g, [0.; 3], n).unwrap().1;
    }
    close(volume(&g).unwrap(), PI / 6., 1e-9, "octant");
    for n in [[1., 0., 0.], [0., 1., 0.], Z] {
        let (a, b) = split_plane(&g, [0.; 3], n).unwrap();
        assert!(a.faces.is_empty());
        close(volume(&b).unwrap(), PI / 6., 1e-9, "above");
        closed(&b);
        let (a, b) = split_plane(&g, [0.; 3], [-n[0], -n[1], -n[2]]).unwrap();
        assert!(b.faces.is_empty());
        close(volume(&a).unwrap(), PI / 6., 1e-9, "below");
    }
    // Touching it at the pole alone.
    let (a, b) = split_plane(&g, [0., 0., 1.], unit([1., 1., -3.])).unwrap();
    assert!(a.faces.is_empty());
    close(volume(&b).unwrap(), PI / 6., 1e-9, "at the pole");
    // Through the pole and into the face.
    let n = unit([1., -1., 0.]);
    let (a, b) = split_plane(&g, [0.; 3], n).unwrap();
    close(volume(&a).unwrap(), PI / 12., 1e-9, "one half");
    close(volume(&b).unwrap(), PI / 12., 1e-9, "other half");
}
