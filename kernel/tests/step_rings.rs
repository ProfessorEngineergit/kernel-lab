//! Edges on closed B-spline curves whose vertices lie elsewhere than where the parameter starts.
use bzk::{
    geom::Shared,
    gbrep::{GBrep, GEdge, GFace, GVert},
    geom::{Ax, Curve, Nurbs, Surface},
    gmass::volume,
    stepin, stepout,
};
use std::f64::consts::PI;

/// The circle of radius 2 at height z in four rational quarters, closed at (2, 0).
fn ring(z: f64) -> Curve {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let at = [[1., 0.], [1., 1.], [0., 1.], [-1., 1.], [-1., 0.], [-1., -1.], [0., -1.], [1., -1.], [1., 0.]];
    let poles: Vec<[f64; 3]> = at.iter().map(|p| [2. * p[0], 2. * p[1], z]).collect();
    let w: Vec<f64> = (0..9).map(|i| if i % 2 == 1 { s } else { 1. }).collect();
    Curve::Nurbs(Shared::new(Nurbs::new(2, &poles, Some(&w), &[0., 1., 2., 3., 4.], &[3, 2, 2, 2, 3])))
}

#[test]
fn edges_run_over_the_start_of_a_closed_spline_curve() {
    let mut g = GBrep::default();
    // The lower rim whole, its vertex a quarter turn on; the upper one in two halves.
    for p in [[0., 2., 0.], [0., 2., 5.], [0., -2., 5.]] {
        g.verts.push(GVert { p, tol: 1e-7 });
    }
    let mut edge = |curve, t0, t1, v0, v1| g.edges.push(GEdge { curve: Some(curve), t0, t1, v0, v1, tol: 1e-7, pcs: vec![].into() });
    edge(ring(0.), 1., 5., 0, 0);
    edge(ring(5.), 1., 3., 1, 2);
    edge(ring(5.), 3., 5., 2, 1);
    let ax = |z: f64, up: f64| Ax::new([0., 0., z], [0., 0., up], Some([1., 0., 0.]));
    for (surf, wires) in [
        (Surface::Cyl(ax(0., 1.), 2.), vec![vec![(0, true)], vec![(2, false), (1, false)]]),
        (Surface::Plane(ax(0., -1.)), vec![vec![(0, false)]]),
        (Surface::Plane(ax(5., 1.)), vec![vec![(1, true), (2, true)]]),
    ] {
        g.faces.push(GFace { tag: 0, surf, rev: false, wires: wires.into(), tol: 1e-7 });
    }
    g.shells.push(vec![0, 1, 2]);
    g.solids.push(vec![0]);
    let mut r = stepin::import(stepout::export(&g).as_bytes()).unwrap();
    // Again from our own file: its seam has split edges at places of its own.
    for _ in 0..2 {
        let v = volume(&r).unwrap();
        assert!((v - 20. * PI).abs() < 1e-6, "volume {v}");
        assert_eq!(r.faces.len(), 3);
        for e in &r.edges {
            let Some(c) = &e.curve else { continue };
            for (t, v) in [(e.t0, e.v0), (e.t1, e.v1)] {
                assert!(bzk::geom::dist(c.at(t), r.verts[v].p) < 1e-7);
            }
        }
        r = stepin::import(stepout::export(&r).as_bytes()).unwrap();
    }
}

/// A cone may be given from a point beyond its apex, where its radius is negative (an offset can
/// leave it so); no file format knows that.
#[test]
fn cones_from_beyond_their_apex_are_written_from_this_side() {
    let circle = |r: f64| vec![bzk::gcreate::Seg2::Circle { c: [0.; 2], r }];
    let p = bzk::gcreate::Profile { o: [0.; 3], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![circle(5.)] };
    let mut g = bzk::gcreate::taper(&p, 4., 0.5).unwrap();
    let was = volume(&g).unwrap();
    let mut n = 0;
    for f in &mut g.faces {
        let Surface::Cone(ax, r, a) = f.surf else { continue };
        // From where the radius is -1.
        let v = (-1. - r) / a.sin();
        let o = [0, 1, 2].map(|k| ax.o[k] + ax.z[k] * v * a.cos());
        f.surf = Surface::Cone(Ax { o, ..ax }, -1., a);
        n += 1;
    }
    assert_eq!(n, 1);
    let text = stepout::export(&g);
    assert!(!text.lines().any(|l| l.contains("CONICAL_SURFACE") && l.split(',').nth(2).unwrap().starts_with('-')));
    let back = stepin::import(text.as_bytes()).unwrap();
    assert!((volume(&back).unwrap() - was).abs() < 1e-9 * was);
}
