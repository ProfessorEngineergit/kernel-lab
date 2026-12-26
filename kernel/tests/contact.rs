use bzk::{
    gbool::{BoolOp, boolean},
    gmass::volume,
    gprim::{box_brep, cylinder_brep, sphere_brep},
};
use std::f64::consts::PI;
#[test]
fn tangent() {
    let (x, y, z) = ([1., 0., 0.], [0., 1., 0.], [0., 0., 1.]);
    let b = box_brep([0.; 3], x, y, z, [10.; 3]);
    for (t, n, v) in [
        (cylinder_brep([0., 0., 10.], z, x, 5., 6.), 1, 150. * PI),
        (cylinder_brep([-3., -4., 0.], z, x, 5., 6.), 2, 150. * PI),
        (cylinder_brep([-3., -4., 10.], z, x, 5., 6.), 2, 150. * PI),
        (sphere_brep([5., 5., 15.], z, x, 5.), 2, 500. * PI / 3.),
    ] {
        for (a, c) in [(&b, &t), (&t, &b)] {
            let g = boolean(a, c, BoolOp::Fuse).unwrap();
            assert_eq!(g.solids.len(), n);
            assert!((volume(&g).unwrap() - 1000. - v).abs() < 1e-6);
            let cut = boolean(a, c, BoolOp::Cut).unwrap();
            assert!((volume(&cut).unwrap() - volume(a).unwrap()).abs() < 1e-6);
        }
    }
    let overlapping = cylinder_brep([-2.9, -4., 1.], z, x, 5., 6.);
    if let Ok(g) = boolean(&b, &overlapping, BoolOp::Fuse) {
        assert_eq!(g.solids.len(), 1);
        assert!(volume(&g).unwrap() < 1000. + 150. * PI - 1e-5);
    }
}

#[test]
fn separate_components_fuse_even_when_their_combined_bounds_overlap() {
    let block = |o| box_brep(o, [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [2., 3., 5.]);
    let left = block([0.; 3]);
    let dot = block([10., 10., 0.]);
    let stem = block([10., 0., 0.]);
    let pair = bzk::gprim::merge(&left, &dot);
    for (a, b) in [(&pair, &stem), (&stem, &pair)] {
        let (g, origins) = bzk::gbool::boolean_with_origins(a, b, BoolOp::Fuse).unwrap();
        assert_eq!(g.solids.len(), 3);
        assert!((volume(&g).unwrap() - 90.).abs() < 1e-8);
        let expected: Vec<_> = (0..a.faces.len())
            .map(|i| (0, i))
            .chain((0..b.faces.len()).map(|i| (1, i)))
            .collect();
        assert_eq!(origins, expected);
    }
}

#[test]
fn tilted_cylinders_keep_nonintersecting_components_and_rims() {
    let x = [1., 0., 0.];
    let axis = [0., 0.6, 0.8];
    let rod = |p| cylinder_brep(p, axis, x, 2., 5.);
    let pair = bzk::gprim::merge(&rod([0.; 3]), &rod([12., 15., 0.]));
    let tool = rod([12., 0., 0.]);
    for (a, b) in [(&pair, &tool), (&tool, &pair)] {
        let (g, origins) = bzk::gbool::boolean_with_origins(a, b, BoolOp::Fuse).unwrap();
        assert_eq!(g.solids.len(), 3);
        assert_eq!(origins.len(), 9);
        assert!((volume(&g).unwrap() - 60. * PI).abs() < 1e-8);
        for (id, e) in g.edges.iter().enumerate() {
            for &(fi, _, _) in &e.pcs {
                assert!(g.faces[fi].wires.iter().flatten().any(|&(i, _)| i == id));
            }
        }
    }
}

#[test]
fn a_boss_flush_on_a_wall_and_over_its_corner_with_the_floor() {
    // A tower on a slab; the boss stands on the tower's front, reaches past its side and into the slab,
    // whose top goes on behind that front.
    let (x, y, z) = ([1., 0., 0.], [0., 1., 0.], [0., 0., 1.]);
    let slab = box_brep([0.; 3], x, y, z, [10., 10., 5.]);
    let tower = box_brep([3., 4., 5.], x, y, z, [4., 4., 5.]);
    let part = boolean(&slab, &tower, BoolOp::Fuse).unwrap();
    let boss = cylinder_brep([4., 4., 6.], [0., -1., 0.], z, 1.5, 3.);
    // What lies in the slab: a segment of the circle, one below its middle.
    let (r, d): (f64, f64) = (1.5, 1.);
    let inside = 3. * (r * r * (d / r).acos() - d * (r * r - d * d).sqrt());
    let (vp, vb) = (580., 3. * PI * r * r);
    for (a, b) in [(&part, &boss), (&boss, &part)] {
        let v = |op| volume(&boolean(a, b, op).unwrap()).unwrap();
        assert!((v(BoolOp::Fuse) - (vp + vb - inside)).abs() < 1e-8);
        assert!((v(BoolOp::Common) - inside).abs() < 1e-8);
        assert!((v(BoolOp::Cut) - (volume(a).unwrap() - inside)).abs() < 1e-8);
    }
}
