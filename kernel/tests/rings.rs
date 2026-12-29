//! Rings about the axis of a shaft or through the centre of a ball: the surfaces meet in circles.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    geom::{Ax, Curve, P3},
    gmass::volume,
    gprim::{cylinder_brep, sphere_brep, torus_brep},
};
use std::f64::consts::{PI, TAU};

fn at(z: f64) -> Ax { Ax { o: [0., 0., z], z: [0., 0., 1.], x: [1., 0., 0.], y: [0., 1., 0.] } }
fn vol(g: &GBrep) -> f64 { volume(g).unwrap() }
fn near(got: f64, want: f64) { assert!((got - want).abs() < 1e-9 * want, "{got} for {want}") }
/// Every edge is a circle or a straight seam: nothing is fitted.
fn exact(g: &GBrep) -> bool { g.edges.iter().all(|e| matches!(e.curve, None | Some(Curve::Circle { .. } | Curve::Line { .. }))) }

#[test]
fn a_ring_in_the_groove_it_cut() {
    let (shaft, ring) = (cylinder_brep([0.; 3], [0., 0., 1.], [1., 0., 0.], 10., 40.), torus_brep(at(20.), 10., 2.));
    // The half of the tube nearer to the axis, by Pappus.
    let (whole, inner) = (PI * 4000., TAU * (10. * 2. * PI - 16. / 3.));
    let groove = boolean(&shaft, &ring, BoolOp::Cut).unwrap();
    near(vol(&groove), whole - inner);
    near(vol(&boolean(&shaft, &ring, BoolOp::Common).unwrap()), inner);
    let on = boolean(&shaft, &ring, BoolOp::Fuse).unwrap();
    near(vol(&on), whole - inner + vol(&ring));
    near(vol(&boolean(&groove, &ring, BoolOp::Fuse).unwrap()), vol(&on));
    assert!(exact(&groove) && exact(&on));
}

#[test]
fn rings_through_a_ball_and_through_each_other() {
    let ring = torus_brep(at(0.), 15., 3.);
    let o: P3 = [0.; 3];
    for other in [sphere_brep(o, [0., 0., 1.], [1., 0., 0.], 15.), torus_brep(at(2.), 17., 3.), torus_brep(at(0.), 17., 4.)] {
        let [cut, both, all] = [BoolOp::Cut, BoolOp::Common, BoolOp::Fuse].map(|op| boolean(&ring, &other, op).unwrap());
        near(vol(&cut) + vol(&both), vol(&ring));
        near(vol(&cut) + vol(&other), vol(&all));
        assert!(vol(&both) > 0.1 * vol(&ring) && exact(&all));
    }
}

/// The size of a body came from its corners, and a ring has a single one: measured as nothing, it was cut into ever
/// smaller triangles until the memory was gone.
#[test]
fn two_rings_with_nothing_in_common_but_their_size() {
    let ring = torus_brep(at(0.), 15., 4.);
    for o in [[5., 1., -1.], [5., 0., 0.], [3., 2., 1.], [20., 5., 3.]] {
        let other = torus_brep(Ax { o, ..at(0.) }, 15., 4.);
        let [cut, both, all] = [BoolOp::Cut, BoolOp::Common, BoolOp::Fuse].map(|op| vol(&boolean(&ring, &other, op).unwrap()));
        let close = |got: f64, want: f64| assert!((got - want).abs() < 1e-5 * want, "{got} for {want} at {o:?}");
        close(cut + both, vol(&ring));
        close(cut + vol(&other), all);
        assert!(both > 0.05 * vol(&ring));
    }
}
