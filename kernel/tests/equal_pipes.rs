use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gmass::volume,
    gprim::{box_brep, cylinder_brep},
};
use std::f64::consts::PI;

const X: [f64; 3] = [1., 0., 0.];
const Y: [f64; 3] = [0., 1., 0.];
const Z: [f64; 3] = [0., 0., 1.];

fn near(g: &GBrep, v: f64) {
    let got = volume(g).unwrap();
    assert!((got - v).abs() < 1e-7 * v, "volume {got}, expected {v}");
}

/// Two equal pipes on crossing axes, a seam of one through the point where the section curves
/// cross. The common volume is 16 r^3 / 3.
#[test]
fn equal_pipes_with_a_seam_at_the_crossing() {
    let (r, h) = (5., 30.);
    for x in [Z, Y] {
        let a = cylinder_brep([-15., 0., 0.], X, x, r, h);
        let b = cylinder_brep([0., -15., 0.], Y, Z, r, h);
        let (one, both) = (PI * r * r * h, 16. * r * r * r / 3.);
        near(&boolean(&a, &b, BoolOp::Fuse).unwrap(), 2. * one - both);
        near(&boolean(&a, &b, BoolOp::Cut).unwrap(), one - both);
        near(&boolean(&a, &b, BoolOp::Common).unwrap(), both);
    }
}

/// A block standing on another, a corner of it close to (not on) the round edge of a boss: the
/// gap is far above the tolerance, though below what polylines of the boundary resolve.
#[test]
fn near_miss_in_a_contact_plane() {
    let base = box_brep([-50., -50., -10.], X, Y, Z, [100., 100., 10.]);
    let boss = cylinder_brep([0., 0., 0.], Z, X, 20., 10.);
    let part = boolean(&base, &boss, BoolOp::Fuse).unwrap();
    let block = box_brep([20.002, -5., 0.], X, Y, Z, [10., 10., 10.]);
    let out = boolean(&part, &block, BoolOp::Fuse).unwrap();
    near(&out, 100_000. + PI * 4000. + 1000.);
}
