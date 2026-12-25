//! Threads cut into bolts and nuts with a profile turned along a helix. Volumes by Pappus: a groove
//! of area A at a mean radius c takes away 2 pi c A for every turn.

use bzk::gbool::{BoolOp, boolean};
use bzk::gbrep::GBrep;
use bzk::gcreate::{Profile, Seg2, revolve};
use bzk::geom::*;
use std::f64::consts::{PI, TAU};

const Z: P3 = [0.0, 0.0, 1.0];
const X: P3 = [1.0, 0.0, 0.0];
const PITCH: f64 = 1.5;

/// A trapezoid between the radii a (narrow, width PITCH / 8) and b, a little further than b on its
/// open side, turned from the height z.
fn cutter(a: f64, b: f64, wide: f64, over: f64, z: f64, turns: f64) -> GBrep {
    let slope = (wide - PITCH / 8.0) / 2.0 / (b - a).abs();
    let end = b + over * (b - a).signum();
    let (w, v) = (PITCH / 16.0, PITCH / 16.0 + slope * (end - a).abs());
    let q = [[a, z - w], [end, z - v], [end, z + v], [a, z + w]];
    let ring = (0..4).map(|k| Seg2::Line { a: q[k], b: q[(k + 1) % 4] }).collect();
    let p = Profile { o: [0.0; 3], n: [0.0, -1.0, 0.0], x: X, loops: vec![ring] };
    revolve(&p, [0.0; 3], Z, turns * TAU, PITCH).unwrap()
}

/// What a groove between the radii a and b takes away in a turn.
fn per_turn(a: f64, b: f64, wide: f64) -> f64 {
    let n = PITCH / 8.0;
    let c = a + (b - a) * (n + 2.0 * wide) / (3.0 * (n + wide));
    TAU * c * 0.5 * (b - a).abs() * (n + wide)
}

fn volume(g: &GBrep) -> f64 {
    assert_eq!(g.solids.len(), 1);
    bzk::gmass::props(g).unwrap().volume
}

fn close(is: f64, want: f64) {
    assert!((is - want).abs() < 1e-6 * want, "{is} for {want}");
}

#[test]
fn a_bolt_threaded_all_along() {
    let bolt = bzk::gprim::cylinder_brep([0.0; 3], Z, X, 5.0, 20.0);
    let t = boolean(&bolt, &cutter(4.08, 5.0, PITCH * 0.875, 0.1, -1.5, 16.0), BoolOp::Cut).unwrap();
    close(volume(&t), 500.0 * PI - 20.0 / PITCH * per_turn(4.08, 5.0, PITCH * 0.875));
    // And worked on: a slot across its end leaves one solid.
    let slot = bzk::gprim::box_brep([-6.0, -0.6, 17.0], X, [0.0, 1.0, 0.0], Z, [12.0, 1.2, 4.0]);
    assert!(volume(&boolean(&t, &slot, BoolOp::Cut).unwrap()) < volume(&t));
}

#[test]
fn a_thread_that_ends_in_the_shank() {
    let bolt = bzk::gprim::cylinder_brep([0.0; 3], Z, X, 5.0, 20.0);
    let t = boolean(&bolt, &cutter(4.08, 5.0, PITCH * 0.875, 0.1, 5.0, 6.0), BoolOp::Cut).unwrap();
    close(volume(&t), 500.0 * PI - 6.0 * per_turn(4.08, 5.0, PITCH * 0.875));
}

#[test]
fn a_nut() {
    let block = bzk::gprim::box_brep([-10.0, -10.0, 0.0], X, [0.0, 1.0, 0.0], Z, [20.0, 20.0, 12.0]);
    let hole = bzk::gprim::cylinder_brep([0.0, 0.0, -1.0], Z, X, 4.19, 14.0);
    let nut = boolean(&block, &hole, BoolOp::Cut).unwrap();
    let t = boolean(&nut, &cutter(5.0, 4.19, PITCH * 0.75, 0.2, -1.5, 11.0), BoolOp::Cut).unwrap();
    close(volume(&t), 4800.0 - 12.0 * PI * 4.19 * 4.19 - 12.0 / PITCH * per_turn(5.0, 4.19, PITCH * 0.75));
}
