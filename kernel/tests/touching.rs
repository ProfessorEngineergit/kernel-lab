//! Booleans where the solids only just meet: at a sphere's pole, along a cylinder's ruling, in a
//! corner on a round rim, across an elliptic cylinder. Volumes add up and nothing is left open.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude},
    geom::P3,
    gmass::props,
    gprim::{box_brep, cylinder_brep, sphere_brep},
};
use std::f64::consts::PI;

const X: P3 = [1.0, 0.0, 0.0];
const Y: P3 = [0.0, 1.0, 0.0];
const Z: P3 = [0.0, 0.0, 1.0];

fn block(o: P3, l: P3) -> GBrep { box_brep(o, X, Y, Z, l) }
fn volume(g: &GBrep) -> f64 { if g.faces.is_empty() { 0.0 } else { props(g).unwrap().volume } }
fn near(a: f64, b: f64) { assert!((a - b).abs() <= 1e-8 * b.abs().max(1.0), "{a} is not {b}") }
/// Every edge is used twice, once each way.
fn closed(g: &GBrep) {
    let mut n = vec![[0; 2]; g.edges.len()];
    for f in &g.faces {
        f.wires.iter().flatten().for_each(|&(e, fw)| n[e][(fw != f.rev) as usize] += 1);
    }
    assert!(n.iter().zip(&g.edges).all(|(n, e)| e.curve.is_none() || *n == [1, 1]), "open or doubled edges");
}
/// All three operations; returns fuse, cut and common part.
fn all(a: &GBrep, b: &GBrep) -> [GBrep; 3] {
    let r = [BoolOp::Fuse, BoolOp::Cut, BoolOp::Common].map(|op| boolean(a, b, op).unwrap());
    r.iter().for_each(closed);
    let v = [0, 1, 2].map(|i| volume(&r[i]));
    near(v[0] + v[2], volume(a) + volume(b));
    near(v[1] + v[2], volume(a));
    r
}

#[test]
fn a_corner_at_a_spheres_pole() {
    // An edge of the block goes through the pole, or ends there with a side touching the ball.
    let ball = sphere_brep([0.0; 3], Z, X, 5.0);
    for turn in [0.0f64, 0.7, 2.0, 5.0] {
        let (s, c) = turn.sin_cos();
        let wedge = box_brep([0.0, 0.0, 2.0], [c, s, 0.0], [-s, c, 0.0], Z, [9.0, 9.0, 6.0]);
        near(volume(&all(&ball, &wedge)[2]), PI * 9.0 * 12.0 / 12.0);
    }
    for top in [6.0, 3.0] {
        let r = all(&sphere_brep([0.0; 3], Z, X, 5.0), &block([0.0, 0.0, 2.0], [9.0, 9.0, top]));
        let cap = PI * 9.0 * (15.0 - 3.0) / 3.0;
        near(volume(&r[2]), cap / 4.0);
    }
}

#[test]
fn a_pocket_whose_corner_is_on_a_bosses_foot() {
    let plate = block([0.0; 3], [40.0, 40.0, 10.0]);
    let bossed = boolean(&plate, &cylinder_brep([20.0, 20.0, 10.0], Z, X, 4.0, 6.0), BoolOp::Fuse).unwrap();
    let r = all(&bossed, &block([22.4, 23.2, 5.0], [30.0, 30.0, 5.0]));
    near(volume(&r[2]), 17.6 * 16.8 * 5.0);
}

#[test]
fn a_plane_nearly_along_a_cylinder() {
    let tube = cylinder_brep([0.0; 3], Z, X, 5.0, 40.0);
    for lean in [1e-3f64, 1e-5, 1e-6] {
        let (s, c) = lean.sin_cos();
        let slab = box_brep([1.0, -20.0, -10.0], [c, 0.0, -s], Y, [s, 0.0, c], [30.0, 40.0, 60.0]);
        all(&tube, &slab);
    }
}

#[test]
fn a_plane_across_an_elliptic_cylinder() {
    let (a, b) = (6.0, 3.0);
    let rim = Seg2::Ellipse { c: [0.0, 0.0], major: [a, 0.0], minor: b, arc: None };
    let bar = extrude(&Profile { o: [0.0; 3], n: Z, x: X, loops: vec![vec![rim]] }, 20.0).unwrap();
    // Halved through its middle, straight and at an angle.
    for (s, c) in [(0.0, 1.0), (0.6, 0.8)] {
        let half = box_brep([-30.0 * c, -30.0, 10.0 + 30.0 * s], [c, 0.0, -s], Y, [s, 0.0, c], [60.0, 60.0, 60.0]);
        near(volume(&all(&bar, &half)[2]), PI * a * b * 10.0);
    }
}

#[test]
fn nothing_in_common_but_a_face() {
    let r = all(&block([0.0; 3], [10.0, 10.0, 10.0]), &block([3.0, 3.0, 10.0], [4.0, 4.0, 0.01]));
    assert!(r[2].faces.is_empty());
}
