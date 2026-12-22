//! Openings that go over smoothly into kept walls, against volumes in closed form.

use bzk::{
    gbrep::GBrep,
    geom::{Curve, P3, Surface, dist},
    gfillet::blend,
    gmass::volume,
    gprim::{box_brep, cylinder_brep},
    gshell::shell,
};
use std::f64::consts::PI;

const X: P3 = [1.0, 0.0, 0.0];
const Y: P3 = [0.0, 1.0, 0.0];
const Z: P3 = [0.0, 0.0, 1.0];

fn top(g: &GBrep) -> usize {
    g.faces.iter().position(|f| matches!(f.surf, Surface::Plane(a) if a.z[2].abs() > 0.999 && (a.o[2] - 10.).abs() < 1e-9)).unwrap()
}

/// Opens the top of `g`; the volume left, and the number of faces.
fn check(g: &GBrep, inner: f64, faces: usize) {
    let v = volume(g).unwrap() - inner;
    let r = shell(g, &[top(g)], 1.).unwrap();
    assert!((volume(&r).unwrap() - v).abs() < 1e-9 * v, "{} != {v}", volume(&r).unwrap());
    assert_eq!(r.faces.len(), faces);
}

#[test]
fn a_round_rim_ends_in_a_ring() {
    let g = cylinder_brep([0., 0., 0.], Z, X, 10., 10.);
    let rim = g.edges.iter().position(|e| matches!(e.curve, Some(Curve::Circle { .. })) && (g.verts[e.v0].p[2] - 10.).abs() < 1e-9).unwrap();
    let g = blend(&g, &[rim], 3., true).unwrap();
    // Over s from the round's foot: a disc of radius 7 + sqrt(4 - s^2).
    let round = PI * (2. * 49. + 14. * PI + 8. - 8. / 3.);
    check(&g, PI * 81. * 6. + round + PI * 49., 3 + 3 + 1);
}

#[test]
fn round_edges_beside_flat_walls() {
    // The block's upper edges along x, one or both rounded with radius 3.
    let block = box_brep([-10., -10., 0.], X, Y, Z, [20., 20., 10.]);
    let edge = |y: f64| {
        let at = |v: usize| block.verts[v].p;
        block.edges.iter().position(|e| [at(e.v0), at(e.v1)].iter().all(|p| (p[1] - y).abs() < 1e-9 && (p[2] - 10.).abs() < 1e-9) && dist(at(e.v0), at(e.v1)) > 1.).unwrap()
    };
    let (a, b) = (edge(-10.), edge(10.));
    // One side of the inner section: 9 wide up to z = 7, then the round, then the opening.
    let (round, square) = (9. * 6. + 14. + PI + 7., 9. * 9.);
    check(&blend(&block, &[a, b], 3., true).unwrap(), 18. * 2. * round, 7 + 7 + 2 + 2);
    check(&blend(&block, &[a], 3., true).unwrap(), 18. * (round + square), 6 + 6 + 1 + 1);
}
