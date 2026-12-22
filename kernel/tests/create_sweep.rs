//! Outlines carried along paths, against the outline's area times the way of its middle.

use bzk::{
    gbrep::GBrep,
    gcreate::{Profile, Seg2, sweep},
    geom::{P2, P3, Surface, cross, dot},
    gmass::volume,
    tess::tessellate_labeled,
};
use std::f64::consts::{PI, TAU};

const X: P3 = [1.0, 0.0, 0.0];
const Y: P3 = [0.0, 1.0, 0.0];
const Z: P3 = [0.0, 0.0, 1.0];

fn poly(p: &[P2]) -> Vec<Seg2> { (0..p.len()).map(|i| Seg2::Line { a: p[i], b: p[(i + 1) % p.len()] }).collect() }
fn rect(a: f64, b: f64, c: f64, d: f64) -> Vec<Seg2> { poly(&[[a, b], [c, b], [c, d], [a, d]]) }
fn circle(x: f64, y: f64, r: f64) -> Vec<Seg2> { vec![Seg2::Circle { c: [x, y], r }] }
fn ellipse(x: f64, y: f64, a: f64, b: f64) -> Vec<Seg2> { vec![Seg2::Ellipse { c: [x, y], major: [a, 0.0], minor: b, arc: None }] }
/// A sketch in the plane through o with normal n and direction x.
fn at(o: P3, n: P3, x: P3, loops: Vec<Vec<Seg2>>) -> Profile { Profile { o, n, x, loops } }
fn near(a: f64, b: f64, rel: f64) { assert!((a - b).abs() <= rel * b.abs(), "{a} is not {b}") }
/// Volume within a fine mesh, for walls without a closed form.
fn meshed(g: &GBrep) -> f64 {
    let m = tessellate_labeled(g, 2e-4, 0.05, 0.5, None).unwrap();
    let p = |i: u32| m.pos[i as usize];
    m.idx.chunks(3).map(|t| dot(p(t[0]), cross(p(t[1]), p(t[2]))) / 6.0).sum()
}
fn count(g: &GBrep, f: fn(&Surface) -> bool) -> usize { g.faces.iter().filter(|x| f(&x.surf)).count() }

/// In the plane x = 0, coordinates y and z.
fn across(loops: Vec<Vec<Seg2>>) -> Profile { at([0.0; 3], X, Y, loops) }
fn path(l: Vec<Seg2>) -> Profile { at([0.0; 3], Z, X, vec![l]) }
fn square() -> Profile { across(vec![rect(-1.0, -1.0, 1.0, 1.0)]) }
fn l(a: P2, b: P2) -> Seg2 { Seg2::Line { a, b } }

/// Along x, then a quarter turn of radius 10 to the left.
fn hook() -> Profile {
    let c = 10.0 * 0.5f64.sqrt();
    path(vec![l([0.0, 0.0], [20.0, 0.0]), Seg2::Arc { a: [20.0, 0.0], m: [20.0 + c, 10.0 - c], b: [30.0, 10.0] }])
}

#[test]
fn lines_and_arcs() {
    let g = sweep(&square(), &hook()).unwrap();
    near(volume(&g).unwrap(), 4.0 * (20.0 + 5.0 * PI), 1e-12);
    assert_eq!((g.faces.len(), count(&g, |s| matches!(s, Surface::Cyl(..)))), (10, 2));
    // Three to the inside: the middle's way on the arc is shorter.
    let g = sweep(&across(vec![rect(2.0, 1.0, 4.0, 3.0)]), &hook()).unwrap();
    near(volume(&g).unwrap(), 4.0 * (20.0 + 3.5 * PI), 1e-12);
    // A pipe.
    let g = sweep(&across(vec![circle(0.0, 0.0, 2.0), circle(0.0, 0.0, 1.0)]), &hook()).unwrap();
    near(volume(&g).unwrap(), 3.0 * PI * (20.0 + 5.0 * PI), 1e-11);
}

#[test]
fn mitred_corners() {
    let g = sweep(&square(), &path(vec![l([0.0, 0.0], [20.0, 0.0]), l([20.0, 0.0], [20.0, 15.0])])).unwrap();
    near(volume(&g).unwrap(), 4.0 * 35.0, 1e-12);
    assert_eq!(g.faces.len(), 10);
    let g = sweep(&across(vec![circle(0.0, 0.0, 1.0)]), &path(vec![l([0.0, 0.0], [20.0, 0.0]), l([20.0, 0.0], [20.0, 15.0])])).unwrap();
    near(meshed(&g), PI * 35.0, 1e-3);
    // Round a square: a frame.
    let g = sweep(&square(), &path(poly(&[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]]))).unwrap();
    near(volume(&g).unwrap(), 320.0, 1e-12);
    assert_eq!((g.faces.len(), g.shells.len()), (16, 1));
}

#[test]
fn closed_paths() {
    let g = sweep(&at([10.0, 0.0, 0.0], Y, X, vec![rect(-1.0, -1.0, 1.0, 1.0)]), &path(circle(0.0, 0.0, 10.0))).unwrap();
    near(volume(&g).unwrap(), 80.0 * PI, 1e-12);
    assert_eq!(g.faces.len(), 4);
    // Round an ellipse of the half axes 20 and 12: the middle stays on it.
    let g = sweep(&at([20.0, 0.0, 0.0], Y, X, vec![circle(0.0, 0.0, 1.0)]), &path(ellipse(0.0, 0.0, 20.0, 12.0))).unwrap();
    let n = 4096;
    let round: f64 = (0..n).map(|k| { let t = TAU * k as f64 / n as f64; (400.0 * t.sin().powi(2) + 144.0 * t.cos().powi(2)).sqrt() * TAU / n as f64 }).sum();
    near(meshed(&g), PI * round, 1e-3);
}

#[test]
fn along_a_spline() {
    // Middle on the path: area times length.
    let q = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [20.0, 10.0]];
    let g = sweep(&square(), &path(vec![Seg2::Spline { poles: q.to_vec() }])).unwrap();
    let n = 4096;
    let len: f64 = (0..n).map(|k| {
        let t = (k as f64 + 0.5) / n as f64;
        let d = |i: usize| 3.0 * ((1.0 - t).powi(2) * (q[1][i] - q[0][i]) + 2.0 * t * (1.0 - t) * (q[2][i] - q[1][i]) + t * t * (q[3][i] - q[2][i]));
        d(0).hypot(d(1)) / n as f64
    }).sum();
    near(meshed(&g), 4.0 * len, 1e-4);
    // Top and bottom stay in their planes.
    assert_eq!((g.faces.len(), count(&g, |s| matches!(s, Surface::Plane(_)))), (6, 4));
}

#[test]
fn refused() {
    // The outline reaches over the centre of the bend.
    assert!(sweep(&across(vec![circle(0.0, 0.0, 11.0)]), &hook()).is_err());
    // A path in the outline's own plane, and one that crosses itself.
    assert!(sweep(&square(), &at([0.0; 3], X, Y, vec![vec![l([0.0, 0.0], [9.0, 0.0]), l([9.0, 0.0], [9.0, 9.0])]])).is_err());
    let x = vec![l([0.0, 0.0], [20.0, 0.0]), l([20.0, 0.0], [20.0, 10.0]), l([20.0, 10.0], [10.0, 10.0]), l([10.0, 10.0], [10.0, -10.0])];
    assert!(sweep(&square(), &path(x)).is_err());
}
