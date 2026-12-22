//! Outlines turned about an axis, against Pappus: the angle times the outline's first moment.

use bzk::{
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude, revolve},
    geom::{P2, P3, Surface, cross, dot},
    gmass::volume,
    tess::tessellate_labeled,
};
use std::f64::consts::{PI, TAU};

const X: P3 = [1.0, 0.0, 0.0];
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

/// In the plane y = 0, first coordinate x (the distance from the axis z), second z.
fn side(loops: Vec<Vec<Seg2>>) -> Profile { at([0.0; 3], [0.0, -1.0, 0.0], X, loops) }

fn turn(loops: Vec<Vec<Seg2>>, angle: f64) -> GBrep { revolve(&side(loops), [0.0; 3], Z, angle, 0.0).unwrap() }

#[test]
fn part_turns() {
    let g = turn(vec![rect(10.0, 0.0, 14.0, 3.0)], 2.0);
    near(volume(&g).unwrap(), 2.0 * 12.0 * 12.0, 1e-12);
    assert_eq!((g.faces.len(), count(&g, |s| matches!(s, Surface::Cyl(..)))), (6, 2));
    // A negative angle turns the other way.
    let g = turn(vec![rect(10.0, 0.0, 14.0, 3.0)], -2.0);
    near(volume(&g).unwrap(), 288.0, 1e-12);
    assert!(g.verts.iter().all(|v| v.p[1] < 1e-9));
    // A ring with a hollow, half round.
    let g = turn(vec![circle(10.0, 0.0, 3.0), circle(10.5, 0.0, 1.0)], PI);
    near(volume(&g).unwrap(), PI * PI * (90.0 - 10.5), 1e-10);
    assert_eq!(count(&g, |s| matches!(s, Surface::Torus(..))), 2);
}

#[test]
fn outlines_on_the_axis() {
    // Along it: a slice of a cylinder.
    let g = turn(vec![rect(0.0, 0.0, 5.0, 2.0)], 1.0);
    near(volume(&g).unwrap(), 25.0, 1e-12);
    assert_eq!(g.faces.len(), 5);
    // In one corner: two cones that end there.
    let g = turn(vec![poly(&[[0.0, 0.0], [4.0, -4.0], [8.0, 0.0], [4.0, 4.0]])], 1.0);
    near(volume(&g).unwrap(), 128.0, 1e-12);
    assert_eq!(count(&g, |s| matches!(s, Surface::Cone(..))), 4);
    // A half disc: a slice of a ball.
    let half = vec![Seg2::Arc { a: [0.0, -3.0], m: [3.0, 0.0], b: [0.0, 3.0] }, Seg2::Line { a: [0.0, 3.0], b: [0.0, -3.0] }];
    let g = turn(vec![half], 1.5);
    near(volume(&g).unwrap(), 1.5 * 2.0 * 27.0 / 3.0, 1e-12);
    assert_eq!(count(&g, |s| matches!(s, Surface::Sphere(..))), 1);
}

#[test]
fn ellipses_and_splines() {
    let g = turn(vec![ellipse(10.0, 0.0, 3.0, 2.0)], 2.0);
    near(meshed(&g), 2.0 * 10.0 * 6.0 * PI, 2e-4);
    assert_eq!(g.faces.len(), 3);
    // Whole, with a hollow: two shells.
    let g = turn(vec![ellipse(10.0, 0.0, 3.0, 2.0), circle(10.0, 0.0, 1.0)], TAU);
    near(meshed(&g), TAU * 10.0 * (6.0 - 1.0) * PI, 2e-4);
    assert_eq!((g.solids.len(), g.shells.len()), (1, 2));
    // Under a cubic arch: 9 * 4 * ((2 + 2) / 20 + 4 / 15) of area, its middle at x = 10.
    let arch = vec![Seg2::Spline { poles: vec![[6.0, 0.0], [8.0, 4.0], [12.0, 4.0], [14.0, 0.0]] }, Seg2::Line { a: [14.0, 0.0], b: [6.0, 0.0] }];
    let g = turn(vec![arch], 3.0);
    near(meshed(&g), 3.0 * 10.0 * 16.8, 2e-4);
}

#[test]
fn screws() {
    // The outline's plane goes through the axis: the rise leaves the volume of the turn.
    for (turns, pitch) in [(3.0, 3.0), (0.4, 1.0), (1.5, -3.0)] {
        let g = revolve(&side(vec![rect(10.0, 0.0, 12.0, 1.0)]), [0.0; 3], Z, turns * TAU, pitch).unwrap();
        near(meshed(&g), turns * TAU * 22.0, 3e-4);
        assert_eq!(g.faces.len(), 6);
    }
    // Turns that would run into each other, or touch.
    for pitch in [0.5, 1.0] {
        assert!(revolve(&side(vec![rect(10.0, 0.0, 12.0, 1.0)]), [0.0; 3], Z, 3.0 * TAU, pitch).is_err());
    }
}

#[test]
fn refused() {
    // Over the axis; without an angle; an outline that crosses itself.
    assert!(revolve(&side(vec![rect(-1.0, 0.0, 5.0, 2.0)]), [0.0; 3], Z, 1.0, 0.0).is_err());
    assert!(revolve(&side(vec![rect(1.0, 0.0, 5.0, 2.0)]), [0.0; 3], Z, 0.0, 0.0).is_err());
    assert!(revolve(&side(vec![poly(&[[1.0, 0.0], [5.0, 4.0], [5.0, 0.0], [1.0, 4.0]])]), [0.0; 3], Z, 1.0, 0.0).is_err());
}

#[test]
fn extruded_ellipse() {
    let g = extrude(&at([0.0; 3], Z, X, vec![ellipse(0.0, 0.0, 10.0, 5.0), ellipse(1.0, 0.0, 4.0, 2.0)]), -7.0).unwrap();
    near(meshed(&g), 7.0 * PI * (50.0 - 8.0), 2e-4);
    assert!(g.verts.iter().all(|v| v.p[2] < 1e-12));
}
