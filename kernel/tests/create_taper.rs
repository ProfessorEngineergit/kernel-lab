//! Extrusions with leaning walls, against Steiner's formula: an outline of area a and length l whose
//! walls move in by s has the area a - l s + (corners' share) s².

use bzk::{
    gbrep::GBrep,
    gcreate::{Profile, Seg2, taper},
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
fn flat(z: f64, loops: Vec<Vec<Seg2>>) -> Profile { at([0.0, 0.0, z], Z, X, loops) }
fn near(a: f64, b: f64, rel: f64) { assert!((a - b).abs() <= rel * b.abs(), "{a} is not {b}") }
/// Volume within a fine mesh, for walls without a closed form.
fn meshed(g: &GBrep) -> f64 {
    let m = tessellate_labeled(g, 2e-4, 0.05, 0.5, None).unwrap();
    let p = |i: u32| m.pos[i as usize];
    m.idx.chunks(3).map(|t| dot(p(t[0]), cross(p(t[1]), p(t[2]))) / 6.0).sum()
}
fn count(g: &GBrep, f: fn(&Surface) -> bool) -> usize { g.faces.iter().filter(|x| f(&x.surf)).count() }

/// Volume when the section's area falls from a by l s, and c s² comes back.
fn steiner(a: f64, l: f64, c: f64, h: f64, angle: f64) -> f64 {
    let t = angle.tan();
    a * h - l * t * h * h / 2.0 + c * t * t * h.powi(3) / 3.0
}

#[test]
fn cones_and_planes() {
    let a = 5f64.to_radians();
    let g = taper(&flat(0.0, vec![circle(1.0, 2.0, 10.0)]), 10.0, a).unwrap();
    near(volume(&g).unwrap(), steiner(100.0 * PI, 20.0 * PI, PI, 10.0, a), 1e-12);
    let slot = vec![
        Seg2::Line { a: [-10.0, -5.0], b: [10.0, -5.0] }, Seg2::Arc { a: [10.0, -5.0], m: [15.0, 0.0], b: [10.0, 5.0] },
        Seg2::Line { a: [10.0, 5.0], b: [-10.0, 5.0] }, Seg2::Arc { a: [-10.0, 5.0], m: [-15.0, 0.0], b: [-10.0, -5.0] },
    ];
    // Down and out.
    let g = taper(&flat(0.0, vec![slot]), -10.0, -a).unwrap();
    near(volume(&g).unwrap(), steiner(200.0 + 25.0 * PI, 40.0 + 10.0 * PI, PI, 10.0, -a), 1e-12);
    // The hole's walls lean into the material too: it widens.
    let g = taper(&flat(0.0, vec![rect(-10.0, -10.0, 10.0, 10.0), circle(0.0, 0.0, 4.0)]), 10.0, a).unwrap();
    near(volume(&g).unwrap(), steiner(400.0, 80.0, 4.0, 10.0, a) - steiner(16.0 * PI, 8.0 * PI, PI, 10.0, -a), 1e-12);
    assert_eq!((g.faces.len(), count(&g, |s| matches!(s, Surface::Cone(..)))), (7, 1));
    let g = taper(&flat(0.0, vec![rect(-10.0, -10.0, 10.0, 10.0), rect(-4.0, -4.0, 4.0, 4.0)]), 10.0, a).unwrap();
    near(volume(&g).unwrap(), steiner(400.0, 80.0, 4.0, 10.0, a) - steiner(64.0, 32.0, 4.0, 10.0, -a), 1e-12);
}

#[test]
fn curved_corners() {
    // A half disc of radius r: at the inset s, the disc r - s cut off at the height s.
    let (r, h, a) = (5.0, 4.0, 10f64.to_radians());
    let half = vec![Seg2::Arc { a: [r, 0.0], m: [0.0, r], b: [-r, 0.0] }, Seg2::Line { a: [-r, 0.0], b: [r, 0.0] }];
    for (d, a) in [(h, a), (-h, a), (h, -a)] {
        let g = taper(&flat(0.0, vec![half.clone()]), d, a).unwrap();
        let n = 2000;
        let want: f64 = (0..n).map(|k| {
            let s = (k as f64 + 0.5) / n as f64 * h * a.tan();
            let q = r - s;
            (q * q * (s / q).acos() - s * (q * q - s * s).sqrt()) * h / n as f64
        }).sum();
        near(meshed(&g), want, 2e-4);
        assert_eq!(g.faces.len(), 4);
    }
}

#[test]
fn ellipses_and_splines() {
    // A smooth convex outline: Steiner with the whole turn.
    let a = 5f64.to_radians();
    let g = taper(&flat(0.0, vec![ellipse(0.0, 0.0, 10.0, 5.0)]), 10.0, a).unwrap();
    let n = 4096;
    let round: f64 = (0..n).map(|k| { let t = TAU * k as f64 / n as f64; (100.0 * t.sin().powi(2) + 25.0 * t.cos().powi(2)).sqrt() * TAU / n as f64 }).sum();
    near(meshed(&g), steiner(50.0 * PI, round, PI, 10.0, a), 1e-4);
    // A cubic arch on its chord, 34.2 of area: less with walls that lean in, more out.
    let arch = vec![Seg2::Spline { poles: vec![[-5.0, 0.0], [-4.0, 6.0], [4.0, 6.0], [5.0, 0.0]] }, Seg2::Line { a: [5.0, 0.0], b: [-5.0, 0.0] }];
    let (i, o) = (taper(&flat(0.0, vec![arch.clone()]), 4.0, 2.0 * a).unwrap(), taper(&flat(0.0, vec![arch]), 4.0, -2.0 * a).unwrap());
    assert!(meshed(&i) < 4.0 * 34.2 && meshed(&o) > 4.0 * 34.2);
    assert_eq!((i.faces.len(), o.faces.len()), (4, 4));
}

/// Rounded and cut corners smaller than the way the walls go: each closes in a tip, and the corner is sharp
/// above it.
#[test]
fn corners_that_close() {
    let (h, a, n) = (20.0, 10f64.to_radians(), 20.0);
    let t = a.tan();
    // Between a corner of the square at the inset s and its round of radius 1 - s, or its cut.
    let up = 1.0 / t;
    let round = (1.0 - PI / 4.0) * up / 3.0;
    let q = 0.5f64.sqrt();
    let arc = |a: P2, b: P2, c: P2, o: P2| Seg2::Arc { a, m: [c[0] + q * o[0], c[1] + q * o[1]], b };
    let line = |a: P2, b: P2| Seg2::Line { a, b };
    let one = vec![line([0.0, 0.0], [n, 0.0]), line([n, 0.0], [n, n - 1.0]), arc([n, n - 1.0], [n - 1.0, n], [n - 1.0, n - 1.0], [1.0, 1.0]), line([n - 1.0, n], [0.0, n]), line([0.0, n], [0.0, 0.0])];
    let all = vec![
        line([1.0, 0.0], [n - 1.0, 0.0]), arc([n - 1.0, 0.0], [n, 1.0], [n - 1.0, 1.0], [1.0, -1.0]),
        line([n, 1.0], [n, n - 1.0]), arc([n, n - 1.0], [n - 1.0, n], [n - 1.0, n - 1.0], [1.0, 1.0]),
        line([n - 1.0, n], [1.0, n]), arc([1.0, n], [0.0, n - 1.0], [1.0, n - 1.0], [-1.0, 1.0]),
        line([0.0, n - 1.0], [0.0, 1.0]), arc([0.0, 1.0], [1.0, 0.0], [1.0, 1.0], [-1.0, -1.0]),
    ];
    let cut = poly(&[[0.0, 0.0], [n, 0.0], [n, n - 1.0], [n - 1.0, n], [0.0, n]]);
    // The cut and the lines beside it all move by one: a cut of length root 2 is gone after 1 + 1 / root 2.
    let nick = 0.5 * (1.0 + q) / t / 3.0;
    let full = steiner(n * n, 4.0 * n, 4.0, h, a);
    for (l, less, faces) in [(one.clone(), round, 7), (all, 4.0 * round, 10), (cut, nick, 7)] {
        for d in [h, -h] {
            let g = taper(&flat(3.0, vec![l.clone()]), d, a).unwrap();
            near(volume(&g).unwrap(), full - less, 1e-12);
            assert_eq!(g.faces.len(), faces);
        }
    }
    // In a hole the same corner closes when the walls lean the other way.
    let hole = |l: Vec<Seg2>| flat(0.0, vec![rect(-20.0, -20.0, 60.0, 60.0), l]);
    let g = taper(&hole(one), h, -a).unwrap();
    near(volume(&g).unwrap(), steiner(6400.0, 320.0, 4.0, h, -a) - (full - round), 1e-12);
    assert!(g.faces.iter().any(|f| matches!(f.surf, Surface::Cone(..)) && f.wires[0].iter().any(|&(e, _)| g.edges[e].curve.is_none())));
}

#[test]
fn refused() {
    // A circle gone before the top; a hole that reaches the wall; a hollow curve that leaves the
    // line beside it.
    assert!(taper(&flat(0.0, vec![circle(0.0, 0.0, 2.0)]), 20.0, 0.2).is_err());
    assert!(taper(&flat(0.0, vec![rect(-10.0, -10.0, 10.0, 10.0), circle(5.0, 0.0, 4.0)]), 10.0, 0.18).is_err());
    let bite = vec![
        Seg2::Line { a: [-5.0, 0.0], b: [5.0, 0.0] }, Seg2::Line { a: [5.0, 0.0], b: [5.0, 6.0] },
        Seg2::Arc { a: [5.0, 6.0], m: [0.0, 3.0], b: [-5.0, 6.0] }, Seg2::Line { a: [-5.0, 6.0], b: [-5.0, 0.0] },
    ];
    assert!(taper(&flat(0.0, vec![bite]), 4.0, -0.17).is_err());
}
