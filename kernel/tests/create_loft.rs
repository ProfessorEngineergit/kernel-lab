//! Lofts, against the prismatoid formula and solids known in closed form.

use bzk::{
    gbrep::GBrep,
    gcreate::{Profile, Seg2, loft},
    geom::{P2, P3, Surface, cross, dot},
    gmass::volume,
    tess::tessellate_labeled,
};
use std::f64::consts::PI;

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

fn square(r: f64) -> Vec<Seg2> { rect(-r, -r, r, r) }

#[test]
fn frustums() {
    for ruled in [true, false] {
        let g = loft(&[flat(0.0, vec![square(10.0)]), flat(10.0, vec![square(5.0)])], ruled).unwrap();
        near(volume(&g).unwrap(), 7000.0 / 3.0, 1e-12);
        assert_eq!((g.faces.len(), count(&g, |s| matches!(s, Surface::Plane(_)))), (6, 6));
        // The other start, and the other way round.
        for top in [[[5.0, -5.0], [5.0, 5.0], [-5.0, 5.0], [-5.0, -5.0]], [[-5.0, -5.0], [-5.0, 5.0], [5.0, 5.0], [5.0, -5.0]]] {
            let g = loft(&[flat(0.0, vec![square(10.0)]), flat(10.0, vec![poly(&top)])], ruled).unwrap();
            near(volume(&g).unwrap(), 7000.0 / 3.0, 1e-12);
        }
    }
    let g = loft(&[flat(0.0, vec![circle(3.0, 1.0, 10.0)]), flat(10.0, vec![circle(3.0, 1.0, 14.0)]), flat(20.0, vec![circle(3.0, 1.0, 10.0)])], true).unwrap();
    near(volume(&g).unwrap(), 2.0 * PI * 10.0 / 3.0 * (100.0 + 140.0 + 196.0), 1e-12);
    assert_eq!(count(&g, |s| matches!(s, Surface::Cone(..))), 2);
}

#[test]
fn twisted_and_oblique() {
    // A square to a turned one: between matching corners p -> q the section is their mean, so the
    // volume is h / 6 (A0 + 4 Am + A1), Am = r² (1 + cos a) (a the turn, areas 4 r²).
    let a: f64 = 0.3;
    let (s, c) = a.sin_cos();
    let turned: Vec<P2> = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]].iter().map(|p: &P2| [c * p[0] - s * p[1], s * p[0] + c * p[1]]).collect();
    let g = loft(&[flat(0.0, vec![square(10.0)]), flat(10.0, vec![poly(&turned)])], true).unwrap();
    near(meshed(&g), 10.0 / 6.0 * (800.0 + 4.0 * 200.0 * (1.0 + c)), 1e-4);
    // The same outline moved aside: an extrusion.
    let slot = || vec![
        Seg2::Line { a: [-10.0, -5.0], b: [10.0, -5.0] }, Seg2::Arc { a: [10.0, -5.0], m: [15.0, 0.0], b: [10.0, 5.0] },
        Seg2::Line { a: [10.0, 5.0], b: [-10.0, 5.0] }, Seg2::Arc { a: [-10.0, 5.0], m: [-15.0, 0.0], b: [-10.0, -5.0] },
    ];
    let g = loft(&[flat(0.0, vec![slot()]), at([5.0, 3.0, 10.0], Z, X, vec![slot()])], true).unwrap();
    near(meshed(&g), 2000.0 + 250.0 * PI, 1e-4);
    assert_eq!((g.faces.len(), count(&g, |s| matches!(s, Surface::Extrusion(..)))), (6, 2));
}

#[test]
fn outlines_of_different_kinds() {
    // An ellipse to one across it: half axes 10 - 5v and 5 + 5v.
    let g = loft(&[flat(0.0, vec![ellipse(0.0, 0.0, 10.0, 5.0)]), flat(10.0, vec![vec![Seg2::Ellipse { c: [0.0, 0.0], major: [0.0, 10.0], minor: 5.0, arc: None }]])], true).unwrap();
    near(meshed(&g), PI * 10.0 * (50.0 + 25.0 / 6.0), 1e-4);
    // A square to a circle: four walls; the corners meet the circle at 45 degrees. The section
    // between is of second degree in the height, its middle one from chords and arcs together.
    let g = loft(&[flat(0.0, vec![square(10.0)]), flat(10.0, vec![circle(0.0, 0.0, 6.0)])], true).unwrap();
    assert_eq!(g.faces.len(), 6);
    let r = 6.0;
    let n = 20000;
    // Mean of matching points: along a side the point goes evenly, as does the angle on the arc.
    let mid = |k: usize| -> P2 {
        let t = 4.0 * k as f64 / n as f64;
        let (q, f) = ((t as usize) % 4, t.fract());
        let c: [P2; 5] = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0], [-10.0, -10.0]];
        let w = -0.75 * PI + 0.5 * PI * t;
        [0.5 * (c[q][0] + f * (c[q + 1][0] - c[q][0]) + r * w.cos()), 0.5 * (c[q][1] + f * (c[q + 1][1] - c[q][1]) + r * w.sin())]
    };
    let am: f64 = (0..n).map(|k| { let (a, b) = (mid(k), mid(k + 1)); 0.5 * (a[0] * b[1] - a[1] * b[0]) }).sum();
    near(meshed(&g), 10.0 / 6.0 * (400.0 + 4.0 * am + 36.0 * PI), 1e-4);
}

#[test]
fn smooth_through_three() {
    // Squares of half side 10, 14, 10: the side follows the parabola 10 + 16 x (1 - x), flat walls
    // between two of them.
    let g = loft(&[flat(0.0, vec![square(10.0)]), flat(10.0, vec![square(14.0)]), flat(20.0, vec![square(10.0)])], false).unwrap();
    near(meshed(&g), 80.0 * (100.0 + 320.0 / 6.0 + 256.0 / 30.0), 1e-4);
    assert_eq!(g.faces.len(), 6);
    // Circles: a turned parabola.
    let g = loft(&[flat(0.0, vec![circle(0.0, 0.0, 10.0)]), flat(10.0, vec![circle(0.0, 0.0, 14.0)]), flat(20.0, vec![circle(0.0, 0.0, 10.0)])], false).unwrap();
    near(meshed(&g), 20.0 * PI * (100.0 + 320.0 / 6.0 + 256.0 / 30.0), 1e-4);
    assert_eq!(count(&g, |s| matches!(s, Surface::Revolution(..))), 1);
    // Outlines a straight loft passes: no trace of the middle one.
    let g = loft(&[flat(0.0, vec![square(10.0)]), flat(5.0, vec![square(7.5)]), flat(10.0, vec![square(5.0)])], false).unwrap();
    near(volume(&g).unwrap(), 7000.0 / 3.0, 1e-12);
    // Many outlines: a cubic spline through all of them.
    let all: Vec<Profile> = (0..14).map(|k| flat(10.0 * k as f64, vec![square(10.0 + (k as f64).sin())])).collect();
    assert_eq!(loft(&all, false).unwrap().faces.len(), 6);
}

#[test]
fn refused() {
    // Planes that cut each other within the outlines; a loft within one plane; a hole.
    assert!(loft(&[flat(0.0, vec![square(10.0)]), at([0.0, 0.0, 5.0], [1.0, 0.0, 1.0], [1.0, 0.0, -1.0], vec![square(10.0)])], true).is_err());
    assert!(loft(&[flat(0.0, vec![square(10.0)]), at([50.0, 0.0, 0.0], Z, X, vec![square(10.0)])], true).is_err());
    assert!(loft(&[flat(0.0, vec![square(10.0), circle(0.0, 0.0, 3.0)]), flat(9.0, vec![square(10.0)])], true).is_err());
}

#[test]
fn holes_go_with_their_outlines() {
    // A square pipe that narrows; round holes that swap their places in the list.
    let ring = |z: f64, a: f64, b: f64| flat(z, vec![square(a), square(b)]);
    for ruled in [true, false] {
        let g = loft(&[ring(0.0, 10.0, 6.0), ring(10.0, 5.0, 3.0)], ruled).unwrap();
        near(volume(&g).unwrap(), 7000.0 / 3.0 * (1.0 - 0.36), 1e-12);
        assert_eq!(g.faces.len(), 10);
        let holes = |z: f64, f: f64, swap: bool| {
            let mut l = vec![square(10.0 * f), circle(-5.0 * f, 0.0, 2.0 * f), circle(5.0 * f, 0.0, 3.0 * f)];
            if swap { l.swap(1, 2) }
            flat(z, l)
        };
        let g = loft(&[holes(0.0, 1.0, false), holes(10.0, 0.5, true)], ruled).unwrap();
        near(meshed(&g), 7.0 / 12.0 * 10.0 * (400.0 - 13.0 * PI), 1e-3);
        assert_eq!(g.faces.len(), 8);
    }
    // Smooth through three.
    let g = loft(&[ring(0.0, 10.0, 6.0), ring(10.0, 5.0, 3.0), ring(20.0, 10.0, 6.0)], false).unwrap();
    // The side at height 10 (1 + x) is 5 (1 + x²).
    near(meshed(&g), 0.64 * 4.0 * 25.0 * 10.0 * 2.0 * (1.0 + 2.0 / 3.0 + 0.2), 1e-3);
    assert!(loft(&[ring(0.0, 10.0, 6.0), flat(10.0, vec![square(5.0)])], true).is_err());
}

/// Two splines of an outline that go on into each other do so in every outline; the walls between must too, though
/// the speeds of the two stand in another relation in each.
#[test]
fn walls_go_on_smoothly_where_their_outlines_do() {
    // A drop with a smooth joint at the far side: speeds a and b into and out of it.
    let drop = |z: f64, w: f64, turn: f64, a: f64, b: f64| {
        let q = |x: f64, y: f64| [x * turn.cos() - y * turn.sin(), x * turn.sin() + y * turn.cos()];
        let p = |v: &[P2]| Seg2::Spline { poles: v.iter().map(|v| q(v[0], v[1])).collect() };
        flat(z, vec![vec![p(&[[0.0, 0.0], [w, -w], [2.0 * w, -a], [2.0 * w, 0.0]]), p(&[[2.0 * w, 0.0], [2.0 * w, b], [w, w], [0.0, 0.0]])]])
    };
    for n in [3, 4] {
        let all = [drop(0.0, 8.0, 0.0, 5.0, 5.0), drop(20.0, 6.0, 0.4, 2.0, 6.0), drop(45.0, 5.0, 0.9, 6.0, 2.0), drop(60.0, 4.0, 1.0, 3.0, 3.0)];
        let g = loft(&all[..n], false).unwrap();
        near(bzk::gmass::props(&g).unwrap().volume, meshed(&g), 1e-4);
        let normal = |f: usize, p: P3| {
            let s = &g.faces[f].surf;
            let uv = s.invert(p, None);
            let m = s.normal(uv[0], uv[1]);
            let l = dot(m, m).sqrt() * if g.faces[f].rev { -1.0 } else { 1.0 };
            [m[0] / l, m[1] / l, m[2] / l]
        };
        let mut smooth = 0;
        for (e, ed) in g.edges.iter().enumerate() {
            let on: Vec<usize> = (0..g.faces.len()).filter(|&f| g.faces[f].wires.iter().flatten().any(|u| u.0 == e)).collect();
            let c = ed.curve.as_ref().unwrap();
            let (p, q) = (c.at(ed.t0), c.at(ed.t1));
            if (p[2] - q[2]).abs() < 1.0 || p[0].hypot(p[1]) < 1.0 {
                continue;
            }
            smooth += 1;
            for k in 0..=20 {
                let p = c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 20.0);
                let x = cross(normal(on[0], p), normal(on[1], p));
                assert!(dot(x, x).sqrt() < 1e-7, "{n} outlines: a turn of {:e} at {p:?}", dot(x, x).sqrt());
            }
        }
        assert_eq!(smooth, 1);
    }
}
