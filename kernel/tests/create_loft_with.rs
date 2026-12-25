//! Lofts with directions at their ends, to points, along guides and centre lines, and closed ones,
//! against closed forms and integrals over the sections, both worked out here on their own.

use bzk::{
    gbrep::GBrep,
    gcreate::{LoftEnd, LoftOptions, LoftSection, Profile, Seg2, Seg3, extrude, loft_with, revolve, taper},
    geom::{P2, P3, Surface, cross, dist, dot, len, madd, mul, sub, unit},
    gmass::props,
};
use std::f64::consts::{PI, TAU};

const X: P3 = [1.0, 0.0, 0.0];
const Z: P3 = [0.0, 0.0, 1.0];

fn poly(p: &[P2]) -> Vec<Seg2> { (0..p.len()).map(|i| Seg2::Line { a: p[i], b: p[(i + 1) % p.len()] }).collect() }
fn rect(a: f64, b: f64) -> Vec<Seg2> { poly(&[[-a, -b], [a, -b], [a, b], [-a, b]]) }
fn circle(x: f64, y: f64, r: f64) -> Vec<Seg2> { vec![Seg2::Circle { c: [x, y], r }] }
fn slot(a: f64, r: f64) -> Vec<Seg2> {
    vec![
        Seg2::Line { a: [-a, -r], b: [a, -r] }, Seg2::Arc { a: [a, -r], m: [a + r, 0.0], b: [a, r] },
        Seg2::Line { a: [a, r], b: [-a, r] }, Seg2::Arc { a: [-a, r], m: [-a - r, 0.0], b: [-a, -r] },
    ]
}
fn at(o: P3, n: P3, x: P3, loops: Vec<Vec<Seg2>>) -> Profile { Profile { o, n, x, loops } }
fn flat(z: f64, l: Vec<Seg2>) -> Profile { at([0.0, 0.0, z], Z, X, vec![l]) }
fn near(a: f64, b: f64, rel: f64) { assert!((a - b).abs() <= rel * b.abs(), "{a} is not {b}: {:e}", (a - b) / b) }
fn volume(g: &GBrep) -> f64 { props(g).unwrap().volume }
fn count(g: &GBrep, f: fn(&Surface) -> bool) -> usize { g.faces.iter().filter(|x| f(&x.surf)).count() }
fn simpson(a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> f64 {
    let n = 1000;
    let h = (b - a) / n as f64;
    (0..=n).map(|k| f(a + h * k as f64) * if k == 0 || k == n { 1.0 } else if k % 2 == 1 { 4.0 } else { 2.0 }).sum::<f64>() * h / 3.0
}
/// The cubic from p to q with the slopes s and t, and its slope.
fn cubic(p: f64, q: f64, s: f64, t: f64) -> impl Fn(f64) -> (f64, f64) {
    let (c, d) = (3.0 * (q - p) - 2.0 * s - t, 2.0 * (p - q) + s + t);
    move |x| (p + x * (s + x * (c + x * d)), s + x * (2.0 * c + 3.0 * x * d))
}
fn ends<'a>(start: LoftEnd<'a>, end: LoftEnd<'a>) -> LoftOptions<'a> { LoftOptions { start, end, ..Default::default() } }
fn between(a: &Profile, b: &Profile, o: &LoftOptions) -> GBrep { loft_with(&[LoftSection::Profile(a), LoftSection::Profile(b)], o).unwrap() }
fn to_point(a: &Profile, p: P3, o: &LoftOptions) -> GBrep { loft_with(&[LoftSection::Profile(a), LoftSection::Point(p)], o).unwrap() }
/// The least distance of a point from the solid's faces.
fn off(g: &GBrep, p: P3) -> f64 {
    g.faces.iter().map(|f| { let q = f.surf.invert(p, None); dist(f.surf.at(q[0], q[1]), p) }).fold(f64::INFINITY, f64::min)
}
fn arc(a: P3, m: P3, b: P3) -> Vec<Seg3> { vec![Seg3::Arc { a, m, b }] }
/// Unit normals of the walls where they start on the plane at height z, with the points.
fn leaving(g: &GBrep, z: f64) -> Vec<(P3, P3)> {
    let mut out = Vec::new();
    for f in &g.faces {
        if matches!(&f.surf, Surface::Plane(a) if a.z[2].abs() > 0.999) { continue }
        for (e, _) in f.wires.iter().flatten() {
            let e = &g.edges[*e];
            let Some(c) = &e.curve else { continue };
            for k in 0..=10 {
                let p = c.at(e.t0 + (e.t1 - e.t0) * (0.02 + 0.096 * k as f64));
                if (p[2] - z).abs() < 1e-7 {
                    let q = f.surf.invert(p, None);
                    assert!(dist(f.surf.at(q[0], q[1]), p) < 1e-7);
                    out.push((p, unit(f.surf.normal(q[0], q[1]))));
                }
            }
        }
    }
    assert!(!out.is_empty());
    out
}

#[test]
fn square_to_the_outlines() {
    // Squares: the side goes from 10 to 5 and the height from 0 to 10, each as a cubic; the
    // speed at the ends is the root mean square way of the corners.
    let d = 150f64.sqrt();
    for (s0, s1) in [(1.0, 1.0), (0.4, 1.7)] {
        let g = between(&flat(0.0, rect(10.0, 10.0)), &flat(10.0, rect(5.0, 5.0)), &ends(LoftEnd::Square(s0), LoftEnd::Square(s1)));
        let (z, a) = (cubic(0.0, 10.0, s0 * d, s1 * d), cubic(10.0, 5.0, 0.0, 0.0));
        near(volume(&g), simpson(0.0, 1.0, &|x| 4.0 * a(x).0.powi(2) * z(x).1), 1e-10);
        for h in [0.0, 10.0] {
            assert!(leaving(&g, h).iter().all(|(_, n)| n[2].abs() < 1e-9));
        }
    }
    // Only at the start: a parabola each.
    let g = between(&flat(0.0, rect(10.0, 10.0)), &flat(10.0, rect(5.0, 5.0)), &ends(LoftEnd::Square(1.0), LoftEnd::Free));
    near(volume(&g), simpson(0.0, 1.0, &|x| 4.0 * (10.0 - 5.0 * x * x).powi(2) * (d + 2.0 * (10.0 - d) * x)), 1e-10);
    // At an angle, outwards from the start and at the end.
    let g = between(&flat(0.0, rect(10.0, 10.0)), &flat(10.0, rect(5.0, 5.0)), &ends(LoftEnd::Angle(0.5, 1.0), LoftEnd::Angle(0.2, 1.0)));
    let (z, a) = (cubic(0.0, 10.0, d, d), cubic(10.0, 5.0, d * 0.5f64.tan(), -d * 0.2f64.tan()));
    near(volume(&g), simpson(0.0, 1.0, &|x| 4.0 * a(x).0.powi(2) * z(x).1), 1e-10);
    assert!(leaving(&g, 0.0).iter().all(|(_, n)| (n[2].abs() - 0.5f64.sin()).abs() < 1e-9));
    // Round: a turned cubic. Equal outlines: a cylinder, straight walls.
    let g = between(&flat(0.0, circle(0.0, 0.0, 10.0)), &flat(10.0, circle(0.0, 0.0, 5.0)), &ends(LoftEnd::Square(1.0), LoftEnd::Square(1.0)));
    assert_eq!((g.faces.len(), count(&g, |s| matches!(s, Surface::Revolution(..)))), (3, 1));
    let g = between(&flat(0.0, slot(8.0, 3.0)), &flat(10.0, slot(8.0, 3.0)), &ends(LoftEnd::Square(1.5), LoftEnd::Square(1.0)));
    near(volume(&g), 10.0 * (96.0 + 9.0 * PI), 1e-12);
    assert_eq!((count(&g, |s| matches!(s, Surface::Cyl(..))), count(&g, |s| matches!(s, Surface::Plane(_)))), (2, 4));
    // Three outlines: the spline's two pieces, solved here for the slope in the middle.
    let g = loft_with(&[LoftSection::Profile(&flat(0.0, rect(10.0, 10.0))), LoftSection::Profile(&flat(10.0, rect(5.0, 5.0))), LoftSection::Profile(&flat(20.0, rect(10.0, 10.0)))], &ends(LoftEnd::Square(1.0), LoftEnd::Square(1.0))).unwrap();
    // By symmetry the side's slope there is 0; the height's: m = 3 * 10 / (2 d) - 1 / 2 per length.
    let (z, a) = (cubic(0.0, 10.0, d, 0.25 * (3.0 * 20.0 - 2.0 * d)), cubic(10.0, 5.0, 0.0, 0.0));
    near(volume(&g), 2.0 * simpson(0.0, 1.0, &|x| 4.0 * a(x).0.powi(2) * z(x).1), 1e-10);
    // In given directions: leaning over in x.
    let dir = |_: P3| [1.0, 0.0, 2.0];
    let g = between(&flat(0.0, rect(4.0, 4.0)), &flat(10.0, rect(4.0, 4.0)), &ends(LoftEnd::Along(&dir, 1.0), LoftEnd::Free));
    near(volume(&g), 640.0, 1e-10);
}

#[test]
fn on_from_a_solid() {
    let top = |g: &GBrep, z: f64| (0..g.faces.len()).find(|&i| matches!(&g.faces[i].surf, Surface::Plane(a) if a.z[2].abs() > 0.999 && (a.o[2] - z).abs() < 1e-9)).unwrap();
    // The normals along the seam are those of the faces below.
    let smooth = |below: &GBrep, g: &GBrep, z: f64| {
        for (p, n) in leaving(g, z) {
            let on = |f: &bzk::gbrep::GFace| { let u = f.surf.invert(p, None); dist(f.surf.at(u[0], u[1]), p) < 1e-7 && len(cross(unit(f.surf.normal(u[0], u[1])), n)) < 1e-7 };
            assert!(below.faces.iter().any(on), "{p:?} {n:?}");
        }
    };
    // Drafted walls that lean in by 0.1 and 0.3 go on as they are, then turn to the outline above.
    let block = taper(&flat(0.0, rect(10.0, 7.0)), 5.0, 0.1).unwrap();
    let (a, b) = (10.0 - 5.0 * 0.1f64.tan(), 7.0 - 5.0 * 0.1f64.tan());
    let g = loft_with(&[LoftSection::Face(&block, top(&block, 5.0)), LoftSection::Profile(&flat(15.0, rect(4.0, 5.0)))], &ends(LoftEnd::Tangent(1.0), LoftEnd::Free)).unwrap();
    smooth(&block, &g, 5.0);
    let d = ((a - 4.0f64).powi(2) + (b - 5.0f64).powi(2) + 100.0).sqrt();
    let para = |p: f64, q: f64, s: f64| move |x: f64| (p + s * x + (q - p - s) * x * x, s + 2.0 * (q - p - s) * x);
    let (h, p, q) = (para(5.0, 15.0, d), para(a, 4.0, -d * 0.1f64.tan()), para(b, 5.0, -d * 0.1f64.tan()));
    near(volume(&g), simpson(0.0, 1.0, &|x| 4.0 * p(x).0 * q(x).0 * h(x).1), 1e-9);
    // A cone, a slot with rounded ends, and downwards to a face from above.
    let cone = revolve(&at([0.0; 3], [0.0, -1.0, 0.0], X, vec![poly(&[[0.0, 0.0], [10.0, 0.0], [8.0, 6.0], [0.0, 6.0]])]), [0.0; 3], Z, TAU, 0.0).unwrap();
    let g = loft_with(&[LoftSection::Face(&cone, top(&cone, 6.0)), LoftSection::Profile(&flat(12.0, circle(0.0, 0.0, 8.0)))], &ends(LoftEnd::Tangent(1.0), LoftEnd::Square(1.0))).unwrap();
    smooth(&cone, &g, 6.0);
    assert_eq!(count(&g, |s| matches!(s, Surface::Revolution(..))), 1);
    let pill = taper(&flat(0.0, slot(8.0, 4.0)), 3.0, 0.2).unwrap();
    let g = loft_with(&[LoftSection::Face(&pill, top(&pill, 3.0)), LoftSection::Profile(&flat(12.0, circle(1.0, 0.0, 3.0)))], &ends(LoftEnd::Tangent(1.0), LoftEnd::Free)).unwrap();
    smooth(&pill, &g, 3.0);
    let g = loft_with(&[LoftSection::Profile(&flat(9.0, rect(3.0, 3.0))), LoftSection::Face(&block, top(&block, 5.0))], &ends(LoftEnd::Free, LoftEnd::Tangent(0.7))).unwrap();
    smooth(&block, &g, 5.0);
    // A tube: its hole goes on too.
    let tube = extrude(&at([0.0; 3], Z, X, vec![rect(6.0, 6.0), circle(0.0, 0.0, 4.0)]), 5.0).unwrap();
    let g = loft_with(&[LoftSection::Face(&tube, top(&tube, 5.0)), LoftSection::Profile(&at([0.0, 0.0, 12.0], Z, X, vec![rect(5.0, 5.0), circle(0.0, 0.0, 2.0)]))], &ends(LoftEnd::Tangent(1.0), LoftEnd::Square(1.0))).unwrap();
    smooth(&tube, &g, 5.0);
    // Between two solids, tangent to both.
    let lid = extrude(&flat(20.0, circle(0.0, 0.0, 3.0)), 5.0).unwrap();
    let g = loft_with(&[LoftSection::Face(&block, top(&block, 5.0)), LoftSection::Face(&lid, top(&lid, 20.0))], &ends(LoftEnd::Tangent(1.0), LoftEnd::Tangent(1.0))).unwrap();
    smooth(&block, &g, 5.0);
    smooth(&lid, &g, 20.0);
}

#[test]
fn to_a_point() {
    let free = LoftOptions::default();
    let g = to_point(&flat(0.0, rect(10.0, 10.0)), [0.0, 0.0, 10.0], &free);
    near(volume(&g), 4000.0 / 3.0, 1e-12);
    assert_eq!((g.faces.len(), g.edges.len(), g.verts.len()), (5, 8, 5));
    for p in [[0.0, 0.0, 10.0], [3.0, -8.0, 10.0], [0.0, 0.0, -10.0]] {
        let g = to_point(&flat(0.0, circle(0.0, 0.0, 10.0)), p, &free);
        near(volume(&g), 1000.0 * PI / 3.0, 1e-9);
        assert_eq!((g.faces.len(), count(&g, |s| matches!(s, Surface::Cone(..)))), (2, (p[0] == 0.0) as usize));
    }
    let g = loft_with(&[LoftSection::Point([1.0, 1.0, -9.0]), LoftSection::Profile(&flat(0.0, slot(8.0, 3.0)))], &free).unwrap();
    near(volume(&g), 3.0 * (96.0 + 9.0 * PI), 1e-9);
    // Round: a paraboloid, and the same over a square.
    let round = |s: f64| ends(LoftEnd::Free, LoftEnd::Plane(Z, s));
    let g = to_point(&flat(0.0, circle(0.0, 0.0, 10.0)), [0.0, 0.0, 10.0], &round(1.0));
    near(volume(&g), 500.0 * PI, 1e-12);
    near(volume(&to_point(&flat(0.0, rect(10.0, 10.0)), [0.0, 0.0, 10.0], &round(1.0))), 2000.0, 1e-12);
    // The side falls as 1 - x + (k - 1) (x² - x), the height rises as 2 x - x².
    near(volume(&to_point(&flat(0.0, rect(10.0, 10.0)), [0.0, 0.0, 10.0], &round(1.6))), simpson(0.0, 1.0, &|x| 400.0 * (1.0 - x + 0.6 * (x - x * x)).powi(2) * 20.0 * (1.0 - x)), 1e-10);
    // From point to point through a square: the side is a parabola in x, the height goes evenly.
    let both = |o: &LoftOptions| loft_with(&[LoftSection::Point([0.0, 0.0, -10.0]), LoftSection::Profile(&flat(0.0, rect(10.0, 10.0))), LoftSection::Point([0.0, 0.0, 10.0])], o).unwrap();
    near(volume(&both(&free)), 400.0 * 20.0 * 8.0 / 15.0, 1e-12);
    near(volume(&both(&LoftOptions { ruled: true, ..Default::default() })), 8000.0 / 3.0, 1e-12);
    // Straight into the point: a pyramid as it is, and after a start square to the outline.
    near(volume(&to_point(&flat(0.0, rect(10.0, 10.0)), [0.0, 0.0, 10.0], &ends(LoftEnd::Free, LoftEnd::Straight(1.0)))), 4000.0 / 3.0, 1e-12);
    let (z, a) = (cubic(0.0, 10.0, 300f64.sqrt(), 10.0), cubic(10.0, 0.0, 0.0, -10.0));
    near(volume(&to_point(&flat(0.0, rect(10.0, 10.0)), [0.0, 0.0, 10.0], &ends(LoftEnd::Square(1.0), LoftEnd::Straight(1.0)))), simpson(0.0, 1.0, &|x| 4.0 * a(x).0.powi(2) * z(x).1), 1e-10);
    // Outlines that shrink fast would pass through themselves before a free point.
    let (a, b) = (flat(0.0, rect(12.0, 12.0)), flat(10.0, rect(2.0, 2.0)));
    let s = [LoftSection::Profile(&a), LoftSection::Profile(&b), LoftSection::Point([0.0, 0.0, 30.0])];
    assert!(loft_with(&s, &free).unwrap_err().contains("end straight"));
    loft_with(&s, &ends(LoftEnd::Free, LoftEnd::Straight(1.0))).unwrap();
    assert_eq!(both(&ends(LoftEnd::Plane(Z, 1.0), LoftEnd::Plane(Z, 1.0))).faces.len(), 4);
}

#[test]
fn along_guides() {
    // Arcs from the rim at the bottom over 14 in the middle to the rim at the top.
    let r: f64 = (100.0 + 16.0) / 8.0;
    let g = |z: f64| 14.0 - r + (r * r - (z - 10.0).powi(2)).sqrt();
    let bow = |x: f64, y: f64| arc([10.0 * x, 10.0 * y, 0.0], [14.0 * x, 14.0 * y, 10.0], [10.0 * x, 10.0 * y, 20.0]);
    let four = [bow(1.0, 0.0), bow(0.0, 1.0), bow(-1.0, 0.0), bow(0.0, -1.0)];
    let made = |a: &Profile, b: &Profile, guides: &[Vec<Seg3>], keep_shape: bool| {
        let s = between(a, b, &LoftOptions { guides: guides.to_vec(), keep_shape, ..Default::default() });
        // The walls pass through the guides.
        for p in guides {
            let Seg3::Arc { a, m, b } = &p[0] else { continue };
            let (u, v) = (sub(*m, *a), sub(*b, *a));
            let n = cross(u, v);
            let c = madd(madd(*a, cross(n, u), 0.5 * dot(v, v) / dot(n, n)), cross(v, n), 0.5 * dot(u, u) / dot(n, n));
            for k in 0..=20 {
                let q = madd(madd(*a, u, (k as f64 / 10.0).min(1.0)), sub(*b, *m), (k as f64 / 10.0 - 1.0).max(0.0));
                let q = madd(c, unit(sub(q, c)), dist(*a, c));
                assert!(off(&s, q) < 1e-7, "{q:?}");
            }
        }
        volume(&s)
    };
    let (c0, c1) = (flat(0.0, circle(0.0, 0.0, 10.0)), flat(20.0, circle(0.0, 0.0, 10.0)));
    let (s0, s1) = (flat(0.0, rect(10.0, 10.0)), flat(20.0, rect(10.0, 10.0)));
    let int = |f: &dyn Fn(f64) -> f64| simpson(0.0, 20.0, &|z| f(g(z)));
    let round = PI * int(&|g| g * g);
    near(made(&c0, &c1, &four, false), round, 1e-7);
    // Two opposite ones lead only their way, unless the shape is to be kept.
    let two = [four[0].clone(), four[2].clone()];
    near(made(&c0, &c1, &two, false), PI * int(&|g| 10.0 * g), 1e-7);
    near(made(&c0, &c1, &two, true), round, 1e-7);
    near(made(&s0, &s1, &two, false), 40.0 * int(&|g| g), 1e-7);
    // One: the far side stays.
    near(made(&c0, &c1, &four[..1], false), PI * int(&|g| 5.0 * (10.0 + g)), 1e-7);
    near(made(&s0, &s1, &four[..1], false), 20.0 * int(&|g| 10.0 + g), 1e-7);
    // At one corner: that corner alone moves, evenly along its guide, while the others go evenly
    // in height; the two walls between them are ruled. Volume by the flux through both.
    let corner = [arc([10.0, 10.0, 0.0], [14.0, 14.0, 10.0], [10.0, 10.0, 20.0])];
    let rd: f64 = (100.0 + 32.0) / (2.0 * 32f64.sqrt());
    let e = |z: f64| (32f64.sqrt() - rd + (rd * rd - (z - 10.0).powi(2)).sqrt()) / 2f64.sqrt();
    let turn = 2.0 * (10.0 / rd).asin();
    let on = |t: f64| {
        let (s, c) = (turn * (t - 0.5)).sin_cos();
        let w = 10.0 + (32f64.sqrt() - rd + rd * c) / 2f64.sqrt();
        ([w, w, 10.0 + rd * s], [-rd * turn * s / 2f64.sqrt(), -rd * turn * s / 2f64.sqrt(), rd * turn * c])
    };
    // The wall from the fixed corner (10, -10) to the moving one; the other mirrors it.
    let flux = simpson(0.0, 1.0, &|t| simpson(0.0, 1.0, &|u| {
        let ((p, d), q) = (on(t), [10.0, -10.0, 20.0 * t]);
        let x = madd(q, sub(p, q), u);
        dot(x, cross(sub(p, q), madd(mul([0.0, 0.0, 20.0], 1.0 - u), d, u))) / 3.0
    }));
    // The walls x = -10 and y = -10, and the top.
    near(made(&s0, &s1, &corner, false), 2.0 * flux + 2.0 * 4000.0 / 3.0 + 400.0 * 20.0 / 3.0, 1e-7);
    // All four corners.
    let corners: Vec<_> = [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)].iter().map(|(x, y)| bow(*x, *y)).collect();
    near(made(&s0, &s1, &corners, false), simpson(0.0, 20.0, &|z| 4.0 * (10.0 + e(z)).powi(2)), 1e-7);
    // To a point: quarter circles make a ball's half.
    let q = 50f64.sqrt();
    let dome: Vec<_> = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)].iter().map(|(x, y)| arc([10.0 * x, 10.0 * y, 0.0], [q * x, q * y, q], [0.0, 0.0, 10.0])).collect();
    let ball = 2000.0 * PI / 3.0;
    let half = |g: &[usize], keep_shape: bool| volume(&to_point(&c0, [0.0, 0.0, 10.0], &LoftOptions { guides: g.iter().map(|i| dome[*i].clone()).collect(), keep_shape, ..Default::default() }));
    near(half(&[0, 1, 2, 3], false), ball, 1e-7);
    near(half(&[0, 2], true), ball, 1e-7);
    near(half(&[3, 0, 1], true), ball, 1e-7);
    // A guide of several segments, one that starts before and ends behind the outlines, and one
    // drawn the other way.
    let wave = vec![Seg3::Line { a: [10.0, 0.0, 8.0], b: [10.0, 0.0, -5.0] }, Seg3::Spline { poles: vec![[10.0, 0.0, 8.0], [10.0, 0.0, 12.0], [12.0, 0.0, 16.0], [12.0, 0.0, 20.0]] }, Seg3::Line { a: [12.0, 0.0, 20.0], b: [12.0, 0.0, 25.0] }];
    let s = between(&c0, &flat(20.0, circle(2.0, 0.0, 10.0)), &LoftOptions { guides: vec![wave], ..Default::default() });
    assert!(off(&s, [10.0, 0.0, 4.0]) < 1e-7 && off(&s, [11.0, 0.0, 14.0]) < 1e-7);
}

#[test]
fn along_a_centre_line() {
    let q = 20.0 * (1.0 - 0.5f64.sqrt());
    let bend = arc([0.0; 3], [q, 0.0, 20.0 - q], [20.0, 0.0, 20.0]);
    let end = |l: Vec<Seg2>| at([20.0, 0.0, 20.0], X, [0.0, 0.0, -1.0], vec![l]);
    let along = |c: &[Seg3]| LoftOptions { centre: Some(c.to_vec()), ..Default::default() };
    // A bent pipe, and a duct whose sides go evenly from 5 x 5 to 3 x 6.
    near(volume(&between(&flat(0.0, circle(0.0, 0.0, 5.0)), &end(circle(0.0, 0.0, 5.0)), &along(&bend))), 250.0 * PI * PI, 1e-8);
    near(volume(&between(&flat(0.0, rect(5.0, 5.0)), &end(rect(3.0, 6.0)), &along(&bend))), 10.0 * PI * 4.0 * (25.0 - 2.5 - 2.0 / 3.0), 1e-9);
    // Straight, round, straight: walls for each. The lengths before the bend and behind it.
    let mut path = vec![Seg3::Line { a: [0.0, 0.0, -10.0], b: [0.0; 3] }];
    path.extend(bend.clone());
    path.push(Seg3::Line { a: [20.0, 0.0, 20.0], b: [40.0, 0.0, 20.0] });
    let g = between(&flat(-10.0, rect(5.0, 5.0)), &at([40.0, 0.0, 20.0], X, [0.0, 0.0, -1.0], vec![rect(3.0, 6.0)]), &along(&path));
    near(volume(&g), (30.0 + 10.0 * PI) * 4.0 * (25.0 - 2.5 - 2.0 / 3.0), 1e-9);
    assert_eq!(g.faces.len(), 14);
    // Square to both ends: the side's slope is 0 there, the way along the line is the length's.
    let g = between(&flat(0.0, circle(0.0, 0.0, 5.0)), &end(circle(0.0, 0.0, 8.0)), &LoftOptions { start: LoftEnd::Square(1.0), end: LoftEnd::Square(1.0), ..along(&bend) });
    let a = cubic(5.0, 8.0, 0.0, 0.0);
    near(volume(&g), 10.0 * PI * simpson(0.0, 1.0, &|x| PI * a(x).0.powi(2)), 1e-7);
}

#[test]
fn back_to_the_start() {
    let ring = |n: usize, l: &dyn Fn(usize) -> Vec<Seg2>| -> Vec<Profile> {
        (0..n).map(|k| { let (s, c) = (TAU * k as f64 / n as f64).sin_cos(); at([30.0 * c, 30.0 * s, 0.0], [-s, c, 0.0], [c, s, 0.0], vec![l(k)]) }).collect()
    };
    let made = |p: &[Profile], ruled: bool| loft_with(&p.iter().map(LoftSection::Profile).collect::<Vec<_>>(), &LoftOptions { closed: true, ruled, ..Default::default() }).unwrap();
    let g = made(&ring(6, &|_| rect(5.0, 5.0)), true);
    near(volume(&g), 6.0 * 30.0 * 100.0 * (PI / 6.0).cos(), 1e-12);
    assert_eq!(g.faces.len(), 24);
    // Every point goes on one closed spline through the corners of a hexagon, times its distance
    // from the axis: the volume is twice the spline's area times the outline's first moment.
    let area = |n: usize| {
        let a = TAU / n as f64;
        let m = 6.0 * a.sin() / (4.0 + 2.0 * a.cos());
        let (x, y) = (cubic(1.0, a.cos(), 0.0, -m * a.sin()), cubic(0.0, a.sin(), m, m * a.cos()));
        n as f64 * simpson(0.0, 1.0, &|t| x(t).0 * y(t).1 - y(t).0 * x(t).1)
    };
    for n in [6, 11] {
        near(volume(&made(&ring(n, &|_| circle(0.0, 0.0, 5.0)), false)), area(n) * 30.0 * 25.0 * PI, 1e-8);
        near(volume(&made(&ring(n, &|_| rect(5.0, 3.0)), false)), area(n) * 30.0 * 60.0, 1e-9);
    }
}

#[test]
fn refused_with_a_reason() {
    let (a, b) = (flat(0.0, circle(0.0, 0.0, 10.0)), flat(20.0, circle(0.0, 0.0, 10.0)));
    let no = |s: &[LoftSection], o: LoftOptions, why: &str| { let e = loft_with(s, &o).unwrap_err(); assert!(e.contains(why), "{e}") };
    let two = [LoftSection::Profile(&a), LoftSection::Profile(&b)];
    let guide = |p: Vec<Seg3>| LoftOptions { guides: vec![p], ..Default::default() };
    no(&two, guide(vec![Seg3::Line { a: [10.0, 0.0, 0.0], b: [11.0, 0.0, 20.0] }]), "does not touch outline 2");
    no(&two, guide(vec![Seg3::Line { a: [10.0, 0.0, 0.0], b: [10.0, 0.0, 15.0] }]), "does not reach the plane of outline 2");
    no(&two, guide(vec![Seg3::Line { a: [10.0, 0.0, 0.0], b: [12.0, 0.0, 10.0] }, Seg3::Line { a: [12.0, 0.0, 10.0], b: [10.0, 0.0, 20.0] }]), "corner");
    no(&two, LoftOptions { start: LoftEnd::Square(1.0), ..guide(arc([10.0, 0.0, 0.0], [14.0, 0.0, 10.0], [10.0, 0.0, 20.0])) }, "another direction");
    no(&two, ends(LoftEnd::Tangent(1.0), LoftEnd::Free), "from a face");
    no(&two, ends(LoftEnd::Plane(Z, 1.0), LoftEnd::Free), "only a point");
    no(&two, ends(LoftEnd::Square(-1.0), LoftEnd::Free), "strength");
    no(&two, ends(LoftEnd::Square(6.0), LoftEnd::Square(6.0)), "");
    no(&[LoftSection::Profile(&a), LoftSection::Point([0.0, 0.0, 9.0]), LoftSection::Profile(&b)], LoftOptions::default(), "first or the last");
    let holed = at([0.0; 3], Z, X, vec![rect(9.0, 9.0), circle(0.0, 0.0, 3.0)]);
    no(&[LoftSection::Profile(&holed), LoftSection::Point([0.0, 0.0, 9.0])], LoftOptions::default(), "cut them out");
    let ell = flat(0.0, poly(&[[0.0, 0.0], [10.0, 0.0], [10.0, 1.0], [1.0, 1.0], [1.0, 10.0], [0.0, 10.0]]));
    no(&[LoftSection::Profile(&ell), LoftSection::Point([3.0, 3.0, 9.0])], ends(LoftEnd::Free, LoftEnd::Plane(Z, 1.0)), "not seen whole");
}
