//! Outlines carried along paths in space, with a twist, a change of size or a guide, against the
//! outline's area times the way of its middle, and against a frame carried on its own here.

use bzk::{
    gbrep::GBrep,
    gcreate::{Profile, Seg2, Seg3, SweepOptions, edge_path, extrude, sweep, sweep_with},
    geom::{P2, P3, Surface, add, cross, dist, dot, len, madd, mul, sub, unit},
    gmass::props,
};
use std::f64::consts::{PI, TAU};

const X: P3 = [1.0, 0.0, 0.0];
const Y: P3 = [0.0, 1.0, 0.0];
const Z: P3 = [0.0, 0.0, 1.0];

fn poly(p: &[P2]) -> Vec<Seg2> { (0..p.len()).map(|i| Seg2::Line { a: p[i], b: p[(i + 1) % p.len()] }).collect() }
fn rect(a: f64, b: f64, c: f64, d: f64) -> Vec<Seg2> { poly(&[[a, b], [c, b], [c, d], [a, d]]) }
fn circle(x: f64, y: f64, r: f64) -> Vec<Seg2> { vec![Seg2::Circle { c: [x, y], r }] }
/// In the plane x = 0, coordinates y and z.
fn across(loops: Vec<Vec<Seg2>>) -> Profile { Profile { o: [0.0; 3], n: X, x: Y, loops } }
fn near(a: f64, b: f64, rel: f64) { assert!((a - b).abs() <= rel * b.abs(), "{a} is not {b}: {:e}", (a - b) / b) }
fn volume(g: &GBrep) -> f64 { props(g).unwrap().volume }
fn count(g: &GBrep, f: fn(&Surface) -> bool) -> usize { g.faces.iter().filter(|x| f(&x.surf)).count() }
fn line(a: P3, b: P3) -> Seg3 { Seg3::Line { a, b } }
fn has(g: &GBrep, p: P3) { assert!(g.verts.iter().any(|v| dist(v.p, p) < 1e-7), "no corner at {p:?}") }

/// Straight, a quarter turn to the left, straight, a quarter turn up, straight; its length.
fn stairs() -> (Vec<Seg3>, f64) {
    let q = 200f64.sqrt();
    let p = vec![
        line([0.0; 3], [30.0, 0.0, 0.0]),
        Seg3::Arc { a: [30.0, 0.0, 0.0], m: [30.0 + q, 20.0 - q, 0.0], b: [50.0, 20.0, 0.0] },
        line([50.0, 20.0, 0.0], [50.0, 40.0, 0.0]),
        Seg3::Arc { a: [50.0, 40.0, 0.0], m: [50.0, 40.0 + q, 20.0 - q], b: [50.0, 60.0, 20.0] },
        line([50.0, 60.0, 20.0], [50.0, 60.0, 50.0]),
    ];
    (p, 80.0 + 20.0 * PI)
}
fn twisted(degrees: f64, scale: f64) -> SweepOptions { SweepOptions { twist: degrees.to_radians(), scale, ..Default::default() } }

#[test]
fn lines_and_arcs_in_space() {
    let (path, l) = stairs();
    let plain = SweepOptions::default();
    let g = sweep_with(&across(vec![circle(0.0, 0.0, 3.0), circle(0.0, 0.0, 2.0)]), &path, &plain).unwrap();
    near(volume(&g), 5.0 * PI * l, 1e-12);
    assert_eq!((count(&g, |s| matches!(s, Surface::Cyl(..))), count(&g, |s| matches!(s, Surface::Torus(..)))), (6, 4));
    let g = sweep_with(&across(vec![rect(-3.0, -2.0, 3.0, 2.0)]), &path, &plain).unwrap();
    near(volume(&g), 24.0 * l, 1e-12);
    assert_eq!((g.faces.len(), count(&g, |s| matches!(s, Surface::Nurbs(_)))), (22, 0));
    // Nothing twists: after the turn left, y is at -x; after the turn up, z is at -y.
    for (y, z) in [(3.0, 2.0), (-3.0, 2.0), (3.0, -2.0), (-3.0, -2.0)] {
        has(&g, [50.0 - y, 60.0 - z, 50.0]);
    }
    // Beside the path the arcs are shorter or longer: left by 5 at the first, up by 3 at the second.
    let g = sweep_with(&across(vec![rect(4.0, 2.0, 6.0, 4.0)]), &path, &plain).unwrap();
    near(volume(&g), 4.0 * (80.0 + 0.5 * PI * 15.0 + 0.5 * PI * 17.0), 1e-12);
    // The outline drawn at the path's end, and in its middle.
    let at_end = Profile { o: [50.0, 60.0, 50.0], n: Z, x: X, loops: vec![rect(-3.0, -2.0, 3.0, 2.0)] };
    let g = sweep_with(&at_end, &path, &plain).unwrap();
    near(volume(&g), 24.0 * l, 1e-12);
    has(&g, [0.0, 3.0, 2.0]);
    let middle = Profile { o: [50.0, 30.0, 0.0], n: Y, x: X, loops: vec![rect(-3.0, -2.0, 3.0, 2.0)] };
    near(volume(&sweep_with(&middle, &path, &plain).unwrap()), 24.0 * l, 1e-12);
}

#[test]
fn corners_in_space() {
    let path = vec![line([0.0; 3], [30.0, 0.0, 0.0]), line([30.0, 0.0, 0.0], [30.0, 30.0, 0.0]), line([30.0, 30.0, 0.0], [30.0, 30.0, 30.0])];
    let g = sweep_with(&across(vec![rect(-3.0, -2.0, 3.0, 2.0)]), &path, &SweepOptions::default()).unwrap();
    near(volume(&g), 24.0 * 90.0, 1e-12);
    assert_eq!((g.faces.len(), count(&g, |s| matches!(s, Surface::Plane(_)))), (14, 14));
    has(&g, [27.0, 3.0, 2.0]);
    has(&g, [33.0, 28.0, 2.0]);
    let g = sweep_with(&across(vec![circle(0.0, 0.0, 3.0)]), &path, &SweepOptions::default()).unwrap();
    near(volume(&g), 9.0 * PI * 90.0, 1e-12);
    // Beside the path: at the first corner the middle's way is shorter by twice its distance.
    let g = sweep_with(&across(vec![rect(1.0, 2.0, 4.0, 5.0)]), &path, &SweepOptions::default()).unwrap();
    near(volume(&g), 9.0 * (90.0 - 2.0 * 2.5 - 2.0 * 3.5), 1e-12);
}

#[test]
fn a_plane_path_gives_the_plane_sweep() {
    let p2 = Profile { o: [0.0; 3], n: Z, x: X, loops: vec![vec![
        Seg2::Line { a: [0.0, 0.0], b: [20.0, 0.0] }, Seg2::Spline { poles: vec![[20.0, 0.0], [30.0, 0.0], [40.0, 10.0], [40.0, 25.0]] },
    ]] };
    let p3 = vec![line([0.0; 3], [20.0, 0.0, 0.0]), Seg3::Spline { poles: vec![[20.0, 0.0, 0.0], [30.0, 0.0, 0.0], [40.0, 10.0, 0.0], [40.0, 25.0, 0.0]] }];
    let s = across(vec![rect(-3.0, -2.0, 3.0, 2.0)]);
    let (a, b) = (sweep(&s, &p2).unwrap(), sweep_with(&s, &p3, &SweepOptions::default()).unwrap());
    near(volume(&b), volume(&a), 1e-14);
    // Through the general code, by a twist of nothing much.
    near(volume(&sweep_with(&s, &p3, &twisted(1e-9, 1.0)).unwrap()), volume(&a), 1e-9);
}

/// Two cubics that go on in one curvature: a point and its first derivative.
fn bezier(p: &[P3], t: f64) -> (P3, P3) {
    let m = |a: P3, b: P3| add(mul(a, 1.0 - t), mul(b, t));
    let (a, b, c) = (m(p[0], p[1]), m(p[1], p[2]), m(p[2], p[3]));
    let (d, e) = (m(a, b), m(b, c));
    (m(d, e), mul(sub(e, d), 3.0))
}

#[test]
fn splines_carry_the_frame_without_twist() {
    let poles = vec![[0.0, 0.0, 0.0], [20.0, 0.0, 0.0], [30.0, 20.0, 0.0], [30.0, 30.0, 20.0], [30.0, 40.0, 40.0], [20.0, 40.0, 60.0], [0.0, 60.0, 60.0]];
    // The frame by reflections in the planes between neighbouring points (fourth order in the
    // step), and the length, both by small steps.
    let (n, mut y, mut l) = (4000, Y, 0.0);
    for s in poles.windows(4).step_by(3) {
        for k in 0..n {
            let ((p, d), (q, e)) = (bezier(s, k as f64 / n as f64), bezier(s, (k + 1) as f64 / n as f64));
            let mid = bezier(s, (k as f64 + 0.5) / n as f64).1;
            l += (len(d) + 4.0 * len(mid) + len(e)) / (6.0 * n as f64);
            let v = sub(q, p);
            let flip = |a: P3, v: P3| madd(a, v, -2.0 * dot(a, v) / dot(v, v));
            let (r, t) = (flip(y, v), flip(unit(d), v));
            y = flip(r, sub(unit(e), t));
        }
    }
    let (end, dir) = bezier(&poles[3..], 1.0);
    let z = cross(unit(dir), y);
    let path = vec![Seg3::Spline { poles }];
    let g = sweep_with(&across(vec![rect(-3.0, -2.0, 3.0, 2.0)]), &path, &SweepOptions::default()).unwrap();
    near(volume(&g), 24.0 * l, 1e-8);
    for (a, b) in [(3.0, 2.0), (-3.0, 2.0), (3.0, -2.0), (-3.0, -2.0)] {
        has(&g, madd(madd(end, y, a), z, b));
    }
    // With a third of a turn, down to half the size.
    let g = sweep_with(&across(vec![rect(-3.0, -2.0, 3.0, 2.0)]), &path, &twisted(120.0, 0.5)).unwrap();
    near(volume(&g), 24.0 * l * 1.75 / 3.0, 1e-8);
    let (s, c) = (120f64.to_radians()).sin_cos();
    let (y1, z1) = (add(mul(y, c), mul(z, s)), sub(mul(z, c), mul(y, s)));
    has(&g, madd(madd(end, y1, 1.5), z1, 1.0));
}

#[test]
fn twisted_and_scaled() {
    let (path, l) = stairs();
    let s = across(vec![rect(-3.0, -2.0, 3.0, 2.0)]);
    near(volume(&sweep_with(&s, &path, &twisted(90.0, 1.0)).unwrap()), 24.0 * l, 1e-10);
    near(volume(&sweep_with(&s, &path, &twisted(-200.0, 2.0)).unwrap()), 24.0 * l * 7.0 / 3.0, 1e-10);
    near(volume(&sweep_with(&across(vec![circle(0.0, 0.0, 3.0), circle(0.0, 0.0, 2.0)]), &path, &twisted(0.0, 0.5)).unwrap()), 5.0 * PI * l * 1.75 / 3.0, 1e-9);
    // On a line the size alone gives planes and cones; a circle beside the line with a twist a spring.
    let straight = vec![line([0.0; 3], [40.0, 0.0, 0.0])];
    let g = sweep_with(&s, &straight, &twisted(0.0, 0.5)).unwrap();
    near(volume(&g), 560.0, 1e-12);
    assert_eq!(count(&g, |s| matches!(s, Surface::Plane(_))), 6);
    let g = sweep_with(&across(vec![circle(0.0, 0.0, 3.0)]), &straight, &twisted(0.0, 0.5)).unwrap();
    assert_eq!(count(&g, |s| matches!(s, Surface::Cone(..))), 1);
    near(volume(&sweep_with(&across(vec![circle(4.0, 0.0, 1.0)]), &straight, &twisted(360.0, 1.0)).unwrap()), 40.0 * PI, 1e-8);
}

#[test]
fn closed_paths() {
    let ring = vec![Seg3::Circle { c: [0.0, 20.0, 0.0], n: Z, r: 20.0 }];
    let ring = |turns: f64| sweep_with(&Profile { o: [20.0, 20.0, 0.0], n: Y, x: X, loops: vec![rect(-3.0, -2.0, 3.0, 2.0)] }, &ring, &twisted(360.0 * turns, 1.0));
    near(volume(&ring(0.0).unwrap()), 24.0 * 40.0 * PI, 1e-12);
    near(volume(&ring(1.0).unwrap()), 24.0 * 40.0 * PI, 1e-9);
    assert!(ring(0.5).unwrap_err().contains("whole turns"));
    // Out of the plane: the frame comes back turned, which is spread along the way.
    let k = 0.5522847498 * 20.0;
    let loop_ = vec![Seg3::Spline { poles: vec![
        [20.0, 0.0, 0.0], [20.0, k, 5.0], [k, 20.0, 10.0], [0.0, 20.0, 10.0], [-k, 20.0, 10.0], [-20.0, k, 5.0], [-20.0, 0.0, 0.0],
        [-20.0, -k, -5.0], [-k, -20.0, -10.0], [0.0, -20.0, -10.0], [k, -20.0, -10.0], [20.0, -k, -5.0], [20.0, 0.0, 0.0],
    ] }];
    let s = Profile { o: [20.0, 0.0, 0.0], n: [0.0, k, 5.0], x: X, loops: vec![rect(-3.0, -2.0, 3.0, 2.0)] };
    let g = sweep_with(&s, &loop_, &SweepOptions::default()).unwrap();
    let mut l = 0.0;
    if let Seg3::Spline { poles } = &loop_[0] {
        for s in poles.windows(4).step_by(3) {
            let f = |t: f64| len(bezier(s, t).1);
            l += (0..500).map(|k| (f(k as f64 / 500.0) + 4.0 * f((k as f64 + 0.5) / 500.0) + f((k + 1) as f64 / 500.0)) / 3000.0).sum::<f64>();
        }
    }
    near(volume(&g), 24.0 * l, 1e-8);
}

#[test]
fn along_a_guide() {
    let path = vec![line([0.0; 3], [40.0, 0.0, 0.0])];
    let s = across(vec![rect(-3.0, -2.0, 3.0, 2.0)]);
    let with = |g: Vec<Seg3>, guide_scales: bool| SweepOptions { guide: Some(g), guide_scales, ..Default::default() };
    // From beside the path to above it: a quarter turn, by a guide drawn from behind.
    let turn = vec![Seg3::Spline { poles: vec![[45.0, 0.0, 10.0], [30.0, 0.0, 10.0], [15.0, 10.0, 0.0], [-5.0, 10.0, 0.0]] }];
    let g = sweep_with(&s, &path, &with(turn, false)).unwrap();
    near(volume(&g), 24.0 * 40.0, 1e-9);
    // At the path's end the outline faces the guide there.
    let end = g.verts.iter().filter(|v| (v.p[0] - 40.0).abs() < 1e-9).count();
    assert_eq!(end, 4);
    // A cone's edge as guide: the size follows it, an oblique one the other sort of size.
    let g = sweep_with(&s, &path, &with(vec![line([0.0, 10.0, 0.0], [40.0, 5.0, 0.0])], true)).unwrap();
    near(volume(&g), 560.0, 1e-9);
    // On a bent path a guide beside it, at the same distance, changes nothing.
    let q = 0.5f64.sqrt();
    let arc = |r: f64| vec![Seg3::Arc { a: [0.0, 20.0 - r, 0.0], m: [r * q, 20.0 - r * q, 0.0], b: [r, 20.0, 0.0] }];
    let g = sweep_with(&s, &arc(20.0), &with(arc(12.0), true)).unwrap();
    near(volume(&g), 240.0 * PI, 1e-9);
    assert!(sweep_with(&s, &path, &with(vec![line([0.0, 10.0, 0.0], [30.0, 10.0, 0.0])], false)).unwrap_err().contains("ends before"));
}

#[test]
fn along_edges_of_a_solid() {
    let block = extrude(&Profile { o: [0.0; 3], n: Z, x: X, loops: vec![vec![Seg2::Line { a: [0.0, 0.0], b: [20.0, 0.0] }, Seg2::Arc { a: [20.0, 0.0], m: [30.0, 10.0], b: [20.0, 20.0] }, Seg2::Line { a: [20.0, 20.0], b: [0.0, 20.0] }, Seg2::Line { a: [0.0, 20.0], b: [0.0, 0.0] }]] }, 10.0).unwrap();
    let on = |p: P3| (0..block.edges.len()).min_by(|a, b| { let d = |e: &usize| { let e = &block.edges[*e]; dist(e.curve.as_ref().unwrap().at(0.5 * (e.t0 + e.t1)), p) }; d(a).total_cmp(&d(b)) }).unwrap();
    let mut path = edge_path(&block, on([10.0, 0.0, 10.0])).unwrap();
    path.extend(edge_path(&block, on([30.0, 10.0, 10.0])).unwrap());
    let g = sweep_with(&Profile { o: [0.0, 0.0, 10.0], n: X, x: Y, loops: vec![circle(0.0, 0.0, 1.0)] }, &path, &SweepOptions::default()).unwrap();
    near(volume(&g), PI * (20.0 + 10.0 * PI), 1e-12);
}

#[test]
fn refused_with_a_reason() {
    let s = across(vec![rect(-3.0, -2.0, 3.0, 2.0)]);
    let no = |p: Vec<Seg3>, o: SweepOptions, why: &str| { let e = sweep_with(&s, &p, &o).unwrap_err(); assert!(e.contains(why), "{e}") };
    let zig = vec![line([0.0; 3], [30.0, 0.0, 0.0]), line([30.0, 0.0, 0.0], [30.0, 30.0, 10.0])];
    no(zig, twisted(30.0, 1.0), "round the corner");
    no(vec![Seg3::Spline { poles: vec![[0.0; 3], [2.0, 0.0, 0.0], [3.0, 1.0, 0.0], [3.0, 2.0, 2.0]] }], SweepOptions::default(), "more sharply");
    no(vec![line([0.0; 3], [0.0, 10.0, 0.0])], SweepOptions::default(), "in the outline's plane");
    no(vec![line([0.0; 3], [10.0, 0.0, 0.0]), line([11.0, 0.0, 0.0], [20.0, 0.0, 3.0])], SweepOptions::default(), "do not join");
    // Two turns of a coil closer than the outline is wide.
    let n = 16;
    let coil: Vec<P3> = (0..=n).flat_map(|k| {
        let f = |t: f64| ([20.0 * t.sin(), 20.0 - 20.0 * t.cos(), 0.4 * t], [20.0 * t.cos(), 20.0 * t.sin(), 0.4]);
        let h = 2.0 * TAU / n as f64;
        let (p, d) = f(h * k as f64);
        [madd(p, d, -h / 3.0), p, madd(p, d, h / 3.0)]
    }).collect();
    no(vec![Seg3::Spline { poles: coil[1..coil.len() - 1].to_vec() }], SweepOptions::default(), "crosses itself");
}
