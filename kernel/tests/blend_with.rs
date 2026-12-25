//! Rounds and chamfers whose size changes along a run, and rounds of another section than the ball's, on the
//! rims of prisms: along a flat face and an upright wall every section lies square to the outline, so
//! the volume taken off or filled in is an integral over the outline alone (Pappus' rule).

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude, revolve},
    geom::{Curve, P2, P3, Surface, cross, dist, dot, len, madd, mul, sub, unit},
    gfillet::{RunBlend, Section, Size, blend, blend_with},
    gmass::{props, volume},
    gprim::{box_brep, cylinder_brep},
    tess::tessellate,
};
use std::f64::consts::PI;

const X: P3 = [1., 0., 0.];
const Y: P3 = [0., 1., 0.];
const Z: P3 = [0., 0., 1.];

/// Volume of a fine mesh, which must be closed.
fn mesh_volume(g: &GBrep, defl: f64) -> f64 {
    let m = tessellate(g, defl, 0.05).unwrap();
    let mut open = std::collections::HashMap::new();
    let mut v = 0.;
    for t in m.idx.chunks_exact(3) {
        let p = [0, 1, 2].map(|i| m.pos[t[i] as usize]);
        v += dot(p[0], cross(p[1], p[2])) / 6.;
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            *open.entry((a.min(b), a.max(b))).or_insert(0) += if a < b { 1 } else { -1 };
        }
    }
    assert!(open.values().all(|&x| x == 0));
    v
}

/// Every edge on its faces, a closed mesh, one solid; the volume.
fn sound(g: &GBrep) -> f64 {
    assert_eq!(g.solids.len(), 1);
    for e in g.edges.iter().filter(|e| e.curve.is_some()) {
        let c = e.curve.as_ref().unwrap();
        assert!(e.tol < 1e-5, "an edge's tolerance {}", e.tol);
        for (f, pc, _) in &e.pcs {
            for k in 0..=16 {
                let t = e.t0 + (e.t1 - e.t0) * k as f64 / 16.;
                let uv = pc.at(t);
                assert!(dist(g.faces[*f].surf.at(uv[0], uv[1]), c.at(t)) <= 2e-7 + e.tol);
            }
        }
    }
    let m = mesh_volume(g, 0.02);
    let v = props(g).unwrap().volume;
    assert!((v - m).abs() < 2e-3 * v, "{v} meshed {m}");
    v
}

/// The edge passing nearest p.
fn edge_at(g: &GBrep, p: P3) -> usize {
    let d = |e: &bzk::gbrep::GEdge| {
        let c = e.curve.as_ref().unwrap();
        (0..=400).map(|k| dist(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 400.), p)).fold(f64::INFINITY, f64::min)
    };
    (0..g.edges.len()).filter(|&i| g.edges[i].curve.is_some()).min_by(|&a, &b| d(&g.edges[a]).total_cmp(&d(&g.edges[b]))).unwrap()
}

/// Place, first and second derivative on a segment of an outline at x, 0 to 1.
fn on(s: &Seg2, x: f64) -> [P2; 3] {
    match s {
        Seg2::Line { a, b } => {
            let d = [b[0] - a[0], b[1] - a[1]];
            [[a[0] + x * d[0], a[1] + x * d[1]], d, [0.; 2]]
        }
        Seg2::Arc { a, m, b } => {
            let (p, q) = ([m[0] - a[0], m[1] - a[1]], [b[0] - a[0], b[1] - a[1]]);
            let d = 2. * (p[0] * q[1] - p[1] * q[0]);
            let (pp, qq) = (p[0] * p[0] + p[1] * p[1], q[0] * q[0] + q[1] * q[1]);
            let c = [a[0] + (q[1] * pp - p[1] * qq) / d, a[1] + (p[0] * qq - q[0] * pp) / d];
            let ang = |p: &P2| (p[1] - c[1]).atan2(p[0] - c[0]);
            let r = (a[0] - c[0]).hypot(a[1] - c[1]);
            let t = if d > 0. { (ang(b) - ang(a)).rem_euclid(2. * PI) } else { -(ang(a) - ang(b)).rem_euclid(2. * PI) };
            let (s, k) = (ang(a) + t * x).sin_cos();
            [[c[0] + r * k, c[1] + r * s], [-r * t * s, r * t * k], [-r * t * t * k, -r * t * t * s]]
        }
        Seg2::Circle { c, r } => {
            let (t, (s, k)) = (2. * PI, (2. * PI * x).sin_cos());
            [[c[0] + r * k, c[1] + r * s], [-r * t * s, r * t * k], [-r * t * t * k, -r * t * t * s]]
        }
        Seg2::Ellipse { c, major, minor, arc: None } => {
            let l = major[0].hypot(major[1]);
            let n = [-major[1] / l * minor, major[0] / l * minor];
            let (t, (s, k)) = (2. * PI, (2. * PI * x).sin_cos());
            let f = |a: f64, b: f64| [a * major[0] + b * n[0], a * major[1] + b * n[1]];
            let p = f(k, s);
            [[c[0] + p[0], c[1] + p[1]], f(-t * s, t * k), f(-t * t * k, -t * t * s)]
        }
        Seg2::Spline { poles: p } if p.len() == 4 => {
            let y = 1. - x;
            let sum = |w: [f64; 4]| [0, 1].map(|i| (0..4).map(|k| w[k] * p[k][i]).sum::<f64>());
            [
                sum([y * y * y, 3. * y * y * x, 3. * y * x * x, x * x * x]),
                sum([-3. * y * y, 3. * y * y - 6. * y * x, 6. * y * x - 3. * x * x, 3. * x * x]),
                sum([6. * y, 6. * x - 12. * y, 6. * y - 12. * x, 6. * x]),
            ]
        }
        _ => unreachable!(),
    }
}

/// Midpoint samples of an outline: length up to there, its element, curvature (positive: turning left),
/// place and direction.
struct Mark {
    s: f64,
    ds: f64,
    k: f64,
    p: P2,
    d: P2,
}

fn marks(segs: &[Seg2]) -> (Vec<Mark>, f64) {
    const N: usize = 4000;
    let (mut out, mut s) = (Vec::new(), 0.);
    for g in segs {
        for j in 0..N {
            let [p, d, q] = on(g, (j as f64 + 0.5) / N as f64);
            let v = d[0].hypot(d[1]);
            let ds = v / N as f64;
            out.push(Mark { s: s + 0.5 * ds, ds, k: (d[0] * q[1] - d[1] * q[0]) / (v * v * v), p, d: [d[0] / v, d[1] / v] });
            s += ds;
        }
    }
    (out, s)
}

/// The size at length s from the places' (length, size), written down again here: straight between them or
/// a cubic with Fritsch and Butland's slopes.
fn law(at: &[(f64, f64)], smooth: bool, round: Option<f64>, s: f64) -> f64 {
    let n = at.len() as i64;
    let get = |k: i64| -> Option<(f64, f64)> {
        if let Some(l) = round {
            let (s, r) = at[k.rem_euclid(n) as usize];
            Some((s + l * k.div_euclid(n) as f64, r))
        } else {
            (0..n).contains(&k).then(|| at[k as usize])
        }
    };
    let Some(k) = (-2..n + 2).rev().find(|&k| get(k).is_some_and(|p| p.0 <= s)) else { return at[0].1 };
    let (a, Some(b)) = (get(k).unwrap(), get(k + 1)) else { return at[n as usize - 1].1 };
    let (h, x) = (b.0 - a.0, (s - a.0) / (b.0 - a.0));
    if !smooth {
        return a.1 + x * (b.1 - a.1);
    }
    let rate = |k: i64| Some((get(k + 1)?.1 - get(k)?.1) / (get(k + 1)?.0 - get(k)?.0));
    let slope = |k: i64| match (rate(k - 1), rate(k)) {
        (Some(a), Some(b)) if a * b > 0. => 2. / (1. / a + 1. / b),
        _ => 0.,
    };
    let (y, x2, x3) = (1. - x, x * x, x * x * x);
    a.1 * (1. + 2. * x) * y * y + h * slope(k) * x * y * y + b.1 * (3. * x2 - 2. * x3) + h * slope(k + 1) * (x3 - x2)
}

/// The section of size 1 in a right angle at t: from (1, 0) on the flat face to (0, 1) on the wall, the edge
/// at (0, 0).
fn outline(s: Section, t: f64) -> P2 {
    let y = 1. - t;
    match s {
        Section::Chamfer => [y, t],
        Section::Round => {
            let (a, b) = (0.5 * PI * t).sin_cos();
            [1. - a, 1. - b]
        }
        Section::Conic(rho) => {
            let w = rho / (1. - rho);
            let d = y * y + 2. * w * t * y + t * t;
            [y * y / d, t * t / d]
        }
        Section::Curvature => {
            let b = 0.8 * 0.5f64.sqrt().sqrt();
            let c = [1., 1. - 0.53 * b, 1. - b, 0., 0., 0.];
            let w = [1., 5., 10., 10., 5., 1.];
            let f = |t: f64, y: f64| (0..6).map(|k| c[k] * w[k] * t.powi(k as i32) * y.powi(5 - k as i32)).sum::<f64>();
            [f(t, y), f(y, t)]
        }
    }
}

/// What a section takes off a right angle at size 1: its area, the area's moment about the wall, and the
/// middle's distance from both faces.
fn shape(s: Section) -> (f64, f64, f64) {
    let p = |t: f64| outline(s, t);
    const N: usize = 20000;
    let (mut a, mut m) = (0., 0.);
    for k in 0..N {
        let (q, r) = (p(k as f64 / N as f64), p((k + 1) as f64 / N as f64));
        // The strip up to the wall.
        let (h, x) = (r[1] - q[1], 0.5 * (q[0] + r[0]));
        a += h * x;
        m += 0.5 * h * x * x;
    }
    (a, m, p(0.5)[0])
}

/// The run of a check: an outline at a height with the material on its left and below (a rim), on its left
/// and above a plate that goes on outside (a foot), and so on: `out` 1 where the wall looks right of the
/// outline, -1 left (a hole); `fill` for a concave edge.
struct Run<'a> {
    segs: &'a [Seg2],
    closed: bool,
    z: f64,
    fill: bool,
}

/// Places by their part of the run's length.
fn places(run: &Run, at: &[(f64, f64)]) -> (Vec<(P3, f64)>, Vec<(f64, f64)>) {
    let (m, l) = marks(run.segs);
    at.iter().map(|&(x, r)| {
        let s = x * l;
        let k = m.partition_point(|k| k.s < s).min(m.len() - 1);
        let k = &m[k];
        let p = madd([k.p[0], k.p[1], run.z], [k.d[0], k.d[1], 0.], s - k.s);
        ((p, r), (s, r))
    }).unzip()
}

/// Blends the run, and checks volume, and at places along it the contacts, the faces' directions there and the
/// section's middle.
fn check(g: &GBrep, run: &Run, at: &[(f64, f64)], smooth: bool, section: Section) -> Result<GBrep, String> {
    let (m, l) = marks(run.segs);
    let (pts, spots) = places(run, at);
    let size = if at.len() == 1 { Size::Constant(at[0].1) } else if smooth { Size::Smooth(pts) } else { Size::Linear(pts) };
    let [p, ..] = on(&run.segs[0], 0.37);
    let e = edge_at(g, [p[0], p[1], run.z]);
    let h = blend_with(g, &[RunBlend { edges: vec![e], size, section }])?;
    let r = |s: f64| law(&spots, smooth, run.closed.then_some(l), s);
    let (a, mo, mid) = shape(section);
    // The wall looks to the right of the outline; the section lies left of it, or right where it fills.
    let side = if run.fill { -1. } else { 1. };
    let want: f64 = m.iter().map(|k| { let r = r(k.s); k.ds * r * r * (a - side * k.k * mo * r) }).sum();
    let got = (props(g).unwrap().volume - sound(&h)) * side;
    if (got - want).abs() >= 1e-5 * want {
        return Err(format!("a volume of {got}, not {want}"));
    }
    let near = |p: P3, new: bool| {
        (0..h.faces.len()).filter(|&f| !new || !matches!(h.faces[f].surf, bzk::geom::Surface::Plane(_)) || section == Section::Chamfer).filter_map(|f| {
            let s = &h.faces[f].surf;
            let q = s.invert(p, None);
            let d = dist(s.at(q[0], q[1]), p);
            d.is_finite().then(|| (d, s.normal(q[0], q[1])))
        }).filter(|x| x.0 < 1e-5).collect::<Vec<_>>()
    };
    for j in 0..23 {
        let k = &m[(j * m.len()) / 23 + 137];
        let r = r(k.s);
        let (p, n) = ([k.p[0], k.p[1], run.z], [k.d[1], -k.d[0], 0.]);
        let mix = |a: f64, b: f64| madd(madd(p, n, -side * a * r), Z, -side * b * r);
        if section != Section::Chamfer {
            // On the new face at both contacts, tangent there, and the middle.
            for (q, dir) in [(mix(1., 0.), Z), (mix(0., 1.), n)] {
                if !near(q, true).iter().any(|x| len(cross(unit(x.1), dir)) < 1e-4) {
                    return Err(format!("no contact at {q:?} of size {r}: {:?}", near(q, true)));
                }
            }
        }
        if near(mix(mid, mid), true).is_empty() {
            return Err(format!("not the section at {p:?} of size {r}"));
        }
    }
    Ok(h)
}

fn line(a: P2, b: P2) -> Seg2 {
    Seg2::Line { a, b }
}

/// A rounded rectangle, counter-clockwise from the start of its lower side.
fn rounded(l: P2, r: f64) -> Vec<Seg2> {
    let k = r * (1. - 0.5f64.sqrt());
    let ([x, y], c) = (l, r);
    vec![
        line([c, 0.], [x - c, 0.]),
        Seg2::Arc { a: [x - c, 0.], m: [x - k, k], b: [x, c] },
        line([x, c], [x, y - c]),
        Seg2::Arc { a: [x, y - c], m: [x - k, y - k], b: [x - c, y] },
        line([x - c, y], [c, y]),
        Seg2::Arc { a: [c, y], m: [k, y - k], b: [0., y - c] },
        line([0., y - c], [0., c]),
        Seg2::Arc { a: [0., c], m: [k, k], b: [c, 0.] },
    ]
}

/// A closed outline of cubics that goes on smoothly.
fn wavy(a: f64) -> Vec<Seg2> {
    let q: [P2; 4] = [[20., -3.], [40., 12.], [18., 30.], [-2., 14.]];
    let d: [P2; 4] = [[9., 0.], [a, 8.], [-9., 1.], [0., -7.]];
    (0..4).map(|k| {
        let (p, s, u, v) = (q[k], q[(k + 1) % 4], d[k], d[(k + 1) % 4]);
        Seg2::Spline { poles: vec![p, [p[0] + u[0], p[1] + u[1]], [s[0] - v[0], s[1] - v[1]], s] }
    }).collect()
}

fn prism(segs: &[Seg2], z: f64, h: f64) -> GBrep {
    extrude(&Profile { o: [0., 0., z], n: Z, x: X, loops: vec![segs.to_vec()] }, h).unwrap()
}

/// The prism standing on a plate that reaches over it on all sides.
fn on_plate(segs: &[Seg2]) -> GBrep {
    let plate = box_brep([-30., -30., -5.], X, Y, Z, [100., 90., 5.]);
    boolean(&plate, &prism(segs, 0., 10.), BoolOp::Fuse).unwrap()
}

/// Two sides of a plate, the arc between them, and corners at their ends.
fn hook() -> Vec<Seg2> {
    let k = 10. * (1. - 0.5f64.sqrt());
    vec![line([35., 0.], [35., 15.]), Seg2::Arc { a: [35., 15.], m: [35. - k, 25. - k], b: [25., 25.] }, line([25., 25.], [0., 25.]), line([0., 25.], [0., 0.]), line([0., 0.], [35., 0.])]
}

/// All of a test's cases, then the first that failed.
#[derive(Default)]
struct Tally(usize, Vec<String>);

impl Tally {
    fn add(&mut self, what: String, r: Result<GBrep, String>) {
        self.0 += 1;
        if let Err(e) = r {
            println!("{what}: {e}");
            self.1.push(what);
        }
    }
}

impl Drop for Tally {
    fn drop(&mut self) {
        if !std::thread::panicking() {
            assert!(self.1.is_empty(), "{} of {} failed", self.1.len(), self.0);
        }
    }
}

const ALL: [Section; 5] = [Section::Round, Section::Curvature, Section::Conic(0.3), Section::Conic(0.9), Section::Chamfer];

/// Line, arc, line with corners at both ends; sizes at the ends, in between, and only in between.
#[test]
fn along_an_open_run() {
    let g = prism(&hook(), 0., 10.);
    let run = Run { segs: &hook()[..3], closed: false, z: 10., fill: false };
    let mut t = Tally::default();
    for s in ALL {
        for at in [&[(0., 1.), (1., 3.)][..], &[(0., 1.), (0.4, 3.), (1., 2.)], &[(0.2, 1.), (0.3, 1.), (0.8, 2.5)], &[(0., 2.)]] {
            for smooth in [false, true] {
                t.add(format!("{s:?} {at:?} {smooth}"), check(&g, &run, at, smooth, s));
            }
        }
    }
}

/// Rims that close: a plate with rounded corners, a circle, an ellipse, cubics; one place in between, two and
/// more; convex, and concave at the foot of the same outline on a plate.
#[test]
fn round_a_closed_run() {
    let ellipse = vec![Seg2::Ellipse { c: [15., 12.], major: [16., 5.], minor: 9., arc: None }];
    let mut t = Tally::default();
    for (n, segs) in [rounded([40., 30.], 6.), vec![Seg2::Circle { c: [10., 10.], r: 12. }], ellipse, wavy(3.)].into_iter().enumerate() {
        let run = Run { segs: &segs, closed: true, z: 10., fill: false };
        let foot = Run { z: 0., fill: true, ..run };
        let (g, f) = (prism(&segs, 0., 10.), on_plate(&segs));
        for s in ALL {
            for (at, smooth) in [(&[(0.3, 2.)][..], false), (&[(0.1, 1.), (0.6, 2.5)], true), (&[(0., 1.), (0.25, 1.), (0.5, 2.), (0.8, 1.5)], false)] {
                t.add(format!("rim {n} {s:?} {at:?} {smooth}"), check(&g, &run, at, smooth, s));
                t.add(format!("foot {n} {s:?} {at:?} {smooth}"), check(&f, &foot, at, smooth, s));
            }
        }
    }
}

/// Where the size stays, the faces are those of the ordinary round.
#[test]
fn constant_stretches_stay_exact() {
    use bzk::geom::Surface;
    let segs = rounded([40., 30.], 6.);
    let g = prism(&segs, 0., 10.);
    // The same size from the middle of the lower side to the middle of the upper.
    let at = vec![([20., 0., 10.], 2.), ([40., 15., 10.], 2.), ([20., 30., 10.], 2.), ([0., 15., 10.], 1.)];
    let e = edge_at(&g, [20., 0., 10.]);
    for size in [Size::Linear(at.clone()), Size::Smooth(at)] {
        let h = blend_with(&g, &[RunBlend { edges: vec![e], size, section: Section::Round }]).unwrap();
        let n = |f: &dyn Fn(&Surface) -> bool| h.faces.iter().filter(|x| f(&x.surf)).count();
        assert_eq!(n(&|s| matches!(s, Surface::Torus(_, _, r) if (r - 2.).abs() < 1e-12)), 2);
        assert!(n(&|s| matches!(s, Surface::Cyl(_, r) if (r - 2.).abs() < 1e-12)) >= 3);
    }
    // One size at every place: the ordinary blend.
    let p = |x: f64| ([x, 0., 10.], 1.5);
    let one = blend_with(&g, &[RunBlend { edges: vec![e], size: Size::Smooth(vec![p(10.), p(30.)]), section: Section::Round }]).unwrap();
    let old = blend(&g, &[e], 1.5, true).unwrap();
    assert_eq!(one.faces.len(), old.faces.len());
    assert_eq!(volume(&one), volume(&old));
}

/// Several at once, each its own way; and what is refused.
#[test]
fn several_and_refusals() {
    let segs = rounded([40., 30.], 6.);
    let g = prism(&segs, 0., 10.);
    let (top, foot) = (edge_at(&g, [20., 0., 10.]), edge_at(&g, [20., 0., 0.]));
    let a = RunBlend { edges: vec![top], size: Size::Linear(vec![([20., 0., 10.], 1.), ([20., 30., 10.], 3.)]), section: Section::Round };
    let b = RunBlend { edges: vec![foot], size: Size::Constant(2.), section: Section::Curvature };
    let v = props(&g).unwrap().volume;
    let off = |b: &[RunBlend]| v - sound(&blend_with(&g, b).unwrap());
    let (x, y, both) = (off(&[a.clone()]), off(&[b.clone()]), off(&[a.clone(), b.clone()]));
    assert!((x + y - both).abs() < 1e-6, "{x} {y} {both}");
    let no = |b: RunBlend| blend_with(&g, &[b]).err().expect("a refusal");
    let far = no(RunBlend { size: Size::Linear(vec![([20., 0., 10.], 1.), ([20., 9., 10.], 3.)]), ..a.clone() });
    assert!(far.contains("does not lie on the run"), "{far}");
    let twice = no(RunBlend { size: Size::Linear(vec![([20., 0., 10.], 1.), ([20., 0., 10.], 3.)]), ..a.clone() });
    assert!(twice.contains("two radii at one place"), "{twice}");
    let two = no(RunBlend { edges: vec![top, foot], ..a.clone() });
    assert!(two.contains("several runs"), "{two}");
    no(RunBlend { size: Size::Linear(vec![([20., 0., 10.], 1.), ([20., 30., 10.], 30.)]), ..a.clone() });
    no(RunBlend { size: Size::Constant(f64::NAN), ..a.clone() });
    no(RunBlend { section: Section::Conic(1.), ..a.clone() });
    assert!(blend_with(&g, &[a.clone(), a]).is_err());
}

/// The curvature of a surface through p across the direction `along`, seen from the side of n.
fn bend(s: &Surface, p: P3, along: P3, n: P3) -> f64 {
    let uv = s.invert(p, None);
    let m = |uv: P2| {
        let m = unit(s.normal(uv[0], uv[1]));
        if dot(m, n) < 0. { mul(m, -1.) } else { m }
    };
    let t = unit(cross(n, along));
    let (_, a, b) = s.d1(uv[0], uv[1]);
    let (aa, ab, bb, x, y) = (dot(a, a), dot(a, b), dot(b, b), dot(t, a), dot(t, b));
    let det = aa * bb - ab * ab;
    let d = [(x * bb - y * ab) / det, (y * aa - x * ab) / det];
    let go = |h: f64| m([uv[0] + h * d[0], uv[1] + h * d[1]]);
    -dot(sub(go(1e-4), go(-1e-4)), t) / 2e-4
}

/// Along both contacts the curvature goes over into the faces', whatever they are; that of a ball does not.
#[test]
fn the_curvature_goes_over() {
    let plate = box_brep([-30., -30., -8.], X, Y, Z, [60., 60., 8.]);
    let tilt = unit([0.4, 0.1, 1.]);
    let pin = cylinder_brep(mul(tilt, -4.), tilt, unit(cross(tilt, Y)), 9., 34.);
    let pipes = boolean(&cylinder_brep([-20., 0., 0.], X, Y, 10., 40.), &cylinder_brep([0.; 3], Z, X, 6., 25.), BoolOp::Fuse).unwrap();
    // A barrel with a flat top: the wall is curved both ways.
    let arc = vec![Seg2::Line { a: [0., 0.], b: [8., 0.] }, Seg2::Arc { a: [8., 0.], m: [10., 7.], b: [7., 14.] }, Seg2::Line { a: [7., 14.], b: [0., 14.] }, Seg2::Line { a: [0., 14.], b: [0., 0.] }];
    let barrel = revolve(&Profile { o: [0.; 3], n: [0., -1., 0.], x: X, loops: vec![arc] }, [0.; 3], Z, 2. * PI, 0.).unwrap();
    let pinned = boolean(&plate, &pin, BoolOp::Fuse).unwrap();
    let drilled = boolean(&cylinder_brep([-20., 0., 0.], X, Y, 10., 40.), &cylinder_brep([0.; 3], Z, X, 5., 25.), BoolOp::Cut).unwrap();
    let foot = |g: &GBrep| g.edges.iter().position(|e| matches!(e.curve, Some(Curve::Ellipse { .. } | Curve::Nurbs(_)))).unwrap();
    let cases = [
        ("a pin at a slant", foot(&pinned), pinned.clone(), 3.),
        ("two pipes", foot(&pipes), pipes.clone(), 2.),
        ("a drilled pipe", foot(&drilled), drilled.clone(), 1.),
        ("a barrel's rim", edge_at(&barrel, [0., 7., 14.]), barrel.clone(), 1.5),
    ];
    for (name, e, g, r) in cases {
        for (size, exact) in [(Size::Constant(r), true), (Size::Smooth(vec![(at_edge(&g, e, 0.1), 0.6 * r), (at_edge(&g, e, 0.6), r)]), false)] {
            for section in [Section::Curvature, Section::Round] {
                let h = blend_with(&g, &[RunBlend { edges: vec![e], size: size.clone(), section }]).unwrap_or_else(|x| panic!("{name}: {x}"));
                sound(&h);
                let (mut seen, mut worst) = (0, 0f64);
                for (k, ed) in h.edges.iter().enumerate() {
                    let f: Vec<usize> = (0..h.faces.len()).filter(|&f| h.faces[f].wires.iter().flatten().any(|u| u.0 == k)).collect();
                    let Some(c) = &ed.curve else { continue };
                    let made = |f: usize| !g.faces.iter().any(|x| format!("{:?}", x.surf) == format!("{:?}", h.faces[f].surf));
                    if f.len() != 2 || made(f[0]) == made(f[1]) {
                        continue;
                    }
                    for x in [0.2, 0.45, 0.7] {
                        let (p, d) = c.d1(ed.t0 + x * (ed.t1 - ed.t0));
                        let s = [0, 1].map(|i| &h.faces[f[i]].surf);
                        let n = s.map(|s| { let uv = s.invert(p, None); unit(s.normal(uv[0], uv[1])) });
                        // A contact line, not where the blend ends.
                        assert!(dot(n[0], n[1]).abs() > 1. - 1e-9, "{name}");
                        let b = s.map(|s| bend(s, p, unit(d), n[0]));
                        worst = worst.max((b[0] - b[1]).abs() * r);
                        seen += 1;
                    }
                }
                println!("{name} {section:?} {size:?}: {worst:e} at {seen}");
                assert!(seen >= 6, "{name}");
                assert!(if section == Section::Curvature { worst < 2e-3 } else { worst > 0.3 }, "{name} {exact}: {worst}");
            }
        }
    }
}

fn at_edge(g: &GBrep, e: usize, x: f64) -> P3 {
    let ed = &g.edges[e];
    ed.curve.as_ref().unwrap().at(ed.t0 + x * (ed.t1 - ed.t0))
}

/// A run that ends at walls at a slant: the sections go on beyond the edge's end and stop at the wall, each a
/// different part of it.
#[test]
fn ends_at_slanted_walls() {
    // The edge from (0, 0) to (30, 0), the walls at its ends to (30 k0, 30) and (30 + 30 k1, 30).
    for (k0, k1) in [(0.4, -0.3), (-0.5, 0.6), (0.2, 0.7)] {
        let q = [[0., 0.], [30., 0.], [30. + 30. * k1, 30.], [30. * k0, 30.]];
        let g = prism(&(0..4).map(|k| line(q[k], q[(k + 1) % 4])).collect::<Vec<_>>(), 0., 12.);
        let v = sound(&g);
        for (section, fill) in [Section::Round, Section::Curvature, Section::Conic(0.6), Section::Chamfer].into_iter().flat_map(|s| [(s, false), (s, true)]) {
            for smooth in [false, true] {
                let at = [(6., 1.5), (15., 3.), (22., 2.)];
                let places: Vec<(P3, f64)> = at.iter().map(|&(x, r)| ([x, 0., 12.], r)).collect();
                let size = if smooth { Size::Smooth(places) } else { Size::Linear(places) };
                // The same as a hollow: a big block round it, for a concave edge.
                let g = if fill {
                    let b = box_brep([-40., -20., 12.], X, Y, Z, [110., 80., 10.]);
                    boolean(&b, &g, BoolOp::Fuse).unwrap()
                } else {
                    g.clone()
                };
                let v = if fill { props(&g).unwrap().volume } else { v };
                let h = blend_with(&g, &[RunBlend { edges: vec![edge_at(&g, [15., 0., 12.])], size, section }]).unwrap();
                // What lies in each section between the walls. Under a block the round fills outside the edge, where
                // the walls go on: there it ends square to nothing but the block, and the sections stop
                // at the walls' planes.
                let s = if fill { -1. } else { 1. };
                let (x0, x1, n, m) = (-4., 34., 1900, 400);
                let mut want = 0.;
                for i in 0..n {
                    let x = x0 + (x1 - x0) * (i as f64 + 0.5) / n as f64;
                    let r = law(&at, smooth, None, x);
                    let mut last = outline(section, 0.);
                    for k in 1..=m {
                        let p = outline(section, k as f64 / m as f64);
                        // Between two neighbours the depth 0.5 (p1 + q1) over a from p0 to q0, cut off by the walls.
                        let a = 0.5 * (p[0] + last[0]) * r * s;
                        if x > k0 * a && x < 30. + k1 * a {
                            want += (last[0] - p[0]) * 0.5 * (p[1] + last[1]) * r * r * (x1 - x0) / n as f64;
                        }
                        last = p;
                    }
                }
                let got = (sound(&h) - v) * -s;
                println!("{k0} {k1} {section:?} {fill} {smooth}: {got} {want}");
                assert!((got - want).abs() < 1e-3 * want, "{k0} {k1} {section:?} {fill} {smooth}: {got} not {want}");
            }
        }
    }
}
