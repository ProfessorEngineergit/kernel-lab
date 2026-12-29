//! Volume of a B-rep without a mesh: the divergence theorem turns the volume into a sum over faces
//! of the integral of p . (Su x Sv) / 3 over each face's parameter domain, and Green's theorem
//! turns each of those into an integral along the face's boundary in its parameters:
//!
//!   integral over D of F(u, v) du dv = loop integral of P(u, v) dv,  P = integral of F du.
//!
//! For planes, cylinders, cones, spheres and tori F is a trigonometric polynomial in u, so P is
//! closed-form; the boundary integral is Gauss-Legendre over short pieces of each edge use (exact
//! for lines on planes, to rounding elsewhere for analytic edges, to the parameter curves' fit
//! for spline ones). Linear sweeps with straight parameter trims use the primitive in v.
//! Other surfaces: None (the caller falls back to a mesh).

use crate::gbrep::GBrep;
use crate::geom::{cross, dot, sub, Curve, PCurve, Surface, P2, P3};
use std::f64::consts::PI;

/// 8-point Gauss-Legendre nodes and weights on [-1, 1].
const GL_X: [f64; 8] = [
    -0.960_289_856_497_536_3,
    -0.796_666_477_413_626_7,
    -0.525_532_409_916_329,
    -0.183_434_642_495_649_8,
    0.183_434_642_495_649_8,
    0.525_532_409_916_329,
    0.796_666_477_413_626_7,
    0.960_289_856_497_536_3,
];
const GL_W: [f64; 8] = [
    0.101_228_536_290_376_26,
    0.222_381_034_453_374_47,
    0.313_706_645_877_887_3,
    0.362_683_783_378_362,
    0.362_683_783_378_362,
    0.313_706_645_877_887_3,
    0.222_381_034_453_374_47,
    0.101_228_536_290_376_26,
];

/// The antiderivative in u of F = p . (Su x Sv), from u = 0.
fn antiderivative(s: &Surface) -> Option<Box<dyn Fn(f64, f64) -> f64 + '_>> {
    match s {
        Surface::Plane(a) => {
            let oz = dot(a.o, a.z);
            Some(Box::new(move |u, _v| oz * u))
        }
        Surface::Cyl(a, r) => {
            let (ox, oy, r) = (dot(a.o, a.x), dot(a.o, a.y), *r);
            Some(Box::new(move |u, _v| {
                let (sn, cs) = u.sin_cos();
                r * (ox * sn - oy * cs) + r * r * u
            }))
        }
        Surface::Cone(a, r0, ang) => {
            let (ox, oy, oz, r0) = (dot(a.o, a.x), dot(a.o, a.y), dot(a.o, a.z), *r0);
            let (sa, ca) = ang.sin_cos();
            Some(Box::new(move |u, v| {
                let (sn, cs) = u.sin_cos();
                let rho = r0 + v * sa;
                rho * (ca * (ox * sn - oy * cs) + (rho * ca - oz * sa - v * ca * sa) * u)
            }))
        }
        Surface::Sphere(a, r) => {
            let (ox, oy, oz, r) = (dot(a.o, a.x), dot(a.o, a.y), dot(a.o, a.z), *r);
            Some(Box::new(move |u, v| {
                let (sn, cs) = u.sin_cos();
                let (sv, cv) = v.sin_cos();
                r * r * cv * (cv * (ox * sn - oy * cs) + (sv * oz + r) * u)
            }))
        }
        Surface::Torus(a, rr, r) => {
            let (ox, oy, oz, rr, r) = (dot(a.o, a.x), dot(a.o, a.y), dot(a.o, a.z), *rr, *r);
            Some(Box::new(move |u, v| {
                let (sn, cs) = u.sin_cos();
                let (sv, cv) = v.sin_cos();
                let k = rr + r * cv;
                k * r * (cv * (ox * sn - oy * cs) + (sv * oz + k * cv + r * sv * sv) * u)
            }))
        }
        _ => None,
    }
}

fn pc_d(pc: &PCurve, t: f64) -> P2 {
    match pc {
        PCurve::Line { d, .. } => *d,
        PCurve::Trig { d, x, y, .. } => {
            let (sn, cs) = t.sin_cos();
            [d[0] - x[0] * sn + y[0] * cs, d[1] - x[1] * sn + y[1] * cs]
        }
        PCurve::Spline { knots, poles } => {
            let n = knots.len() - 1;
            let k = match knots.binary_search_by(|x| x.partial_cmp(&t).unwrap()) {
                Ok(i) => i.min(n - 1),
                Err(i) => i.saturating_sub(1).min(n - 1),
            };
            let h = knots[k + 1] - knots[k];
            let s = (t - knots[k]) / h;
            let q = 1.0 - s;
            let (b0, b1, b2, b3) = (poles[3 * k], poles[3 * k + 1], poles[3 * k + 2], poles[3 * k + 3]);
            let f = |i: usize| 3.0 * ((b1[i] - b0[i]) * q * q + 2.0 * (b2[i] - b1[i]) * q * s + (b3[i] - b2[i]) * s * s) / h;
            [f(0), f(1)]
        }
    }
}

/// Breakpoints of [a, b] (a < b) for the quadrature: knots inside, and pieces no longer than
/// `step` in t.
fn pieces(a: f64, b: f64, knots: &[f64], step: f64) -> Vec<f64> {
    let mut ts = vec![a];
    ts.extend(knots.iter().copied().filter(|&k| k > a && k < b));
    ts.push(b);
    let mut out = vec![a];
    for w in ts.windows(2) {
        let n = (((w[1] - w[0]) / step).ceil() as usize).clamp(1, 4096);
        for i in 1..=n {
            out.push(w[0] + (w[1] - w[0]) * i as f64 / n as f64);
        }
    }
    out
}

fn integrate(ts: &[f64], f: &dyn Fn(f64) -> f64) -> f64 {
    let mut sum = 0.0;
    for w in ts.windows(2) {
        let (m, h) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
        for i in 0..8 {
            sum += GL_W[i] * h * f(m + h * GL_X[i]);
        }
    }
    sum
}

/// 4-point Gauss-Legendre (pieces of fitted splines: short, cubic in t).
const GL4_X: [f64; 4] = [-0.861_136_311_594_052_6, -0.339_981_043_584_856_3, 0.339_981_043_584_856_3, 0.861_136_311_594_052_6];
const GL4_W: [f64; 4] = [0.347_854_845_137_453_9, 0.652_145_154_862_546_1, 0.652_145_154_862_546_1, 0.347_854_845_137_453_9];

fn integrate4(ts: &[f64], f: &dyn Fn(f64) -> f64) -> f64 {
    let mut sum = 0.0;
    for w in ts.windows(2) {
        let (m, h) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
        for i in 0..4 {
            sum += GL4_W[i] * h * f(m + h * GL4_X[i]);
        }
    }
    sum
}

/// For S = C(u) + v D the integrand F = C . (C' x D) is independent
/// of v. Green's theorem gives -v F du along each oriented trim.
fn extrusion_term(g: &GBrep, fi: usize, curve: &Curve, dir: P3) -> Option<f64> {
    let f = &g.faces[fi];
    let mut sum = 0.0;
    for &(e, fw) in f.wires.iter().flatten() {
        let ed = &g.edges[e];
        let entry = ed.pcs.iter().find(|x| x.0 == fi)?;
        let pc = if fw { &entry.1 } else { entry.2.as_ref().unwrap_or(&entry.1) };
        let PCurve::Line { d, .. } = pc else { return None };
        if d[0] == 0.0 {
            continue;
        }
        let [u0, v0] = pc.at(ed.t0.min(ed.t1));
        let u1 = pc.at(ed.t0.max(ed.t1))[0];
        let (a, b) = (u0.min(u1), u0.max(u1));
        let ts = match curve {
            Curve::Line { .. } => vec![a, b],
            Curve::Circle { .. } | Curve::Ellipse { .. } => pieces(a, b, &[], PI / 8.0),
            // With affine v(u) the polynomial degree is at most twice the curve degree.
            Curve::Nurbs(n) if !n.rational && !n.periodic && n.kn.deg <= 7 => {
                let (lo, hi) = n.kn.domain();
                if a < lo || b > hi {
                    return None;
                }
                pieces(a, b, &n.kn.distinct().0, f64::INFINITY)
            }
            _ => return None,
        };
        let value = integrate(&ts, &|u| {
            let (p, dp) = curve.d1(u);
            let v = v0 + (u - u0) * d[1] / d[0];
            -v * dot(p, cross(dp, dir))
        });
        sum += if fw == (u1 > u0) { value } else { -value };
    }
    sum.is_finite().then_some(if f.rev { -sum } else { sum })
}

/// Three times the signed volume contribution of face fi (face orientation applied).
pub fn face_term(g: &GBrep, fi: usize) -> Option<f64> {
    let f = &g.faces[fi];
    if let Surface::Extrusion(c, dir) = &f.surf {
        return extrusion_term(g, fi, c, *dir);
    }
    let pf = antiderivative(&f.surf)?;
    let mut sum = 0.0;
    for w in &f.wires {
        for &(e, fw) in w {
            let ed = &g.edges[e];
            let (a, b) = (ed.t0.min(ed.t1), ed.t0.max(ed.t1));
            if !(b > a) {
                continue;
            }
            let val = if let Surface::Plane(ax) = &f.surf {
                // On a plane the parameters are the curve's local coordinates.
                let c = ed.curve.as_ref()?;
                let (knots, step): (Vec<f64>, f64) = match c {
                    Curve::Line { .. } => (Vec::new(), f64::INFINITY),
                    Curve::Circle { .. } | Curve::Ellipse { .. } => (Vec::new(), PI / 8.0),
                    Curve::Nurbs(n) => (n.kn.distinct().0, f64::INFINITY),
                };
                let ts = pieces(a, b, &knots, step);
                integrate(&ts, &|t: f64| {
                    let (p, d) = c.d1(t);
                    let q = sub(p, ax.o);
                    pf(dot(q, ax.x), dot(q, ax.y)) * dot(d, ax.y)
                })
            } else {
                let entry = ed.pcs.iter().find(|x| x.0 == fi)?;
                let pc = if fw { &entry.1 } else { entry.2.as_ref().unwrap_or(&entry.1) };
                let g = |t: f64| {
                    let uv = pc.at(t);
                    pf(uv[0], uv[1]) * pc_d(pc, t)[1]
                };
                // Only the angular parameters need short pieces: P is polynomial (degree <= 3)
                // in v on cylinders and cones, which 8 Gauss points integrate exactly.
                let wv = if matches!(f.surf, Surface::Cyl(..) | Surface::Cone(..)) { 0.0 } else { 1.0 };
                match pc {
                    PCurve::Line { d, .. } => integrate(&pieces(a, b, &[], (PI / 8.0) / (d[0].abs() + wv * d[1].abs()).max(1e-300)), &g),
                    PCurve::Trig { d, x, y, .. } => {
                        let amp = x[0].abs() + y[0].abs() + wv * (x[1].abs() + y[1].abs());
                        integrate(&pieces(a, b, &[], (PI / 8.0) / (1e-300 + d[0].abs() + wv * d[1].abs() + amp.min(1.0).max(if amp > 0.0 { 1.0 } else { 0.0 }))), &g)
                    }
                    PCurve::Spline { knots, .. } => integrate4(&pieces(a, b, knots, (PI / 8.0) / spline_speed(pc, wv)), &g),
                }
            };
            sum += if fw { val } else { -val };
        }
    }
    Some(if f.rev { -sum } else { sum })
}

/// A bound on |du/dt| + |dv/dt| of a spline parameter curve (from its Bezier poles).
fn spline_speed(pc: &PCurve, wv: f64) -> f64 {
    let PCurve::Spline { knots, poles } = pc else { return 1.0 };
    let mut m: f64 = 1e-300;
    for k in 0..knots.len() - 1 {
        let h = knots[k + 1] - knots[k];
        if !(h > 0.0) {
            continue;
        }
        for j in 0..3 {
            let (a, b) = (poles[3 * k + j], poles[3 * k + j + 1]);
            m = m.max(3.0 * ((b[0] - a[0]).abs() + wv * (b[1] - a[1]).abs()) / h);
        }
    }
    m
}

/// Signed volume of a shell (positive for an outer shell, negative for a void).
pub fn shell_volume(g: &GBrep, sh: usize) -> Option<f64> {
    let mut s = 0.0;
    for &fi in &g.shells[sh] {
        s += face_term(g, fi)?;
    }
    Some(s / 3.0)
}

/// Volume of every solid together (shells summed with their signs).
pub fn volume(g: &GBrep) -> Option<f64> {
    let mut s = 0.0;
    for fi in 0..g.faces.len() {
        s += face_term(g, fi)?;
    }
    Some(s / 3.0)
}

/// The volume to a few parts in a thousand, freeform faces included: the divergence integral about
/// the origin o, on each face by Green's theorem over its trims, with the inner integral by
/// quadrature. None where the terms cancel too far for that accuracy.
pub(crate) fn volume_estimate(g: &GBrep, o: P3) -> Option<f64> {
    signed_estimate(g, o).map(f64::abs)
}

/// The same, less than nothing where the faces look inwards.
pub(crate) fn signed_estimate(g: &GBrep, o: P3) -> Option<f64> {
    let (mut sum, mut abs) = (0.0, 0.0);
    for fi in 0..g.faces.len() {
        let t = rough_term(g, fi, o)?;
        sum += t;
        abs += t.abs();
    }
    let v = sum / 3.0;
    (v.is_finite() && v.abs() > 0.03 * abs / 3.0).then_some(v)
}

fn rough_term(g: &GBrep, fi: usize, o: P3) -> Option<f64> {
    let f = &g.faces[fi];
    let s = &f.surf;
    let flux = |u: f64, v: f64| {
        let (p, su, sv) = s.d1(u, v);
        dot(sub(p, o), cross(su, sv))
    };
    if let Surface::Plane(ax) = s {
        // The distance of o times the area.
        let h = dot(sub(ax.o, o), ax.z);
        let mut a = 0.0;
        for &(e, fw) in f.wires.iter().flatten() {
            let ed = &g.edges[e];
            let c = ed.curve.as_ref()?;
            let (knots, step) = match c {
                Curve::Line { .. } => (Vec::new(), f64::INFINITY),
                Curve::Circle { .. } | Curve::Ellipse { .. } => (Vec::new(), PI / 4.0),
                Curve::Nurbs(n) => (n.kn.distinct().0, f64::INFINITY),
            };
            let x = integrate4(&pieces(ed.t0.min(ed.t1), ed.t0.max(ed.t1), &knots, step), &|t: f64| {
                let (p, d) = c.d1(t);
                dot(sub(p, ax.o), ax.x) * dot(d, ax.y)
            });
            a += if fw { x } else { -x };
        }
        return Some(if f.rev { -a * h } else { a * h });
    }
    // The trims' box, and the knots of the surface in it.
    let uses: Vec<(&PCurve, f64, f64, bool)> = f
        .wires
        .iter()
        .flatten()
        .map(|&(e, fw)| {
            let ed = &g.edges[e];
            let x = ed.pcs.iter().find(|x| x.0 == fi)?;
            Some((if fw { &x.1 } else { x.2.as_ref().unwrap_or(&x.1) }, ed.t0.min(ed.t1), ed.t0.max(ed.t1), fw))
        })
        .collect::<Option<_>>()?;
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for (pc, a, b, _) in &uses {
        for i in 0..=8 {
            let q = pc.at(a + (b - a) * i as f64 / 8.0);
            for k in 0..2 {
                lo[k] = lo[k].min(q[k]);
                hi[k] = hi[k].max(q[k]);
            }
        }
    }
    // Pieces of one parameter's range, short enough for four points each.
    let cut = |k: usize| -> Vec<f64> {
        let spline = |kn: &crate::geom::Knots| pieces(lo[k], hi[k], &kn.distinct().0, f64::INFINITY);
        let turn = || pieces(lo[k], hi[k], &[], PI / 4.0);
        let of = |c: &Curve| match c {
            Curve::Line { .. } => vec![lo[k], hi[k]],
            Curve::Circle { .. } | Curve::Ellipse { .. } => turn(),
            Curve::Nurbs(n) => spline(&n.kn),
        };
        match (s, k) {
            (Surface::Nurbs(n), 0) => spline(&n.ku),
            (Surface::Nurbs(n), _) => spline(&n.kv),
            (Surface::Extrusion(c, _), 0) => of(c),
            (Surface::Revolution(c, ..), 1) => of(c),
            (Surface::Extrusion(..) | Surface::Cyl(..) | Surface::Cone(..), 1) => vec![lo[k], hi[k]],
            _ => turn(),
        }
    };
    if !(hi[0] > lo[0] && hi[1] > lo[1]) {
        return Some(0.0);
    }
    let cuts = [cut(0), cut(1)];
    // Inner integral along the parameter with fewer pieces.
    let k = if cuts[0].len() <= cuts[1].len() { 0 } else { 1 };
    let inner = |q: P2| -> f64 {
        let c = &cuts[k];
        let mut ts: Vec<f64> = c.iter().copied().filter(|&x| x < q[k]).collect();
        if ts.is_empty() {
            ts.push(lo[k]);
        }
        ts.push(q[k]);
        integrate4(&ts, &|x| if k == 0 { flux(x, q[1]) } else { flux(q[0], x) })
    };
    let mut sum = 0.0;
    for &(pc, a, b, fw) in &uses {
        // Along the inner direction the trim contributes nothing.
        if let PCurve::Line { d, .. } = pc {
            if d[1 - k] == 0.0 {
                continue;
            }
        }
        let (qa, qb) = (pc.at(a), pc.at(b));
        let along = cuts[1 - k].iter().filter(|&&x| (x > qa[1 - k]) != (x > qb[1 - k])).count() + 1;
        let knots: &[f64] = if let PCurve::Spline { knots, .. } = pc { knots } else { &[] };
        let step = match pc {
            PCurve::Trig { .. } => (PI / 4.0).min((b - a) / along as f64),
            PCurve::Line { .. } => (b - a) / along as f64,
            // Fitted pieces are as many as the curve needs.
            PCurve::Spline { .. } => f64::INFINITY,
        };
        let x = integrate4(&pieces(a, b, knots, step), &|t| inner(pc.at(t)) * pc_d(pc, t)[1 - k]);
        sum += if fw { x } else { -x };
    }
    let sum = if k == 0 { sum } else { -sum };
    Some(if f.rev { -sum } else { sum })
}

/// What a face, or a solid's faces together, measure: area with its first moment, and the volume
/// under the faces (its divergence integral about the origin) with its first moment.
#[derive(Clone, Copy, Debug, Default)]
pub struct Props {
    pub area: f64,
    pub area_moment: P3,
    pub volume: f64,
    pub volume_moment: P3,
}

impl Props {
    fn of(a: &[f64; 8]) -> Props {
        Props { area: a[0], area_moment: [a[1], a[2], a[3]], volume: a[4], volume_moment: [a[5], a[6], a[7]] }
    }
    pub fn plus(&self, b: &Props) -> Props {
        let add = |p: P3, q: P3| [p[0] + q[0], p[1] + q[1], p[2] + q[2]];
        Props { area: self.area + b.area, area_moment: add(self.area_moment, b.area_moment), volume: self.volume + b.volume, volume_moment: add(self.volume_moment, b.volume_moment) }
    }
    pub fn face_centre(&self) -> P3 { self.area_moment.map(|x| x / self.area) }
    pub fn centre(&self) -> P3 { self.volume_moment.map(|x| x / self.volume) }
}

type Eight = [f64; 8];

fn gauss8(ts: &[f64], f: &dyn Fn(f64) -> Eight) -> Eight {
    let mut sum = [0.0; 8];
    for w in ts.windows(2) {
        let (m, h) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
        for i in 0..8 {
            let x = f(m + h * GL_X[i]);
            for k in 0..8 {
                sum[k] += GL_W[i] * h * x[k];
            }
        }
    }
    sum
}

/// The same with four places a piece: exact up to the seventh power.
fn gauss4(ts: &[f64], f: &dyn Fn(f64) -> Eight) -> Eight {
    let mut sum = [0.0; 8];
    for w in ts.windows(2) {
        let (m, h) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
        for i in 0..4 {
            let x = f(m + h * GL4_X[i]);
            for k in 0..8 {
                sum[k] += GL4_W[i] * h * x[k];
            }
        }
    }
    sum
}

/// Places in a span at which its sums are kept, those of Chebyshev with the ends.
const NODES: usize = 13;

/// A trim with more knots than this is one fitted to a course.
const FITTED: usize = 24;

fn node(i: usize) -> f64 { -(PI * i as f64 / (NODES - 1) as f64).cos() }

/// The polynomial through the values at the nodes, at y in [-1, 1].
fn between(rows: &[Eight; NODES], y: f64) -> Eight {
    let (mut top, mut below) = ([0.0; 8], 0.0);
    for (i, row) in rows.iter().enumerate() {
        let d = y - node(i);
        if d.abs() < 1e-15 {
            return *row;
        }
        let w = if i % 2 == 0 { 1.0 } else { -1.0 } * if i == 0 || i == NODES - 1 { 0.5 } else { 1.0 } / d;
        below += w;
        for c in 0..8 {
            top[c] += w * row[c];
        }
    }
    top.map(|x| x / below)
}

/// Properties of a face of any kind, about the origin of coordinates, by quadrature on the exact
/// surface over the exact trims (Green's theorem, the inner integral by quadrature as well). None for a face
/// without parameter curves.
pub fn face_props(g: &GBrep, fi: usize) -> Option<Props> {
    let f = &g.faces[fi];
    let s = &f.surf;
    let ax = if let Surface::Plane(ax) = s { Some(*ax) } else { None };
    // Each use: its place in the parameters and its speed there.
    type Use<'a> = (Box<dyn Fn(f64) -> (P2, P2) + 'a>, f64, f64, bool, Vec<f64>, f64);
    let mut uses: Vec<Use> = Vec::new();
    for &(e, fw) in f.wires.iter().flatten() {
        let ed = &g.edges[e];
        let (a, b) = (ed.t0.min(ed.t1), ed.t0.max(ed.t1));
        if !(b > a) {
            continue;
        }
        if let Some(ax) = ax {
            let c = ed.curve.as_ref()?;
            let (knots, step) = match c {
                Curve::Line { .. } => (Vec::new(), f64::INFINITY),
                Curve::Circle { .. } | Curve::Ellipse { .. } => (Vec::new(), PI / 8.0),
                Curve::Nurbs(n) => (n.kn.distinct().0, f64::INFINITY),
            };
            let at = move |t: f64| {
                let (p, d) = c.d1(t);
                let q = sub(p, ax.o);
                ([dot(q, ax.x), dot(q, ax.y)], [dot(d, ax.x), dot(d, ax.y)])
            };
            uses.push((Box::new(at), a, b, fw, knots, step));
        } else {
            let x = ed.pcs.iter().find(|x| x.0 == fi)?;
            let pc = if fw { &x.1 } else { x.2.as_ref().unwrap_or(&x.1) };
            let (knots, step) = match pc {
                PCurve::Line { .. } => (Vec::new(), f64::INFINITY),
                PCurve::Trig { .. } => (Vec::new(), PI / 8.0),
                PCurve::Spline { knots, .. } => (knots.to_vec(), f64::INFINITY),
            };
            uses.push((Box::new(move |t| (pc.at(t), pc_d(pc, t))), a, b, fw, knots, step));
        }
    }
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for u in &uses {
        for i in 0..=8 {
            let q = u.0(u.1 + (u.2 - u.1) * i as f64 / 8.0).0;
            for k in 0..2 {
                lo[k] = lo[k].min(q[k]);
                hi[k] = hi[k].max(q[k]);
            }
        }
    }
    if !(hi[0] > lo[0] && hi[1] > lo[1]) {
        return None;
    }
    let sg = if f.rev { -1.0 } else { 1.0 };
    let at = |u: f64, v: f64| -> Eight {
        let (p, su, sv) = s.d1(u, v);
        let n = cross(su, sv);
        let da = dot(n, n).sqrt();
        [da, p[0] * da, p[1] * da, p[2] * da, sg * dot(p, n) / 3.0, sg * p[0] * p[0] * n[0] / 2.0, sg * p[1] * p[1] * n[1] / 2.0, sg * p[2] * p[2] * n[2] / 2.0]
    };
    let cut = |k: usize| -> Vec<f64> {
        let turn = || pieces(lo[k], hi[k], &[], PI / 6.0);
        // Knot spans halved: the length of the normal is no polynomial.
        let spline = |kn: &crate::geom::Knots| {
            let ks = pieces(lo[k], hi[k], &kn.distinct().0, f64::INFINITY);
            let mut out = vec![ks[0]];
            ks.windows(2).for_each(|w| out.extend([0.5 * (w[0] + w[1]), w[1]]));
            out
        };
        let of = |c: &Curve| match c {
            Curve::Line { .. } => vec![lo[k], hi[k]],
            Curve::Circle { .. } | Curve::Ellipse { .. } => turn(),
            Curve::Nurbs(n) => spline(&n.kn),
        };
        match (s, k) {
            (Surface::Plane(_), _) => vec![lo[k], hi[k]],
            (Surface::Nurbs(n), 0) => spline(&n.ku),
            (Surface::Nurbs(n), _) => spline(&n.kv),
            (Surface::Extrusion(c, _), 0) => of(c),
            (Surface::Revolution(c, ..), 1) => of(c),
            (Surface::Extrusion(..) | Surface::Cyl(..) | Surface::Cone(..), 1) => vec![lo[k], hi[k]],
            _ => turn(),
        }
    };
    let cuts = [cut(0), cut(1)];
    let k = if cuts[0].len() <= cuts[1].len() { 0 } else { 1 };
    // Along the rulings everything summed is a polynomial of the fourth power at most.
    let sum_in: fn(&[f64], &dyn Fn(f64) -> Eight) -> Eight = match s {
        Surface::Plane(_) => gauss4,
        Surface::Cyl(..) | Surface::Cone(..) if k == 1 => gauss4,
        _ => gauss8,
    };
    // Many places along the trims, as fitted ones have: the whole spans below a place are not summed anew for
    // each. Between two cuts they change smoothly with the outer parameter and are read off a table.
    let places: usize = uses.iter().map(|u| 8 * (u.4.len().max(1) + if u.5.is_finite() { ((u.2 - u.1) / u.5) as usize } else { 0 })).sum();
    let outer = &cuts[1 - k];
    let table = (cuts[k].len() > 2 && places > 2 * NODES * (outer.len() - 1) && !crate::budget::env_on!("BZK_NO_MASS_TABLE"))
        .then(|| (0..outer.len() - 1).map(|_| std::cell::OnceCell::<Vec<Vec<[Eight; NODES]>>>::new()).collect::<Vec<_>>());
    let read = |q: P2, table: &[std::cell::OnceCell<Vec<Vec<[Eight; NODES]>>>]| -> Option<Eight> {
        let x = q[1 - k];
        let j = outer.partition_point(|&c| c <= x).clamp(1, outer.len() - 1) - 1;
        let (a, b) = (outer[j], outer[j + 1]);
        let y = (2.0 * x - a - b) / (b - a);
        if !(y.abs() <= 1.0 + 1e-6) {
            return None;
        }
        // The last cut before q; what is left from there on is summed as it is.
        let m = cuts[k].partition_point(|&c| c < q[k]).max(1) - 1;
        let rest = sum_in(&[cuts[k][m], q[k]], &|x| if k == 0 { at(x, q[1]) } else { at(q[0], x) });
        let below = |o: f64| -> Vec<Eight> {
            let mut sums = vec![[0.0; 8]];
            for w in cuts[k].windows(2) {
                let part = sum_in(w, &|x| if k == 0 { at(x, o) } else { at(o, x) });
                let last = sums[sums.len() - 1];
                sums.push(std::array::from_fn(|c| last[c] + part[c]));
            }
            sums
        };
        // One table between two cuts, or several where one does not follow the sums closely enough; none where
        // several do not either.
        let tables = table[j].get_or_init(|| {
            [1usize, 2, 4].into_iter().find_map(|n| {
                (0..n).map(|p| {
                    let h = (b - a) / n as f64;
                    let mid = a + (p as f64 + 0.5) * h;
                    let mut rows = vec![[[0.0; 8]; NODES]; cuts[k].len()];
                    for i in 0..NODES {
                        for (row, x) in rows.iter_mut().zip(below(mid + 0.5 * h * node(i))) {
                            row[i] = x;
                        }
                    }
                    let close = [-0.93, 0.36].iter().all(|&y| {
                        below(mid + 0.5 * h * y).iter().zip(&rows).all(|(x, row)| {
                            let z = between(row, y);
                            (0..8).all(|c| (x[c] - z[c]).abs() <= 1e-11 * row.iter().fold(0.0f64, |m, r| m.max(r[c].abs())))
                        })
                    });
                    close.then_some(rows)
                }).collect::<Option<Vec<_>>>()
            }).unwrap_or_default()
        });
        if tables.is_empty() {
            return None;
        }
        let mut sum = rest;
        if m > 0 {
            let (n, at) = (tables.len() as f64, 0.5 * (y + 1.0));
            let p = ((at * n).floor().max(0.0) as usize).min(tables.len() - 1);
            let whole = between(&tables[p][m], 2.0 * (at * n - p as f64) - 1.0);
            for c in 0..8 {
                sum[c] += whole[c];
            }
        }
        Some(sum)
    };
    // Up to q along the inner parameter, from the last cut before it.
    let inner = |q: P2| -> Eight {
        if let Some(sum) = table.as_ref().and_then(|t| read(q, t)) {
            return sum;
        }
        let mut ts: Vec<f64> = cuts[k].iter().copied().filter(|&x| x < q[k]).collect();
        if ts.is_empty() {
            ts.push(lo[k]);
        }
        ts.push(q[k]);
        sum_in(&ts, &|x| if k == 0 { at(x, q[1]) } else { at(q[0], x) })
    };
    let mut sum = [0.0; 8];
    for (pc, a, b, fw, knots, step) in &uses {
        let (qa, qb) = (pc(*a).0, pc(*b).0);
        // Along the inner direction the trim contributes nothing.
        if knots.is_empty() && step.is_infinite() && (qa[1 - k] - qb[1 - k]).abs() <= 1e-15 * (hi[1 - k] - lo[1 - k]) {
            continue;
        }
        // Cut where the trim passes from one piece of the surface to the next.
        let mut br = knots.clone();
        for j in 0..2 {
            for &c in cuts[j].iter().filter(|&&c| (c > qa[j]) != (c > qb[j])) {
                let (mut l, mut h) = (*a, *b);
                for _ in 0..60 {
                    let m = 0.5 * (l + h);
                    if (pc(m).0[j] > c) == (qa[j] > c) { l = m } else { h = m }
                }
                br.push(0.5 * (l + h));
            }
        }
        br.sort_by(|x, y| x.total_cmp(y));
        br.dedup_by(|x, y| (*x - *y).abs() < 1e-13 * (b - a));
        // The pieces of a fitted curve are short.
        let along = if knots.len() > FITTED { gauss4 } else { gauss8 };
        let x = along(&pieces(*a, *b, &br, *step), &|t| {
            let (q, d) = pc(t);
            inner(q).map(|y| y * d[1 - k])
        });
        let sign = if *fw { 1.0 } else { -1.0 };
        for j in 0..8 {
            sum[j] += sign * x[j];
        }
    }
    if k == 1 {
        sum = sum.map(|x| -x);
    }
    sum.iter().all(|x| x.is_finite()).then(|| Props::of(&sum))
}

/// The length of a curve between two parameters.
pub fn arc_length(c: &Curve, t0: f64, t1: f64) -> f64 {
    let (a, b) = (t0.min(t1), t0.max(t1));
    let knots = if let Curve::Nurbs(n) = c { n.kn.distinct().0 } else { Vec::new() };
    let run = |n: usize| {
        let ks = pieces(a, b, &knots, if knots.is_empty() { PI / 8.0 } else { f64::INFINITY });
        let ts: Vec<f64> = ks.windows(2).flat_map(|w| (0..n).map(move |i| w[0] + (w[1] - w[0]) * i as f64 / n as f64)).chain([b]).collect();
        gauss8(&ts, &|t| { let d = c.d1(t).1; [dot(d, d).sqrt(), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] })[0]
    };
    let mut l = run(1);
    for n in [2, 4, 8, 16] {
        let m = run(n);
        if (m - l).abs() <= 1e-12 * m {
            return m;
        }
        l = m;
    }
    l
}

/// All faces together: the solid's area and volume with their moments.
pub fn props(g: &GBrep) -> Option<Props> {
    (0..g.faces.len()).try_fold(Props::default(), |m, f| Some(m.plus(&face_props(g, f)?)))
}

/// Volume and the absolute value of every face term (a scale for how exact the sum can be).
pub fn volume_with_scale(g: &GBrep) -> Option<(f64, f64)> {
    let (mut s, mut a) = (0.0, 0.0);
    for fi in 0..g.faces.len() {
        let t = face_term(g, fi)?;
        s += t;
        a += t.abs();
    }
    Some((s / 3.0, a / 3.0))
}

#[allow(dead_code)]
fn _p3(_: P3) {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Ax;

    #[test]
    fn measures_round_solids() {
        let c = [3.0, -2.0, 5.0];
        let near = |a: f64, b: f64| assert!((a - b).abs() < 1e-10 * b.abs().max(1.0), "{a} {b}");
        let p = props(&crate::gprim::sphere_brep(c, [0.0, 0.6, 0.8], [1.0, 0.0, 0.0], 2.0)).unwrap();
        near(p.volume, 4.0 / 3.0 * PI * 8.0);
        near(p.area, 16.0 * PI);
        (0..3).for_each(|k| near(p.centre()[k], c[k]));
        let p = props(&crate::gprim::cylinder_brep(c, [0.0, 0.6, 0.8], [1.0, 0.0, 0.0], 2.0, 7.0)).unwrap();
        near(p.volume, 28.0 * PI);
        near(p.area, 36.0 * PI);
        near(p.centre()[2], 5.0 + 3.5 * 0.8);
        let p = props(&crate::gprim::torus_brep(Ax::new(c, [0.0, 0.0, 1.0], None), 5.0, 1.5)).unwrap();
        near(p.volume, 2.0 * PI * PI * 5.0 * 2.25);
        near(p.area, 4.0 * PI * PI * 7.5);
        (0..3).for_each(|k| near(p.centre()[k], c[k]));
    }
}
