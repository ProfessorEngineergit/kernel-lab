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
