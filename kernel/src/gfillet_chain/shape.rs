//! What a round looks like across the edge, and how its size goes along a run.
//!
//! A section of a round lies in the plane through the ball's centre and its two contacts. That plane holds
//! the normals of both faces there, so a curve in it that leaves the contacts along the faces is tangent to
//! them, and one whose curvature at the contacts is theirs in that plane has the faces' curvature in
//! every direction there: two surfaces tangent along a line that agree in one direction across it agree
//! in all. The tangents at the contacts meet in the `apex`, equally far from both.
//!
//! - The ball: the circle's arc.
//! - A conic: its middle lies `rho` of the way from the chord to the apex (0.5: a parabola, less: a piece of
//!   an ellipse, more: of a hyperbola).
//! - Smooth: a curve of degree 5. Two poles after the contact fix tangent and curvature there; where on the
//!   tangent they lie is chosen for the least change of curvature (found numerically for angles from 20 to
//!   165 degrees between flat faces, within a few percent of the least everywhere).
//!
//! The contacts are the ball's in all three: the size means the same, and the faces and edges beside the
//! round are the same whichever shape it has.

use super::*;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Style {
    Ball,
    Conic(f64),
    Smooth,
}

/// The poles from contact to contact with their weights, in Bezier form. `w`: the cosine of half the arc's
/// angle; `n`: the faces' outward normals at the contacts; `bend`: their curvatures along the section
/// (positive where the face turns out of the solid).
pub(super) fn poles(style: Style, p: [P3; 2], apex: P3, w: f64, n: [P3; 2], bend: [f64; 2]) -> Vec<[f64; 4]> {
    let hom = crate::gfillet_sweep::hom;
    match style {
        Style::Ball => vec![hom(p[0], 1.0), hom(apex, w), hom(p[1], 1.0)],
        Style::Conic(rho) => {
            let mut w = rho / (1.0 - rho);
            let mut q = vec![hom(p[0], 1.0), hom(apex, w), hom(p[1], 1.0)];
            // In halves until the parameter runs evenly enough: a sharp one would rush through its ends.
            while !(0.3..=1.5).contains(&w) {
                let mid = |a: [f64; 4], b: [f64; 4]| [0, 1, 2, 3].map(|i| 0.5 * (a[i] + b[i]));
                // Each half with weight 1 at both ends again.
                let half = (0.5 * (1.0 + w)).sqrt();
                let even = |p: [f64; 4], w: f64| p.map(|x| x / p[3] * w);
                let mut r = vec![q[0]];
                for k in q.windows(3).step_by(2) {
                    let (a, b) = (mid(k[0], k[1]), mid(k[1], k[2]));
                    r.extend([even(a, half), even(mid(a, b), 1.0), even(b, half), k[2]]);
                }
                (q, w) = (r, half);
            }
            q
        }
        Style::Smooth => {
            let b = 0.8 * w.sqrt();
            let a = 0.53 * b;
            let q = |i: usize| {
                let l = sub(apex, p[i]);
                // The curve's second derivative across the tangent is 20 h, its speed 5 a |l|.
                let h = 1.25 * bend[i] * a * a * dot(l, l);
                [madd(p[i], l, a), madd(madd(p[i], l, b), n[i], h)]
            };
            let ([p1, p2], [p4, p3]) = (q(0), q(1));
            [p[0], p1, p2, p3, p4, p[1]].map(|p| hom(p, 1.0)).to_vec()
        }
    }
}

/// The degree of a section of so many poles, and into how many pieces it is divided.
pub(super) fn layout(n: usize) -> (usize, usize) {
    match n {
        2 | 6 => (n - 1, 1),
        _ => (2, n / 2),
    }
}

pub(super) fn knots(n: usize) -> Knots {
    let (d, k) = layout(n);
    let mut m = vec![d; k + 1];
    (m[0], m[k]) = (d + 1, d + 1);
    Knots::from_mults(d, &(0..=k).map(|i| i as f64 / k as f64).collect::<Vec<_>>(), &m)
}

/// The point of a section at f, 0 to 1.
pub(super) fn point(poles: &[[f64; 4]], f: f64) -> P3 {
    let (d, n) = layout(poles.len());
    let k = ((f * n as f64) as usize).min(n - 1);
    let f = f * n as f64 - k as f64;
    let mut p = poles[k * d..=(k + 1) * d].to_vec();
    while p.len() > 1 {
        p = p.windows(2).map(|w| [0, 1, 2, 3].map(|i| w[0][i] * (1.0 - f) + w[1][i] * f)).collect();
    }
    [0, 1, 2].map(|i| p[0][i] / p[0][3])
}

/// The section from f0 to f1 as a curve that runs forwards.
pub(super) fn curve(poles: &[[f64; 4]], f0: f64, f1: f64) -> (Curve, f64, f64) {
    let mut p = poles.to_vec();
    let back = f0 > f1;
    if back {
        p.reverse();
    }
    let kn = knots(p.len());
    let q: Vec<P3> = p.iter().map(|p| [0, 1, 2].map(|i| p[i] / p[3])).collect();
    let w: Vec<f64> = p.iter().map(|p| p[3]).collect();
    let c = { let (k, m) = kn.distinct(); Nurbs::new(kn.deg, &q, Some(&w), &k, &m) };
    let t = if back { [1.0 - f0, 1.0 - f1] } else { [f0, f1] };
    (Curve::Nurbs(Shared::new(c)), t[0], t[1])
}

/// The size along one segment of a run: a cubic in the length from where its piece of the law starts, which
/// lies `from` before the segment's start.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Law {
    pub(super) c: [f64; 4],
    pub(super) from: f64,
}

impl Law {
    pub(super) fn at(&self, l: f64) -> f64 {
        let z = l + self.from;
        self.c[0] + z * (self.c[1] + z * (self.c[2] + z * self.c[3]))
    }
    pub(super) fn constant(&self) -> bool {
        self.c[1..] == [0.0; 3]
    }
    /// The coefficients in the length from the segment's start.
    pub(super) fn moved(&self) -> [f64; 4] {
        let ([_, b, c, d], z) = (self.c, self.from);
        [self.at(0.0), b + z * (2.0 * c + 3.0 * d * z), c + 3.0 * d * z, d]
    }
}

/// The law through the places (length along the run, size), in order: per piece where it starts and its cubic.
/// Before the first and after the last place the size stays. `round`: the length of a run that closes.
///
/// Smooth: slopes by Fritsch and Butland (the harmonic mean of the pieces' own ones, none where they have
/// different signs): between two places the size never leaves their range. At the ends of an open run it is
/// level, as where it goes on unchanged.
pub(super) fn law(at: &[(f64, f64)], smooth: bool, round: Option<f64>) -> Vec<(f64, [f64; 4])> {
    let n = at.len();
    let mut p = at.to_vec();
    if let Some(l) = round {
        p.insert(0, (at[n - 1].0 - l, at[n - 1].1));
        p.push((at[0].0 + l, at[0].1));
    }
    let m = p.len();
    let rate = |k: usize| (p[k + 1].1 - p[k].1) / (p[k + 1].0 - p[k].0);
    let slope = |k: usize| {
        let (a, b) = match round {
            // The first and the last are the same places as those a turn on.
            Some(_) if k == 0 => (rate((m - 3).min(m - 2)), rate(0)),
            Some(_) if k + 1 == m => (rate(m - 2), rate(1.min(m - 2))),
            None if k == 0 || k + 1 == m => return 0.0,
            _ => (rate(k - 1), rate(k)),
        };
        if a * b <= 0.0 { 0.0 } else { 2.0 * a * b / (a + b) }
    };
    let mut out = Vec::new();
    if round.is_none() {
        out.push((f64::NEG_INFINITY, [p[0].1, 0.0, 0.0, 0.0]));
    }
    for k in 0..m - 1 {
        let (h, r) = (p[k + 1].0 - p[k].0, rate(k));
        let c = if r == 0.0 {
            [p[k].1, 0.0, 0.0, 0.0]
        } else if smooth {
            let (a, b) = (slope(k), slope(k + 1));
            [p[k].1, a, (3.0 * r - 2.0 * a - b) / h, (a + b - 2.0 * r) / (h * h)]
        } else {
            [p[k].1, r, 0.0, 0.0]
        };
        out.push((p[k].0, c));
    }
    if round.is_none() {
        out.push((p[m - 1].0, [p[m - 1].1, 0.0, 0.0, 0.0]));
    }
    out
}

/// The length along a curve from a parameter on, also beyond the part looked at first.
#[derive(Clone, Debug)]
pub(super) struct Length {
    x: Vec<f64>,
    l: Vec<f64>,
    /// Constant speed.
    speed: Option<f64>,
}

impl Length {
    pub(super) fn new(c: &Curve, fwd: bool, own: [f64; 2], speed: &dyn Fn(f64) -> f64) -> Length {
        if let Curve::Line { .. } | Curve::Circle { .. } = c {
            return Length { x: vec![own[0]], l: vec![0.0], speed: Some(speed(own[0])) };
        }
        let mut x: Vec<f64> = (0..=64).map(|k| own[0] + (own[1] - own[0]) * k as f64 / 64.0).collect();
        if let Curve::Nurbs(n) = c {
            // A piece of the integral ends where the curve is less smooth.
            let e = 1e-9 * (own[1] - own[0]);
            x.extend(n.kn.distinct().0.iter().map(|&k| if fwd { k } else { -k }).filter(|k| *k > own[0] + e && *k < own[1] - e));
            x.sort_by(f64::total_cmp);
            x.dedup_by(|a, b| *a - *b < e);
        }
        let mut l = vec![0.0];
        for w in x.windows(2) {
            l.push(l[l.len() - 1] + gauss(speed, w[0], w[1]));
        }
        Length { x, l, speed: None }
    }
    pub(super) fn at(&self, x: f64, speed: &dyn Fn(f64) -> f64) -> f64 {
        if let Some(v) = self.speed {
            return v * (x - self.x[0]);
        }
        let k = self.x.partition_point(|&y| y <= x).clamp(1, self.x.len()) - 1;
        self.l[k] + gauss(speed, self.x[k], x)
    }
}

/// Eight points of Gauss.
fn gauss(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const X: [f64; 4] = [0.183_434_642_495_649_8, 0.525_532_409_916_329, 0.796_666_477_413_626_7, 0.960_289_856_497_536_3];
    const W: [f64; 4] = [0.362_683_783_378_362, 0.313_706_645_877_887_27, 0.222_381_034_453_374_48, 0.101_228_536_290_376_26];
    let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
    h * (0..4).map(|k| W[k] * (f(m - h * X[k]) + f(m + h * X[k]))).sum::<f64>()
}

/// The curvature of a surface at uv in the unit direction t tangent to it, seen from its unit normal n
/// (positive where it bends towards n).
pub(super) fn bend(s: &Surface, uv: P2, t: P3, n: P3, size: f64) -> f64 {
    if let Surface::Plane(_) = s {
        return 0.0;
    }
    let (_, a, b) = s.d1(uv[0], uv[1]);
    let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
    let (x, y) = (dot(t, a), dot(t, b));
    let det = aa * bb - ab * ab;
    let d = [(x * bb - y * ab) / det, (y * aa - x * ab) / det];
    let sign = if dot(s.normal(uv[0], uv[1]), n) < 0.0 { -1.0 } else { 1.0 };
    let normal = |h: f64| {
        let m = s.normal(uv[0] + h * d[0], uv[1] + h * d[1]);
        mul(m, sign / len(m))
    };
    // The normal's change along t; the step is a length.
    let h = 1e-3 * size;
    let e = sub(mul(sub(normal(h), normal(-h)), 8.0), sub(normal(2.0 * h), normal(-2.0 * h)));
    -dot(e, t) / (12.0 * h)
}

/// A curve that runs straight in the parameters of an extrusion or a surface of revolution, along it or
/// across, from its ends; None where it does not.
pub(super) fn straight(c: &Curve, t: [f64; 2], s: &Surface, mid: P2, tol: f64) -> Option<PCurve> {
    let across = if let Surface::Extrusion(..) = s { 0 } else { 1 };
    let [a, b] = t.map(|t| {
        let mut q = near_period(s, s.invert(c.at(t), Some(mid)), mid);
        // The borders of the section exactly.
        for e in [0.0, 1.0] {
            if (q[across] - e).abs() < 1e-6 {
                q[across] = e;
            }
        }
        q
    });
    let d = [0, 1].map(|i| (b[i] - a[i]) / (t[1] - t[0]));
    let pc = PCurve::Line { o: [a[0] - d[0] * t[0], a[1] - d[1] * t[0]], d };
    let on = |k: usize| { let x = t[0] + (t[1] - t[0]) * k as f64 / 8.0; let q = pc.at(x); dist(s.at(q[0], q[1]), c.at(x)) };
    (0..=8).all(|k| on(k) < tol).then_some(pc)
}

/// The point of a conic in the direction f of the angle at the ball's middle m: unlike the poles' own
/// parameter this one runs evenly, without a joint where a sharp conic is divided.
pub(super) fn seen(rho: f64, m: P3, p: [P3; 2], f: f64) -> P3 {
    let [u, v] = p.map(|p| sub(p, m));
    let full = len(cross(u, v)).atan2(dot(u, v));
    let k = rho / (1.0 - rho) / (2.0 * (0.5 * full).cos().powi(2));
    let (a, b) = (((1.0 - f) * full).sin(), (f * full).sin());
    // Along u and v the conic's point is (c^2 + 2 k c s, s^2 + 2 k c s): their ratio is a : b.
    let h = k * (a - b);
    let q = (h * h + a * b).sqrt();
    let (c, s) = if h < 0.0 { (a, q - h) } else { (q + h, b) };
    let x = 2.0 * k * c * s;
    let g = 1.0 / (c * c + s * s + 2.0 * rho / (1.0 - rho) * c * s);
    madd(madd(m, u, (c * c + x) * g), v, (s * s + x) * g)
}
