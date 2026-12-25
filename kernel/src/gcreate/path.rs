//! Curves in space as chains of pieces, by the length along them: the path of a sweep, the guides
//! and the centre line of a loft. The frame carried along turns no more than the direction makes
//! it: over a line it stays, over a plane curve it turns about the plane's normal with the
//! direction, over a cubic its equation is integrated.

use super::face::pieces;
use super::seg::*;
use super::track::taylor;
use crate::gbrep::GBrep;
use crate::geom::*;
use std::f64::consts::TAU;

/// A segment of a path in space.
#[derive(Clone, Debug)]
pub enum Seg3 {
    Line { a: P3, b: P3 },
    /// Through three points.
    Arc { a: P3, m: P3, b: P3 },
    Circle { c: P3, n: P3, r: f64 },
    /// c + a cos t + b sin t from the angle `from` through `turn`.
    Ellipse { c: P3, a: P3, b: P3, from: f64, turn: f64 },
    /// Cubic Bezier pieces: 3n + 1 poles.
    Spline { poles: Vec<P3> },
}

/// An edge of a solid as path segments, in the edge's own direction.
pub fn edge_path(g: &GBrep, e: usize) -> R<Vec<Seg3>> {
    let ed = g.edges.get(e).ok_or("no such edge")?;
    let c = ed.curve.as_ref().ok_or("an edge without a curve")?;
    if let Some((c, a, b)) = conic_parts(c) {
        return Ok(vec![Seg3::Ellipse { c, a, b, from: ed.t0, turn: ed.t1 - ed.t0 }]);
    }
    let mut p = Vec::new();
    pieces(c, ed.t0, ed.t1, &mut p)?;
    Ok(p.iter()
        .map(|p| match poles(&p.c) {
            Some(q) => Seg3::Spline { poles: q },
            None => Seg3::Line { a: p.a(), b: p.b() },
        })
        .collect())
}

/// Lengths and frames at even places of a piece.
const NODES: usize = 64;
/// Steps of the frame's equation between two nodes.
const FINE: usize = 16;

struct Leg {
    p: Piece,
    /// Length up to each node.
    s: Vec<f64>,
    /// The frame's first direction at each node.
    x: Vec<P3>,
}

/// A place on a run.
pub(crate) struct Place {
    pub g: P3,
    /// Unit direction; the frame's other two; the derivative of the direction by the length.
    pub t: P3,
    pub x: P3,
    pub y: P3,
    pub k: P3,
}

/// Stretches of a run that one face can follow.
pub(crate) struct Stretch {
    pub s0: f64,
    pub s1: f64,
    /// First piece, and how many.
    pub at: usize,
    pub n: usize,
}

pub(crate) struct Run {
    legs: Vec<Leg>,
    /// Length up to each piece's start, and the whole.
    s: Vec<f64>,
    /// The end meets the start.
    pub ring: bool,
}

/// First and second derivative.
fn d12(c: &Curve, t: f64) -> (P3, P3) {
    if let Curve::Nurbs(n) = c {
        if n.pw.len() == 4 && n.kn.deg == 3 && !n.rational {
            let p = |i: usize| [n.pw[i][0], n.pw[i][1], n.pw[i][2]];
            let d = [0, 1, 2].map(|i| sub(p(i + 1), p(i)));
            let e = [sub(d[1], d[0]), sub(d[2], d[1])];
            let s = 1.0 - t;
            let v = add(add(mul(d[0], s * s), mul(d[1], 2.0 * s * t)), mul(d[2], t * t));
            return (mul(v, 3.0), mul(add(mul(e[0], s), mul(e[1], t)), 6.0));
        }
    }
    let q = taylor(c, t);
    (q[1], mul(q[2], 2.0))
}

/// The derivative of the unit direction by the parameter, and the direction.
fn turn_of(c: &Curve, t: f64) -> (P3, P3) {
    let (d, e) = d12(c, t);
    let l = len(d);
    let u = mul(d, 1.0 / l);
    (mul(sub(e, mul(u, dot(e, u))), 1.0 / l), u)
}

fn across(x: P3, t: P3) -> P3 { unit(sub(x, mul(t, dot(x, t)))) }

/// The rotation that brings the direction a to b the short way.
pub(crate) fn tilt(a: P3, b: P3) -> impl Fn(P3) -> P3 {
    let x = cross(a, b);
    let (s, c) = (len(x), dot(a, b));
    let axis = if s > 1e-12 { mul(x, 1.0 / s) } else { a };
    let ang = if s > 1e-12 { s.atan2(c) } else { 0.0 };
    move |p| rotv(p, axis, ang)
}

/// The frame's direction x at a, carried to b: x' = -(x . t') t.
fn carried(c: &Curve, a: f64, b: f64, x: P3, steps: usize) -> P3 {
    if let Some((_, u, v)) = conic_parts(c) {
        let n = unit(cross(u, v));
        let (p, q) = (c.d1(a).1, c.d1(b).1);
        return rotv(x, n, dot(cross(p, q), n).atan2(dot(p, q)));
    }
    if matches!(c, Curve::Line { .. }) {
        return x;
    }
    let h = (b - a) / steps as f64;
    let f = |t: f64, x: P3| { let (k, u) = turn_of(c, t); mul(u, -dot(x, k)) };
    let mut x = x;
    for i in 0..steps {
        let t = a + h * i as f64;
        let k1 = f(t, x);
        let k2 = f(t + 0.5 * h, madd(x, k1, 0.5 * h));
        let k3 = f(t + 0.5 * h, madd(x, k2, 0.5 * h));
        let k4 = f(t + h, madd(x, k3, h));
        x = madd(x, add(add(k1, k4), mul(add(k2, k3), 2.0)), h / 6.0);
        x = across(x, turn_of(c, t + h).1);
    }
    x
}

fn way(c: &Curve, a: f64, b: f64) -> f64 { GAUSS.iter().map(|(x, w)| w * (b - a) * len(c.d1(a + (b - a) * x).1)).sum() }

/// The pieces of a chain of segments, joined end to end.
fn chained(segs: &[Seg3]) -> R<Vec<Piece>> {
    let mut out: Vec<Piece> = Vec::new();
    let all = |p: &[P3]| p.iter().flatten().all(|x| x.is_finite());
    for s in segs {
        match s {
            Seg3::Line { a, b } => {
                if !all(&[*a, *b]) { return Err("a path with a point that is no number".into()) }
                if dist(*a, *b) > TOL { out.push(Piece::line(*a, *b)) }
            }
            Seg3::Arc { a, m, b } => {
                if !all(&[*a, *m, *b]) { return Err("a path with a point that is no number".into()) }
                let (u, v) = (sub(*m, *a), sub(*b, *a));
                let n = cross(u, v);
                // Flat as a line.
                if !(2.0 * len(n) > 0.2 * TOL * len(v)) {
                    if dist(*a, *b) > TOL { out.push(Piece::line(*a, *b)) }
                    continue;
                }
                let o = madd(*a, add(mul(cross(n, u), dot(v, v)), mul(cross(v, n), dot(u, u))), 0.5 / dot(n, n));
                let x = unit(sub(*a, o));
                let z = unit(n);
                let ax = Ax { o, z, x, y: cross(z, x) };
                let q = ax.local(*b);
                let t1 = q[1].atan2(q[0]).rem_euclid(TAU);
                out.push(Piece { c: Curve::Circle { ax, r: dist(*a, o) }, t0: 0.0, t1: if t1 > 0.0 { t1 } else { TAU } });
            }
            Seg3::Circle { c, n, r } => {
                if !(*r > TOL && len(*n) > 0.0 && all(&[*c, *n])) { return Err("a circle without a radius or a plane".into()) }
                out.push(Piece { c: Curve::Circle { ax: Ax::new(*c, *n, None), r: *r }, t0: 0.0, t1: TAU });
            }
            Seg3::Ellipse { c, a, b, from, turn } => {
                if !(turn.abs() > 1e-12 && turn.abs() <= TAU + 1e-12 && all(&[*c, *a, *b]) && from.is_finite()) {
                    return Err("an ellipse arc of no length or more than a turn".into());
                }
                let (cv, s) = conic(*c, *a, *b)?;
                let (t0, t1) = if *turn > 0.0 { (from - s, from + turn - s) } else { (from + turn - s, from - s) };
                let p = Piece { c: cv, t0, t1 }.normal();
                out.push(if *turn > 0.0 { p } else { p.rev() });
            }
            Seg3::Spline { poles } => {
                if poles.len() < 4 || poles.len() % 3 != 1 || !all(poles) {
                    return Err("a spline needs 3n + 1 poles".into());
                }
                for q in poles.windows(4).step_by(3) {
                    if q.iter().all(|p| dist(*p, q[0]) <= TOL) { continue }
                    let chord = sub(q[3], q[0]);
                    let l = len(chord);
                    let along: Vec<f64> = q.iter().map(|p| dot(sub(*p, q[0]), chord) / l).collect();
                    let off = q.iter().map(|p| len(cross(sub(*p, q[0]), chord)) / l).fold(0.0, f64::max);
                    if l > TOL && off < 0.01 * TOL && along.windows(2).all(|w| w[1] >= w[0]) {
                        out.push(Piece::line(q[0], q[3]));
                    } else {
                        out.push(Piece { c: cubic(super::started([q[0], q[1], q[2], q[3]])), t0: 0.0, t1: 1.0 });
                    }
                }
            }
        }
    }
    if out.is_empty() {
        return Err("a path without a length".into());
    }
    let near = |a: P3, b: P3| dist(a, b) <= 10.0 * TOL;
    for k in 1..out.len() {
        let (p, q) = (out[k - 1].b(), out[k - 1].a());
        let (a, b) = (out[k].a(), out[k].b());
        if near(p, a) {
            continue;
        }
        if near(p, b) {
            out[k] = out[k].rev();
        } else if k == 1 && (near(q, a) || near(q, b)) {
            out[0] = out[0].rev();
            if !near(q, a) {
                out[1] = out[1].rev();
            }
        } else {
            return Err("the path's segments do not join".into());
        }
    }
    Ok(out)
}

impl Run {
    pub fn new(segs: &[Seg3]) -> R<Run> { Run::of(chained(segs)?) }

    fn of(p: Vec<Piece>) -> R<Run> {
        let ring = dist(p[0].a(), p[p.len() - 1].b()) <= 10.0 * TOL;
        let mut x = Ax::new([0.0; 3], p[0].tangents().0, None).x;
        let (mut legs, mut s): (Vec<Leg>, Vec<f64>) = (Vec::new(), vec![0.0]);
        for p in p {
            let t = |k: usize| if k == NODES { p.t1 } else { p.t0 + (p.t1 - p.t0) * k as f64 / NODES as f64 };
            let speeds: Vec<f64> = (0..=NODES).map(|k| len(p.c.d1(t(k)).1)).collect();
            let most = speeds.iter().copied().fold(0.0, f64::max);
            if speeds.iter().any(|v| !(*v > 1e-6 * most)) {
                return Err("the path stops and turns in a point".into());
            }
            if let Some(l) = legs.last() {
                let (a, b): (P3, P3) = (l.p.tangents().1, p.tangents().0);
                if dot(a, b) < -1.0 + 1e-6 {
                    return Err("the path turns back on itself".into());
                }
                x = across(tilt(a, b)(x), b);
            }
            let (mut ls, mut xs) = (vec![0.0], vec![x]);
            for k in 0..NODES {
                ls.push(ls[k] + way(&p.c, t(k), t(k + 1)));
                xs.push(carried(&p.c, t(k), t(k + 1), xs[k], FINE));
            }
            if p.is_line() {
                ls[NODES] = p.t1 - p.t0;
            }
            x = xs[NODES];
            s.push(s[s.len() - 1] + ls[NODES]);
            legs.push(Leg { p, s: ls, x: xs });
        }
        Ok(Run { legs, s, ring })
    }

    pub fn length(&self) -> f64 { self.s[self.legs.len()] }
    pub fn count(&self) -> usize { self.legs.len() }
    pub fn piece(&self, k: usize) -> &Piece { &self.legs[k].p }
    pub fn start(&self, k: usize) -> f64 { self.s[k] }

    /// The piece at a length (at a joint the later one, unless `early`).
    pub fn leg(&self, s: f64, early: bool) -> usize {
        let n = self.legs.len();
        let k = if early { (1..n).position(|k| s <= self.s[k]) } else { (1..n).position(|k| s < self.s[k]) };
        k.unwrap_or(n - 1)
    }

    /// The parameter on piece k at the length s of the run.
    pub fn param(&self, k: usize, s: f64) -> f64 {
        let l = &self.legs[k];
        let (p, w) = (&l.p, s - self.s[k]);
        let all = l.s[NODES];
        if !matches!(p.c, Curve::Nurbs(_) | Curve::Ellipse { .. }) || w <= 0.0 || w >= all {
            return p.t0 + (p.t1 - p.t0) * (w / all).clamp(0.0, 1.0);
        }
        let i = l.s.partition_point(|x| *x <= w).clamp(1, NODES) - 1;
        let h = (p.t1 - p.t0) / NODES as f64;
        let a = p.t0 + h * i as f64;
        let mut t = a + h * (w - l.s[i]) / (l.s[i + 1] - l.s[i]);
        for _ in 0..6 {
            let step = (l.s[i] + way(&p.c, a, t) - w) / len(p.c.d1(t).1);
            t -= step;
            if step.abs() < 1e-15 * (p.t1 - p.t0) { break }
        }
        t
    }
    /// The length of the run at the parameter t of piece k.
    pub fn at_param(&self, k: usize, t: f64) -> f64 {
        let l = &self.legs[k];
        let p = &l.p;
        let i = (((t - p.t0) / (p.t1 - p.t0) * NODES as f64) as usize).min(NODES - 1);
        let a = p.t0 + (p.t1 - p.t0) * i as f64 / NODES as f64;
        self.s[k] + l.s[i] + way(&p.c, a, t)
    }

    /// Point and unit direction at a length.
    pub fn along(&self, s: f64) -> (P3, P3) {
        let k = self.leg(s, false);
        let (p, d) = self.legs[k].p.c.d1(self.param(k, s));
        (p, unit(d))
    }

    pub fn point(&self, s: f64) -> P3 { let k = self.leg(s, false); self.legs[k].p.c.at(self.param(k, s)) }

    /// The place at a length, on piece k.
    pub fn place(&self, k: usize, s: f64) -> Place {
        let l = &self.legs[k];
        let p = &l.p;
        let t = self.param(k, s);
        let f = (t - p.t0) / (p.t1 - p.t0) * NODES as f64;
        let i = (f.round() as usize).min(NODES);
        let a = if i == NODES { p.t1 } else { p.t0 + (p.t1 - p.t0) * i as f64 / NODES as f64 };
        let x = carried(&p.c, a, t, l.x[i], ((f - i as f64).abs() * FINE as f64).ceil().max(1.0) as usize);
        let (k1, u) = turn_of(&p.c, t);
        let x = across(x, u);
        Place { g: p.c.at(t), t: u, x, y: cross(u, x), k: mul(k1, 1.0 / len(p.c.d1(t).1)) }
    }

    /// The angle at the joint behind piece k.
    pub fn bend(&self, k: usize) -> f64 {
        let (a, b) = (self.legs[k].p.tangents().1, self.legs[(k + 1) % self.legs.len()].p.tangents().0);
        len(cross(a, b)).atan2(dot(a, b))
    }

    /// The pieces grouped: splines that go on in one direction and curvature (seen from `reach`
    /// away) make one stretch, lines and arcs one each.
    pub fn stretches(&self, reach: f64) -> Vec<Stretch> {
        let mut out: Vec<Stretch> = Vec::new();
        for k in 0..self.legs.len() {
            let free = |k: usize| matches!(self.legs[k].p.c, Curve::Nurbs(_));
            if k > 0 && free(k) && free(k - 1) && self.bend(k - 1) < 1e-9 {
                let (a, b) = (self.place(k - 1, self.s[k]).k, self.place(k, self.s[k]).k);
                let l = (self.s[k + 1] - self.s[k]).max(self.s[k] - self.s[k - 1]);
                if dist(a, b) * reach * l < 2e-8 {
                    let o = out.last_mut().unwrap();
                    (o.s1, o.n) = (self.s[k + 1], o.n + 1);
                    continue;
                }
            }
            out.push(Stretch { s0: self.s[k], s1: self.s[k + 1], at: k, n: 1 });
        }
        out
    }

    /// Lengths where the run crosses the plane through o with unit normal n or touches it, its
    /// ends included.
    pub fn crossings(&self, o: P3, n: P3) -> Vec<f64> {
        let mut out: Vec<f64> = Vec::new();
        for (k, l) in self.legs.iter().enumerate() {
            let p = &l.p;
            let f = |t: f64| dot(sub(p.c.at(t), o), n);
            const M: usize = 256;
            let t = |i: usize| if i == M { p.t1 } else { p.t0 + (p.t1 - p.t0) * i as f64 / M as f64 };
            let v: Vec<f64> = (0..=M).map(|i| f(t(i))).collect();
            for i in 0..=M {
                if v[i].abs() <= 10.0 * TOL && (i == 0 || v[i - 1].abs() >= v[i].abs()) && (i == M || v[i + 1].abs() >= v[i].abs()) {
                    out.push(self.at_param(k, t(i)));
                }
                if i < M && (v[i] > 0.0) != (v[i + 1] > 0.0) {
                    let (mut a, mut b) = (t(i), t(i + 1));
                    for _ in 0..60 {
                        let m = 0.5 * (a + b);
                        if (f(m) > 0.0) == (v[i] > 0.0) { a = m } else { b = m }
                    }
                    out.push(self.at_param(k, 0.5 * (a + b)));
                }
                // A place where it only touches the plane between two samples.
                if i > 0 && i < M && v[i].abs() < v[i - 1].abs() && v[i].abs() < v[i + 1].abs() && (v[i - 1] > 0.0) == (v[i + 1] > 0.0) && (v[i] > 0.0) == (v[i - 1] > 0.0) {
                    let (mut a, mut b) = (t(i - 1), t(i + 1));
                    for _ in 0..80 {
                        let (x, y) = (a + 0.382 * (b - a), a + 0.618 * (b - a));
                        if f(x).abs() < f(y).abs() { b = y } else { a = x }
                    }
                    if f(0.5 * (a + b)).abs() <= 10.0 * TOL {
                        out.push(self.at_param(k, 0.5 * (a + b)));
                    }
                }
            }
        }
        out.sort_by(f64::total_cmp);
        out.dedup_by(|a, b| (*a - *b).abs() < 1e-6 * (1.0 + self.length()));
        out
    }

    /// The length at which the run comes closest to the point p.
    pub fn nearest(&self, p: P3) -> f64 {
        let mut best = (f64::INFINITY, 0.0);
        for (k, l) in self.legs.iter().enumerate() {
            let c = &l.p;
            let t = |i: usize| c.t0 + (c.t1 - c.t0) * i as f64 / 256.0;
            let i = (0..=256).min_by(|a, b| dist(c.c.at(t(*a)), p).total_cmp(&dist(c.c.at(t(*b)), p))).unwrap();
            let q = c.c.project(p, Some(t(i))).clamp(c.t0, c.t1);
            let q = if dist(c.c.at(q), p) <= dist(c.c.at(t(i)), p) { q } else { t(i) };
            let d = dist(c.c.at(q), p);
            if d < best.0 - 1e-12 {
                best = (d, self.at_param(k, q));
            }
        }
        best.1
    }

    pub fn reversed(&self) -> R<Run> { Run::of(self.legs.iter().rev().map(|l| l.p.rev()).collect()) }
}
