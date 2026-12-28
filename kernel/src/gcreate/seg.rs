//! Pieces of outlines: a curve over a parameter range, run in the direction of rising parameter.
//! Motions, reversal, extreme values, contact tests and moments of pieces lying in one plane.

use crate::geom::*;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

pub(crate) type R<T> = Result<T, String>;

/// Corners closer than this are one (the default tolerance of a B-rep's vertices).
pub(crate) const TOL: f64 = 1e-7;

/// 8-point Gauss-Legendre nodes and weights on [0, 1].
pub(crate) const GAUSS: [(f64, f64); 8] = [
    (0.019_855_071_751_231_9, 0.050_614_268_145_188_1),
    (0.101_666_761_293_186_6, 0.111_190_517_226_687_2),
    (0.237_233_795_041_835_5, 0.156_853_322_938_943_6),
    (0.408_282_678_752_175_1, 0.181_341_891_689_181),
    (0.591_717_321_247_824_9, 0.181_341_891_689_181),
    (0.762_766_204_958_164_5, 0.156_853_322_938_943_6),
    (0.898_333_238_706_813_4, 0.111_190_517_226_687_2),
    (0.980_144_928_248_768_1, 0.050_614_268_145_188_1),
];

#[derive(Clone, Debug)]
pub(crate) struct Piece {
    pub c: Curve,
    pub t0: f64,
    pub t1: f64,
}

/// A cubic given by its four poles, over [0, 1].
pub(crate) fn cubic(p: [P3; 4]) -> Curve {
    Curve::Nurbs(Shared::new(Nurbs::new(3, &p, None, &[0.0, 1.0], &[4, 4])))
}

/// c + a cos t + b sin t as a circle or ellipse in its own axes, and the shift s with own
/// parameter = t - s.
pub(crate) fn conic(c: P3, a: P3, b: P3) -> R<(Curve, f64)> {
    let (aa, bb, ab) = (dot(a, a), dot(b, b), dot(a, b));
    let big = aa.max(bb);
    if ab.abs() <= 1e-14 * big && (aa - bb).abs() <= 1e-13 * big {
        let z = cross(a, b);
        let ax = Ax { o: c, z: unit(z), x: unit(a), y: cross(unit(z), unit(a)) };
        return Ok((Curve::Circle { ax, r: aa.sqrt() }, 0.0));
    }
    let mut s = if ab.abs() <= 1e-15 * big { 0.0 } else { 0.5 * (2.0 * ab).atan2(aa - bb) };
    let ends = |s: f64| (add(mul(a, s.cos()), mul(b, s.sin())), add(mul(a, -s.sin()), mul(b, s.cos())));
    let (mut p, mut q) = ends(s);
    if len(p) < len(q) {
        s += FRAC_PI_2;
        (p, q) = ends(s);
    }
    if !(len(q) > 1e-9 * len(p)) {
        return Err("a circle seen edge on".into());
    }
    let z = unit(cross(p, q));
    let ax = Ax { o: c, z, x: unit(p), y: cross(z, unit(p)) };
    if (len(p) - len(q)).abs() <= 1e-13 * len(p) {
        return Ok((Curve::Circle { ax, r: len(p) }, s));
    }
    Ok((Curve::Ellipse { ax, a: len(p), b: len(q) }, s))
}

/// Centre and the two radius vectors of a circle or ellipse: c + a cos t + b sin t.
pub(crate) fn conic_parts(c: &Curve) -> Option<(P3, P3, P3)> {
    match c {
        Curve::Circle { ax, r } => Some((ax.o, mul(ax.x, *r), mul(ax.y, *r))),
        Curve::Ellipse { ax, a, b } => Some((ax.o, mul(ax.x, *a), mul(ax.y, *b))),
        _ => None,
    }
}

/// The poles of a polynomial piece (one span).
pub(crate) fn poles(c: &Curve) -> Option<Vec<P3>> {
    match c {
        Curve::Nurbs(n) if !n.rational && n.pw.len() == n.kn.deg + 1 => Some((0..n.pw.len()).map(|i| n.pole(i).0).collect()),
        _ => None,
    }
}

impl Piece {
    pub fn line(a: P3, b: P3) -> Piece {
        Piece { c: Curve::Line { p: a, d: unit(sub(b, a)) }, t0: 0.0, t1: dist(a, b) }
    }
    pub fn a(&self) -> P3 { self.c.at(self.t0) }
    pub fn b(&self) -> P3 { self.c.at(self.t1) }
    pub fn mid(&self) -> P3 { self.c.at(0.5 * (self.t0 + self.t1)) }
    pub fn is_line(&self) -> bool { matches!(self.c, Curve::Line { .. }) }
    /// A whole circle or ellipse: its start may be put anywhere.
    pub fn whole(&self) -> bool { self.c.period().is_some_and(|p| (self.t1 - self.t0 - p).abs() < 1e-12) }
    /// Unit tangents at the two ends, along the run.
    pub fn tangents(&self) -> (P3, P3) { (unit(self.c.d1(self.t0).1), unit(self.c.d1(self.t1).1)) }
    pub fn rev(&self) -> Piece {
        let turned = |ax: &Ax| Ax { o: ax.o, z: mul(ax.z, -1.0), x: ax.x, y: mul(ax.y, -1.0) };
        match &self.c {
            Curve::Line { .. } => Piece::line(self.b(), self.a()),
            Curve::Circle { ax, r } => Piece { c: Curve::Circle { ax: turned(ax), r: *r }, t0: -self.t1, t1: -self.t0 }.normal(),
            Curve::Ellipse { ax, a, b } => Piece { c: Curve::Ellipse { ax: turned(ax), a: *a, b: *b }, t0: -self.t1, t1: -self.t0 }.normal(),
            Curve::Nurbs(n) => {
                let (lo, hi) = n.kn.domain();
                let mut m = (**n).clone();
                m.spans = SpanCache::default();
                m.pw.reverse();
                m.kn.k = n.kn.k.iter().rev().map(|k| lo + hi - k).collect();
                Piece { c: Curve::Nurbs(Shared::new(m)), t0: lo + hi - self.t1, t1: lo + hi - self.t0 }
            }
        }
    }
    /// The range of a circle or ellipse brought to start in [0, 2 pi).
    pub fn normal(mut self) -> Piece {
        if self.c.period().is_some() && conic_parts(&self.c).is_some() {
            let mut k = (self.t0 / TAU).floor();
            if self.t0 - (k + 1.0) * TAU > -1e-12 {
                k += 1.0;
            }
            self.t0 -= k * TAU;
            self.t1 -= k * TAU;
        }
        self
    }
    pub fn moved(&self, m: &Motion) -> Piece { Piece { c: self.c.moved(m), t0: self.t0, t1: self.t1 } }
    pub fn part(&self, a: f64, b: f64) -> Piece {
        match &self.c {
            // A line's parameter is the length from its own start.
            Curve::Line { .. } => Piece::line(self.c.at(a), self.c.at(b)),
            _ => Piece { c: self.c.clone(), t0: a, t1: b },
        }
    }
    /// A whole circle or ellipse started at the parameter t.
    pub fn restarted(&self, t: f64) -> Piece {
        if let Curve::Circle { ax, r } = &self.c {
            let x = unit(sub(self.c.at(t), ax.o));
            let ax = Ax { o: ax.o, z: ax.z, x, y: cross(ax.z, x) };
            return Piece { c: Curve::Circle { ax, r: *r }, t0: 0.0, t1: TAU };
        }
        Piece { c: self.c.clone(), t0: t, t1: t + TAU }.normal()
    }
    /// A bound on the length of the second derivative.
    fn bend(&self) -> f64 {
        match &self.c {
            Curve::Line { .. } => 0.0,
            Curve::Circle { r, .. } => *r,
            Curve::Ellipse { a, .. } => *a,
            Curve::Nurbs(_) => {
                let Some(p) = poles(&self.c) else { return f64::INFINITY };
                let n = (p.len() - 1) as f64;
                let h = match &self.c { Curve::Nurbs(n) => { let d = n.kn.domain(); d.1 - d.0 } _ => 1.0 };
                p.windows(3).map(|w| len(add(sub(w[0], mul(w[1], 2.0)), w[2]))).fold(0.0, f64::max) * n * (n - 1.0) / (h * h)
            }
        }
    }
    /// The range of dot(d, point) over the piece, with the parameters of its extremes.
    pub fn extent(&self, d: P3) -> [(f64, f64); 2] {
        let mut ts = vec![self.t0, self.t1];
        if let Some((_, a, b)) = conic_parts(&self.c) {
            let s = dot(b, d).atan2(dot(a, d));
            for k in -2..=4 {
                ts.push(s + k as f64 * PI);
            }
        } else if let Some(p) = poles(&self.c) {
            if p.len() == 4 {
                let h: Vec<f64> = p.iter().map(|q| dot(sub(*q, p[0]), d)).collect();
                let e = [h[1] - h[0], h[2] - h[1], h[3] - h[2]];
                let (qa, qb, qc) = (e[0] - 2.0 * e[1] + e[2], 2.0 * (e[1] - e[0]), e[0]);
                let disc = qb * qb - 4.0 * qa * qc;
                if disc >= 0.0 {
                    let q = -0.5 * (qb + disc.sqrt().copysign(qb));
                    ts.extend([q / qa, qc / q]);
                }
            }
        }
        let mut out = [(f64::INFINITY, 0.0), (f64::NEG_INFINITY, 0.0)];
        for t in ts.into_iter().filter(|&t| t >= self.t0 && t <= self.t1) {
            let h = dot(self.c.at(t), d);
            if h < out[0].0 {
                out[0] = (h, t);
            }
            if h > out[1].0 {
                out[1] = (h, t);
            }
        }
        out
    }
    /// Quadrature over the piece: f(point, derivative) dt.
    pub fn integral(&self, f: &dyn Fn(P3, P3) -> f64) -> f64 {
        let n = if conic_parts(&self.c).is_some() { ((self.t1 - self.t0) / (PI / 8.0)).ceil().max(1.0) as usize } else { 1 };
        let h = (self.t1 - self.t0) / n as f64;
        let mut ts: Vec<f64> = (0..=n).map(|k| self.t0 + h * k as f64).collect();
        // A spline of several spans, span by span.
        if let Curve::Nurbs(n) = &self.c {
            ts.splice(1..1, n.kn.distinct().0.into_iter().filter(|&t| t > self.t0 && t < self.t1));
        }
        let mut s = 0.0;
        for r in ts.windows(2) {
            let h = r[1] - r[0];
            for (x, w) in GAUSS {
                let (p, d) = self.c.d1(r[0] + h * x);
                s += w * h * f(p, d);
            }
        }
        s
    }
    pub fn length(&self) -> f64 {
        if self.is_line() {
            return self.t1 - self.t0;
        }
        // The speed of a cubic is not a polynomial: more pieces.
        let n = 8;
        (0..n)
            .map(|k| {
                let h = (self.t1 - self.t0) / n as f64;
                self.part_raw(self.t0 + h * k as f64, self.t0 + h * (k + 1) as f64).integral(&|_, d| len(d))
            })
            .sum()
    }
    fn part_raw(&self, a: f64, b: f64) -> Piece { Piece { c: self.c.clone(), t0: a, t1: b } }
}

/// Distance of two straight segments.
fn seg_dist(a: P3, b: P3, c: P3, d: P3) -> f64 {
    let (u, v, w) = (sub(b, a), sub(d, c), sub(a, c));
    let (uu, uv, vv, uw, vw) = (dot(u, u), dot(u, v), dot(v, v), dot(u, w), dot(v, w));
    let det = uu * vv - uv * uv;
    let point = |p: P3, q: P3, e: P3| {
        let ee = dot(e, e);
        let t = if ee > 0.0 { (dot(sub(p, q), e) / ee).clamp(0.0, 1.0) } else { 0.0 };
        dist(p, madd(q, e, t))
    };
    let mut m = point(a, c, v).min(point(b, c, v)).min(point(c, a, u)).min(point(d, a, u));
    if det > 1e-20 * uu * vv {
        let (s, t) = ((uv * vw - vv * uw) / det, (uu * vw - uv * uw) / det);
        if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t) {
            m = m.min(dist(madd(a, u, s), madd(c, v, t)));
        }
    }
    m
}

struct Span<'a> {
    p: &'a Piece,
    bend: f64,
    a: f64,
    b: f64,
}

/// How two pieces are joined: an end of the first (true: its end) at an end of the second.
type Joint = Option<(bool, bool)>;

/// Whether two spans that leave a shared corner in one direction v, turning less than 0.1 in all,
/// part at once and for good, as an arc and its tangent do: their gap grows with the square of
/// the way from the corner. The rest of the longer span only runs on ahead.
fn cusp(x: &Span, x_end: bool, y: &Span, y_end: bool, v: P3, tol: f64) -> bool {
    let from = |s: &Span, end: bool| if end { (s.b, s.a) } else { (s.a, s.b) };
    let ((x0, x1), (y0, y1)) = (from(x, x_end), from(y, y_end));
    let o = x.p.c.at(x0);
    let along = |p: P3| dot(sub(p, o), v);
    // The point of a span as far along v as wanted.
    let at = |s: &Span, a: f64, b: f64, want: f64| {
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..50 {
            let m = 0.5 * (lo + hi);
            if along(s.p.c.at(a + (b - a) * m)) < want { lo = m } else { hi = m }
        }
        s.p.c.at(a + (b - a) * 0.5 * (lo + hi))
    };
    let far = along(x.p.c.at(x1)).min(along(y.p.c.at(y1)));
    if !(far > 0.0) {
        return false;
    }
    let gap = |k: usize| {
        let t = far * k as f64 / 8.0;
        mul(sub(at(x, x0, x1, t), at(y, y0, y1, t)), 1.0 / (t * t))
    };
    let last = gap(8);
    len(last) * far * far > 100.0 * tol
        && (1..8).all(|k| {
            let g = gap(k);
            let r = dot(g, last) / dot(last, last);
            (0.5..2.0).contains(&r) && len(sub(g, mul(last, r))) < 0.5 * len(last)
        })
}

/// Whether two pieces come within `tol` of each other, apart from a corner they share.
fn touch(x: &Span, y: &Span, joint: Joint, tol: f64, budget: &mut usize) -> R<bool> {
    let ends = |s: &Span| (s.p.c.at(s.a), s.p.c.at(s.b));
    // A curve may set off across its way for a hair's breadth, as the foot of an involute does by
    // rounding. How far each runs from the corner before it is 10 `tol` away: up to there it is the
    // corner. A curve that comes back later is not.
    let start = |s: &Span, at_end: bool| {
        let (t, way) = if at_end { (s.b, -1.0) } else { (s.a, 1.0) };
        let (o, mut h) = (s.p.c.at(t), s.b - s.a);
        for _ in 0..60 {
            if dist(s.p.c.at(t + way * h), o) + h * h * s.bend / 8.0 < 10.0 * tol {
                break;
            }
            h *= 0.5;
        }
        if at_end { (s.b - h, s.b) } else { (s.a, s.a + h) }
    };
    let starts = joint.map(|(ax, ay)| (start(x, ax), start(y, ay)));
    let mut stack = vec![(x.a, x.b, y.a, y.b, joint)];
    while let Some((a, b, c, d, j)) = stack.pop() {
        if *budget == 0 {
            return Err("the outline comes too close to itself".into());
        }
        *budget -= 1;
        let (sx, sy) = (Span { a, b, ..*x }, Span { a: c, b: d, ..*y });
        let ((p, q), (r, s)) = (ends(&sx), ends(&sy));
        let (hx, hy) = (b - a, d - c);
        // A curve strays from its chord by at most h² |c''| / 8.
        let (ex, ey) = (hx * hx * x.bend / 8.0, hy * hy * y.bend / 8.0);
        let in_corner = |(lo, hi): (f64, f64), a: f64, b: f64| a >= lo && b <= hi;
        let (cx, cy) = starts.map_or((false, false), |(u, v)| (in_corner(u, a, b), in_corner(v, c, d)));
        if cx && cy {
            continue;
        }
        if j.is_some() && (cx || cy) {
            // Only one of them is all corner; the other is split until it is too.
        } else if let Some((ax, ay)) = j {
            // Both lie in cones about their directions at the shared corner, as wide as they turn.
            let away = |s: &Span, at_end: bool, h: f64| {
                let v = s.p.c.d1(if at_end { s.b } else { s.a }).1;
                let slow = len(v) - h * s.bend;
                (mul(unit(v), if at_end { -1.0 } else { 1.0 }), if slow > 0.0 { h * s.bend / slow } else { f64::INFINITY })
            };
            // The derivative of a cubic runs in the cone of its three Bézier vectors, so the
            // curve leaves the corner inside it, however slowly it sets off.
            let cone = |s: &Span, at_end: bool| -> Option<(P3, f64)> {
                if poles(&s.p.c)?.len() > 4 {
                    return None;
                }
                let d = |t: f64| s.p.c.d1(t).1;
                let (d0, dm, d2) = (d(s.a), d(0.5 * (s.a + s.b)), d(s.b));
                let d1 = sub(mul(dm, 2.0), mul(add(d0, d2), 0.5));
                let v = add(add(d0, d1), d2);
                let big = len(d0).max(len(d1)).max(len(d2));
                if !(len(v) > 1e-3 * big) {
                    return None;
                }
                let v = unit(v);
                let w = [d0, d1, d2].iter().filter(|x| len(**x) > 1e-12 * big).map(|x| len(cross(*x, v)).atan2(dot(*x, v))).fold(0.0, f64::max);
                (w < 1.5).then(|| (mul(v, if at_end { -1.0 } else { 1.0 }), w))
            };
            let pick = |s: &Span, at_end: bool, h: f64| {
                let x = away(s, at_end, h);
                match cone(s, at_end) {
                    Some(y) if y.1 < x.1 => y,
                    _ => x,
                }
            };
            let ((vx, wx), (vy, wy)) = (pick(&sx, ax, hx), pick(&sy, ay, hy));
            let angle = len(sub(vx, vy)).atan2(len(add(vx, vy))) * 2.0;
            if angle > wx + wy + 1e-4 {
                continue;
            }
            if angle < 1e-3 && wx + wy < 0.1 {
                if !cusp(&sx, ax, &sy, ay, vx, tol) {
                    return Ok(true);
                }
                continue;
            }
        } else {
            if seg_dist(p, q, r, s) > ex + ey + tol {
                continue;
            }
            if dist(p, q).max(dist(r, s)) + ex + ey < tol || (ex + ey < 0.1 * tol && seg_dist(p, q, r, s) < 0.5 * tol) {
                return Ok(true);
            }
        }
        // Split the longer one; the corner stays with the part that has it.
        let by_x = if j.is_some() && (cx || cy) { cy } else if j.is_some() { hx * hx * x.bend >= hy * hy * y.bend } else { dist(p, q) + ex >= dist(r, s) + ey };
        if by_x {
            let m = 0.5 * (a + b);
            stack.push((a, m, c, d, j.filter(|j| !j.0)));
            stack.push((m, b, c, d, j.filter(|j| j.0)));
        } else {
            let m = 0.5 * (c + d);
            stack.push((a, b, c, m, j.filter(|j| !j.1)));
            stack.push((a, b, m, d, j.filter(|j| j.1)));
        }
    }
    Ok(false)
}

/// Err when any two of the loops' pieces touch elsewhere than at the corners they share.
pub(crate) fn simple(loops: &[Vec<Piece>], tol: f64) -> R<()> {
    // Curved pieces in quarters, so that one that crosses itself is found too.
    struct Atom {
        l: usize,
        k: usize,
        n: usize,
        i: usize,
        a: f64,
        b: f64,
        lo: P3,
        hi: P3,
    }
    let bends: Vec<Vec<f64>> = loops.iter().map(|l| l.iter().map(|p| p.bend()).collect()).collect();
    let mut atoms: Vec<Atom> = Vec::new();
    for (l, lp) in loops.iter().enumerate() {
        let first = atoms.len();
        for (i, p) in lp.iter().enumerate() {
            let m = if p.is_line() { 1 } else { 4 };
            for q in 0..m {
                let h = (p.t1 - p.t0) / m as f64;
                let (a, b) = (p.t0 + h * q as f64, if q + 1 == m { p.t1 } else { p.t0 + h * (q + 1) as f64 });
                let (u, v) = (p.c.at(a), p.c.at(b));
                let e = h * h * bends[l][i] / 8.0 + tol;
                let (mut lo, mut hi) = (u, u);
                for k in 0..3 {
                    lo[k] = u[k].min(v[k]) - e;
                    hi[k] = u[k].max(v[k]) + e;
                }
                atoms.push(Atom { l, k: atoms.len() - first, n: 0, i, a, b, lo, hi });
            }
        }
        let n = atoms.len() - first;
        atoms[first..].iter_mut().for_each(|x| x.n = n);
    }
    let mut budget = 200_000;
    for i in 0..atoms.len() {
        for j in i + 1..atoms.len() {
            let (x, y) = (&atoms[i], &atoms[j]);
            if (0..3).any(|k| x.lo[k] > y.hi[k] || y.lo[k] > x.hi[k]) {
                continue;
            }
            let next = x.l == y.l && (x.k + 1) % x.n == y.k;
            let prev = x.l == y.l && (y.k + 1) % x.n == x.k;
            let sp = |a: &Atom| (&loops[a.l][a.i], bends[a.l][a.i], a.a, a.b);
            let (px, py) = (sp(x), sp(y));
            let (sx, sy) = (Span { p: px.0, bend: px.1, a: px.2, b: px.3 }, Span { p: py.0, bend: py.1, a: py.2, b: py.3 });
            let hit = if next && prev {
                // Two pieces in all: each half of the first with its own corner.
                let m = 0.5 * (sx.a + sx.b);
                let (h0, h1) = (Span { b: m, ..sx }, Span { a: m, ..sx });
                touch(&h1, &sy, Some((true, false)), tol, &mut budget)? || touch(&h0, &sy, Some((false, true)), tol, &mut budget)?
            } else {
                touch(&sx, &sy, if next { Some((true, false)) } else if prev { Some((false, true)) } else { None }, tol, &mut budget)?
            };
            if hit {
                return Err("the outline touches or crosses itself".into());
            }
        }
    }
    Ok(())
}

/// Turns of a loop round the point p of its plane (normal n, unit).
pub(crate) fn winding(l: &[Piece], p: P3, n: P3) -> R<i64> {
    let mut sum = 0.0;
    let mut budget = 10_000;
    for q in l {
        let bend = q.bend();
        let mut stack = vec![(q.t0, q.t1)];
        while let Some((a, b)) = stack.pop() {
            budget -= 1;
            if budget == 0 {
                return Err("a loop runs through another".into());
            }
            let (u, v) = (q.c.at(a), q.c.at(b));
            if seg_dist(u, v, p, p) > (b - a) * (b - a) * bend / 8.0 {
                let (x, y) = (sub(u, p), sub(v, p));
                sum += dot(cross(x, y), n).atan2(dot(x, y));
            } else {
                let m = 0.5 * (a + b);
                stack.push((a, m));
                stack.push((m, b));
            }
        }
    }
    Ok((sum / TAU).round() as i64)
}

/// Area and first moments of the region bounded by loops, in the frame ax.
pub(crate) fn moments(loops: &[Vec<Piece>], ax: &Ax) -> [f64; 3] {
    let mut m = [0.0; 3];
    for p in loops.iter().flatten() {
        let uv = |q: P3| { let q = ax.local(q); (q[0], q[1]) };
        let d = |q: P3| (dot(q, ax.x), dot(q, ax.y));
        m[0] += p.integral(&|q, e| 0.5 * (uv(q).0 * d(e).1 - uv(q).1 * d(e).0));
        m[1] += p.integral(&|q, e| 0.5 * uv(q).0 * uv(q).0 * d(e).1);
        m[2] += p.integral(&|q, e| -0.5 * uv(q).1 * uv(q).1 * d(e).0);
    }
    m
}
