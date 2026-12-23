//! Spline surfaces that are straight in one direction (the flanks of a thread, a swept or lofted
//! wall between two curves) against planes and quadrics. On such a surface the quadric's equation
//! is a quadratic along every straight line, with coefficients that are polynomials along the
//! other direction. Their Bernstein coefficients tell, piece by piece, how many roots there are:
//! the intersection is found completely, and a thread of many turns costs a few pieces per span.

use crate::geom::*;
use crate::gxsect::Comp;

type P4 = [f64; 4];

/// A plane, cylinder, cone or sphere as x'Mx + 2 l.x w + k w^2 in homogeneous coordinates about `o`.
struct Quad {
    o: P3,
    /// M = m I + n zz'.
    m: f64,
    n: f64,
    z: P3,
    l: P3,
    k: f64,
}

impl Quad {
    fn new(s: &Surface) -> Option<Quad> {
        Some(match s {
            Surface::Plane(a) => Quad { o: a.o, m: 0.0, n: 0.0, z: a.z, l: mul(a.z, 0.5), k: 0.0 },
            Surface::Cyl(a, r) => Quad { o: a.o, m: 1.0, n: -1.0, z: a.z, l: [0.0; 3], k: -r * r },
            Surface::Cone(a, r, al) => {
                let t = al.tan();
                Quad { o: a.o, m: 1.0, n: -1.0 - t * t, z: a.z, l: mul(a.z, -r * t), k: -r * r }
            }
            Surface::Sphere(a, r) => Quad { o: a.o, m: 1.0, n: 0.0, z: a.z, l: [0.0; 3], k: -r * r },
            _ => return None,
        })
    }
    /// The symmetric form at two points given about `o`.
    fn at(&self, p: &P4, q: &P4) -> f64 {
        let (x, y) = ([p[0], p[1], p[2]], [q[0], q[1], q[2]]);
        self.m * dot(x, y) + self.n * dot(x, self.z) * dot(y, self.z) + dot(self.l, x) * q[3] + dot(self.l, y) * p[3] + self.k * p[3] * q[3]
    }
}

const MAXDEG: usize = 9;

fn binom(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |b, i| b * (n - i) as f64 / (i + 1) as f64)
}

/// One stretch of the surface: the two border lines as Bezier curves, and the quadric's Bernstein
/// coefficients along the lines between them: q = (1-t)^2 b[0] + 2t(1-t) b[1] + t^2 b[2].
#[derive(Clone)]
struct Cell {
    s0: f64,
    s1: f64,
    p: [Vec<P4>; 2],
    b: [Vec<f64>; 3],
}

impl Cell {
    fn new(q: &Quad, s0: f64, s1: f64, p: [Vec<P4>; 2]) -> Cell {
        let n = p[0].len() - 1;
        let prod = |x: &[P4], y: &[P4]| -> Vec<f64> {
            let mut c = vec![0.0; 2 * n + 1];
            for i in 0..=n {
                for j in 0..=n {
                    c[i + j] += binom(n, i) * binom(n, j) * q.at(&x[i], &y[j]);
                }
            }
            c.iter_mut().enumerate().for_each(|(k, v)| *v /= binom(2 * n, k));
            c
        };
        let b = [prod(&p[0], &p[0]), prod(&p[0], &p[1]), prod(&p[1], &p[1])];
        Cell { s0, s1, p, b }
    }
    /// Split at the fraction f.
    fn split(&self, q: &Quad, f: f64) -> (Cell, Cell) {
        let cut = |c: &[P4]| -> (Vec<P4>, Vec<P4>) {
            let n = c.len();
            let mut w = c.to_vec();
            let (mut l, mut r) = (vec![w[0]], vec![w[n - 1]]);
            for m in (1..n).rev() {
                for i in 0..m {
                    w[i] = std::array::from_fn(|k| (1.0 - f) * w[i][k] + f * w[i + 1][k]);
                }
                l.push(w[0]);
                r.push(w[m - 1]);
            }
            r.reverse();
            (l, r)
        };
        let ((a0, a1), (b0, b1)) = (cut(&self.p[0]), cut(&self.p[1]));
        let m = self.s0 + (self.s1 - self.s0) * f;
        (Cell::new(q, self.s0, m, [a0, b0]), Cell::new(q, m, self.s1, [a1, b1]))
    }
}

/// The common sign of all coefficients, clear of zero by eps; 0 if there is none.
fn sign(c: impl Iterator<Item = f64>, eps: f64) -> i32 {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for x in c {
        lo = lo.min(x);
        hi = hi.max(x);
    }
    if lo > eps { 1 } else if hi < -eps { -1 } else { 0 }
}

fn bernstein(c: &[f64], f: f64) -> f64 {
    let mut w = c.to_vec();
    for m in (1..w.len()).rev() {
        for i in 0..m {
            w[i] = (1.0 - f) * w[i] + f * w[i + 1];
        }
    }
    w[0]
}

/// What a stretch holds: a fixed number of roots along every line, or one leaving at the place
/// `f` over the border `end` (0: the first, 1: the second).
enum Holds {
    Roots(usize),
    Leaves { f: f64, end: usize },
    /// No root at either end and one curve between them from border to border.
    Across,
    Unsettled,
}

fn two(c: &Cell, eps: f64, s: i32) -> bool {
    // The quadratic's extreme on the middle line.
    let n = c.b[0].len();
    let v = |k: usize| bernstein(&c.b[k], 0.5);
    let (a, b, d) = (v(0), v(1), v(2));
    let den = a - 2.0 * b + d;
    let t = if den != 0.0 { (a - b) / den } else { 0.5 };
    if !(t > 0.0 && t < 1.0) {
        return false;
    }
    let (x, y, z) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t);
    sign((0..n).map(|i| x * c.b[0][i] + y * c.b[1][i] + z * c.b[2][i]), eps) == -s
}

fn holds(c: &Cell, eps: f64) -> Holds {
    let s = [sign(c.b[0].iter().copied(), eps), sign(c.b[2].iter().copied(), eps)];
    if s[0] != 0 && s[1] != 0 {
        if s[0] != s[1] {
            return Holds::Roots(1);
        }
        // All on one side: clear. Rising from both borders inwards: clear too.
        if sign(c.b[1].iter().copied(), 0.0) == s[0] || slope(c, 0, eps) == s[0] || slope(c, 1, eps) == s[0] {
            return Holds::Roots(0);
        }
        return if two(c, eps, s[0]) { Holds::Roots(2) } else { Holds::Unsettled };
    }
    if s == [0, 0] {
        let n = c.b[0].len();
        let (a, z) = (sign(c.b.iter().map(|b| b[0]), eps), sign(c.b.iter().map(|b| b[n - 1]), eps));
        if a * z == -1 && sign(c.b.iter().flat_map(|b| b.windows(2).map(|w| w[1] - w[0])), 0.0) == z {
            return Holds::Across;
        }
    }
    let end = if s[0] == 0 && s[1] != 0 { 0 } else if s[1] == 0 && s[0] != 0 { 1 } else { return Holds::Unsettled };
    let b = &c.b[2 * end];
    let n = b.len();
    // The root crosses the border once and at an angle.
    if sign(b.windows(2).map(|w| w[1] - w[0]), 0.0) == 0 || slope(c, end, eps) == 0 || !(b[0] * b[n - 1] < 0.0) || b[0].abs().min(b[n - 1].abs()) <= eps {
        return Holds::Unsettled;
    }
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if (bernstein(b, m) > 0.0) == (b[0] > 0.0) { lo = m } else { hi = m }
    }
    Holds::Leaves { f: 0.5 * (lo + hi), end }
}

/// Where along an `Across` stretch the form is zero at t between the borders.
fn across(c: &Cell, t: f64) -> f64 {
    let w = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t];
    let b: Vec<f64> = (0..c.b[0].len()).map(|i| w[0] * c.b[0][i] + w[1] * c.b[1][i] + w[2] * c.b[2][i]).collect();
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if (bernstein(&b, m) > 0.0) == (b[0] > 0.0) { lo = m } else { hi = m }
    }
    0.5 * (lo + hi)
}

/// The sign of the quadratic's slope from the border inwards.
fn slope(c: &Cell, end: usize, eps: f64) -> i32 {
    sign((0..c.b[0].len()).map(|i| c.b[1][i] - c.b[2 * end][i]), eps)
}

/// The root(s) between the borders of the quadratic with these Bernstein coefficients, in order.
fn roots(b: [f64; 3], n: usize) -> Option<Vec<f64>> {
    let (a2, a1, a0) = (b[0] - 2.0 * b[1] + b[2], 2.0 * (b[1] - b[0]), b[0]);
    let d = (b[1] * b[1] - b[0] * b[2]).max(0.0).sqrt() * 2.0;
    let q = -0.5 * (a1 + if a1 < 0.0 { -d } else { d });
    let mut v: Vec<f64> = Vec::new();
    if a2 != 0.0 {
        v.push(q / a2);
    }
    if q != 0.0 {
        v.push(a0 / q);
    }
    v.retain(|x| x.is_finite());
    let off = |x: f64| (0.0 - x).max(x - 1.0).max(0.0);
    v.sort_by(|x, y| off(*x).total_cmp(&off(*y)));
    if v.len() < n || (n > 0 && off(v[n - 1]) > 1e-6) {
        return None;
    }
    v.truncate(n);
    v.iter_mut().for_each(|x| *x = x.clamp(0.0, 1.0));
    v.sort_by(f64::total_cmp);
    Some(v)
}

/// Points from the last one on up to `place`(1), close enough for the chords to follow the curve.
fn follow(br: &mut Vec<(P3, P2, P2)>, hmax: f64, scale: f64, place: &dyn Fn(f64, Option<P2>) -> Option<(P3, P2, P2)>) -> Option<()> {
    let mut stack = vec![1.0];
    let mut f0 = 0.0;
    while let Some(&f1) = stack.last() {
        let last = *br.last()?;
        let e = place(f1, Some(last.2))?;
        let m = place(0.5 * (f0 + f1), Some(last.2))?.0;
        let ch = dist(last.0, e.0);
        let sag = dist(m, mul(add(last.0, e.0), 0.5));
        if (ch > hmax || sag > 0.02 * ch.max(1e-3 * hmax)) && f1 - f0 > 1e-6 {
            stack.push(0.5 * (f0 + f1));
            continue;
        }
        if ch > 1e-9 * scale {
            br.push(e);
        }
        f0 = f1;
        stack.pop();
        if br.len() > 200_000 {
            return None;
        }
    }
    Some(())
}

/// The direction in which a spline surface is straight, one span wide.
pub(crate) fn straight_way(s: &Surface) -> Option<usize> {
    let Surface::Nurbs(n) = s else { return None };
    let one = |k: &Knots, o: &Knots| k.deg == 1 && k.n() == 2 && o.deg <= MAXDEG;
    if one(&n.kv, &n.ku) && !n.uclosed { Some(1) } else if one(&n.ku, &n.kv) && !n.vclosed { Some(0) } else { None }
}

/// The whole intersection of a spline surface straight in one direction with a plane or quadric,
/// over the parameter box t. The points' first parameters are the spline surface's. None: not such
/// a pair, or the two touch.
pub(crate) fn ruled_free_ssi(s: &Surface, os: &Surface, t: [f64; 4], scale: f64) -> Option<Vec<Comp>> {
    let way = straight_way(s)?;
    let quad = Quad::new(os)?;
    let Surface::Nurbs(ns) = s else { return None };
    let (kn, w0, w1, sa, sb) = if way == 1 { (&ns.ku, t[1], t[3], t[0], t[2]) } else { (&ns.kv, t[0], t[2], t[1], t[3]) };
    if ![w0, w1, sa, sb].iter().all(|x| x.is_finite()) || !(w1 > w0 && sb > sa) {
        return None;
    }
    let p = kn.deg;
    let (d0, d1) = kn.domain();
    let kl = if way == 1 { &ns.kv } else { &ns.ku };
    let (l0, l1) = kl.domain();
    let nv = ns.kv.n();
    // A pole of the line at w (0, 1), about the quadric's origin.
    let pole = |i: usize, w: f64| -> P4 {
        let f = (w - l0) / (l1 - l0);
        let (a, b) = if way == 1 { (ns.pw[i * nv], ns.pw[i * nv + 1]) } else { (ns.pw[i], ns.pw[nv + i]) };
        let q: P4 = std::array::from_fn(|k| (1.0 - f) * a[k] + f * b[k]);
        [q[0] - quad.o[0] * q[3], q[1] - quad.o[1] * q[3], q[2] - quad.o[2] * q[3], q[3]]
    };
    // The spans' stretches, the outer ones run on to the box.
    let mut work: Vec<Cell> = Vec::new();
    let spans: Vec<usize> = (p..kn.k.len() - p - 1).filter(|&i| kn.k[i + 1] > kn.k[i]).collect();
    for (x, &sp) in spans.iter().enumerate() {
        let (a, b) = (kn.k[sp], kn.k[sp + 1]);
        let lo = if x == 0 { sa.min(d1) } else { a.max(sa) };
        let hi = if x + 1 == spans.len() { sb.max(d0) } else { b.min(sb) };
        if !(hi - lo > 1e-12 * (d1 - d0)) {
            continue;
        }
        let tc = 0.5 * (lo + hi);
        let tt = kn.taylor(sp, tc);
        let h = hi - lo;
        let line = |w: f64| -> Vec<P4> {
            // Powers of (x - 1/2) h, then Bernstein coefficients over [0, 1].
            let mut c = vec![[0.0; 4]; p + 1];
            for r in 0..=p {
                let q = pole(sp - p + r, w);
                for a in 0..=p {
                    for k in 0..4 {
                        c[a][k] += tt[a][r] * q[k] * h.powi(a as i32);
                    }
                }
            }
            // About 0 instead of 1/2.
            let mut m = vec![[0.0; 4]; p + 1];
            for a in 0..=p {
                for b in 0..=a {
                    let f = binom(a, b) * (-0.5f64).powi((a - b) as i32);
                    for k in 0..4 {
                        m[b][k] += f * c[a][k];
                    }
                }
            }
            (0..=p)
                .map(|i| {
                    let mut q = [0.0; 4];
                    for b in 0..=i {
                        let f = binom(i, b) / binom(p, b);
                        for k in 0..4 {
                            q[k] += f * m[b][k];
                        }
                    }
                    q
                })
                .collect()
        };
        work.push(Cell::new(&quad, lo, hi, [line(w0), line(w1)]));
    }
    work.reverse();
    let size = work.iter().flat_map(|c| c.b.iter().flatten()).fold(0.0f64, |m, x| m.max(x.abs()));
    // The form's rounding, and for a plane one of lengths.
    let eps = 1e-13 * size.max(scale * if quad.m == 0.0 { 1.0 } else { scale });
    let least = 1e-7 * (d1 - d0) / spans.len().max(1) as f64;
    // Settled stretches in order, with the border a root leaves or enters over at their end.
    let mut done: Vec<(Cell, usize, Option<usize>)> = Vec::new();
    let mut whole: Vec<Cell> = Vec::new();
    let mut count = 0;
    while let Some(c) = work.pop() {
        count += 1;
        if count > 20_000 {
            return crate::gxsect::dbg("a ruled surface too long to settle");
        }
        match holds(&c, eps) {
            Holds::Roots(n) => {
                done.push((c, n, None));
                continue;
            }
            Holds::Across => {
                whole.push(c.clone());
                done.push((c, 0, None));
                continue;
            }
            Holds::Leaves { f, end } => {
                let (x, y) = c.split(&quad, f);
                let other = sign(c.b[2 - 2 * end].iter().copied(), eps);
                // Where the border's sign is the other border's: no root if the form rises from
                // the border to it, else two, to be shown.
                let own = |first: bool| if (c.b[2 * end][if first { 0 } else { c.b[0].len() - 1 }] > 0.0) == (other > 0) { 0 } else { 1 };
                let mut n = [own(true), own(false)];
                let mut sure = true;
                for (k, part) in [&x, &y].into_iter().enumerate() {
                    if n[k] == 0 && slope(&c, end, eps) != other {
                        n[k] = 2;
                        sure = two(part, eps, other);
                    }
                }
                if sure {
                    done.push((x, n[0], Some(end)));
                    done.push((y, n[1], None));
                    continue;
                }
            }
            Holds::Unsettled => {}
        }
        if c.s1 - c.s0 < least {
            if crate::budget::debug_on() {
                eprintln!("ruled touch at {}..{}: {:?}", c.s0, c.s1, c.b.iter().map(|b| (b[0], b[b.len() - 1])).collect::<Vec<_>>());
            }
            return crate::gxsect::dbg("a ruled surface touches a quadric");
        }
        let (x, y) = c.split(&quad, 0.5);
        work.push(y);
        work.push(x);
    }
    // The roots followed from stretch to stretch.
    let point = |s0: f64, t: f64, hint: Option<P2>| -> (P3, P2, P2) {
        let w = w0 + (w1 - w0) * t;
        let uv = if way == 1 { [s0, w] } else { [w, s0] };
        let q = s.at(uv[0], uv[1]);
        (q, uv, os.invert(q, hint))
    };
    let hmax = 1e-2 * scale;
    let mut out: Vec<Vec<(P3, P2, P2)>> = Vec::new();
    let mut live: Vec<Vec<(P3, P2, P2)>> = Vec::new();
    let mut over: Option<usize> = None;
    for (i, (c, n, leaves)) in done.iter().enumerate() {
        if i == 0 {
            live = vec![Vec::new(); *n];
        }
        if *n != live.len() {
            // Over the first border the lowest root comes or goes, over the second the highest.
            let Some(end) = over else { return crate::gxsect::dbg("ruled roots that do not follow") };
            if *n + 1 == live.len() {
                out.push(if end == 0 { live.remove(0) } else { live.pop().unwrap() });
            } else if *n == live.len() + 1 {
                if end == 0 { live.insert(0, Vec::new()) } else { live.push(Vec::new()) }
            } else {
                return crate::gxsect::dbg("ruled roots that do not follow");
            }
        }
        over = *leaves;
        let at = |f: f64| roots([bernstein(&c.b[0], f), bernstein(&c.b[1], f), bernstein(&c.b[2], f)], *n);
        for (j, br) in live.iter_mut().enumerate() {
            let place = |f: f64| -> Option<(f64, f64)> { Some((c.s0 + (c.s1 - c.s0) * f, at(f)?[j])) };
            if br.is_empty() {
                let (x, t) = place(0.0)?;
                br.push(point(x, t, None));
            }
            follow(br, hmax, scale, &|f, h| place(f).map(|(x, t)| point(x, t, h)))?;
        }
    }
    out.extend(live);
    for c in &whole {
        let place = |t: f64, h: Option<P2>| Some(point(c.s0 + (c.s1 - c.s0) * across(c, t), t, h));
        let mut br = vec![place(0.0, None)?];
        follow(&mut br, hmax, scale, &place)?;
        out.push(br);
    }
    // A cone's other half belongs to its equation, not to it.
    let mut res = Vec::new();
    for pts in out {
        if pts.len() < 2 {
            return crate::gxsect::dbg("a ruled branch of one point");
        }
        if let Surface::Cone(a, r, al) = os {
            let rad = |p: P3| r + dot(sub(p, a.o), a.z) * al.tan();
            let (lo, hi) = pts.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |m, x| (m.0.min(rad(x.0)), m.1.max(rad(x.0))));
            if hi < 0.0 {
                continue;
            }
            if lo <= 1e-6 * scale {
                return crate::gxsect::dbg("a ruled branch through a cone's apex");
            }
        }
        res.push(Comp { pts, closed: false });
    }
    if crate::budget::debug_on() {
        eprintln!("ruled spline: {} stretches, branches {:?}", done.len(), res.iter().map(|c| (c.pts.len(), c.pts[0].1, c.pts[c.pts.len() - 1].1)).collect::<Vec<_>>());
    }
    Some(res)
}
