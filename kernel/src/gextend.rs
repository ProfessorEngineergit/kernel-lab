//! Spline curves and surfaces continued past their ends: the last polynomial piece goes on, so
//! nothing changes inside the old range and parameters stay what they were.

use crate::geom::*;

/// The last piece of a spline with poles p goes on to the parameter b (past the end).
fn end_to(kn: &Knots, p: &[[f64; 4]], b: f64) -> Option<(Knots, Vec<[f64; 4]>)> {
    let (d, n) = (kn.deg, kn.n());
    let end = kn.k[n];
    // The end's knots must hold the curve's own end point.
    if d == 0 || !(b > end) || kn.k[n..].iter().any(|x| *x != end) || kn.k[n - 1] >= end {
        return None;
    }
    let mut k = kn.k.clone();
    k[n..].iter_mut().for_each(|x| *x = b);
    let s = n - 1;
    let mut out = p.to_vec();
    for i in s + 1 - d..=s {
        // The piece's blossom at the new knots of pole i.
        let mut w: Vec<[f64; 4]> = p[s - d..=s].to_vec();
        for r in 1..=d {
            let u = k[i + r];
            for j in (r..=d).rev() {
                let (lo, hi) = (kn.k[s - d + j], kn.k[s + 1 + j - r]);
                let a = (u - lo) / (hi - lo);
                w[j] = std::array::from_fn(|c| (1.0 - a) * w[j - 1][c] + a * w[j][c]);
            }
        }
        out[i] = w[d];
    }
    // The weights must stay well away from nothing.
    out.iter().all(|x| x[3] > 1e-3 * p[s][3]).then_some((Knots { deg: d, k }, out))
}

fn turned(kn: &Knots, p: &[[f64; 4]]) -> (Knots, Vec<[f64; 4]>) {
    (Knots { deg: kn.deg, k: kn.k.iter().rev().map(|x| -x).collect() }, p.iter().rev().copied().collect())
}

/// Both ends, by da and db in the parameter; an end that cannot go on stays.
fn both(kn: &Knots, p: &[[f64; 4]], da: f64, db: f64) -> (Knots, Vec<[f64; 4]>) {
    let (a, b) = kn.domain();
    let (kn, p) = end_to(kn, p, b + db).unwrap_or((kn.clone(), p.to_vec()));
    let (tk, tp) = turned(&kn, &p);
    match end_to(&tk, &tp, -(a - da)) {
        Some((k, p)) => turned(&k, &p),
        None => (kn, p),
    }
}

/// How far in the parameter a length goes at an end, at most the part `most` of the range.
fn reach(speed: f64, by: f64, range: f64, most: f64) -> f64 {
    if speed > 0.0 { (by / speed).min(most * range) } else { 0.0 }
}

/// The last end of a spline goes on by the parameter `more`: its curvature runs out over `calm`, then it is
/// straight. For lengths over which the polynomial itself would curl up.
fn straight_on(kn: &Knots, p: &[[f64; 4]], more: f64, calm: f64) -> Option<(Knots, Vec<[f64; 4]>)> {
    let (d, n) = (kn.deg, kn.n());
    let end = kn.k[n];
    if d < 3 || !(more > calm && calm > 0.0) || kn.k[n..].iter().any(|x| *x != end) || kn.k[n - 1] >= end {
        return None;
    }
    // The end's derivatives by the last poles.
    let (h1, h2) = (kn.k[n] - kn.k[n - 1], if kn.k[n - 2] < end { kn.k[n] - kn.k[n - 2] } else { return None });
    let df = d as f64;
    let del = |a: [f64; 4], b: [f64; 4], f: f64| [0, 1, 2, 3].map(|k| (b[k] - a[k]) * f);
    let (q0, q1, q2) = (p[n - 3], p[n - 2], p[n - 1]);
    let d1 = del(q1, q2, df / h1);
    let d2 = del(del(q0, q1, df / h2), d1, (df - 1.0) / h1);
    // The poles of a piece from its polynomial over [0, 1].
    let poles = |a: [[f64; 4]; 4]| -> Vec<[f64; 4]> {
        (1..=d).map(|j| {
            let mut q = a[0];
            let mut f = 1.0;
            for i in 1..=3.min(j) {
                f *= (j + 1 - i) as f64 / (d + 1 - i) as f64;
                (0..4).for_each(|k| q[k] += f * a[i][k]);
            }
            q
        }).collect()
    };
    let by = |v: [f64; 4], f: f64| v.map(|x| x * f);
    let one = poles([q2, by(d1, calm), by(d2, 0.5 * calm * calm), by(d2, -calm * calm / 6.0)]);
    let rest = more - calm;
    let v = [0, 1, 2, 3].map(|k| d1[k] + 0.5 * calm * d2[k]);
    let two = poles([one[d - 1], by(v, rest), [0.0; 4], [0.0; 4]]);
    let mut out = p.to_vec();
    out.extend(one);
    out.extend(two);
    let mut k = kn.k[..n + d].to_vec();
    k.extend(vec![end + calm; d]);
    k.extend(vec![end + more; d + 1]);
    out[n..].iter().all(|x| x[3] > 0.2 * q2[3] && x[3] < 5.0 * q2[3]).then_some((Knots { deg: d, k }, out))
}

/// Over which part of its way on (in the parameter) an end loses its curvature: it turns little there.
fn calm(kn: &Knots, rows: &[&[[f64; 4]]], more: f64) -> f64 {
    let (n, d) = (kn.n(), kn.deg);
    let (a, b) = kn.domain();
    let mut c = (0.5 * more).min(b - a);
    if d < 3 || n < 3 {
        return c;
    }
    let (h1, h2) = (kn.k[n] - kn.k[n - 1], kn.k[n] - kn.k[n - 2]);
    for p in rows {
        let at = |i: usize| [0, 1, 2].map(|k| p[i][k] / p[i][3]);
        let d1 = mul(sub(at(n - 1), at(n - 2)), d as f64 / h1);
        let d2 = mul(sub(d1, mul(sub(at(n - 2), at(n - 3)), d as f64 / h2)), (d - 1) as f64 / h1);
        c = c.min(0.3 * len(d1) / len(d2));
    }
    c
}

thread_local! {
    /// Long continuations go straight on from the end at once.
    static STRAIGHT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Whether one was asked for since this was last cleared.
    static LONG: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

pub(crate) fn straight() -> bool {
    STRAIGHT.with(|x| x.get())
}

/// f with long continuations that go straight on at once; where it fails, as usual.
pub(crate) fn straight_first<T>(f: impl Fn() -> Result<T, String>) -> Result<T, String> {
    let was = STRAIGHT.with(|x| x.replace(true));
    let r = f();
    STRAIGHT.with(|x| x.set(was));
    r.or_else(|_| f())
}

pub(crate) fn long() -> bool {
    LONG.with(|x| x.get())
}

pub(crate) fn was_long() {
    LONG.with(|x| x.set(true));
}

/// What f gives, and whether it asked for a long continuation: only then does it depend on `straight`.
pub(crate) fn asking<T>(f: impl FnOnce() -> T) -> (T, bool) {
    let was = LONG.with(|x| x.replace(false));
    let r = f();
    let asked = long();
    LONG.with(|x| x.set(was || asked));
    (r, asked)
}

/// f, and where it fails with long continuations that go on as the piece does at first, once more with
/// such that go straight on: a polynomial may bend back within the length of its range.
pub(crate) fn either_way<T>(f: impl Fn() -> Result<T, String>) -> Result<T, String> {
    LONG.with(|x| x.set(false));
    let r = f();
    if r.is_ok() || !LONG.with(|x| x.get()) || STRAIGHT.with(|x| x.get()) {
        return r;
    }
    STRAIGHT.with(|x| x.set(true));
    let w = f();
    STRAIGHT.with(|x| x.set(false));
    w.or(r)
}

/// Both ends as `both` up to the length of the range, beyond that straight on.
fn far(kn: &Knots, rows: Vec<Vec<[f64; 4]>>, da: f64, db: f64) -> (Knots, Vec<Vec<[f64; 4]>>) {
    let (a, b) = kn.domain();
    let one = |kn: Knots, rows: Vec<Vec<[f64; 4]>>, by: f64| {
        // As it goes for the length of its range, then straight on.
        LONG.with(|x| x.set(true));
        // The last piece of many may be short: its polynomial says nothing about places so many times farther.
        let last = |kn: &Knots| if crate::budget::env_on!("BZK_NO_STRAIGHT_SPANS") { f64::INFINITY } else { kn.k[kn.n()] - kn.k[kn.n() - 1] };
        // (One of the first degree is straight as it is.)
        let short = if kn.deg == 1 { by } else if STRAIGHT.with(|x| x.get()) && (by > 0.25 * (b - a) || by > last(&kn)) { 0.0 } else { by.min(b - a) };
        let grown: Option<Vec<_>> = rows.iter().map(|r| end_to(&kn, r, kn.domain().1 + short)).collect();
        let (kn, rows) = match grown {
            _ if short == 0.0 => (kn, rows),
            Some(r) if !r.is_empty() => (r[0].0.clone(), r.into_iter().map(|r| r.1).collect::<Vec<_>>()),
            _ => return (kn, rows),
        };
        if by <= short {
            return (kn, rows);
        }
        let by = by - short;
        let c = calm(&kn, &rows.iter().map(|r| &r[..]).collect::<Vec<_>>(), by);
        let new: Option<Vec<_>> = rows.iter().map(|r| straight_on(&kn, r, by, c)).collect();
        match new {
            Some(r) if !r.is_empty() => (r[0].0.clone(), r.into_iter().map(|r| r.1).collect()),
            _ => (kn, rows),
        }
    };
    let back = |kn: &Knots, rows: &[Vec<[f64; 4]>]| {
        let r: Vec<_> = rows.iter().map(|r| turned(kn, r)).collect();
        (r[0].0.clone(), r.into_iter().map(|r| r.1).collect::<Vec<_>>())
    };
    let (kn, rows) = one(kn.clone(), rows, db);
    let (tk, tr) = back(&kn, &rows);
    let (tk, tr) = one(tk, tr, da);
    back(&tk, &tr)
}

/// The curve continued by about the length `by` at both ends, by a quarter of its range at most.
pub(crate) fn curve(c: &Curve, by: f64) -> Curve {
    curve_to(c, by, 0.25)
}

pub(crate) fn curve_to(c: &Curve, by: f64, most: f64) -> Curve {
    let Curve::Nurbs(n) = c else { return c.clone() };
    let (a, b) = n.kn.domain();
    if c.period().is_some() || dist(c.at(a), c.at(b)) < 1e-9 * by {
        return c.clone();
    }
    let at = |t: f64| reach(len(c.d1(t).1), by, b - a, most);
    let (kn, pw) = if most > 0.25 {
        let (k, mut r) = far(&n.kn, vec![n.pw.clone()], at(a), at(b));
        (k, r.remove(0))
    } else {
        both(&n.kn, &n.pw, at(a), at(b))
    };
    Curve::Nurbs(Shared::new(Nurbs { kn, pw, rational: n.rational, periodic: false, spans: SpanCache::default() }))
}

/// The surface continued by about the length `by` on all sides that end, by a quarter of its range at most.
pub(crate) fn surface(s: &Surface, by: f64) -> Surface {
    surface_to(s, by, 0.25)
}

pub(crate) fn surface_to(s: &Surface, by: f64, most: f64) -> Surface {
    match s {
        Surface::Extrusion(c, d) => Surface::Extrusion(Box::new(curve_to(c, by, most)), *d),
        Surface::Revolution(c, o, a) => Surface::Revolution(Box::new(curve_to(c, by, most)), *o, *a),
        Surface::Nurbs(n) => {
            let (mut ku, mut kv, mut pw) = (n.ku.clone(), n.kv.clone(), n.pw.clone());
            let ((ua, ub), (va, vb)) = (ku.domain(), kv.domain());
            // The slowest place along a side says how far it must go in the parameter.
            let slow = |f: &dyn Fn(f64) -> f64| (0..=8).map(|i| f(i as f64 / 8.0)).fold(f64::INFINITY, f64::min);
            let su = |u: f64| slow(&|x| len(s.d1(u, va + (vb - va) * x).1));
            let sv = |v: f64| slow(&|x| len(s.d1(ua + (ub - ua) * x, v).2));
            if !n.vclosed {
                let (da, db) = (reach(sv(va), by, vb - va, most), reach(sv(vb), by, vb - va, most));
                let nv = kv.n();
                let rows: Vec<(Knots, Vec<[f64; 4]>)> = if most > 0.25 {
                    let (k, r) = far(&kv, pw.chunks(nv).map(|r| r.to_vec()).collect(), da, db);
                    r.into_iter().map(|r| (k.clone(), r)).collect()
                } else { pw.chunks(nv).map(|r| both(&kv, r, da, db)).collect() };
                if rows.iter().all(|r| r.0.k == rows[0].0.k) {
                    kv = rows[0].0.clone();
                    pw = rows.into_iter().flat_map(|r| r.1).collect();
                }
            }
            if !n.uclosed {
                let (da, db) = (reach(su(ua), by, ub - ua, most), reach(su(ub), by, ub - ua, most));
                let (nu, nv) = (ku.n(), kv.n());
                let col = |j: usize| (0..nu).map(|i| pw[i * nv + j]).collect::<Vec<_>>();
                let cols: Vec<(Knots, Vec<[f64; 4]>)> = if most > 0.25 {
                    let (k, r) = far(&ku, (0..nv).map(col).collect(), da, db);
                    r.into_iter().map(|r| (k.clone(), r)).collect()
                } else {
                    (0..nv).map(|j| both(&ku, &col(j), da, db)).collect()
                };
                if cols.iter().all(|c| c.0.k == cols[0].0.k) {
                    ku = cols[0].0.clone();
                    pw = (0..ku.n() * nv).map(|x| cols[x % nv].1[x / nv]).collect();
                }
            }
            Surface::Nurbs(Shared::new(NurbsS { ku, kv, pw, rational: n.rational, uclosed: n.uclosed, vclosed: n.vclosed, patches: PatchCache::default() }))
        }
        s => s.clone(),
    }
}
