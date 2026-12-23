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

/// How far in the parameter a length goes at an end, at most a quarter of the range.
fn reach(speed: f64, by: f64, range: f64) -> f64 {
    if speed > 0.0 { (by / speed).min(0.25 * range) } else { 0.0 }
}

/// The curve continued by about the length `by` at both ends.
pub(crate) fn curve(c: &Curve, by: f64) -> Curve {
    let Curve::Nurbs(n) = c else { return c.clone() };
    let (a, b) = n.kn.domain();
    if c.period().is_some() || dist(c.at(a), c.at(b)) < 1e-9 * by {
        return c.clone();
    }
    let at = |t: f64| reach(len(c.d1(t).1), by, b - a);
    let (kn, pw) = both(&n.kn, &n.pw, at(a), at(b));
    Curve::Nurbs(Box::new(Nurbs { kn, pw, rational: n.rational, periodic: false, spans: SpanCache::default() }))
}

/// The surface continued by about the length `by` on all sides that end.
pub(crate) fn surface(s: &Surface, by: f64) -> Surface {
    match s {
        Surface::Extrusion(c, d) => Surface::Extrusion(Box::new(curve(c, by)), *d),
        Surface::Revolution(c, o, a) => Surface::Revolution(Box::new(curve(c, by)), *o, *a),
        Surface::Nurbs(n) => {
            let (mut ku, mut kv, mut pw) = (n.ku.clone(), n.kv.clone(), n.pw.clone());
            let ((ua, ub), (va, vb)) = (ku.domain(), kv.domain());
            // The slowest place along a side says how far it must go in the parameter.
            let slow = |f: &dyn Fn(f64) -> f64| (0..=8).map(|i| f(i as f64 / 8.0)).fold(f64::INFINITY, f64::min);
            let su = |u: f64| slow(&|x| len(s.d1(u, va + (vb - va) * x).1));
            let sv = |v: f64| slow(&|x| len(s.d1(ua + (ub - ua) * x, v).2));
            if !n.vclosed {
                let (da, db) = (reach(sv(va), by, vb - va), reach(sv(vb), by, vb - va));
                let nv = kv.n();
                let rows: Vec<(Knots, Vec<[f64; 4]>)> = pw.chunks(nv).map(|r| both(&kv, r, da, db)).collect();
                if rows.iter().all(|r| r.0.k == rows[0].0.k) {
                    kv = rows[0].0.clone();
                    pw = rows.into_iter().flat_map(|r| r.1).collect();
                }
            }
            if !n.uclosed {
                let (da, db) = (reach(su(ua), by, ub - ua), reach(su(ub), by, ub - ua));
                let (nu, nv) = (ku.n(), kv.n());
                let cols: Vec<(Knots, Vec<[f64; 4]>)> = (0..nv).map(|j| both(&ku, &(0..nu).map(|i| pw[i * nv + j]).collect::<Vec<_>>(), da, db)).collect();
                if cols.iter().all(|c| c.0.k == cols[0].0.k) {
                    ku = cols[0].0.clone();
                    pw = (0..nu * nv).map(|x| cols[x % nv].1[x / nv]).collect();
                }
            }
            Surface::Nurbs(Box::new(NurbsS { ku, kv, pw, rational: n.rational, uclosed: n.uclosed, vclosed: n.vclosed, patches: PatchCache::default() }))
        }
        s => s.clone(),
    }
}
