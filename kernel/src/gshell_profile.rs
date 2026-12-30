//! Moving the wall of an extrusion: the profile's own offset in its plane, extruded again. The
//! offset of a spline is no spline, so it is fitted, over the parameters of the old one: the
//! moved wall has a point of the same parameters straight across from every old point.

use crate::geom::*;

type R<T> = Result<T, String>;

/// The normal of the profile in its plane, on the side of the surface's normal (dc x dir).
fn side(tan: P3, dir: P3) -> P3 {
    unit(cross(tan, dir))
}

/// Signed distance from p to the extrusion of c along the unit direction dir, positive on the
/// side of its normal; past the ends of the profile, to its end tangents.
pub(crate) fn distance(c: &Curve, dir: P3, p: P3) -> f64 {
    let round = c.period();
    let (a, b) = round.map_or_else(|| c.domain(), |t| (0.0, t));
    let q = madd(p, dir, dot(sub(c.at(0.5 * (a + b)), p), dir));
    let t = if matches!(c, Curve::Nurbs(_)) && round.is_none() {
        // (From the points kept with the spline.)
        c.project(q, None)
    } else {
        let mut best = (f64::INFINITY, a);
        for k in 0..=24 {
            let t = a + (b - a) * k as f64 / 24.0;
            let d = dist(c.at(t), q);
            if d < best.0 {
                best = (d, t);
            }
        }
        c.project(q, Some(best.1))
    };
    let (o, tan) = c.d1(t);
    let w = sub(q, o);
    let n = dot(w, side(tan, dir));
    if round.is_some() || t > a && t < b { len(w).copysign(n) } else { n }
}

/// The profile c moved by d along the normals of its extrusion along dir, over [t0, t1].
pub(crate) fn moved(c: &Curve, dir: P3, d: f64, t0: f64, t1: f64, tol: f64) -> R<Curve> {
    // Where the profile may change its law, and its ends or the whole way round.
    let (own, (a, b)) = match c {
        Curve::Nurbs(nb) if !nb.periodic => (nb.kn.distinct().0, nb.kn.domain()),
        Curve::Ellipse { .. } if !crate::budget::env_on!("BZK_NO_SHELL_ELLIPSE") => {
            let q = 0.25 * std::f64::consts::PI;
            (((t0 / q).floor() as i64..=(t1 / q).ceil() as i64).map(|k| k as f64 * q).collect(), (t0, t1))
        }
        Curve::Nurbs(_) => return Err("shell: a closed profile cannot be offset yet".into()),
        _ => return Err("shell: a face of this kind cannot be offset yet".into()),
    };
    if !(t1 > t0) {
        return Err("shell: a closed profile cannot be offset yet".into());
    }
    let all_round = c.period().is_some_and(|p| t1 - t0 > p * (1.0 - 1e-9));
    let (t0, t1) = (t0.max(a), t1.min(b));
    let h = 1e-5 * (t1 - t0);
    // Point and derivative at t, the derivative from inside the knot span [lo, hi].
    let at = |t: f64, lo: f64, hi: f64| -> R<(P3, P3)> {
        let (p, dp) = c.d1(t);
        if dot(dp, dir).abs() > 1e-9 * len(dp) {
            return Err("shell: a slanted profile cannot be offset yet".into());
        }
        // Second derivative by differences, at the ends of the span from within.
        let dd = if t - h < lo || t + h > hi {
            let s = if t - h < lo { h } else { -h };
            mul(sub(sub(mul(c.d1(t + s).1, 4.0), mul(dp, 3.0)), c.d1(t + 2.0 * s).1), 0.5 / s)
        } else {
            mul(sub(c.d1(t + h).1, c.d1(t - h).1), 0.5 / h)
        };
        // n = side(dp) turns as dp does: dn = (dd x dir less its part along n) / |dp|.
        let n = side(dp, dir);
        let m = cross(dd, dir);
        let dn = mul(sub(m, mul(n, dot(m, n))), 1.0 / len(cross(dp, dir)));
        let v = madd(dp, dn, d);
        if dot(v, dp) < 1e-3 * dot(dp, dp) {
            return Err("shell: a curved wall folds when moved".into());
        }
        Ok((madd(p, n, d), v))
    };
    let mut ts: Vec<f64> = vec![t0];
    ts.extend(own.into_iter().filter(|&t| t > t0 + 10.0 * h && t < t1 - 10.0 * h));
    ts.push(t1);
    // Pieces (start, end, their knot span), halved until each follows the offset.
    let mut todo: Vec<[f64; 4]> = ts.windows(2).rev().map(|w| [w[0], w[1], w[0], w[1]]).collect();
    let mut done: Vec<(f64, f64, [(P3, P3); 2])> = Vec::new();
    while let Some([x, y, lo, hi]) = todo.pop() {
        let e = [at(x, lo, hi)?, at(y, lo, hi)?];
        let mut off: f64 = 0.0;
        for s in [0.25, 0.5, 0.75] {
            let q = crate::gbool::hermite3(e[0].0, e[0].1, e[1].0, e[1].1, y - x, s);
            off = off.max(dist(q, at(x + (y - x) * s, lo, hi)?.0));
        }
        if off <= tol {
            done.push((x, y, e));
        } else if done.len() + todo.len() > 2000 || y - x < 10.0 * h {
            return Err("shell: a moved profile needs too many pieces".into());
        } else {
            let m = 0.5 * (x + y);
            todo.push([m, y, lo, hi]);
            todo.push([x, m, lo, hi]);
        }
    }
    let mut poles = vec![done[0].2[0].0];
    let mut knots = vec![t0];
    for (k, (x, y, e)) in done.iter().enumerate() {
        if k > 0 && dist(done[k - 1].2[1].1, e[0].1) > 1e-6 * len(e[0].1) {
            return Err("shell: a profile with a jump in curvature cannot be offset yet".into());
        }
        let h = (y - x) / 3.0;
        poles.push(madd(e[0].0, e[0].1, h));
        poles.push(madd(e[1].0, e[1].1, -h));
        knots.push(*y);
    }
    poles.push(done.last().unwrap().2[1].0);
    let n = knots.len() - 1;
    let mults: Vec<usize> = (0..=n).map(|i| if i == 0 || i == n { 4 } else { 2 }).collect();
    let mut out = Nurbs::new(3, &poles, None, &knots, &mults);
    out.periodic = all_round;
    Ok(Curve::Nurbs(Shared::new(out)))
}

/// The parameter curve on the plane `a` of a moved profile lying in it, over [t0, t1]: piece by
/// piece the same cubic.
pub(crate) fn in_plane(c: &Curve, t0: f64, t1: f64, a: &Ax) -> Option<PCurve> {
    let Curve::Nurbs(n) = c else { return None };
    if n.kn.deg != 3 || n.rational {
        return None;
    }
    let eps = 1e-9 * (t1 - t0);
    let mut knots = vec![t0];
    knots.extend(n.kn.distinct().0.into_iter().filter(|&t| t > t0 + eps && t < t1 - eps));
    knots.push(t1);
    let flat = |p: P3| {
        let q = a.local(p);
        [q[0], q[1]]
    };
    let mut poles = Vec::with_capacity(3 * knots.len() - 2);
    for w in knots.windows(2) {
        let h = (w[1] - w[0]) / 3.0;
        let ((p, dp), (q, dq)) = (c.d1(w[0]), c.d1(w[1]));
        if poles.is_empty() {
            poles.push(flat(p));
        }
        poles.extend([flat(madd(p, dp, h)), flat(madd(q, dq, -h)), flat(q)]);
    }
    Some(PCurve::Spline { knots: knots.into(), poles: poles.into() })
}
