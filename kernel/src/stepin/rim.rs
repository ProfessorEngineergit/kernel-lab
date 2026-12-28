use crate::geom::*;

pub(super) fn fit(
    c: &Curve,
    t0: f64,
    t1: f64,
    s: &Surface,
    tol: f64,
    hint: Option<P2>,
) -> (PCurve, f64) {
    let projected = searched(c, t0, t1, s, tol, hint);
    if projected.1 <= tol
        || !projected.1.is_finite()
        || !matches!(projected.0, PCurve::Spline { .. })
    {
        return projected;
    }
    natural(c, t0, t1, s, tol, &projected.0).unwrap_or(projected)
}

pub(super) fn dense_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_DENSE_DEV").is_none())
}

/// The largest distance between an edge and its parameter curve: at even steps, and at quarters
/// between the knots of both.
pub(super) fn densely(c: &Curve, t0: f64, t1: f64, s: &Surface, pc: &PCurve) -> f64 {
    let mut ks: Vec<f64> = (0..=22).map(|i| t0 + (t1 - t0) * i as f64 / 22.0).collect();
    if let Curve::Nurbs(n) = c {
        ks.extend(n.kn.distinct().0);
    }
    if let PCurve::Spline { knots, .. } = pc {
        ks.extend(knots.iter());
    }
    ks.retain(|t| (t0..=t1).contains(t));
    ks.sort_by(f64::total_cmp);
    ks.dedup();
    let off = |t: f64| {
        let q = pc.at(t);
        dist(c.at(t), s.at(q[0], q[1]))
    };
    ks.windows(2).flat_map(|w| (0..4).map(|i| w[0] + (w[1] - w[0]) * i as f64 / 4.0)).chain([t1]).map(off).fold(0.0, f64::max)
}

/// An arc as a C1 cubic over the same parameter, within 1e-10.
pub(super) fn arc_spline(c: &Curve, t0: f64, t1: f64) -> Curve {
    let r = match c {
        Curve::Circle { r, .. } => *r,
        Curve::Ellipse { a, b, .. } => a.max(*b),
        _ => 1.0,
    };
    // (A cubic through end points and end tangents errs by h^4 / 384 times the fourth derivative.)
    let h = (384.0 * 1e-10 / r).powf(0.25);
    let n = (((t1 - t0) / h).ceil() as usize).clamp(1, 1000);
    let ks: Vec<f64> = (0..=n).map(|i| t0 + (t1 - t0) * i as f64 / n as f64).collect();
    let mut poles = vec![c.at(t0)];
    for w in ks.windows(2) {
        let k = (w[1] - w[0]) / 3.0;
        poles.push(madd(c.at(w[0]), c.d1(w[0]).1, k));
        poles.push(madd(c.at(w[1]), c.d1(w[1]).1, -k));
        poles.push(c.at(w[1]));
    }
    // (Inner points are left out of the C1 form.)
    let poles: Vec<P3> = poles.iter().enumerate().filter(|(i, _)| i % 3 != 0 || *i == 0 || *i == 3 * n).map(|x| *x.1).collect();
    let mut m = vec![2; n + 1];
    (m[0], m[n]) = (4, 4);
    Curve::Nurbs(Shared::new(Nurbs::new(3, &poles, None, &ks, &m)))
}

pub(super) fn loose_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_LOOSE_PC").is_none())
}

fn along_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_ALONG_END").is_none())
}

/// The foot of p on a curve, wherever on it.
fn foot_on(b: &Curve, p: P3) -> f64 {
    let ks = match b {
        Curve::Nurbs(n) => n.kn.distinct().0,
        _ => return b.project(p, None),
    };
    let at = ks.windows(2).flat_map(|w| (0..4).map(|i| w[0] + (w[1] - w[0]) * i as f64 / 4.0)).chain([ks[ks.len() - 1]]);
    let near = at.min_by(|x, y| dist(b.at(*x), p).total_cmp(&dist(b.at(*y), p))).unwrap_or(ks[0]);
    let u = b.project(p, Some(near)).clamp(ks[0], ks[ks.len() - 1]);
    if dist(b.at(u), p) <= dist(b.at(near), p) { u } else { near }
}

/// An edge that follows an end of its spline surface, now inside by the file's error and now beyond:
/// its parameter curve runs on that end, each point at the foot on the end's own curve.
fn along_end(c: &Curve, t0: f64, t1: f64, s: &Surface, tol: f64) -> Option<PCurve> {
    let Surface::Nurbs(ns) = s else { return None };
    let doms = [ns.ku.domain(), ns.kv.domain()];
    let at = |k: f64| t0 + (t1 - t0) * k;
    let mut best: Option<(f64, usize, f64, Curve)> = None;
    for dir in 0..2 {
        for end in [doms[dir].0, doms[dir].1] {
            let Some(b) = super::iso(s, dir, end) else { continue };
            let far = (0..=8).map(|k| { let p = c.at(at(k as f64 / 8.0)); dist(b.at(foot_on(&b, p)), p) }).fold(0.0, f64::max);
            if far <= 1e-2 && best.as_ref().is_none_or(|x| far < x.0) {
                best = Some((far, dir, end, b));
            }
        }
    }
    if std::env::var_os("BZK_DEBUG_PC").is_some() {
        eprintln!("ends meet within {:?}", [0, 1].map(|d| (0..=8).map(|i| { let x = doms[1 - d].0 + (doms[1 - d].1 - doms[1 - d].0) * i as f64 / 8.0; let q = |y: f64| if d == 0 { s.at(y, x) } else { s.at(x, y) }; dist(q(doms[d].0), q(doms[d].1)) }).fold(0.0, f64::max)));
        eprintln!("along an end: {:?}, closed {} {}, domain {doms:?}", best.as_ref().map(|x| (x.0, x.1, x.2)), ns.uclosed, ns.vclosed);
    }
    let (_, dir, end, b) = best?;
    let (lo, hi) = doms[1 - dir];
    let per = hi - lo;
    let closed = if dir == 0 { ns.vclosed } else { ns.uclosed };
    // The foot of c(t), on the turn that goes on from the last one.
    let foot = |t: f64, last: Option<f64>| -> f64 {
        let p = c.at(t);
        let Some(l) = last else { return foot_on(&b, p) };
        let in_dom = if closed { lo + (l - lo).rem_euclid(per) } else { l };
        let mut tries = vec![in_dom];
        if closed && (in_dom - lo).min(hi - in_dom) < 0.1 * per {
            tries.extend([lo, hi]);
        }
        let us = tries.iter().map(|&h| b.project(p, Some(h)).clamp(lo, hi));
        let u = us.min_by(|x, y| dist(b.at(*x), p).total_cmp(&dist(b.at(*y), p))).unwrap_or(l);
        if closed { u + per * ((l - u) / per).round() } else { u }
    };
    let wrapped = |u: f64| if closed && !(lo..=hi).contains(&u) { lo + (u - lo).rem_euclid(per) } else { u };
    let slope = |t: f64, u: f64| -> f64 {
        let (p, d) = c.d1(t);
        let (q, e) = b.d1(wrapped(u));
        let h = 1e-5 * per;
        let (x, y) = (wrapped(u - h).max(lo), wrapped(u + h).min(hi));
        let bend = if y > x { mul(sub(b.d1(y).1, b.d1(x).1), 1.0 / (y - x)) } else { [0.0; 3] };
        let n = dot(e, e) - dot(sub(p, q), bend);
        if n > 0.0 { dot(d, e) / n } else { 0.0 }
    };
    let mut ts: Vec<f64> = (0..=16).map(|k| at(k as f64 / 16.0)).collect();
    if let Curve::Nurbs(n) = c {
        ts.extend(n.kn.distinct().0.into_iter().filter(|&t| t > t0 && t < t1));
    }
    ts.sort_by(f64::total_cmp);
    ts.dedup_by(|a, b| *a - *b < 1e-9 * (t1 - t0));
    // (On a closed end the first point may count from either side; the next one tells.)
    let mut u = foot(ts[0], None);
    if closed && (u - lo).min(hi - u) < 1e-6 * per {
        let next = foot(ts[0] + 1e-2 * (t1 - t0), None);
        u = if next - lo < 0.5 * per { lo } else { hi };
    }
    let mut pts = vec![(ts[0], u, slope(ts[0], u))];
    for &t in &ts[1..] {
        u = foot(t, Some(u));
        pts.push((t, u, slope(t, u)));
    }
    let cubic = |a: &(f64, f64, f64), b: &(f64, f64, f64), x: f64| {
        let h = b.0 - a.0;
        let (y, z) = (1.0 - x, x);
        y * y * y * a.1 + 3.0 * y * y * z * (a.1 + a.2 * h / 3.0) + 3.0 * y * z * z * (b.1 - b.2 * h / 3.0) + z * z * z * b.1
    };
    for round in 0.. {
        let mut out = vec![pts[0]];
        for w in pts.windows(2) {
            let good = [0.25, 0.5, 0.75].iter().all(|&x| {
                let v = cubic(&w[0], &w[1], x);
                let t = w[0].0 + (w[1].0 - w[0].0) * x;
                let f = foot(t, Some(v));
                dist(b.at(wrapped(v)), b.at(wrapped(f))) <= tol
            });
            if !good {
                let t = 0.5 * (w[0].0 + w[1].0);
                let v = foot(t, Some(0.5 * (w[0].1 + w[1].1)));
                out.push((t, v, slope(t, v)));
            }
            out.push(w[1]);
        }
        let done = out.len() == pts.len();
        pts = out;
        if done || round > 12 || pts.len() > 1500 {
            break;
        }
    }
    let point = |x: f64| if dir == 0 { [end, x] } else { [x, end] };
    let mut poles = vec![point(pts[0].1)];
    for w in pts.windows(2) {
        let h = (w[1].0 - w[0].0) / 3.0;
        poles.extend([point(w[0].1 + w[0].2 * h), point(w[1].1 - w[1].2 * h), point(w[1].1)]);
    }
    Some(PCurve::Spline { knots: pts.iter().map(|p| p.0).collect(), poles: poles.into() })
}

/// The projection of an edge that no smooth curve follows closely, as near as it comes: measured on
/// the curve itself, and no use where that is not small beside the edge.
pub(super) fn loosely(c: &Curve, t0: f64, t1: f64, s: &Surface, tol: f64, hint: Option<P2>) -> Option<(PCurve, f64)> {
    let at = |i: usize, n: usize| c.at(t0 + (t1 - t0) * i as f64 / n as f64);
    let length: f64 = (0..32).map(|i| dist(at(i, 32), at(i + 1, 32))).sum();
    let off = |pc: &PCurve| {
        let ks = match pc {
            PCurve::Spline { knots, .. } => knots.to_vec(),
            _ => vec![t0, t1],
        };
        let n = (128 / ks.len()).max(4);
        ks.windows(2).flat_map(|w| (0..=n).map(move |i| w[0] + (w[1] - w[0]) * i as f64 / n as f64)).map(|t| {
            let q = pc.at(t);
            dist(c.at(t), s.at(q[0], q[1]))
        }).fold(0.0, f64::max)
    };
    let mut best: Option<(PCurve, f64)> = None;
    if let Some(pc) = if along_on() { along_end(c, t0, t1, s, tol) } else { None } {
        let d = off(&pc);
        if std::env::var_os("BZK_DEBUG_PC").is_some() {
            if let PCurve::Spline { knots, poles } = &pc {
                eprintln!("along its end: off by {d:e}, {} pieces, {:?} {:?} {:?}", knots.len(), poles[0], poles[poles.len() / 2], poles[poles.len() - 1]);
            }
        }
        if d <= 1e-5 * length {
            return Some((pc, 1.05 * d));
        }
        best = d.is_finite().then_some((pc, d));
    }
    for k in [1e1, 1e2, 1e3, 1e4] {
        for h in [hint, None] {
            let (pc, _) = pcurve(c, t0, t1, s, k * tol, h);
            let d = off(&pc);
            if d.is_finite() && best.as_ref().is_none_or(|b| d < b.1) {
                best = Some((pc, d));
            }
            // (Another start only helps where this one went astray.)
            if d <= 1e-3 * length {
                break;
            }
        }
    }
    if std::env::var_os("BZK_DEBUG_PC").is_some() {
        eprintln!("loosely: {:?} over length {length:e}, off by {:?}", std::mem::discriminant(s), best.as_ref().map(|b| b.1));
    }
    best.filter(|b| b.1 <= (2e-1 * length).min(1e-2)).map(|b| (b.0, 1.05 * b.1))
}

fn search_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_SPAN_SEARCH").is_none())
}

/// The projection of an edge onto its face. On a spline surface that winds many times (the flank
/// of a thread) the search for the first point can end on the wrong turn, and everything after it
/// follows there. A poor result is tried again from a start found on a grid finer than the turns;
/// a useless one also on simpler surfaces, where two sheets may lie closer than the first grid.
fn searched(c: &Curve, t0: f64, t1: f64, s: &Surface, tol: f64, hint: Option<P2>) -> (PCurve, f64) {
    let first = in_parts(c, t0, t1, s, tol, hint);
    let Surface::Nurbs(ns) = s else { return first };
    if first.1 <= 100.0 * tol || !search_on() {
        return first;
    }
    let steps = |k: &Knots| (4 * k.distinct().0.len().saturating_sub(1)).max(8);
    let (mu, mv) = (steps(&ns.ku), steps(&ns.kv));
    if (mu.max(mv) <= 24 && !(first.1 > 1e-2)) || mu * mv > 200_000 {
        return first;
    }
    let ((u0, u1), (v0, v1)) = (ns.ku.domain(), ns.kv.domain());
    let p = c.at(t0 + 1e-3 * (t1 - t0));
    let mut near: Vec<(f64, P2)> = Vec::with_capacity((mu + 1) * (mv + 1));
    for i in 0..=mu {
        for j in 0..=mv {
            let q = [u0 + (u1 - u0) * i as f64 / mu as f64, v0 + (v1 - v0) * j as f64 / mv as f64];
            near.push((dist(s.at(q[0], q[1]), p), q));
        }
    }
    if near.len() > 16 {
        near.select_nth_unstable_by(15, |a, b| a.0.total_cmp(&b.0));
        near.truncate(16);
    }
    near.sort_by(|a, b| a.0.total_cmp(&b.0));
    // The closest grid point may lie on the wrong sheet; the foot from each of a few tells.
    let foot = near.iter().map(|x| s.invert(p, Some(x.1))).map(|q| (dist(s.at(q[0], q[1]), p), q));
    let Some(best) = foot.min_by(|a, b| a.0.total_cmp(&b.0)) else { return first };
    let again = in_parts(c, t0, t1, s, tol, Some(best.1));
    if again.1 < 0.5 * first.1 { again } else { first }
}

fn coarse_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_COARSE_PC").is_none())
}

/// A fit given up as too far from the projection, judged against the file's own error: an edge
/// that lies off its face by h may run past the surface's end by as much, and its projection
/// then has a corner there that no smooth piece follows. An error of a hundredth of h changes
/// nothing; the edge's distance is measured on the parameter curve itself.
fn coarse(c: &Curve, t1: f64, s: &Surface, tol: f64, fit: (PCurve, f64)) -> (PCurve, f64) {
    if fit.1.is_finite() || !coarse_on() {
        return fit;
    }
    let PCurve::Spline { knots, .. } = &fit.0 else { return fit };
    let (mut err, mut dev) = (0f64, 0f64);
    for w in knots.windows(2) {
        for k in 0..4 {
            let t = w[0] + (w[1] - w[0]) * k as f64 / 4.0;
            let p = c.at(t);
            let (q, e) = s.fit_at(p, fit.0.at(t), tol);
            err = err.max(e);
            dev = dev.max(dist(q, p));
        }
    }
    let q = fit.0.at(t1);
    dev = dev.max(dist(c.at(t1), s.at(q[0], q[1])));
    // Past a hundredth of a unit the curve is not this face's edge.
    if err <= 1e-2 * dev && dev <= 1e-2 { (fit.0, dev) } else { fit }
}

fn part_tol_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_PART_TOL").is_none())
}

/// The projection of an edge; a long one (a helix of many turns) that needs more pieces than one
/// fit may have is fitted in several parts, each starting where the last one ended.
fn in_parts(c: &Curve, t0: f64, t1: f64, s: &Surface, tol: f64, hint: Option<P2>) -> (PCurve, f64) {
    let whole = coarse(c, t1, s, tol, pcurve(c, t0, t1, s, tol, hint));
    let Curve::Nurbs(nb) = c else { return whole };
    let full = |pc: &PCurve| matches!(pc, PCurve::Spline { knots, .. } if knots.len() > 2000);
    if whole.1.is_finite() || !full(&whole.0) || !search_on() {
        return whole;
    }
    let ks: Vec<f64> = nb.kn.distinct().0.into_iter().filter(|&t| t > t0 && t < t1).collect();
    let mut at = vec![t0];
    at.extend(ks.chunks(24).skip(1).map(|k| k[0]));
    at.push(t1);
    if at.len() < 3 || at.len() > 400 {
        return whole;
    }
    let (mut knots, mut poles): (Vec<f64>, Vec<P2>) = (vec![t0], Vec::new());
    let (mut h, mut dev) = (hint, 0f64);
    let mut tol = tol;
    for w in at.windows(2) {
        let (mut pc, mut d) = pcurve(c, w[0], w[1], s, tol, h);
        // An edge far off its face sways along it: followed to a hundredth of what it is off, or
        // thousands of pieces would copy the file's noise.
        if d.is_finite() && d > 200.0 * tol && matches!(&pc, PCurve::Spline { knots, .. } if knots.len() > 200) && part_tol_on() {
            let r = pcurve(c, w[0], w[1], s, 1e-2 * d, h);
            if r.1.is_finite() && r.1 <= 1.05 * d {
                (tol, (pc, d)) = (1e-2 * d, r);
            }
        }
        if !d.is_finite() {
            return whole;
        }
        dev = dev.max(d);
        h = Some(pc.at(w[1]));
        let (k, p) = match pc {
            PCurve::Spline { knots, poles } => (knots.to_vec(), poles.to_vec()),
            line => (vec![w[0], w[1]], (0..4).map(|i| line.at(w[0] + (w[1] - w[0]) * i as f64 / 3.0)).collect()),
        };
        // Both parts found the shared point; they must agree on the turn as well.
        if let Some(&e) = poles.last() {
            if dist(s.at(e[0], e[1]), s.at(p[0][0], p[0][1])) > 1e-9 || (e[0] - p[0][0]).abs() + (e[1] - p[0][1]).abs() > 1e-6 {
                return whole;
            }
            poles.pop();
        }
        knots.extend(&k[1..]);
        poles.extend(p);
        // Still more: no edge of a face, but the noise of one. A looser fit does it better.
        if knots.len() > 20_000 && part_tol_on() {
            return whole;
        }
    }
    (PCurve::Spline { knots: knots.into(), poles: poles.into() }, dev)
}

/// A separately fitted STEP rim may have more spans than its supporting
/// surface. If the edge interpolates the natural boundary at every surface
/// knot, projecting the intervening points can introduce a ripple.
fn natural(
    c: &Curve,
    t0: f64,
    t1: f64,
    s: &Surface,
    tol: f64,
    pc: &PCurve,
) -> Option<(PCurve, f64)> {
    let (Curve::Nurbs(edge), Surface::Nurbs(face)) = (c, s) else {
        return None;
    };
    if edge.rational || face.rational || edge.periodic || edge.kn.deg > 3 || !(t1 > t0) {
        return None;
    }
    let dir = match (face.uclosed, face.vclosed) {
        (true, false) => 0,
        (false, true) => 1,
        _ => return None,
    };
    let other = 1 - dir;
    let ks = [&face.ku, &face.kv];
    if ks[dir].deg > 3 {
        return None;
    }
    let (lo, hi) = ks[other].domain();
    let (a, b) = (pc.at(t0), pc.at(t1));
    let end = [lo, hi].into_iter().find(|&v| {
        [a, b]
            .iter()
            .all(|q| (q[other] - v).abs() <= 1e-10 * (hi - lo))
    })?;
    let (u0, u1) = (a[dir], b[dir]);
    let (l, r) = ks[dir].domain();
    let eps = (r - l) * 1e-10;
    if u0.min(u1) < l - eps || u0.max(u1) > r + eps || (u1 - u0).abs() <= eps {
        return None;
    }
    let mut origin = [end; 2];
    let mut d = [0.; 2];
    d[dir] = (u1 - u0) / (t1 - t0);
    origin[dir] = u0 - d[dir] * t0;
    let line = PCurve::Line { o: origin, d };
    let delta = |t: f64| {
        let [u, v] = line.at(t);
        sub(c.at(t), s.at(u, v))
    };
    let mut surface: Vec<_> = ks[dir]
        .distinct()
        .0
        .into_iter()
        .filter(|&u| u >= u0.min(u1) - eps && u <= u0.max(u1) + eps)
        .collect();
    if surface.len() < 4
        || (surface[0] - u0.min(u1)).abs() > eps
        || (surface.last()? - u0.max(u1)).abs() > eps
    {
        return None;
    }
    let knots: Vec<_> = edge
        .kn
        .distinct()
        .0
        .into_iter()
        .filter(|&t| t >= t0 && t <= t1)
        .collect();
    if knots.len() <= surface.len() || *knots.first()? != t0 || *knots.last()? != t1 {
        return None;
    }
    let mut bound = 0f64;
    let mut start = 0;
    if u1 < u0 {
        surface.reverse();
    }
    for u in surface {
        let j = start
            + knots[start..]
                .iter()
                .position(|&t| (line.at(t)[dir] - u).abs() <= eps)?;
        if len(delta(knots[j])) > tol {
            return None;
        }
        if j > start {
            let chord = dist(c.at(knots[start]), c.at(knots[j]));
            for pair in knots[start..=j].windows(2) {
                // Shorter intervals tighten the convex hull without changing
                // the maximum allowed error of 0.01% of the surface chord.
                let h = (pair[1] - pair[0]) / 4.;
                let err = (0..4)
                    .map(|i| {
                        let t = pair[0] + h * i as f64;
                        cubic_bound(&delta, t, t + h)
                    })
                    .fold(0., f64::max);
                if !(err <= 1e-4 * chord) {
                    return None;
                }
                bound = bound.max(err);
            }
        }
        start = j;
    }
    (start == knots.len() - 1).then_some((line, bound))
}

/// The difference of two non-rational cubics is cubic. Its Bernstein
/// control vectors enclose the entire span, including the extrema.
fn cubic_bound(f: &impl Fn(f64) -> P3, a: f64, b: f64) -> f64 {
    let h = (b - a) / 3.;
    let (p, q, r, s) = (f(a), f(a + h), f(b - h), f(b));
    let inner = |a, b, c, d| {
        mul(
            add(sub(mul(b, 18.), mul(c, 9.)), sub(mul(d, 2.), mul(a, 5.))),
            1. / 6.,
        )
    };
    len(p)
        .max(len(s))
        .max(len(inner(p, q, r, s)))
        .max(len(inner(s, r, q, p)))
}

#[cfg(test)]
mod tests {
    use super::*;

    // A closed ruled surface with four quadratic spans. The edge covers
    // three of them and has an extra knot halfway through each span.
    fn example(offset: f64, miss_knot: bool) -> (Surface, Curve) {
        let ring = [
            [10., 0.],
            [10., 10.],
            [0., 10.],
            [-10., 10.],
            [-10., 0.],
            [-10., -10.],
            [0., -10.],
            [10., -10.],
            [10., 0.],
        ];
        let poles = ring
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0., 1.], [x, y, 10., 1.]])
            .collect();
        let s = Surface::Nurbs(Shared::new(NurbsS::new(
            Knots::from_mults(2, &[0., 1., 2., 3., 4.], &[3, 2, 2, 2, 3]),
            Knots::from_mults(1, &[0., 1.], &[2, 2]),
            poles,
            false,
            1e-7,
        )));
        let mut points = vec![s.at(0., 1.)];
        for i in 0..6 {
            let u = i as f64 / 2.;
            let (p, du, _) = s.d1(u, 1.);
            let mut mid = madd(p, du, 0.25);
            mid[0] += offset;
            points.push(mid);
            points.push(s.at(u + 0.5, 1.));
        }
        if miss_knot {
            points[4][1] += offset;
        }
        let c = Curve::Nurbs(Shared::new(Nurbs::new(
            2,
            &points,
            None,
            &[0., 1., 2., 3., 4., 5., 6.],
            &[3, 2, 2, 2, 2, 2, 3],
        )));
        (s, c)
    }

    #[test]
    fn refined_rim_preserves_the_natural_parameter_boundary() {
        let (s, c) = example(2e-5, false);
        let (pc, dev) = fit(&c, 0., 6., &s, 1e-7, None);
        for i in 0..=96 {
            let t = i as f64 / 16.;
            let [u, v] = pc.at(t);
            assert!(
                (u - t / 2.).abs() < 1e-10 && (v - 1.).abs() < 1e-10,
                "{u} {v} at {t}"
            );
            assert!(dist(c.at(t), s.at(u, v)) <= dev + 1e-10);
        }
    }

    #[test]
    fn large_intermediate_errors_keep_the_fitted_trim() {
        let (s, c) = example(0.01, false);
        let (pc, _) = fit(&c, 0., 6., &s, 1e-7, None);
        assert!(matches!(pc, PCurve::Spline { .. }));
    }

    #[test]
    fn a_missed_surface_knot_prevents_replacing_the_projection() {
        let (s, c) = example(2e-5, true);
        let (pc, _) = fit(&c, 0., 6., &s, 1e-7, None);
        assert!(matches!(pc, PCurve::Spline { .. }));
    }

    // An edge that sways about the end of its surface, by less than the files allow and more often
    // than a projection can follow.
    #[test]
    fn an_edge_that_sways_about_the_end_runs_on_it() {
        let grid = |x: f64, y: f64| [x, y, 0.02 * x * x + 0.05 * y, 1.0];
        let k = [0.0, 10.0 / 3.0, 20.0 / 3.0, 10.0];
        let pw = k.iter().flat_map(|&x| k.map(|y| grid(x, y))).collect();
        let ks = || Knots::from_mults(3, &[0., 1.], &[4, 4]);
        let s = Surface::Nurbs(Shared::new(NurbsS::new(ks(), ks(), pw, false, 1e-7)));
        let points: Vec<P3> = (0..=120).map(|i| {
            let u = i as f64 / 120.0;
            let (p, _, sv) = s.d1(u, 1.0);
            madd(p, unit(sv), if i % 2 == 0 { 1e-4 } else { -1e-4 })
        }).collect();
        let n = points.len();
        let mut m = vec![1; n - 2];
        (m[0], m[n - 3]) = (4, 4);
        let knots: Vec<f64> = (0..n - 2).map(|i| i as f64).collect();
        let c = Curve::Nurbs(Shared::new(Nurbs::new(3, &points, None, &knots, &m)));
        let end = (n - 3) as f64;
        let (pc, dev) = loosely(&c, 0.0, end, &s, 1e-7, None).unwrap();
        assert!(dev < 1.1e-4, "{dev}");
        for i in 0..=1000 {
            let t = end * i as f64 / 1000.0;
            let [u, v] = pc.at(t);
            assert!((v - 1.0).abs() < 1e-12 && dist(s.at(u, v), c.at(t)) <= dev, "{u} {v} at {t}: {}", dist(s.at(u, v), c.at(t)));
        }
    }
}
