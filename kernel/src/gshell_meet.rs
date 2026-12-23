//! Where two moved walls of a shell meet, as whole curves: lines, circles and ellipses of the
//! elementary surfaces, whatever their faces' boundaries. Two surfaces round one axis are two
//! lines or circles in the half plane beside it, so their common circles are the points where
//! those profiles cross.

use crate::geom::*;
use std::f64::consts::TAU;

/// The common curves of two surfaces.
pub(crate) enum Meets {
    Curves(Vec<Curve>),
    /// They have no closed form here.
    Open,
}

/// A profile beside an axis, in (distance from it, height along it).
enum Prof {
    /// A point and a unit direction.
    Line(P2, P2),
    Circle(P2, f64),
}

fn normal(a: &Ax) -> P3 {
    unit(cross(a.x, a.y))
}

/// The profile of s round the axis (o, z), where it turns round it.
fn profile(s: &Surface, o: P3, z: P3, tau: f64) -> Option<Prof> {
    let on_axis = |p: P3| {
        let w = sub(p, o);
        let h = dot(w, z);
        (len(sub(w, mul(z, h))) < tau).then_some(h)
    };
    let along = |a: &Ax| (len(cross(a.z, z)) < 1e-10).then(|| dot(a.z, z).signum());
    Some(match s {
        Surface::Plane(a) => {
            if len(cross(normal(a), z)) > 1e-10 {
                return None;
            }
            Prof::Line([0.0, dot(sub(a.o, o), z)], [1.0, 0.0])
        }
        Surface::Cyl(a, r) => {
            along(a)?;
            on_axis(a.o)?;
            Prof::Line([*r, 0.0], [0.0, 1.0])
        }
        Surface::Cone(a, r, ang) => {
            let (s, h) = (along(a)?, on_axis(a.o)?);
            Prof::Line([*r, h], [ang.sin(), s * ang.cos()])
        }
        Surface::Sphere(a, r) => Prof::Circle([0.0, on_axis(a.o)?], *r),
        Surface::Torus(a, rr, r) => {
            along(a)?;
            Prof::Circle([*rr, on_axis(a.o)?], *r)
        }
        _ => return None,
    })
}

/// The points where two profiles cross; none where they only touch (within tau).
fn crossings(a: &Prof, b: &Prof, tau: f64) -> Vec<P2> {
    let d2 = |p: P2, q: P2| p[0] * q[0] + p[1] * q[1];
    match (a, b) {
        (Prof::Line(p, d), Prof::Line(q, e)) => {
            let det = d[0] * e[1] - d[1] * e[0];
            if det.abs() < 1e-10 {
                return vec![];
            }
            let w = [q[0] - p[0], q[1] - p[1]];
            let s = (w[0] * e[1] - w[1] * e[0]) / det;
            vec![[p[0] + d[0] * s, p[1] + d[1] * s]]
        }
        (Prof::Line(p, d), Prof::Circle(c, r)) | (Prof::Circle(c, r), Prof::Line(p, d)) => {
            let w = [c[0] - p[0], c[1] - p[1]];
            let s = d2(w, *d);
            let m = [p[0] + d[0] * s, p[1] + d[1] * s];
            let h = (c[0] - m[0]).hypot(c[1] - m[1]);
            if h > r - tau {
                return vec![];
            }
            let x = (r * r - h * h).sqrt();
            [x, -x].map(|x| [m[0] + d[0] * x, m[1] + d[1] * x]).to_vec()
        }
        (Prof::Circle(c, r), Prof::Circle(e, q)) => {
            let w = [e[0] - c[0], e[1] - c[1]];
            let d = w[0].hypot(w[1]);
            if d > r + q - tau || d < (r - q).abs() + tau || d < tau {
                return vec![];
            }
            let x = (d * d + r * r - q * q) / (2.0 * d);
            let y = (r * r - x * x).max(0.0).sqrt();
            let u = [w[0] / d, w[1] / d];
            [y, -y].map(|y| [c[0] + u[0] * x - u[1] * y, c[1] + u[1] * x + u[0] * y]).to_vec()
        }
    }
}

/// The curves the two surfaces have in common. Where they only touch there is none.
pub(crate) fn meet(sa: &Surface, sb: &Surface, tau: f64) -> Meets {
    use Surface::*;
    let axis = |s: &Surface| match s {
        Cyl(a, _) | Cone(a, _, _) | Torus(a, _, _) => Some((a.o, a.z, a.x)),
        _ => None,
    };
    // Round one axis: that of either, through a sphere's centre along the plane's normal, or
    // through two centres.
    let common = axis(sa).or(axis(sb)).or(match (sa, sb) {
        (Sphere(a, _), Plane(p)) | (Plane(p), Sphere(a, _)) => Some((a.o, normal(p), p.x)),
        (Sphere(a, _), Sphere(b, _)) if dist(a.o, b.o) > tau => {
            let z = unit(sub(b.o, a.o));
            Some((a.o, z, Ax::new(a.o, z, None).x))
        }
        (Sphere(..), Sphere(..)) => return Meets::Curves(vec![]),
        _ => None,
    });
    if let Some((o, z, x)) = common {
        if let (Some(a), Some(b)) = (profile(sa, o, z, tau), profile(sb, o, z, tau)) {
            let at = crossings(&a, &b, tau).into_iter().filter(|q| q[0] > tau);
            return Meets::Curves(at.map(|q| Curve::Circle { ax: Ax::new(madd(o, z, q[1]), z, Some(x)), r: q[0] }).collect());
        }
    }
    match (sa, sb) {
        (Plane(p), Plane(q)) => {
            let (np, nq) = (normal(p), normal(q));
            let d = cross(np, nq);
            let s = len(d);
            if s < 1e-9 {
                return Meets::Curves(vec![]);
            }
            let w = sub(q.o, p.o);
            // From p's origin within p to the other plane.
            let e = unit(sub(nq, mul(np, dot(nq, np))));
            let o = madd(p.o, e, dot(w, nq) / dot(e, nq));
            Meets::Curves(vec![Curve::Line { p: o, d: mul(d, 1.0 / s) }])
        }
        (Plane(p), Cyl(a, r)) | (Cyl(a, r), Plane(p)) => {
            let n = normal(p);
            let c = dot(n, a.z);
            let m = unit(cross(a.z, n));
            if c.abs() < 1e-10 {
                let d = dot(sub(a.o, p.o), n);
                if d.abs() > r - tau {
                    return Meets::Curves(vec![]);
                }
                let f = madd(a.o, n, -d);
                let w = (r * r - d * d).sqrt();
                return Meets::Curves(vec![Curve::Line { p: madd(f, m, w), d: a.z }, Curve::Line { p: madd(f, m, -w), d: a.z }]);
            }
            if c.abs() < 1e-3 {
                return Meets::Open;
            }
            let o = madd(a.o, a.z, dot(sub(p.o, a.o), n) / c);
            let x = cross(n, m);
            Meets::Curves(vec![Curve::Ellipse { ax: Ax { o, z: n, x, y: cross(n, x) }, a: r / c.abs(), b: *r }])
        }
        // A plane that holds the axis cuts out the profile and its mirror image.
        (Plane(p), Cone(a, r, ang)) | (Cone(a, r, ang), Plane(p)) => {
            let n = normal(p);
            if dot(n, a.z).abs() > 1e-10 || dot(sub(a.o, p.o), n).abs() > tau {
                return Meets::Open;
            }
            let m = unit(cross(a.z, n));
            let line = |m: P3| Curve::Line { p: madd(a.o, m, *r), d: add(mul(m, ang.sin()), mul(a.z, ang.cos())) };
            Meets::Curves(vec![line(m), line(mul(m, -1.0))])
        }
        (Plane(p), Torus(a, rr, r)) | (Torus(a, rr, r), Plane(p)) => {
            let n = normal(p);
            if dot(n, a.z).abs() > 1e-10 || dot(sub(a.o, p.o), n).abs() > tau {
                return Meets::Open;
            }
            let m = unit(cross(a.z, n));
            Meets::Curves([m, mul(m, -1.0)].map(|m| Curve::Circle { ax: Ax::new(madd(a.o, m, *rr), n, Some(m)), r: *r }).to_vec())
        }
        (Cyl(a, r), Cyl(b, q)) => {
            let w = cross(a.z, b.z);
            let v = sub(b.o, a.o);
            if len(w) < 1e-10 {
                let v = sub(v, mul(a.z, dot(v, a.z)));
                let d = len(v);
                if d > r + q - tau || d < (r - q).abs() + tau {
                    return Meets::Curves(vec![]);
                }
                let n = mul(v, 1.0 / d);
                let x = (d * d + r * r - q * q) / (2.0 * d);
                let y = (r * r - x * x).max(0.0).sqrt();
                let m = cross(a.z, n);
                let f = madd(a.o, n, x);
                return Meets::Curves(vec![Curve::Line { p: madd(f, m, y), d: a.z }, Curve::Line { p: madd(f, m, -y), d: a.z }]);
            }
            // Of one radius on axes that cross: two ellipses in the planes halfway between.
            let w = unit(w);
            if (r - q).abs() > tau || dot(v, w).abs() > tau {
                return Meets::Open;
            }
            let nb = cross(b.z, w);
            let o = madd(a.o, a.z, dot(v, nb) / dot(a.z, nb));
            let (s, d) = (add(a.z, b.z), sub(a.z, b.z));
            let one = |n: P3, x: P3| Curve::Ellipse { ax: Ax::new(o, n, Some(x)), a: 2.0 * r / len(n), b: *r };
            Meets::Curves(vec![one(d, s), one(s, d)])
        }
        _ => Meets::Open,
    }
}

/// Parameters in [a, b] where f vanishes, its touches of zero (within tau) included; none where
/// it vanishes everywhere. f changes by at most `speed` per unit of its parameter.
pub(crate) fn zeros(f: &dyn Fn(f64) -> f64, a: f64, b: f64, n: usize, tau: f64, speed: f64) -> Vec<f64> {
    // A closed curve often starts at a zero (a seam): sampled from elsewhere.
    let closed = (b - a - TAU).abs() < 1e-12;
    let start = a;
    let (a, b) = if closed { (a + 0.0371, b + 0.0371) } else { (a, b) };
    let at = |k: usize| a + (b - a) * k as f64 / n as f64;
    let reach = 1.001 * speed * (b - a) / n as f64;
    // Where a sample is farther from zero than its neighbours are from it, they need no look.
    let mut v = vec![0.0; n + 1];
    for k in (0..=n).step_by(9) {
        let (lo, hi) = (k, (k + 8).min(n));
        let m = (lo + hi) / 2;
        let x = f(at(m));
        let far = x.abs() > reach * (hi - m).max(m - lo) as f64 + tau;
        for i in lo..=hi {
            v[i] = if far || i == m { x } else { f(at(i)) };
        }
    }
    let mut out = Vec::new();
    // Zero all along: no crossing.
    if v.iter().all(|x| x.abs() < tau) {
        return out;
    }
    let between = |mut x: f64, mut y: f64, fx: f64| {
        for _ in 0..100 {
            let m = 0.5 * (x + y);
            if m == x || m == y {
                break;
            }
            if (f(m) > 0.0) == (fx > 0.0) { x = m } else { y = m }
        }
        0.5 * (x + y)
    };
    for k in 0..n {
        if v[k] == 0.0 {
            out.push(at(k));
        } else if v[k] * v[k + 1] < 0.0 {
            out.push(between(at(k), at(k + 1), v[k]));
        }
    }
    if v[n] == 0.0 {
        out.push(at(n));
    }
    // Between samples of one sign the value may dip to zero, or through it and back.
    for k in 0..=n {
        let (p, q) = match (k, closed) {
            (0, true) => (v[n - 1], v[1]),
            (0, false) => (f64::INFINITY, v[1]),
            (x, true) if x == n => continue,
            (x, false) if x == n => (v[n - 1], f64::INFINITY),
            _ => (v[k - 1], v[k + 1]),
        };
        let s = v[k].signum();
        if v[k] == 0.0 || v[k].abs() > reach + tau || p * s <= 0.0 || q * s <= 0.0 || v[k].abs() > p.abs() || v[k].abs() > q.abs() {
            continue;
        }
        let h = (b - a) / n as f64;
        let (mut x, mut y) = (at(k) - h, at(k) + h);
        if !closed {
            (x, y) = (x.max(a), y.min(b));
        }
        let g = |t: f64| f(t) * s;
        for _ in 0..80 {
            let (m0, m1) = (x + (y - x) * 0.382, x + (y - x) * 0.618);
            if g(m0) < g(m1) { y = m1 } else { x = m0 }
        }
        let m = 0.5 * (x + y);
        let gm = g(m);
        if gm < 0.0 {
            let (lo, hi) = ((at(k) - h).max(if closed { f64::NEG_INFINITY } else { a }), (at(k) + h).min(if closed { f64::INFINITY } else { b }));
            out.push(between(lo, m, f(lo)));
            out.push(between(m, hi, f(m)));
        } else if gm < tau {
            out.push(m);
        }
    }
    if closed {
        out.iter_mut().for_each(|t| *t = (*t - start).rem_euclid(TAU) + start);
    }
    out
}

/// A traced common curve: over [0, end], with its parameter curves on both surfaces.
pub(crate) struct Traced {
    pub c: Curve,
    pub end: f64,
    pub pcs: [PCurve; 2],
    pub closed: bool,
    /// How far it strays from them.
    pub dev: f64,
}

/// The surface's parameters over the part of space in the box: ranges, and whether each goes
/// round.
fn range(s: &Surface, bx: &[P3; 2]) -> [(f64, f64, bool); 2] {
    let corners = (0..8).map(|k| [0, 1, 2].map(|i| bx[(k >> i) & 1][i]));
    let span = |f: &dyn Fn(P3) -> f64| corners.clone().map(|p| f(p)).fold((f64::INFINITY, f64::NEG_INFINITY), |m, x| (m.0.min(x), m.1.max(x)));
    let round = (0.0, TAU, true);
    let straight = |x: (f64, f64)| (x.0, x.1, false);
    match s {
        Surface::Plane(a) => [straight(span(&|p| a.local(p)[0])), straight(span(&|p| a.local(p)[1]))],
        Surface::Cyl(a, _) => [round, straight(span(&|p| a.local(p)[2]))],
        Surface::Cone(a, r, ang) => {
            // On its own side of the apex.
            let (lo, hi) = span(&|p| a.local(p)[2] / ang.cos());
            let apex = -r / ang.sin();
            [round, if ang.sin() > 0.0 { (lo.max(apex), hi, false) } else { (lo, hi.min(apex), false) }]
        }
        Surface::Torus(..) => [round, round],
        _ => [round, (-0.25 * TAU, 0.25 * TAU, false)],
    }
}

/// The common curves of two elementary surfaces within a box, where they have no closed form: the
/// zero lines of the distance from b in a's parameters, followed from cell to cell of a grid. None
/// where they nearly touch or the lines do not come out clear. Stretches all of whose points are
/// `dead` (no use, nor anything within the given distance of them) are left out.
pub(crate) fn trace(a: &Surface, b: &Surface, bx: &[P3; 2], tol: f64, scale: f64, dead: &dyn Fn(P3, f64) -> bool) -> Option<Vec<Traced>> {
    use crate::gshell::sdist;
    let [(u0, u1, ur), (v0, v1, vr)] = range(a, bx);
    if !(u1 - u0 > tol && v1 - v0 > tol) {
        return Some(vec![]);
    }
    let speed = |s: &Surface| match s {
        Surface::Cyl(_, r) | Surface::Sphere(_, r) => (*r, *r),
        Surface::Torus(_, rr, r) => (rr + r, *r),
        _ => (1.0, 1.0),
    };
    let ru = if let Surface::Cone(_, r, ang) = a { (r + v0 * ang.sin()).abs().max((r + v1 * ang.sin()).abs()) } else { speed(a).0 };
    let rv = if matches!(a, Surface::Torus(..) | Surface::Sphere(..)) { speed(a).1 } else { 1.0 };
    // Cells a small part of the finer surface's size.
    let size = match b {
        Surface::Cyl(_, r) | Surface::Sphere(_, r) | Surface::Torus(_, _, r) => *r,
        _ => f64::INFINITY,
    };
    let lu = (u1 - u0) * ru;
    let lv = (v1 - v0) * rv;
    let count = |l: f64| ((l / (0.15 * size.min(lu).min(lv.max(0.01 * lu)))).ceil()).clamp(48.0, 400.0) as usize;
    let (nu, nv) = (count(lu), count(lv));
    let f = |u: f64, v: f64| sdist(b, a.at(u, v)).unwrap();
    // The grid starts off the round surfaces' own zero, where edges like to lie.
    let (u0, u1) = if ur { (u0 + 0.0123, u1 + 0.0123) } else { (u0, u1) };
    let (v0, v1) = if vr { (v0 + 0.0171, v1 + 0.0171) } else { (v0, v1) };
    let uv = |i: usize, j: usize| [u0 + (u1 - u0) * i as f64 / nu as f64, v0 + (v1 - v0) * j as f64 / nv as f64];
    let mut val = vec![0.0; (nu + 1) * (nv + 1)];
    let at = |i: usize, j: usize| i * (nv + 1) + j;
    // Whole blocks of the grid lie farther from b than they are wide.
    let (du, dv) = (1.001 * ru * (u1 - u0) / nu as f64, 1.001 * rv * (v1 - v0) / nv as f64);
    for bi in (0..=nu).step_by(9) {
        for bj in (0..=nv).step_by(9) {
            let (ei, ej) = ((bi + 8).min(nu), (bj + 8).min(nv));
            let (mi, mj) = ((bi + ei) / 2, (bj + ej) / 2);
            let q = uv(mi, mj);
            let x = f(q[0], q[1]);
            let far = x.abs() > (ei - mi).max(mi - bi) as f64 * du + (ej - mj).max(mj - bj) as f64 * dv + tol;
            for i in bi..=ei {
                for j in bj..=ej {
                    val[at(i, j)] = if far { x } else { let q = uv(i, j); f(q[0], q[1]) };
                }
            }
        }
    }
    for i in 0..=nu {
        for j in 0..=nv {
            let (x, y) = (if ur { i % nu } else { i }, if vr { j % nv } else { j });
            val[at(i, j)] = val[at(x, y)];
        }
    }
    let up = |i: usize, j: usize| val[at(i, j)] > 0.0;
    // Crossed grid lines: (first parameter's line?, i, j).
    type Key = (bool, usize, usize);
    let key = |k: Key| -> Key {
        let (d, i, j) = k;
        (d, if ur { i % nu } else { i }, if vr { j % nv } else { j })
    };
    let mut links: std::collections::BTreeMap<Key, Vec<Key>> = Default::default();
    for i in 0..nu {
        for j in 0..nv {
            let c = [up(i, j), up(i + 1, j), up(i + 1, j + 1), up(i, j + 1)];
            let sides: [Key; 4] = [(true, i, j), (false, i + 1, j), (true, i, j + 1), (false, i, j)];
            let hit: Vec<usize> = (0..4).filter(|&k| c[k] != c[(k + 1) % 4]).collect();
            let mut link = |x: usize, y: usize| {
                let (x, y) = (key(sides[x]), key(sides[y]));
                links.entry(x).or_default().push(y);
                links.entry(y).or_default().push(x);
            };
            match hit.as_slice() {
                [] => {}
                &[x, y] => link(x, y),
                _ => {
                    // The middle tells which corners go together.
                    let q = [0.5 * (uv(i, j)[0] + uv(i + 1, j)[0]), 0.5 * (uv(i, j)[1] + uv(i, j + 1)[1])];
                    if (f(q[0], q[1]) > 0.0) == c[0] {
                        link(0, 1);
                        link(2, 3);
                    } else {
                        link(3, 0);
                        link(1, 2);
                    }
                }
            }
        }
    }
    if links.values().any(|l| l.is_empty() || l.len() > 2) {
        return None;
    }
    let point = |k: Key| -> P2 {
        let (d, i, j) = k;
        let (p, q) = (uv(i, j), if d { uv(i + 1, j) } else { uv(i, j + 1) });
        let g = |t: f64| f(p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t);
        let s = g(0.0) > 0.0;
        let (mut x, mut y) = (0.0, 1.0);
        for _ in 0..60 {
            let m = 0.5 * (x + y);
            if (g(m) > 0.0) == s { x = m } else { y = m }
        }
        let m = 0.5 * (x + y);
        [p[0] + (q[0] - p[0]) * m, p[1] + (q[1] - p[1]) * m]
    };
    let mut done: std::collections::BTreeSet<Key> = Default::default();
    let mut out = Vec::new();
    // Lines that leave the range first, from their ends; then the closed ones.
    let starts: Vec<Key> = links.iter().filter(|x| x.1.len() == 1).map(|x| *x.0).chain(links.keys().copied()).collect();
    for s in starts {
        if done.contains(&s) {
            continue;
        }
        let closed = links[&s].len() == 2;
        let mut run = vec![s];
        done.insert(s);
        let mut last = s;
        while let Some(&n) = links[&last].iter().find(|n| !done.contains(n)) {
            done.insert(n);
            run.push(n);
            last = n;
        }
        if closed {
            run.push(s);
        }
        let mut xs: Vec<crate::gbool::XS> = Vec::with_capacity(run.len());
        for &k in &run {
            let mut q = point(k);
            let last = xs.last().copied();
            if let Some(l) = &last {
                for (i, r) in [ur, vr].into_iter().enumerate() {
                    if r {
                        q[i] += TAU * ((l.ua[i] - q[i]) / TAU).round();
                    }
                }
            }
            let p = a.at(q[0], q[1]);
            if last.is_some_and(|l| dist(l.p, p) < 10.0 * tol) {
                continue;
            }
            let ub = b.invert(p, last.map(|l| l.ub));
            xs.push(crate::gbool::XS { p, ua: q, ub, d: [0.0; 3] });
        }
        if xs.len() < 3 {
            continue;
        }
        let n = xs.len();
        let step = |k: usize| {
            let q = |i: usize| dist(xs[i].p, xs[k].p);
            q(k.saturating_sub(1)).max(q((k + 1).min(n - 1)))
        };
        let off: Vec<bool> = (0..n).map(|k| dead(xs[k].p, step(k))).collect();
        let mut runs: Vec<(Vec<crate::gbool::XS>, bool)> = Vec::new();
        if !off.contains(&true) {
            runs.push((xs, closed));
        } else {
            let mut flags = off;
            if closed {
                // From a dead point round to it again.
                let k = flags.iter().position(|&x| x).unwrap();
                let turn = |x: &crate::gbool::XS| {
                    let (z, o) = (&xs[n - 1], &xs[0]);
                    let on = |a: P2, b: P2, c: P2| [a[0] + b[0] - c[0], a[1] + b[1] - c[1]];
                    crate::gbool::XS { ua: on(x.ua, z.ua, o.ua), ub: on(x.ub, z.ub, o.ub), ..*x }
                };
                let tail: Vec<_> = xs[1..=k].iter().map(turn).collect();
                xs = xs[k..].iter().copied().chain(tail).collect();
                flags = flags[k..].iter().copied().chain(flags[1..=k].iter().copied()).collect();
            }
            let mut k = 0;
            while k < xs.len() {
                if flags[k] {
                    k += 1;
                    continue;
                }
                let e = (k..xs.len()).find(|&e| flags[e]).unwrap_or(xs.len());
                runs.push((xs[k.saturating_sub(1)..(e + 1).min(xs.len())].to_vec(), false));
                k = e;
            }
        }
        for (mut xs, closed) in runs {
            if xs.len() < 2 {
                continue;
            }
            let n = xs.len();
            for k in 0..n {
                let w = cross(unit(a.normal(xs[k].ua[0], xs[k].ua[1])), unit(b.normal(xs[k].ub[0], xs[k].ub[1])));
                // Nearly touching: their line of contact is the smooth joints' to tell.
                if !(len(w) > 1e-3) {
                    return None;
                }
                let way = sub(xs[(k + 1).min(n - 1)].p, xs[k.saturating_sub(1)].p);
                xs[k].d = mul(unit(w), if dot(w, way) < 0.0 { -1.0 } else { 1.0 });
            }
            let x = crate::gbool::build_edge(a, b, xs, 1e-7_f64.max(1e-10 * scale).min(tol), scale).ok()?;
            if x.dev > 4.0 * tol {
                return None;
            }
            out.push(Traced { c: x.curve, end: x.t1, pcs: [x.pa, x.pb], closed, dev: x.dev });
        }
    }
    Some(out)
}
