//! Offset surfaces. Planes, cylinders, cones, spheres and tori keep their kind; a swept or turned
//! surface is swept or turned from the offset curve; a spline is replaced by a cubic one within a
//! few nanometres of the exact offset.

use super::*;

/// The surface moved by d along its normal (the cross product of its parameter directions).
pub(super) fn surface(s: Surface, d: f64) -> R<Surface> {
    const NO: &str = "STEP: offset of this surface unsupported";
    Ok(match s {
        Surface::Plane(ax) => Surface::Plane(Ax { o: add(ax.o, mul(ax.z, d)), ..ax }),
        Surface::Cyl(ax, r) if r + d > 0.0 => Surface::Cyl(ax, r + d),
        Surface::Sphere(ax, r) if r + d > 0.0 => Surface::Sphere(ax, r + d),
        Surface::Cone(ax, r, w) => {
            let q = r + d / w.cos();
            if q >= 0.0 { Surface::Cone(ax, q, w) } else {
                Surface::Cone(Ax { o: madd(ax.o, ax.z, -q / w.tan()), ..ax }, 0.0, w)
            }
        }
        Surface::Torus(ax, rr, r) if r + d > 0.0 => Surface::Torus(ax, rr, r + d),
        Surface::Extrusion(c, v) => Surface::Extrusion(Box::new(swept(&c, v, d)?), v),
        Surface::Revolution(c, o, a) => {
            let z = unit(a);
            let near = |t: f64| len(cross(sub(c.at(t), o), z)) < 1e-9;
            // On the axis the turning direction vanishes; the normal there is that beside it.
            let step = { let (a, b) = c.domain(); if a.is_finite() { 1e-7 * (b - a) } else { 1e-7 } };
            let end = c.domain().1;
            // A section in a plane with the axis has its normal in that plane, on the axis too.
            let (a0, a1) = c.domain();
            let across = if one_sided() && a0.is_finite() && a1.is_finite() {
                let m = cross(z, sub(c.at(0.5 * (a0 + a1)), o));
                let m = if len(m) > 1e-6 { unit(m) } else { [0.0; 3] };
                (len(m) > 0.0 && (0..=16).all(|k| dot(m, sub(c.at(a0 + (a1 - a0) * k as f64 / 16.0), o)).abs() < 1e-7)).then_some(m)
            } else { None };
            let n = |t: f64| {
                if let Some(m) = across {
                    return unit(cross(m, c.d1(t).1));
                }
                let t = if near(t) { if t + step < end { t + step } else { t - step } } else { t };
                let (p, dc) = c.d1(t);
                unit(cross(cross(z, sub(p, o)), dc))
            };
            Surface::Revolution(Box::new(curve(&c, &n, d)?), o, a)
        }
        Surface::Nurbs(ns) => Surface::Nurbs(Shared::new(spline(&ns, d).ok_or(NO)?)),
        _ => return Err(NO.into()),
    })
}

/// The section of an extrusion along v moved by d along unit(c' x v): lines and circles in a plane
/// across v exactly.
fn swept(c: &Curve, v: P3, d: f64) -> R<Curve> {
    let n_at = |t: f64| unit(cross(c.d1(t).1, v));
    match c {
        Curve::Line { p, d: dl } => {
            let n = unit(cross(*dl, v));
            return Ok(Curve::Line { p: add(*p, mul(n, d)), d: *dl });
        }
        Curve::Circle { ax, r } if len(cross(ax.z, v)) < 1e-12 => {
            // In a plane across v: the normal is radial (outward when the circle turns about v).
            let s = dot(n_at(0.0), sub(c.at(0.0), ax.o)).signum();
            let r2 = r + s * d;
            if !(r2 > 0.0) {
                return Err("STEP: offset circle vanishes".into());
            }
            return Ok(Curve::Circle { ax: *ax, r: r2 });
        }
        _ => {}
    }
    curve(c, &n_at, d)
}

/// The curve moved by d along the unit normal n_at: a C1 cubic B-spline on the same parameter
/// within 1e-9 of the curve's size.
fn curve(c: &Curve, n_at: &dyn Fn(f64) -> P3, d: f64) -> R<Curve> {
    if let Curve::Line { p, d: dl } = c {
        // Swept or turned from a line: the normal along it does not change.
        return Ok(Curve::Line { p: add(*p, mul(n_at(1.0), d)), d: *dl });
    }
    let (t0, t1) = match c {
        Curve::Nurbs(nb) => nb.kn.domain(),
        Curve::Ellipse { .. } | Curve::Circle { .. } => (0.0, std::f64::consts::TAU),
        _ => return Err("STEP: offset of this curve unsupported".into()),
    };
    let f = |t: f64| add(c.at(t), mul(n_at(t), d));
    // The slope within the piece that lies h beyond t: where the base curve's bend jumps, so does the
    // slope of its offset.
    let df = |t: f64, h: f64| {
        if one_sided() {
            let h = h.signum() * (1e-3 * h.abs()).min(1e-6 * (t1 - t0));
            let t = t + 1e-3 * h;
            let (_, dc) = c.d1(t);
            let n = |k: f64| n_at(t + h * k);
            let dn = mul(sub(sub(mul(n(1.0), 4.0), mul(n(0.0), 3.0)), n(2.0)), 0.5 / h);
            return add(dc, mul(dn, d));
        }
        let h = 1e-6 * (t1 - t0);
        let (_, dc) = c.d1(t);
        let dn = mul(sub(n_at(t + h), n_at(t - h)), 1.0 / (2.0 * h));
        add(dc, mul(dn, d))
    };
    let size = {
        let ps: Vec<P3> = (0..=16).map(|k| f(t0 + (t1 - t0) * k as f64 / 16.0)).collect();
        let mut s: f64 = 0.0;
        for w in ps.windows(2) {
            s += dist(w[0], w[1]);
        }
        s.max(d.abs())
    };
    let tol = 1e-9 * size.max(1e-6);
    let mut ks: Vec<f64> = vec![t0, t1];
    if let Curve::Nurbs(nb) = c {
        let mut k: Vec<f64> = nb.kn.k.iter().copied().filter(|x| *x > t0 && *x < t1).collect();
        k.dedup();
        ks = std::iter::once(t0).chain(k).chain(std::iter::once(t1)).collect();
        let e = 1e-9 * (t1 - t0);
        if one_sided() && ks[1..ks.len() - 1].iter().any(|&k| d.abs() * dist(n_at(k - e), n_at(k + e)) > (10.0 * tol).max(1e-7)) {
            return Err("STEP: offset curve tears at a corner".into());
        }
    }
    let mut nb = fit_sided(&f, &df, &ks, tol)?;
    // A closed base curve (a full circle or ellipse) gives a closed offset: periodic like it.
    nb.periodic = c.period().is_some_and(|p| (p - (t1 - t0)).abs() < 1e-12 * p);
    Ok(Curve::Nurbs(Shared::new(nb)))
}

/// The C1 cubic spline through the curve f with slopes df, on the breaks ks halved until three
/// places of every piece lie within tol.
pub(super) fn fit(f: &dyn Fn(f64) -> P3, df: &dyn Fn(f64) -> P3, ks: &[f64], tol: f64) -> R<Nurbs> {
    fit_sided(f, &|t, _| df(t), ks, tol)
}

fn one_sided() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_SIDED_OFFSET").is_none())
}

/// The same with a slope that may jump at the breaks: df(t, h) is that within the piece from t to
/// t + h. The spline has a corner there where the two sides differ.
fn fit_sided(f: &dyn Fn(f64) -> P3, df: &dyn Fn(f64, f64) -> P3, ks: &[f64], tol: f64) -> R<Nurbs> {
    let t0 = ks[0];
    let herm = |a: f64, b: f64, s: f64| -> P3 {
        let h = b - a;
        let (p0, p1, d0, d1) = (f(a), f(b), df(a, h), df(b, -h));
        let (s2, s3) = (s * s, s * s * s);
        let (h00, h10, h01, h11) = (2.0 * s3 - 3.0 * s2 + 1.0, s3 - 2.0 * s2 + s, -2.0 * s3 + 3.0 * s2, s3 - s2);
        add(add(mul(p0, h00), mul(d0, h10 * h)), add(mul(p1, h01), mul(d1, h11 * h)))
    };
    let mut out: Vec<f64> = vec![t0];
    for w in ks.windows(2) {
        let mut stack = vec![(w[0], w[1], 0u32)];
        let mut seg: Vec<f64> = Vec::new();
        while let Some((a, b, dp)) = stack.pop() {
            let bad = [0.25, 0.5, 0.75].iter().any(|&s| dist(herm(a, b, s), f(a + (b - a) * s)) > tol);
            if bad && dp < 24 {
                let m = 0.5 * (a + b);
                stack.push((m, b, dp + 1));
                stack.push((a, m, dp + 1));
            } else {
                if bad {
                    if std::env::var_os("BZK_DEBUG").is_some() {
                        eprintln!("offset curve: at {a} of {ks:?}, off by {:e} of {tol:e}", dist(herm(a, b, 0.5), f(0.5 * (a + b))));
                    }
                    return Err("STEP: offset curve does not converge".into());
                }
                seg.push(b);
            }
        }
        out.extend(seg);
    }
    // C1 cubic with double interior knots: poles B0, then per piece B1, B2, then the end; at a corner
    // the curve's own point as well.
    let m = out.len() - 1;
    let mut poles: Vec<P3> = vec![f(out[0])];
    let mut mults = vec![4usize];
    for k in 0..m {
        let (a, b) = (out[k], out[k + 1]);
        let h = b - a;
        let first = df(a, h);
        if k > 0 {
            let before = a - out[k - 1];
            let corner = dist(df(a, -before), first) * h.min(before) / 3.0 > 0.1 * tol;
            if corner {
                poles.push(f(a));
            }
            mults.push(if corner { 3 } else { 2 });
        }
        poles.push(add(f(a), mul(first, h / 3.0)));
        poles.push(sub(f(b), mul(df(b, -h), h / 3.0)));
    }
    poles.push(f(out[m]));
    mults.push(4);
    Ok(Nurbs::new(3, &poles, None, &out, &mults))
}

/// A bicubic spline through the offset of s: on a grid of its knots, halved where three places
/// between two lines lie more than the tolerance off, with the exact slopes at the grid.
fn spline(s: &NurbsS, d: f64) -> Option<NurbsS> {
    // Within a few nanometres; a surface that bends too much for that, within a hundredth of a
    // micrometre or a tenth.
    [1.0, 10.0, 100.0].into_iter().find_map(|k| within(s, d, k))
}

fn within(s: &NurbsS, d: f64, loose: f64) -> Option<NurbsS> {
    let ((u0, u1), (v0, v1)) = (s.ku.domain(), s.kv.domain());
    let (lu, lv) = (u1 - u0, v1 - v0);
    let f = |u: f64, v: f64| -> Option<P3> {
        let at = |u: f64, v: f64| {
            let (p, a, b) = s.d1(u, v);
            let n = cross(a, b);
            (p, (len(n) > 1e-9 * (len(a) * len(b)).max(1e-300)).then(|| unit(n)))
        };
        let (p, n) = at(u, v);
        // Beside a pole the normal is that a little further in.
        let n = n.or_else(|| {
            let toward = |x: f64, a: f64, b: f64| x + 1e-6 * (0.5 * (a + b) - x);
            at(toward(u, u0, u1), toward(v, v0, v1)).1
        });
        if n.is_none() && std::env::var_os("BZK_DEBUG").is_some() {
            eprintln!("offset by {d}: no normal at {u} {v} of {:?} {:?}", (u0, u1), (v0, v1));
        }
        Some(madd(p, n?, d))
    };
    let lines = |k: &Knots| -> Vec<f64> {
        let (a, b) = k.domain();
        k.distinct().0.into_iter().filter(|x| *x >= a && *x <= b).collect()
    };
    let (mut us, mut vs) = (lines(&s.ku), lines(&s.kv));
    if us.len() < 2 || vs.len() < 2 {
        if std::env::var_os("BZK_DEBUG").is_some() {
            eprintln!("offset by {d}: knots {:?} {:?}", s.ku, s.kv);
        }
        return None;
    }
    let size = dist(s.at(u0, v0), s.at(u1, v1)).max(dist(s.at(u0, v1), s.at(u1, v0))).max(dist(s.at(u0, v0), s.at(0.5 * (u0 + u1), 0.5 * (v0 + v1))));
    let tol = loose * (1e-9 * size).max(2e-8);
    if !smooth(s, d, (3.0 * tol).max(1e-7)) {
        if std::env::var_os("BZK_DEBUG").is_some() {
            eprintln!("offset by {d}: creases at {:?} of {:?} {:?}", kinks(s, d, (3.0 * tol).max(1e-7)), s.ku.domain(), s.kv.domain());
        }
        // Where the normal jumps no single surface is the offset.
        return None;
    }
    let (hu, hv) = (1e-5 * lu, 1e-5 * lv);
    // Slope at x in the cell to the given side, by the three-point formula within the cell.
    let slope = |g: &dyn Fn(f64) -> Option<P3>, x: f64, h: f64| -> Option<P3> {
        let (a, b, c) = (g(x)?, g(x + h)?, g(x + 2.0 * h)?);
        Some(mul(sub(sub(mul(b, 4.0), mul(a, 3.0)), c), 0.5 / h))
    };
    let mid = |a: f64, b: f64, x: f64| a + (b - a) * x;
    // Whether the cubic between a and b misses the curve g at one of three places.
    let misses = |g: &dyn Fn(f64) -> Option<P3>, a: f64, b: f64, h: f64| -> Option<bool> {
        let w = b - a;
        let h = h.min(0.01 * w);
        let (p0, p1, d0, d1) = (g(a)?, g(b)?, slope(g, a, h)?, slope(g, b, -h)?);
        for x in [0.25, 0.5, 0.75] {
            let (x2, x3) = (x * x, x * x * x);
            let c = add(add(mul(p0, 2.0 * x3 - 3.0 * x2 + 1.0), mul(d0, (x3 - 2.0 * x2 + x) * w)), add(mul(p1, 3.0 * x2 - 2.0 * x3), mul(d1, (x3 - x2) * w)));
            if dist(c, g(mid(a, b, x))?) > 0.3 * tol {
                return Some(true);
            }
        }
        Some(false)
    };
    for _ in 0..8 {
        let mut more = false;
        for dir in 0..2 {
            let (own, other) = if dir == 0 { (us.clone(), vs.clone()) } else { (vs.clone(), us.clone()) };
            let h = if dir == 0 { hu } else { hv };
            let mut across: Vec<f64> = other.windows(2).flat_map(|w| [w[0], mid(w[0], w[1], 0.5)]).collect();
            across.push(other[other.len() - 1]);
            let mut out = vec![own[0]];
            for w in own.windows(2) {
                let mut bad = false;
                for &y in &across {
                    let g = |x: f64| if dir == 0 { f(x, y) } else { f(y, x) };
                    if misses(&g, w[0], w[1], h)? {
                        bad = true;
                        break;
                    }
                }
                if bad {
                    out.push(mid(w[0], w[1], 0.5));
                    more = true;
                }
                out.push(w[1]);
            }
            // A strip may need many lines one way when it has few the other.
            if out.len() * other.len() > if loose < 100.0 { 30_000 } else { 90_000 } || out.len() > 3000 {
                if std::env::var_os("BZK_DEBUG").is_some() {
                    let fine = |l: &[f64]| { let mut w: Vec<(f64, f64)> = l.windows(2).map(|w| (w[1] - w[0], w[0])).collect(); w.sort_by(|a, b| a.0.total_cmp(&b.0)); w.truncate(6); w };
                    eprintln!("offset by {d}: not reached in {} by {} cells, tolerance {tol:e}; finest {:?} {:?} of {:?} {:?}", out.len(), other.len(), fine(&out), fine(&other), (u0, u1), (v0, v1));
                }
                return None;
            }
            if dir == 0 { us = out } else { vs = out }
        }
        if !more {
            break;
        }
    }
    // Bezier patches cell by cell, their shared lines written once.
    let (nu, nv) = (3 * (us.len() - 1) + 1, 3 * (vs.len() - 1) + 1);
    let mut pw = vec![[0.0, 0.0, 0.0, 1.0]; nu * nv];
    for i in 0..us.len() - 1 {
        for j in 0..vs.len() - 1 {
            let (a, b, c, e) = (us[i], us[i + 1], vs[j], vs[j + 1]);
            let (wu, wv) = (b - a, e - c);
            let (ku, kv) = (hu.min(0.01 * wu), hv.min(0.01 * wv));
            // Bezier ordinates along v of a function of v.
            let row = |g: &dyn Fn(f64) -> Option<P3>| -> Option<[P3; 4]> {
                let (p0, p1) = (g(c)?, g(e)?);
                Some([p0, madd(p0, slope(g, c, kv)?, wv / 3.0), madd(p1, slope(g, e, -kv)?, -wv / 3.0), p1])
            };
            let r0 = row(&|v| f(a, v))?;
            let r3 = row(&|v| f(b, v))?;
            let d0 = row(&|v| slope(&|u| f(u, v), a, ku))?;
            let d3 = row(&|v| slope(&|u| f(u, v), b, -ku))?;
            for q in 0..4 {
                let col = [r0[q], madd(r0[q], d0[q], wu / 3.0), madd(r3[q], d3[q], -wu / 3.0), r3[q]];
                for (p, x) in col.iter().enumerate() {
                    pw[(3 * i + p) * nv + 3 * j + q] = [x[0], x[1], x[2], 1.0];
                }
            }
        }
    }
    // Smooth across a line of the grid: a double knot, without the poles on the line.
    let double = |l: &[f64], along: usize, at: &dyn Fn(usize, usize) -> P3| -> Vec<bool> {
        (0..l.len()).map(|i| i > 0 && i + 1 < l.len() && (0..along).all(|j| {
            let (a, b) = (l[i] - l[i - 1], l[i + 1] - l[i]);
            let (p, q, r) = (at(3 * i - 1, j), at(3 * i, j), at(3 * i + 1, j));
            dist(q, mul(add(mul(p, b), mul(r, a)), 1.0 / (a + b))) <= 1e-3 * tol
        })).collect()
    };
    let du = double(&us, nv, &|i, j| { let q = pw[i * nv + j]; [q[0], q[1], q[2]] });
    let dv = double(&vs, nu, &|j, i| { let q = pw[i * nv + j]; [q[0], q[1], q[2]] });
    let dropped = |d: &[bool], i: usize| i % 3 == 0 && d[i / 3];
    let pw: Vec<[f64; 4]> = (0..nu * nv).filter(|k| !dropped(&du, k / nv) && !dropped(&dv, k % nv)).map(|k| pw[k]).collect();
    let knots = |l: &[f64], d: &[bool]| {
        let m = l.len() - 1;
        let ms: Vec<usize> = (0..=m).map(|i| if i == 0 || i == m { 4 } else if d[i] { 2 } else { 3 }).collect();
        Knots::from_mults(3, l, &ms)
    };
    let out = NurbsS::new(knots(&us, &du), knots(&vs, &dv), pw, false, 1e-7);
    // Checked between the grid's places.
    for a in us.windows(2) {
        for b in vs.windows(2) {
            for (x, y) in [(0.31, 0.37), (0.5, 0.5), (0.72, 0.64)] {
                let (u, v) = (mid(a[0], a[1], x), mid(b[0], b[1], y));
                if !(dist(out.at(u, v), f(u, v)?) <= 3.0 * tol) {
                    return None;
                }
            }
        }
    }
    Some(out)
}

/// Whether the offset by d of s does not tear at its knots by more than tol.
fn smooth(s: &NurbsS, d: f64, tol: f64) -> bool {
    kinks(s, d, tol).iter().all(Vec::is_empty)
}

/// The part of a spline with creases that the points lie on, between the creases beside them: a
/// face on its offset lies on one such part, beyond which the offset has a gap.
pub(super) fn between_creases(s: &NurbsS, d: f64, near: &[P3]) -> Option<NurbsS> {
    let creases = kinks(s, d, 1e-7);
    if creases.iter().all(Vec::is_empty) || near.is_empty() {
        return None;
    }
    let whole = Surface::Nurbs(Shared::new(s.clone()));
    let feet: Vec<P2> = near.iter().map(|&p| whole.invert(p, None)).collect();
    let mut out = s.clone();
    for dir in 0..2 {
        let (a, b) = if dir == 0 { s.ku.domain() } else { s.kv.domain() };
        let mut x: Vec<f64> = feet.iter().map(|q| q[dir]).collect();
        x.sort_by(f64::total_cmp);
        // The middle tells the part; a corner's foot may lie on the crease itself.
        let mid = 0.5 * (x[0] + x[x.len() - 1]);
        let lo = creases[dir].iter().copied().filter(|&c| c <= mid).fold(a, f64::max);
        let hi = creases[dir].iter().copied().filter(|&c| c > mid).fold(b, f64::min);
        let eps = 1e-4 * (b - a);
        if x[0] < lo - eps || x[x.len() - 1] > hi + eps {
            if std::env::var_os("BZK_DEBUG").is_some() {
                eprintln!("offset by {d}: a face over creases {creases:?}, corners {x:?}");
            }
            return None;
        }
        if (lo, hi) != (a, b) {
            out = part(&out, dir, lo, hi)?;
        }
    }
    Some(out)
}

/// The surface between two of its knots in one direction, each of full multiplicity or its end.
fn part(s: &NurbsS, dir: usize, lo: f64, hi: f64) -> Option<NurbsS> {
    let k = if dir == 0 { &s.ku } else { &s.kv };
    let p = k.deg;
    let first = k.k.iter().rposition(|&x| x <= lo)?.checked_sub(p)?;
    let end = k.k.iter().position(|&x| x >= hi)?;
    // Poles first..end carry it; at both ends the curve passes through a pole.
    if end <= first + p || k.k[first + 1] != lo || k.k.get(end + p - 1) != Some(&hi) {
        return None;
    }
    let mut knots = vec![lo];
    knots.extend(&k.k[first + 1..end + p]);
    knots.push(hi);
    let kn = Knots { k: knots, deg: p };
    let (nu, nv) = (s.ku.n(), s.kv.n());
    let (rows, cols) = if dir == 0 { (first..end, 0..nv) } else { (0..nu, first..end) };
    let pw = rows.flat_map(|i| cols.clone().map(move |j| s.pw[i * nv + j])).collect();
    let (ku, kv) = if dir == 0 { (kn, s.kv.clone()) } else { (s.ku.clone(), kn) };
    Some(NurbsS::new(ku, kv, pw, s.rational, 1e-7))
}

/// The knots of each direction across which the offset by d would jump by more than tol.
fn kinks(s: &NurbsS, d: f64, tol: f64) -> [Vec<f64>; 2] {
    let mut out = [Vec::new(), Vec::new()];
    for dir in 0..2 {
        let (own, other) = if dir == 0 { (&s.ku, &s.kv) } else { (&s.kv, &s.ku) };
        let ((a, b), (c, e)) = (own.domain(), other.domain());
        for k in own.distinct().0.into_iter().filter(|&k| k > a && k < b) {
            for i in 0..=16 {
                let y = c + (e - c) * (0.01 + 0.98 * i as f64 / 16.0);
                let n = |x: f64| {
                    let (_, su, sv) = if dir == 0 { s.d1(x, y) } else { s.d1(y, x) };
                    unit(cross(su, sv))
                };
                let h = 1e-9 * (b - a);
                if d.abs() * dist(n(k - h), n(k + h)) > tol {
                    out[dir].push(k);
                    break;
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cubic in the xz plane of two pieces, whose bend jumps where they meet; it starts on the axis,
    /// or a hair beyond it.
    fn section(x0: f64) -> Curve {
        let p = [[x0, 0., 0.], [1.0, 0., 0.], [2.0, 0., 0.3], [3.0, 0., 0.9], [4.0, 0., 1.5], [5.0, 0., 1.5], [6.0, 0., 0.0]];
        Curve::Nurbs(Shared::new(Nurbs::new(3, &p, None, &[0., 1., 2.], &[4, 3, 4])))
    }

    #[test]
    fn a_section_whose_bend_jumps_and_that_starts_on_the_axis() {
        for x0 in [0.0, -1e-8, 1e-8] {
            let base = Surface::Revolution(Box::new(section(x0)), [0.; 3], [0., 0., 1.]);
            for d in [0.5, -0.5] {
                let out = surface(base.clone(), d).unwrap();
                for i in 1..400 {
                    let v = 2.0 * i as f64 / 400.0;
                    let (p, su, sv) = base.d1(0.7, v);
                    let e = dist(out.at(0.7, v), madd(p, unit(cross(su, sv)), d));
                    assert!(e < 1e-7, "x0 {x0} d {d}: {e} at {v}");
                }
                let Surface::Revolution(c, ..) = &out else { panic!() };
                let Curve::Nurbs(n) = &**c else { panic!() };
                assert!(n.pw.len() < 2000, "{} poles", n.pw.len());
            }
        }
    }

    #[test]
    fn a_section_with_a_corner_has_no_offset() {
        let p = [[1., 0., 0.], [2., 0., 0.], [3., 0., 0.], [4., 0., 0.], [4., 0., 1.], [4., 0., 2.], [4., 0., 3.]];
        let c = Curve::Nurbs(Shared::new(Nurbs::new(3, &p, None, &[0., 1., 2.], &[4, 3, 4])));
        assert!(surface(Surface::Revolution(Box::new(c), [0.; 3], [0., 0., 1.]), 0.1).is_err());
    }
}
