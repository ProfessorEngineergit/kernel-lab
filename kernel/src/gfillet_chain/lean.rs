//! Rounds larger than a rounded corner whose axis leans: walls with a draft, their upright edges rounded
//! with less than the edge along the top.
//!
//! As in `tight.rs` the blends of the two walls meet in a crease over the corner, down to a tip, and what
//! goes round the corner ends in that tip. The ball's centre runs behind the corner's axis; were that
//! upright, every section would go through one point of it. With a lean they miss it by the lean's
//! square: they are drawn to the tip, still along the corner's wall, and the first and last lie exactly on
//! the walls' blends.

use super::*;
use crate::gfillet_sweep::{Host, Sweep, hom, sections};

/// Where such a blend ends: the side of the flat face, the tip, the curves from there along the blends of the
/// two walls (from the first face's side to the second's).
#[derive(Clone, Debug)]
pub(super) struct Tip {
    pub side: usize,
    pub p: P3,
    pub ends: [(Curve, f64, f64); 2],
}

const WIDE: &str = "blend: the ball does not fit into a leaning corner";

/// The blend of the edge from pa to pb round a corner narrower than the ball; None for another blend's case.
pub(super) fn sweep(h: &Host, pa: P3, pb: P3, tan: P3, size: f64, tol: f64) -> R<Option<(Sweep, Tip)>> {
    if h.side < 0.0 || h.r > size || crate::budget::env_on!("BZK_NO_BLEND_LEAN") {
        return Ok(None);
    }
    let (turn, t) = h.range(pa, pb, tan)?;
    if t[1] - t[0] > 0.9 * PI {
        return Err(WIDE.into());
    }
    let (o, a, b, fr) = h.oval(-size, h.r - size, turn)?;
    let (n, side) = (h.n, h.plane);
    let c = |t: f64| add(o, add(mul(a, t.cos()), mul(b, t.sin())));
    // Out of the corner's wall.
    let e = |t: f64| add(mul(fr.x, t.cos()), mul(fr.y, t.sin()));
    // The walls' blends: cylinders along the edges, whose axes meet in k; the crease lies over the line
    // from there to where the walls do.
    let w = t.map(|t| (c(t), e(t), unit(cross(n, e(t)))));
    let s = cross(w[0].2, w[1].2);
    let l = dot(s, s);
    if l < 1e-6 {
        return Err(WIDE.into());
    }
    let k = madd(w[0].0, w[0].2, dot(cross(sub(w[1].0, w[0].0), w[1].2), s) / l);
    let out = add(unit(sub(w[0].0, k)), unit(sub(w[1].0, k)));
    if !(len(out) > 1e-3) {
        return Err(WIDE.into());
    }
    // (The centres lie behind the crease: the walls are on the other side.)
    let out = unit(if dot(out, add(w[0].1, w[1].1)) < 0.0 { mul(out, -1.0) } else { out });
    // Along the crease by the distance x from k: its height over the axes.
    let across = len(cross(out, w[0].2));
    let over = |x: f64| {
        let y = x * across;
        madd(madd(k, out, x), n, (size * size - y * y).max(0.0).sqrt())
    };
    let x = [0, 1].map(|i| dot(sub(w[i].0, k), w[i].2) / dot(out, w[i].2));
    let p = over(0.5 * (x[0] + x[1]));
    if x.iter().any(|x| !(*x > 0.0 && *x * across < size)) || dist(over(x[0]), over(x[1])) > 0.05 * size {
        return Err(WIDE.into());
    }
    let on = |t: f64| madd(c(t), e(t), size);
    // First and last section: where the plane through the tip, the contact and the wall's normal there cuts
    // the wall's blend, an arc of an ellipse. Its middle pole and weight.
    let mut last = Vec::new();
    for i in 0..2 {
        let (m, e, d) = w[i];
        let q = on(t[i]);
        let u = sub(p, m);
        let u = unit(madd(u, d, -dot(u, d)));
        let f = cross(sub(q, p), e);
        let dir = cross(f, e);
        let den = dot(u, dir);
        if !(den.abs() > 1e-6 * len(dir)) {
            return Err(WIDE.into());
        }
        last.push((madd(q, dir, dot(u, sub(p, q)) / den), (0.5 * (1.0 + dot(u, e))).sqrt()));
    }
    // The ball's own section from the point of it nearest the tip.
    let ball = |t: f64| {
        let (c, e) = (c(t), e(t));
        let d = unit(cross(n, e));
        let u = sub(p, c);
        let u = unit(madd(u, d, -dot(u, d)));
        let w = (0.5 * (1.0 + dot(u, e))).sqrt();
        (madd(c, add(u, e), 0.5 * size / (w * w)), w)
    };
    let miss = [0, 1].map(|i| {
        let (m, w) = ball(t[i]);
        (sub(last[i].0, m), last[i].1 - w)
    });
    let mid = |x: f64| {
        let f = ((x - t[0]) / (t[1] - t[0])).clamp(0.0, 1.0);
        let f = f * f * (3.0 - 2.0 * f);
        let (m, w) = ball(x);
        let by = add(mul(miss[0].0, 1.0 - f), mul(miss[1].0, f));
        let e = e(x);
        hom(add(m, madd(by, e, -dot(by, e))), w + miss[0].1 * (1.0 - f) + miss[1].1 * f)
    };
    if (0..=16).any(|k| !(mid(t[0] + (t[1] - t[0]) * k as f64 / 16.0)[3] > 0.2)) {
        return Err(WIDE.into());
    }
    let (tip, foot) = (|_: f64| hom(p, 1.0), |t: f64| hom(on(t), 1.0));
    let surf = if side == 0 { sections([&tip, &mid, &foot], t, tol)? } else { sections([&foot, &mid, &tip], t, tol)? };
    let ellipse = |o: P3, a: P3, b: P3| {
        let (la, lb) = (len(a), len(b));
        let ax = Ax { o, z: cross(mul(a, 1.0 / la), mul(b, 1.0 / lb)), x: mul(a, 1.0 / la), y: mul(b, 1.0 / lb) };
        if la - lb < 1e-12 * la { Curve::Circle { ax, r: lb } } else { Curve::Ellipse { ax, a: la, b: lb } }
    };
    let foot = ellipse(o, madd(a, fr.x, size), madd(b, fr.y, size));
    let top = |i: usize| madd(w[i].0, n, size);
    let ends = [0, 1].map(|i| if side == 0 { [top(i), on(t[i])] } else { [on(t[i]), top(i)] });
    let arcs = [0, 1].map(|i| {
        let (m, w) = last[i];
        let q = if side == 0 { [p, m, on(t[i])] } else { [on(t[i]), m, p] };
        (Curve::Nurbs(Shared::new(Nurbs::new(2, &q, Some(&[1.0, w, 1.0]), &[0.0, 1.0], &[3, 3]))), 0.0, 1.0)
    });
    // Nothing lies along the flat face: its line only stands for the side.
    let lines = if side == 0 { [Curve::Line { p, d: [0.0; 3] }, foot] } else { [foot, Curve::Line { p, d: [0.0; 3] }] };
    let tm = 0.5 * (t[0] + t[1]);
    let rev = dot(surf.normal(tm, 0.5), sub(surf.at(tm, 0.5), c(tm))) < 0.0;
    let w = Sweep { lines, t, lt: [t; 2], cut: [None, None], also: Default::default(), surf, rev, ends, mid: t.map(|t| Some(c(t))), off: 0.0 };
    Ok(Some((w, Tip { side, p, ends: arcs })))
}

/// The chamfer round such a corner: the planes of the walls' chamfers meet in a line down to the tip, and
/// from there a cone goes to the contact on the corner's wall.
pub(super) fn chamfer(h: &Host, pa: P3, pb: P3, tan: P3, size: f64, tol: f64) -> R<Option<(Sweep, Tip)>> {
    const WIDE: &str = "blend: a chamfer is too wide for a leaning corner";
    if h.side < 0.0 || h.r > size || crate::budget::env_on!("BZK_NO_BLEND_LEAN") {
        return Ok(None);
    }
    let (turn, t) = h.range(pa, pb, tan)?;
    if t[1] - t[0] > 0.9 * PI {
        return Err(WIDE.into());
    }
    let fr = h.oval(0.0, h.r, turn)?.3;
    let (n, side) = (h.n, h.plane);
    let zn = dot(fr.z, n);
    let e = |t: f64| add(mul(fr.x, t.cos()), mul(fr.y, t.sin()));
    // On the corner's wall at an angle, by its height over the flat face.
    let on = |t: f64, y: f64| {
        let p = madd(fr.o, e(t), h.r);
        madd(p, fr.z, (y - dot(sub(p, h.pax.o), n)) / zn)
    };
    // The walls: their edges run along d, their contacts lie at the height y; those on the flat face.
    let ps = [pa, pb];
    let w = [0, 1].map(|i| {
        let d = unit(cross(n, e(t[i])));
        let down = unit(cross(d, e(t[i])));
        let down = if dot(down, n) > 0.0 { mul(down, -1.0) } else { down };
        let y = size * dot(down, n);
        let q = on(t[i], y);
        let into = cross(n, d);
        let into = if dot(into, e(t[i])) > 0.0 { mul(into, -1.0) } else { into };
        (d, y, q, madd(madd(ps[i], d, dot(sub(q, ps[i]), d)), into, size))
    });
    let z = cross(w[0].0, w[1].0);
    let l = dot(z, z);
    if l < 1e-6 {
        return Err(WIDE.into());
    }
    let k = madd(w[0].3, w[0].0, dot(cross(sub(w[1].3, w[0].3), w[1].0), z) / l);
    let m = w.map(|w| cross(w.0, sub(w.2, w.3)));
    let line = unit(cross(m[0], m[1]));
    let line = if dot(line, n) > 0.0 { mul(line, -1.0) } else { line };
    let x = [0, 1].map(|i| dot(sub(w[i].2, k), w[i].0) / dot(line, w[i].0));
    // Anywhere on that line does: both chamfers have it. Between the flat face and the contacts.
    let x = 0.5 * (x[0] + x[1]);
    if !(x > 0.02 * size && x * dot(line, n) > 0.98 * w[0].1.max(w[1].1)) {
        return Err(WIDE.into());
    }
    let p = madd(k, line, x);
    let foot = |x: f64| {
        let f = ((x - t[0]) / (t[1] - t[0])).clamp(0.0, 1.0);
        let f = f * f * (3.0 - 2.0 * f);
        on(x, w[0].1 * (1.0 - f) + w[1].1 * f)
    };
    let (tip, far) = (|_: f64| hom(p, 1.0), |t: f64| hom(foot(t), 1.0));
    let mid = |t: f64| hom(mul(add(p, foot(t)), 0.5), 1.0);
    let surf = if side == 0 { sections([&tip, &mid, &far], t, tol)? } else { sections([&far, &mid, &tip], t, tol)? };
    let Surface::Nurbs(ns) = &surf else { return Err(WIDE.into()) };
    let col = ns.pw.iter().skip(if side == 0 { 2 } else { 0 }).step_by(3).copied().collect();
    let far = Curve::Nurbs(Shared::new(Nurbs { kn: ns.ku.clone(), pw: col, rational: false, periodic: false, spans: Default::default() }));
    let ends = [0, 1].map(|i| if side == 0 { [w[i].3, w[i].2] } else { [w[i].2, w[i].3] });
    let arcs = [0, 1].map(|i| {
        let (a, b) = if side == 0 { (p, w[i].2) } else { (w[i].2, p) };
        (Curve::Line { p: a, d: unit(sub(b, a)) }, 0.0, dist(a, b))
    });
    let point = Curve::Line { p, d: [0.0; 3] };
    let lines = if side == 0 { [point, far] } else { [far, point] };
    let tm = 0.5 * (t[0] + t[1]);
    let rev = dot(surf.normal(tm, 0.5), add(n, e(tm))) < 0.0;
    let s = Sweep { lines, t, lt: [t; 2], cut: [None, None], also: Default::default(), surf, rev, ends, mid: [None; 2], off: 0.0 };
    Ok(Some((s, Tip { side, p, ends: arcs })))
}
