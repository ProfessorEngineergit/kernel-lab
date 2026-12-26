//! A blend round an axis: between two faces that both go round the axis of the circle their edge lies
//! on (a neck on a ball, a groove in a ring). The ball goes round with them, and its blend is a piece of a
//! torus, a chamfer one of a cone, a cylinder or a plane, not a fitted surface.
//!
//! Likewise along a straight edge between faces that stay the same all along it (a flat on a shaft): the ball
//! leaves a cylinder, a chamfer is flat.

use super::*;
use crate::gfillet_sweep::Sweep;

fn on() -> bool {
    !crate::budget::env_on!("BZK_NO_BLEND_ABOUT")
}

/// Whether the surface goes round this axis.
fn goes_round(s: &Surface, ax: &Ax, tol: f64) -> bool {
    let along = |z: P3| len(cross(z, ax.z)) < 1e-9;
    let off = |p: P3| len(cross(sub(p, ax.o), ax.z)) < tol;
    match s {
        Surface::Plane(a) => along(a.z),
        Surface::Cyl(a, _) | Surface::Cone(a, ..) | Surface::Torus(a, ..) => along(a.z) && off(a.o),
        Surface::Sphere(a, _) => off(a.o),
        Surface::Revolution(_, p, d) => along(unit(*d)) && off(*p),
        _ => false,
    }
}

/// The section at one place: contacts, the middle of the blend and, of a ball, its centre and radius.
pub(super) struct At {
    pub(super) p: [P3; 2],
    pub(super) ball: Option<(P3, f64)>,
}

/// The blend from t0 to t1 on the edge's circle (its axis along the run), or None. `lt`: the parts of its
/// contact lines in use.
pub(super) fn sweep(hosts: &[Surface; 2], ax: &Ax, t: [f64; 2], lt: [[f64; 2]; 2], at: &dyn Fn(f64) -> Option<At>, edge: P3, tol: f64) -> Option<Sweep> {
    if !on() || t[1] - t[0] > TAU * (1.0 - 1e-6) || hosts.iter().any(|s| !goes_round(s, ax, tol)) {
        return None;
    }
    let polar = |t: f64| (add(mul(ax.x, t.cos()), mul(ax.y, t.sin())), add(mul(ax.x, -t.sin()), mul(ax.y, t.cos())));
    // Counted from the start.
    let (x, y) = polar(t[0]);
    let frame = |h: f64| Ax { o: madd(ax.o, ax.z, h), z: ax.z, x, y };
    let tm = 0.5 * (t[0] + t[1]);
    let flat = |p: P3, t: f64| { let w = sub(p, ax.o); [dot(w, polar(t).0), dot(w, ax.z)] };
    let b = at(tm)?;
    let q = b.p.map(|p| flat(p, tm));
    let m = b.ball.map(|(m, _)| flat(m, tm));
    // The same section at both ends.
    for s in t {
        let e = at(s)?;
        let near = |p: P3, q: P2| { let a = add(madd(ax.o, polar(s).0, q[0]), mul(ax.z, q[1])); dist(a, p) < tol };
        if (0..2).any(|i| !near(e.p[i], q[i])) || e.ball.zip(m).is_some_and(|(b, m)| !near(b.0, m)) {
            return None;
        }
    }
    if q.iter().any(|q| !(q[0] > 1e3 * tol)) {
        return None;
    }
    let lines = q.map(|q| Curve::Circle { ax: frame(q[1]), r: q[0] });
    let (surf, middle, inside) = match (b.ball, m) {
        (Some((c, r)), Some(m)) => {
            if !(m[0] > r * (1.0 + 1e-6)) {
                return None;
            }
            let p = madd(c, unit(add(sub(b.p[0], c), sub(b.p[1], c))), r);
            (Surface::Torus(frame(m[1]), m[0], r), p, sub(p, c))
        }
        _ => {
            let p = mul(add(b.p[0], b.p[1]), 0.5);
            let (lo, hi) = if q[0][1] < q[1][1] { (q[0], q[1]) } else { (q[1], q[0]) };
            let (dr, dz) = (hi[0] - lo[0], hi[1] - lo[1]);
            let surf = if dz < 1e-9 * dr.abs() {
                Surface::Plane(frame(lo[1]))
            } else if dr.abs() < 1e-9 * dz {
                Surface::Cyl(frame(lo[1]), lo[0])
            } else {
                Surface::Cone(frame(lo[1]), lo[0], dr.atan2(dz))
            };
            (surf, p, sub(edge, p))
        }
    };
    let uv = surf.invert(middle, None);
    let rev = dot(surf.normal(uv[0], uv[1]), inside) < 0.0;
    let lt = lt.map(|l| l.map(|x| x - t[0]));
    let ends = [0, 1].map(|k| [lines[0].at(lt[0][k]), lines[1].at(lt[1][k])]);
    let mid = [at(t[0])?, at(t[1])?].map(|a| a.ball.map(|b| b.0));
    Some(Sweep { lines, t: [0.0, t[1] - t[0]], lt, cut: [None, None], also: Default::default(), surf, rev, ends, mid, off: 0.0 })
}

/// The blend along a straight edge with the unit direction d, its parameter a length, from t0 to t1, or None.
pub(super) fn along(hosts: &[Surface; 2], d: P3, t: [f64; 2], lt: [[f64; 2]; 2], at: &dyn Fn(f64) -> Option<At>, edge: P3, tol: f64) -> Option<Sweep> {
    let goes = |s: &Surface| match s {
        Surface::Plane(a) => dot(a.z, d).abs() < 1e-9,
        Surface::Cyl(a, _) => len(cross(a.z, d)) < 1e-9,
        Surface::Extrusion(_, a) => len(cross(unit(*a), d)) < 1e-9,
        _ => false,
    };
    if crate::budget::env_on!("BZK_NO_BLEND_ALONG") || !hosts.iter().all(goes) {
        return None;
    }
    let tm = 0.5 * (t[0] + t[1]);
    let b = at(tm)?;
    for x in [t[0], t[1], 0.5 * (t[0] + tm), 0.5 * (t[1] + tm)] {
        let e = at(x)?;
        let near = |p: P3, q: P3| dist(madd(q, d, x - tm), p) < tol;
        if (0..2).any(|i| !near(e.p[i], b.p[i])) || e.ball.zip(b.ball).is_some_and(|(e, b)| !near(e.0, b.0)) {
            return None;
        }
    }
    let lines = b.p.map(|p| Curve::Line { p: madd(p, d, -tm), d });
    let (surf, inside) = match b.ball {
        Some((c, r)) => {
            // Its seam opposite the blend.
            let m = unit(add(sub(b.p[0], c), sub(b.p[1], c)));
            let x = mul(unit(sub(m, mul(d, dot(m, d)))), -1.0);
            (Surface::Cyl(Ax { o: c, z: d, x, y: cross(d, x) }, r), m)
        }
        None => {
            let x = unit(sub(b.p[1], b.p[0]));
            (Surface::Plane(Ax { o: b.p[0], z: cross(d, x), x: d, y: x }), sub(edge, b.p[0]))
        }
    };
    let uv = surf.invert(match b.ball { Some((c, r)) => madd(c, inside, r), None => b.p[0] }, None);
    let rev = dot(surf.normal(uv[0], uv[1]), inside) < 0.0;
    let ends = [0, 1].map(|k| [lines[0].at(lt[0][k]), lines[1].at(lt[1][k])]);
    let mid = [at(t[0])?, at(t[1])?].map(|a| a.ball.map(|b| b.0));
    Some(Sweep { lines, t, lt, cut: [None, None], also: Default::default(), surf, rev, ends, mid, off: 0.0 })
}

/// Where a flat wall cuts such a blend, from a to b: a line, a circle or an ellipse.
pub(super) fn flat_cut(blend: &Surface, wall: &Ax, a: P3, b: P3) -> Option<(Curve, f64, f64)> {
    match blend {
        Surface::Plane(_) => Some((Curve::Line { p: a, d: unit(sub(b, a)) }, 0.0, dist(a, b))),
        Surface::Cyl(c, r) => {
            let k = dot(c.z, wall.z);
            if k.abs() < 1e-3 {
                return None;
            }
            let o = madd(c.o, c.z, dot(sub(wall.o, c.o), wall.z) / k);
            // The blend takes less than half a turn, from a to b.
            let z = if dot(cross(sub(a, o), sub(b, o)), wall.z) > 0.0 { wall.z } else { mul(wall.z, -1.0) };
            let l = sub(c.z, mul(z, dot(c.z, z)));
            let (curve, x, y, h) = if len(l) < 1e-9 {
                let x = unit(sub(a, o));
                let x = unit(sub(x, mul(z, dot(x, z))));
                let ax = Ax { o, z, x, y: cross(z, x) };
                (Curve::Circle { ax, r: *r }, ax.x, ax.y, *r)
            } else {
                let x = unit(l);
                let ax = Ax { o, z, x, y: cross(z, x) };
                (Curve::Ellipse { ax, a: r / k.abs(), b: *r }, ax.x, ax.y, r / k.abs())
            };
            let at = |p: P3| { let w = sub(p, o); (dot(w, y) / r).atan2(dot(w, x) / h) };
            let (t0, mut t1) = (at(a), at(b));
            if t1 < t0 {
                t1 += TAU;
            }
            (t1 - t0 < PI).then_some((curve, t0, t1))
        }
        _ => None,
    }
}
