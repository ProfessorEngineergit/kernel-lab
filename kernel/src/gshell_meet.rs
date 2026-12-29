//! Where two moved walls of a shell meet, as whole curves: lines, circles and ellipses of the
//! elementary surfaces, whatever their faces' boundaries. Two surfaces round one axis are two
//! lines or circles in the half plane beside it, so their common circles are the points where
//! those profiles cross.

use crate::geom::*;
use crate::gshell_sheet::{Core, Sheet};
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
        // Its profile, every point as far along the wall as the plane is.
        (Plane(p), Extrusion(c, d)) | (Extrusion(c, d), Plane(p)) if !crate::budget::env_on!("BZK_NO_PROFILE_SECTION") => {
            let n = normal(p);
            let s = dot(n, *d);
            if s.abs() < 1e-3 * len(*d) {
                return Meets::Open;
            }
            Meets::Curves(slid(c, n, dot(n, p.o), *d).into_iter().collect())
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

/// A curve with each point moved along d into the plane of normal n at the height h: of the same kind, and
/// over the same parameters but for a circle's or an ellipse's.
fn slid(c: &Curve, n: P3, h: f64, d: P3) -> Option<Curve> {
    let s = dot(n, d);
    let point = |p: P3| madd(p, d, (h - dot(n, p)) / s);
    let way = |v: P3| madd(v, d, -dot(n, v) / s);
    let (ax, a, b) = match c {
        Curve::Line { p, d } => {
            let v = way(*d);
            return Some(Curve::Line { p: point(*p), d: mul(v, 1.0 / len(v)) });
        }
        Curve::Nurbs(_) => return Some(c.mapped(&point, &way)),
        Curve::Circle { ax, r } => (ax, *r, *r),
        Curve::Ellipse { ax, a, b } => (ax, *a, *b),
    };
    // Two conjugate half diameters, and the main ones of that ellipse.
    let (u, v) = (way(mul(ax.x, a)), way(mul(ax.y, b)));
    let t = 0.5 * (2.0 * dot(u, v)).atan2(dot(u, u) - dot(v, v));
    let (x, y) = (add(mul(u, t.cos()), mul(v, t.sin())), sub(mul(v, t.cos()), mul(u, t.sin())));
    let (a, b) = (len(x), len(y));
    if !(b > 1e-9 * a) {
        return None;
    }
    let (x, y) = (mul(x, 1.0 / a), mul(y, 1.0 / b));
    let ax = Ax { o: point(ax.o), z: cross(x, y), x, y };
    Some(if a - b < 1e-12 * a { Curve::Circle { ax, r: a } } else { Curve::Ellipse { ax, a, b } })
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
    let quick = !crate::budget::env_on!("BZK_NO_QUICK_ZEROS");
    let mut todo: Vec<(usize, usize)> = if quick { vec![(0, n)] } else { (0..=n).step_by(9).map(|k| (k, (k + 8).min(n))).collect() };
    while let Some((lo, hi)) = todo.pop() {
        let m = (lo + hi) / 2;
        let x = f(at(m));
        let far = x.abs() > reach * (hi - m).max(m - lo) as f64 + tau;
        if !far && hi - lo > 8 {
            todo.extend([(lo, m), (m + 1, hi)]);
            continue;
        }
        for i in lo..=hi {
            v[i] = if far || i == m { x } else { f(at(i)) };
        }
    }
    let mut out = Vec::new();
    // Zero all along: no crossing.
    if v.iter().all(|x| x.abs() < tau) {
        return out;
    }
    // The last halving there is; the way there is by chords.
    let between = |mut x: f64, mut y: f64, fx: f64| {
        let up = fx > 0.0;
        if quick {
            let (mut fx, mut fy, mut side) = (fx, f(y), 0);
            let mut best = 0.5 * (x + y);
            for i in 0..16 {
                let m = if i % 5 == 4 { 0.5 * (x + y) } else { x + (y - x) * fx / (fx - fy) };
                if !(m > x && m < y) {
                    break;
                }
                let g = f(m);
                let near = (m - best).abs() <= 4.0 * f64::EPSILON * (x.abs() + y.abs());
                best = m;
                if (g > 0.0) == up {
                    (x, fx) = (m, g);
                    if side == 1 { fy *= 0.5 }
                    side = 1;
                } else {
                    (y, fy) = (m, g);
                    if side == 2 { fx *= 0.5 }
                    side = 2;
                }
                if g == 0.0 || near {
                    break;
                }
            }
            // Both sides of it as near as they go.
            let mut d = 4.0 * f64::EPSILON * (x.abs() + y.abs());
            for _ in 0..8 {
                let (p, q) = (best - d, best + d);
                let (l, h) = (p <= x || (f(p) > 0.0) == up, q >= y || (f(q) > 0.0) != up);
                if l { x = x.max(p) } else { y = p }
                if h { y = y.min(q) } else if l { x = q }
                if l && h {
                    break;
                }
                d *= 8.0;
            }
        }
        for _ in 0..100 {
            let m = 0.5 * (x + y);
            if m == x || m == y {
                break;
            }
            if (f(m) > 0.0) == up { x = m } else { y = m }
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
        // (No nearer to zero than its fall over what is left of the stretch lets it.)
        let clear = (0..80).any(|_| {
            let (m0, m1) = (x + (y - x) * 0.382, x + (y - x) * 0.618);
            let (g0, g1) = (g(m0), g(m1));
            if quick && g0.min(g1) > 0.7 * speed * (y - x) + 2.0 * tau {
                return true;
            }
            if g0 < g1 { y = m1 } else { x = m0 }
            false
        });
        if clear {
            continue;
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
    /// Whether it starts and ends where the surfaces touch.
    pub touch: [bool; 2],
    /// How far it strays from them.
    pub dev: f64,
}

/// A point where two surfaces touch and their common curve crosses itself: on the first one, and
/// up to four ways out of it, as angles in units of the grid's cells.
struct Node {
    uv: P2,
    ways: Vec<f64>,
}

/// The surface's parameters over the part of space in the box: ranges, and whether each goes
/// round.
fn range(s: &Surface, bx: &[P3; 2]) -> [(f64, f64, bool); 2] {
    let corners = (0..8).map(|k| [0, 1, 2].map(|i| bx[(k >> i) & 1][i]));
    let span = |f: &dyn Fn(P3) -> f64| corners.clone().map(|p| f(p)).fold((f64::INFINITY, f64::NEG_INFINITY), |m, x| (m.0.min(x), m.1.max(x)));
    // Seen from an axis outside it the box takes up a part of the turn only.
    let turn = |a: &Ax| {
        let mut at = corners.clone().map(|p| { let q = a.local(p); q[1].atan2(q[0]).rem_euclid(TAU) }).collect::<Vec<_>>();
        at.sort_by(|a, b| a.total_cmp(b));
        let gap = |i: usize| if i < 7 { at[i + 1] - at[i] } else { at[0] + TAU - at[7] };
        let k = (0..8).max_by(|&i, &j| gap(i).total_cmp(&gap(j))).unwrap();
        if gap(k) > 0.51 * TAU { let from = at[(k + 1) % 8]; (from - 0.01, from + TAU - gap(k) + 0.01, false) } else { (0.0, TAU, true) }
    };
    let round = (0.0, TAU, true);
    let straight = |x: (f64, f64)| (x.0, x.1, false);
    match s {
        Surface::Plane(a) => [straight(span(&|p| a.local(p)[0])), straight(span(&|p| a.local(p)[1]))],
        Surface::Cyl(a, _) => [turn(a), straight(span(&|p| a.local(p)[2]))],
        Surface::Cone(a, r, ang) => {
            // On its own side of the apex.
            let (lo, hi) = span(&|p| a.local(p)[2] / ang.cos());
            let apex = -r / ang.sin();
            [turn(a), if ang.sin() > 0.0 { (lo.max(apex), hi, false) } else { (lo, hi.min(apex), false) }]
        }
        Surface::Torus(a, ..) => [turn(a), round],
        Surface::Sphere(..) => [round, (-0.25 * TAU, 0.25 * TAU, false)],
        // (A fitted wall ends.)
        s => { let (u, v) = s.domain(); [(u[0], u[1], false), (v[0], v[1], false)] }
    }
}

/// The common curves of two elementary surfaces within a box, where they have no closed form: the
/// zero lines of the distance from b in a's parameters, followed from cell to cell of a grid. None
/// where they nearly touch or the lines do not come out clear. Stretches all of whose points are
/// `dead` (no use, nor anything within the given distance of them) are left out.
pub(crate) fn trace(sa: &Sheet, sb: &Sheet, bx: &[P3; 2], tol: f64, scale: f64, dead: &dyn Fn(P3, f64) -> bool) -> Option<Vec<Traced>> {
    let (a, b) = (&sa.surf, &sb.surf);
    let [(u0, u1, ur), (v0, v1, vr)] = range(a, bx);
    if !(u1 - u0 > tol && v1 - v0 > tol) {
        return Some(vec![]);
    }
    let speed = |s: &Surface| match s {
        Surface::Cyl(_, r) => (*r, 1.0),
        Surface::Sphere(_, r) => (*r, *r),
        Surface::Torus(_, rr, r) => (rr + r, *r),
        Surface::Plane(_) | Surface::Cone(..) => (1.0, 1.0),
        s => {
            let mut m: P2 = [0.0; 2];
            for i in 0..=12 {
                for j in 0..=12 {
                    let (_, a, b) = s.d1(u0 + (u1 - u0) * i as f64 / 12.0, v0 + (v1 - v0) * j as f64 / 12.0);
                    m = [m[0].max(len(a)), m[1].max(len(b))];
                }
            }
            (1.1 * m[0], 1.1 * m[1])
        }
    };
    let ru = if let Surface::Cone(_, r, ang) = a { (r + v0 * ang.sin()).abs().max((r + v1 * ang.sin()).abs()) } else { speed(a).0 };
    let rv = speed(a).1;
    // Cells a small part of the finer surface's size.
    let size = match b {
        Surface::Cyl(_, r) | Surface::Sphere(_, r) | Surface::Torus(_, _, r) => *r,
        _ => match &sb.core {
            Core::Tube { r, .. } => *r,
            _ => f64::INFINITY,
        },
    };
    let lu = (u1 - u0) * ru;
    let lv = (v1 - v0) * rv;
    let count = |l: f64| ((l / (0.15 * size.min(lu).min(lv.max(0.01 * lu)))).ceil()).clamp(48.0, 400.0) as usize;
    let (nu, nv) = (count(lu), count(lv));
    let f = |u: f64, v: f64| sb.dist(a.at(u, v));
    // The grid starts off the round surfaces' own zero, where edges like to lie.
    let (u0, u1) = if ur { (u0 + 0.0123, u1 + 0.0123) } else { (u0, u1) };
    let (v0, v1) = if vr { (v0 + 0.0171, v1 + 0.0171) } else { (v0, v1) };
    let uv = |i: usize, j: usize| [u0 + (u1 - u0) * i as f64 / nu as f64, v0 + (v1 - v0) * j as f64 / nv as f64];
    let mut val = vec![0.0; (nu + 1) * (nv + 1)];
    let at = |i: usize, j: usize| i * (nv + 1) + j;
    // Whole blocks of the grid lie farther from b than they are wide; the others in four.
    let (du, dv) = (1.001 * ru * (u1 - u0) / nu as f64, 1.001 * rv * (v1 - v0) / nv as f64);
    let mut blocks: Vec<([usize; 4], Option<P2>)> = Vec::new();
    const BLOCK: usize = 32;
    for bi in (0..=nu).step_by(BLOCK) {
        blocks.extend((0..=nv).step_by(BLOCK).map(|bj| ([bi, (bi + BLOCK - 1).min(nu), bj, (bj + BLOCK - 1).min(nv)], None)));
    }
    while let Some(([i0, i1, j0, j1], near)) = blocks.pop() {
        let (mi, mj) = ((i0 + i1) / 2, (j0 + j1) / 2);
        let q = uv(mi, mj);
        let (x, foot) = sb.dist_from(a.at(q[0], q[1]), near);
        // (A few cells on the foot is near this one.)
        let foot = foot.filter(|_| i1 - i0 < 4 && j1 - j0 < 4);
        if x.abs() > (i1 - mi) as f64 * du + (j1 - mj) as f64 * dv + tol || i0 == i1 && j0 == j1 {
            for i in i0..=i1 {
                val[at(i, j0)..=at(i, j1)].fill(x);
            }
            continue;
        }
        for (a, b) in [(i0, mi), (mi + 1, i1)] {
            for (c, d) in [(j0, mj), (mj + 1, j1)] {
                if a <= b && c <= d {
                    blocks.push(([a, b, c, d], foot));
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
    let num = |k: Key| (k.0 as usize * (nu + 1) + k.1) * (nv + 1) + k.2;
    // What each crossed line is linked with: none, one or two others (or too many).
    let mut links: Vec<(u8, [Key; 2])> = vec![(0, [(false, 0, 0); 2]); 2 * (nu + 1) * (nv + 1)];
    let mut hit_keys: Vec<Key> = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            let c = [up(i, j), up(i + 1, j), up(i + 1, j + 1), up(i, j + 1)];
            let sides: [Key; 4] = [(true, i, j), (false, i + 1, j), (true, i, j + 1), (false, i, j)];
            let hit: Vec<usize> = (0..4).filter(|&k| c[k] != c[(k + 1) % 4]).collect();
            let mut link = |x: usize, y: usize| {
                let (x, y) = (key(sides[x]), key(sides[y]));
                for (x, y) in [(x, y), (y, x)] {
                    let l = &mut links[num(x)];
                    if l.0 == 0 {
                        hit_keys.push(x);
                    }
                    if l.0 < 2 {
                        l.1[l.0 as usize] = y;
                    }
                    l.0 = (l.0 + 1).min(3);
                }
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
    let say = |x: &str| if std::env::var_os("BZK_DEBUG_SHELL").is_some() { eprintln!("  trace: {x}") };
    let too_many = hit_keys.iter().any(|&k| links[num(k)].0 > 2);
    hit_keys.sort();
    let links = |k: Key| { let l = &links[num(k)]; &l.1[..l.0.min(2) as usize] };
    if too_many {
        say("no lines");
        return None;
    }
    let point = |k: Key| -> P2 {
        let (d, i, j) = k;
        let (p, q) = (uv(i, j), if d { uv(i + 1, j) } else { uv(i, j + 1) });
        let mut near = None;
        let mut g = |t: f64| {
            let (x, foot) = sb.dist_from(a.at(p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t), near);
            near = foot.or(near);
            x
        };
        // Between the ends all along: a chord's zero, and a half where that gains too little.
        let (mut x, mut y) = (0.0, 1.0);
        let (mut gx, mut gy) = (g(0.0), g(1.0));
        let s = gx > 0.0;
        let mut side = 0;
        for k in 0..60 {
            let w: f64 = y - x;
            if w < 1e-16 || gx.abs().min(gy.abs()) < 1e-15 * scale {
                break;
            }
            let c = x + w * gx / (gx - gy);
            let m = if k % 4 == 3 || !(c > x && c < y) { 0.5 * (x + y) } else { c };
            let gm = g(m);
            if (gm > 0.0) == s {
                (x, gx) = (m, gm);
                if side == 1 { gy *= 0.5 }
                side = 1;
            } else {
                (y, gy) = (m, gm);
                if side == 2 { gx *= 0.5 }
                side = 2;
            }
        }
        let m = if gx.abs() < gy.abs() { x } else { y };
        [p[0] + (q[0] - p[0]) * m, p[1] + (q[1] - p[1]) * m]
    };
    let mut done = vec![false; 2 * (nu + 1) * (nv + 1)];
    let mut lines: Vec<(Vec<crate::gbool::XS>, bool)> = Vec::new();
    // Lines that leave the range first, from their ends; then the closed ones.
    let starts: Vec<Key> = hit_keys.iter().copied().filter(|&k| links(k).len() == 1).chain(hit_keys.iter().copied()).collect();
    for s in starts {
        if done[num(s)] {
            continue;
        }
        let closed = links(s).len() == 2;
        let mut run = vec![s];
        done[num(s)] = true;
        let mut last = s;
        while let Some(&n) = links(last).iter().find(|n| !done[num(**n)]) {
            done[num(n)] = true;
            run.push(n);
            last = n;
        }
        if closed {
            run.push(s);
        }
        let mut xs: Vec<crate::gbool::XS> = Vec::with_capacity(run.len());
        for (i, &k) in run.iter().enumerate() {
            let mut q = point(k);
            // (A closed line ends where it began, whatever lies close before that.)
            if closed && i + 1 == run.len() && xs.len() > 1 && dist(xs[xs.len() - 1].p, xs[0].p) < 10.0 * tol {
                xs.pop();
            }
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
            let ub = sb.invert(p, last.map(|l| l.ub));
            xs.push(crate::gbool::XS { p, ua: q, ub, d: [0.0; 3] });
        }
        if xs.len() >= 3 {
            lines.push((xs, closed));
        }
    }
    let cell = [(u1 - u0) / nu as f64, (v1 - v0) / nv as f64];
    let mut out = Vec::new();
    let lines = if sb.elementary() { lines } else { lines.into_iter().flat_map(|l| on_sheet(a, sb, l, tol)).flat_map(|l| without_leaps(sb, l)).collect() };
    for (mut xs, closed, touch) in at_nodes(a, sb, lines, cell, [ur, vr], tol)? {
        let n = xs.len();
        let step = |k: usize| {
            let q = |i: usize| dist(xs[i].p, xs[k].p);
            q(k.saturating_sub(1)).max(q((k + 1).min(n - 1)))
        };
        let off: Vec<bool> = (0..n).map(|k| dead(xs[k].p, step(k))).collect();
        let mut runs: Vec<(Vec<crate::gbool::XS>, bool, [bool; 2])> = Vec::new();
        if !off.contains(&true) {
            runs.push((xs, closed, touch));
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
                runs.push((xs[k.saturating_sub(1)..(e + 1).min(xs.len())].to_vec(), false, [touch[0] && k <= 1, touch[1] && e + 1 >= xs.len()]));
                k = e;
            }
        }
        'run: for (mut xs, closed, touch) in runs {
            if xs.len() < 2 {
                continue;
            }
            let n = xs.len();
            for k in 0..n {
                // (Where they touch the way on is known.)
                if k == 0 && touch[0] || k + 1 == n && touch[1] {
                    continue;
                }
                let w = cross(unit(a.normal(xs[k].ua[0], xs[k].ua[1])), unit(b.normal(xs[k].ub[0], xs[k].ub[1])));
                // Nearly touching: their line of contact is the smooth joints' to tell.
                if !(len(w) > 1e-3) {
                    say(&format!("touch at {:?}", xs[k].p));
                    continue 'run;
                }
                let way = sub(xs[(k + 1).min(n - 1)].p, xs[k.saturating_sub(1)].p);
                xs[k].d = mul(unit(w), if dot(w, way) < 0.0 { -1.0 } else { 1.0 });
            }
            let (n, ends) = (xs.len(), [xs[0].p, xs[xs.len() - 1].p]);
            let fit = 1e-7_f64.max(1e-10 * scale).min(tol);
            let first = if touch[0] { lead(a, b, &mut xs, fit, scale) } else { None };
            xs.reverse();
            let last = if touch[1] { lead(a, b, &mut xs, fit, scale) } else { None };
            xs.reverse();
            let edge = crate::gbool::build_edge(a, b, xs, fit, scale).map(|x| {
                let x = first.into_iter().fold(x, |x, p| lengthen(x, p, true, a, b));
                last.into_iter().fold(x, |x, p| lengthen(x, p, false, a, b))
            });
            let x = match edge {
                Ok(x) if x.dev <= 4.0 * tol => x,
                Ok(x) => {
                    say(&format!("off {:e}: {n} points {ends:?}", x.dev));
                    continue;
                }
                Err(e) => {
                    say(&format!("{n} points {ends:?}: {e}"));
                    continue;
                }
            };
            out.push(Traced { c: x.curve, end: x.t1, pcs: [x.pa, x.pb], closed, touch, dev: x.dev });
        }
    }
    Some(out)
}

/// Takes the first piece off a line that starts where the surfaces touch: so near to that point
/// they are no longer told apart, and no point of both is found by Newton's method. The piece is
/// made as short as it takes to lie on both, and is given back with its two ends (their
/// directions along the line; the line's own is turned where it was reversed).
fn lead(a: &Surface, b: &Surface, xs: &mut Vec<crate::gbool::XS>, tol: f64, scale: f64) -> Option<[crate::gbool::XS; 2]> {
    use crate::gbool::{XS, hermite2, hermite3, surf_surf};
    let turn = if dot(xs[0].d, sub(xs[1].p, xs[0].p)) < 0.0 { -1.0 } else { 1.0 };
    let o = XS { d: mul(xs[0].d, turn), ..xs[0] };
    for _ in 0..24 {
        let z = XS { d: mul(xs[1].d, turn), ..xs[1] };
        let h = dist(o.p, z.p);
        let (oa, za, ob, zb) = (crate::gbool::duv(a, o.ua, o.d), crate::gbool::duv(a, z.ua, z.d), crate::gbool::duv(b, o.ub, o.d), crate::gbool::duv(b, z.ub, z.d));
        let on = |s: f64| (hermite3(o.p, o.d, z.p, z.d, h, s), hermite2(o.ua, oa, z.ua, za, h, s), hermite2(o.ub, ob, z.ub, zb, h, s));
        if (1..8).all(|k| {
            let (p, ua, ub) = on(k as f64 / 8.0);
            dist(p, a.at(ua[0], ua[1])).max(dist(p, b.at(ub[0], ub[1]))) <= tol
        }) {
            if xs.len() < 3 {
                return None;
            }
            xs.remove(0);
            return Some([o, z]);
        }
        let (p, ua, ub) = on(0.5);
        let (ua, ub, p) = surf_surf(a, b, ua, ub, p, unit(sub(z.p, o.p)), scale)?;
        let w = cross(unit(a.normal(ua[0], ua[1])), unit(b.normal(ub[0], ub[1])));
        let d = mul(unit(w), if dot(w, sub(z.p, o.p)) * turn < 0.0 { -1.0 } else { 1.0 });
        xs.insert(1, XS { p, ua, ub, d });
    }
    None
}

/// An edge longer by a piece before its start (given from its far end on) or after its end.
fn lengthen(x: crate::gbool::XEdge, [o, z]: [crate::gbool::XS; 2], front: bool, a: &Surface, b: &Surface) -> crate::gbool::XEdge {
    let (PCurve::Spline { knots, poles: pa }, PCurve::Spline { poles: pb, .. }, Curve::Nurbs(c)) = (&x.pa, &x.pb, &x.curve) else { return x };
    let h = dist(o.p, z.p);
    // The middle poles of the piece, seen from the point of touch.
    let inner = |s: &Surface, u: P2, v: P2| {
        let (d, e) = (crate::gbool::duv(s, u, o.d), crate::gbool::duv(s, v, z.d));
        [[u[0] + d[0] * h / 3.0, u[1] + d[1] * h / 3.0], [v[0] - e[0] * h / 3.0, v[1] - e[1] * h / 3.0]]
    };
    let (ia, ib) = (inner(a, o.ua, z.ua), inner(b, o.ub, z.ub));
    let ip = [madd(o.p, o.d, h / 3.0), madd(z.p, z.d, -h / 3.0)];
    let p3 = c.pw.iter().map(|q| [q[0], q[1], q[2]]);
    fn put<T: Copy>(front: bool, x: impl Iterator<Item = T>, end: T, i: [T; 2]) -> Vec<T> {
        if front { [end, i[0], i[1]].into_iter().chain(x).collect() } else { x.chain([i[1], i[0], end]).collect() }
    }
    let ts: Vec<f64> = if front { std::iter::once(0.0).chain(knots.iter().map(|t| t + h)).collect() } else { knots.iter().copied().chain([x.t1 + h]).collect() };
    // (The curve's own poles leave out the points between pieces.)
    let mut p3: Vec<P3> = put(front, p3, o.p, ip);
    p3.remove(if front { 3 } else { p3.len() - 4 });
    let n = ts.len() - 1;
    let mults: Vec<usize> = (0..=n).map(|i| if i == 0 || i == n { 4 } else { 2 }).collect();
    crate::gbool::XEdge {
        curve: Curve::Nurbs(Shared::new(Nurbs::new(3, &p3, None, &ts, &mults))),
        t1: ts[n],
        pa: PCurve::Spline { knots: ts.clone().into(), poles: put(front, pa.iter().copied(), o.ua, ia).into() },
        pb: PCurve::Spline { knots: ts.into(), poles: put(front, pb.iter().copied(), o.ub, ib).into() },
        dev: x.dev,
    }
}

/// The stretches of a line that lie on the second wall itself: a fitted one ends, though the
/// distance from it goes on.
fn on_sheet(a: &Surface, sb: &Sheet, (mut xs, closed): (Vec<crate::gbool::XS>, bool), tol: f64) -> Vec<(Vec<crate::gbool::XS>, bool)> {
    use crate::gbool::XS;
    let (du, dv) = sb.surf.domain();
    let on = |x: &XS| [du, dv].iter().zip(x.ub).all(|(d, q)| { let e = 1e-7 * (d[1] - d[0]); q > d[0] + e && q < d[1] - e });
    // Followed round a wall that closes on itself its parameters go on past its range.
    if let Core::Moved(m, _) = &sb.core {
        for (k, (per, d)) in [(m.s.uperiod(), du), (m.s.vperiod(), dv)].into_iter().enumerate() {
            let Some(t) = per else { continue };
            xs.iter_mut().for_each(|x| x.ub[k] += t * ((0.5 * (d[0] + d[1]) - x.ub[k]) / t).round());
        }
    }
    if xs.iter().all(on) {
        return vec![(xs, closed)];
    }
    let Some(first) = xs.iter().position(|x| !on(x)) else { return vec![] };
    if closed {
        // From a point beside the wall round to it again; what comes after the old start is a turn on.
        let (o, z) = (xs[0].ua, xs[xs.len() - 1].ua);
        let tail: Vec<XS> = xs[1..=first].iter().map(|x| XS { ua: [x.ua[0] + z[0] - o[0], x.ua[1] + z[1] - o[1]], ..*x }).collect();
        xs.drain(..first);
        xs.extend(tail);
    }
    // On the common curve near the parameters q of the first wall.
    let point = |mut q: P2, ub: P2| -> Option<XS> {
        for _ in 0..20 {
            let (p, x, y) = a.d1(q[0], q[1]);
            let (d, n) = (sb.dist(p), sb.grad(p, 1e-6));
            let g = [dot(n, x), dot(n, y)];
            // The shortest step in space, near enough.
            let w = [g[0] / dot(x, x), g[1] / dot(y, y)];
            let m = g[0] * w[0] + g[1] * w[1];
            if !(m > 1e-12) {
                return None;
            }
            q = [q[0] - d * w[0] / m, q[1] - d * w[1] / m];
            if d.abs() < 1e-3 * tol {
                let p = a.at(q[0], q[1]);
                return Some(XS { p, ua: q, ub: sb.invert(p, Some(ub)), d: [0.0; 3] });
            }
        }
        None
    };
    // The last point on the way from x, on the wall, to y beside it.
    let last = |x: &XS, y: &XS| -> Option<XS> {
        let (mut lo, mut hi) = (0.0, 1.0);
        let mut best = None;
        for _ in 0..24 {
            let m = 0.5 * (lo + hi);
            let q = [x.ua[0] + (y.ua[0] - x.ua[0]) * m, x.ua[1] + (y.ua[1] - x.ua[1]) * m];
            match point(q, x.ub).filter(on) {
                Some(z) => { lo = m; best = Some(z) }
                None => hi = m,
            }
        }
        best.filter(|z| dist(z.p, x.p) > 10.0 * tol)
    };
    let mut out = Vec::new();
    let mut k = 0;
    while k < xs.len() {
        if !on(&xs[k]) {
            k += 1;
            continue;
        }
        let e = (k..xs.len()).find(|&e| !on(&xs[e])).unwrap_or(xs.len());
        let mut run: Vec<XS> = Vec::new();
        if k > 0 {
            run.extend(last(&xs[k], &xs[k - 1]));
        }
        run.extend_from_slice(&xs[k..e]);
        if e < xs.len() {
            run.extend(last(&xs[e - 1], &xs[e]));
        }
        if run.len() > 1 {
            out.push((run, false));
        }
        k = e;
    }
    out
}

/// The stretches of a line between leaps of its foot: where the wall is moved by more than it is
/// round, points beside each other on the line are nearest to places of the face far apart.
fn without_leaps(sb: &Sheet, (xs, closed): (Vec<crate::gbool::XS>, bool)) -> Vec<(Vec<crate::gbool::XS>, bool)> {
    let foot: Vec<Option<P3>> = xs.iter().map(|x| sb.foot(x.ub)).collect();
    let leap = |k: usize| matches!((foot[k - 1], foot[k]), (Some(a), Some(b)) if dist(a, b) > 20.0 * dist(xs[k - 1].p, xs[k].p));
    let cuts: Vec<usize> = (1..xs.len()).filter(|&k| leap(k)).collect();
    if cuts.is_empty() {
        return vec![(xs, closed)];
    }
    let mut out = Vec::new();
    let mut from = 0;
    for k in cuts.into_iter().chain([xs.len()]) {
        if k - from > 1 {
            out.push((xs[from..k].to_vec(), false));
        }
        from = k;
    }
    out
}

/// Where the lines pass a point in which the surfaces touch: the grid joins them up any way there,
/// so they are taken apart and each is led to the point itself. None where the surfaces touch
/// along more than a point.
fn at_nodes(a: &Surface, sb: &Sheet, lines: Vec<(Vec<crate::gbool::XS>, bool)>, cell: P2, round: [bool; 2], tol: f64) -> Option<Vec<(Vec<crate::gbool::XS>, bool, [bool; 2])>> {
    use crate::gbool::XS;
    if std::env::var_os("BZK_NO_SHELL_TOUCH").is_some() {
        return Some(lines.into_iter().map(|(l, closed)| (l, closed, [false; 2])).collect());
    }
    let b = &sb.surf;
    const REACH: f64 = 2.5;
    let angle = |uv: P2, ub: P2| len(cross(unit(a.normal(uv[0], uv[1])), unit(b.normal(ub[0], ub[1]))));
    // From x to y in cells, the short way round.
    let off = |x: P2, y: P2| {
        [0, 1].map(|k| {
            let d = y[k] - x[k];
            (if round[k] { d - TAU * (d / TAU).round() } else { d }) / cell[k]
        })
    };
    let on = |o: P2, r: f64, w: f64| [o[0] + cell[0] * r * w.cos(), o[1] + cell[1] * r * w.sin()];
    let f = |q: P2| sb.dist(a.at(q[0], q[1]));
    // The distance's slope along the surface, per cell.
    let slope = |q: P2| {
        let (p, du, dv) = a.d1(q[0], q[1]);
        let n = sb.grad(p, 1e-6 * len(mul(du, cell[0])).max(len(mul(dv, cell[1]))));
        [dot(n, du) * cell[0], dot(n, dv) * cell[1]]
    };
    let bend = |q: P2| {
        let h = 1e-2;
        let g = [0, 1].map(|k| {
            let (mut x, mut y) = (q, q);
            x[k] -= h * cell[k];
            y[k] += h * cell[k];
            let (x, y) = (slope(x), slope(y));
            [(y[0] - x[0]) / (2.0 * h), (y[1] - x[1]) / (2.0 * h)]
        });
        [g[0][0], 0.5 * (g[0][1] + g[1][0]), g[1][1]]
    };
    let mut nodes: Vec<Node> = Vec::new();
    for (xs, closed) in &lines {
        let n = xs.len();
        let w: Vec<f64> = xs.iter().map(|x| angle(x.ua, x.ub)).collect();
        for k in 0..n {
            let at = |i: isize| {
                let i = k as isize + i;
                if *closed { w[i.rem_euclid(n as isize - 1) as usize] } else if i < 0 || i >= n as isize { f64::INFINITY } else { w[i as usize] }
            };
            if !(w[k] < 0.6 && w[k] <= at(-1) && w[k] <= at(1)) || nodes.iter().any(|x| { let d = off(x.uv, xs[k].ua); d[0].hypot(d[1]) < REACH }) {
                continue;
            }
            // Where the distance stands still.
            let mut q = xs[k].ua;
            let mut far = f64::INFINITY;
            for _ in 0..30 {
                let (g, h) = (slope(q), bend(q));
                let det = h[0] * h[2] - h[1] * h[1];
                let d = [-(g[0] * h[2] - g[1] * h[1]) / det, -(g[1] * h[0] - g[0] * h[1]) / det];
                far = d[0].hypot(d[1]);
                if !far.is_finite() {
                    break;
                }
                let s = (1.0 / far).min(1.0);
                q = [q[0] + s * d[0] * cell[0], q[1] + s * d[1] * cell[1]];
                if far < 1e-9 {
                    break;
                }
            }
            let d = off(xs[k].ua, q);
            if !(far < 1e-6 && d[0].hypot(d[1]) < 2.0 * REACH && f(q).abs() < tol) || nodes.iter().any(|x| { let d = off(x.uv, q); d[0].hypot(d[1]) < 1.0 }) {
                continue;
            }
            let h = bend(q);
            let (det, tr) = (h[0] * h[2] - h[1] * h[1], h[0].abs() + h[2].abs());
            if det.abs() < 1e-6 * tr * tr {
                return None;
            }
            // Of h(w) = 0, on either side: h0 c^2 + 2 h1 c s + h2 s^2.
            let mut ways = Vec::new();
            if det < 0.0 {
                let (m, e) = (0.5 * (h[0] + h[2]), (0.5 * (h[0] - h[2])).hypot(h[1]));
                let (w0, d) = (h[1].atan2(0.5 * (h[0] - h[2])), (-m / e).acos());
                for w in [0.5 * (w0 + d), 0.5 * (w0 - d)] {
                    ways.extend([w.rem_euclid(TAU), (w + 0.5 * TAU).rem_euclid(TAU)]);
                }
                ways.sort_by(|a, b| a.total_cmp(b));
            }
            nodes.push(Node { uv: q, ways });
        }
    }
    if nodes.is_empty() {
        return Some(lines.into_iter().map(|(xs, c)| (xs, c, [false; 2])).collect());
    }
    // The lines without what lies near a node, and which node each end came to.
    let mut out: Vec<(Vec<XS>, bool, [bool; 2])> = Vec::new();
    for (mut xs, closed) in lines {
        let by = |x: &XS| nodes.iter().position(|n| { let d = off(n.uv, x.ua); d[0].hypot(d[1]) < REACH });
        if !xs.iter().any(|x| by(x).is_some()) {
            out.push((xs, closed, [false; 2]));
            continue;
        }
        if closed {
            // From a point near a node round to it again.
            let k = xs.iter().position(|x| by(x).is_some()).unwrap();
            let n = xs.len();
            let turn = |x: &XS| {
                let (z, o) = (&xs[n - 1], &xs[0]);
                let on = |a: P2, b: P2, c: P2| [a[0] + b[0] - c[0], a[1] + b[1] - c[1]];
                XS { ua: on(x.ua, z.ua, o.ua), ub: on(x.ub, z.ub, o.ub), ..*x }
            };
            let tail: Vec<XS> = xs[1..=k].iter().map(turn).collect();
            xs = xs[k..].iter().copied().chain(tail).collect();
        }
        let mut k = 0;
        while k < xs.len() {
            if by(&xs[k]).is_some() {
                k += 1;
                continue;
            }
            let e = (k..xs.len()).find(|&e| by(&xs[e]).is_some()).unwrap_or(xs.len());
            let mut run = xs[k..e].to_vec();
            let mut touch = [false; 2];
            for (side, near) in [(0, k.checked_sub(1)), (1, (e < xs.len()).then_some(e))] {
                let Some(node) = near.map(|i| &nodes[by(&xs[i]).unwrap()]) else { continue };
                let end = if side == 0 { run[0] } else { run[run.len() - 1] };
                let d = off(node.uv, end.ua);
                let w = d[1].atan2(d[0]);
                let apart = |x: f64| ((x - w) / TAU - ((x - w) / TAU).round()).abs();
                let Some(i) = (0..node.ways.len()).min_by(|&i, &j| apart(node.ways[i]).total_cmp(&apart(node.ways[j]))) else { return None };
                // Between the middles of the sectors beside this way out.
                let m = node.ways.len();
                let lo = node.ways[i] - 0.5 * (node.ways[i] - node.ways[(i + m - 1) % m]).rem_euclid(TAU);
                let hi = node.ways[i] + 0.5 * (node.ways[(i + 1) % m] - node.ways[i]).rem_euclid(TAU);
                // In the turn the run is in.
                let o = [0, 1].map(|k| end.ua[k] - d[k] * cell[k]);
                let mut add = Vec::new();
                for r in [2.0, 1.4, 0.9, 0.5, 0.25] {
                    let (mut x, mut y) = (lo, hi);
                    let g = |w: f64| f(on(o, r, w));
                    let s = g(x) > 0.0;
                    if (g(y) > 0.0) == s {
                        return None;
                    }
                    for _ in 0..60 {
                        let m = 0.5 * (x + y);
                        if (g(m) > 0.0) == s { x = m } else { y = m }
                    }
                    let ua = on(o, r, 0.5 * (x + y));
                    let p = a.at(ua[0], ua[1]);
                    let ub = sb.invert(p, add.last().map_or(Some(end.ub), |x: &XS| Some(x.ub)));
                    add.push(XS { p, ua, ub, d: [0.0; 3] });
                }
                let (p, du, dv) = a.d1(o[0], o[1]);
                let way = unit(add_v(mul(du, cell[0] * node.ways[i].cos()), mul(dv, cell[1] * node.ways[i].sin())));
                add.push(XS { p, ua: o, ub: sb.invert(p, add.last().map(|x| x.ub)), d: if side == 0 { way } else { mul(way, -1.0) } });
                touch[side] = true;
                if side == 0 {
                    add.reverse();
                    add.extend(run);
                    run = add;
                } else {
                    run.extend(add);
                }
            }
            if run.len() >= 2 {
                out.push((run, false, touch));
            }
            k = e;
        }
    }
    Some(out)
}

fn add_v(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
