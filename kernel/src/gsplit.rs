//! Split of a general B-rep by a plane, with every topological decision exact (DESIGN.md,
//! "Exact plane split").
//!
//! The plane's equation h(p) = (p - o).n decides everything: vertices are below, on or above it
//! (within the tolerance); edges are cut at the analytic roots of h along their curves; on a face
//! the zero set of h is a set of iso-parameter lines for the cases handled here (a plane against
//! a plane, a cylinder, cone, sphere, torus or surface of revolution whose axis is normal to the
//! plane, a cylinder or extrusion parallel to it), so the pieces of every face follow from where
//! the face's boundary meets those lines, ordered along each line. Faces, edges and vertices
//! that lie on the plane are first-class: an edge on the plane joins the cut faces exactly when
//! the solid's wedge at the edge holds both sides of the plane there. No mesh decides topology;
//! anything else (a general intersection curve, a tangency) is refused.

use crate::fxhash::FxMap;
use crate::gbool::{assemble, faces_from_uses, local2, out_normal, Use};
use crate::gbrep::*;
use crate::geom::*;
use crate::tess::tessellate_labeled;
use std::f64::consts::{PI, TAU};

type R<T> = Result<T, String>;

#[derive(Clone, Copy)]
struct Pl {
    o: P3,
    n: P3,
}

impl Pl {
    fn h(&self, p: P3) -> f64 {
        dot(sub(p, self.o), self.n)
    }
}

fn sgn(x: f64, tau: f64) -> i8 {
    if x > tau {
        1
    } else if x < -tau {
        -1
    } else {
        0
    }
}

enum Roots {
    /// The whole curve lies on the plane.
    On,
    /// Parameters where the curve crosses the plane, inside (t0, t1), ascending.
    At(Vec<f64>),
}

/// Crossings of a curve with the plane over [t0, t1], away from the ends.
fn curve_roots(c: &Curve, t0: f64, t1: f64, pl: &Pl, tau: f64) -> R<Roots> {
    let away = |t: f64| t > t0 && t < t1 && dist(c.at(t), c.at(t0)) > tau && dist(c.at(t), c.at(t1)) > tau;
    let conic = |o: P3, bx: f64, by: f64| -> R<Roots> {
        // h(t) = a + bx cos t + by sin t.
        let a = pl.h(o);
        let r = bx.hypot(by);
        if r <= tau {
            return Ok(if a.abs() <= tau { Roots::On } else { Roots::At(Vec::new()) });
        }
        let k = -a / r;
        let phi = by.atan2(bx);
        if k.abs() > 1.0 + tau / r {
            return Ok(Roots::At(Vec::new()));
        }
        let into = |t: f64| t0 + (t - t0).rem_euclid(TAU);
        if (k.abs() - 1.0).abs() <= tau / r {
            let tt = into(if k > 0.0 { phi } else { phi + PI });
            if away(tt) {
                return Err("split: the plane touches an edge".into());
            }
            return Ok(Roots::At(Vec::new()));
        }
        let w = k.clamp(-1.0, 1.0).acos();
        let mut v: Vec<f64> = [into(phi + w), into(phi - w)].into_iter().filter(|&t| away(t)).collect();
        v.sort_by(|x, y| x.partial_cmp(y).unwrap());
        Ok(Roots::At(v))
    };
    match c {
        Curve::Line { p, d } => {
            let (a, b) = (pl.h(*p), dot(*d, pl.n));
            if b.abs() * (t1 - t0).abs() <= tau && pl.h(c.at(t0)).abs() <= tau {
                return Ok(Roots::On);
            }
            if b == 0.0 {
                return Ok(Roots::At(Vec::new()));
            }
            let t = -a / b;
            Ok(Roots::At(if away(t) { vec![t] } else { Vec::new() }))
        }
        Curve::Circle { ax, r } => conic(ax.o, r * dot(ax.x, pl.n), r * dot(ax.y, pl.n)),
        Curve::Ellipse { ax, a, b } => conic(ax.o, a * dot(ax.x, pl.n), b * dot(ax.y, pl.n)),
        Curve::Nurbs(nb) => {
            let n = (16 * nb.pw.len()).max(64);
            let ts: Vec<f64> = (0..=n).map(|i| t0 + (t1 - t0) * i as f64 / n as f64).collect();
            let hs: Vec<f64> = ts.iter().map(|&t| pl.h(c.at(t))).collect();
            if hs.iter().all(|x| x.abs() <= tau) {
                return Ok(Roots::On);
            }
            let mut v = Vec::new();
            // Samples on the plane (within tau) inside the edge are left out: between samples off
            // it on both sides the edge crosses once there (a spline symmetric about the plane is
            // sampled right on it); back to the same side it touches.
            let keep: Vec<usize> = (0..=n).filter(|&i| i == 0 || i == n || hs[i].abs() > tau).collect();
            for w in keep.windows(2) {
                if w[1] - w[0] > 1 && w[0] != 0 && w[1] != n && (w[1] - w[0] > 3 || hs[w[0]].signum() == hs[w[1]].signum()) {
                    return Err("split: an edge touches the plane between its ends".into());
                }
                if w[1] - w[0] > 4 {
                    return Err("split: an edge touches the plane between its ends".into());
                }
            }
            let (ts, hs): (Vec<f64>, Vec<f64>) = keep.iter().map(|&i| (ts[i], hs[i])).unzip();
            let n = ts.len() - 1;
            for i in 0..n {
                let (a, b) = (hs[i], hs[i + 1]);
                if (i == 0 && a.abs() <= tau) || (i + 1 == n && b.abs() <= tau) || a.signum() == b.signum() {
                    continue;
                }
                let (mut lo, mut hi, mut hl) = (ts[i], ts[i + 1], a);
                for _ in 0..80 {
                    let m = 0.5 * (lo + hi);
                    let hm = pl.h(c.at(m));
                    if hm.signum() == hl.signum() {
                        lo = m;
                        hl = hm;
                    } else {
                        hi = m;
                    }
                }
                let t = 0.5 * (lo + hi);
                if away(t) {
                    v.push(t);
                }
            }
            Ok(Roots::At(v))
        }
    }
}

/// A piece of an edge between crossings: parameters, end vertices (ids: original vertices, then
/// crossings), side of the plane (0: on it).
#[derive(Clone, Copy)]
struct Piece {
    t0: f64,
    t1: f64,
    v0: usize,
    v1: usize,
    sign: i8,
}

/// A line in a face's parameter space along which h = 0: points o + s * d; p points to h > 0.
#[derive(Clone)]
struct Iso {
    o: P2,
    d: P2,
    p: P2,
    kind: IsoKind,
}

#[derive(Clone)]
enum IsoKind {
    PlaneLine,
    U,
    V,
    /// v = f(u): the zero set as a graph over u (s = u).
    Graph(Graph),
}

/// h = 0 solved for v as a function of u on a surface that h crosses obliquely.
#[derive(Clone)]
enum Graph {
    /// Cylinder: h = h0 + r (bx cos u + by sin u) + a v.
    Cyl { h0: f64, r: f64, bx: f64, by: f64, a: f64 },
    /// Cone: h = h0 + (r + v sa) B(u) + a ca v, B = bx cos u + by sin u.
    Cone { h0: f64, r: f64, sa: f64, ca: f64, a: f64, bx: f64, by: f64 },
    /// Extrusion along d of a curve c: h = h(c(u)) + v dn.
    Ext { c: Box<Curve>, o: P3, n: P3, dn: f64 },
    /// B-spline surface whose h is strictly monotone in v over its whole domain (certified
    /// from the control net: every v-difference of the control values has sign `sv`).
    /// With `t` (transposed) the roles of u and v swap: the zero set is u = f(v), s = v.
    Nurbs { s: Box<NurbsS>, o: P3, n: P3, sv: f64, t: bool },
}

impl Graph {
    /// v and dv/du at u.
    fn f(&self, u: f64) -> (f64, f64) {
        match self {
            Graph::Cyl { h0, r, bx, by, a } => {
                let (s, c) = u.sin_cos();
                let (b, db) = (bx * c + by * s, -bx * s + by * c);
                (-(h0 + r * b) / a, -r * db / a)
            }
            Graph::Cone { h0, r, sa, ca, a, bx, by } => {
                let (s, c) = u.sin_cos();
                let (b, db) = (bx * c + by * s, -bx * s + by * c);
                let num = h0 + r * b;
                let den = sa * b + a * ca;
                (-num / den, -(r * db * den - num * sa * db) / (den * den))
            }
            Graph::Ext { c, o, n, dn } => {
                let (p, dp) = c.d1(u);
                (-dot(sub(p, *o), *n) / dn, -dot(dp, *n) / dn)
            }
            Graph::Nurbs { s, o, n, sv, t } => {
                // The one root of h(u, .) on the v domain (of h(., v) on the u domain when
                // transposed): bisection on the sign, Newton steps where they stay inside the
                // bracket. Returns (root, d root / d s).
                let (mut a, mut b) = if *t { s.ku.domain() } else { s.kv.domain() };
                let h = |v: f64| {
                    let (p, su, svv) = if *t { let (p, a1, b1) = s.d1(v, u); (p, b1, a1) } else { s.d1(u, v) };
                    (dot(sub(p, *o), *n), dot(su, *n), dot(svv, *n))
                };
                let (ha, _, _) = h(a);
                let (hb, _, _) = h(b);
                if ha * sv > 0.0 {
                    // h > 0 (in the increasing sense) on the whole v range: no root; the
                    // nearest end.
                    return (a, 0.0);
                }
                if hb * sv < 0.0 {
                    return (b, 0.0);
                }
                let mut v = if (hb - ha).abs() > 0.0 { (a - ha * (b - a) / (hb - ha)).clamp(a, b) } else { 0.5 * (a + b) };
                for _ in 0..200 {
                    let (hv, hu, hd) = h(v);
                    if hv == 0.0 {
                        return (v, if hd != 0.0 { -hu / hd } else { 0.0 });
                    }
                    if (hv > 0.0) == (*sv > 0.0) {
                        b = v;
                    } else {
                        a = v;
                    }
                    let nv = if hd != 0.0 { v - hv / hd } else { f64::NAN };
                    let nv = if nv > a && nv < b { nv } else { 0.5 * (a + b) };
                    if (nv - v).abs() <= 1e-15 * (1.0 + v.abs()) || b - a <= 1e-15 * (1.0 + v.abs()) {
                        v = nv;
                        break;
                    }
                    v = nv;
                }
                let (_, hu, hd) = h(v);
                (v, if hd != 0.0 { -hu / hd } else { 0.0 })
            }
        }
    }
    /// Sign of dh/dv at u (where the graph is finite).
    fn pside(&self, u: f64) -> R<f64> {
        match self {
            Graph::Cyl { a, .. } => Ok(a.signum()),
            Graph::Ext { dn, .. } => Ok(dn.signum()),
            Graph::Nurbs { sv, .. } => Ok(*sv),
            Graph::Cone { sa, ca, a, bx, by, .. } => {
                let m = sa.abs() * bx.hypot(*by) + (a * ca).abs();
                let den = sa * (bx * u.cos() + by * u.sin()) + a * ca;
                if den.abs() < 1e-6 * m {
                    return Err("split: a cone's intersection runs off to infinity in the face".into());
                }
                Ok(den.signum())
            }
        }
    }
    /// u = f(v) rather than v = f(u).
    fn trans(&self) -> bool {
        matches!(self, Graph::Nurbs { t: true, .. })
    }
    /// The surface parameters of the graph point at s.
    fn uv(&self, s: f64) -> (P2, P2) {
        let (x, dx) = self.f(s);
        if self.trans() { ([x, s], [dx, 1.0]) } else { ([s, x], [1.0, dx]) }
    }
    /// The side vector (toward h > 0) in the surface parameters at s.
    fn pvec(&self, s: f64) -> R<P2> {
        let p = self.pside(s)?;
        Ok(if self.trans() { [p, 0.0] } else { [0.0, p] })
    }
    /// Distance of uv from the graph, in its own direction.
    fn offset(&self, q: P2) -> f64 {
        if self.trans() {
            let (x, dx) = self.f(q[1]);
            (q[0] - x).abs() / (1.0 + dx.abs())
        } else {
            let (x, dx) = self.f(q[0]);
            (q[1] - x).abs() / (1.0 + dx.abs())
        }
    }
    /// Sign of dh/dv over [u0, u1], if it is the same everywhere and far from zero.
    fn side(&self, u0: f64, u1: f64) -> Option<f64> {
        match self {
            Graph::Cyl { a, .. } => Some(a.signum()),
            Graph::Ext { dn, .. } => Some(dn.signum()),
            Graph::Nurbs { sv, .. } => Some(*sv),
            Graph::Cone { sa, ca, a, bx, by, .. } => {
                let m = sa.abs() * bx.hypot(*by) + (a * ca).abs();
                let mut sg = 0.0;
                for k in 0..=256 {
                    let u = u0 + (u1 - u0) * k as f64 / 256.0;
                    let den = sa * (bx * u.cos() + by * u.sin()) + a * ca;
                    if den.abs() < 1e-4 * m || (sg != 0.0 && den.signum() != sg) {
                        return None;
                    }
                    sg = den.signum();
                }
                Some(sg)
            }
        }
    }
}

/// The zero set of h on a surface.
enum Zero {
    /// The surface lies in the plane.
    On,
    /// h has this sign on the whole surface (no zero).
    Side(i8),
    Lines(Vec<Iso>),
    General,
}

fn rot(d: P2) -> P2 {
    [-d[1], d[0]]
}

fn dot2(a: P2, b: P2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

/// Copies c + k * period inside [lo, hi] (all k), or c alone without a period.
fn copies(c: f64, period: Option<f64>, lo: f64, hi: f64, eps: f64) -> Vec<f64> {
    match period {
        None => vec![c],
        Some(p) => {
            let mut v = Vec::new();
            let mut x = c + p * ((lo - c) / p).floor();
            while x <= hi + eps {
                if x >= lo - eps {
                    v.push(x);
                }
                x += p;
            }
            v
        }
    }
}

/// Zero set of h on a face's surface; `ur`, `vr` are the face's parameter ranges (from its
/// boundary) for placing periodic copies.
fn zero_set(s: &Surface, pl: &Pl, tau: f64, scale: f64, ur: (f64, f64), vr: (f64, f64)) -> R<Zero> {
    let n = pl.n;
    // A line can lie just outside the boundary's range (a crossing at its very end, an edge or a
    // seam along the plane within the tolerance); one that no boundary crossing uses does nothing.
    let eps = 1e-9 + 1e-2 * (ur.1 - ur.0).min(vr.1 - vr.0).clamp(0.0, 1.0);
    let eps = if std::env::var_os("BZK_NO_LINE_EPS").is_some() { 1e-9 } else { eps };
    let ulines = |cs: Vec<(f64, f64)>| -> Zero {
        // (u, dh/du sign)
        let mut v = Vec::new();
        for (c, dh) in cs {
            for u in copies(c, s.uperiod(), ur.0, ur.1, eps) {
                v.push(Iso { o: [u, 0.0], d: [0.0, 1.0], p: [dh.signum(), 0.0], kind: IsoKind::U });
            }
        }
        Zero::Lines(v)
    };
    let vlines = |cs: Vec<(f64, f64)>| -> Zero {
        let mut v = Vec::new();
        for (c, dh) in cs {
            for vv in copies(c, s.vperiod(), vr.0, vr.1, eps) {
                v.push(Iso { o: [0.0, vv], d: [1.0, 0.0], p: [0.0, dh.signum()], kind: IsoKind::V });
            }
        }
        Zero::Lines(v)
    };
    let graph = |g: Graph| -> Zero {
        // The side vector is taken along the graph where it is needed (p_at).
        if g.trans() {
            let sd = g.side(vr.0, vr.1).unwrap_or(0.0);
            return Zero::Lines(vec![Iso { o: [0.0, 0.0], d: [0.0, 1.0], p: [sd, 0.0], kind: IsoKind::Graph(g) }]);
        }
        let sd = g.side(ur.0, ur.1).unwrap_or(0.0);
        Zero::Lines(vec![Iso { o: [0.0, 0.0], d: [1.0, 0.0], p: [0.0, sd], kind: IsoKind::Graph(g) }])
    };
    Ok(match s {
        Surface::Plane(ax) => {
            let (gx, gy, h0) = (dot(ax.x, n), dot(ax.y, n), pl.h(ax.o));
            let gl = gx.hypot(gy);
            if gl * scale <= tau {
                if h0.abs() <= tau { Zero::On } else { Zero::Side(sgn(h0, 0.0)) }
            } else {
                let p = [gx / gl, gy / gl];
                Zero::Lines(vec![Iso { o: [-h0 * p[0] / gl, -h0 * p[1] / gl], d: rot(p), p, kind: IsoKind::PlaneLine }])
            }
        }
        Surface::Cyl(ax, r) => {
            let (a, bx, by, h0) = (dot(ax.z, n), dot(ax.x, n), dot(ax.y, n), pl.h(ax.o));
            let bl = bx.hypot(by);
            if bl * r <= tau {
                vlines(vec![(-h0 / a, a)])
            } else if a.abs() * scale <= tau {
                // h = h0 + rr cos(u - phi)
                let rr = r * bl;
                let phi = by.atan2(bx);
                let k = -h0 / rr;
                if k.abs() > 1.0 + tau / rr {
                    Zero::Side(sgn(h0, 0.0))
                } else if (k.abs() - 1.0).abs() <= tau / rr {
                    let ut = if k > 0.0 { phi } else { phi + PI };
                    if copies(ut, Some(TAU), ur.0, ur.1, 1e-6).is_empty() {
                        // The touching line is outside this face: no zero on it.
                        Zero::Side(if k > 0.0 { -1 } else { 1 })
                    } else {
                        return Err("split: the plane touches a cylinder face along a line".into());
                    }
                } else {
                    let w = k.clamp(-1.0, 1.0).acos();
                    ulines(vec![(phi + w, -1.0), (phi - w, 1.0)])
                }
            } else {
                graph(Graph::Cyl { h0, r: *r, bx, by, a })
            }
        }
        Surface::Cone(ax, r, ang) => {
            let (a, bx, by, h0) = (dot(ax.z, n), dot(ax.x, n), dot(ax.y, n), pl.h(ax.o));
            if bx.hypot(by) * scale <= tau {
                let (sa, ca) = ang.sin_cos();
                let c = -h0 / (a * ca);
                if (r + c * sa).abs() <= tau {
                    return Err("split: the plane passes through a cone's apex".into());
                }
                vlines(vec![(c, a * ca)])
            } else if a.abs() * scale <= tau && h0.abs() <= tau {
                // The plane holds the axis: two generators, where B(u) = 0.
                let phi = by.atan2(bx);
                ulines(vec![(phi + 0.5 * PI, -1.0), (phi - 0.5 * PI, 1.0)])
            } else {
                let (sa, ca) = ang.sin_cos();
                graph(Graph::Cone { h0, r: *r, sa, ca, a, bx, by })
            }
        }
        Surface::Sphere(ax, r) => {
            let (a, bx, by, h0) = (dot(ax.z, n), dot(ax.x, n), dot(ax.y, n), pl.h(ax.o));
            if bx.hypot(by) * r <= tau {
                let k = -h0 / (a * r);
                if k.abs() > 1.0 + tau / r {
                    Zero::Side(sgn(h0, 0.0))
                } else if (k.abs() - 1.0).abs() <= tau / r {
                    return Err("split: the plane touches a sphere".into());
                } else {
                    vlines(vec![(k.clamp(-1.0, 1.0).asin(), a)])
                }
            } else {
                Zero::General
            }
        }
        Surface::Torus(ax, big, r) => {
            let (a, bx, by, h0) = (dot(ax.z, n), dot(ax.x, n), dot(ax.y, n), pl.h(ax.o));
            if bx.hypot(by) * (big + r) <= tau {
                let k = -h0 / (a * r);
                if k.abs() > 1.0 + tau / r {
                    Zero::Side(sgn(h0, 0.0))
                } else if (k.abs() - 1.0).abs() <= tau / r {
                    return Err("split: the plane touches a torus".into());
                } else {
                    let v1 = k.clamp(-1.0, 1.0).asin();
                    vlines(vec![(v1, a * v1.cos()), (PI - v1, a * (PI - v1).cos())])
                }
            } else {
                Zero::General
            }
        }
        Surface::Extrusion(c, d) if dot(*d, n).abs() * scale <= tau => match curve_roots(c, ur.0, ur.1, pl, tau)? {
            Roots::On => return Err("split: a ruled face lies in the plane".into()),
            Roots::At(ts) => {
                if ts.is_empty() {
                    Zero::Side(sgn(pl.h(c.at(0.5 * (ur.0 + ur.1))), 0.0))
                } else {
                    ulines(ts.iter().map(|&t| (t, dot(c.d1(t).1, n))).collect())
                }
            }
        },
        Surface::Revolution(c, _, a) if len(cross(*a, n)) * scale <= tau => match curve_roots(c, vr.0, vr.1, pl, tau)? {
            Roots::On => return Err("split: a surface of revolution lies in the plane".into()),
            Roots::At(ts) => {
                if ts.is_empty() {
                    Zero::Side(sgn(pl.h(c.at(0.5 * (vr.0 + vr.1))), 0.0))
                } else {
                    vlines(ts.iter().map(|&t| (t, dot(c.d1(t).1, n))).collect())
                }
            }
        },
        Surface::Extrusion(c, d) if dot(*d, n).abs() > 1e-3 => graph(Graph::Ext { c: c.clone(), o: pl.o, n, dn: dot(*d, n) }),
        Surface::Nurbs(ns) => nurbs_zero(ns, pl, tau).map(graph).unwrap_or_else(|z| z),
        _ => Zero::General,
    })
}

/// The zero set of h on a B-spline surface, from its control net: h is a convex combination of
/// the control points' values n.(P - o), so one sign there is that sign everywhere; and h = 0
/// exactly where the numerator H = sum w N N n.(P - o) is, whose v-derivative has the control
/// values (c[i][j+1] - c[i][j]) / (knot span) (positive factors dropped): one strict sign
/// there makes h strictly monotone in v, so its zero set is a single graph v = f(u).
fn nurbs_zero(ns: &NurbsS, pl: &Pl, tau: f64) -> Result<Graph, Zero> {
    if std::env::var_os("BZK_NO_NURBS_SPLIT").is_some() {
        return Err(Zero::General);
    }
    let nv = ns.kv.n();
    let nu = ns.ku.n();
    let c: Vec<f64> = ns.pw.iter().map(|q| pl.n[0] * q[0] + pl.n[1] * q[1] + pl.n[2] * q[2] - q[3] * dot(pl.o, pl.n)).collect();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (k, q) in ns.pw.iter().enumerate() {
        let x = c[k] / q[3];
        lo = lo.min(x);
        hi = hi.max(x);
    }
    if lo > tau {
        return Err(Zero::Side(1));
    }
    if hi < -tau {
        return Err(Zero::Side(-1));
    }
    let cmax = c.iter().fold(0.0f64, |m, x| m.max(x.abs())).max(1e-300);
    // Monotone in u (all u-differences of one strict sign): u = f(v).
    let mono_u = || -> f64 {
        let pu = ns.ku.deg;
        let mut su = 0.0;
        for i in 0..nu - 1 {
            let span = ns.ku.k[i + pu + 1] - ns.ku.k[i + 1];
            if !(span > 0.0) {
                continue;
            }
            for j in 0..nv {
                let d = (c[(i + 1) * nv + j] - c[i * nv + j]) / span;
                if d.abs() <= 1e-9 * cmax || (su != 0.0 && d.signum() != su) {
                    return 0.0;
                }
                su = d.signum();
            }
        }
        su
    };
    let p = ns.kv.deg;
    let mut sg = 0.0;
    for i in 0..nu {
        for j in 0..nv - 1 {
            let span = ns.kv.k[j + p + 1] - ns.kv.k[j + 1];
            if !(span > 0.0) {
                continue;
            }
            let d = (c[i * nv + j + 1] - c[i * nv + j]) / span;
            if d.abs() <= 1e-9 * cmax || (sg != 0.0 && d.signum() != sg) {
                if std::env::var_os("BZK_DEBUG_SPLIT").is_some() {
                    // Also whether u would do.
                    let pu = ns.ku.deg;
                    let mut su = 0.0;
                    let mut uok = true;
                    for i in 0..nu - 1 {
                        for j in 0..nv {
                            let span = ns.ku.k[i + pu + 1] - ns.ku.k[i + 1];
                            if !(span > 0.0) { continue; }
                            let d = (c[(i + 1) * nv + j] - c[i * nv + j]) / span;
                            if d.abs() <= 1e-9 * cmax || (su != 0.0 && d.signum() != su) { uok = false; }
                            su = d.signum();
                        }
                    }
                    eprintln!("nurbs zero: not monotone in v (poles {nu}x{nv}, degrees {}x{}, values {lo:e}..{hi:e}); monotone in u: {uok}", ns.ku.deg, ns.kv.deg);
                }
                let su = mono_u();
                if su != 0.0 && !ns.uclosed {
                    return Ok(Graph::Nurbs { s: Box::new(ns.clone()), o: pl.o, n: pl.n, sv: su, t: true });
                }
                return Err(Zero::General);
            }
            sg = d.signum();
        }
    }
    if sg == 0.0 || ns.vclosed {
        return Err(Zero::General);
    }
    Ok(Graph::Nurbs { s: Box::new(ns.clone()), o: pl.o, n: pl.n, sv: sg, t: false })
}

/// The 3D curve of an iso-line, with parameter s along it (o + s * d in the face's parameters).
fn iso_curve(s: &Surface, iso: &Iso) -> R<Curve> {
    let bad = || -> R<Curve> { Err("split: no exact curve for this intersection".into()) };
    Ok(match (s, &iso.kind) {
        (Surface::Plane(ax), &IsoKind::PlaneLine) => {
            let p = add(ax.o, add(mul(ax.x, iso.o[0]), mul(ax.y, iso.o[1])));
            Curve::Line { p, d: unit(add(mul(ax.x, iso.d[0]), mul(ax.y, iso.d[1]))) }
        }
        (Surface::Cyl(ax, r), &IsoKind::V) => Curve::Circle { ax: Ax { o: add(ax.o, mul(ax.z, iso.o[1])), ..*ax }, r: *r },
        (Surface::Cyl(..), &IsoKind::U) => {
            let (p, _, sv) = s.d1(iso.o[0], 0.0);
            Curve::Line { p, d: sv }
        }
        (Surface::Cone(..), &IsoKind::U) => {
            let (p, _, sv) = s.d1(iso.o[0], 0.0);
            Curve::Line { p, d: unit(sv) }
        }
        (Surface::Cone(ax, r, ang), &IsoKind::V) => {
            let (sa, ca) = ang.sin_cos();
            let v = iso.o[1];
            Curve::Circle { ax: Ax { o: add(ax.o, mul(ax.z, v * ca)), ..*ax }, r: r + v * sa }
        }
        (Surface::Sphere(ax, r), &IsoKind::V) => {
            let v = iso.o[1];
            Curve::Circle { ax: Ax { o: add(ax.o, mul(ax.z, r * v.sin())), ..*ax }, r: r * v.cos() }
        }
        (Surface::Torus(ax, big, r), &IsoKind::V) => {
            let v = iso.o[1];
            Curve::Circle { ax: Ax { o: add(ax.o, mul(ax.z, r * v.sin())), ..*ax }, r: big + r * v.cos() }
        }
        (Surface::Extrusion(c, d), &IsoKind::U) => Curve::Line { p: c.at(iso.o[0]), d: *d },
        (Surface::Revolution(c, o, a), &IsoKind::V) => {
            let p = c.at(iso.o[1]);
            let w = sub(p, *o);
            let ctr = add(*o, mul(*a, dot(w, *a)));
            let rad = sub(p, ctr);
            let rr = len(rad);
            if rr <= 1e-12 {
                return bad();
            }
            let x = mul(rad, 1.0 / rr);
            Curve::Circle { ax: Ax { o: ctr, z: *a, x, y: cross(*a, x) }, r: rr }
        }
        _ => return bad(),
    })
}

/// The curve v = f(u) on a surface for u in [u0, u1]: a C1 cubic B-spline in 3D through exact
/// points and tangents, with its parameter curve, in the parameter u; refined until both are
/// within tol of the exact curve. (3D curve, parameter curve, deviation found.)
fn graph_edge(s: &Surface, g: &Graph, u0: f64, u1: f64, tol: f64) -> R<(Curve, PCurve, f64)> {
    let exact = |u: f64| -> (P3, P3, P2, P2) {
        let (q, dq) = g.uv(u);
        let (p, su, sv) = s.d1(q[0], q[1]);
        (p, add(mul(su, dq[0]), mul(sv, dq[1])), q, dq)
    };
    if g.side(u0, u1).is_none() {
        return Err("split: an intersection curve on a cone runs near infinity".into());
    }
    let n0 = (((u1 - u0) / 0.2).ceil() as usize).max(2);
    let mut us: Vec<f64> = (0..=n0).map(|i| u0 + (u1 - u0) * i as f64 / n0 as f64).collect();
    let mut dev: f64 = 0.0;
    for _ in 0..30 {
        let mut ins = Vec::new();
        dev = 0.0;
        for i in 0..us.len() - 1 {
            let (a, b) = (us[i], us[i + 1]);
            let h = b - a;
            let (pa, da, qa, ea) = exact(a);
            let (pb, db, qb, eb) = exact(b);
            let mut err: f64 = 0.0;
            for k in [0.25, 0.5, 0.75] {
                let (pe, _, qe, _) = exact(a + h * k);
                let c = hermite3(pa, da, pb, db, h, k);
                let q = hermite2(qa, ea, qb, eb, h, k);
                err = err.max(dist(c, pe)).max(dist(s.at(q[0], q[1]), pe)).max(dist(c, s.at(q[0], q[1])));
                let _ = qe;
            }
            dev = dev.max(err);
            if err > tol {
                ins.push(i);
            }
        }
        if ins.is_empty() {
            break;
        }
        if us.len() + ins.len() > 20000 {
            return Err("split: an intersection curve needs too many pieces".into());
        }
        for (k, i) in ins.into_iter().enumerate() {
            let j = i + k;
            us.insert(j + 1, 0.5 * (us[j] + us[j + 1]));
        }
    }
    if dev > 100.0 * tol {
        return Err("split: an intersection curve does not converge".into());
    }
    let n = us.len() - 1;
    let mut bp: Vec<P3> = Vec::new();
    let mut p2: Vec<P2> = Vec::new();
    for i in 0..n {
        let h = us[i + 1] - us[i];
        let (pa, da, qa, ea) = exact(us[i]);
        let (pb, db, qb, eb) = exact(us[i + 1]);
        if i == 0 {
            bp.push(pa);
            p2.push(qa);
        }
        bp.push(add(pa, mul(da, h / 3.0)));
        bp.push(sub(pb, mul(db, h / 3.0)));
        p2.push([qa[0] + ea[0] * h / 3.0, qa[1] + ea[1] * h / 3.0]);
        p2.push([qb[0] - eb[0] * h / 3.0, qb[1] - eb[1] * h / 3.0]);
        p2.push(qb);
        if i + 1 == n {
            bp.push(pb);
        }
    }
    let mults: Vec<usize> = (0..=n).map(|i| if i == 0 || i == n { 4 } else { 2 }).collect();
    let curve = Curve::Nurbs(Box::new(Nurbs::new(3, &bp, None, &us, &mults)));
    Ok((curve, PCurve::Spline { knots: us, poles: p2 }, dev))
}

fn hermite3(p0: P3, d0: P3, p1: P3, d1: P3, h: f64, s: f64) -> P3 {
    let (s2, s3) = (s * s, s * s * s);
    let (h00, h10, h01, h11) = (2.0 * s3 - 3.0 * s2 + 1.0, s3 - 2.0 * s2 + s, -2.0 * s3 + 3.0 * s2, s3 - s2);
    add(add(mul(p0, h00), mul(d0, h10 * h)), add(mul(p1, h01), mul(d1, h11 * h)))
}

fn hermite2(p0: P2, d0: P2, p1: P2, d1: P2, h: f64, s: f64) -> P2 {
    let q = hermite3([p0[0], p0[1], 0.0], [d0[0], d0[1], 0.0], [p1[0], p1[1], 0.0], [d1[0], d1[1], 0.0], h, s);
    [q[0], q[1]]
}

/// One piece of an edge used in a face's wire, in wire order.
#[derive(Clone)]
struct Item {
    e: usize,
    k: usize,
    fw: bool,
    sign: i8,
    /// Vertices and parameters at the start and end in wire order.
    va: usize,
    vb: usize,
    uva: P2,
    uvb: P2,
}

/// A place where a face's boundary meets the plane: a vertex on it, or a run of boundary on it.
struct Event {
    /// Side of the boundary before and after.
    a: i8,
    b: i8,
    va: usize,
    vb: usize,
    uva: P2,
    uvb: P2,
}

/// A new edge where a face crosses the plane.
struct Arc {
    face: usize,
    curve: Curve,
    t0: f64,
    t1: f64,
    v0: usize,
    v1: usize,
    pc: PCurve,
    /// Distance between the curve and the face along the parameter curve.
    dev: f64,
    /// Use direction (forward or not) that keeps the face's part above the plane on the left.
    fw_above: bool,
}

/// One result solid set being built: below (part 0) or above (part 1).
struct Part {
    origins: Vec<Option<usize>>,
    out: GBrep,
    vmap: FxMap<usize, usize>,
    emap: FxMap<(usize, usize), usize>,
    amap: FxMap<usize, usize>,
}

impl Part {
    fn new() -> Part {
        Part { origins: Vec::new(), out: GBrep::default(), vmap: FxMap::default(), emap: FxMap::default(), amap: FxMap::default() }
    }
    fn vert(&mut self, id: usize, vp: &[(P3, f64)]) -> usize {
        let out = &mut self.out;
        *self.vmap.entry(id).or_insert_with(|| {
            out.verts.push(GVert { p: vp[id].0, tol: vp[id].1 });
            out.verts.len() - 1
        })
    }
}

/// Splits `g` by the plane through `o` with normal `n`: (the part below, the part above); a part
/// may be empty.
pub fn split_plane(g: &GBrep, o: P3, n: P3) -> R<(GBrep, GBrep)> {
    let (a, b, _) = split_with_origins(g, o, n)?;
    Ok((a, b))
}

/// Parent face indices in below-then-above order. New caps have no parent.
///
/// What counts as on the plane is a matter of the input's own accuracy: where a tolerance puts an
/// edge half on the plane, a ten times wider one may put it wholly on it (a narrower one would leave
/// slivers thinner than the input is exact).
pub fn split_with_origins(g: &GBrep, o: P3, n: P3) -> R<(GBrep, GBrep, Vec<Option<usize>>)> {
    let _budget = crate::budget::guard();
    let first = split_at(g, o, n, 1.0);
    match &first {
        Err(_) if std::env::var_os("BZK_NO_SPLIT_TOL").is_none() => {}
        _ => return first,
    }
    for k in [10.0] {
        match split_at(g, o, n, k) {
            Ok(r) => return Ok(r),
            Err(e) => {
                if std::env::var_os("BZK_DEBUG_SPLIT").is_some() {
                    eprintln!("gsplit at {k}: {e}");
                }
            }
        }
    }
    first
}

/// The pieces of a degenerate edge at a cone's apex or a sphere's pole that lies on the plane:
/// next to it h goes like a cos u + b sin u + c, so each stretch of u between its roots leaves the
/// point to one side of the plane. None where that is not clear cut.
fn apex_pieces(g: &GBrep, e: usize, pl: &Pl, scale: f64) -> Option<Vec<Piece>> {
    let ed = &g.edges[e];
    let f = g.faces.iter().find(|f| f.wires.iter().flatten().any(|x| x.0 == e))?;
    let fi = g.faces.iter().position(|x| std::ptr::eq(x, f))?;
    if !matches!(f.surf, Surface::Cone(..) | Surface::Sphere(..)) {
        return None;
    }
    let (_, pc, _) = ed.pcs.iter().find(|x| x.0 == fi)?;
    let (qa, qb) = (pc.at(ed.t0), pc.at(ed.t1));
    let du = qb[0] - qa[0];
    if (qb[1] - qa[1]).abs() > 1e-9 * (1.0 + qa[1].abs()) || du.abs() < 1e-6 {
        return None;
    }
    // Into the face: towards the farthest end of its other edges in v.
    let mut dv = 0.0f64;
    for &(x, _) in f.wires.iter().flatten() {
        let (_, p1, _) = g.edges[x].pcs.iter().find(|y| y.0 == fi)?;
        for t in [g.edges[x].t0, g.edges[x].t1] {
            let d = p1.at(t)[1] - qa[1];
            if d.abs() > dv.abs() { dv = d }
        }
    }
    if dv == 0.0 {
        return None;
    }
    let dv = dv.signum() * 1e-3 * dv.abs().min(scale);
    let p0 = f.surf.at(qa[0], qa[1]);
    let k = |u: f64| dot(sub(f.surf.at(u, qa[1] + dv), p0), pl.n);
    let (k0, k1, k2) = (k(0.0), k(0.5 * PI), k(PI));
    let c = 0.5 * (k0 + k2);
    let (a, b) = (k0 - c, k1 - c);
    let r = a.hypot(b);
    // On a sphere the point next to the pole is off the tangent plane by a second-order c.
    let c = if matches!(f.surf, Surface::Sphere(..)) { 0.0 } else { c };
    let unitd = dist(f.surf.at(qa[0], qa[1] + dv), p0);
    if (r - c.abs()).abs() < 1e-6 * unitd {
        return None;
    }
    let (ulo, uhi) = (qa[0].min(qb[0]), qa[0].max(qb[0]));
    let mut us: Vec<f64> = Vec::new();
    if r > c.abs() {
        let (phi, w) = (b.atan2(a), (-c / r).acos());
        for z in [phi + w, phi - w] {
            let mut u = ulo + (z - ulo).rem_euclid(TAU);
            while u < uhi {
                if u - ulo < 1e-9 || uhi - u < 1e-9 {
                    return None;
                }
                us.push(u);
                u += TAU;
            }
        }
    }
    let t_of = |u: f64| ed.t0 + (ed.t1 - ed.t0) * (u - qa[0]) / du;
    let mut ts: Vec<f64> = us.into_iter().map(t_of).collect();
    ts.push(ed.t0);
    ts.push(ed.t1);
    ts.sort_by(|x, y| x.partial_cmp(y).unwrap());
    let val = |u: f64| a * u.cos() + b * u.sin() + c;
    ts.windows(2)
        .map(|w| {
            let q = pc.at(0.5 * (w[0] + w[1]));
            let x = val(q[0]);
            (x != 0.0).then(|| Piece { t0: w[0], t1: w[1], v0: ed.v0, v1: ed.v1, sign: if x > 0.0 { 1 } else { -1 } })
        })
        .collect()
}

fn split_at(g: &GBrep, o: P3, n: P3, ktol: f64) -> R<(GBrep, GBrep, Vec<Option<usize>>)> {
    let pl = Pl { o, n: unit(n) };
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in &g.verts {
        for k in 0..3 {
            lo[k] = lo[k].min(v.p[k]);
            hi[k] = hi[k].max(v.p[k]);
        }
    }
    let scale = dist(lo, hi).max(1e-9);
    // One tolerance for "on the plane", for vertices, edges and faces alike (a vertex just off
    // the plane with an edge crossing it right there is on it).
    let tau = ktol * 10.0 * (1e-9 * scale).max(1e-7);
    // Vertices: original ones, then crossings on edges. (position, tolerance)
    let vcls: Vec<i8> = g.verts.iter().map(|v| sgn(pl.h(v.p), tau.max(v.tol.min(1e-6 * scale)))).collect();
    // A vertex taken as on the plane covers its distance to it (it bounds the cap there).
    let mut vp: Vec<(P3, f64)> = g.verts.iter().zip(&vcls).map(|(v, &c)| (v.p, if c == 0 { v.tol.max(1.5 * pl.h(v.p).abs()) } else { v.tol })).collect();
    // Edges: pieces between crossings.
    let mut pieces: Vec<Vec<Piece>> = Vec::with_capacity(g.edges.len());
    for (ei, ed) in g.edges.iter().enumerate() {
        let Some(c) = &ed.curve else {
            let s = vcls[ed.v0];
            if s == 0 {
                if let Some(ps) = apex_pieces(g, ei, &pl, scale) {
                    pieces.push(ps);
                    continue;
                }
            }
            pieces.push(vec![Piece { t0: ed.t0, t1: ed.t1, v0: ed.v0, v1: ed.v1, sign: s }]);
            continue;
        };
        if ed.t1 <= ed.t0 {
            return Err("split: an edge with decreasing parameter".into());
        }
        match curve_roots(c, ed.t0, ed.t1, &pl, tau)? {
            Roots::On => {
                if vcls[ed.v0] != 0 || vcls[ed.v1] != 0 {
                    return Err("split: an edge on the plane with an end off it".into());
                }
                pieces.push(vec![Piece { t0: ed.t0, t1: ed.t1, v0: ed.v0, v1: ed.v1, sign: 0 }]);
            }
            Roots::At(ts) => {
                let mut ps = Vec::new();
                let mut bounds: Vec<(f64, usize)> = vec![(ed.t0, ed.v0)];
                for &t in &ts {
                    vp.push((c.at(t), 0.1 * tau));
                    bounds.push((t, vp.len() - 1));
                }
                bounds.push((ed.t1, ed.v1));
                for w in bounds.windows(2) {
                    let hm = pl.h(c.at(0.5 * (w[0].0 + w[1].0)));
                    let s = sgn(hm, tau);
                    if s == 0 {
                        return Err("split: an edge runs along the plane without lying on it".into());
                    }
                    ps.push(Piece { t0: w[0].0, t1: w[1].0, v0: w[0].1, v1: w[1].1, sign: s });
                }
                // The ends must agree with their vertices.
                if (vcls[ed.v0] != 0 && vcls[ed.v0] != ps[0].sign) || (vcls[ed.v1] != 0 && vcls[ed.v1] != ps.last().unwrap().sign) {
                    return Err("split: an edge's end and its vertex are on different sides".into());
                }
                pieces.push(ps);
            }
        }
    }
    // Edge uses: (face, forward) per edge.
    let mut edge_uses: Vec<Vec<(usize, bool)>> = vec![Vec::new(); g.edges.len()];
    for (fi, f) in g.faces.iter().enumerate() {
        for &(e, fw) in f.wires.iter().flatten() {
            edge_uses[e].push((fi, fw));
        }
    }

    let mut parts = [Part::new(), Part::new()];
    let mut arcs: Vec<Arc> = Vec::new();
    // Per face: which part each item goes to; filled below, faces built after the arcs.
    struct FacePlan {
        items: Vec<(Item, usize)>,
        arcs: Vec<usize>,
        whole: Option<usize>,
    }
    let mut plans: Vec<FacePlan> = Vec::with_capacity(g.faces.len());
    let mut coarse_volume = None;
    let mut mesh_sign: Option<Vec<(f64, f64)>> = None;
    for (fi, f) in g.faces.iter().enumerate() {
        let plane = if let Surface::Plane(ax) = &f.surf { Some(*ax) } else { None };
        // Items per wire, in wire order.
        let mut wires: Vec<Vec<Item>> = Vec::new();
        for w in &f.wires {
            let mut its = Vec::new();
            for &(e, fw) in w {
                let ed = &g.edges[e];
                let pcu = match plane {
                    Some(_) => None,
                    None => {
                        let (_, p1, p2) = ed.pcs.iter().find(|x| x.0 == fi).ok_or("split: an edge without parameter curve on its face")?;
                        Some(if !fw && p2.is_some() { p2.clone().unwrap() } else { p1.clone() })
                    }
                };
                let uv = |t: f64| -> P2 {
                    match (&plane, &pcu) {
                        (Some(ax), _) => local2(ax, ed.curve.as_ref().unwrap().at(t)),
                        (None, Some(pc)) => pc.at(t),
                        _ => unreachable!(),
                    }
                };
                let ps = &pieces[e];
                let order: Vec<usize> = if fw { (0..ps.len()).collect() } else { (0..ps.len()).rev().collect() };
                for k in order {
                    let p = ps[k];
                    let (va, vb, ta, tb) = if fw { (p.v0, p.v1, p.t0, p.t1) } else { (p.v1, p.v0, p.t1, p.t0) };
                    its.push(Item { e, k, fw, sign: p.sign, va, vb, uva: uv(ta), uvb: uv(tb) });
                }
            }
            wires.push(its);
        }
        let all: Vec<&Item> = wires.iter().flatten().collect();
        let (mut ur, mut vr) = ((f64::INFINITY, f64::NEG_INFINITY), (f64::INFINITY, f64::NEG_INFINITY));
        for it in &all {
            for q in [it.uva, it.uvb] {
                ur = (ur.0.min(q[0]), ur.1.max(q[0]));
                vr = (vr.0.min(q[1]), vr.1.max(q[1]));
            }
        }
        let has = |s: i8| all.iter().any(|it| it.sign == s);
        let part_of = |s: i8| if s < 0 { 0 } else { 1 };
        let zero = zero_set(&f.surf, &pl, tau, scale, ur, vr)?;
        // Events: where the boundary meets the plane, at the surface's parameters of the exact
        // point (a parameter curve may drift along its edge).
        let at = |v: usize, hint: P2| -> P2 {
            match &f.surf {
                Surface::Plane(ax) => local2(ax, vp[v].0),
                s => {
                    // At an apex or a pole any u is the point: the boundary's own.
                    if all.iter().any(|it| g.edges[it.e].curve.is_none() && (it.va == v || it.vb == v)) {
                        return hint;
                    }
                    let q = s.invert(vp[v].0, Some(hint));
                    if dist(s.at(q[0], q[1]), vp[v].0) <= dist(s.at(hint[0], hint[1]), vp[v].0) { q } else { hint }
                }
            }
        };
        let mut events: Vec<Event> = Vec::new();
        for its in &wires {
            let m = its.len();
            let Some(first) = its.iter().position(|it| it.sign != 0) else { continue };
            let mut k = 0;
            while k < m {
                let i = (first + k) % m;
                let j = (i + 1) % m;
                if its[j].sign != 0 {
                    // A junction between two pieces off the plane, at a vertex on it.
                    let v = its[i].vb;
                    if v >= g.verts.len() || vcls[v] == 0 {
                        events.push(Event { a: its[i].sign, b: its[j].sign, va: v, vb: v, uva: at(v, its[i].uvb), uvb: at(v, its[j].uva) });
                    }
                    k += 1;
                } else {
                    // A run on the plane from j to the next piece off it.
                    let mut l = j;
                    while its[(l + 1) % m].sign == 0 {
                        l = (l + 1) % m;
                    }
                    let nx = (l + 1) % m;
                    events.push(Event { a: its[i].sign, b: its[nx].sign, va: its[j].va, vb: its[l].vb, uva: at(its[j].va, its[j].uva), uvb: at(its[l].vb, its[l].uvb) });
                    let steps = (nx + m - i) % m;
                    k += if steps == 0 { m } else { steps };
                }
            }
        }
        let mut plan = FacePlan { items: Vec::new(), arcs: Vec::new(), whole: None };
        let crossing = events.iter().any(|e| e.a != e.b);
        let whole_side = |sd: i8| -> R<usize> {
            if has(-sd) {
                return Err("split: a face's boundary is on both sides but the face does not cross".into());
            }
            Ok(part_of(sd))
        };
        match zero {
            Zero::On => {
                if has(1) || has(-1) {
                    return Err("split: a face on the plane has boundary off it".into());
                }
                // The face belongs to the part its material is in: below when it faces up.
                let ax = if let Surface::Plane(ax) = &f.surf { *ax } else { unreachable!() };
                let up = dot(ax.z, pl.n) > 0.0;
                plan.whole = Some(if up != f.rev { 0 } else { 1 });
            }
            Zero::Side(sd) => plan.whole = Some(whole_side(sd)?),
            Zero::General | Zero::Lines(_) if !crossing => {
                // No crossing on the boundary: the face is on one side (its boundary's, or its
                // interior's when the boundary lies on the plane).
                let sd = if has(1) {
                    1
                } else if has(-1) {
                    -1
                } else {
                    0
                };
                let ms = mesh_sign.get_or_insert_with(|| face_ranges(g, &pl, scale, &mut coarse_volume));
                let (mn, mx) = ms[fi];
                let defl = 2e-3 * scale;
                let sd = if sd != 0 { sd } else if mn > 2.0 * defl { 1 } else if mx < -2.0 * defl { -1 } else { 0 };
                if sd == 0 || (sd > 0 && mn < -2.0 * defl) || (sd < 0 && mx > 2.0 * defl) {
                    return Err("split: a face crosses the plane away from its boundary".into());
                }
                plan.whole = Some(whole_side(sd)?);
            }
            Zero::General => {
                let k = match &f.surf {
                    Surface::Plane(_) => "plane",
                    Surface::Cyl(..) => "cylinder",
                    Surface::Cone(..) => "cone",
                    Surface::Sphere(..) => "sphere",
                    Surface::Torus(..) => "torus",
                    Surface::Nurbs(_) => "nurbs",
                    Surface::Extrusion(..) => "extrusion",
                    Surface::Revolution(..) => "revolution",
                };
                return Err(format!("split: the plane crosses a {k} face along a general curve (not done yet)"));
            }
            Zero::Lines(lines) => {
                let ext = ((ur.1 - ur.0).hypot(vr.1 - vr.0)).max(1e-12);
                let utol = 1e-6 * ext;
                let offset = |l: &Iso, q: P2| match &l.kind {
                    IsoKind::Graph(gr) => gr.offset(q),
                    _ => (dot2([q[0] - l.o[0], q[1] - l.o[1]], l.p)).abs(),
                };
                let on_line = |l: &Iso, q: P2| offset(l, q) <= utol;
                // The side of h > 0 next to a line, at s (a graph's can change along it).
                let p_at = |l: &Iso, s: f64| -> R<P2> {
                    match &l.kind {
                        IsoKind::Graph(gr) => gr.pvec(s),
                        _ => Ok(l.p),
                    }
                };
                let s_of = |l: &Iso, q: P2| dot2([q[0] - l.o[0], q[1] - l.o[1]], l.d);
                // Each event on its nearest line; it must lie on it within the parameter
                // tolerance, or in 3D: the surface at its parameters as near the plane as the
                // boundary there is near the surface (an edge within its tolerance of the face).
                let fits = |q: P2, v: usize| {
                    let sp = f.surf.at(q[0], q[1]);
                    pl.h(sp).abs() <= tau + 2.0 * dist(sp, vp[v].0)
                };
                let mut owner: Vec<Option<usize>> = Vec::with_capacity(events.len());
                for e in &events {
                    let mut best: Option<(f64, usize)> = None;
                    for (li, l) in lines.iter().enumerate() {
                        let d = offset(l, e.uva).max(offset(l, e.uvb));
                        if best.map_or(true, |b| d < b.0) {
                            best = Some((d, li));
                        }
                    }
                    owner.push(best.filter(|&(d, _)| d <= utol || (fits(e.uva, e.va) && fits(e.uvb, e.vb))).map(|b| b.1));
                }
                let mut used = vec![false; events.len()];
                for (li, l) in lines.iter().enumerate() {
                    // Events on this line: (s_lo, s_hi, v_lo, v_hi, event index)
                    let mut evs: Vec<(f64, f64, usize, usize, usize)> = Vec::new();
                    for (ei, e) in events.iter().enumerate() {
                        if owner[ei] == Some(li) {
                            used[ei] = true;
                            let (sa, sb) = (s_of(l, e.uva), s_of(l, e.uvb));
                            evs.push(if sa <= sb { (sa, sb, e.va, e.vb, ei) } else { (sb, sa, e.vb, e.va, ei) });
                        }
                    }
                    evs.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
                    let curve = match &l.kind {
                        IsoKind::Graph(_) => None,
                        _ => Some(iso_curve(&f.surf, l)?),
                    };
                    // Walk along the line: inside the face or not.
                    let mut inside = false;
                    for (k, &(_, shi, _, vhi, ei)) in evs.iter().enumerate() {
                        let e = &events[ei];
                        if e.a != e.b {
                            let lp = p_at(l, shi)?;
                            let m = if e.b > 0 { lp } else { [-lp[0], -lp[1]] };
                            let after = dot2(rot(m), l.d) > 0.0;
                            if inside == after {
                                if std::env::var_os("BZK_DEBUG_SPLIT").is_some() {
                                    eprintln!("face {fi} {:?}: events along line o {:?} d {:?} p {:?}:", std::mem::discriminant(&f.surf), l.o, l.d, l.p);
                                    for e in &events {
                                        let off = match &l.kind {
                                            IsoKind::Graph(gr) => gr.offset(e.uva),
                                            _ => dot2([e.uva[0] - l.o[0], e.uva[1] - l.o[1]], l.p),
                                        };
                                        eprintln!("  event v {} {} uv {:?} off {off:e} (utol {utol:e}) h {:e} surf dist {:e} tol {:e}", e.va, e.vb, e.uva, pl.h(vp[e.va].0), dist(f.surf.at(e.uva[0], e.uva[1]), vp[e.va].0), vp[e.va].1);
                                    }
                                    for &(slo, shi, vlo, vhi, ei) in &evs {
                                        let e = &events[ei];
                                        eprintln!("  s {slo} .. {shi} v {vlo} {vhi} a {} b {} uv {:?} {:?}", e.a, e.b, e.uva, e.uvb);
                                    }
                                    for its in &wires {
                                        eprintln!("  wire:");
                                        for it in its {
                                            eprintln!("    e{} k{} fw {} sign {} v {}->{} uv {:?} -> {:?}", it.e, it.k, it.fw, it.sign, it.va, it.vb, it.uva, it.uvb);
                                        }
                                    }
                                }
                                return Err("split: crossings along an intersection line do not alternate".into());
                            }
                            inside = after;
                        }
                        if inside {
                            let Some(&(nlo, _, nvlo, _, _)) = evs.get(k + 1) else {
                                return Err("split: an intersection line leaves its face".into());
                            };
                            if nlo - shi > utol {
                                if nlo < shi {
                                    return Err("split: events along a line overlap".into());
                                }
                                let fw_above = dot2(rot(l.d), p_at(l, 0.5 * (shi + nlo))?) > 0.0;
                                let (cv, pc, dev) = match (&curve, &l.kind) {
                                    (Some(c), _) => (c.clone(), PCurve::Line { o: l.o, d: l.d }, 0.0),
                                    (None, IsoKind::Graph(gr)) => graph_edge(&f.surf, gr, shi, nlo, 0.1 * tau)?,
                                    _ => unreachable!(),
                                };
                                arcs.push(Arc { face: fi, curve: cv, t0: shi, t1: nlo, v0: vhi, v1: nvlo, pc, dev, fw_above });
                                plan.arcs.push(arcs.len() - 1);
                            }
                        }
                    }
                    if inside {
                        return Err("split: an intersection line leaves its face".into());
                    }
                }
                if events.iter().zip(&used).any(|(e, u)| !u && e.a != e.b) {
                    if std::env::var_os("BZK_DEBUG_SPLIT").is_some() {
                        eprintln!("face {fi} {:?} rev {} ur {ur:?} vr {vr:?} tau {tau:e}", f.surf, f.rev);
                        for l in &lines { eprintln!("  line o {:?} d {:?} p {:?}", l.o, l.d, l.p); }
                        for (e, u) in events.iter().zip(&used) {
                            let sp = f.surf.at(e.uva[0], e.uva[1]);
                            eprintln!("  event used {u} a {} b {} v {} {} uv {:?} {:?} h {:e} h(surf) {:e} off surf {:e}", e.a, e.b, e.va, e.vb, e.uva, e.uvb, pl.h(vp[e.va].0), pl.h(sp), dist(sp, vp[e.va].0));
                        }
                    }
                    return Err("split: a boundary crossing lies on no intersection line".into());
                }
                if events.iter().zip(&used).any(|(_, u)| !u) {
                    return Err("split: a boundary touches the plane off the intersection lines".into());
                }
                if plan.arcs.is_empty() && !lines.is_empty() && crossing {
                    return Err("split: a face crosses without an intersection edge".into());
                }
                if all.iter().any(|it| it.sign == 0 && g.edges[it.e].curve.is_none()) {
                    return Err("split: the plane cuts a face through its pole or apex".into());
                }
                // Items: off the plane by their sign; on it, by the side of the face next to it.
                for its in &wires {
                    for it in its {
                        let sd = if it.sign != 0 {
                            it.sign
                        } else {
                            let mid = [0.5 * (it.uva[0] + it.uvb[0]), 0.5 * (it.uva[1] + it.uvb[1])];
                            let l = lines
                                .iter()
                                .min_by(|a, b| offset(a, mid).partial_cmp(&offset(b, mid)).unwrap())
                                .filter(|l| on_line(l, mid) || {
                                    let sp = f.surf.at(mid[0], mid[1]);
                                    pl.h(sp).abs() <= tau + 2.0 * g.edges[it.e].tol.max(tau)
                                })
                                .ok_or("split: a boundary piece on the plane lies on no intersection line")?;
                            let d = [it.uvb[0] - it.uva[0], it.uvb[1] - it.uva[1]];
                            let x = dot2(rot(d), p_at(l, mid[0])?);
                            if x == 0.0 {
                                return Err("split: a boundary piece on the plane has no direction".into());
                            }
                            if x > 0.0 { 1 } else { -1 }
                        };
                        plan.items.push((it.clone(), part_of(sd)));
                    }
                }
            }
        }
        if let Some(p) = plan.whole {
            for its in &wires {
                for it in its {
                    plan.items.push((it.clone(), p));
                }
            }
        }
        plans.push(plan);
    }

    // Faces of both parts.
    let dummy = PCurve::Line { o: [0.0, 0.0], d: [0.0, 0.0] };
    for (fi, f) in g.faces.iter().enumerate() {
        let plane = matches!(f.surf, Surface::Plane(_));
        for p in 0..2 {
            let part = &mut parts[p];
            let mut uses: Vec<Use> = Vec::new();
            for (it, ip) in &plans[fi].items {
                if *ip != p {
                    continue;
                }
                let ed = &g.edges[it.e];
                let pc = &pieces[it.e][it.k];
                let id = match part.emap.get(&(it.e, it.k)) {
                    Some(&x) => x,
                    None => {
                        let (v0, v1) = (part.vert(pc.v0, &vp), part.vert(pc.v1, &vp));
                        part.out.edges.push(GEdge { curve: ed.curve.clone(), t0: pc.t0, t1: pc.t1, v0, v1, tol: ed.tol, pcs: Vec::new() });
                        let x = part.out.edges.len() - 1;
                        part.emap.insert((it.e, it.k), x);
                        x
                    }
                };
                let (p1, p2) = if plane {
                    (dummy.clone(), None)
                } else {
                    let (_, p1, p2) = ed.pcs.iter().find(|x| x.0 == fi).unwrap().clone();
                    (p1, p2)
                };
                let re = &part.out.edges[id];
                let (v0, v1) = if it.fw { (re.v0, re.v1) } else { (re.v1, re.v0) };
                uses.push(Use { e: id, fw: it.fw, pc: p1, pc2: p2, v0, v1, uv0: it.uva, uv1: it.uvb });
            }
            for &ai in &plans[fi].arcs {
                let a = &arcs[ai];
                let id = arc_edge(part, ai, a, &vp, tau);
                let fw = a.fw_above == (p == 1);
                let (uv0, uv1) = (a.pc.at(a.t0), a.pc.at(a.t1));
                let re = &part.out.edges[id];
                let (v0, v1, uv0, uv1) = if fw { (re.v0, re.v1, uv0, uv1) } else { (re.v1, re.v0, uv1, uv0) };
                uses.push(Use { e: id, fw, pc: if plane { dummy.clone() } else { a.pc.clone() }, pc2: None, v0, v1, uv0, uv1 });
            }
            if uses.is_empty() {
                continue;
            }
            let faces = faces_from_uses(&mut part.out, &f.surf, f.rev, f.tol, &uses, scale)?;
            part.origins.extend(faces.into_iter().map(|_| Some(fi)));
        }
    }

    // Caps: the section of the solid, bounded by the new edges and by edges on the plane whose
    // wedge holds both sides of the plane on one side of them.
    let cap = Ax::new(pl.o, pl.n, None);
    // (arc or edge piece, forward) with the section on the left (seen from above).
    enum CapUse {
        Arc(usize, bool),
        Piece(usize, usize, bool),
    }
    let mut cap_uses: Vec<CapUse> = Vec::new();
    for (ai, a) in arcs.iter().enumerate() {
        let tm = 0.5 * (a.t0 + a.t1);
        let (_, t) = a.curve.d1(tm);
        let nout = out_normal(&g.faces[a.face], a.pc.at(tm));
        let x = dot(cross(pl.n, unit(t)), nout);
        if x.abs() < 1e-9 {
            return Err("split: a face meets the plane tangentially along a new edge".into());
        }
        cap_uses.push(CapUse::Arc(ai, x < 0.0));
    }
    for (e, ps) in pieces.iter().enumerate() {
        for (k, p) in ps.iter().enumerate() {
            if p.sign != 0 || g.edges[e].curve.is_none() {
                continue;
            }
            if let Some(fw) = section_side(g, e, p, &edge_uses[e], &pl)? {
                cap_uses.push(CapUse::Piece(e, k, fw));
            }
        }
    }
    if !cap_uses.is_empty() {
        for p in 0..2 {
            let part = &mut parts[p];
            let mut uses: Vec<Use> = Vec::new();
            for cu in &cap_uses {
                let (id, fw) = match *cu {
                    CapUse::Arc(ai, fw) => (arc_edge(part, ai, &arcs[ai], &vp, tau), fw),
                    CapUse::Piece(e, k, fw) => {
                        let pc = &pieces[e][k];
                        let id = match part.emap.get(&(e, k)) {
                            Some(&x) => x,
                            None => {
                                let ed = &g.edges[e];
                                let (v0, v1) = (part.vert(pc.v0, &vp), part.vert(pc.v1, &vp));
                                part.out.edges.push(GEdge { curve: ed.curve.clone(), t0: pc.t0, t1: pc.t1, v0, v1, tol: ed.tol, pcs: Vec::new() });
                                let x = part.out.edges.len() - 1;
                                part.emap.insert((e, k), x);
                                x
                            }
                        };
                        // The edge covers its distance to the cap's plane.
                        let re = &mut part.out.edges[id];
                        let c = re.curve.as_ref().unwrap();
                        let h = (0..=16).map(|i| pl.h(c.at(re.t0 + (re.t1 - re.t0) * i as f64 / 16.0)).abs()).fold(0.0, f64::max);
                        re.tol = re.tol.max(1.1 * h);
                        (id, fw)
                    }
                };
                let re = &part.out.edges[id];
                let c = re.curve.as_ref().unwrap();
                let (a0, a1) = (local2(&cap, c.at(re.t0)), local2(&cap, c.at(re.t1)));
                let (v0, v1, uv0, uv1) = if fw { (re.v0, re.v1, a0, a1) } else { (re.v1, re.v0, a1, a0) };
                uses.push(Use { e: id, fw, pc: dummy.clone(), pc2: None, v0, v1, uv0, uv1 });
            }
            // Below: the cap faces up (the surface normal); above: down.
            faces_from_uses(&mut part.out, &Surface::Plane(cap), p == 1, 0.1 * tau, &uses, scale)?;
        }
    }
    let mut res = Vec::new();
    let mut origins = Vec::new();
    for mut part in parts {
        if !part.out.faces.is_empty() {
            assemble(&mut part.out, 2e-3 * scale)?;
            part.out.fix_tolerances();
        }
        part.origins.resize(part.out.faces.len(), None);
        origins.extend(part.origins);
        res.push(part.out);
    }
    let above = res.pop().unwrap();
    let below = res.pop().unwrap();
    crate::gcheck::check_partition(g, [&below, &above], coarse_volume)?;
    Ok((below, above, origins))
}

fn arc_edge(part: &mut Part, ai: usize, a: &Arc, vp: &[(P3, f64)], tau: f64) -> usize {
    if let Some(&x) = part.amap.get(&ai) {
        return x;
    }
    let (v0, v1) = (part.vert(a.v0, vp), part.vert(a.v1, vp));
    let dev = dist(a.curve.at(a.t0), vp[a.v0].0).max(dist(a.curve.at(a.t1), vp[a.v1].0)).max(a.dev);
    part.out.edges.push(GEdge { curve: Some(a.curve.clone()), t0: a.t0, t1: a.t1, v0, v1, tol: (0.2 * tau).max(1.5 * dev), pcs: Vec::new() });
    let x = part.out.edges.len() - 1;
    part.amap.insert(ai, x);
    x
}

/// For a piece of an edge on the plane: whether the section of the solid lies beside it, and on
/// which side (Some(true): on the left of the edge's direction seen from above).
fn section_side(g: &GBrep, e: usize, p: &Piece, uses: &[(usize, bool)], pl: &Pl) -> R<Option<bool>> {
    if uses.len() != 2 {
        return Err("split: an edge on the plane is not used by exactly two faces".into());
    }
    let ed = &g.edges[e];
    let c = ed.curve.as_ref().unwrap();
    let tm = 0.5 * (p.t0 + p.t1);
    let (pm, dt) = c.d1(tm);
    let t = unit(dt);
    let w = unit(cross(pl.n, t));
    // Per use: inward direction in the face and outward normal.
    let mut dirs = Vec::new();
    for &(fi, fw) in uses {
        let f = &g.faces[fi];
        let uv = match &f.surf {
            Surface::Plane(ax) => local2(ax, pm),
            _ => {
                let (_, p1, p2) = ed.pcs.iter().find(|x| x.0 == fi).ok_or("split: an edge without parameter curve on its face")?;
                if !fw && p2.is_some() { p2.as_ref().unwrap().at(tm) } else { p1.at(tm) }
            }
        };
        let ns = unit(f.surf.normal(uv[0], uv[1]));
        let tu = if fw { t } else { mul(t, -1.0) };
        let d = unit(cross(ns, tu));
        let nout = if f.rev { mul(ns, -1.0) } else { ns };
        let on = matches!(f.surf, Surface::Plane(ax) if len(cross(ax.z, pl.n)) < 1e-9);
        dirs.push((d, nout, on));
    }
    let ang = |d: P3| dot(d, pl.n).atan2(dot(d, w));
    let (d1, n1, on1) = dirs[0];
    let (d2v, _, on2) = dirs[1];
    let s = if dot(mul(n1, -1.0), cross(t, d1)) > 0.0 { 1.0 } else { -1.0 };
    let (th1, th2) = (ang(d1), ang(d2v));
    let span = (s * (th2 - th1)).rem_euclid(TAU);
    let mut res = None;
    for (phi, left) in [(0.0, true), (PI, false)] {
        let dl = (s * (phi - th1)).rem_euclid(TAU);
        let eps = 1e-9;
        let at1 = dl < eps || dl > TAU - eps;
        let at2 = (dl - span).abs() < eps;
        if at1 || at2 {
            if (at1 && !on1) || (at2 && !on2) {
                return Err("split: a curved face is tangent to the plane at an edge on it".into());
            }
            continue;
        }
        if dl < span {
            if res.is_some() {
                return Err("split: the section lies on both sides of an edge on the plane".into());
            }
            res = Some(left);
        }
    }
    Ok(res)
}

/// Per face: the range of h over its display mesh.
fn face_ranges(g: &GBrep, pl: &Pl, scale: f64, coarse_volume: &mut Option<f64>) -> Vec<(f64, f64)> {
    let mut r = vec![(f64::INFINITY, f64::NEG_INFINITY); g.faces.len()];
    if let Ok(m) = tessellate_labeled(g, 2e-3 * scale, 0.5, f64::INFINITY, None) {
        *coarse_volume = Some(crate::gcheck::mesh_volume(&m));
        for t in 0..m.idx.len() / 3 {
            let f = m.tri_face[t] as usize;
            for k in 0..3 {
                let h = pl.h(m.pos[m.idx[3 * t + k] as usize]);
                r[f] = (r[f].0.min(h), r[f].1.max(h));
            }
        }
    }
    r
}
