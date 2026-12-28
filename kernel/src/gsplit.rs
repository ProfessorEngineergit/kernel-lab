//! Split of a general B-rep by a plane, with every topological decision exact (DESIGN.md,
//! "Exact plane split").
//!
//! The plane's equation h(p) = (p - o).n decides everything: vertices are below, on or above it
//! (within the tolerance); edges are cut at the analytic roots of h along their curves; on a face
//! the zero set of h is a set of iso-parameter lines for the cases handled here (a plane against
//! a plane, a cylinder, cone, sphere, torus or surface of revolution whose axis is normal to the
//! plane, a cylinder or extrusion parallel to it, a cone or sphere whose axis lies in it), so the pieces of every face follow from where
//! the face's boundary meets those lines, ordered along each line. Faces, edges and vertices
//! that lie on the plane are first-class: an edge on the plane joins the cut faces exactly when
//! the solid's wedge at the edge holds both sides of the plane there. Where the zero set is a
//! general curve it is traced with certified topology (gsplit_zero.rs), loops inside the face
//! included. No mesh decides topology; anything else (a tangency) is refused.

use crate::fxhash::FxMap;
use crate::gbool::{assemble, faces_from_uses, local2, out_normal, Use};
use crate::gbrep::*;
use crate::geom::*;
use crate::gsplit_zero::{Chain, Field, Place, Spot};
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
    /// A traced piece of the zero set (s: about its length in the parameters; o, d, p unused).
    Chain(std::rc::Rc<(std::rc::Rc<Field>, Chain)>),
}

impl Iso {
    /// The line's parameter nearest q.
    fn s_of(&self, q: P2) -> f64 {
        match &self.kind {
            IsoKind::Chain(c) => c.1.locate(&c.0, q).0,
            _ => dot2([q[0] - self.o[0], q[1] - self.o[1]], self.d),
        }
    }
    /// Distance of q from the line.
    fn offset(&self, q: P2) -> f64 {
        match &self.kind {
            IsoKind::Graph(gr) => gr.offset(q),
            IsoKind::Chain(c) => c.1.locate(&c.0, q).1,
            _ => (dot2([q[0] - self.o[0], q[1] - self.o[1]], self.p)).abs(),
        }
    }
    /// The side of h > 0 next to the line at s (a graph's can change along it).
    fn p_at(&self, s: f64) -> R<P2> {
        match &self.kind {
            IsoKind::Graph(gr) => gr.pvec(s),
            IsoKind::Chain(c) => Ok(c.1.frame(&c.0, s).1),
            _ => Ok(self.p),
        }
    }
    /// The line's direction at s.
    fn d_at(&self, s: f64) -> P2 {
        match &self.kind {
            IsoKind::Chain(c) => c.1.frame(&c.0, s).0,
            _ => self.d,
        }
    }
    /// The length of a closed line.
    fn closed(&self) -> Option<f64> {
        match &self.kind {
            IsoKind::Chain(c) if c.1.closed => Some(c.1.len()),
            _ => None,
        }
    }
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

/// Whether a line or circle at the angle t, along which the plane is tangent to a round, runs inside the angles a face covers. (At their end it bounds the face: within the angle
/// over which rounding moves it, far less than the round needs to leave the plane.)
fn touches(t: f64, range: (f64, f64)) -> bool {
    if !trace_on() {
        return !copies(t, Some(TAU), range.0, range.1, 1e-6).is_empty();
    }
    copies(t, Some(TAU), range.0, range.1, 1e-6).iter().any(|&x| x > range.0 + 1e-6 && x < range.1 - 1e-6)
}

/// The side a spherical face lies on whose pole touches the plane, when the touch cuts nothing: the
/// face does not reach that pole, or has it at a corner with other faces, or holds it inside (there
/// the plane meets a ball's solid in that one point, and the cut round a hollow touches the hollow
/// in it).
fn ball_touch(g: &GBrep, fi: usize, pl: &Pl, tau: f64, vr: (f64, f64)) -> Option<i8> {
    let f = &g.faces[fi];
    let Surface::Sphere(ax, r) = &f.surf else { return None };
    if crate::budget::env_on!("BZK_NO_BALL_TOUCH") {
        return None;
    }
    let (a, h0) = (dot(ax.z, pl.n), pl.h(ax.o));
    if dot(ax.x, pl.n).hypot(dot(ax.y, pl.n)) * r > tau || (h0.abs() - r).abs() > tau {
        return None;
    }
    let side = if h0 > 0.0 { 1 } else { -1 };
    // The pole towards the plane.
    let top = -h0 * a > 0.0;
    let off = |v: f64| (0.5 * PI - v.abs()) * r > 1e3 * tau;
    let reached = if top { !off(vr.1.max(0.0)) } else { !off(vr.0.min(0.0)) };
    if !reached {
        return Some(side);
    }
    let pole = add(ax.o, mul(ax.z, if top { *r } else { -r }));
    let mut at = (0..g.verts.len()).filter(|&v| dist(g.verts[v].p, pole) <= 1e3 * tau);
    at.next()?;
    // Where other faces meet it at the pole, the cut there is theirs.
    at.next().is_none().then_some(side)
}

/// Zero set of h on a face's surface; `ur`, `vr` are the face's parameter ranges (from its
/// boundary) for placing periodic copies.
fn zero_set(s: &Surface, pl: &Pl, tau: f64, scale: f64, ur: (f64, f64), vr: (f64, f64)) -> R<Zero> {
    let n = pl.n;
    // A line can lie just outside the boundary's range (a crossing at its very end, an edge or a
    // seam along the plane within the tolerance); one that no boundary crossing uses does nothing.
    let eps = 1e-9 + 1e-2 * (ur.1 - ur.0).min(vr.1 - vr.0).clamp(0.0, 1.0);
    let eps = if crate::budget::env_on!("BZK_NO_LINE_EPS") { 1e-9 } else { eps };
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
                    if !touches(ut, ur) {
                        // The touching line is outside this face or bounds it: no zero inside.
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
                if (r + c * sa).abs() <= tau && trace_on() && (c <= vr.0 - tau || c >= vr.1 + tau) {
                    // The apex is not on this face: all of it lies to one side.
                    return Ok(Zero::Side(sgn(a * ca * (0.5 * (vr.0 + vr.1) - c), 0.0)));
                }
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
            } else if trace_on() && a.abs() * r <= tau && h0.abs() <= tau {
                // The plane holds the axis: two meridians.
                let phi = by.atan2(bx);
                ulines(vec![(phi + 0.5 * PI, -1.0), (phi - 0.5 * PI, 1.0)])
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
                    if trace_on() && !touches(0.5 * PI * k.signum(), vr) {
                        // The touching circle is outside this face or bounds it.
                        return Ok(Zero::Side(-sgn(k * a, 0.0)));
                    }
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
    if crate::budget::env_on!("BZK_NO_NURBS_SPLIT") {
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
                if crate::budget::env_on!("BZK_DEBUG_SPLIT") {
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
        (Surface::Sphere(ax, r), &IsoKind::U) => {
            let (su, cu) = iso.o[0].sin_cos();
            let x = add(mul(ax.x, cu), mul(ax.y, su));
            Curve::Circle { ax: Ax { o: ax.o, z: cross(x, ax.z), x, y: ax.z }, r: *r }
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
    let curve = Curve::Nurbs(Shared::new(Nurbs::new(3, &bp, None, &us, &mults)));
    Ok((curve, PCurve::Spline { knots: us.into(), poles: p2.into() }, dev))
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
    /// Parameters just before and just after its middle.
    uvm: (P2, P2),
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
    /// Where the boundary's own parameter curves are there.
    raw: (P2, P2),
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
    /// The least tolerance of the edge.
    floor: f64,
    /// Use direction (forward or not) that keeps the face's part above the plane on the left.
    fw_above: bool,
}

/// Leads an end (0: first) of a new edge to the point p and the parameters q where the face's
/// boundary passes the plane, if it is more than `least` off: input edges can lie some way off
/// their faces. Left open, such a gap in the parameters counts with the whole width of the face in
/// its vector area, and the parts' volumes come to depend on where they are measured from. The
/// shift fades out over a stretch much longer than the gap; the edge becomes a cubic there.
fn lead_end(a: &mut Arc, surf: &Surface, end: usize, p: P3, q: P2, least: f64, tau: f64) -> R<()> {
    let te = if end == 0 { a.t0 } else { a.t1 };
    let (pe, qe) = (a.curve.at(te), a.pc.at(te));
    let dq = [q[0] - qe[0], q[1] - qe[1]];
    let dp = sub(p, pe);
    let gap = len(dp).max(dist(surf.at(q[0], q[1]), surf.at(qe[0], qe[1])));
    if gap <= least || (gap == 0.0 && dq == [0.0; 2]) {
        return Ok(());
    }
    // Nodes: where both curves are cubic already, else close enough for the tolerance.
    struct Node {
        t: f64,
        p: P3,
        d: P3,
        q: P2,
        e: P2,
    }
    let mut ns: Vec<Node> = Vec::new();
    match (&a.curve, &a.pc) {
        (Curve::Nurbs(_), PCurve::Spline { knots, poles }) => {
            let n = knots.len() - 1;
            for (k, &t) in knots.iter().enumerate() {
                let (p, d) = a.curve.d1(t);
                let (i, j, h) = if k < n { (3 * k, 3 * k + 1, knots[k + 1] - t) } else { (3 * n - 1, 3 * n, t - knots[n - 1]) };
                let e = [0, 1].map(|c| 3.0 * (poles[j][c] - poles[i][c]) / h);
                ns.push(Node { t, p, d, q: poles[3 * k], e });
            }
        }
        (c, PCurve::Line { d: e, .. }) => {
            // A circle or ellipse misses its cubic over an angle h by r h^4 / 384.
            let size = match c {
                Curve::Circle { r, .. } => *r,
                Curve::Ellipse { a, .. } => *a,
                Curve::Line { .. } => 0.0,
                Curve::Nurbs(_) => return Ok(()),
            };
            let h = (384.0 * 0.02 * tau / size.max(1e-300)).powf(0.25);
            let n = (((a.t1 - a.t0) / h).ceil() as usize).max(8);
            for k in 0..=n {
                let t = a.t0 + (a.t1 - a.t0) * k as f64 / n as f64;
                let (p, d) = c.d1(t);
                ns.push(Node { t, p, d, q: a.pc.at(t), e: *e });
            }
        }
        _ => return Ok(()),
    }
    let n = ns.len() - 1;
    let step = if end == 0 { ns[1].t - ns[0].t } else { ns[n].t - ns[n - 1].t };
    let l = step.max(50.0 * gap / len(a.curve.d1(te).1));
    if l > 0.5 * (a.t1 - a.t0) && n > 1 {
        return Ok(());
    }
    for m in &mut ns {
        let x = (m.t - te).abs() / l;
        if x < 1.0 {
            let w = (1.0 - x) * (1.0 - x) * (1.0 + 2.0 * x);
            let dw = 6.0 * x * (x - 1.0) / l * if end == 0 { 1.0 } else { -1.0 };
            m.p = add(m.p, mul(dp, w));
            m.d = add(m.d, mul(dp, dw));
            for k in 0..2 {
                m.q[k] += dq[k] * w;
                m.e[k] += dq[k] * dw;
            }
        }
    }
    let (mut b, mut b2) = (vec![ns[0].p], vec![ns[0].q]);
    for w in ns.windows(2) {
        let h = (w[1].t - w[0].t) / 3.0;
        b.push(add(w[0].p, mul(w[0].d, h)));
        b.push(sub(w[1].p, mul(w[1].d, h)));
        b2.push([w[0].q[0] + w[0].e[0] * h, w[0].q[1] + w[0].e[1] * h]);
        b2.push([w[1].q[0] - w[1].e[0] * h, w[1].q[1] - w[1].e[1] * h]);
        b2.push(w[1].q);
    }
    b.push(ns[n].p);
    let ts: Vec<f64> = ns.iter().map(|m| m.t).collect();
    let mults: Vec<usize> = (0..=n).map(|i| if i == 0 || i == n { 4 } else { 2 }).collect();
    a.curve = Curve::Nurbs(Shared::new(Nurbs::new(3, &b, None, &ts, &mults)));
    a.pc = PCurve::Spline { knots: ts.into(), poles: b2.into() };
    a.dev = a.dev.max(2.0 * gap);
    Ok(())
}

/// The edges along a traced line from s0 (vertex v0) to s1 (v1), one more vertex at each corner.
#[allow(clippy::too_many_arguments)]
fn chain_arcs(c: &(std::rc::Rc<Field>, Chain), face: usize, surf: &Surface, pl: &Pl, tau: f64, s0: f64, s1: f64, v0: usize, v1: usize, vp: &mut Vec<(P3, f64)>, arcs: &mut Vec<Arc>) -> R<()> {
    let (field, ch) = c;
    let mut ends = vec![(s0, v0)];
    for s in ch.corners(field, surf, s0, s1) {
        let q = ch.at(field, s);
        vp.push((surf.at(q[0], q[1]), 0.1 * tau));
        ends.push((s, vp.len() - 1));
    }
    ends.push((s1, v1));
    for w in ends.windows(2) {
        let (curve, pc, t0, t1, dev) = ch.edge(field, surf, &|p| pl.h(p), w[0].0, w[1].0, tau.min(1e-6), tau)?;
        let (d, p) = ch.frame(field, 0.5 * (w[0].0 + w[1].0));
        arcs.push(Arc { face, curve, t0, t1, v0: w[0].1, v1: w[1].1, pc, dev, floor: 1e-7, fw_above: dot2(rot(d), p) > 0.0 });
    }
    Ok(())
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
    let first = split_at(g, o, n, 1.0, false);
    match &first {
        Err(_) if !crate::budget::env_on!("BZK_NO_SPLIT_TOL") => {}
        _ => return first,
    }
    // Traced: graphs (a cone's run to infinity, a cylinder's) as certified chains too.
    let tries: &[(f64, bool)] = if trace_on() { &[(1.0, true), (10.0, false), (10.0, true)] } else { &[(10.0, false)] };
    for &(k, traced) in tries {
        match split_at(g, o, n, k, traced) {
            Ok(r) => return Ok(r),
            Err(e) => {
                if crate::budget::env_on!("BZK_DEBUG_SPLIT") {
                    eprintln!("gsplit at {k} traced {traced}: {e}");
                }
            }
        }
    }
    first
}

// General zero sets traced with certified topology (BZK_NO_SPLIT_TRACE turns it off).
fn trace_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_SPLIT_TRACE").is_none())
}

/// A face's boundary in its parameters as polygons, for telling points clear of it from inside to
/// outside.
struct FaceDom {
    polys: Vec<Vec<P2>>,
    /// Copies of the face by whole periods.
    shifts: Vec<P2>,
    /// A use is stored a period away from its neighbours: the polygons then stand for the face
    /// only up to whole periods.
    moved: bool,
    /// Points nearer the polygons than this are not decided.
    margin: f64,
    /// The parameters the boundary covers, as stored.
    lo: P2,
    hi: P2,
}

impl FaceDom {
    fn new(g: &GBrep, fi: usize) -> R<FaceDom> {
        let f = &g.faces[fi];
        let per = [f.surf.uperiod(), f.surf.vperiod()];
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        let mut polys: Vec<Vec<P2>> = Vec::new();
        let mut dev = 0.0f64;
        let mut moved = false;
        for w in &f.wires {
            let mut poly: Vec<P2> = Vec::new();
            for &(e, fw) in w {
                let ed = &g.edges[e];
                let (_, p1, p2) = ed.pcs.iter().find(|x| x.0 == fi).ok_or("split: an edge without parameter curve on its face")?;
                let pc = if !fw && p2.is_some() { p2.as_ref().unwrap() } else { p1 };
                // Every second point only measures how far the polygon is from the curve.
                let mut ts: Vec<f64> = match pc {
                    PCurve::Line { .. } => vec![ed.t0, ed.t1],
                    PCurve::Trig { .. } => (0..=128).map(|i| ed.t0 + (ed.t1 - ed.t0) * i as f64 / 128.0).collect(),
                    PCurve::Spline { knots, .. } => {
                        let mut v = vec![ed.t0];
                        for k in knots.windows(2) {
                            v.extend((1..=8).map(|i| k[0] + (k[1] - k[0]) * i as f64 / 8.0).filter(|&t| t > ed.t0 && t < ed.t1));
                        }
                        v.push(ed.t1);
                        v
                    }
                };
                if !fw {
                    ts.reverse();
                }
                let mut qs: Vec<P2> = ts.iter().map(|&t| pc.at(t)).collect();
                for q in &qs {
                    for k in 0..2 {
                        lo[k] = lo[k].min(q[k]);
                        hi[k] = hi[k].max(q[k]);
                    }
                }
                for c in qs.windows(3) {
                    let d = [c[2][0] - c[0][0], c[2][1] - c[0][1]];
                    let l = d[0].hypot(d[1]);
                    if l > 0.0 {
                        dev = dev.max((dot2(rot(d), [c[1][0] - c[0][0], c[1][1] - c[0][1]]) / l).abs());
                    }
                }
                // A use stored a period away from the one before it.
                if let Some(&z) = poly.last() {
                    for k in 0..2 {
                        if let Some(p) = per[k] {
                            let m = ((z[k] - qs[0][k]) / p).round() * p;
                            moved |= m != 0.0;
                            qs.iter_mut().for_each(|q| q[k] += m);
                        }
                    }
                }
                poly.extend(qs);
            }
            polys.push(poly);
        }
        let ext = (hi[0] - lo[0]).hypot(hi[1] - lo[1]);
        let mut gap = 0.0f64;
        for p in &polys {
            let n = p.len();
            for i in 0..n {
                let j = (i + 1) % n;
                if i + 1 == n {
                    gap = gap.max((p[i][0] - p[j][0]).hypot(p[i][1] - p[j][1]));
                }
            }
        }
        if !(gap <= 1e-3 * ext) {
            return Err("split: a boundary does not close in its face's parameters".into());
        }
        let sh = |k: usize| -> Vec<f64> { per[k].map_or(vec![0.0], |p| vec![-p, 0.0, p]) };
        let shifts = sh(0).into_iter().flat_map(|a| sh(1).into_iter().map(move |b| [a, b])).collect();
        Ok(FaceDom { polys, shifts, moved, margin: 2.0 * dev + 2.0 * gap + 1e-7 * ext, lo, hi })
    }
    /// Inside the face (or, with `any`, a copy of it), and the distance from the boundary.
    fn at(&self, q: P2, any: bool) -> (bool, f64) {
        let (mut inside, mut d) = (false, f64::INFINITY);
        for s in self.shifts.iter().filter(|s| any || **s == [0.0, 0.0]) {
            let p = [q[0] - s[0], q[1] - s[1]];
            let mut odd = false;
            for poly in &self.polys {
                let n = poly.len();
                for i in 0..n {
                    let (a, b) = (poly[i], poly[(i + 1) % n]);
                    if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]) {
                        odd = !odd;
                    }
                    let e = [b[0] - a[0], b[1] - a[1]];
                    let l2 = dot2(e, e);
                    let t = if l2 > 0.0 { (dot2([p[0] - a[0], p[1] - a[1]], e) / l2).clamp(0.0, 1.0) } else { 0.0 };
                    d = d.min((p[0] - a[0] - t * e[0]).hypot(p[1] - a[1] - t * e[1]));
                }
            }
            inside |= odd;
        }
        (inside, d)
    }
    /// Whether a line runs inside the face over [s0, s1], from points clear of the boundary.
    /// None: no such point (it runs along the boundary).
    fn line_inside(&self, l: &Iso, s0: f64, s1: f64, any: bool) -> R<Option<bool>> {
        let IsoKind::Chain(c) = &l.kind else { return Ok(None) };
        let mut r = None;
        for k in 0..13 {
            let (inside, d) = self.at(c.1.at(&c.0, s0 + (s1 - s0) * (k as f64 + 0.5) / 13.0), any);
            if d <= self.margin {
                continue;
            }
            if r.is_some_and(|x| x != inside) {
                if crate::budget::env_on!("BZK_DEBUG_SPLIT") {
                    let q = c.1.at(&c.0, s0 + (s1 - s0) * (k as f64 + 0.5) / 13.0);
                    eprintln!("line {s0} .. {s1} of {} closed {}: at {q:?} inside {inside}, {d:e} from the boundary (margin {:e}, over {:?} {:?})", c.1.len(), c.1.closed, self.margin, self.lo, self.hi);
                }
                return Err("split: an intersection curve crosses a boundary unnoticed".into());
            }
            r = Some(inside);
        }
        Ok(r)
    }
}

/// The zero set on a face's surface over the parameters its boundary covers and a little beyond,
/// traced as chains.
///
/// Where the plane is tangent to the surface at a boundary vertex on it, the boundary's signs to
/// both sides of the vertex settle it: different signs, and exactly one branch runs from there
/// into the face; the same sign, and none does. `found`: these events with their line. Where it is
/// tangent along a piece of the boundary on it (`on`), the strip next to that piece within the
/// tolerance is left out; a branch that runs into it from inside the face is refused later.
fn traced_zero(f: &GFace, pl: &Pl, tau: f64, scale: f64, dom: &FaceDom, events: &[Event], [on, points]: [&[Vec<P2>]; 2], side: i8, found: &mut Vec<(usize, Option<usize>)>) -> R<Zero> {
    let bx = {
        let mut b = [0.0; 4];
        for k in 0..2 {
            let w = (dom.hi[k] - dom.lo[k]).max(1e-9);
            b[2 * k] = dom.lo[k] - 0.0213 * w;
            b[2 * k + 1] = dom.hi[k] + 0.0187 * w;
        }
        b
    };
    let field = Field::new(&f.surf, pl.o, pl.n, tau, bx).ok_or("split: no bounds for this surface's height")?;
    let place = |b: &[f64; 4]| {
        let (inside, d) = dom.at([0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])], true);
        if !inside && d > dom.margin + 0.5 * (b[1] - b[0]).hypot(b[3] - b[2]) {
            Place::Outside
        } else if inside && d > dom.margin {
            Place::Inside
        } else {
            Place::Near
        }
    };
    // A surface of curvature 1 / scale leaves the plane by tau within sqrt(2 tau scale).
    let spot_events: Vec<usize> = (0..events.len()).filter(|&i| events[i].va == events[i].vb).collect();
    let spots: Vec<Spot> = spot_events
        .iter()
        .map(|&i| {
            let q = events[i].uva;
            let (_, su, sv) = f.surf.d1(q[0], q[1]);
            let r = 2.0 * (tau * scale).sqrt();
            let reach = [len(su), len(sv)].map(|l| if l > 0.0 { r / l } else { 0.0 });
            Spot { q, reach }
        })
        .collect();
    let strip = |b: &[f64; 4]| {
        if on.is_empty() {
            return (false, false);
        }
        let (_, su, sv) = f.surf.d1(0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3]));
        let m = [len(su), len(sv)];
        let r = 2.0 * (tau * scale).sqrt();
        let near = |q: P2| {
            on.iter().any(|l| {
                l.windows(2).any(|w| {
                    let at = |p: P2| [(p[0] - q[0]) * m[0], (p[1] - q[1]) * m[1]];
                    let (a, c) = (at(w[0]), at(w[1]));
                    let e = [c[0] - a[0], c[1] - a[1]];
                    let l2 = dot2(e, e);
                    let t = if l2 > 0.0 { (-dot2(a, e) / l2).clamp(0.0, 1.0) } else { 0.0 };
                    (a[0] + t * e[0]).hypot(a[1] + t * e[1]) <= r
                })
            })
        };
        let all = [[b[0], b[2]], [b[0], b[3]], [b[1], b[2]], [b[1], b[3]]].into_iter().all(near);
        (all, all || near([0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])]))
    };
    // Within the margin of a boundary piece on the plane or at one point of it.
    let near_on = |q: P2| {
        dom.shifts.iter().any(|s| {
            let q = [q[0] - s[0], q[1] - s[1]];
            on.iter().chain(points).flat_map(|c| c.windows(2)).any(|w| {
                let (a, e) = ([q[0] - w[0][0], q[1] - w[0][1]], [w[1][0] - w[0][0], w[1][1] - w[0][1]]);
                let l2 = dot2(e, e);
                let t = if l2 > 0.0 { (dot2(a, e) / l2).clamp(0.0, 1.0) } else { 0.0 };
                (a[0] - t * e[0]).hypot(a[1] - t * e[1]) <= dom.margin
            })
        })
    };
    let mut first = None;
    for at in [0.5, 0.4713, 0.5391] {
        match field.chains(&place, &strip, &spots, at) {
            Ok(mut cs) => {
                // Fragments between cells left out at the same tangency are part of it.
                cs.retain(|c| {
                    let Some(k) = c.spots[0].filter(|_| c.spots[0] == c.spots[1]) else { return true };
                    let sp = &spots[k];
                    (0..=8).any(|i| {
                        let q = c.at(&field, c.len() * i as f64 / 8.0);
                        (0..2).any(|d| (q[d] - sp.q[d]).abs() > sp.reach[d])
                    })
                });
                // At a pole every u is the point: a branch belongs to the event of its own u there
                // (each change of side around the pole is an event).
                if !crate::budget::env_on!("BZK_NO_POLE_BRANCHES") {
                    let pole = |s: &Spot| s.reach[0] > bx[1] - bx[0];
                    for c in cs.iter_mut() {
                        for end in 0..2 {
                            let Some(k) = c.spots[end].filter(|&k| pole(&spots[k])) else { continue };
                            let u = c.at(&field, if end == 0 { 0.0 } else { c.len() })[0];
                            let v = spots[k].q[1];
                            c.spots[end] = (0..spots.len())
                                .filter(|&j| pole(&spots[j]) && (spots[j].q[1] - v).abs() <= spots[k].reach[1])
                                .min_by(|&i, &j| (spots[i].q[0] - u).abs().total_cmp(&(spots[j].q[0] - u).abs()));
                        }
                    }
                }
                for (k, sp) in spots.iter().enumerate() {
                    if !cs.iter().any(|c| c.spots.contains(&Some(k))) {
                        continue;
                    }
                    let mut into: Vec<(usize, usize)> = Vec::new();
                    for (ci, c) in cs.iter().enumerate() {
                        for end in 0..2 {
                            if c.spots[end] != Some(k) {
                                continue;
                            }
                            // The first point along it clear of the boundary.
                            let l = c.len();
                            let clear = (1..=40).rev().find_map(|j| {
                                let s = l * 0.5f64.powi(j);
                                let (inside, d) = dom.at(c.at(&field, if end == 0 { s } else { l - s }), dom.moved);
                                (d > dom.margin).then_some(inside)
                            });
                            match clear {
                                Some(true) => into.push((ci, end)),
                                Some(false) => {}
                                // Along the boundary: a piece of it on the plane is no branch into the face.
                                None if (0..=40).all(|j| near_on(c.at(&field, l * j as f64 / 40.0))) => {}
                                None => {
                                    if crate::budget::env_on!("BZK_DEBUG_SPLIT") {
                                        eprintln!("tangency at {:?} (reach {:?}), margin {:e}, over {:?} {:?}", sp.q, sp.reach, dom.margin, dom.lo, dom.hi);
                                        for c in &cs {
                                            eprintln!("  chain {:?} -> {:?} length {} closed {} spots {:?}: {:?}", c.at(&field, 0.0), c.at(&field, c.len()), c.len(), c.closed, c.spots, (0..=8).map(|j| dom.at(c.at(&field, c.len() * j as f64 / 8.0), dom.moved)).collect::<Vec<_>>());
                                        }
                                        for e in events {
                                            eprintln!("  event {} {} v {} {} uv {:?} {:?}", e.a, e.b, e.va, e.vb, e.uva, e.uvb);
                                        }
                                        eprintln!("  on {:?}", on.iter().map(|o| (o[0], o[o.len() - 1])).collect::<Vec<_>>());
                                    }
                                    return Err("split: a branch from a tangency runs along the boundary".into());
                                }
                            }
                        }
                    }
                    let e = &events[spot_events[k]];
                    if into.len() != (e.a != e.b) as usize {
                        if crate::budget::env_on!("BZK_DEBUG_SPLIT") {
                            eprintln!("tangency at {:?} (reach {:?}), sides {} {}, branches in {into:?}", sp.q, sp.reach, e.a, e.b);
                            for c in &cs {
                                eprintln!("  chain {:?} -> {:?} length {} closed {} spots {:?}", c.at(&field, 0.0), c.at(&field, c.len()), c.len(), c.closed, c.spots);
                            }
                        }
                        return Err("split: the plane is tangent to a face at a vertex where several branches meet".into());
                    }
                    if let Some(&(ci, end)) = into.first() {
                        let c = cs[ci].clone();
                        cs[ci] = c.bridged(&field, end, sp.q);
                    }
                    found.push((spot_events[k], into.first().map(|x| x.0)));
                }
                let field = std::rc::Rc::new(field);
                return Ok(Zero::Lines(
                    cs.into_iter().map(|c| Iso { o: [0.0; 2], d: [0.0; 2], p: [0.0; 2], kind: IsoKind::Chain(std::rc::Rc::new((field.clone(), c))) }).collect(),
                ));
            }
            Err(e) => {
                let stop = !e.contains("cell") && !e.contains("join");
                first.get_or_insert(e);
                if stop {
                    break;
                }
            }
        }
    }
    // A tangency inside the face, whose whole boundary is clear of the plane on one side.
    if side != 0 {
        let out = |q: P2| dot(unit(f.surf.normal(q[0], q[1])), pl.n) * if f.rev { -1.0 } else { 1.0 };
        if field.rests(&place, side as f64, &out) {
            return Ok(Zero::Side(side));
        }
    }
    Err(first.unwrap())
}

/// The pieces of a degenerate edge at a cone's apex or a sphere's pole that lies on the plane:
/// next to it h goes like a cos u + b sin u + c, so each stretch of u between its roots leaves the
/// point to one side of the plane. None where that is not clear cut.
///
/// A root at an end of the edge is a seam that lies on the plane: no piece ends inside there.
fn apex_pieces(g: &GBrep, e: usize, pl: &Pl, tau: f64, scale: f64) -> Option<Vec<Piece>> {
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
    let far = dv;
    let dv = dv.signum() * 1e-3 * dv.abs().min(scale);
    let p0 = f.surf.at(qa[0], qa[1]);
    let seam_on = |u: f64| {
        !crate::budget::env_on!("BZK_NO_SEAM_ON_CUT") && (1..=8).all(|k| pl.h(f.surf.at(u, qa[1] + far * k as f64 / 8.0)).abs() <= tau)
    };
    // How far apart in u the surface keeps clear of the plane's tolerance.
    let wide = (1..=8).map(|k| f.surf.d1(qa[0], qa[1] + far * k as f64 / 8.0)).map(|d| len(d.1)).fold(0.0, f64::max);
    let ueps = (2.0 * tau / wide.max(1e-300)).clamp(1e-9, 1e-3);
    let ends = [seam_on(qa[0].min(qb[0])), seam_on(qa[0].max(qb[0]))];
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
            // (A root just before the lower end is one turn on, just past the upper one.)
            while u < uhi {
                if u - ulo < ueps && ends[0] || uhi - u < ueps && ends[1] {
                    u += TAU;
                    continue;
                }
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

fn split_at(g: &GBrep, o: P3, n: P3, ktol: f64, traced: bool) -> R<(GBrep, GBrep, Vec<Option<usize>>)> {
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
                if let Some(ps) = apex_pieces(g, ei, &pl, tau, scale) {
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
                    its.push(Item { e, k, fw, sign: p.sign, va, vb, uva: uv(ta), uvb: uv(tb), uvm: (uv(ta + 0.499 * (tb - ta)), uv(ta + 0.501 * (tb - ta))) });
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
        let mut zero = match ball_touch(g, fi, &pl, tau, vr) {
            Some(side) => Zero::Side(side),
            None => zero_set(&f.surf, &pl, tau, scale, ur, vr)?,
        };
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
                        events.push(Event { a: its[i].sign, b: its[j].sign, va: v, vb: v, uva: at(v, its[i].uvb), uvb: at(v, its[j].uva), raw: (its[i].uvb, its[i].uvb) });
                    }
                    k += 1;
                } else {
                    // A run on the plane from j to the next piece off it.
                    let mut l = j;
                    while its[(l + 1) % m].sign == 0 {
                        l = (l + 1) % m;
                    }
                    let nx = (l + 1) % m;
                    events.push(Event { a: its[i].sign, b: its[nx].sign, va: its[j].va, vb: its[l].vb, uva: at(its[j].va, its[j].uva), uvb: at(its[l].vb, its[l].uvb), raw: (its[j].uva, its[l].uvb) });
                    let steps = (nx + m - i) % m;
                    k += if steps == 0 { m } else { steps };
                }
            }
        }
        // General zero sets are traced; the boundary in the parameters goes with them.
        let mut dom: Option<FaceDom> = None;
        // Per event at a tangency: the line that ends there, if one does.
        let mut at_spot: Vec<(usize, Option<usize>)> = Vec::new();
        let general = match &zero {
            Zero::General => true,
            Zero::Lines(ls) => traced && ls.iter().any(|l| matches!(l.kind, IsoKind::Graph(_))),
            _ => false,
        };
        if general && trace_on() {
            let d = FaceDom::new(g, fi)?;
            let mut found = Vec::new();
            // The boundary's pieces on the plane.
            let mut on: Vec<Vec<P2>> = Vec::new();
            for it in all.iter().filter(|it| it.sign == 0) {
                let (_, p1, p2) = g.edges[it.e].pcs.iter().find(|x| x.0 == fi).ok_or("split: an edge without parameter curve on its face")?;
                let pc = if !it.fw && p2.is_some() { p2.as_ref().unwrap() } else { p1 };
                let p = &pieces[it.e][it.k];
                on.push((0..=32).map(|i| pc.at(p.t0 + (p.t1 - p.t0) * i as f64 / 32.0)).collect());
            }
            // Boundary pieces that are one point of the plane (a pole): h vanishes all along them.
            let mut points: Vec<Vec<P2>> = Vec::new();
            for it in all.iter().filter(|it| g.edges[it.e].curve.is_none()) {
                let ed = &g.edges[it.e];
                if pl.h(g.verts[ed.v0].p).abs() > tau {
                    continue;
                }
                let (_, p1, _) = ed.pcs.iter().find(|x| x.0 == fi).ok_or("split: an edge without parameter curve on its face")?;
                points.push((0..=32).map(|i| p1.at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / 32.0)).collect());
            }
            // The side all of the boundary is clear on, if it is.
            let side = match all.first() {
                Some(x) if all.iter().all(|it| it.sign == x.sign) && events.is_empty() => x.sign,
                _ => 0,
            };
            zero = traced_zero(f, &pl, tau, scale, &d, &events, [&on, &points], side, &mut found).inspect_err(|e| {
                if crate::budget::env_on!("BZK_DEBUG_SPLIT") {
                    eprintln!("domain {:?} {:?} margin {:e} tau {tau:e}", d.lo, d.hi, d.margin);
                    for it in &all {
                        let ed = &g.edges[it.e];
                        let (ta, tb) = (pieces[it.e][it.k].t0, pieces[it.e][it.k].t1);
                        let hs: Vec<f64> = ed.curve.as_ref().map_or(vec![], |c| (0..=4).map(|k| pl.h(c.at(ta + (tb - ta) * k as f64 / 4.0))).collect());
                        eprintln!("  item e{} k{} fw {} sign {} v {}->{} uv {:?} -> {:?} h {hs:?} tol {:.1e}", it.e, it.k, it.fw, it.sign, it.va, it.vb, it.uva, it.uvb, ed.tol);
                    }
                    for e in &events {
                        eprintln!("  event {} {} v {} {} uv {:?} {:?}", e.a, e.b, e.va, e.vb, e.uva, e.uvb);
                    }
                    eprintln!("face {fi} (boundary signs {:?}): {e}", all.iter().map(|it| it.sign).collect::<Vec<_>>());
                }
            })?;
            at_spot = found;
            dom = Some(d);
        }
        let mut plan = FacePlan { items: Vec::new(), arcs: Vec::new(), whole: None };
        let crossing = events.iter().any(|e| e.a != e.b);
        let ext = ((ur.1 - ur.0).hypot(vr.1 - vr.0)).max(1e-12);
        let utol = 1e-6 * ext;
        // Each event on its nearest line; it must lie on it within the parameter tolerance, or in
        // 3D: the surface at its parameters as near the plane as the boundary there is near the
        // surface (an edge within its tolerance of the face).
        let fits = |q: P2, v: usize| {
            let sp = f.surf.at(q[0], q[1]);
            pl.h(sp).abs() <= tau + 2.0 * dist(sp, vp[v].0)
        };
        let mut owner: Vec<Option<usize>> = Vec::with_capacity(events.len());
        // Closed lines on which no event changes sides, running inside the face.
        let mut loops: Vec<bool> = Vec::new();
        if let Zero::Lines(lines) = &zero {
            for (ei, e) in events.iter().enumerate() {
                if let Some(x) = at_spot.iter().find(|x| x.0 == ei) {
                    owner.push(x.1);
                    continue;
                }
                let mut ds: Vec<(f64, usize)> = lines.iter().enumerate().map(|(li, l)| (l.offset(e.uva).max(l.offset(e.uvb)), li)).collect();
                ds.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
                if dom.is_some() && ds.len() > 1 && ds[1].0 <= utol {
                    return Err("split: a boundary crossing between two branches of an intersection curve".into());
                }
                owner.push(ds.first().filter(|&&(d, _)| d <= utol || (fits(e.uva, e.va) && fits(e.uvb, e.vb))).map(|b| b.1));
            }
            for (li, l) in lines.iter().enumerate() {
                let mine = || events.iter().zip(&owner).filter(|(_, o)| **o == Some(li)).map(|(e, _)| e);
                let mut is = false;
                if let (Some(len), Some(dom)) = (l.closed(), &dom) {
                    if mine().all(|e| e.a == e.b) {
                        is = match dom.line_inside(l, 0.0, len, dom.moved)? {
                            Some(x) => x,
                            // Along a whole boundary that lies on the plane.
                            None if wires.iter().any(|w| w.iter().all(|it| it.sign == 0)) => false,
                            None => return Err("split: an intersection curve follows a boundary off the plane".into()),
                        };
                    }
                }
                loops.push(is);
            }
            // The same loop one period on.
            if let Some(dom) = &dom {
                for li in 0..lines.len() {
                    let IsoKind::Chain(c) = &lines[li].kind else { continue };
                    if loops[li] {
                        let q = c.1.at(&c.0, 0.0);
                        let again = |s: &P2| (0..li).any(|j| loops[j] && lines[j].offset([q[0] + s[0], q[1] + s[1]]) <= utol);
                        loops[li] = !dom.shifts.iter().any(again);
                    }
                }
            }
        }
        let crossing = crossing || loops.contains(&true);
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
                if sd != 0 && dom.is_some() {
                    // Traced: no part of the zero set is inside the face.
                    if let (Zero::Lines(ls), Some(dom)) = (&zero, &dom) {
                        for l in ls {
                            let IsoKind::Chain(c) = &l.kind else { continue };
                            if !dom.moved && dom.line_inside(l, 0.0, c.1.len(), false)? == Some(true) {
                                return Err("split: an intersection line leaves its face".into());
                            }
                        }
                    }
                    plan.whole = Some(whole_side(sd)?);
                    plans.push({
                        for its in &wires {
                            for it in its {
                                plan.items.push((it.clone(), part_of(sd)));
                            }
                        }
                        plan
                    });
                    continue;
                }
                // On a plane, and along the rulings of a cylinder, a cone or an extrusion, the
                // distance to the plane is affine, and the face meets each such line in segments
                // that end on its boundary: its extremes are the boundary's. Where the whole
                // surface misses the plane there is nothing to look for either.
                let by_boundary = matches!(f.surf, Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Extrusion(..));
                let none = matches!(&zero, Zero::Lines(ls) if ls.is_empty());
                if sd != 0 && (by_boundary || none) && !crate::budget::env_on!("BZK_NO_BOUNDARY_SIDE") {
                    plan.whole = Some(whole_side(sd)?);
                } else {
                    let (mn, mx) = face_range(g, fi, &pl, scale);
                    let defl = 2e-3 * scale;
                    let sd = if sd != 0 { sd } else if mn > 2.0 * defl { 1 } else if mx < -2.0 * defl { -1 } else { 0 };
                    if sd == 0 || (sd > 0 && mn < -2.0 * defl) || (sd < 0 && mx > 2.0 * defl) {
                        return Err("split: a face crosses the plane away from its boundary".into());
                    }
                    plan.whole = Some(whole_side(sd)?);
                }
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
                let mut used = vec![false; events.len()];
                for (li, l) in lines.iter().enumerate() {
                    // Events on this line: (s_lo, s_hi, v_lo, v_hi, event index)
                    let mut evs: Vec<(f64, f64, usize, usize, usize)> = Vec::new();
                    for (ei, e) in events.iter().enumerate() {
                        if owner[ei] == Some(li) {
                            used[ei] = true;
                            let (sa, sb) = (l.s_of(e.uva), l.s_of(e.uvb));
                            evs.push(if sa <= sb { (sa, sb, e.va, e.vb, ei) } else { (sb, sa, e.vb, e.va, ei) });
                        }
                    }
                    evs.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
                    let curve = match &l.kind {
                        IsoKind::Graph(_) | IsoKind::Chain(_) => None,
                        _ => Some(iso_curve(&f.surf, l)?),
                    };
                    // Whether the face lies after an event that changes sides.
                    let after_at = |s: f64, e: &Event| -> R<bool> {
                        let lp = l.p_at(s)?;
                        let m = if e.b > 0 { lp } else { [-lp[0], -lp[1]] };
                        Ok(dot2(rot(m), l.d_at(s)) > 0.0)
                    };
                    // Walk along the line: inside the face or not.
                    let mut inside = false;
                    if let Some(len) = l.closed() {
                        if evs.is_empty() {
                            if loops[li] {
                                // A loop inside the face: a closed edge from a new vertex.
                                let IsoKind::Chain(c) = &l.kind else { unreachable!() };
                                let q = c.1.at(&c.0, 0.0);
                                vp.push((f.surf.at(q[0], q[1]), 0.1 * tau));
                                let v = vp.len() - 1;
                                let n0 = arcs.len();
                                chain_arcs(c, fi, &f.surf, &pl, tau, 0.0, len, v, v, &mut vp, &mut arcs)?;
                                plan.arcs.extend(n0..arcs.len());
                            }
                            continue;
                        }
                        if evs.iter().any(|x| x.1 - x.0 > utol) {
                            return Err("split: a closed intersection curve lies partly on a boundary".into());
                        }
                        // Start where the line enters the face, and end there one turn on.
                        let mut k0 = None;
                        for (k, x) in evs.iter().enumerate() {
                            if events[x.4].a != events[x.4].b && after_at(x.1, &events[x.4])? {
                                k0 = Some(k);
                                break;
                            }
                        }
                        let k0 = match k0 {
                            Some(k) => k,
                            None if loops[li] => {
                                inside = true;
                                0
                            }
                            None if evs.iter().all(|x| events[x.4].a == events[x.4].b) => continue,
                            None => return Err("split: crossings along an intersection line do not alternate".into()),
                        };
                        evs.rotate_left(k0);
                        let turn = evs.len() - k0;
                        for x in evs.iter_mut().skip(turn) {
                            x.0 += len;
                            x.1 += len;
                        }
                        let x = evs[0];
                        evs.push((x.0 + len, x.1 + len, x.2, x.3, x.4));
                    }
                    let n_walk = evs.len() - l.closed().is_some() as usize;
                    // A traced line must run where the events say it does.
                    let runs = |s0: f64, s1: f64, want: bool| -> R<()> {
                        if let Some(dom) = &dom {
                            if s1 > s0 && !dom.moved && dom.line_inside(l, s0, s1, false)?.is_some_and(|x| x != want) {
                                if crate::budget::env_on!("BZK_DEBUG_SPLIT") {
                                    eprintln!("face {fi} rev {} wires {}: line {li} over {s0} .. {s1} is not inside {want}; events {evs:?}", f.rev, wires.len());
                                    for e in &events {
                                        eprintln!("  event {} {} v {} {} uv {:?} {:?}", e.a, e.b, e.va, e.vb, e.uva, e.uvb);
                                    }
                                }
                                return Err("split: an intersection curve crosses a boundary unnoticed".into());
                            }
                        }
                        Ok(())
                    };
                    if let (IsoKind::Chain(c), None) = (&l.kind, l.closed()) {
                        runs(0.0, evs.first().map_or(c.1.len(), |x| x.0), false)?;
                        if let Some(x) = evs.last() {
                            runs(x.1, c.1.len(), false)?;
                        }
                    }
                    for (k, &(_, shi, _, vhi, ei)) in evs.iter().enumerate().take(n_walk) {
                        let e = &events[ei];
                        if e.a != e.b {
                            let after = after_at(shi, e)?;
                            if inside == after {
                                if crate::budget::env_on!("BZK_DEBUG_SPLIT") {
                                    eprintln!("face {fi} {:?}: events along line o {:?} d {:?} p {:?}:", std::mem::discriminant(&f.surf), l.o, l.d, l.p);
                                    for e in &events {
                                        let off = l.offset(e.uva);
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
                                runs(shi, nlo, true)?;
                                // The boundary's parameters at an event, at its end met last or first.
                                let raw = |ei: usize, last: bool| {
                                    let e = &events[ei];
                                    if (l.s_of(e.uva) <= l.s_of(e.uvb)) == last { e.raw.1 } else { e.raw.0 }
                                };
                                let to = [raw(ei, true), raw(evs[k + 1].4, false)];
                                if let IsoKind::Chain(c) = &l.kind {
                                    let n0 = arcs.len();
                                    chain_arcs(c, fi, &f.surf, &pl, tau, shi, nlo, vhi, nvlo, &mut vp, &mut arcs)?;
                                    plan.arcs.extend(n0..arcs.len());
                                    let n1 = arcs.len() - 1;
                                    lead_end(&mut arcs[n0], &f.surf, 0, vp[vhi].0, to[0], 0.0, tau)?;
                                    lead_end(&mut arcs[n1], &f.surf, 1, vp[nvlo].0, to[1], 0.0, tau)?;
                                    continue;
                                }
                                let sm = 0.5 * (shi + nlo);
                                let fw_above = dot2(rot(l.d_at(sm)), l.p_at(sm)?) > 0.0;
                                let (cv, pc, t0, t1, dev) = match (&curve, &l.kind) {
                                    (Some(c), _) => (c.clone(), PCurve::Line { o: l.o, d: l.d }, shi, nlo, 0.0),
                                    (None, IsoKind::Graph(gr)) => {
                                        let (c, pc, dev) = graph_edge(&f.surf, gr, shi, nlo, 0.1 * tau)?;
                                        (c, pc, shi, nlo, dev)
                                    }
                                    _ => unreachable!(),
                                };
                                // A meridian is exact; a half ball has no edge off the plane to measure a
                                // wider tolerance against.
                                let exact = matches!((&f.surf, &l.kind), (Surface::Sphere(..), IsoKind::U));
                                let floor = if exact { 1e-7 } else { 0.2 * tau };
                                arcs.push(Arc { face: fi, curve: cv, t0, t1, v0: vhi, v1: nvlo, pc, dev, floor, fw_above });
                                if plane.is_none() && trace_on() {
                                    let a = arcs.last_mut().unwrap();
                                    lead_end(a, &f.surf, 0, vp[vhi].0, to[0], 2.0 * tau, tau)?;
                                    lead_end(a, &f.surf, 1, vp[nvlo].0, to[1], 2.0 * tau, tau)?;
                                }
                                plan.arcs.push(arcs.len() - 1);
                            }
                        } else if let Some(&(nlo, ..)) = evs.get(k + 1) {
                            runs(shi, nlo, false)?;
                        }
                    }
                    if inside && l.closed().is_none() {
                        return Err("split: an intersection line leaves its face".into());
                    }
                }
                if events.iter().zip(&used).any(|(e, u)| !u && e.a != e.b) {
                    if crate::budget::env_on!("BZK_DEBUG_SPLIT") {
                        eprintln!("face {fi} {:?} rev {} ur {ur:?} vr {vr:?} tau {tau:e}", f.surf, f.rev);
                        for l in &lines { eprintln!("  line o {:?} d {:?} p {:?}", l.o, l.d, l.p); }
                        for (e, u) in events.iter().zip(&used) {
                            let sp = f.surf.at(e.uva[0], e.uva[1]);
                            eprintln!("  event used {u} a {} b {} v {} {} uv {:?} {:?} h {:e} h(surf) {:e} off surf {:e}", e.a, e.b, e.va, e.vb, e.uva, e.uvb, pl.h(vp[e.va].0), pl.h(sp), dist(sp, vp[e.va].0));
                        }
                    }
                    return Err("split: a boundary crossing lies on no intersection line".into());
                }
                if events.iter().zip(&used).enumerate().any(|(ei, (_, u))| !u && !at_spot.iter().any(|x| x.0 == ei)) {
                    return Err("split: a boundary touches the plane off the intersection lines".into());
                }
                if plan.arcs.is_empty() && !lines.is_empty() && crossing {
                    if crate::budget::env_on!("BZK_DEBUG_SPLIT") {
                        eprintln!("face {fi} {:?} rev {} ur {ur:?} vr {vr:?} tau {tau:e} utol {utol:e}", f.surf, f.rev);
                        for l in &lines { eprintln!("  line o {:?} d {:?} p {:?}", l.o, l.d, l.p); }
                        for e in &events {
                            eprintln!("  event a {} b {} v {} {} uv {:?} {:?} h {:e}", e.a, e.b, e.va, e.vb, e.uva, e.uvb, pl.h(vp[e.va].0));
                        }
                        for it in &all {
                            eprintln!("  item e{} k{} sign {} v {}->{} uv {:?} -> {:?}", it.e, it.k, it.sign, it.va, it.vb, it.uva, it.uvb);
                        }
                    }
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
                            // (On a traced line the piece's own middle; it may be strongly curved.)
                            let (qa, qb) = if dom.is_some() { it.uvm } else { (it.uva, it.uvb) };
                            let mid = [0.5 * (qa[0] + qb[0]), 0.5 * (qa[1] + qb[1])];
                            let l = lines
                                .iter()
                                .min_by(|a, b| a.offset(mid).partial_cmp(&b.offset(mid)).unwrap())
                                .filter(|l| l.offset(mid) <= utol || {
                                    let sp = f.surf.at(mid[0], mid[1]);
                                    pl.h(sp).abs() <= tau + 2.0 * g.edges[it.e].tol.max(tau)
                                })
                                .ok_or("split: a boundary piece on the plane lies on no intersection line")?;
                            let d = [qb[0] - qa[0], qb[1] - qa[1]];
                            let x = dot2(rot(d), l.p_at(l.s_of(mid))?);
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
                        part.out.edges.push(GEdge { curve: ed.curve.clone(), t0: pc.t0, t1: pc.t1, v0, v1, tol: ed.tol, pcs: Vec::new().into() });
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
                let id = arc_edge(part, ai, a, &vp);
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
            for nf in faces {
                part.out.faces[nf].tag = f.tag;
                part.origins.push(Some(fi));
            }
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
                    CapUse::Arc(ai, fw) => (arc_edge(part, ai, &arcs[ai], &vp), fw),
                    CapUse::Piece(e, k, fw) => {
                        let pc = &pieces[e][k];
                        let id = match part.emap.get(&(e, k)) {
                            Some(&x) => x,
                            None => {
                                let ed = &g.edges[e];
                                let (v0, v1) = (part.vert(pc.v0, &vp), part.vert(pc.v1, &vp));
                                part.out.edges.push(GEdge { curve: ed.curve.clone(), t0: pc.t0, t1: pc.t1, v0, v1, tol: ed.tol, pcs: Vec::new().into() });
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
    crate::gcheck::check_partition(g, [&below, &above])?;
    Ok((below, above, origins))
}

fn arc_edge(part: &mut Part, ai: usize, a: &Arc, vp: &[(P3, f64)]) -> usize {
    if let Some(&x) = part.amap.get(&ai) {
        return x;
    }
    let (v0, v1) = (part.vert(a.v0, vp), part.vert(a.v1, vp));
    let dev = dist(a.curve.at(a.t0), vp[a.v0].0).max(dist(a.curve.at(a.t1), vp[a.v1].0)).max(a.dev);
    part.out.edges.push(GEdge { curve: Some(a.curve.clone()), t0: a.t0, t1: a.t1, v0, v1, tol: a.floor.max(1.5 * dev), pcs: Vec::new().into() });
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
    // A curved face tangent to the plane at the edge leaves it to one side all along the edge:
    // its direction counts as turned to that side by a hair (more than two in the same direction
    // could not be told apart).
    let mut lift = [0.0f64; 2];
    if trace_on() {
        for (k, &(fi, fw)) in uses.iter().enumerate() {
            let (d, _, on) = dirs[k];
            if !on && dot(d, pl.n).abs() < 1e-6 {
                lift[k] = 1e-6 * leaves_to(g, e, p, fi, fw, pl)?;
            }
        }
        if lift[0] != 0.0 && lift[1] != 0.0 && dot(dirs[0].0, dirs[1].0) > 0.0 {
            return Err("split: two faces leave the plane tangentially on the same side of an edge".into());
        }
    }
    let ang = |d: P3| dot(d, pl.n).atan2(dot(d, w));
    let (d1, n1, on1) = dirs[0];
    let (d2v, _, on2) = dirs[1];
    let s = if dot(mul(n1, -1.0), cross(t, d1)) > 0.0 { 1.0 } else { -1.0 };
    // Turned towards the upper side: up from the direction w, down from -w.
    let up = |d: P3, l: f64| if l == 0.0 { ang(d) } else if dot(d, w) > 0.0 { l } else { PI - l };
    let (th1, th2) = (up(d1, lift[0]), up(d2v, lift[1]));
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

/// The side (1: above) to which a face tangent to the plane along an edge on it leaves the plane:
/// the slope of h a little way into the face, at five places along the edge and at two distances,
/// must have one sign and grow with the distance as a curvature makes it.
fn leaves_to(g: &GBrep, e: usize, p: &Piece, fi: usize, fw: bool, pl: &Pl) -> R<f64> {
    let bad = || -> String { "split: a curved face is tangent to the plane at an edge on it".into() };
    let ed = &g.edges[e];
    let f = &g.faces[fi];
    let c = ed.curve.as_ref().unwrap();
    let (_, p1, p2) = ed.pcs.iter().find(|x| x.0 == fi).ok_or_else(bad)?;
    let pc = if !fw && p2.is_some() { p2.as_ref().unwrap() } else { p1 };
    let (lo, hi) = crate::gprim::bbox(g);
    let size = dist(lo, hi);
    let mut sg = 0.0f64;
    for k in 0..5 {
        let t = p.t0 + (p.t1 - p.t0) * (0.1 + 0.2 * k as f64);
        let q = pc.at(t);
        let (_, su, sv) = f.surf.d1(q[0], q[1]);
        let ns = unit(cross(su, sv));
        let tt = unit(c.d1(t).1);
        let d = cross(ns, if fw { tt } else { mul(tt, -1.0) });
        // The parameters' direction of d: least squares in the tangent plane.
        let (a, b, cc) = (dot(su, su), dot(su, sv), dot(sv, sv));
        let det = a * cc - b * b;
        if !(det > 1e-12 * a * cc) {
            return Err(bad());
        }
        let (x, y) = (dot(su, d), dot(sv, d));
        let w = [(cc * x - b * y) / det, (a * y - b * x) / det];
        let slope = |r: f64| {
            let (_, u, v) = f.surf.d1(q[0] + r * w[0], q[1] + r * w[1]);
            dot(add(mul(u, w[0]), mul(v, w[1])), pl.n)
        };
        let s0 = slope(0.0);
        let (s1, s2) = (slope(1e-4 * size) - s0, slope(2e-4 * size) - s0);
        let ok = s1.signum() == s2.signum() && s2.abs() > 1.5 * s1.abs() && s2.abs() < 3.0 * s1.abs() && s1.abs() > 1e-7 && s1.abs() > 10.0 * s0.abs();
        if !ok || (sg != 0.0 && sg != s1.signum()) {
            return Err(bad());
        }
        sg = s1.signum();
    }
    Ok(sg)
}

/// The range of h over face fi's display mesh.
fn face_range(g: &GBrep, fi: usize, pl: &Pl, scale: f64) -> (f64, f64) {
    let mut part = GBrep { verts: g.verts.clone(), edges: g.edges.clone(), faces: vec![g.faces[fi].clone()], shells: Vec::new(), solids: Vec::new() };
    for e in part.edges.iter_mut() {
        e.pcs.retain(|x| x.0 == fi);
        for x in e.pcs.iter_mut() {
            x.0 = 0;
        }
    }
    let mut r = (f64::INFINITY, f64::NEG_INFINITY);
    if let Ok(m) = tessellate_labeled(&part, 2e-3 * scale, 0.5, f64::INFINITY, None) {
        for &i in &m.idx {
            let h = pl.h(m.pos[i as usize]);
            r = (r.0.min(h), r.1.max(h));
        }
    }
    r
}
