//! Intersection of two parametric (freeform) surfaces over parameter boxes.
//!
//! Neither surface has an implicit function, so the curves are found by enclosure: each
//! parameter box is a set of points within a known distance of its centre's image (the
//! surface's speed bounded from its poles, `local_speed`), and two boxes whose spheres are
//! apart hold no common point. Pairs of boxes are split until small; every remaining pair is a
//! place where the surfaces may meet, and Newton's method from its centres finds a point there.
//! From each point found the curve is traced both ways (predictor along the tangent, Newton on
//! the plane across it) until it leaves either box or closes; points on a traced curve are not
//! traced again. Refused (None) where the surfaces come near tangency, where two branches come
//! close, where a small pair holds no point although its spheres overlap deeply, or where the
//! work would grow too large.

mod nodes;

use crate::gbool::{duv, surf_surf, xtangent};
use crate::geom::*;
use crate::gxsect::{dbg, Comp};

/// Bounds of |S_u| and |S_v| over the box b: for a spline, from the hodograph poles of the
/// knot spans the box touches (convex hull of the derivative), else the surface's own bounds.
fn local_speed(s: &Surface, b: [f64; 4]) -> Option<[f64; 2]> {
    let Surface::Nurbs(n) = s else {
        return crate::gxsect::param_speed_bounds_hi(s, b);
    };
    let (nu, nv) = (n.ku.n(), n.kv.n());
    if nu * nv != n.pw.len() {
        return None;
    }
    let span = |k: &Knots, t: f64| -> usize {
        let (p, last) = (k.deg, k.n() - 1);
        let t = t.clamp(k.k[p], k.k[last + 1]);
        let mut s = p;
        while s < last && k.k[s + 1] <= t {
            s += 1;
        }
        s
    };
    let (pu, pv) = (n.ku.deg, n.kv.deg);
    let (iu0, iu1) = (span(&n.ku, b[0]).saturating_sub(pu), span(&n.ku, b[2]));
    let (jv0, jv1) = (span(&n.kv, b[1]).saturating_sub(pv), span(&n.kv, b[3]));
    let mut c = [0.0; 3];
    let mut wmin = f64::INFINITY;
    let mut cnt = 0.0;
    for i in iu0..=iu1 {
        for j in jv0..=jv1 {
            let h = n.pw[i * nv + j];
            if !(h[3] > 0.0) {
                return None;
            }
            wmin = wmin.min(h[3]);
            for k in 0..3 {
                c[k] += h[k] / h[3];
            }
            cnt += 1.0;
        }
    }
    c = [c[0] / cnt, c[1] / cnt, c[2] / cnt];
    let mut rr = 0.0f64;
    for i in iu0..=iu1 {
        for j in jv0..=jv1 {
            let h = n.pw[i * nv + j];
            rr = rr.max(dist([h[0] / h[3], h[1] / h[3], h[2] / h[3]], c));
        }
    }
    // Hodograph poles along one direction: (p / (k[i+p+1] - k[i+1])) (P[i+1] - P[i]).
    let dir = |u: bool| -> f64 {
        let (k, p) = if u { (&n.ku.k, pu) } else { (&n.kv.k, pv) };
        if p == 0 {
            return 0.0;
        }
        let (mut hx, mut hw) = (0.0f64, 0.0f64);
        let (a0, a1, b0, b1) = if u { (iu0, iu1, jv0, jv1) } else { (jv0, jv1, iu0, iu1) };
        for a in a0..a1 {
            let den = k[a + p + 1] - k[a + 1];
            if den <= 0.0 {
                continue;
            }
            let f = p as f64 / den;
            for o in b0..=b1 {
                let (x, y) = if u { (n.pw[a * nv + o], n.pw[(a + 1) * nv + o]) } else { (n.pw[o * nv + a], n.pw[o * nv + a + 1]) };
                let d = [(y[0] - x[0]) * f, (y[1] - x[1]) * f, (y[2] - x[2]) * f, (y[3] - x[3]) * f];
                hx = hx.max(len([d[0] - c[0] * d[3], d[1] - c[1] * d[3], d[2] - c[2] * d[3]]));
                hw = hw.max(d[3].abs());
            }
        }
        (hx + rr * hw) / wmin
    };
    Some([dir(true), dir(false)])
}

#[derive(Clone, Copy)]
struct Cell {
    b: [f64; 4],
    c: P3,
    r: f64,
}

/// A surface with its speed bounds: per knot-span box for a spline, else once over the whole
/// box (valid for every box inside it).
struct Enc<'a> {
    s: &'a Surface,
    glob: Option<[f64; 2]>,
}

impl<'a> Enc<'a> {
    fn new(s: &'a Surface, outer: [f64; 4]) -> Option<Enc<'a>> {
        let glob = if matches!(s, Surface::Nurbs(_)) { None } else { Some(local_speed(s, outer)?) };
        Some(Enc { s, glob })
    }

    fn cell(&self, b: [f64; 4]) -> Option<Cell> {
        let hi = match self.glob {
            Some(g) => g,
            None => local_speed(self.s, b)?,
        };
        let (uc, vc) = (0.5 * (b[0] + b[2]), 0.5 * (b[1] + b[3]));
        Some(Cell { b, c: self.s.at(uc, vc), r: 0.5 * (hi[0] * (b[2] - b[0]) + hi[1] * (b[3] - b[1])) })
    }

    fn split(&self, x: &Cell) -> Option<[Cell; 4]> {
        let b = x.b;
        let (um, vm) = (0.5 * (b[0] + b[2]), 0.5 * (b[1] + b[3]));
        Some([self.cell([b[0], b[1], um, vm])?, self.cell([um, b[1], b[2], vm])?, self.cell([b[0], vm, um, b[3]])?, self.cell([um, vm, b[2], b[3]])?])
    }
}

/// Balls covering a parametric surface over a box: a lower bound of the distance from any point
/// to that part of the surface (each ball holds the surface over its cell).
pub(crate) struct Hull {
    cells: Vec<Cell>,
}

impl Hull {
    pub(crate) fn new(s: &Surface, b: [f64; 4], scale: f64) -> Option<Hull> {
        let e = Enc::new(s, b)?;
        let mut cells = vec![e.cell(b)?];
        // Split the largest ball until 256 balls or all below a hundredth of the scale.
        while cells.len() < 256 {
            let (k, r) = cells.iter().enumerate().fold((0, 0.0), |m, (i, c)| if c.r > m.1 { (i, c.r) } else { m });
            if r <= 1e-2 * scale {
                break;
            }
            let x = cells.swap_remove(k);
            cells.extend(e.split(&x)?);
        }
        Some(Hull { cells })
    }

    /// Whether every ball lies on one side of the zero set of the distance-like f, clear of it.
    pub(crate) fn one_side(&self, f: impl Fn(P3) -> f64, tol: f64) -> bool {
        let mut sign = 0.0;
        for c in &self.cells {
            let v = f(c.c);
            if v.abs() <= c.r + tol || (sign != 0.0 && v.signum() != sign) {
                return false;
            }
            sign = v.signum();
        }
        true
    }

    /// No point of the covered surface is nearer p than this.
    pub(crate) fn dist_lb(&self, p: P3) -> f64 {
        self.cells.iter().map(|c| dist(p, c.c) - c.r).fold(f64::INFINITY, f64::min)
    }
}

/// A piece of a surface over the parameter box b, enclosed by the convex hull of `pts` grown by
/// `e`. For a spline the points are the Bezier poles of the piece (e = 0), else the corners, with
/// e a bound of the distance from the bilinear patch through them. Both close in on the surface
/// with the square of the piece's size, so near parallel surfaces part after few splits.
struct Patch {
    b: [f64; 4],
    /// Homogeneous poles, (pu + 1) x (pv + 1), v fastest; empty when not a spline.
    pw: Vec<[f64; 4]>,
    deg: (usize, usize),
    pts: Vec<P3>,
    e: f64,
    lo: P3,
    hi: P3,
    /// Extents along the two parameters, a normal and two edge directions.
    ext: [f64; 2],
    axes: [P3; 3],
    /// Its two halves, once asked for: many partners split the same piece.
    kids: std::cell::OnceCell<Option<[std::rc::Rc<Patch>; 2]>>,
}

/// Bezier poles over [a, b] (within one span) of the spline curve with the poles f(0..n).
fn bezier_piece(k: &Knots, a: f64, b: f64, f: &dyn Fn(usize) -> [f64; 4]) -> Vec<[f64; 4]> {
    let p = k.deg;
    let last = k.n() - 1;
    let m = 0.5 * (a + b);
    let mut s = p;
    while s < last && k.k[s + 1] <= m {
        s += 1;
    }
    let ctl: Vec<[f64; 4]> = (s - p..=s).map(f).collect();
    (0..=p)
        .map(|j| {
            // The blossom at (a, .., a, b, .., b), b taken j times.
            let mut d = ctl.clone();
            for r in 1..=p {
                let t = if r <= p - j { a } else { b };
                for i in (r..=p).rev() {
                    let (k0, k1) = (k.k[s - p + i], k.k[s + 1 + i - r]);
                    let w = (t - k0) / (k1 - k0);
                    for c in 0..4 {
                        d[i][c] = d[i - 1][c] * (1.0 - w) + d[i][c] * w;
                    }
                }
            }
            d[p]
        })
        .collect()
}

/// Bounds of |S_uu|, |S_uv| and |S_vv| over b, for the elementary surfaces.
fn second_bounds(s: &Surface, b: [f64; 4]) -> Option<[f64; 3]> {
    Some(match s {
        Surface::Plane(_) => [0.0; 3],
        Surface::Cyl(_, r) => [r.abs(), 0.0, 0.0],
        Surface::Cone(_, r, h) => {
            let q = |v: f64| (r + v * h.sin()).abs();
            [q(b[1]).max(q(b[3])), h.sin().abs(), 0.0]
        }
        Surface::Sphere(_, r) => [r.abs(); 3],
        Surface::Torus(_, r0, r1) => [r0.abs() + r1.abs(), r1.abs(), r1.abs()],
        Surface::Extrusion(c, _) => [curve_bounds(c, b[0], b[2])?.1, 0.0, 0.0],
        Surface::Revolution(c, o, a) => {
            let (d1, d2) = curve_bounds(c, b[1], b[3])?;
            let q = sub(c.at(0.5 * (b[1] + b[3])), *o);
            [len(cross(q, *a)) + 0.5 * d1 * (b[3] - b[1]), d1, d2]
        }
        Surface::Nurbs(_) => return None,
    })
}

/// Bounds of |c'| and |c''| over [t0, t1] (for a spline: within one span).
fn curve_bounds(c: &Curve, t0: f64, t1: f64) -> Option<(f64, f64)> {
    let n = match c {
        Curve::Line { .. } => return Some((1.0, 0.0)),
        Curve::Circle { r, .. } => return Some((r.abs(), r.abs())),
        Curve::Ellipse { a, b, .. } => return Some((a.abs().max(b.abs()), a.abs().max(b.abs()))),
        Curve::Nurbs(n) => n,
    };
    let (lo, hi) = n.kn.domain();
    let tiny = 1e-9 * (hi - lo);
    if t0 < lo - tiny || t1 > hi + tiny || !(t1 > t0) || n.kn.n() != n.pw.len() {
        return None;
    }
    let pw = bezier_piece(&n.kn, t0, t1, &|i| n.pw[i]);
    if pw.iter().any(|h| !(h[3] > 0.0)) {
        return None;
    }
    let (m, dt) = (pw.len(), t1 - t0);
    let pts: Vec<P3> = pw.iter().map(|h| [h[0] / h[3], h[1] / h[3], h[2] / h[3]]).collect();
    let o = mul(pts.iter().fold([0.0; 3], |s, q| add(s, *q)), 1.0 / m as f64);
    let rr = pts.iter().fold(0.0f64, |r, q| r.max(dist(*q, o)));
    // The curve about o is A / w.
    let a: Vec<P3> = (0..m).map(|i| mul(sub(pts[i], o), pw[i][3])).collect();
    let wmin = pw.iter().fold(f64::INFINITY, |w, h| w.min(h[3]));
    let p = (m - 1) as f64;
    let (mut a1, mut w1, mut a2, mut w2) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for i in 1..m {
        a1 = a1.max(p / dt * dist(a[i], a[i - 1]));
        w1 = w1.max(p / dt * (pw[i][3] - pw[i - 1][3]).abs());
        if i > 1 {
            let f = p * (p - 1.0) / (dt * dt);
            a2 = a2.max(f * len(add(sub(a[i], a[i - 1]), sub(a[i - 2], a[i - 1]))));
            w2 = w2.max(f * (pw[i][3] - 2.0 * pw[i - 1][3] + pw[i - 2][3]).abs());
        }
    }
    let d1 = (a1 + w1 * rr) / wmin;
    Some((d1, (a2 + 2.0 * w1 * d1 + w2 * rr) / wmin))
}

impl Patch {
    fn finish(b: [f64; 4], pw: Vec<[f64; 4]>, deg: (usize, usize), pts: Vec<P3>, e: f64) -> Patch {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for q in &pts {
            for k in 0..3 {
                lo[k] = lo[k].min(q[k] - e);
                hi[k] = hi[k].max(q[k] + e);
            }
        }
        let nv = if pw.is_empty() { 2 } else { deg.1 + 1 };
        let nu = pts.len() / nv;
        let (c00, c01, c10, c11) = (pts[0], pts[nv - 1], pts[(nu - 1) * nv], pts[nu * nv - 1]);
        let mut ext = [0.0f64; 2];
        for j in 0..nv {
            ext[0] = ext[0].max((1..nu).map(|i| dist(pts[i * nv + j], pts[(i - 1) * nv + j])).sum());
        }
        for i in 0..nu {
            ext[1] = ext[1].max((1..nv).map(|j| dist(pts[i * nv + j], pts[i * nv + j - 1])).sum());
        }
        let un = |v: P3| if len(v) > 0.0 { unit(v) } else { [0.0; 3] };
        let (du, dv) = (add(sub(c10, c00), sub(c11, c01)), add(sub(c01, c00), sub(c11, c10)));
        let n = un(cross(du, dv));
        let axes = [n, un(cross(n, du)), un(cross(n, dv))];
        Patch { b, pw, deg, pts, e, lo, hi, ext, axes, kids: Default::default() }
    }

    fn of_poles(b: [f64; 4], pw: Vec<[f64; 4]>, deg: (usize, usize)) -> Option<Patch> {
        if pw.iter().any(|h| !(h[3] > 0.0)) {
            return None;
        }
        let pts = pw.iter().map(|h| [h[0] / h[3], h[1] / h[3], h[2] / h[3]]).collect();
        Some(Patch::finish(b, pw, deg, pts, 0.0))
    }

    fn of_box(s: &Surface, b: [f64; 4]) -> Option<Patch> {
        let h = second_bounds(s, b)?;
        let (du, dv) = (b[2] - b[0], b[3] - b[1]);
        let e = 0.125 * (h[0] * du * du + 2.0 * h[1] * du * dv + h[2] * dv * dv);
        let pts = vec![s.at(b[0], b[1]), s.at(b[0], b[3]), s.at(b[2], b[1]), s.at(b[2], b[3])];
        Some(Patch::finish(b, Vec::new(), (1, 1), pts, e))
    }

    fn cuts(k: &Knots, lo: f64, hi: f64) -> Vec<f64> {
        let tiny = 1e-12 * (hi - lo);
        let mut v = vec![lo];
        for &t in &k.k[k.deg..=k.n()] {
            if t > v[v.len() - 1] + tiny && t < hi - tiny {
                v.push(t);
            }
        }
        v.push(hi);
        v
    }

    /// The pieces covering s over b: one per knot span of a spline, a few of another surface.
    fn cover(s: &Surface, b: [f64; 4]) -> Option<Vec<Patch>> {
        if let Surface::Nurbs(n) = s {
            let nv = n.kv.n();
            if n.ku.n() * nv != n.pw.len() {
                return None;
            }
            let (cu, cv) = (Self::cuts(&n.ku, b[0], b[2]), Self::cuts(&n.kv, b[1], b[3]));
            let (pu, pv) = (n.ku.deg, n.kv.deg);
            let mut out = Vec::with_capacity((cu.len() - 1) * (cv.len() - 1));
            for w in cu.windows(2) {
                let rows: Vec<Vec<[f64; 4]>> = (0..nv).map(|j| bezier_piece(&n.ku, w[0], w[1], &|i| n.pw[i * nv + j])).collect();
                for z in cv.windows(2) {
                    let mut pw = Vec::with_capacity((pu + 1) * (pv + 1));
                    for i in 0..=pu {
                        pw.extend(bezier_piece(&n.kv, z[0], z[1], &|j| rows[j][i]));
                    }
                    out.push(Patch::of_poles([w[0], z[0], w[1], z[1]], pw, (pu, pv))?);
                }
            }
            return Some(out);
        }
        // An angle in eighths of a turn, a spline profile by its spans.
        let split = |d: usize| -> Vec<f64> {
            let (lo, hi) = (b[d], b[d + 2]);
            let turns = match s {
                Surface::Plane(_) | Surface::Nurbs(_) => false,
                Surface::Cyl(..) | Surface::Cone(..) => d == 0,
                Surface::Sphere(..) | Surface::Torus(..) => true,
                Surface::Extrusion(c, _) | Surface::Revolution(c, ..) => {
                    if (d == 0) == matches!(s, Surface::Extrusion(..)) {
                        match &**c {
                            Curve::Nurbs(n) => return Self::cuts(&n.kn, lo, hi),
                            Curve::Line { .. } => false,
                            _ => true,
                        }
                    } else {
                        matches!(s, Surface::Revolution(..))
                    }
                }
            };
            let n = if turns { ((hi - lo) / (std::f64::consts::TAU / 8.0)).ceil().clamp(1.0, 16.0) as usize } else { 1 };
            (0..=n).map(|k| if k == n { hi } else { lo + (hi - lo) * k as f64 / n as f64 }).collect()
        };
        let (cu, cv) = (split(0), split(1));
        let mut out = Vec::new();
        for w in cu.windows(2) {
            for z in cv.windows(2) {
                out.push(Patch::of_box(s, [w[0], z[0], w[1], z[1]])?);
            }
        }
        Some(out)
    }

    fn size(&self) -> f64 {
        self.ext[0].max(self.ext[1]) + 2.0 * self.e
    }

    /// The halves, made once.
    fn kids(&self, s: &Surface) -> Option<&[std::rc::Rc<Patch>; 2]> {
        self.kids.get_or_init(|| self.halves(s).map(|h| h.map(std::rc::Rc::new))).as_ref()
    }

    /// Two halves across the longer direction.
    fn halves(&self, s: &Surface) -> Option<[Patch; 2]> {
        let u = self.ext[0] >= self.ext[1];
        let d = if u { 0 } else { 1 };
        let m = 0.5 * (self.b[d] + self.b[d + 2]);
        if !(m > self.b[d] && m < self.b[d + 2]) {
            return None;
        }
        let (mut b0, mut b1) = (self.b, self.b);
        b0[d + 2] = m;
        b1[d] = m;
        if self.pw.is_empty() {
            return Some([Patch::of_box(s, b0)?, Patch::of_box(s, b1)?]);
        }
        let (nu, nv) = (self.deg.0 + 1, self.deg.1 + 1);
        let (mut l, mut r) = (self.pw.clone(), self.pw.clone());
        let (lines, n, step) = if u { (nv, nu, nv) } else { (nu, nv, 1) };
        for q in 0..lines {
            let at = |i: usize| if u { i * step + q } else { q * nv + i };
            for k in 1..n {
                for i in (k..n).rev() {
                    for c in 0..4 {
                        l[at(i)][c] = 0.5 * (l[at(i - 1)][c] + l[at(i)][c]);
                    }
                }
                for i in 0..n - k {
                    for c in 0..4 {
                        r[at(i)][c] = 0.5 * (r[at(i)][c] + r[at(i + 1)][c]);
                    }
                }
            }
        }
        Some([Patch::of_poles(b0, l, self.deg)?, Patch::of_poles(b1, r, self.deg)?])
    }

    /// Whether some axis parts the two enclosures by more than tol: no common point then.
    fn apart(&self, o: &Patch, tol: f64) -> bool {
        if (0..3).any(|k| self.lo[k] > o.hi[k] + tol || o.lo[k] > self.hi[k] + tol) {
            return true;
        }
        let m = self.e + o.e + tol;
        let along = |a: P3| -> bool {
            if a == [0.0; 3] {
                return false;
            }
            let r = |p: &Patch| p.pts.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |x, q| {
                let d = dot(*q, a);
                (x.0.min(d), x.1.max(d))
            });
            let (x, y) = (r(self), r(o));
            x.0 > y.1 + m || y.0 > x.1 + m
        };
        let c = sub(o.pts[o.pts.len() / 2], self.pts[self.pts.len() / 2]);
        let line = cross(self.axes[0], o.axes[0]);
        self.axes.iter().chain(&o.axes).any(|&a| along(a))
            || (len(c) > 0.0 && along(unit(c)))
            // Across the line in which the two planes meet.
            || (len(line) > 1e-6 && (along(unit(cross(line, self.axes[0]))) || along(unit(cross(line, o.axes[0])))))
    }

    /// Whether p is farther than `band` from the enclosure along some axis.
    fn off(&self, p: P3, band: f64) -> bool {
        let far = |a: P3| {
            let v = dot(p, a);
            let r = self.pts.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |m, q| { let d = dot(*q, a); (m.0.min(d), m.1.max(d)) });
            v < r.0 - self.e - band || v > r.1 + self.e + band
        };
        let c = sub(p, self.pts[self.pts.len() / 2]);
        let l = len(c);
        (0..3).any(|k| p[k] < self.lo[k] - band || p[k] > self.hi[k] + band) || self.axes.iter().any(|a| far(*a)) || (l > 0.0 && far(mul(c, 1.0 / l)))
    }

    fn mid(&self) -> P2 {
        [0.5 * (self.b[0] + self.b[2]), 0.5 * (self.b[1] + self.b[3])]
    }
}

/// Surfaces with an enclosure from their own second derivatives.
pub(crate) fn elementary(s: &Surface) -> bool {
    !matches!(s, Surface::Nurbs(_) | Surface::Extrusion(..) | Surface::Revolution(..))
}

pub(crate) fn hull_ssi_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_HULL_SSI").is_none())
}

/// A face's surface over its parameter box b (t: the box for tracing), and its pieces.
pub(crate) struct FaceCover {
    pub(crate) b: [f64; 4],
    pub(crate) t: [f64; 4],
    pieces: Option<Vec<std::rc::Rc<Patch>>>,
    /// The surface closes on itself at the ends of its domain without running on smoothly (no
    /// period), and the box reaches both: a curve traced over that seam leaves the surface.
    seam: bool,
}

impl FaceCover {
    pub(crate) fn new(s: &Surface, b: [f64; 4], t: [f64; 4]) -> FaceCover {
        // By their boxes along x, for the first pairing.
        let pieces = Patch::cover(s, b).map(|mut v| {
            v.sort_by(|p, q| p.lo[0].total_cmp(&q.lo[0]));
            v.into_iter().map(std::rc::Rc::new).collect()
        });
        let dom = s.domain();
        let seam = (0..2).any(|k| {
            let (d, period) = if k == 0 { (dom.0, s.uperiod()) } else { (dom.1, s.vperiod()) };
            if period.is_some() || !(d[0].is_finite() && d[1].is_finite()) || b[k] > d[0] || b[k + 2] < d[1] {
                return false;
            }
            let at = |x: f64, y: f64| if k == 0 { s.at(x, y) } else { s.at(y, x) };
            let (o0, o1) = (b[1 - k], b[3 - k]);
            [0.1, 0.5, 0.9].iter().all(|f| {
                let o = o0 + (o1 - o0) * f;
                let (p, q) = (at(d[0], o), at(d[1], o));
                dist(p, q) < 1e-6 * dist(p, at(0.5 * (d[0] + d[1]), o)).max(1e-3)
            })
        });
        FaceCover { b, t, pieces, seam }
    }

    /// Whether the surface could be enclosed.
    pub(crate) fn settled(&self) -> bool {
        self.pieces.is_some()
    }
}

/// Bound q < 1 with |I - J| <= q (row sums) for every matrix whose rows are derivatives of
/// (s, t) -> Y (F1, F2) somewhere in the piece, where F1 and F2 are the surface's coordinates across
/// the line (p, d) along e1 and e2 and s, t run over 0..1 on the piece: the line then meets the
/// piece at most once. None: no such bound here.
fn once_across(s: &Surface, x: &Patch, p: P3, e1: P3, e2: P3) -> Option<()> {
    let inverse = |a: P2, b: P2| -> Option<[P2; 2]> {
        // Columns a (d/ds) and b (d/dt).
        let det = a[0] * b[1] - a[1] * b[0];
        let size = (a[0].hypot(a[1])) * (b[0].hypot(b[1]));
        (det.abs() > 1e-9 * size && size > 0.0).then(|| [[b[1] / det, -b[0] / det], [-a[1] / det, a[0] / det]])
    };
    let ap = |y: &[P2; 2], v: P2| -> P2 { [y[0][0] * v[0] + y[0][1] * v[1], y[1][0] * v[0] + y[1][1] * v[1]] };
    let clear = |h: [f64; 4]| (h[0] + h[1] < 0.999 && h[2] + h[3] < 0.999).then_some(());
    if x.pw.is_empty() {
        let h = second_bounds(s, x.b)?;
        let (du, dv) = (x.b[2] - x.b[0], x.b[3] - x.b[1]);
        let m = x.mid();
        let (_, su, sv) = s.d1(m[0], m[1]);
        let (a, b) = ([dot(su, e1) * du, dot(su, e2) * du], [dot(sv, e1) * dv, dot(sv, e2) * dv]);
        let y = inverse(a, b)?;
        let (ma, mb) = (du * 0.5 * (h[0] * du + h[1] * dv), dv * 0.5 * (h[1] * du + h[2] * dv));
        let (r0, r1) = (y[0][0].hypot(y[0][1]), y[1][0].hypot(y[1][1]));
        return clear([r0 * ma, r0 * mb, r1 * ma, r1 * mb]);
    }
    // The homogeneous form w (S - p) has the same zeros across the line and is a polynomial: its
    // derivatives lie in the hulls of the differences of its coefficients.
    let (nu, nv) = (x.deg.0 + 1, x.deg.1 + 1);
    let g: Vec<P2> = x.pw.iter().map(|h| { let q = [h[0] - h[3] * p[0], h[1] - h[3] * p[1], h[2] - h[3] * p[2]]; [dot(q, e1), dot(q, e2)] }).collect();
    let (ds, dt) = (x.deg.0 as f64, x.deg.1 as f64);
    let da: Vec<P2> = (0..(nu - 1) * nv).map(|i| [ds * (g[i + nv][0] - g[i][0]), ds * (g[i + nv][1] - g[i][1])]).collect();
    let db: Vec<P2> = (0..nu * nv).filter(|i| i % nv + 1 < nv).map(|i| [dt * (g[i + 1][0] - g[i][0]), dt * (g[i + 1][1] - g[i][1])]).collect();
    let mean = |v: &[P2]| { let n = v.len() as f64; v.iter().fold([0.0; 2], |m, q| [m[0] + q[0] / n, m[1] + q[1] / n]) };
    let y = inverse(mean(&da), mean(&db))?;
    let mut h = [0.0f64; 4];
    for v in &da {
        let q = ap(&y, *v);
        h[0] = h[0].max((q[0] - 1.0).abs());
        h[2] = h[2].max(q[1].abs());
    }
    for v in &db {
        let q = ap(&y, *v);
        h[1] = h[1].max(q[0].abs());
        h[3] = h[3].max((q[1] - 1.0).abs());
    }
    clear(h)
}

/// Where the line p + t d (d of length 1), t0 <= t <= t1, meets the covered part of the surface:
/// all points, by enclosure. Pieces the line surely misses are dropped, others are split until the
/// line meets them at most once; there Newton finds the point. None: a touch, or a place too small
/// to settle.
pub(crate) fn line_hits(s: &Surface, cover: &FaceCover, p: P3, d: P3, t0: f64, t1: f64, scale: f64) -> Option<Vec<(f64, P2)>> {
    let tol = 1e-9 * scale;
    let last = 1e-7 * scale;
    let mut stack: Vec<std::rc::Rc<Patch>> = Vec::new();
    let away = |x: &Patch| -> bool {
        // Against the line's box first.
        let (mut a, mut b) = (t0 - tol, t1 + tol);
        for k in 0..3 {
            if d[k].abs() < 1e-12 {
                if p[k] < x.lo[k] - tol || p[k] > x.hi[k] + tol {
                    return true;
                }
                continue;
            }
            let (u, v) = ((x.lo[k] - tol - p[k]) / d[k], (x.hi[k] + tol - p[k]) / d[k]);
            a = a.max(u.min(v));
            b = b.min(u.max(v));
        }
        if a > b {
            return true;
        }
        // Then across it, in and out of the plane through the piece's normal.
        let c = cross(d, x.axes[0]);
        let c = if len(c) > 1e-6 { unit(c) } else { unit(cross(d, if d[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] })) };
        [c, cross(d, c)].iter().any(|&e| {
            let (lo, hi) = x.pts.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |m, q| {
                let v = dot(sub(*q, p), e);
                (m.0.min(v), m.1.max(v))
            });
            lo > x.e + tol || hi < -x.e - tol
        })
    };
    for x in cover.pieces.as_ref()? {
        if !away(x) {
            stack.push(x.clone());
        }
    }
    let mut out: Vec<(f64, P2)> = Vec::new();
    let mut work = 0usize;
    while let Some(x) = stack.pop() {
        work += 1;
        if work > 4000 {
            return None;
        }
        let n = x.axes[0];
        let e1 = cross(d, if dot(n, d).abs() < 0.9 && len(n) > 0.5 { n } else if d[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] });
        let e1 = unit(e1);
        let e2 = cross(d, e1);
        if once_across(s, &x, p, e1, e2).is_some() {
            let mut q = x.mid();
            let (wu, wv) = (x.b[2] - x.b[0], x.b[3] - x.b[1]);
            let mut found = false;
            for _ in 0..30 {
                let (r, su, sv) = s.d1(q[0], q[1]);
                let r = sub(r, p);
                let f = [dot(r, e1), dot(r, e2)];
                let (a, b) = ([dot(su, e1), dot(su, e2)], [dot(sv, e1), dot(sv, e2)]);
                let det = a[0] * b[1] - a[1] * b[0];
                if !(det.abs() > 0.0) {
                    break;
                }
                let h = [(b[1] * f[0] - b[0] * f[1]) / det, (a[0] * f[1] - a[1] * f[0]) / det];
                q = [q[0] - h[0], q[1] - h[1]];
                if f[0].hypot(f[1]) <= 1e-3 * tol && (h[0] / wu).abs().max((h[1] / wv).abs()) < 1e-6 {
                    found = true;
                    break;
                }
                // Outside by more than the piece: not this piece's root.
                if q[0] < x.b[0] - wu || q[0] > x.b[2] + wu || q[1] < x.b[1] - wv || q[1] > x.b[3] + wv {
                    break;
                }
            }
            if found {
                let pad = 1e-6;
                if q[0] >= x.b[0] - pad * wu && q[0] <= x.b[2] + pad * wu && q[1] >= x.b[1] - pad * wv && q[1] <= x.b[3] + pad * wv {
                    let t = dot(sub(s.at(q[0], q[1]), p), d);
                    if t >= t0 && t <= t1 {
                        out.push((t, q));
                    }
                    continue;
                }
            }
        }
        if x.size() <= last {
            return None;
        }
        for k in x.kids(s)? {
            if !away(k) {
                stack.push(k.clone());
            }
        }
    }
    // One point found from two pieces that share it; two points this close are a touch.
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut v: Vec<(f64, P2)> = Vec::new();
    for x in out {
        match v.last() {
            Some(y) if x.0 - y.0 <= 10.0 * tol => {}
            Some(y) if x.0 - y.0 <= 1e-6 * scale => return None,
            _ => v.push(x),
        }
    }
    Some(v)
}

/// A piece of a curve over [a, b]: within the convex hull of `pts` grown by `e`, its derivative
/// within `d1r` of `d1`.
struct Span {
    a: f64,
    b: f64,
    pts: Vec<P3>,
    e: f64,
    lo: P3,
    hi: P3,
    d1: P3,
    d1r: f64,
}

impl Span {
    fn new(c: &Curve, a: f64, b: f64) -> Option<Span> {
        let w = b - a;
        let (_, d2) = curve_bounds(c, a, b)?;
        // Within a spline's span its poles, else the chord and how far the curve strays from it.
        let (pts, e) = match c {
            Curve::Nurbs(n) => {
                let pw = bezier_piece(&n.kn, a, b, &|i| n.pw[i]);
                (pw.iter().map(|h| [h[0] / h[3], h[1] / h[3], h[2] / h[3]]).collect::<Vec<P3>>(), 0.0)
            }
            _ => (vec![c.at(a), c.at(b)], 0.125 * d2 * w * w),
        };
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for q in &pts {
            for k in 0..3 {
                lo[k] = lo[k].min(q[k] - e);
                hi[k] = hi[k].max(q[k] + e);
            }
        }
        Some(Span { a, b, pts, e, lo, hi, d1: c.d1(0.5 * (a + b)).1, d1r: 0.5 * d2 * w })
    }

    fn size(&self) -> f64 {
        self.pts.windows(2).map(|w| dist(w[0], w[1])).sum::<f64>() + 2.0 * self.e
    }

    fn halves(&self, c: &Curve) -> Option<[Span; 2]> {
        let m = 0.5 * (self.a + self.b);
        if !(m > self.a && m < self.b) {
            return None;
        }
        Some([Span::new(c, self.a, m)?, Span::new(c, m, self.b)?])
    }

    /// Whether some axis parts this piece and the patch by more than tol.
    fn apart(&self, x: &Patch, tol: f64) -> bool {
        if (0..3).any(|k| self.lo[k] > x.hi[k] + tol || x.lo[k] > self.hi[k] + tol) {
            return true;
        }
        let m = self.e + x.e + tol;
        let along = |a: P3| -> bool {
            if !(len(a) > 1e-6) {
                return false;
            }
            let a = unit(a);
            let r = |v: &[P3]| v.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |x, q| {
                let d = dot(*q, a);
                (x.0.min(d), x.1.max(d))
            });
            let (p, q) = (r(&self.pts), r(&x.pts));
            p.0 > q.1 + m || q.0 > p.1 + m
        };
        let d = sub(self.pts[self.pts.len() - 1], self.pts[0]);
        let d = if len(d) > 0.0 { unit(d) } else { d };
        let c = cross(d, x.axes[0]);
        x.axes.iter().any(|&a| along(a)) || along(c) || along(cross(d, c))
    }
}

/// As `once_across`, for a piece of a curve: the inverse Y of the mean derivative of
/// S(s, t) - c(r) (each parameter over 0..1) with |I - Y J| < 1 in row sums for every J there, so
/// the two meet at most once.
fn once_through(s: &Surface, x: &Patch, k: &Span) -> Option<()> {
    let inv = |a: P3, b: P3, c: P3| -> Option<[P3; 3]> {
        let bc = cross(b, c);
        let det = dot(a, bc);
        (det.abs() > 1e-9 * len(a) * len(b) * len(c)).then(|| [mul(bc, 1.0 / det), mul(cross(c, a), 1.0 / det), mul(cross(a, b), 1.0 / det)])
    };
    let w = k.b - k.a;
    // Per column: the points whose hull, grown by the radius, holds that derivative.
    let (ca, cb, cc): ((Vec<P3>, f64), (Vec<P3>, f64), (P3, f64));
    if x.pw.is_empty() {
        let h = second_bounds(s, x.b)?;
        let (du, dv) = (x.b[2] - x.b[0], x.b[3] - x.b[1]);
        let m = x.mid();
        let (_, su, sv) = s.d1(m[0], m[1]);
        ca = (vec![mul(su, du)], du * 0.5 * (h[0] * du + h[1] * dv));
        cb = (vec![mul(sv, dv)], dv * 0.5 * (h[1] * du + h[2] * dv));
        cc = (mul(k.d1, w), k.d1r * w);
    } else {
        // The homogeneous form W (S - c) has the same zeros; about a point o of the curve its
        // derivatives are those of the poles' polynomial, less W_s (c - o).
        let o = mul(add(k.pts[0], k.pts[k.pts.len() - 1]), 0.5);
        let r = k.pts.iter().fold(0.0f64, |r, q| r.max(dist(*q, o))) + k.e;
        let (nu, nv) = (x.deg.0 + 1, x.deg.1 + 1);
        let g: Vec<P3> = x.pw.iter().map(|h| [h[0] - h[3] * o[0], h[1] - h[3] * o[1], h[2] - h[3] * o[2]]).collect();
        let diff = |step: usize, deg: usize, ids: &mut dyn Iterator<Item = usize>| -> (Vec<P3>, f64) {
            let d = deg as f64;
            let mut dw = 0.0f64;
            let v = ids.map(|i| {
                dw = dw.max(d * (x.pw[i + step][3] - x.pw[i][3]).abs());
                mul(sub(g[i + step], g[i]), d)
            }).collect();
            (v, dw * r)
        };
        ca = diff(nv, x.deg.0, &mut (0..(nu - 1) * nv));
        cb = diff(1, x.deg.1, &mut (0..nu * nv).filter(|i| i % nv + 1 < nv));
        let (w0, w1) = x.pw.iter().fold((f64::INFINITY, 0.0f64), |m, h| (m.0.min(h[3]), m.1.max(h[3])));
        let wm = 0.5 * (w0 + w1);
        cc = (mul(k.d1, w * wm), w * (k.d1r * w1 + len(k.d1) * 0.5 * (w1 - w0)));
    }
    let mean = |v: &[P3]| mul(v.iter().fold([0.0; 3], |m, q| add(m, *q)), 1.0 / v.len() as f64);
    let y = inv(mean(&ca.0), mean(&cb.0), cc.0)?;
    let mut row = [0.0f64; 3];
    for (j, (v, r)) in [(&ca.0[..], ca.1), (&cb.0[..], cb.1), (std::slice::from_ref(&cc.0), cc.1)].into_iter().enumerate() {
        for i in 0..3 {
            let one = if i == j { 1.0 } else { 0.0 };
            row[i] += v.iter().fold(0.0f64, |m, q| m.max((dot(y[i], *q) - one).abs())) + len(y[i]) * r;
        }
    }
    row.iter().all(|x| *x < 0.999).then_some(())
}

/// Whether the curve c over [t0, t1] keeps more than tol away from the covered part of the surface, told
/// by their enclosures alone. False: it comes near, or that takes too long to tell.
pub(crate) fn clear_of(c: &Curve, t0: f64, t1: f64, s: &Surface, cover: &FaceCover, tol: f64) -> bool {
    let Some(pieces) = &cover.pieces else { return false };
    let start: Vec<f64> = match c {
        Curve::Nurbs(n) => {
            let (lo, hi) = n.kn.domain();
            if t0 < lo || t1 > hi {
                return false;
            }
            Patch::cuts(&n.kn, t0, t1)
        }
        Curve::Line { .. } => vec![t0, t1],
        _ => (0..=8).map(|k| t0 + (t1 - t0) * k as f64 / 8.0).collect(),
    };
    let mut stack = Vec::new();
    for w in start.windows(2) {
        let Some(k) = Span::new(c, w[0], w[1]).map(std::rc::Rc::new) else { return false };
        stack.extend(pieces.iter().take_while(|x| x.lo[0] <= k.hi[0] + tol).filter(|x| !k.apart(x, tol)).map(|x| (k.clone(), x.clone())));
    }
    let mut left = 400usize;
    while let Some((k, x)) = stack.pop() {
        let (sk, sx) = (k.size(), x.size());
        if left == 0 || sk.max(sx) <= 4.0 * tol {
            return false;
        }
        left -= 1;
        if sk >= sx {
            let Some(h) = k.halves(c) else { return false };
            stack.extend(h.into_iter().filter(|h| !h.apart(&x, tol)).map(|h| (std::rc::Rc::new(h), x.clone())));
        } else {
            let Some(h) = x.kids(s) else { return false };
            stack.extend(h.iter().filter(|h| !k.apart(h, tol)).map(|h| (k.clone(), h.clone())));
        }
    }
    true
}

/// Where the curve c over [t0, t1] meets the covered part of the surface: all points, by
/// enclosure as in `line_hits`, sorted by the curve's parameter. None: a touch, or a place too
/// small to settle.
pub(crate) fn curve_hits(c: &Curve, t0: f64, t1: f64, s: &Surface, cover: &FaceCover, scale: f64) -> Option<Vec<(f64, P2)>> {
    let tol = 1e-9 * scale;
    let last = 1e-7 * scale;
    let start: Vec<f64> = match c {
        Curve::Nurbs(n) => {
            let (lo, hi) = n.kn.domain();
            if t0 < lo - 1e-9 * (hi - lo) || t1 > hi + 1e-9 * (hi - lo) {
                return None;
            }
            Patch::cuts(&n.kn, t0, t1)
        }
        Curve::Line { .. } => vec![t0, t1],
        _ => (0..=8).map(|k| if k == 8 { t1 } else { t0 + (t1 - t0) * k as f64 / 8.0 }).collect(),
    };
    let pieces = cover.pieces.as_ref()?;
    let mut stack: Vec<(std::rc::Rc<Span>, std::rc::Rc<Patch>)> = Vec::new();
    for w in start.windows(2) {
        let k = std::rc::Rc::new(Span::new(c, w[0], w[1])?);
        for x in pieces {
            if x.lo[0] > k.hi[0] + tol {
                break;
            }
            if !k.apart(x, tol) {
                stack.push((k.clone(), x.clone()));
            }
        }
    }
    let mut out: Vec<(f64, P2)> = Vec::new();
    let mut work = 0usize;
    while let Some((k, x)) = stack.pop() {
        work += 1;
        if work > 20_000 {
            return None;
        }
        if once_through(s, &x, &k).is_some() {
            let mut q = x.mid();
            let mut t = 0.5 * (k.a + k.b);
            let (wu, wv, wt) = (x.b[2] - x.b[0], x.b[3] - x.b[1], k.b - k.a);
            let mut found = false;
            for _ in 0..30 {
                let (r, su, sv) = s.d1(q[0], q[1]);
                let (p, d) = c.d1(t);
                let f = sub(r, p);
                // su a + sv b - d h = f.
                let n = cross(su, sv);
                let det = dot(n, d);
                if !(det.abs() > 0.0) {
                    break;
                }
                let h = -dot(n, f) / det;
                let f1 = add(f, mul(d, h));
                let nn = dot(n, n);
                let (a, b) = (dot(cross(f1, sv), n) / nn, dot(cross(su, f1), n) / nn);
                q = [q[0] - a, q[1] - b];
                t -= h;
                if len(f) <= 1e-3 * tol && (a / wu).abs().max((b / wv).abs()).max((h / wt).abs()) < 1e-6 {
                    found = true;
                    break;
                }
                // Outside by more than the piece: not this pair's point.
                if q[0] < x.b[0] - wu || q[0] > x.b[2] + wu || q[1] < x.b[1] - wv || q[1] > x.b[3] + wv || t < k.a - wt || t > k.b + wt {
                    break;
                }
            }
            if found {
                let pad = 1e-6;
                if q[0] >= x.b[0] - pad * wu && q[0] <= x.b[2] + pad * wu && q[1] >= x.b[1] - pad * wv && q[1] <= x.b[3] + pad * wv && t >= k.a - pad * wt && t <= k.b + pad * wt {
                    if t >= t0 && t <= t1 {
                        out.push((t, q));
                    }
                    continue;
                }
            }
        }
        let (sk, sx) = (k.size(), x.size());
        if sk <= last && sx <= last {
            return None;
        }
        if sk >= sx {
            for h in k.halves(c)? {
                if !h.apart(&x, tol) {
                    stack.push((std::rc::Rc::new(h), x.clone()));
                }
            }
        } else {
            for h in x.kids(s)? {
                if !k.apart(h, tol) {
                    stack.push((k.clone(), h.clone()));
                }
            }
        }
    }
    // One point found from pieces that share it; two points this close are a touch.
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut v: Vec<(f64, P2)> = Vec::new();
    for x in out {
        match v.last() {
            Some(y) => {
                let d = dist(c.at(x.0), c.at(y.0)).max((x.0 - y.0) * len(c.d1(x.0).1));
                if d <= 10.0 * tol {
                    continue;
                }
                if d <= 1e-6 * scale {
                    return None;
                }
                v.push(x);
            }
            None => v.push(x),
        }
    }
    Some(v)
}

/// Whether the covered part of the surface comes within `band` (and little more) of p.
pub(crate) fn comes_near(s: &Surface, cover: &FaceCover, p: P3, band: f64) -> Option<bool> {
    let mut stack: Vec<std::rc::Rc<Patch>> = cover.pieces.as_ref()?.iter().filter(|x| !x.off(p, band)).cloned().collect();
    let mut work = 0;
    while let Some(x) = stack.pop() {
        work += 1;
        if work > 4000 || x.size() <= band {
            return Some(true);
        }
        stack.extend(x.kids(s)?.iter().filter(|h| !h.off(p, band)).cloned());
    }
    Some(false)
}

/// The point of the covered part of the surface nearest p, if one lies within `band`: its
/// parameters and distance. By enclosure, so no turn of a thread is taken for another. None also
/// where the search grows too large.
pub(crate) fn foot_within(s: &Surface, cover: &FaceCover, p: P3, band: f64) -> Option<(P2, f64)> {
    let mut stack: Vec<std::rc::Rc<Patch>> = cover.pieces.as_ref()?.iter().filter(|x| !x.off(p, band)).cloned().collect();
    let mut best: Option<(P2, f64)> = None;
    let mut work = 0;
    while let Some(x) = stack.pop() {
        work += 1;
        if work > 2000 {
            return None;
        }
        // Flat enough for one foot: the search from its middle finds it.
        let size = x.size();
        let thick = {
            let r = x.pts.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |m, q| { let d = dot(*q, x.axes[0]); (m.0.min(d), m.1.max(d)) });
            r.1 - r.0 + 2.0 * x.e
        };
        if thick <= 0.1 * size || size <= band {
            let uv = s.invert(p, Some(x.mid()));
            if inside(x.b, uv, [1e-6 * (x.b[2] - x.b[0]), 1e-6 * (x.b[3] - x.b[1])]) {
                let d = dist(s.at(uv[0], uv[1]), p);
                if d <= band && best.is_none_or(|b| d < b.1) {
                    best = Some((uv, d));
                }
                continue;
            }
            // Its foot lies in a neighbour, or the search went astray: a smaller piece tells.
            if size <= 0.25 * band {
                continue;
            }
        }
        stack.extend(x.kids(s)?.iter().filter(|h| !h.off(p, band)).cloned());
    }
    best
}

/// `free_ssi` with the tighter pieces: every pair of small pieces ends apart, in a point the two
/// surfaces share, or next to a curve traced from such a point; one that ends in none of these
/// refuses. None: refused; Some(None): a surface without such pieces.
#[allow(clippy::too_many_arguments)]
fn hull_ssi(sa: &Surface, sb: &Surface, ca: &FaceCover, cb: &FaceCover, cap: usize, nodes: &mut Nodes, scale: f64) -> Option<Option<Vec<Comp>>> {
    let (Some(pa), Some(pb)) = (&ca.pieces, &cb.pieces) else { return Some(None) };
    let (ba, bb, ta, tb) = (ca.b, cb.b, ca.t, cb.t);
    let hmax = 1e-2 * scale;
    let leaf = 1e-2 * scale;
    let tol = 1e-9 * scale;
    let dbgv = crate::budget::debug_on();
    let mut stack: Vec<(std::rc::Rc<Patch>, std::rc::Rc<Patch>)> = Vec::new();
    for x in pa {
        for y in pb {
            if y.lo[0] > x.hi[0] + tol {
                break;
            }
            if !x.apart(y, tol) {
                stack.push((x.clone(), y.clone()));
            }
        }
    }
    let mut work = 0usize;
    let mut comps: Vec<Comp> = Vec::new();
    for i in 0..nodes.known.len() {
        for k in 0..nodes.known[i].rays.len() {
            if std::mem::replace(&mut nodes.known[i].rays[k].1, true) {
                continue;
            }
            let Some(mut pts) = nodes::leave(sa, sb, &nodes.known[i], k, scale) else { return dbg("a branch lost after a point of contact") };
            let x = pts.pop().unwrap();
            let sign = xtangent(sa, sb, x.1, x.2).map_or(0.0, |t| dot(t, nodes.known[i].rays[k].0).signum());
            match trace_to(sa, sb, ta, tb, x, sign, hmax, None, nodes, scale) {
                Ok((on, _)) => pts.extend(on),
                Err(why) => return dbg(why),
            }
            comps.push(Comp { pts, closed: false });
        }
    }
    // Pairs are split down to the leaf size first; a leaf gives a seed, lies next to a curve
    // already traced, or is split on, down to where the surfaces count as touching.
    let last = 1e-6 * scale;
    while let Some((x, y)) = stack.pop() {
        work += 1;
        if work > cap {
            if dbgv {
                eprintln!("too large: {} x {} pieces, {} branches, at sizes {:e} {:e} {:?} boxes {ba:?} {bb:?} other {:?}", pa.len(), pb.len(), comps.len(), x.size(), y.size(), sa.at(x.mid()[0], x.mid()[1]), if elementary(sa) { sa } else { sb });
            }
            return dbg("a freeform pair too large to enclose");
        }
        let (rx, ry) = (x.size(), y.size());
        if rx <= leaf && ry <= leaf {
            let c = mul(add(sa.at(x.mid()[0], x.mid()[1]), sb.at(y.mid()[0], y.mid()[1])), 0.5);
            // The part of a traced curve the grown pieces hold: where they cross at an angle all
            // over they share no second curve. (A curve merely passing by says nothing: the pair
            // may hold another one.)
            let through = !crate::budget::env_on!("BZK_NO_CURVE_THROUGH");
            let g = if through { 0.5 } else { 0.0 };
            let grown = |b: [f64; 4], t: [f64; 4]| {
                let w = [g * (b[2] - b[0]), g * (b[3] - b[1])];
                [(b[0] - w[0]).max(t[0].min(b[0])), (b[1] - w[1]).max(t[1].min(b[1])), (b[2] + w[0]).min(t[2].max(b[2])), (b[3] + w[1]).min(t[3].max(b[3]))]
            };
            let (gx, gy) = (grown(x.b, ta), grown(y.b, tb));
            let cross_all = {
                let normals = |sf: &Surface, b: [f64; 4], m: P2| -> (P3, f64) {
                    let n = unit(sf.normal(m[0], m[1]));
                    let w = [[b[0], b[1]], [b[0], b[3]], [b[2], b[1]], [b[2], b[3]]].iter().fold(0.0f64, |w, q| w.max(len(cross(n, unit(sf.normal(q[0], q[1]))))));
                    (n, w)
                };
                let ((na, wa), (nb, wb)) = (normals(sa, gx, x.mid()), normals(sb, gy, y.mid()));
                len(cross(na, nb)) > 1.5 * (wa + wb)
            };
            let near = |comps: &[Comp]| {
                cross_all && comps.iter().any(|k| if through { k.off(c) < 1.5 * (rx + ry) + 0.01 * hmax && k.through(sa, sb, gx, gy) } else { k.off(c) < 0.75 * (rx + ry) + 0.01 * hmax })
            };
            if near(&comps) {
                continue;
            }
            let (qa, qb) = (x.mid(), y.mid());
            if nodes.known.iter().any(|n| [sa.at(qa[0], qa[1]), sb.at(qb[0], qb[1])].iter().all(|q| dist(*q, n.p) + rx.max(ry) < 0.9 * nodes::REACH * scale)) {
                continue;
            }
            let pad = |b: [f64; 4]| [0.5 * (b[2] - b[0]), 0.5 * (b[3] - b[1])];
            if let Some((ua, ub, p)) = seed(sa, sb, qa, qb, scale) {
                let here = inside(x.b, ua, pad(x.b)) && inside(y.b, ub, pad(y.b));
                // On a curve already traced (its polyline cuts corners: the curve itself tells).
                let known = here && comps.iter().any(|k| k.off(p) < 0.05 * hmax && (!through || k.holds(sa, sb, p, scale)));
                if through && known && cross_all {
                    continue;
                }
                // Beside a point the surfaces only touch in there is no curve, whatever their rounding says.
                let touch = nodes.known.iter().any(|n| n.rays.is_empty() && dist(n.p, p) < 0.5 * nodes::REACH * scale);
                if here && inside(ba, ua, [0.0; 2]) && inside(bb, ub, [0.0; 2]) && !known && !touch {
                    let s = (p, ua, ub);
                    let (fw, closed) = match trace_to(sa, sb, ta, tb, s, 1.0, hmax, Some(p), nodes, scale) {
                        Ok(r) => r,
                        Err(why) => return dbg(why),
                    };
                    let pts = if closed {
                        fw
                    } else {
                        let (bw, _) = match trace_to(sa, sb, ta, tb, s, -1.0, hmax, None, nodes, scale) {
                            Ok(r) => r,
                            Err(why) => return dbg(why),
                        };
                        let mut v: Vec<(P3, P2, P2)> = bw.into_iter().rev().collect();
                        v.pop();
                        v.extend(fw);
                        v
                    };
                    comps.push(Comp { pts, closed });
                    if comps.len() > 64 {
                        return dbg("too many freeform branches");
                    }
                    if near(&comps) {
                        continue;
                    }
                }
            }
            // Crossing at an angle, but where they do is beyond the end of a face: they meet in no more than a point of it.
            if rx <= last && ry <= last && cross_all && !crate::budget::env_on!("BZK_NO_END_TOUCH") && seed(sa, sb, qa, qb, scale).is_some_and(|(ua, ub, _)| !inside(ba, ua, [0.0; 2]) || !inside(bb, ub, [0.0; 2])) {
                continue;
            }
            if rx <= last && ry <= last {
                nodes.stuck = Some((qa, qb));
                if dbgv {
                    eprintln!("free touch: {c:?} params {:?} {:?} normals {:?} {:?}", qa, qb, unit(sa.normal(qa[0], qa[1])), unit(sb.normal(qb[0], qb[1])));
                }
                return dbg("freeform surfaces touch where no curve is found");
            }
        }
        if rx >= ry {
            for k in x.kids(sa)? {
                if !k.apart(&y, tol) {
                    stack.push((k.clone(), y.clone()));
                }
            }
        } else {
            for k in y.kids(sb)? {
                if !k.apart(&x, tol) {
                    stack.push((x.clone(), k.clone()));
                }
            }
        }
    }
    if dbgv && !comps.is_empty() {
        eprintln!("hull ssi: work {work}, comps {:?}", comps.iter().map(|c| (c.closed, c.pts.len())).collect::<Vec<_>>());
    }
    Some(Some(comps))
}

impl Comp {
    /// Whether a piece of the branch runs inside both parameter boxes at once, whole turns of
    /// the surfaces apart included (a round about a closed surface runs on past its period).
    fn through(&self, sa: &Surface, sb: &Surface, a: [f64; 4], b: [f64; 4]) -> bool {
        let turns = |s: &Surface, b: [f64; 4]| -> Vec<[f64; 4]> {
            let ks = |p: Option<f64>| p.map_or(vec![0.0], |w| vec![0.0, w, -w]);
            ks(s.uperiod()).iter().flat_map(|&u| ks(s.vperiod()).into_iter().map(move |v| [b[0] + u, b[1] + v, b[2] + u, b[3] + v])).collect()
        };
        let bs = turns(sb, b);
        turns(sa, a).iter().any(|&a| bs.iter().any(|&b| self.runs_in(a, b)))
    }

    fn runs_in(&self, a: [f64; 4], b: [f64; 4]) -> bool {
        let clip = |p: P2, q: P2, b: [f64; 4], r: &mut (f64, f64)| {
            for d in 0..2 {
                let (x, w) = (p[d], q[d] - p[d]);
                if w == 0.0 {
                    if x < b[d] || x > b[d + 2] {
                        *r = (1.0, 0.0);
                    }
                } else {
                    let (s, t) = ((b[d] - x) / w, (b[d + 2] - x) / w);
                    *r = (r.0.max(s.min(t)), r.1.min(s.max(t)));
                }
            }
        };
        let hit = |x: &(P3, P2, P2), y: &(P3, P2, P2)| {
            let mut r = (0.0, 1.0);
            clip(x.1, y.1, a, &mut r);
            clip(x.2, y.2, b, &mut r);
            r.0 <= r.1
        };
        // (The closing step of a round about a period jumps in the parameters: left out, the
        // points found there tell.)
        self.pts.windows(2).any(|w| hit(&w[0], &w[1])) || self.closed && self.pts.len() > 1 && {
            let (x, y) = (self.pts.last().unwrap(), &self.pts[0]);
            let far = |p: P2, q: P2| (p[0] - q[0]).abs().max((p[1] - q[1]).abs());
            !(far(x.1, y.1) > 3.0 || far(x.2, y.2) > 3.0) && hit(x, y)
        }
    }

    /// Whether p, a common point of the surfaces near the branch, lies on it: the curve is
    /// followed from the samples next to p into the plane through p across them.
    fn holds(&self, sa: &Surface, sb: &Surface, p: P3, scale: f64) -> bool {
        let n = self.pts.len();
        let segs = if self.closed { n } else { n - 1 };
        let mut best = (f64::INFINITY, 0, 0.0);
        for i in 0..segs {
            let (a, b) = (self.pts[i].0, self.pts[(i + 1) % n].0);
            let ab = sub(b, a);
            let l2 = dot(ab, ab);
            let t = if l2 > 0.0 { (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
            let d = dist(p, add(a, mul(ab, t)));
            if d < best.0 {
                best = (d, i, t);
            }
        }
        if n < 2 {
            return best.0 < 1e-6 * scale;
        }
        let (x, y) = (&self.pts[best.1], &self.pts[(best.1 + 1) % n]);
        let mix = |s: &Surface, a: P2, b: P2| {
            let step = |a: f64, b: f64, w: Option<f64>| w.map_or(b - a, |w| (b - a) - w * ((b - a) / w).round());
            [a[0] + step(a[0], b[0], s.uperiod()) * best.2, a[1] + step(a[1], b[1], s.vperiod()) * best.2]
        };
        let ch = sub(y.0, x.0);
        len(ch) > 0.0 && surf_surf(sa, sb, mix(sa, x.1, y.1), mix(sb, x.2, y.2), p, unit(ch), scale).is_some_and(|q| dist(q.2, p) < 1e-6 * scale)
    }

    /// Distance of p from the branch's polyline, the closing segment of a round included.
    fn off(&self, p: P3) -> f64 {
        let d = poly_dist(&self.pts, p);
        match (self.closed, self.pts.first(), self.pts.last()) {
            (true, Some(a), Some(b)) if !crate::budget::env_on!("BZK_NO_ROUND_OFF") => d.min(poly_dist(&[*b, *a], p)),
            _ => d,
        }
    }
}

/// Two branches that come close: refused. Beyond the faces' boxes (a branch runs on to just
/// outside them) it does not matter.
fn branches_clear(sa: &Surface, sb: &Surface, ba: [f64; 4], bb: [f64; 4], comps: &[Comp], nodes: &[nodes::Node], scale: f64) -> Option<()> {
    let gap = 1e-3 * scale;
    for i in 0..comps.len() {
        for j in i + 1..comps.len() {
            for x in &comps[i].pts {
                let pad = |b: [f64; 4]| [0.05 * (b[2] - b[0]), 0.05 * (b[3] - b[1])];
                if !crate::budget::env_on!("BZK_NO_CLEAR_INSIDE") && !(inside(ba, x.1, pad(ba)) && inside(bb, x.2, pad(bb))) {
                    continue;
                }
                if nodes.iter().any(|n| dist(n.p, x.0) < 2e-2 * scale) {
                    continue;
                }
                if comps[j].off(x.0) < gap {
                    if crate::budget::debug_on() {
                        let m = comps[i].pts.iter().map(|x| (comps[j].off(x.0), x.0)).fold((f64::INFINITY, [0.0; 3]), |a, b| if b.0 < a.0 { b } else { a });
                        eprintln!("branches {i} ({} points) and {j} ({} points) {:e} apart at {:?}, size {scale}", comps[i].pts.len(), comps[j].pts.len(), m.0, m.1);
                        for c in [&comps[i], &comps[j]] {
                            eprintln!("  closed {} : {:?}", c.closed, c.pts.iter().map(|x| (x.0.map(|v| (v * 1e4).round() / 1e4), x.1, x.2, dot(unit(sa.normal(x.1[0], x.1[1])), unit(sb.normal(x.2[0], x.2[1]))))).collect::<Vec<_>>());
                        }
                    }
                    return dbg("two freeform branches nearly meet");
                }
            }
        }
    }
    Some(())
}

fn inside(b: [f64; 4], q: P2, pad: [f64; 2]) -> bool {
    q[0] >= b[0] - pad[0] && q[0] <= b[2] + pad[0] && q[1] >= b[1] - pad[1] && q[1] <= b[3] + pad[1]
}

/// A common point of sa and sb from the parameters qa, qb: Newton on the plane through their
/// midpoint across the curve's tangent there (the normals' cross product).
fn seed(sa: &Surface, sb: &Surface, qa: P2, qb: P2, scale: f64) -> Option<(P2, P2, P3)> {
    let (pa, pb) = (sa.at(qa[0], qa[1]), sb.at(qb[0], qb[1]));
    let (na, nb) = (sa.normal(qa[0], qa[1]), sb.normal(qb[0], qb[1]));
    let t = cross(na, nb);
    if len(t) < 1e-9 * len(na) * len(nb) {
        return None;
    }
    surf_surf(sa, sb, qa, qb, mul(add(pa, pb), 0.5), unit(t), scale)
}

/// A closed curve turns by at least two pi in all, and a step by at most 0.2: no round has fewer
/// steps than 31 (some spare: the last step may skip the start).
const ROUND: usize = 28;

/// The traced curve from x (p, ua, ub) one way (sign of the tangent): points until one leaves
/// its box (that point included) or the curve returns to `close` (closed: true).
#[allow(clippy::too_many_arguments)]
fn trace(sa: &Surface, sb: &Surface, ba: [f64; 4], bb: [f64; 4], x: (P3, P2, P2), sign: f64, hmax: f64, close: Option<P3>, scale: f64) -> Result<(Vec<(P3, P2, P2)>, bool), &'static str> {
    trace_to(sa, sb, ba, bb, x, sign, hmax, close, &mut Nodes::default(), scale)
}

/// Points in which the surfaces touch, as far as known; where following a curve got stuck.
#[derive(Default)]
struct Nodes {
    known: Vec<nodes::Node>,
    stuck: Option<(P2, P2)>,
}

/// `trace`, which ends at a point in which the surfaces touch as well.
#[allow(clippy::too_many_arguments)]
fn trace_to(sa: &Surface, sb: &Surface, ba: [f64; 4], bb: [f64; 4], x: (P3, P2, P2), sign: f64, hmax: f64, close: Option<P3>, nodes: &mut Nodes, scale: f64) -> Result<(Vec<(P3, P2, P2)>, bool), &'static str> {
    let mut out = vec![x];
    let mut h = hmax;
    let mut t = xtangent(sa, sb, x.1, x.2).ok_or("surfaces tangent at a seed")?;
    t = mul(t, sign);
    let mut travelled = 0.0;
    let limit = 4e3 * scale;
    loop {
        let (p, ua, ub) = *out.last().unwrap();
        let mut least = 0.05;
        if !nodes.known.is_empty() {
            if let Some((i, k)) = nodes::ahead(&nodes.known, p, t, scale) {
                let n = &mut nodes.known[i];
                out.extend(nodes::arrive(sa, sb, n, (p, ua, ub), scale).ok_or("a branch lost before a point of contact")?);
                n.rays[k].1 = true;
                return Ok((out, false));
            }
            // Slowly near one, where the surfaces are nearly tangent.
            let d = nodes.known.iter().map(|n| dist(n.p, p)).fold(f64::INFINITY, f64::min);
            h = h.min((0.3 * d).max(0.2 * nodes::REACH * scale));
            if d < 0.1 * scale {
                least = 1e-3;
            }
        }
        if let Some(c) = close {
            let d = sub(c, p);
            if out.len() > ROUND && len(d) <= 1.2 * h && dot(d, t) > 0.5 * len(d) {
                if dot(d, t) >= 0.98 * len(d) || crate::budget::env_on!("BZK_NO_ROUND_OFF") {
                    return Ok((out, true));
                }
                // The last piece turns too much for one step.
                h = 0.5 * len(d);
            }
        }
        if h < 1e-6 * scale {
            nodes.stuck = Some((ua, ub));
        }
        if travelled > limit || out.len() > 200_000 {
            return Err("a freeform intersection too long to trace");
        }
        let g = add(p, mul(t, h));
        let (da, db) = (duv(sa, ua, t), duv(sb, ub, t));
        let ga = [ua[0] + da[0] * h, ua[1] + da[1] * h];
        let gb = [ub[0] + db[0] * h, ub[1] + db[1] * h];
        let step = surf_surf(sa, sb, ga, gb, g, t, scale).and_then(|(qa, qb, q)| {
            let ch = sub(q, p);
            let cl = len(ch);
            let tn = xtangent(sa, sb, qa, qb)?;
            let tn = if dot(tn, t) < 0.0 { mul(tn, -1.0) } else { tn };
            let turn = dot(tn, t).clamp(-1.0, 1.0).acos();
            if cl < 0.3 * h || cl > 1.5 * h || dot(ch, t) <= 0.95 * cl || dot(ch, tn) <= 0.95 * cl || turn > 0.2 {
                return None;
            }
            Some((q, qa, qb, tn, cl))
        });
        match step {
            Some((q, qa, qb, tn, cl)) => {
                // Out of the box by more than its size: a shorter step, for beyond its borders a spline
                // surface has parameters that say nothing.
                let wild = |b: [f64; 4], q: P2| !inside(b, q, [b[2] - b[0], b[3] - b[1]]);
                if h > 1e-5 * scale && (wild(ba, qa) || wild(bb, qb)) && !crate::budget::env_on!("BZK_NO_TAME_END") {
                    h *= 0.5;
                    continue;
                }
                // Near tangency the curve is ill-conditioned: refused.
                let (na, nb) = (unit(sa.normal(qa[0], qa[1])), unit(sb.normal(qb[0], qb[1])));
                let sn = len(cross(na, nb));
                if sn < least {
                    nodes.stuck = Some((qa, qb));
                    return Err("freeform surfaces nearly tangent along their intersection");
                }
                // Where two branches pass each other closely the surfaces are nearly parallel, and
                // a step can land on the other branch going the same way: the curve half way
                // must run along too.
                if sn < 0.6 && !crate::budget::env_on!("BZK_NO_HALF_STEP") {
                    let m = |a: P2, b: P2| [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
                    let ch = sub(q, p);
                    let along = surf_surf(sa, sb, m(ua, qa), m(ub, qb), mul(add(p, q), 0.5), unit(ch), scale).is_some_and(|(xa, xb, x)| {
                        dist(x, mul(add(p, q), 0.5)) <= 0.05 * cl && xtangent(sa, sb, xa, xb).is_some_and(|w| dot(w, ch).abs() >= 0.98 * cl)
                    });
                    if !along {
                        h *= 0.5;
                        if h < 1e-7 * scale {
                            return Err("tracing a freeform intersection stalled");
                        }
                        continue;
                    }
                }
                // Past the start within this step: closed, the points up to p are the round.
                if let Some(c) = close {
                    let (d, e) = (sub(c, p), sub(q, p));
                    let a = dot(d, e) / dot(e, e);
                    if out.len() > ROUND && a > 0.0 && a <= 1.0 && dist(d, mul(e, a)) < 0.25 * cl {
                        return Ok((out, true));
                    }
                }
                out.push((q, qa, qb));
                travelled += cl;
                t = tn;
                if !inside(ba, qa, [0.0; 2]) || !inside(bb, qb, [0.0; 2]) {
                    return Ok((out, false));
                }
                h = (h * 1.5).min(hmax);
            }
            None => {
                h *= 0.5;
                if h < 1e-7 * scale {
                    return Err("tracing a freeform intersection stalled");
                }
            }
        }
    }
}

/// Distance from p to the polyline pts.
fn poly_dist(pts: &[(P3, P2, P2)], p: P3) -> f64 {
    let mut best = f64::INFINITY;
    for w in pts.windows(2) {
        let (a, b) = (w[0].0, w[1].0);
        let ab = sub(b, a);
        let l2 = dot(ab, ab);
        let t = if l2 > 0.0 { (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
        best = best.min(dist(p, add(a, mul(ab, t))));
    }
    if pts.len() == 1 {
        best = dist(p, pts[0].0);
    }
    best
}

/// The intersection of parametric surfaces sa over the box ba and sb over bb, as polylines of
/// points on both (parameters on each), open ones traced on to just outside the boxes ta and tb
/// (which hold ba and bb and may reach beyond the domains, where the surfaces are continued).
/// `first`: other methods stand behind this one, so it gives up early.
pub(crate) fn free_ssi(sa: &Surface, sb: &Surface, ca: &FaceCover, cb: &FaceCover, first: bool, tau: f64, scale: f64) -> Option<Vec<Comp>> {
    let _ = tau;
    let (ba, bb, ta, tb) = (ca.b, cb.b, ca.t, cb.t);
    if hull_ssi_on() {
        let mut nodes = Nodes::default();
        let cap = if first { 20_000 } else { 200_000 };
        let with_nodes = !first && crate::gxsect::NODES.with(|x| x.get()) && !crate::budget::env_on!("BZK_NO_CONTACT_NODES");
        let mut found = hull_ssi(sa, sb, ca, cb, cap, &mut nodes, scale);
        // Once more from each point of contact in whose way it was.
        while found.is_none() && with_nodes && nodes.known.len() < 16 {
            let Some((qa, qb)) = nodes.stuck.take() else { break };
            let Some(n) = nodes::node(sa, sb, qa, qb, scale) else { break };
            if nodes.known.iter().any(|m| dist(m.p, n.p) < nodes::REACH * scale) {
                break;
            }
            if crate::budget::debug_on() {
                eprintln!("surfaces touch at {:?}, branches along {:?}", n.p, n.rays);
            }
            nodes.known.push(n);
            nodes.known.iter_mut().for_each(|n| n.rays.iter_mut().for_each(|r| r.1 = false));
            found = hull_ssi(sa, sb, ca, cb, cap, &mut nodes, scale);
        }
        if let Some(comps) = found? {
            if first && !comps.is_empty() && (ca.seam || cb.seam) {
                return dbg("a closed surface without a period");
            }
            branches_clear(sa, sb, ba, bb, &comps, &nodes.known, scale)?;
            return Some(comps);
        }
        if crate::budget::debug_on() {
            eprintln!("no pieces for a freeform pair: {ba:?} {bb:?}");
        }
        if first || (elementary(sa) && elementary(sb)) {
            return None;
        }
    }
    let leaf = 1e-2 * scale;
    let hmax = 1e-2 * scale;
    let (ea, eb) = (Enc::new(sa, ba)?, Enc::new(sb, bb)?);
    let mut stack: Vec<(Cell, Cell)> = vec![(ea.cell(ba)?, eb.cell(bb)?)];
    let mut leaves: Vec<(Cell, Cell)> = Vec::new();
    let mut work = 0usize;
    while let Some((x, y)) = stack.pop() {
        work += 1;
        if work > 50_000 || leaves.len() > 10_000 {
            if crate::budget::debug_on() {
                let k = |s: &Surface| match s { Surface::Nurbs(n) => format!("nurbs {}x{} deg {}x{} rat {}", n.ku.n(), n.kv.n(), n.ku.deg, n.kv.deg, n.rational), Surface::Extrusion(c, d) => format!("extr {:?} dir {d:?}", std::mem::discriminant(&**c)), Surface::Revolution(..) => "rev".into(), _ => "analytic".into() };
                let mut near = 0.0f64;
                for (x, y) in leaves.iter().take(2000) {
                    near = near.max(dist(x.c, y.c));
                }
                eprintln!("free too large: a {} b {} ba {ba:?} bb {bb:?} leaves {} work {work} max centre gap {near:e}", k(sa), k(sb), leaves.len());
            }
            return dbg("a freeform pair too large to enclose");
        }
        if dist(x.c, y.c) > (x.r + y.r) * (1.0 + 1e-9) + 1e-9 * scale {
            continue;
        }
        if x.r <= leaf && y.r <= leaf {
            leaves.push((x, y));
            continue;
        }
        if x.r >= y.r {
            for k in ea.split(&x)? {
                stack.push((k, y));
            }
        } else {
            for k in eb.split(&y)? {
                stack.push((x, k));
            }
        }
    }
    if leaves.is_empty() {
        return Some(Vec::new());
    }
    // A point in each small pair, where Newton from its centres converges inside it.
    let mut seeds: Vec<(P3, P2, P2)> = Vec::new();
    for (x, y) in &leaves {
        let qa = [0.5 * (x.b[0] + x.b[2]), 0.5 * (x.b[1] + x.b[3])];
        let qb = [0.5 * (y.b[0] + y.b[2]), 0.5 * (y.b[1] + y.b[3])];
        let pad_a = [0.5 * (x.b[2] - x.b[0]), 0.5 * (x.b[3] - x.b[1])];
        let pad_b = [0.5 * (y.b[2] - y.b[0]), 0.5 * (y.b[3] - y.b[1])];
        match seed(sa, sb, qa, qb, scale) {
            Some((ua, ub, p)) if inside(x.b, ua, pad_a) && inside(y.b, ub, pad_b) && inside(ba, ua, [0.0; 2]) && inside(bb, ub, [0.0; 2]) => {
                seeds.push((p, ua, ub));
            }
            _ => {
                // The spheres overlap deeply and yet no point: a place too small to resolve.
                if dist(x.c, y.c) < 0.1 * (x.r + y.r) {
                    return dbg("a freeform pair meets where no point is found");
                }
            }
        }
    }
    let mut comps: Vec<Comp> = Vec::new();
    for &s in &seeds {
        if comps.iter().any(|c| c.off(s.0) < 0.5 * hmax) {
            continue;
        }
        let (fw, closed) = match trace(sa, sb, ta, tb, s, 1.0, hmax, Some(s.0), scale) {
            Ok(r) => r,
            Err(why) => return dbg(why),
        };
        let pts = if closed {
            fw
        } else {
            let (bw, _) = match trace(sa, sb, ta, tb, s, -1.0, hmax, None, scale) {
                Ok(r) => r,
                Err(why) => return dbg(why),
            };
            let mut v: Vec<(P3, P2, P2)> = bw.into_iter().rev().collect();
            v.pop();
            v.extend(fw);
            v
        };
        comps.push(Comp { pts, closed });
    }
    // Every seed on some branch (else a branch was lost).
    for s in &seeds {
        if !comps.iter().any(|c| c.off(s.0) < 0.5 * hmax) {
            return dbg("a freeform seed off every traced branch");
        }
    }
    branches_clear(sa, sb, ba, bb, &comps, &[], scale)?;
    if crate::budget::debug_on() {
        eprintln!("free ssi: {} leaves, {} seeds, comps {:?}", leaves.len(), seeds.len(), comps.iter().map(|c| (c.closed, c.pts.len())).collect::<Vec<_>>());
    }
    Some(comps)
}

#[cfg(test)]
mod line_tests {
    use super::*;
    use crate::geom::{Ax, Knots, NurbsS};

    fn rnd(x: &mut u64) -> f64 {
        *x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (*x >> 33) as f64 / (1u64 << 31) as f64 * 2.0 - 1.0
    }

    /// Roots of f over 0..len by dense samples; None where one is too close to a double root.
    fn count(f: impl Fn(f64) -> f64, len: f64) -> Option<usize> {
        let n = 40_000;
        let v: Vec<f64> = (0..=n).map(|i| f(len * i as f64 / n as f64)).collect();
        for i in 1..n {
            if v[i].abs() < 1e-4 && v[i].abs() <= v[i - 1].abs() && v[i].abs() <= v[i + 1].abs() && v[i - 1].signum() == v[i + 1].signum() {
                return None;
            }
        }
        Some((0..n).filter(|&i| (v[i] < 0.0) != (v[i + 1] < 0.0)).count())
    }

    /// Lines through a torus: all of up to four crossings.
    #[test]
    fn lines_through_a_torus() {
        let s = Surface::Torus(Ax { o: [0.0; 3], z: [0.0, 0.0, 1.0], x: [1.0, 0.0, 0.0], y: [0.0, 1.0, 0.0] }, 3.0, 1.0);
        let t = std::f64::consts::TAU;
        let c = FaceCover::new(&s, [0.0, 0.0, t, t], [0.0, 0.0, t, t]);
        let mut x = 7u64;
        let mut seen = [0usize; 5];
        for _ in 0..400 {
            let p = [-6.0, 4.0 * rnd(&mut x), 1.5 * rnd(&mut x)];
            let d = unit(sub([6.0, 4.0 * rnd(&mut x), 1.5 * rnd(&mut x)], p));
            let g = |t: f64| { let q = add(p, mul(d, t)); ((q[0].hypot(q[1]) - 3.0).hypot(q[2])) - 1.0 };
            let Some(n) = count(g, 14.0) else { continue };
            if let Some(h) = line_hits(&s, &c, p, d, 0.0, 14.0, 8.0) {
                assert_eq!(h.len(), n, "{p:?} {d:?} {h:?}");
                assert!(h.iter().all(|x| g(x.0).abs() < 1e-8));
                seen[n] += 1;
            }
        }
        assert!(seen[0] > 20 && seen[2] > 50 && seen[4] > 50, "{seen:?}");
    }

    /// A line said to be clear of a torus is, and one well away from it is said to be.
    #[test]
    fn lines_clear_of_a_torus() {
        let s = Surface::Torus(Ax { o: [0.0; 3], z: [0.0, 0.0, 1.0], x: [1.0, 0.0, 0.0], y: [0.0, 1.0, 0.0] }, 3.0, 1.0);
        let t = std::f64::consts::TAU;
        let c = FaceCover::new(&s, [0.0, 0.0, t, t], [0.0, 0.0, t, t]);
        let mut x = 11u64;
        let mut seen = [0usize; 2];
        for _ in 0..600 {
            let p = [-6.0, 5.0 * rnd(&mut x), 2.5 * rnd(&mut x)];
            let d = unit(sub([6.0, 5.0 * rnd(&mut x), 2.5 * rnd(&mut x)], p));
            // Its distance to the skin, from inside as well: a line that ends in the hollow is not near.
            let len = 12.0 * (0.5 + 0.5 * rnd(&mut x));
            let near = (0..=4000).map(|i| add(p, mul(d, len * i as f64 / 4000.0))).map(|q| (((q[0].hypot(q[1]) - 3.0).hypot(q[2])) - 1.0).abs()).fold(f64::MAX, f64::min);
            let clear = clear_of(&Curve::Line { p, d }, 0.0, len, &s, &c, 1e-3);
            assert!(!clear || near > 0.9e-3, "{p:?} {d:?} {len} is {near} away");
            assert!(clear || near < 0.05, "{p:?} {d:?} {len} is {near} away and not told apart");
            seen[clear as usize] += 1;
        }
        assert!(seen[0] > 50 && seen[1] > 50, "{seen:?}");
    }

    /// Flat lines through a wavy spline graph, which crosses them many times.
    #[test]
    fn lines_through_a_wavy_spline() {
        // z as a cubic spline over a 9 x 9 net, x and y linear in the parameters (Greville points).
        let kn: Vec<f64> = [0.0; 4].into_iter().chain((1..6).map(|i| i as f64)).chain([6.0; 4]).collect();
        let gr: Vec<f64> = (0..9).map(|i| (kn[i + 1] + kn[i + 2] + kn[i + 3]) / 3.0).collect();
        let mut x = 3u64;
        let mut pw = Vec::new();
        for i in 0..9 {
            for j in 0..9 {
                let w = 1.0;
                pw.push([gr[i] * w, gr[j] * w, 0.6 * rnd(&mut x) * w, w]);
            }
        }
        let k = Knots { deg: 3, k: kn };
        let s = Surface::Nurbs(Shared::new(NurbsS::new(k.clone(), k, pw, false, 1e-9)));
        let c = FaceCover::new(&s, [0.0, 0.0, 6.0, 6.0], [0.0, 0.0, 6.0, 6.0]);
        let mut seen = [0usize; 12];
        for _ in 0..400 {
            let p = [0.01, 3.0 + 2.9 * rnd(&mut x), 0.4 * rnd(&mut x)];
            let q = [5.99, 3.0 + 2.9 * rnd(&mut x), 0.4 * rnd(&mut x)];
            let (l, d) = (dist(p, q), unit(sub(q, p)));
            let g = |t: f64| { let r = add(p, mul(d, t)); s.at(r[0], r[1])[2] - r[2] };
            let Some(n) = count(g, l) else { continue };
            if let Some(h) = line_hits(&s, &c, p, d, 0.0, l, 6.0) {
                assert_eq!(h.len(), n, "{p:?} {d:?} {h:?}");
                assert!(h.iter().all(|x| g(x.0).abs() < 1e-8));
                seen[n] += 1;
            }
        }
        assert!(seen.iter().sum::<usize>() > 300 && seen[3..].iter().sum::<usize>() > 100, "{seen:?}");
    }

    /// Curves through a wavy spline sheet: every crossing of circles and splines.
    #[test]
    fn curves_through_a_wavy_spline() {
        let kn: Vec<f64> = [0.0; 4].into_iter().chain((1..6).map(|i| i as f64)).chain([6.0; 4]).collect();
        let gr: Vec<f64> = (0..9).map(|i| (kn[i + 1] + kn[i + 2] + kn[i + 3]) / 3.0).collect();
        let mut x = 11u64;
        let mut z = Vec::new();
        for i in 0..81 {
            let w = 1.0 + 0.3 * rnd(&mut x);
            z.push([gr[i / 9] * w, gr[i % 9] * w, 0.8 * rnd(&mut x) * w, w]);
        }
        let k = Knots { deg: 3, k: kn };
        let s = Surface::Nurbs(Shared::new(NurbsS { ku: k.clone(), kv: k.clone(), pw: z, rational: true, uclosed: false, vclosed: false, patches: Default::default() }));
        let c = FaceCover::new(&s, [0.0, 0.0, 6.0, 6.0], [0.0, 0.0, 6.0, 6.0]);
        let mut seen = 0;
        for n in 0..200 {
            let m = [3.0 + rnd(&mut x), 3.0 + rnd(&mut x), 0.3 * rnd(&mut x)];
            let (cv, t0, t1) = if n % 2 == 0 {
                let zz = unit([rnd(&mut x), rnd(&mut x), rnd(&mut x)]);
                let xx = unit(cross(zz, [0.3, 0.5, 0.8]));
                (Curve::Circle { ax: Ax { o: m, z: zz, x: xx, y: cross(zz, xx) }, r: 1.5 }, 0.0, 6.28)
            } else {
                let kc = Knots { deg: 3, k: vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0] };
                let pw = (0..6).map(|i| [1.0 + 0.8 * i as f64, 3.0 + 1.5 * rnd(&mut x), 1.2 * rnd(&mut x), 1.0]).collect();
                (Curve::Nurbs(Shared::new(crate::geom::Nurbs { kn: kc, pw, rational: false, periodic: false, spans: Default::default() })), 0.0, 3.0)
            };
            // Height over the sheet, whose x and y are not the parameters: by its foot point.
            let foot = std::cell::Cell::new(None);
            let g = |t: f64| {
                let p = cv.at(t);
                let uv = s.invert(p, foot.get());
                foot.set(Some(uv));
                let (q, su, sv) = s.d1(uv[0], uv[1]);
                dot(sub(p, q), unit(cross(su, sv)))
            };
            let v: Vec<f64> = (0..=4000).map(|i| g(t0 + (t1 - t0) * i as f64 / 4000.0)).collect();
            if v.windows(2).any(|w| (w[1] - w[0]).abs() > 0.05) || v.windows(3).any(|w| w[1].abs() < 1e-3 && (w[0] < 0.0) == (w[2] < 0.0) && w[1].abs() <= w[0].abs() && w[1].abs() <= w[2].abs()) {
                continue;
            }
            let want = v.windows(2).filter(|w| (w[0] < 0.0) != (w[1] < 0.0)).count();
            let h = curve_hits(&cv, t0, t1, &s, &c, 6.0).expect("settled");
            assert_eq!(h.len(), want, "{cv:?} {h:?}");
            assert!(h.iter().all(|x| dist(cv.at(x.0), s.at(x.1[0], x.1[1])) < 1e-9));
            seen += want;
        }
        assert!(seen > 100, "{seen}");
    }
}
