//! What a wall of a shell's hollow lies on. Elementary surfaces speak for themselves. A free-form
//! face moved inward, and the pipe round an edge that is no line or circle, are splines fitted to
//! what they stand for; how far a point is from them, and its parameters there, are asked of the
//! face or the edge itself: quicker, exact, and true also where the moved face folds.

use crate::geom::*;
use crate::gshell::sdist;
use crate::gshell_free::{distance, fit, free, normal};
use std::f64::consts::{PI, TAU};
use std::rc::Rc;

type R<T> = Result<T, String>;

/// A face's surface with, where it is free-form, points all over the part the face takes up: from
/// the nearest of them the foot of a point is found.
pub(crate) struct Base {
    pub s: Surface,
    /// The part of its parameters the face takes up.
    lo: P2,
    hi: P2,
    net: Option<Net>,
}

struct Net {
    pts: Vec<(P2, P3)>,
    /// Runs of the points with their boxes.
    runs: Vec<(P3, P3, usize, usize)>,
}

impl Net {
    fn new(s: &Surface, lo: P2, hi: P2) -> Net {
        const N: usize = 40;
        const B: usize = 8;
        let at = |i: usize, j: usize| [lo[0] + (hi[0] - lo[0]) * i as f64 / N as f64, lo[1] + (hi[1] - lo[1]) * j as f64 / N as f64];
        let (mut pts, mut runs) = (Vec::with_capacity((N + 1) * (N + 1)), Vec::new());
        let there = if let Surface::Nurbs(n) = s {
            Some(n.lattice(&(0..=N).map(|i| at(i, 0)[0]).collect::<Vec<_>>(), &(0..=N).map(|j| at(0, j)[1]).collect::<Vec<_>>()))
        } else {
            None
        };
        for bi in (0..=N).step_by(B) {
            for bj in (0..=N).step_by(B) {
                let first = pts.len();
                let (mut a, mut b) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
                for i in bi..(bi + B).min(N + 1) {
                    for j in bj..(bj + B).min(N + 1) {
                        let q = at(i, j);
                        let p = there.as_ref().map_or_else(|| s.at(q[0], q[1]), |t| t[i * (N + 1) + j]);
                        for k in 0..3 {
                            a[k] = a[k].min(p[k]);
                            b[k] = b[k].max(p[k]);
                        }
                        pts.push((q, p));
                    }
                }
                runs.push((a, b, first, pts.len()));
            }
        }
        Net { pts, runs }
    }
    fn nearest(&self, p: P3) -> P2 {
        // (Squares of distances.)
        #[inline(always)]
        fn far(r: &(P3, P3, usize, usize), p: &P3) -> f64 {
            let x = (r.0[0] - p[0]).max(p[0] - r.1[0]).max(0.0);
            let y = (r.0[1] - p[1]).max(p[1] - r.1[1]).max(0.0);
            let z = (r.0[2] - p[2]).max(p[2] - r.1[2]).max(0.0);
            x * x + y * y + z * z
        }
        let mut first = (f64::INFINITY, 0);
        for (k, r) in self.runs.iter().enumerate() {
            let d = far(r, &p);
            if d < first.0 {
                first = (d, k);
            }
        }
        let mut best = (f64::INFINITY, 0);
        for k in std::iter::once(first.1).chain(0..self.runs.len()) {
            let r = &self.runs[k];
            if far(r, &p) >= best.0 {
                continue;
            }
            for i in r.2..r.3 {
                let q = &self.pts[i].1;
                let (x, y, z) = (q[0] - p[0], q[1] - p[1], q[2] - p[2]);
                let d = x * x + y * y + z * z;
                if d < best.0 {
                    best = (d, i);
                }
            }
        }
        self.pts[best.1].0
    }
}

impl Base {
    /// (lo, hi: the range of parameters the face takes up.)
    pub(crate) fn new(s: &Surface, lo: P2, hi: P2) -> Base {
        let net = free(s).then(|| {
            let (du, dv) = s.domain();
            let pad = |k: usize, d: [f64; 2], per: bool| {
                let m = 0.1 * (hi[k] - lo[k]);
                if per { (lo[k] - m, hi[k] + m) } else { ((lo[k] - m).max(d[0]), (hi[k] + m).min(d[1])) }
            };
            let (u, v) = (pad(0, du, s.uperiod().is_some()), pad(1, dv, s.vperiod().is_some()));
            Net::new(s, [u.0, v.0], [u.1, v.1])
        });
        Base { s: s.clone(), lo, hi, net }
    }
    /// The parameters the face takes up and those of about the length `by` beside them, as far as
    /// the surface goes.
    pub(crate) fn range(&self, by: f64) -> [[f64; 2]; 2] {
        let (lo, hi) = (self.lo, self.hi);
        let (du, dv) = self.s.domain();
        let at = |i: usize, j: usize| [lo[0] + (hi[0] - lo[0]) * i as f64 / 8.0, lo[1] + (hi[1] - lo[1]) * j as f64 / 8.0];
        let mut slow = [f64::INFINITY; 2];
        for i in 0..=8 {
            for j in 0..=8 {
                let q = at(i, j);
                let (_, a, b) = self.s.d1(q[0], q[1]);
                slow = [slow[0].min(len(a)), slow[1].min(len(b))];
            }
        }
        // (One that closes on itself has no ends: it goes on past its seam.)
        [(0, du, self.s.uperiod()), (1, dv, self.s.vperiod())].map(|(k, d, round)| {
            let d = if round.is_some() { [f64::NEG_INFINITY, f64::INFINITY] } else { d };
            let m = (by / slow[k]).min(0.25 * (hi[k] - lo[k]));
            [(lo[k] - m).max(d[0]), (hi[k] + m).min(d[1])]
        })
    }
    pub(crate) fn nearest(&self, p: P3) -> P2 { self.net.as_ref().unwrap().nearest(p) }
    pub(crate) fn invert(&self, p: P3) -> P2 {
        self.s.invert(p, self.net.as_ref().map(|n| n.nearest(p)))
    }
    /// The signed distance, positive on the surface's outer side (that of its normal, or away
    /// from its axis).
    pub(crate) fn dist(&self, p: P3) -> f64 {
        match &self.net {
            Some(n) => distance(&self.s, p, Some(n.nearest(p))).0,
            None => sdist(&self.s, p).unwrap(),
        }
    }
    pub(crate) fn normal(&self, p: P3) -> P3 {
        normal(&self.s, self.invert(p))
    }
}

pub(crate) enum Core {
    Own,
    /// The face it was moved from, by how much along its surface's normal.
    Moved(Rc<Base>, f64),
    /// Round the curve over a range, with radius r: its angle is counted from the direction w seen
    /// along the curve, and lies within half a turn of `mid`. Where the same closed curve goes on in another
    /// edge (`stop`) it ends there: the rest has a pipe of its own.
    Tube { c: Curve, pts: Vec<P3>, lo: f64, hi: f64, r: f64, w: P3, mid: f64, stop: [bool; 2] },
}

pub(crate) struct Sheet {
    pub surf: Surface,
    pub core: Core,
}

const FEET: usize = 24;

/// Points along c over [lo, hi] at which `foot` begins to look; none where it needs none.
pub(crate) fn feet(c: &Curve, lo: f64, hi: f64) -> Vec<P3> {
    if matches!(c, Curve::Line { .. } | Curve::Circle { .. }) {
        return vec![];
    }
    (0..=FEET).map(|k| c.at(lo + (hi - lo) * k as f64 / FEET as f64)).collect()
}

/// The parameter of the point of c over [lo, hi] nearest p, or beside its ends where the curve goes on.
pub(crate) fn foot(c: &Curve, lo: f64, hi: f64, p: P3) -> f64 {
    foot_from(&feet(c, lo, hi), c, lo, hi, p)
}

/// The same with the curve's `feet` known.
pub(crate) fn foot_from(pts: &[P3], c: &Curve, lo: f64, hi: f64, p: P3) -> f64 {
    let Some(k) = (0..pts.len()).min_by(|&a, &b| dist2(pts[a], p).total_cmp(&dist2(pts[b], p))) else {
        return c.project(p, Some(0.5 * (lo + hi)));
    };
    let n = pts.len() - 1;
    let at = |k: usize| lo + (hi - lo) * k as f64 / n as f64;
    // How fast p comes nearer along the curve: nothing where the point nearest p is.
    let g = |t: f64| { let (q, d) = c.d1(t); dot(sub(p, q), d) };
    let (mut a, mut b) = (at(k.saturating_sub(1)), at((k + 1).min(n)));
    let (mut ga, mut gb) = (g(a), g(b));
    if !(ga > 0.0 && gb < 0.0) {
        return c.project(p, Some(at(k)));
    }
    let mut t = at(k);
    let mut side = 0;
    for i in 0..80 {
        let x = g(t);
        if x == 0.0 {
            break;
        }
        if x > 0.0 {
            (a, ga) = (t, x);
            if side == 1 { gb *= 0.5 }
            side = 1;
        } else {
            (b, gb) = (t, x);
            if side == 2 { ga *= 0.5 }
            side = 2;
        }
        // The chord's zero between the two, now and then their middle.
        let m = a + (b - a) * ga / (ga - gb);
        let m = if i % 6 == 5 || !(m > a && m < b) { 0.5 * (a + b) } else { m };
        let done = (m - t).abs() <= 1e-15 * (1.0 + t.abs());
        t = m;
        if done {
            break;
        }
    }
    t
}

/// That of a pipe, which ends where another one goes on.
pub(crate) fn foot_of(pts: &[P3], c: &Curve, lo: f64, hi: f64, stop: [bool; 2], p: P3) -> f64 {
    let t = foot_from(pts, c, lo, hi, p);
    if stop[0] && t < lo { lo } else if stop[1] && t > hi { hi } else { t }
}

fn dist2(a: P3, b: P3) -> f64 {
    let d = sub(a, b);
    dot(d, d)
}

/// Directions across a curve with tangent d: the first as near to w as can be.
fn frame(d: P3, w: P3) -> (P3, P3) {
    let t = unit(d);
    let x = unit(sub(w, mul(t, dot(w, t))));
    (x, cross(t, x))
}

impl Sheet {
    pub(crate) fn plain(surf: Surface) -> Sheet {
        Sheet { surf, core: Core::Own }
    }
    /// Lines, circles and ellipses are what it meets others in.
    pub(crate) fn elementary(&self) -> bool {
        matches!(self.surf, Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Sphere(..) | Surface::Torus(..))
    }
    pub(crate) fn dist(&self, p: P3) -> f64 {
        match &self.core {
            Core::Own => sdist(&self.surf, p).unwrap(),
            Core::Moved(s, d) => s.dist(p) - d,
            Core::Tube { c, pts, lo, hi, r, stop, .. } => dist(p, c.at(foot_of(pts, c, *lo, *hi, *stop, p))) - r,
        }
    }
    /// The distance, and the foot on the face it was moved from; searched from there on where one near by is known.
    pub(crate) fn dist_from(&self, p: P3, near: Option<P2>) -> (f64, Option<P2>) {
        match &self.core {
            Core::Moved(b, d) if b.net.is_some() => {
                let (x, uv) = distance(&b.s, p, Some(near.unwrap_or_else(|| b.nearest(p))));
                (x - d, Some(uv))
            }
            _ => (self.dist(p), None),
        }
    }
    /// The place of the face or edge itself that the wall's point at uv belongs to.
    pub(crate) fn foot(&self, uv: P2) -> Option<P3> {
        match &self.core {
            Core::Own => None,
            Core::Moved(s, _) => Some(s.s.at(uv[0], uv[1])),
            Core::Tube { c, .. } => Some(c.at(uv[0])),
        }
    }
    /// The direction in which that distance grows.
    pub(crate) fn grad(&self, p: P3, h: f64) -> P3 {
        match &self.core {
            Core::Own => crate::gshell::grad(&self.surf, p, h),
            Core::Moved(s, _) => s.normal(p),
            Core::Tube { c, pts, lo, hi, stop, .. } => unit(sub(p, c.at(foot_of(pts, c, *lo, *hi, *stop, p)))),
        }
    }
    pub(crate) fn invert(&self, p: P3, hint: Option<P2>) -> P2 {
        match &self.core {
            Core::Own => self.surf.invert(p, hint),
            Core::Moved(s, _) => {
                let q = s.s.invert(p, hint.or_else(|| s.net.as_ref().map(|n| n.nearest(p))));
                let (du, dv) = self.surf.domain();
                let into = |x: f64, d: [f64; 2], per: Option<f64>| per.map_or(x, |t| x + t * ((0.5 * (d[0] + d[1]) - x) / t).round());
                if hint.is_some() { q } else { [into(q[0], du, s.s.uperiod()), into(q[1], dv, s.s.vperiod())] }
            }
            Core::Tube { c, pts, lo, hi, w, mid, stop, .. } => {
                let t = foot_of(pts, c, *lo, *hi, *stop, p);
                let (q, d) = c.d1(t);
                let (x, y) = frame(d, *w);
                let v = sub(p, q);
                let a = dot(v, y).atan2(dot(v, x));
                [t, a + TAU * ((mid - a) / TAU).round()]
            }
        }
    }
}

/// The part of the pipe of radius r round the curve c over [lo, hi] that `sides` (two directions
/// across the curve at a parameter) take in between them the short way round.
pub(crate) fn tube(c: &Curve, lo: f64, hi: f64, r: f64, sides: &dyn Fn(f64) -> [P3; 2], stop: [bool; 2], tol: f64) -> R<Sheet> {
    let at = |k: usize| lo + (hi - lo) * (k as f64 + 0.5) / 64.0;
    // The direction the curve keeps farthest from: that of least spread of its tangents.
    let tans: Vec<P3> = (0..64).map(|k| unit(c.d1(at(k)).1)).collect();
    let mut w = [0.0; 3];
    let mut best = f64::INFINITY;
    let mut test = |x: P3| {
        if len(x) > 1e-9 {
            let x = unit(x);
            let m = tans.iter().map(|t| dot(*t, x).abs()).fold(0.0, f64::max);
            if m < best - 1e-9 {
                (best, w) = (m, x);
            }
        }
    };
    for k in [8, 16, 24, 32, 48, 63] {
        test(cross(tans[0], tans[k]));
        test(cross(tans[k / 2], tans[k]));
    }
    for k in 0..3 {
        test([0, 1, 2].map(|i| (i == k) as usize as f64));
    }
    for d in tans.iter().step_by(9) {
        test(crate::geom::Ax::new([0.0; 3], *d, None).x);
    }
    if best > 0.95 {
        return Err("shell: a concave edge that turns too much for one pipe".into());
    }
    // The angles in between, followed along the curve.
    let (mut from, mut to) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut last: Option<f64> = None;
    for k in 0..64 {
        let (x, y) = frame(tans[k], w);
        let [a, b] = sides(at(k)).map(|n| dot(n, y).atan2(dot(n, x)));
        let d = (b - a + PI).rem_euclid(TAU) - PI;
        let m = a + 0.5 * d;
        let m = last.map_or(m, |l| m + TAU * ((l - m) / TAU).round());
        last = Some(m);
        (from, to) = (from.min(m - 0.5 * d.abs()), to.max(m + 0.5 * d.abs()));
    }
    let (from, to) = (from - 0.15, to + 0.15);
    if !(to - from < TAU - 0.1) {
        return Err("shell: a concave edge that turns too much for one pipe".into());
    }
    let point = |t: f64, a: f64| {
        let (p, d) = c.d1(t);
        let (x, y) = frame(d, w);
        madd(madd(p, x, r * a.cos()), y, r * a.sin())
    };
    let breaks = match c {
        Curve::Nurbs(n) => {
            let (x, m) = n.kn.distinct();
            // (A tangent can be derived once less than its curve.)
            x.into_iter().zip(m).map(|(x, m)| (x, n.kn.deg.saturating_sub(m + 1))).collect()
        }
        _ => Vec::new(),
    };
    let s = fit(&point, [breaks, Vec::new()], [[lo, hi], [from, to]], tol, &|_, _, _| Ok(()))?;
    Ok(Sheet { surf: Surface::Nurbs(Shared::new(s)), core: Core::Tube { c: c.clone(), pts: feet(c, lo, hi), lo, hi, r, w, mid: 0.5 * (from + to), stop } })
}
