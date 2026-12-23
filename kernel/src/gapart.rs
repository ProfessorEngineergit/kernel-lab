//! Pairs of faces told apart without a mesh.
//!
//! Two faces that lie on either side of a plane, or one inside a cylinder and the other on or
//! outside of it, do not run through each other. Touching (within a tolerance) counts as apart. The
//! answer is one-sided: `apart` is sure, anything else is for a finer test.

use crate::gbrep::GBrep;
use crate::geom::*;
use std::f64::consts::TAU;

/// An arc of a circle or ellipse: centre, half axes, range of the angle.
struct Arc {
    c: P3,
    a: P3,
    b: P3,
    t: [f64; 2],
}

impl Arc {
    /// The extent of `dot(p, n)` over the arc.
    fn extent(&self, n: P3) -> (f64, f64) {
        let (c, a, b) = (dot(self.c, n), dot(self.a, n), dot(self.b, n));
        waves(c, a, b, self.t)
    }
}

/// The range of c + a cos t + b sin t for t in the given interval.
fn waves(c: f64, a: f64, b: f64, t: [f64; 2]) -> (f64, f64) {
    let at = |t: f64| a * t.cos() + b * t.sin();
    let (h, top) = (a.hypot(b), b.atan2(a));
    let has = |x: f64| x + TAU * ((t[0] - x) / TAU).ceil() <= t[1];
    let (p, q) = (at(t[0]), at(t[1]));
    let lo = if has(top + 0.5 * TAU) { -h } else { p.min(q) };
    let hi = if has(top) { h } else { p.max(q) };
    (c + lo, c + hi)
}

/// What a face's points are combinations of: every point of the face lies in the hull of these.
pub(crate) struct Hull {
    pts: Vec<P3>,
    arcs: Vec<Arc>,
    /// A torus or sphere reaches past its boundary: its axis frame, the radii, the parameters it
    /// keeps to.
    round: Option<(Ax, f64, f64, [[f64; 2]; 2])>,
    ax: Option<Ax>,
}

impl Hull {
    /// None where the face's extent is not easily told.
    pub(crate) fn new(g: &GBrep, f: usize) -> Option<Hull> {
        Hull::of(g, f, [[0.0, TAU]; 2])
    }

    /// With a torus only over the given parameters.
    fn of(g: &GBrep, f: usize, part: [[f64; 2]; 2]) -> Option<Hull> {
        let face = &g.faces[f];
        let mut h = Hull { pts: Vec::new(), arcs: Vec::new(), round: None, ax: None };
        match &face.surf {
            Surface::Plane(a) | Surface::Cyl(a, _) | Surface::Cone(a, ..) => h.ax = Some(a.clone()),
            Surface::Sphere(a, r) => {
                h.ax = Some(a.clone());
                h.round = Some((a.clone(), 0.0, *r, [[0.0, TAU]; 2]));
                return Some(h);
            }
            Surface::Torus(a, r1, r2) => {
                h.ax = Some(a.clone());
                h.round = Some((a.clone(), *r1, *r2, part));
                return Some(h);
            }
            Surface::Nurbs(n) => {
                h.pts.extend(n.pw.iter().map(|q| [q[0] / q[3], q[1] / q[3], q[2] / q[3]]));
                return n.pw.iter().all(|q| q[3] > 0.0).then_some(h);
            }
            Surface::Extrusion(..) => {}
            Surface::Revolution(..) => return None,
        }
        // Flat and ruled faces: a ruling through any point ends at the boundary both ways.
        for &(e, _) in face.wires.iter().flatten() {
            let ed = &g.edges[e];
            h.pts.extend([g.verts[ed.v0].p, g.verts[ed.v1].p]);
            match &ed.curve {
                None | Some(Curve::Line { .. }) => {}
                Some(Curve::Circle { ax, r }) => h.arcs.push(Arc { c: ax.o, a: mul(ax.x, *r), b: mul(ax.y, *r), t: [ed.t0, ed.t1] }),
                Some(Curve::Ellipse { ax, a, b }) => h.arcs.push(Arc { c: ax.o, a: mul(ax.x, *a), b: mul(ax.y, *b), t: [ed.t0, ed.t1] }),
                Some(Curve::Nurbs(c)) => {
                    if !c.pw.iter().all(|q| q[3] > 0.0) {
                        return None;
                    }
                    h.pts.extend(c.pw.iter().map(|q| [q[0] / q[3], q[1] / q[3], q[2] / q[3]]));
                }
            }
        }
        // A cone may end in its apex without the boundary saying so.
        if let Surface::Cone(a, r, t) = &face.surf {
            let seam = face.wires.iter().flatten().any(|x| face.wires.iter().flatten().any(|y| y.0 == x.0 && y.1 != x.1));
            if !seam && face.wires.len() == 1 && turn(g, f, a).abs() > 0.5 * TAU {
                h.pts.push(add(a.o, mul(a.z, -r / t.tan())));
            }
        }
        (!h.pts.is_empty()).then_some(h)
    }

    /// The extent of `dot(p, n)` over the face, or more.
    pub(crate) fn extent(&self, n: P3) -> (f64, f64) {
        let mut m = (f64::INFINITY, f64::NEG_INFINITY);
        let mut put = |(l, h): (f64, f64)| m = (m.0.min(l), m.1.max(h));
        self.pts.iter().for_each(|p| put((dot(*p, n), dot(*p, n))));
        self.arcs.iter().for_each(|a| put(a.extent(n)));
        if let Some((ax, r1, r2, [u, v])) = &self.round {
            // At a fixed v: (r1 + r2 cos v) k + r2 sin v z, with k the reach of the turn about the
            // axis. Largest and smallest over the k's range, each a wave in v.
            let (k0, k1) = waves(0.0, dot(ax.x, n), dot(ax.y, n), *u);
            let (c, z) = (dot(ax.o, n), dot(ax.z, n));
            for k in [k0, k1] {
                put(waves(c + r1 * k, r2 * k, r2 * z, *v));
            }
        }
        m
    }

    pub(crate) fn bounds(&self) -> (P3, P3) {
        let e: [(f64, f64); 3] = std::array::from_fn(|k| self.extent(std::array::from_fn(|i| f64::from(i == k))));
        (e.map(|x| x.0), e.map(|x| x.1))
    }

    /// Whether the whole face keeps within the distance r of the axis: a convex region, so its
    /// hull's corners tell.
    fn within(&self, ax: &Ax, r: f64) -> bool {
        let d = |p: P3| {
            let q = sub(p, ax.o);
            dot(q, ax.x).hypot(dot(q, ax.y))
        };
        self.round.is_none()
            && self.pts.iter().all(|p| d(*p) <= r)
            && self.arcs.iter().all(|a| {
                let near = dot(unit(cross(a.a, a.b)), ax.z).abs() > 1.0 - 1e-12 && (len(a.a) - len(a.b)).abs() < 1e-12 * len(a.a);
                if near {
                    return d(a.c) + len(a.a) <= r;
                }
                let n = 32;
                let s = (a.t[1] - a.t[0]) / n as f64;
                let slack = len(a.a).max(len(a.b)) * (1.0 - (0.5 * s).cos());
                (0..=n).all(|k| {
                    let t = a.t[0] + s * k as f64;
                    d(add(a.c, add(mul(a.a, t.cos()), mul(a.b, t.sin())))) + slack <= r
                })
            })
    }
}

/// How far the boundary of a face with one wire goes round the axis.
fn turn(g: &GBrep, f: usize, ax: &Ax) -> f64 {
    let mut sum = 0.0;
    let mut last: Option<f64> = None;
    for &(e, fw) in g.faces[f].wires.iter().flatten() {
        let ed = &g.edges[e];
        let Some(c) = &ed.curve else { continue };
        for k in 0..=32 {
            let s = if fw { k as f64 / 32.0 } else { 1.0 - k as f64 / 32.0 };
            let q = sub(c.at(ed.t0 + (ed.t1 - ed.t0) * s), ax.o);
            let a = dot(q, ax.y).atan2(dot(q, ax.x));
            if let Some(b) = last {
                sum += (a - b + 1.5 * TAU).rem_euclid(TAU) - 0.5 * TAU;
            }
            last = Some(a);
        }
    }
    sum
}

/// The parameters a torus face keeps to, where its outer wire closes in them.
fn part(g: &GBrep, f: usize) -> Option<[[f64; 2]; 2]> {
    let face = &g.faces[f];
    let Surface::Torus(_, r1, r2) = &face.surf else { return None };
    let dev = 1e-3 * r2;
    let polys = crate::gshell::wire_polys(g, face, dev);
    let area = |p: &Vec<P2>| (0..p.len()).map(|k| (p[k], p[(k + 1) % p.len()])).map(|(u, v)| 0.5 * (u[0] * v[1] - v[0] * u[1])).sum::<f64>();
    let p = polys.iter().max_by(|a, b| area(a).abs().total_cmp(&area(b).abs()))?;
    // Closed: no step from the last sample to the first beyond those along the way.
    let step = |k: usize| (0..2).map(|i| (p[(k + 1) % p.len()][i] - p[k][i]).abs()).fold(0.0, f64::max);
    let most = (0..p.len() - 1).map(step).fold(0.0, f64::max);
    if area(p) <= 0.0 || step(p.len() - 1) > most + 1e-9 || most > 0.25 * TAU {
        return None;
    }
    // The samples' chords leave the edges by little.
    let m = [4.0 * dev / (r1 - r2).abs().max(0.1 * r2), 4.0 * dev / r2];
    Some(std::array::from_fn(|i| {
        let (a, b) = p.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |x, q| (x.0.min(q[i]), x.1.max(q[i])));
        [a - m[i], b + m[i]]
    }))
}

/// The hulls of a solid's faces, made as they are asked for.
pub(crate) struct Apart<'a> {
    g: &'a GBrep,
    hulls: Vec<std::cell::OnceCell<Option<Hull>>>,
    /// Of torus faces, over the parameters they really take.
    parts: Vec<std::cell::OnceCell<Option<Hull>>>,
    tol: f64,
}

impl<'a> Apart<'a> {
    pub(crate) fn new(g: &'a GBrep, tol: f64) -> Apart<'a> {
        let cells = || g.faces.iter().map(|_| Default::default()).collect();
        Apart { g, hulls: cells(), parts: cells(), tol }
    }

    fn fine(&self, f: usize) -> Option<&Hull> {
        match self.g.faces[f].surf {
            Surface::Torus(..) => self.parts[f].get_or_init(|| Hull::of(self.g, f, part(self.g, f)?)).as_ref().or(self.hull(f)),
            _ => self.hull(f),
        }
    }

    pub(crate) fn hull(&self, f: usize) -> Option<&Hull> {
        self.hulls[f].get_or_init(|| Hull::new(self.g, f)).as_ref()
    }

    /// Whether the faces surely do not run through each other.
    pub(crate) fn apart(&self, a: usize, b: usize) -> bool {
        let (Some(x), Some(y)) = (self.hull(a), self.hull(b)) else { return false };
        let torus = |f: usize| matches!(self.g.faces[f].surf, Surface::Torus(..));
        self.split(x, y) || self.radial(a, b, y) || self.radial(b, a, x) || self.nested(a, b)
            || (torus(a) || torus(b)) && matches!((self.fine(a), self.fine(b)), (Some(x), Some(y)) if self.split(x, y))
    }

    /// On either side of a plane across one of the faces' own directions.
    fn split(&self, x: &Hull, y: &Hull) -> bool {
        let split = |n: P3| {
            let (p, q) = (x.extent(n), y.extent(n));
            p.1 <= q.0 + self.tol || q.1 <= p.0 + self.tol
        };
        let own = |h: &Hull| h.ax.as_ref().map_or(false, |a| split(a.z) || split(a.x) || split(a.y));
        own(x) || own(y)
    }

    /// The other face inside the cylinder of face a.
    fn radial(&self, a: usize, b: usize, y: &Hull) -> bool {
        let Surface::Cyl(ax, r) = &self.g.faces[a].surf else { return false };
        // The same cylinder twice is not told apart by it.
        let same = matches!(&self.g.faces[b].surf, Surface::Cyl(_, t) if (r - t).abs() <= 4.0 * self.tol);
        !same && y.within(ax, r + self.tol)
    }

    /// Cylinders about parallel axes and cones about the same one, by their radii.
    fn nested(&self, a: usize, b: usize) -> bool {
        let line = |f: usize| match &self.g.faces[f].surf {
            Surface::Cyl(ax, r) => Some((ax, *r, 0.0)),
            Surface::Cone(ax, r, t) => Some((ax, *r, t.tan())),
            _ => None,
        };
        let (Some((p, r, s)), Some((q, t, u))) = (line(a), line(b)) else { return false };
        let c = dot(p.z, q.z);
        if len(cross(p.z, q.z)) > 1e-12 {
            return false;
        }
        let o = sub(q.o, p.o);
        let far = len(sub(o, mul(p.z, dot(o, p.z))));
        if s == 0.0 && u == 0.0 {
            // Touching along a line counts as apart; the same cylinder does not.
            return far >= r + t - self.tol || (r - t).abs() > 4.0 * self.tol && far <= (r - t).abs() + self.tol;
        }
        if far > 0.01 * self.tol {
            return false;
        }
        // Both radii along the first axis, over the heights the faces share.
        let (Some(x), Some(y)) = (self.hull(a), self.hull(b)) else { return false };
        let (i, j) = (x.extent(p.z), y.extent(p.z));
        let base = dot(p.o, p.z);
        let (l, h) = (i.0.max(j.0), i.1.min(j.1));
        let ra = [l, h].map(|h| r + s * (h - base));
        let rb = [l, h].map(|h| t + u * (c * (h - base) - dot(o, q.z)));
        if ra[0] * ra[1] < 0.0 || rb[0] * rb[1] < 0.0 {
            return false;
        }
        let d = [ra[0].abs() - rb[0].abs(), ra[1].abs() - rb[1].abs()];
        let (lo, hi) = (d[0].min(d[1]), d[0].max(d[1]));
        lo >= -self.tol && hi > 4.0 * self.tol || hi <= self.tol && lo < -4.0 * self.tol
    }
}
