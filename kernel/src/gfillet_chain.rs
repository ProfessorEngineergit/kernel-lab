//! Edge blends in general position: runs of edges that continue one another tangentially, and ends
//! where the blend meets several faces, eats short edges, or runs into a wall.
//!
//! A run is a chain of segments. Each segment has a constant section: a straight edge between two
//! planes (a cylinder, or a plane for a chamfer) or a circular edge between two coaxial surfaces of
//! revolution with straight sections (a torus, or a cone). A segment maps space to (along, section):
//! the length along the edge and the point in the plane across it. Everything the blend does is
//! simple there: the two contact points, the ball's centre, and the removed corner between them.
//!
//! The run is continued over a vertex as OCCT does it: onto an edge in the same direction when
//! every other edge at the vertex is smooth. Neighbouring segments share the section at the vertex.
//!
//! At an open end the blend's boundary is walked from one contact line to the other through the
//! faces around the vertex. Each edge met on the way is cut where it crosses the blend surface;
//! edges lying wholly in the removed corner go. Where the blend runs into a wall (a face that does
//! not reach the second contact line) the wall is extended to it.

use crate::gbool::{local2, Use};
use crate::gbrep::*;
use crate::gfillet_sweep::{Host, Sweep, roll};
use crate::geom::*;
use std::f64::consts::{PI, TAU};
use tight::{Crease, Fit};

pub(crate) mod failed;
mod about;
mod body;
mod crease;
mod free;
mod meet;
mod oblique;
mod over;
mod round;
mod shape;
mod lean;
mod still;
mod tight;
mod tool;
mod vary;
mod with;

type R<T> = Result<T, String>;

fn dbg_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_DEBUG_BLEND").is_some())
}

fn d2(a: P2, b: P2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn s2(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn m2(a: P2, b: P2, k: f64) -> P2 {
    [a[0] + b[0] * k, a[1] + b[1] * k]
}

fn unit2(a: P2) -> P2 {
    let l = a[0].hypot(a[1]);
    [a[0] / l, a[1] / l]
}

fn cr2(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

/// The path of a segment: a straight edge, or an arc about an axis.
#[derive(Clone, Debug)]
enum Path {
    /// Start, direction, section axes.
    Line { p: P3, d: P3, x: P3, y: P3 },
    /// Frame at the arc's centre (x to the start, turning to y), the edge's radius.
    Arc { ax: Ax, r: f64 },
}

/// One segment of a run.
#[derive(Clone, Debug)]
struct Seg {
    e: usize,
    /// The run goes along the edge's curve.
    fwd: bool,
    /// The edge was picked (not reached by continuation).
    picked: bool,
    /// The faces to the left and right of the run (seen from outside).
    f: [usize; 2],
    v: [usize; 2],
    path: Path,
    len: f64,
    /// In the section (the edge at the origin): directions into the two faces, the contact points'
    /// distances from the edge (a chamfer's legs) and the larger of them, the ball's centre (fillet),
    /// half the angle between the faces.
    d: [P2; 2],
    legs: [f64; 2],
    t: f64,
    c: P2,
    half: f64,
    size: f64,
    fillet: bool,
    /// The lengths between which the blend runs along the segment: its ends, unless a joint moves.
    span: [f64; 2],
    /// A changing section (then the rest above holds at the start only).
    sweep: Option<Box<Sweep>>,
    /// An edge or faces of any other kind: the blend is found point by point, its surface (`sweep`)
    /// once the joints are known.
    bent: bool,
    free: Option<Box<free::Free>>,
    /// A piece of the next or previous segment's edge, not an edge of its own.
    part: bool,
    /// The ball rolls on the rim of a hole here, not on the face.
    rim: Option<Rim>,
    /// Meets the next segment there at a sharp corner.
    mitre: [bool; 2],
    /// Goes on into the next segment there but for a turn too slight for a mitre.
    loose: [bool; 2],
    /// The run ends there at a wall.
    open: [bool; 2],
    /// Where it meets it, if one of the two has a changing section.
    joint: [Option<crease::Joint>; 2],
    /// The radii at the segment's start and end, linear between them.
    taper: Option<[f64; 2]>,
    /// The size along the segment, where it changes otherwise (shape.rs).
    law: Option<shape::Law>,
    /// The least size anywhere on a run whose size changes: all its pieces follow the edge equally closely.
    least: Option<f64>,
    /// The shape of a round's section.
    style: Style,
    /// The end where the two faces become one: the blend runs out in a point there.
    fade: Option<usize>,
    /// The ball stands still and touches this one of the faces in a point (still.rs).
    tip: Option<usize>,
    /// It stands still (still.rs).
    still: bool,
    /// The blend ends in a tip over a leaning corner narrower than the ball (lean.rs).
    over: Option<Box<lean::Tip>>,
}

/// A piece of a hole's rim that takes a contact line's place.
#[derive(Clone, Debug)]
struct Rim {
    /// Which face has the hole.
    side: usize,
    e: usize,
    /// The rim edge runs with the blend.
    along: bool,
    /// Its vertices in the order of the run.
    v: [usize; 2],
    /// On the first piece of a rim: the rest of the hole's boundary, as the face's wire has it.
    rest: Vec<(usize, bool)>,
}

impl Seg {
    /// The contact point on face i at an end of the segment.
    fn end_point(&self, end: usize, i: usize) -> P3 {
        match &self.sweep {
            Some(w) => w.ends[end][i],
            None => self.point(self.span[end], self.contact(i)),
        }
    }
    /// The section between two contact points at an end.
    fn end_section(&self, end: usize) -> (Curve, f64, f64) {
        let Some(w) = &self.sweep else { return self.section(self.span[end], 0.0, 1.0) };
        if let Some(c) = self.free.as_ref().and_then(|b| b.styled(end)) {
            return c;
        }
        let [p, q] = w.ends[end];
        match w.mid[end] {
            None => (Curve::Line { p, d: unit(sub(q, p)) }, 0.0, dist(p, q)),
            Some(c) => {
                let x = unit(sub(p, c));
                let y1 = sub(q, c);
                let y = unit(sub(y1, mul(x, dot(y1, x))));
                (Curve::Circle { ax: Ax { o: c, z: cross(x, y), x, y }, r: if self.taper.is_some() || self.law.is_some() { dist(p, c) } else { self.size } }, 0.0, dot(y1, y).atan2(dot(y1, x)))
            }
        }
    }
    /// Points of the section between the contacts at an end.
    fn section_points(&self, end: usize) -> Option<[P3; 3]> {
        match &self.free {
            Some(b) => b.section_points(end),
            None => Some([0.25, 0.5, 0.75].map(|f| self.point(self.span[end], self.on_blend(f)))),
        }
    }
    fn point(&self, a: f64, q: P2) -> P3 {
        match &self.path {
            Path::Line { p, d, x, y } => add(madd(*p, *d, a), add(mul(*x, q[0]), mul(*y, q[1]))),
            Path::Arc { ax, r } => {
                let (s, c) = (a / r).sin_cos();
                let e = add(mul(ax.x, c), mul(ax.y, s));
                add(ax.o, add(mul(e, r + q[0]), mul(ax.z, q[1])))
            }
        }
    }
    /// (along, section point) of p. On an arc the length is taken nearest the arc's middle.
    fn coords(&self, p: P3) -> (f64, P2) {
        match &self.path {
            Path::Line { p: o, d, x, y } => {
                let q = sub(p, *o);
                (dot(q, *d), [dot(q, *x), dot(q, *y)])
            }
            Path::Arc { ax, r } => {
                let q = ax.local(p);
                let mid = 0.5 * self.len / r;
                let a = q[1].atan2(q[0]);
                let a = a + TAU * ((mid - a) / TAU).round();
                (a * r, [q[0].hypot(q[1]) - r, q[2]])
            }
        }
    }
    fn contact(&self, i: usize) -> P2 {
        [self.d[i][0] * self.legs[i], self.d[i][1] * self.legs[i]]
    }
    /// Offset of a section point across contact line i: negative towards the edge.
    fn across(&self, i: usize, q: P2) -> f64 {
        d2(q, self.d[i]) - self.legs[i]
    }
    /// Signed distance to the blend surface in the section, positive in the removed corner.
    fn beyond(&self, q: P2) -> f64 {
        if self.fillet {
            let w = s2(q, self.c);
            if self.styled() {
                // Seen from the ball's centre; beside the contacts the ball itself goes on.
                let f = self.turn(q);
                let l = if (0.0..=1.0).contains(&f) { let p = s2(self.on_blend(self.turned(f)), self.c); p[0].hypot(p[1]) } else { self.size };
                return w[0].hypot(w[1]) - l;
            }
            w[0].hypot(w[1]) - self.size
        } else {
            // Outward: from the chord to the edge.
            let (a, b) = (self.contact(0), self.contact(1));
            let n = [b[1] - a[1], a[0] - b[0]];
            let l = n[0].hypot(n[1]);
            let s = if d2(n, a) > 0.0 { -1.0 } else { 1.0 };
            s * d2(s2(q, a), n) / l
        }
    }
    /// Position across the blend: 0 at the first contact, 1 at the second.
    fn phi(&self, q: P2) -> f64 {
        let (a, b) = (self.contact(0), self.contact(1));
        if self.fillet {
            let f = self.turn(q);
            if self.styled() { self.turned(f) } else { f }
        } else {
            let e = s2(b, a);
            d2(s2(q, a), e) / d2(e, e)
        }
    }
    fn on_blend(&self, f: f64) -> P2 {
        let (a, b) = (self.contact(0), self.contact(1));
        if self.styled() && (0.0..=1.0).contains(&f) {
            let p = shape::point(&self.poles(), f);
            return [p[0], p[1]];
        }
        if self.fillet {
            let (u, v) = (s2(a, self.c), s2(b, self.c));
            let full = cr2(u, v).atan2(d2(u, v));
            let (s, c) = (full * f).sin_cos();
            [self.c[0] + u[0] * c - u[1] * s, self.c[1] + u[0] * s + u[1] * c]
        } else {
            m2(a, s2(b, a), f)
        }
    }
    /// Whether the section is another curve than the ball's arc.
    fn styled(&self) -> bool {
        self.fillet && self.style != Style::Ball
    }
    /// The angle of q about the ball's centre, 0 at the first contact, 1 at the second.
    fn turn(&self, q: P2) -> f64 {
        let (u, v, w) = (s2(self.contact(0), self.c), s2(self.contact(1), self.c), s2(q, self.c));
        let full = cr2(u, v).atan2(d2(u, v));
        cr2(u, w).atan2(d2(u, w)) / full
    }
    /// The position on the section at that angle: from the ball's centre each is seen once.
    fn turned(&self, f: f64) -> f64 {
        if !(f > 0.0 && f < 1.0) {
            return f;
        }
        let p = self.poles();
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            let q = shape::point(&p, m);
            if self.turn([q[0], q[1]]) < f { lo = m } else { hi = m }
        }
        0.5 * (lo + hi)
    }
    /// The section's poles, in its own plane (both faces are straight there).
    fn poles(&self) -> Vec<[f64; 4]> {
        let flat = |q: P2| [q[0], q[1], 0.0];
        let c = [0, 1].map(|i| self.contact(i));
        let n = c.map(|q| flat(unit2(s2(q, self.c))));
        shape::poles(self.style, c.map(flat), [0.0; 3], self.half.sin(), n, [0.0; 2])
    }
    /// Those at length a in space.
    fn poles_at(&self, a: f64) -> Vec<[f64; 4]> {
        self.poles().into_iter().map(|p| { let q = self.point(a, [p[0] / p[3], p[1] / p[3]]); crate::gfillet_sweep::hom(q, p[3]) }).collect()
    }
    /// Coordinates in the two in-face directions: both positive between the faces.
    fn wedge(&self, q: P2) -> P2 {
        let k = cr2(self.d[0], self.d[1]);
        [cr2(q, self.d[1]) / k, cr2(self.d[0], q) / k]
    }
    /// In the removed corner, with margin e (positive: inside by e).
    fn in_corner(&self, q: P2, e: f64) -> bool {
        let w = self.wedge(q);
        let s = (2.0 * self.half).sin();
        w[0] * s > e && w[1] * s > e && self.beyond(q) > e && self.across(0, q) < 0.0 && self.across(1, q) < 0.0
    }
    fn dir_at(&self, a: f64) -> P3 {
        match &self.path {
            Path::Line { d, .. } => *d,
            Path::Arc { ax, r } => {
                let (s, c) = (a / r).sin_cos();
                add(mul(ax.x, -s), mul(ax.y, c))
            }
        }
    }
    /// Section vector in space at length a.
    fn vec_at(&self, a: f64, w: P2) -> P3 {
        match &self.path {
            Path::Line { x, y, .. } => add(mul(*x, w[0]), mul(*y, w[1])),
            Path::Arc { ax, r } => {
                let (s, c) = (a / r).sin_cos();
                add(mul(add(mul(ax.x, c), mul(ax.y, s)), w[0]), mul(ax.z, w[1]))
            }
        }
    }
    /// The curve of constant section point q from length a to b, with its parameter range.
    fn along(&self, q: P2, a: f64, b: f64) -> (Curve, f64, f64) {
        match &self.path {
            Path::Line { d, .. } => (Curve::Line { p: self.point(a, q), d: *d }, 0.0, b - a),
            Path::Arc { ax, r } => (Curve::Circle { ax: Ax { o: madd(ax.o, ax.z, q[1]), ..*ax }, r: r + q[0] }, a / r, b / r),
        }
    }
    /// The section of the blend at length a, from position f0 to f1.
    fn section(&self, a: f64, f0: f64, f1: f64) -> (Curve, f64, f64) {
        let (p0, p1) = (self.on_blend(f0), self.on_blend(f1));
        if !self.fillet {
            let (p, q) = (self.point(a, p0), self.point(a, p1));
            return (Curve::Line { p, d: unit(sub(q, p)) }, 0.0, dist(p, q));
        }
        if self.styled() {
            return shape::curve(&self.poles_at(a), f0, f1);
        }
        let c = self.point(a, self.c);
        let x = unit(self.vec_at(a, s2(p0, self.c)));
        let y1 = self.vec_at(a, s2(p1, self.c));
        let y = unit(sub(y1, mul(x, dot(y1, x))));
        let ang = dot(y1, y).atan2(dot(y1, x));
        (Curve::Circle { ax: Ax { o: c, z: cross(x, y), x, y }, r: self.size }, 0.0, ang)
    }
    /// The blend surface, whether its face is reversed, and parameters near the middle of the face
    /// (away from the surface's seams).
    fn surface(&self) -> R<(Surface, bool, P2)> {
        if let Some(w) = &self.sweep {
            let tm = 0.5 * (w.t[0] + w.t[1]);
            let mid = match (&w.surf, self.tip) {
                (Surface::Nurbs(_) | Surface::Revolution(..), _) | (_, Some(_)) => [tm, 0.5],
                // Of closed forms by the point between the contacts.
                (s, None) => s.invert(mul(add(w.lines[0].at(tm), w.lines[1].at(tm)), 0.5), None),
            };
            return Ok((w.surf.clone(), w.rev, mid));
        }
        if self.styled() {
            return self.styled_surface();
        }
        let mid = self.on_blend(0.5);
        match (&self.path, self.fillet) {
            (Path::Line { d, .. }, true) => {
                let x = unit(self.vec_at(0.0, s2(self.contact(0), self.c)));
                let y1 = self.vec_at(0.0, s2(self.contact(1), self.c));
                let y = unit(sub(y1, mul(x, dot(y1, x))));
                let ax = Ax { o: self.point(0.0, self.c), z: cross(x, y), x, y };
                debug_assert!(dot(ax.z, *d).abs() > 0.99);
                let s = Surface::Cyl(ax, self.size);
                let uv = [0.5 * (PI - 2.0 * self.half), 0.0];
                Ok((s, false, uv))
            }
            (Path::Line { d, .. }, false) => {
                let q0 = self.point(0.0, self.contact(0));
                let x = unit(sub(self.point(0.0, self.contact(1)), q0));
                let ax = Ax { o: q0, z: cross(x, *d), x, y: *d };
                let rev = dot(ax.z, sub(self.point(0.0, [0.0; 2]), q0)) < 0.0;
                Ok((Surface::Plane(ax), rev, [0.0; 2]))
            }
            (Path::Arc { ax, r }, _) => {
                // The seam opposite the arc's middle.
                let am = 0.5 * self.len / r;
                let e = add(mul(ax.x, am.cos()), mul(ax.y, am.sin()));
                let x = mul(e, -1.0);
                let y = cross(ax.z, x);
                if self.fillet {
                    let major = r + self.c[0];
                    if major <= 1e-5 * self.size && self.before_axis() {
                        return Ok(self.revolved([0.0, 1.0]));
                    }
                    if major <= if spindles() { 1e-5 * self.size } else { self.size * (1.0 + 1e-6) } {
                        return Err("blend: the ball does not fit round a curved edge".into());
                    }
                    let fr = Ax { o: madd(ax.o, ax.z, self.c[1]), z: ax.z, x, y };
                    let w = s2(mid, self.c);
                    Ok((Surface::Torus(fr, major, self.size), false, [PI, w[1].atan2(w[0])]))
                } else {
                    let (a, b) = (self.contact(0), self.contact(1));
                    let (a, b) = if b[1] > a[1] { (a, b) } else { (b, a) };
                    if b[1] - a[1] < 1e-6 * self.size {
                        return Err("blend: a chamfer of a curved edge flat across the axis".into());
                    }
                    let ang = (b[0] - a[0]).atan2(b[1] - a[1]);
                    let fr = Ax { o: madd(ax.o, ax.z, a[1]), z: ax.z, x, y };
                    if (r + a[0]).min(r + b[0]) <= 1e-6 * self.size {
                        return Err("blend: a chamfer reaches the axis of a curved edge".into());
                    }
                    let s = Surface::Cone(fr, r + a[0], ang);
                    let out = self.vec_at(0.5 * self.len, [-mid[0], -mid[1]]);
                    let uv = s.invert(self.point(0.5 * self.len, mid), Some([PI, 0.0]));
                    let rev = dot(s.normal(uv[0], uv[1]), out) < 0.0;
                    Ok((s, rev, uv))
                }
            }
        }
    }
    /// The surface of any other section: drawn along the edge, or turned about its axis.
    fn styled_surface(&self) -> R<(Surface, bool, P2)> {
        let (surf, uv, a) = match &self.path {
            Path::Line { d, .. } => (Surface::Extrusion(Box::new(shape::curve(&self.poles_at(0.0), 0.0, 1.0).0), *d), [0.5, 0.5 * self.len], 0.5 * self.len),
            Path::Arc { ax, r } => {
                if (0..2).any(|i| r + self.contact(i)[0] <= 1e-6 * self.size) {
                    return Err("blend: the ball does not fit round a curved edge".into());
                }
                // The seam opposite the arc's middle.
                let from = 0.5 * self.len - PI * r;
                (Surface::Revolution(Box::new(shape::curve(&self.poles_at(from), 0.0, 1.0).0), ax.o, ax.z), [PI, 0.5], 0.5 * self.len)
            }
        };
        let rev = dot(surf.normal(uv[0], uv[1]), sub(surf.at(uv[0], uv[1]), self.point(a, self.c))) < 0.0;
        Ok((surf, rev, uv))
    }
    /// A torus whose tube reaches over its axis is no surface other programs read: its part as a
    /// rational spline (exact), with parameters near the middle.
    fn spindle(&self) -> Option<(Surface, bool, P2)> {
        let (Path::Arc { r, .. }, true, None) = (&self.path, self.fillet && !self.styled(), &self.sweep) else { return None };
        if r + self.c[0] > self.size * (1.0 + 1e-6) {
            return None;
        }
        Some(self.revolved([0.0, 1.0]))
    }
    /// Whether both contacts lie clear before the axis they go round: then all between them does.
    fn before_axis(&self) -> bool {
        let Path::Arc { r, .. } = &self.path else { return false };
        spindles() && !crate::budget::env_on!("BZK_NO_BLEND_BEHIND_AXIS") && (0..2).all(|i| r + self.contact(i)[0] > 1e-3 * self.size)
    }
    /// A ball's blend round an arc, between two positions across.
    fn revolved(&self, [f0, f1]: [f64; 2]) -> (Surface, bool, P2) {
        let Path::Arc { ax, r } = &self.path else { unreachable!() };
        let (a, b, c) = (self.on_blend(f0), self.on_blend(f1), self.c);
        // The section: its ends, where their tangents meet (the edge), the weight.
        let u = unit2(s2(a, c));
        let v = unit2(s2(b, c));
        let w = (0.5 * (1.0 + d2(u, v))).sqrt();
        let m = m2(c, [u[0] + v[0], u[1] + v[1]], 0.5 * self.size / (w * w));
        let pieces = (self.len / r / (0.5 * PI) - 1e-9).ceil().max(1.0) as usize;
        let h = 0.5 * self.len / r / pieces as f64;
        let mut pw = Vec::new();
        for k in 0..=2 * pieces {
            let (s, co) = (k as f64 * h).sin_cos();
            let wu = if k % 2 == 1 { h.cos() } else { 1.0 };
            let e = mul(add(mul(ax.x, co), mul(ax.y, s)), 1.0 / wu);
            for (q, wv) in [(a, 1.0), (m, w), (b, 1.0)] {
                // A tip on the axis exactly.
                let rho = if (r + q[0]).abs() < 1e-12 * r { 0.0 } else { r + q[0] };
                let p = add(madd(ax.o, ax.z, q[1]), mul(e, rho));
                let w = wu * wv;
                pw.push([p[0] * w, p[1] * w, p[2] * w, w]);
            }
        }
        let k: Vec<f64> = (0..=pieces).map(|k| k as f64).collect();
        let mu: Vec<usize> = (0..=pieces).map(|k| if k == 0 || k == pieces { 3 } else { 2 }).collect();
        let surf = Surface::Nurbs(Shared::new(NurbsS::new(Knots::from_mults(2, &k, &mu), Knots::from_mults(2, &[0.0, 1.0], &[3, 3]), pw, true, 0.0)));
        let uv = [0.5 * pieces as f64, 0.5];
        let p = self.point(0.5 * self.len, c);
        let rev = dot(surf.normal(uv[0], uv[1]), sub(surf.at(uv[0], uv[1]), p)) < 0.0;
        (surf, rev, uv)
    }
    /// Area of the section's removed corner.
    fn corner_area(&self) -> f64 {
        if self.styled() {
            let p: Vec<P2> = (0..=64).map(|k| self.on_blend(k as f64 / 64.0)).collect();
            0.5 * p.windows(2).map(|w| cr2(w[0], w[1])).sum::<f64>().abs()
        } else if self.fillet {
            self.size * self.size * (1.0 / self.half.tan() - (0.5 * PI - self.half))
        } else {
            0.5 * self.legs[0] * self.legs[1] * (2.0 * self.half).sin()
        }
    }
}

#[derive(Clone)]
struct Ctx {
    g: GBrep,
    fillet: bool,
    size: f64,
    scale: f64,
    tol: f64,
    /// Blend faces made by earlier runs of the call: walks do not enter them.
    made: Vec<usize>,
    /// Faces whose wires changed.
    touched: Vec<usize>,
    /// Edges made or trimmed.
    fresh: Vec<usize>,
    /// Vertices where three runs end.
    corners: Vec<meet::Corner>,
    /// A chamfer with two legs.
    legs: Option<Legs>,
    /// Whole circles that were divided: their arcs.
    opened: Vec<[usize; 3]>,
}

fn uses_of(g: &GBrep, e: usize) -> Vec<(usize, usize, usize, bool)> {
    let mut v = Vec::new();
    for (fi, f) in g.faces.iter().enumerate() {
        for (wi, w) in f.wires.iter().enumerate() {
            for (k, &(x, fw)) in w.iter().enumerate() {
                if x == e {
                    v.push((fi, wi, k, fw));
                }
            }
        }
    }
    v
}

fn at_vertex(g: &GBrep, live: &[bool], v: usize) -> Vec<usize> {
    (0..g.edges.len()).filter(|&x| live[x] && (g.edges[x].v0 == v || g.edges[x].v1 == v)).collect()
}

fn live_edges(g: &GBrep) -> Vec<bool> {
    let mut l = vec![false; g.edges.len()];
    for &(e, _) in g.faces.iter().flat_map(|f| f.wires.iter().flatten()) {
        l[e] = true;
    }
    l
}

/// Outward unit normal of face f at p.
pub(crate) fn out_n(g: &GBrep, f: usize, p: P3) -> Option<P3> {
    let fc = &g.faces[f];
    let uv = fc.surf.invert(p, None);
    let n = fc.surf.normal(uv[0], uv[1]);
    let l = len(n);
    (l > 0.0 && l.is_finite()).then(|| mul(n, if fc.rev { -1.0 / l } else { 1.0 / l }))
}

/// An edge between two faces that meet at an angle below `tol` there (checked at an end and inside).
fn smooth(g: &GBrep, e: usize, v: usize, tol: f64) -> bool {
    let u = uses_of(g, e);
    if u.len() != 2 {
        return false;
    }
    if u[0].0 == u[1].0 {
        return true; // a seam
    }
    let Some(c) = &g.edges[e].curve else { return true };
    let (t0, t1) = (g.edges[e].t0, g.edges[e].t1);
    [g.verts[v].p, c.at(0.5 * (t0 + t1))].iter().all(|&p| match (out_n(g, u[0].0, p), out_n(g, u[1].0, p)) {
        (Some(a), Some(b)) => len(cross(a, b)) < tol && dot(a, b) > 0.0,
        _ => false,
    })
}

/// Unit tangent of edge e at its end v, pointing away from v.
fn away(g: &GBrep, e: usize, v: usize) -> Option<P3> {
    let ed = &g.edges[e];
    let c = ed.curve.as_ref()?;
    let (t, s) = if ed.v0 == v { (ed.t0, 1.0) } else { (ed.t1, -1.0) };
    let d = c.d1(t).1;
    let l = len(d);
    (l > 0.0).then(|| mul(d, s / l))
}

/// Whether runs go on over turns of up to 0.1 rad now.
fn is_wide() -> bool {
    WIDE.with(|w| w.get())
}

thread_local! {
    /// Runs go on over turns of up to 0.1 rad, as OCCT's do.
    static WIDE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether bevels are not parted where their contact runs over a face's seam.
fn unparted() -> bool {
    UNPARTED.with(|x| x.get()) || crate::budget::env_on!("BZK_NO_CHAMFER_SEAM")
}

thread_local! {
    static UNPARTED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Runs f with bevels in one piece over the seams of faces.
pub(crate) fn in_one<T>(f: impl FnOnce() -> T) -> T {
    let was = UNPARTED.with(|x| x.replace(true));
    let r = f();
    UNPARTED.with(|x| x.set(was));
    r
}

/// Runs f with runs that go on over turns of up to 0.1 rad.
pub(crate) fn wide<T>(f: impl FnOnce() -> T) -> T {
    WIDE.with(|w| w.set(true));
    let r = f();
    WIDE.with(|w| w.set(false));
    r
}

/// The edges a blend of the given ones goes on over, where they go on smoothly.
pub(crate) fn onward(g: &GBrep, edges: &[usize]) -> Vec<usize> {
    let live = live_edges(g);
    let mut r = edges.to_vec();
    for &e0 in edges {
        for v0 in [g.edges[e0].v0, g.edges[e0].v1] {
            let (mut e, mut v) = (e0, v0);
            while let Ok(Some((n, _))) = next_edge(g, &live, e, v) {
                if r.contains(&n) {
                    break;
                }
                r.push(n);
                (e, v) = (n, if g.edges[n].v0 == v { g.edges[n].v1 } else { g.edges[n].v0 });
            }
        }
    }
    r
}

/// The edges with those they go on in without a turn where the faces on one side are one and those on the other
/// go over smoothly at the vertex, though they part below it: the rim of a loft from a square to a circle.
pub(crate) fn round_rim(g: &GBrep, edges: &[usize]) -> Vec<usize> {
    let live = live_edges(g);
    let mut r = edges.to_vec();
    let mut k = 0;
    while k < r.len() {
        let e = r[k];
        k += 1;
        for v in [g.edges[e].v0, g.edges[e].v1] {
            let (at, Some(d)) = (at_vertex(g, &live, v), away(g, e, v)) else { continue };
            let faces = |x: usize| uses_of(g, x).iter().map(|u| u.0).collect::<Vec<_>>();
            let own = faces(e);
            let on = |x: usize| x != e && away(g, x, v).is_some_and(|a| dot(a, d) < 0.0 && len(cross(a, d)) < 1e-5) && faces(x).iter().filter(|f| own.contains(f)).count() == 1;
            let next: Vec<usize> = at.iter().copied().filter(|&x| on(x)).collect();
            let &[x] = &next[..] else { continue };
            let &[a, b] = &at.iter().find(|&&y| y != e && y != x).map_or(Vec::new(), |&y| faces(y))[..] else { continue };
            let p = g.verts[v].p;
            let level = out_n(g, a, p).zip(out_n(g, b, p)).is_some_and(|(m, n)| dot(m, n) > 0.0 && len(cross(m, n)) < 1e-4);
            if at.len() == 3 && a != b && level && !r.contains(&x) {
                r.push(x);
            }
        }
    }
    r
}

thread_local! {
    /// The middles of edges that a run does not go on to.
    static BOUND: std::cell::RefCell<Vec<P3>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// What f makes while runs end before the edges with these middles.
pub(crate) fn ending_before<T>(middles: Vec<P3>, f: impl FnOnce() -> T) -> T {
    let old = BOUND.with(|b| b.replace(middles));
    let r = f();
    BOUND.with(|b| b.replace(old));
    r
}

/// The edge that continues e beyond v: in the same direction, every other edge there smooth. And whether it
/// turns off slightly: then the two blends meet in a mitre.
fn next_edge(g: &GBrep, live: &[bool], e: usize, v: usize) -> R<Option<(usize, bool)>> {
    let Some(d) = away(g, e, v) else { return Ok(None) };
    let at = at_vertex(g, live, v);
    // OCCT continues over turns of up to 0.1 rad, of the edges as of the faces beside them. Here an edge
    // that turns by more than 0.08 degrees starts something new, and the run ends before it.
    let wide = WIDE.with(|w| w.get());
    let (near, flat) = if slight_turns() && !wide { (1.4e-3f64, 1.4e-2) } else { (0.1f64.sin(), 0.1f64.sin()) };
    let next: Vec<usize> = at.iter().copied().filter(|&x| x != e && away(g, x, v).is_some_and(|a| dot(a, d) < 0.0 && len(cross(a, d)) < near)).collect();
    let next: Vec<usize> = next.into_iter().filter(|&x| !smooth(g, x, v, 1e-2) && at.iter().all(|&y| y == e || y == x || smooth(g, y, v, flat))).collect();
    match next[..] {
        [] => Ok(None),
        [x] if crate::gfillet::mark(g, x).is_some_and(|(p, _)| BOUND.with(|b| b.borrow().iter().any(|q| dist(*q, p) < 1e-6))) => Ok(None),
        [x] => {
            let a = away(g, x, v).unwrap();
            if dbg_on() && len(cross(a, d)) > 1e-5 {
                eprintln!("edge {e} to {x} at v{v}: turn {:e}", len(cross(a, d)));
            }
            let turn = len(cross(a, d)) > 1e-5;
            if turn && (at.len() != 3 || !slight_turns()) || at.iter().any(|&y| y != e && y != x && !smooth(g, y, v, if wide { flat } else { flat.min(1.4e-2) })) {
                if dbg_on() {
                    self::Ctx::show_at(g, v);
                }
                return Err("blend: an edge continues with a slight turn".into());
            }
            Ok(Some((x, turn)))
        }
        _ => Err("blend: a run of edges branches".into()),
    }
}

/// A B-spline edge that is a straight segment (all poles on the line between its ends, in order).
fn straight(c: &Curve, p: P3, q: P3, tol: f64) -> bool {
    match c {
        Curve::Line { .. } => true,
        Curve::Nurbs(n) => {
            let d = unit(sub(q, p));
            (0..n.pw.len()).all(|i| {
                let w = sub(n.pole(i).0, p);
                len(sub(w, mul(d, dot(w, d)))) < tol
            })
        }
        _ => false,
    }
}

impl Ctx {
    fn vert(&mut self, p: P3, tol: f64) -> usize {
        self.g.verts.push(GVert { p, tol: tol.max(self.tol) });
        self.g.verts.len() - 1
    }
    fn edge(&mut self, c: (Curve, f64, f64), v0: usize, v1: usize) -> usize {
        self.g.edges.push(GEdge { curve: Some(c.0), t0: c.1, t1: c.2, v0, v1, tol: self.tol, pcs: Vec::new().into() });
        self.fresh.push(self.g.edges.len() - 1);
        self.g.edges.len() - 1
    }

    /// The segment of edge e, the run entering at vertex `from`.
    fn seg(&self, e: usize, from: usize, picked: bool) -> R<Seg> {
        let g = &self.g;
        let ed = &g.edges[e];
        if ed.v0 == ed.v1 {
            return Err("blend: a closed edge in a run".into());
        }
        let c = ed.curve.as_ref().ok_or("blend: an edge without a curve")?;
        let fwd = ed.v0 == from;
        let (va, vb) = if fwd { (ed.v0, ed.v1) } else { (ed.v1, ed.v0) };
        let (pa, pb) = (g.verts[va].p, g.verts[vb].p);
        let us = uses_of(g, e);
        if us.len() != 2 || us[0].0 == us[1].0 {
            return Err("blend: the edge is not between two faces".into());
        }
        let left = |u: &(usize, usize, usize, bool)| (u.3 != g.faces[u.0].rev) == fwd;
        let (a, b) = if left(&us[0]) { (us[0], us[1]) } else { (us[1], us[0]) };
        if !left(&a) || left(&b) {
            return Err("blend: the faces at the edge are not oriented alike".into());
        }
        let f = [a.0, b.0];
        let mut bent = false;
        let (path, sl, tan) = match c {
            // On the curve itself: the vertices may lie off it by their tolerance.
            Curve::Line { .. } | Curve::Nurbs(_) if straight(c, c.at(ed.t0), c.at(ed.t1), self.tol) => {
                let (qa, qb) = if fwd { (c.at(ed.t0), c.at(ed.t1)) } else { (c.at(ed.t1), c.at(ed.t0)) };
                let d = unit(sub(qb, qa));
                let ax = Ax::new(qa, d, None);
                (Path::Line { p: qa, d, x: ax.x, y: ax.y }, dist(qa, qb), d)
            }
            Curve::Circle { ax, r } => {
                let z = if fwd { ax.z } else { mul(ax.z, -1.0) };
                let x = unit(sub(sub(pa, ax.o), mul(z, dot(sub(pa, ax.o), z))));
                let fr = Ax { o: ax.o, z, x, y: cross(z, x) };
                (Path::Arc { ax: fr, r: *r }, r * (ed.t1 - ed.t0).abs(), fr.y)
            }
            // Plane and oblique cylinder: the edge is an ellipse, as such or as a fitted curve.
            Curve::Ellipse { .. } | Curve::Nurbs(_) if self.host_faces(f) => {
                let d = mul(unit(c.d1(if fwd { ed.t0 } else { ed.t1 }).1), if fwd { 1.0 } else { -1.0 });
                let ax = Ax::new(pa, d, None);
                (Path::Line { p: pa, d, x: ax.x, y: ax.y }, c.d1(0.5 * (ed.t0 + ed.t1)).1.iter().map(|x| x * x).sum::<f64>().sqrt() * (ed.t1 - ed.t0).abs(), d)
            }
            _ if free::on() => {
                bent = true;
                let t = if fwd { [ed.t0, ed.t1] } else { [ed.t1, ed.t0] };
                let d = mul(unit(c.d1(t[0]).1), if fwd { 1.0 } else { -1.0 });
                let ax = Ax::new(pa, d, None);
                let l = (0..64).map(|k| dist(c.at(t[0] + (t[1] - t[0]) * k as f64 / 64.0), c.at(t[0] + (t[1] - t[0]) * (k + 1) as f64 / 64.0))).sum();
                (Path::Line { p: pa, d, x: ax.x, y: ax.y }, l, d)
            }
            _ => {
                if dbg_on() {
                    eprintln!("edge {e} {} between {:?}", kind_c(c), f.map(|f| kind_s(&g.faces[f].surf)));
                }
                return Err("blend: a run over an edge that is neither straight nor circular".into());
            }
        };
        let oblique = !bent && !matches!(c, Curve::Line { .. } | Curve::Circle { .. }) && self.host_faces(f);
        let mut s = Seg { e, fwd, picked, f, v: [va, vb], path, len: sl, d: [[0.0; 2]; 2], legs: [0.0; 2], t: 0.0, c: [0.0; 2], half: 0.0, size: self.size, fillet: self.fillet, span: [0.0, sl], sweep: None, bent: false, free: None, part: false, rim: None, mitre: [false; 2], loose: [false; 2], open: [false; 2], joint: [None, None], taper: None, law: None, least: None, style: Style::Ball, fade: None, tip: None, still: false, over: None };
        s.bent = bent;
        // Straight sections: planes along a straight edge; planes across the axis and coaxial
        // cylinders and cones along an arc.
        for i in 0..2 {
            let ok = oblique || s.bent || match (&s.path, &g.faces[f[i]].surf) {
                (Path::Line { d, .. }, Surface::Plane(a)) => dot(*d, a.z).abs() * sl < 10.0 * self.tol,
                (Path::Arc { ax, .. }, Surface::Plane(a)) => len(cross(ax.z, a.z)) < 1e-7,
                (Path::Arc { ax, .. }, Surface::Cyl(a, _) | Surface::Cone(a, _, _)) => len(cross(ax.z, a.z)) < 1e-7 && len(cross(sub(ax.o, a.o), a.z)) < 10.0 * self.tol,
                _ => false,
            };
            if !ok && free::on() {
                s.bent = true;
                s.path = { let ax = Ax::new(pa, tan, None); Path::Line { p: pa, d: tan, x: ax.x, y: ax.y } };
            } else if !ok {
                if dbg_on() {
                    eprintln!("edge {e} face {}: {:?} path {:?} len {sl}", f[i], g.faces[f[i]].surf, s.path);
                }
                return Err("blend: a run over a face of another kind".into());
            }
        }
        let normals = |p: P3| -> R<[P3; 2]> { Ok([out_n(g, f[0], p).ok_or("blend: no normal at the edge")?, out_n(g, f[1], p).ok_or("blend: no normal at the edge")?]) };
        let (mut n, mut tan) = (normals(pa)?, tan);
        if s.bent && self.fillet && fades_on() {
            // An edge between two rounds that meet in a mitre, where these reach a common flat face.
            let one = |n: [P3; 2]| len(cross(n[0], n[1])) < 1e-6 && dot(n[0], n[1]) > 0.0;
            let m = normals(pb)?;
            if one(n) && !one(m) {
                s.fade = Some(0);
                n = m;
                tan = mul(unit(c.d1(if fwd { ed.t1 } else { ed.t0 }).1), if fwd { 1.0 } else { -1.0 });
                let ax = Ax::new(madd(pb, tan, -sl), tan, None);
                s.path = Path::Line { p: ax.o, d: tan, x: ax.x, y: ax.y };
            } else if one(m) && !one(n) {
                s.fade = Some(1);
            }
        }
        let dd = [cross(n[0], tan), cross(tan, n[1])];
        if dot(dd[0], n[1]) >= -1e-9 || dot(dd[1], n[0]) >= -1e-9 {
            if dbg_on() {
                eprintln!("edge {e} {} {pa:?} to {pb:?} between {:?} and {:?}, picked {picked}: sides {:e} {:e}", kind_c(c), g.faces[f[0]].surf, g.faces[f[1]].surf, dot(dd[0], n[1]), dot(dd[1], n[0]));
            }
            return Err("blend: the edge is not convex".into());
        }
        for i in 0..2 {
            let (x, y) = (s.vec_at(0.0, [1.0, 0.0]), s.vec_at(0.0, [0.0, 1.0]));
            let w = [dot(dd[i], x), dot(dd[i], y)];
            let l = w[0].hypot(w[1]);
            s.d[i] = [w[0] / l, w[1] / l];
        }
        s.half = 0.5 * d2(s.d[0], s.d[1]).clamp(-1.0, 1.0).acos();
        s.t = if s.fillet { s.size / s.half.tan() } else { s.size };
        s.legs = [s.t; 2];
        let b = [s.d[0][0] + s.d[1][0], s.d[0][1] + s.d[1][1]];
        let l = b[0].hypot(b[1]);
        s.c = [b[0] / l * s.size / s.half.sin(), b[1] / l * s.size / s.half.sin()];
        if (oblique || s.bent) && self.legs.is_some() {
            return Err("blend: a chamfer with two legs round a corner that is no arc".into());
        }
        if oblique {
            let h = self.host(&s)?;
            if (0..=8).any(|k| !h.holds(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0), 10.0 * self.tol.max(ed.tol))) {
                return Err("blend: an elliptical edge off its faces".into());
            }
            if let Some(w) = still::flat(g, &s, &h, 10.0 * self.tol) {
                s.tip = Some(h.plane);
                s.still = true;
                s.sweep = Some(Box::new(w));
                return Ok(s);
            }
            if let Some((w, tip)) = if !spindles() { None } else if self.fillet { lean::sweep(&h, pa, pb, tan, self.size, 0.1 * self.tol)? } else { lean::chamfer(&h, pa, pb, tan, self.size, 0.1 * self.tol)? } {
                s.over = Some(Box::new(tip));
                s.sweep = Some(Box::new(w));
                return Ok(s);
            }
            let w = if self.fillet { h.fillet(pa, pb, tan, self.size, 0.1 * self.tol, [None, None]) } else { h.chamfer_edge(pa, pb, tan, self.size, 0.1 * self.tol, None, None) };
            match w {
                Ok(w) => s.sweep = Some(Box::new(w)),
                // At a flat angle the closed form's sections run off; the ball itself is found.
                Err(e) if self.legs.is_some() || !free::on() || crate::budget::env_on!("BZK_NO_OBLIQUE_FREE") => return Err(e),
                Err(_) => s.bent = true,
            }
        }
        Ok(s)
    }

    /// A plane and a cylinder.
    fn host_faces(&self, f: [usize; 2]) -> bool {
        let k = |i: usize| match self.g.faces[f[i]].surf {
            Surface::Plane(_) => 0,
            Surface::Cyl(..) => 1,
            _ => 2,
        };
        k(0) + k(1) == 1
    }

    /// The plane and the oblique cylinder at a segment's edge.
    fn host(&self, s: &Seg) -> R<Host> {
        let g = &self.g;
        let fc = [&g.faces[s.f[0]], &g.faces[s.f[1]]];
        let plane = if matches!(fc[0].surf, Surface::Plane(_)) { 0 } else { 1 };
        match (&fc[plane].surf, &fc[1 - plane].surf) {
            (Surface::Plane(a), Surface::Cyl(c, r)) => {
                let n = mul(a.z, if fc[plane].rev { -1.0 } else { 1.0 });
                Ok(Host { plane, pax: *a, n, cax: *c, r: *r, side: if fc[1 - plane].rev { -1.0 } else { 1.0 } })
            }
            _ => Err("blend: a run over a face of another kind".into()),
        }
    }

    /// Moves the joints next to segments with a changing section to where the blends meet: the
    /// contact reaches the smooth edge between the side faces, which need not stand upright on the
    /// blended edge, before or behind the edges' common vertex.
    fn settle(&self, run: Vec<Seg>, closed: bool) -> R<Vec<Seg>> {
        let n = run.len();
        let mut run = run;
        // No chamfer of the special kind for an elliptical edge ends at a wall.
        if !self.fillet && !closed && free::on() {
            for k in [0, n - 1] {
                if run[k].sweep.take().is_some() {
                    run[k].bent = true;
                }
            }
        }
        // At a mitre with a curved edge the sections are found one by one.
        for k in 0..n {
            let j = (k + 1) % n;
            if (k + 1 < n || closed) && run[k].mitre[1] && crease::on() {
                for k in [k, j] {
                    if run[k].sweep.is_some() && !run[k].still {
                        run[k].sweep = None;
                        run[k].bent = true;
                    }
                }
            }
        }
        // Nor does a section in closed form go on in that of an arc.
        for k in (0..n).filter(|k| (k + 1 < n || closed) && free::on() && !crate::budget::env_on!("BZK_NO_OBLIQUE_FREE")) {
            let j = (k + 1) % n;
            let arc = |s: &Seg| s.sweep.is_none() && !s.bent && !matches!(s.path, Path::Line { .. });
            for (a, b) in [(k, j), (j, k)] {
                if arc(&run[a]) && closed_form(&run[b]) {
                    run[b].sweep = None;
                    run[b].bent = true;
                }
            }
        }
        for s in run.iter_mut().filter(|s| s.bent && s.law.is_none() && !s.styled() && !(crease::on() && s.mitre != [false; 2])) {
            if let Some(w) = still::sweep(&self.g, s, 10.0 * self.tol) {
                s.sweep = Some(Box::new(w));
                s.bent = false;
                s.still = true;
            }
        }
        if self.fillet && !closed {
            for (k, end) in [(0, 0), (n - 1, 1)] {
                let s = &mut run[k];
                if !s.still && s.sweep.is_some() && self.corners.iter().any(|c| c.v == s.v[end]) {
                    s.sweep = None;
                    s.bent = true;
                }
            }
        }
        if !closed {
            for (k, end) in [(0, 0), (n - 1, 1)] {
                run[k].open[end] = !self.corners.iter().any(|c| c.v == run[k].v[end]);
            }
        }
        // A straight edge's or an arc's chamfer is one section all along, unless its contact goes over to the next face before the
        // corner: a round notch through the rounded border of a plate (off: BZK_NO_CHAMFER_ARC_OVER).
        for k in 0..n {
            let j = (k + 1) % n;
            if self.fillet || (k + 1 == n && !closed) || run[k].bent == run[j].bent || crate::budget::env_on!("BZK_NO_CHAMFER_ARC_OVER") {
                continue;
            }
            let (c, o, end) = if run[j].bent { (k, j, 1) } else { (j, k, 0) };
            let s = &run[c];
            if s.sweep.is_none() && !s.styled() && s.law.is_none() && !s.mitre[end] && self.goes_over(s, &run[o], end) {
                run[c].bent = true;
            }
        }
        for s in run.iter_mut().filter(|s| s.bent) {
            s.free = Some(Box::new(free::Free::new(&self.g, s, self.scale)?));
        }
        if self.fillet && !closed {
            for (k, end) in [(0, 0), (n - 1, 1)] {
                if let Some(x) = self.to_corner(&run[k], end) {
                    run[k].free.as_mut().unwrap().t[end] = x?;
                }
            }
        }
        for k in 0..n {
            let j = (k + 1) % n;
            if (k + 1 < n || closed) && (run[k].bent || run[j].bent) {
                self.hand_over(&mut run, k, j)?;
            }
        }
        let mut out: Vec<Seg> = Vec::new();
        let mut before: Vec<Option<Seg>> = vec![None; n];
        let mut after: Vec<Option<Seg>> = vec![None; n];
        for k in 0..n {
            let j = (k + 1) % n;
            if !self.fillet && (k + 1 < n || closed) && run[k].bent && run[j].bent && !run[k].mitre[1] && !crate::budget::env_on!("BZK_NO_CHAMFER_BETWEEN") {
                match self.between(&mut run, k, j)? {
                    Some((q, true)) => before[j] = Some(q),
                    Some((q, false)) => after[k] = Some(q),
                    None => {}
                }
            }
            if (k + 1 == n && !closed) || run[k].bent || run[j].bent || run[k].sweep.is_some() == run[j].sweep.is_some() {
                continue;
            }
            if run[k].mitre[1] {
                return Err("blend: a mitre at a rounded corner".into());
            }
            // The segment of constant section and its end there.
            let (c, w, end) = if run[j].sweep.is_some() { (k, j, 1) } else { (j, k, 0) };
            let s = run[c].clone();
            if !matches!(s.path, Path::Line { .. }) {
                return Err("blend: an arc runs into a rounded corner of another kind".into());
            }
            let sw = run[w].sweep.as_ref().unwrap();
            if self.fillet {
                let a = s.coords(sw.mid[1 - end].unwrap()).0;
                run[c].span[end] = a;
                continue;
            }
            if run[w].over.is_some() {
                let i = 1 - self.host(&run[w])?.plane;
                let a = s.coords(sw.ends[1 - end][i]).0;
                run[c].span[end] = a;
                continue;
            }
            // Between the point where the chamfer's contact changes from the plane face to the
            // cylinder and the vertex the edge is straight but its section no longer constant.
            let h = self.host(&run[w])?;
            let i = 1 - h.plane;
            if s.f[h.plane] != run[w].f[h.plane] {
                return Err("blend: a rounded corner without a common face".into());
            }
            let live = live_edges(&self.g);
            let v = s.v[end];
            let x = Self::side_edge(&self.g, &live, v, s.f[i], run[w].f[i])?;
            let ed = &self.g.edges[x];
            let t = first_crossing(ed, v, s.t, &|p| s.across(i, s.coords(p).1), &|_| true).flatten().ok_or("blend: a joint does not lie on the edge between its faces")?;
            let a = s.coords(ed.curve.as_ref().unwrap().at(t)).0;
            let d = if end == 1 { s.len - a } else { a };
            if d > 0.5 * s.len {
                return Err("blend: a chamfer is too wide for a rounded corner".into());
            }
            if d.abs() < 10.0 * self.tol {
                run[c].span[end] = a;
                continue;
            }
            let Path::Line { p, d: dir, .. } = &s.path else { unreachable!() };
            if d < 0.0 {
                // Leaning outwards: round the first part of the corner the contact stays on the flat
                // side face.
                let q = &run[w];
                let Path::Line { d: tan, .. } = &q.path else { unreachable!() };
                let p = q.v.map(|v| self.g.verts[v].p);
                let e = 1 - end;
                let x = h.chamfer_from(p[0], p[1], *tan, self.size, e)?;
                let mut t = q.sweep.as_ref().unwrap().t;
                let mut tf = [t[e], x];
                t[e] = x;
                if e == 1 {
                    tf.swap(0, 1);
                }
                if t[1] - t[0] < 1e-3 {
                    return Err("blend: a chamfer is too wide for a rounded corner".into());
                }
                let n = out_n(&self.g, s.f[i], p[e]).ok_or("blend: no normal at the edge")?;
                let round = h.chamfer_edge(p[0], p[1], *tan, self.size, 0.1 * self.tol, Some(t), None)?;
                let flat = h.chamfer_edge(p[0], p[1], *tan, self.size, 0.1 * self.tol, Some(tf), Some((p[e], n)))?;
                run[w].sweep = Some(Box::new(round));
                let mut q = s.clone();
                q.mitre = [false; 2];
                q.sweep = Some(Box::new(flat));
                q.part = true;
                q.v = [v, v];
                if end == 1 {
                    before[w] = Some(q);
                } else {
                    after[w] = Some(q);
                }
                continue;
            }
            run[c].span[end] = a;
            let d = dir;
            let t = if end == 1 { [a, s.len] } else { [0.0, a] };
            let mut q = run[w].clone();
            q.mitre = [false; 2];
            q.sweep = Some(Box::new(h.chamfer_line(*p, *d, t, self.size, 0.1 * self.tol)?));
            q.part = true;
            q.v = [v, v];
            q.len = t[1] - t[0];
            if end == 1 {
                before[w] = Some(q);
            } else {
                after[w] = Some(q);
            }
        }
        for (k, s) in run.into_iter().enumerate() {
            out.extend(before[k].take());
            out.push(s);
            out.extend(after[k].take());
        }
        Ok(out)
    }

    /// The edge at v between two faces.
    fn side_edge(g: &GBrep, live: &[bool], v: usize, f0: usize, f1: usize) -> R<usize> {
        at_vertex(g, live, v)
            .into_iter()
            .find(|&x| {
                let f: Vec<usize> = uses_of(g, x).iter().map(|u| u.0).collect();
                f.contains(&f0) && f.contains(&f1)
            })
            .ok_or("blend: no edge between the faces of a run".into())
    }

    /// Whether the contact at an end of s is beside the edge between its face and the next segment's.
    fn goes_over(&self, s: &Seg, next: &Seg, end: usize) -> bool {
        let live = live_edges(&self.g);
        (0..2).filter(|&i| s.f[i] != next.f[i]).any(|i| {
            let Ok(x) = Self::side_edge(&self.g, &live, s.v[end], s.f[i], next.f[i]) else { return false };
            let p = s.end_point(end, i);
            self.g.edges[x].curve.as_ref().is_some_and(|c| dist(c.at(c.project(p, None)), p) > 100.0 * self.tol)
        })
    }

    /// Sets the legs of a chamfer along a run: the first leg stays on the side of the run where the
    /// picked edges' faces lie.
    fn give_legs(&self, run: &mut [Seg]) -> R<()> {
        let Some(l) = &self.legs else { return Ok(()) };
        let mut side = None;
        for s in run.iter() {
            for &(_, f) in l.on.iter().filter(|x| x.0 == s.e) {
                let i = s.f.iter().position(|&x| x == f).ok_or("blend: the first leg's face is not beside the edge")?;
                if side.is_some_and(|x| x != i) {
                    return Err("blend: the first leg changes sides along a run".into());
                }
                side = Some(i);
            }
        }
        let i = side.ok_or("blend: no face for the first leg")?;
        for s in run.iter_mut() {
            s.legs[i] = l.first;
            s.legs[1 - i] = l.second(2.0 * s.half)?;
            s.t = s.legs[0].max(s.legs[1]);
            s.size = s.t;
        }
        Ok(())
    }

    /// The run through edge e0, in order, and whether it closes.
    fn run(&self, e0: usize, picks: &[usize]) -> R<(Vec<Seg>, bool)> {
        let (mut run, closed) = self.track(e0, picks)?;
        self.give_legs(&mut run)?;
        Ok((run, closed))
    }

    fn track(&self, e0: usize, picks: &[usize]) -> R<(Vec<Seg>, bool)> {
        let g = &self.g;
        let live = live_edges(g);
        if !live[e0] {
            return Err("blend: an edge is used up by another blend".into());
        }
        let first = self.seg(e0, g.edges[e0].v0, true)?;
        let mut run = vec![first];
        loop {
            let l = run.last().unwrap();
            let v = l.v[1];
            let Some((x, turn)) = next_edge(g, &live, l.e, v)? else { break };
            if x == e0 {
                run.last_mut().unwrap().mitre[1] = turn;
                run[0].mitre[0] = turn;
                return Ok((run, true));
            }
            if run.len() > 1000 || run.iter().any(|s| s.e == x) {
                return Err("blend: a run of edges meets itself".into());
            }
            run.last_mut().unwrap().mitre[1] = turn;
            run.push(self.seg(x, v, picks.contains(&x))?);
            run.last_mut().unwrap().mitre[0] = turn;
        }
        loop {
            let v = run[0].v[0];
            let Some((x, turn)) = next_edge(g, &live, run[0].e, v)? else { break };
            if run.len() > 1000 || run.iter().any(|s| s.e == x) {
                return Err("blend: a run of edges meets itself".into());
            }
            let ed = &g.edges[x];
            let other = if ed.v0 == v { ed.v1 } else { ed.v0 };
            run[0].mitre[0] = turn;
            run.insert(0, self.seg(x, other, picks.contains(&x))?);
            run[0].mitre[1] = turn;
        }
        Ok((run, false))
    }
}

/// Where a contact line leaves its face at an end of the run.
struct Exit {
    /// Edges skipped (wholly in the removed strip), in order from the end vertex.
    skipped: Vec<usize>,
    /// The edge crossed, the vertex it is reached from, the parameter of the crossing.
    a: usize,
    u: usize,
    s: f64,
}

pub(crate) fn kind_c(c: &Curve) -> &'static str {
    match c {
        Curve::Line { .. } => "line",
        Curve::Circle { .. } => "circle",
        Curve::Ellipse { .. } => "ellipse",
        Curve::Nurbs(_) => "spline",
    }
}

fn kind_s(s: &Surface) -> &'static str {
    match s {
        Surface::Plane(_) => "plane",
        Surface::Cyl(..) => "cylinder",
        Surface::Cone(..) => "cone",
        Surface::Sphere(..) => "sphere",
        Surface::Torus(..) => "torus",
        Surface::Nurbs(_) => "spline",
        _ => "sweep",
    }
}

/// First root of f along the edge from its end u, where f goes from negative (or zero, at the end) to
/// positive: the parameter, or None inside if there is no crossing. `keep` must hold at the
/// samples passed before it. Sampled finely over the first lengths `near`, the blend's size.
fn first_crossing(ed: &GEdge, u: usize, near: f64, f: &dyn Fn(P3) -> f64, keep: &dyn Fn(P3) -> bool) -> Option<Option<f64>> {
    let c = ed.curve.as_ref()?;
    let (t0, far) = if ed.v0 == u { (ed.t0, ed.t1) } else { (ed.t1, ed.t0) };
    let n = if matches!(c, Curve::Line { .. }) { 64 } else { 256 };
    let speed = len(c.d1(t0).1);
    let fine = if speed > 0.0 { (6.0 * near / speed / (far - t0).abs()).min(1.0) } else { 1.0 };
    let mut a = t0;
    for k in 1..=2 * n {
        let x = if k <= n { fine * k as f64 / n as f64 } else { fine + (1.0 - fine) * (k - n) as f64 / n as f64 };
        let x = t0 + (far - t0) * x;
        let p = c.at(x);
        if f(p) >= 0.0 {
            let (mut lo, mut hi) = (a, x);
            for _ in 0..200 {
                let m = 0.5 * (lo + hi);
                if m == lo || m == hi {
                    break;
                }
                if f(c.at(m)) < 0.0 {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            return Some(Some(0.5 * (lo + hi)));
        }
        if !keep(p) {
            return None;
        }
        a = x;
    }
    Some(None)
}

/// The two neighbours of corner u in a wire: the position k of the use that arrives at u.
fn arrive(g: &GBrep, w: &[(usize, bool)], u: usize, a: usize) -> Option<(usize, bool)> {
    let n = w.len();
    for k in 0..n {
        let (x, xf) = w[k];
        let (y, _) = w[(k + 1) % n];
        let end = if xf { g.edges[x].v1 } else { g.edges[x].v0 };
        if end == u && (x == a || y == a) {
            return Some((k, x == a));
        }
    }
    None
}

/// In place of an edge crossed: a new edge from the run's end vertex to the blend, where two end faces
/// that had none in common there meet once they go on into the removed corner.
const FRESH: usize = usize::MAX;

/// How an end of the run closes in face `f`: enters over one edge, leaves over another.
struct Piece {
    f: usize,
    /// The edge (at the end vertex) after which the walk entered the face's boundary: the one crossed,
    /// or the next to a fresh edge.
    by: usize,
    /// Position across the blend and point where it starts and ends, with the edges crossed.
    from: (f64, P3, usize),
    to: (f64, P3, Option<usize>),
    /// Edges between the two in the face's wire (removed).
    gone: Vec<usize>,
    /// The last edge, continued, meets the far contact line where that leaves over this edge.
    also: Option<usize>,
}

impl Ctx {
    /// Prints the edges at a vertex.
    fn show(&self, v: usize, own: &[usize]) {
        Self::show_on(&self.g, v, own);
    }

    fn show_at(g: &GBrep, v: usize) {
        Self::show_on(g, v, &[]);
    }

    fn show_on(g: &GBrep, v: usize, own: &[usize]) {
        eprintln!("  v{v} at {:?}", g.verts[v].p);
        for x in at_vertex(g, &live_edges(g), v) {
            let d = away(g, x, v).unwrap_or([0.0; 3]).map(|x| (x * 1e4).round() / 1e4);
            let us = uses_of(g, x).iter().map(|u| format!("{} {}{}", u.0, kind_s(&g.faces[u.0].surf), if own.contains(&u.0) { "*" } else { "" })).collect::<Vec<_>>();
            eprintln!("    edge {x} {} {d:?} len {:.4} faces {us:?}", g.edges[x].curve.as_ref().map_or("none", kind_c), dist(g.verts[g.edges[x].v0].p, g.verts[g.edges[x].v1].p));
        }
    }

    fn other_face(&self, e: usize, f: usize) -> R<usize> {
        uses_of(&self.g, e).iter().map(|u| u.0).find(|&x| x != f).ok_or("blend: a side edge with one face".into())
    }

    /// Where contact line i leaves face f[i], from the end vertex on along the face's wire.
    fn exit(&self, s: &Seg, end: usize, i: usize) -> Option<Exit> {
        let g = &self.g;
        let (f, v) = (s.f[i], s.v[end]);
        let sgn = if end == 1 { 1.0 } else { -1.0 };
        let base = if end == 1 { s.len } else { 0.0 };
        let w = g.faces[f].wires.iter().find(|w| w.iter().any(|x| x.0 == s.e))?;
        let (k, e_first) = arrive(g, w, v, s.e)?;
        let n = w.len();
        // Walk away from the blended edge.
        let step = |j: usize| if e_first { (k + 1 + j) % n } else { (k + n - j) % n };
        let tol = 10.0 * self.tol;
        let mut u = v;
        let mut skipped = Vec::new();
        for j in 0..n - 1 {
            let (a, _) = w[step(j)];
            let ed = &g.edges[a];
            if ed.v0 == ed.v1 || a == s.e {
                return None;
            }
            // Inside the strip: between the edge's line and the contact line, not running off it.
            let keep = |p: P3| {
                let (_, q) = s.coords(p);
                s.across(i, q) > -s.legs[i] + tol
            };
            let h = |p: P3| s.across(i, s.coords(p).1);
            match first_crossing(ed, u, s.t, &h, &keep)? {
                Some(x) => {
                    let (al, _) = s.coords(ed.curve.as_ref()?.at(x));
                    // Beyond the other end of the segment: not this end's.
                    if (al - base) * sgn < -s.len {
                        return None;
                    }
                    return Some(Exit { skipped, a, u, s: x });
                }
                None => {
                    skipped.push(a);
                    u = if ed.v0 == u { ed.v1 } else { ed.v0 };
                }
            }
        }
        None
    }

    /// The walk round the end of a run: the faces between the two contact lines, in order from
    /// contact `start`'s side. With `other` to the far contact line's end; without it into a wall which
    /// that line must meet before it `leaves` its face (length along the run).
    fn walk(&self, s: &Seg, end: usize, start: usize, ex: &Exit, other: Option<&Exit>, leaves: Option<f64>) -> R<Vec<Piece>> {
        let g = &self.g;
        let last = 1 - start;
        let v = s.v[end];
        let phi_end = last as f64;
        // Whether a crossing (position, point) lies further on than the last one: across the blend, or
        // at the same place across but elsewhere along it.
        let further = |f0: f64, p0: P3, f1: f64, p1: P3| {
            let g = if start == 0 { f1 - f0 } else { f0 - f1 };
            g > 1e-9 || g > -1e-9 && (s.coords(p1).0 - s.coords(p0).0).abs() > 100.0 * self.tol
        };
        // Position from the starting contact on.
        let prog = |f: f64| if start == 0 { f } else { 1.0 - f };
        let mut skipped: Vec<usize> = ex.skipped.clone();
        if let Some(o) = other {
            skipped.extend(&o.skipped);
        }
        let mut pieces: Vec<Piece> = Vec::new();
        let mut a = ex.a;
        let mut over = ex.a;
        let mut u = ex.u;
        let mut from_f = s.f[start];
        let mut phi = start as f64;
        let mut p = g.edges[a].curve.as_ref().unwrap().at(ex.s);
        'faces: for _ in 0..64 {
            let f = self.other_face(a, from_f)?;
            if self.made.contains(&f) {
                return Err("blend: an end meets another blend".into());
            }
            if f == s.f[0] || f == s.f[1] {
                return Err("blend: an end returns to a blended face".into());
            }
            if crate::gxsect::implicit(&g.faces[f].surf, p).is_none() && !free::on() {
                return Err("blend: an end face is not analytic".into());
            }
            let w = g.faces[f].wires.iter().find(|w| w.iter().any(|x| x.0 == a)).unwrap();
            let n = w.len();
            let (k, a_first) = arrive(g, w, u, a).ok_or("blend: an end face's boundary is not a corner")?;
            let step = |j: usize| if a_first { (k + 1 + j) % n } else { (k + n - j) % n };
            let mut gone: Vec<usize> = Vec::new();
            let mut hop = None;
            for j in 0..n - 1 {
                let (y, _) = w[step(j)];
                let ed = &g.edges[y];
                let yo = self.other_face(y, f)?;
                let far = if ed.v0 == u { ed.v1 } else { ed.v0 };
                if skipped.contains(&y) {
                    gone.push(y);
                    u = far;
                    continue;
                }
                if ed.v0 == ed.v1 {
                    return Err("blend: a closed edge at an end".into());
                }
                if yo == s.f[last] {
                    if let Some(o) = other {
                        if o.a == y && o.u == u {
                            let q = ed.curve.as_ref().unwrap().at(o.s);
                            pieces.push(Piece { f, by: a, from: (phi, p, over), to: (phi_end, q, Some(y)), gone, also: None });
                            return Ok(pieces);
                        }
                        return Err("blend: the two sides of an end do not meet".into());
                    }
                }
                if dbg_on() {
                    eprintln!("  face {f} edge {y} v{u} -> {yo}: from {:?} to {:?}; faces {:?} t {} half {}", s.coords(g.verts[u].p), s.coords(g.verts[far].p), s.d, s.t, s.half);
                }
                if yo != s.f[last] {
                    // An edge between two end faces: cut where it leaves the removed corner.
                    let beyond = |p: P3| -s.beyond(s.coords(p).1);
                    let keep = |_: P3| true;
                    // By way of the outside of the two faces it comes back somewhere else.
                    let outside = |x: f64| {
                        let t0 = if ed.v0 == u { ed.t0 } else { ed.t1 };
                        u == v && (1..16).any(|k| {
                            let w = s.wedge(s.coords(ed.curve.as_ref().unwrap().at(t0 + (x - t0) * k as f64 / 16.0)).1);
                            w[0].min(w[1]) < -0.1 * s.t
                        })
                    };
                    if let Some(Some(x)) = first_crossing(ed, u, s.t, &beyond, &keep).filter(|x| !x.is_some_and(outside)) {
                        let q = ed.curve.as_ref().unwrap().at(x);
                        let fq = s.phi(s.coords(q).1);
                        if dbg_on() {
                            eprintln!("  face {f}: edge {y} from {u} crosses at {q:?}, {fq} after {phi}");
                        }
                        if further(phi, p, fq, q) && prog(fq) < 1.0 - 1e-9 {
                            hop = Some((y, x, q, fq, gone));
                            break;
                        }
                    }
                    // Wholly in the corner: it goes, and the walk goes on from its far end.
                    let c = ed.curve.as_ref().ok_or("blend: an end meets a singular point")?;
                    let inside = (1..=32).all(|k| {
                        let t = if ed.v0 == u { ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0 } else { ed.t1 - (ed.t1 - ed.t0) * k as f64 / 32.0 };
                        s.in_corner(s.coords(c.at(t)).1, 0.0)
                    });
                    if inside {
                        return Err("blend: an end uses up an edge between two end faces".into());
                    }
                    // Into a wall, by way of what the first side's exit left behind.
                    let round = other.is_none() && u != v && !ex.skipped.is_empty() && !crate::budget::env_on!("BZK_NO_WALL_ROUND");
                    if other.is_some() || round {
                        // The edge leaves the corner at once, away from the blend: the blend lays
                        // bare more of the two faces, and their edge goes on to meet it.
                        if let Some(o) = other.filter(|o| o.u == u && self.other_face(o.a, s.f[last]).is_ok_and(|x| x == yo)) {
                            // Their edge may run in line with the far side face (the next face is flush
                            // with it): it ends where the far contact line does.
                            let q = g.edges[o.a].curve.as_ref().unwrap().at(o.s);
                            let c = ed.curve.as_ref().unwrap();
                            let x = c.project(q, Some(if ed.v0 == u { ed.t0 } else { ed.t1 }));
                            if matches!(c, Curve::Line { .. }) && dist(c.at(x), q) < 10.0 * self.tol {
                                pieces.push(Piece { f, by: a, from: (phi, p, over), to: (phi_end, q, Some(y)), gone, also: Some(o.a) });
                                return Ok(pieces);
                            }
                        }
                        if let Some((x, q)) = extended(s, ed, u) {
                            let fq = s.phi(s.coords(q).1);
                            // In the plane of either side it only grazes the ball at the contact.
                            let grazes = prog(fq) > 1.0 - 1e-6 || prog(fq) < 1e-7 && dist(q, p) < 100.0 * self.tol;
                            if further(phi, p, fq, q) && !grazes {
                                hop = Some((y, x, q, fq, gone));
                                break;
                            }
                        }
                        // The two faces do not meet there; one further round the vertex can.
                        if u == v && gone.is_empty() && jumps_on() {
                            if let Some((from, z, q)) = self.jump(s, f, y, v, s.f[last], a) {
                                let fq = s.phi(s.coords(q).1);
                                if further(phi, p, fq, q) && prog(fq) < 1.0 - 1e-9 {
                                    pieces.push(Piece { f, by: a, from: (phi, p, over), to: (fq, q, Some(FRESH)), gone, also: None });
                                    (a, over, from_f, p, phi) = (z, FRESH, from, q, fq);
                                    continue 'faces;
                                }
                            }
                        }
                        return Err("blend: an end crosses an edge outside the blend".into());
                    }
                }
                // The blend runs into this face: extended up to the second contact line.
                let passed = !crate::budget::env_on!("BZK_NO_WALL_ROUND") && gone.iter().all(|y| ex.skipped.contains(y));
                if other.is_some() || u != v || !(gone.is_empty() || passed) {
                    return Err("blend: an end does not close".into());
                }
                let q = self.wall_point(s, end, last, f, p)?;
                // At the same place it meets the wall in the edge it would leave by (`wall_in_line`).
                if leaves.is_some_and(|x| (s.coords(q).0 - x) * (s.coords(g.verts[v].p).0 - 0.5 * s.len).signum() > 10.0 * self.tol) {
                    return Err("blend: the blend leaves a face before it meets the wall".into());
                }
                pieces.push(Piece { f, by: a, from: (phi, p, over), to: (phi_end, q, None), gone, also: None });
                return Ok(pieces);
            }
            let (y, x, q, fq, gone) = hop.ok_or("blend: an end does not close")?;
            let _ = x;
            pieces.push(Piece { f, by: a, from: (phi, p, over), to: (fq, q, Some(y)), gone, also: None });
            a = y;
            over = y;
            p = q;
            phi = fq;
            from_f = f;
        }
        Err("blend: an end meets too many faces".into())
    }

    /// From end face f over edge y at the end vertex v: the first face beyond the next that meets f,
    /// both continued into the removed corner, in a line from v to the blend. Returns the face before
    /// it, the edge between the two, and the line's point on the blend. Flat faces in one plane meet
    /// where one likes: halfway across.
    fn jump(&self, s: &Seg, f: usize, y: usize, v: usize, stop: usize, came: usize) -> Option<(usize, usize, P3)> {
        let g = &self.g;
        let vp = g.verts[v].p;
        let a = match &g.faces[f].surf {
            Surface::Plane(a) => a,
            x if one_surface() && ruling(x, vp).is_some() => &Ax { o: vp, z: [0.0; 3], x: [0.0; 3], y: [0.0; 3] },
            _ => return None,
        };
        let (mut from, mut z) = (f, y);
        for _ in 0..16 {
            // Over z into the next face, round the vertex to its other edge there.
            let m = self.other_face(z, from).ok()?;
            let w = g.faces[m].wires.iter().find(|w| w.iter().any(|x| x.0 == z))?;
            let (k, z_first) = arrive(g, w, v, z)?;
            let n = if z_first { w[(k + 1) % w.len()].0 } else { w[k].0 };
            let t = self.other_face(n, m).ok()?;
            if n == came || t == stop || t == f || self.made.contains(&t) || s.f.contains(&t) {
                return None;
            }
            (from, z) = (m, n);
            // Two parts of one curved face that touch in the vertex only (a countersink over the corner of
            // a hexagon): they join along its line through the vertex.
            if let Some(d) = ruling(&g.faces[f].surf, vp) {
                if same_round(&g.faces[f].surf, &g.faces[t].surf, 10.0 * self.tol) && g.faces[f].rev == g.faces[t].rev {
                    for d in [d, mul(d, -1.0)] {
                        if let Some((_, q)) = to_blend(s, &Curve::Line { p: vp, d }, 0.0, 1.0) {
                            if s.in_corner(s.coords(madd(vp, sub(q, vp), 0.5)).1, 0.0) {
                                return Some((from, z, q));
                            }
                        }
                    }
                }
                continue;
            }
            let Surface::Plane(b) = &g.faces[t].surf else { continue };
            let d = cross(a.z, b.z);
            if len(d) < 1e-9 {
                let q = s.on_blend(0.5);
                let x = solve_along(s, &g.faces[f].surf, q, s.coords(vp).0, self.scale)?;
                return Some((from, z, s.point(x, q)));
            }
            let d = unit(d);
            for d in [d, mul(d, -1.0)] {
                if let Some((_, q)) = to_blend(s, &Curve::Line { p: vp, d }, 0.0, 1.0) {
                    if s.in_corner(s.coords(madd(vp, sub(q, vp), 0.5)).1, 0.0) {
                        return Some((from, z, q));
                    }
                }
            }
        }
        None
    }

    /// The point of contact line i on the wall face f, near p.
    fn wall_point(&self, s: &Seg, end: usize, i: usize, f: usize, p: P3) -> R<P3> {
        let kind = |f: usize| crate::gxsect::implicit(&self.g.faces[f].surf, p).is_some();
        if !kind(f) || !kind(s.f[i]) {
            return Err("blend: the blend runs into a free-form wall".into());
        }
        let c = s.contact(i);
        let a = match solve_along(s, &self.g.faces[f].surf, c, s.coords(p).0, self.scale) {
            Some(a) => a,
            None => self.wall_corner(s, end, i, f).ok_or("blend: the blend does not reach the wall")?,
        };
        let base = if end == 1 { s.len } else { 0.0 };
        if (a - base).abs() > 0.5 * s.len.max(4.0 * s.t) {
            return Err("blend: the blend runs into a wall at a grazing angle".into());
        }
        Ok(s.point(a, c))
    }
}

impl Ctx {
    /// The length at which contact line i meets a wall that is tangent to its face: on the edge between
    /// the two, continued behind the end vertex.
    fn wall_corner(&self, s: &Seg, end: usize, i: usize, f: usize) -> Option<f64> {
        let g = &self.g;
        let v = s.v[end];
        let ed = &g.edges[Self::side_edge(g, &live_edges(g), v, f, s.f[i]).ok()?];
        let c = ed.curve.as_ref()?;
        let (t0, out) = if ed.v0 == v { (ed.t0, -1.0) } else { (ed.t1, 1.0) };
        let speed = len(c.d1(t0).1);
        if !matches!(c, Curve::Line { .. } | Curve::Circle { .. } | Curve::Ellipse { .. }) || !(speed > 0.0) || !tangent_walls() {
            return None;
        }
        let h = |x: f64| s.across(i, s.coords(c.at(t0 + out * x)).1);
        let reach = 4.0 * s.t / speed;
        let k = (1..=64).find(|&k| h(reach * k as f64 / 64.0) >= 0.0)?;
        let (mut lo, mut hi) = (reach * (k - 1) as f64 / 64.0, reach * k as f64 / 64.0);
        for _ in 0..100 {
            let m = 0.5 * (lo + hi);
            if h(m) < 0.0 { lo = m } else { hi = m }
        }
        Some(s.coords(c.at(t0 + out * 0.5 * (lo + hi))).0)
    }
}

/// The direction of the straight line on a cylinder or cone through its point p.
fn ruling(s: &Surface, p: P3) -> Option<P3> {
    match s {
        Surface::Cyl(a, _) => Some(a.z),
        Surface::Cone(..) => {
            let uv = s.invert(p, None);
            Some(unit(s.d1(uv[0], uv[1]).2))
        }
        _ => None,
    }
}

/// Whether two cylinders or cones are the same surface.
fn same_round(a: &Surface, b: &Surface, tol: f64) -> bool {
    let line = |a: &Ax, b: &Ax| len(cross(a.z, b.z)) < 1e-9 && len(cross(sub(b.o, a.o), a.z)) < tol;
    match (a, b) {
        (Surface::Cyl(a, r), Surface::Cyl(b, q)) => line(a, b) && (r - q).abs() < tol,
        (Surface::Cone(a, r, al), Surface::Cone(b, q, be)) => {
            let s = dot(a.z, b.z).signum();
            line(a, b) && (al - s * be).abs() < 1e-9 && (r + dot(sub(b.o, a.o), a.z) * al.tan() - q).abs() < tol
        }
        _ => false,
    }
}

/// Where the line or circle of an edge, continued behind its end u, meets the blend surface.
fn extended(s: &Seg, ed: &GEdge, u: usize) -> Option<(f64, P3)> {
    let (near, dir) = if ed.v0 == u { (ed.t0, -1.0) } else { (ed.t1, 1.0) };
    to_blend(s, ed.curve.as_ref()?, near, dir)
}

/// Where a line or circle, followed from parameter `near` in direction `dir`, meets the blend surface.
fn to_blend(s: &Seg, c: &Curve, near: f64, dir: f64) -> Option<(f64, P3)> {
    let speed = len(c.d1(near).1);
    if !matches!(c, Curve::Line { .. } | Curve::Circle { .. }) || !(speed > 0.0) {
        return None;
    }
    let reach = 2.0 * s.t / speed;
    let f = |x: f64| s.beyond(s.coords(c.at(near + dir * x)).1);
    if f(0.0) <= 0.0 {
        return None;
    }
    let n = 256;
    let mut a = 0.0;
    for k in 1..=n {
        let x = reach * k as f64 / n as f64;
        if f(x) <= 0.0 {
            let (mut lo, mut hi) = (a, x);
            for _ in 0..200 {
                let m = 0.5 * (lo + hi);
                if m == lo || m == hi {
                    break;
                }
                if f(m) > 0.0 {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            let t = near + dir * 0.5 * (lo + hi);
            return Some((t, c.at(t)));
        }
        a = x;
    }
    None
}

/// The length at which the curve of constant section point q meets a surface, near a guess.
fn solve_along(s: &Seg, w: &Surface, q: P2, guess: f64, scale: f64) -> Option<f64> {
    let f = |a: f64| crate::gxsect::implicit(w, s.point(a, q)).unwrap_or(f64::NAN);
    let h = 1e-7 * scale.max(1e-3);
    let mut a = guess;
    for _ in 0..50 {
        let fa = f(a);
        if !fa.is_finite() {
            return None;
        }
        if fa.abs() < 1e-13 * scale.max(1.0) {
            return Some(a);
        }
        let df = (f(a + h) - f(a - h)) / (2.0 * h);
        if !(df.abs() > 1e-3) {
            return None;
        }
        a -= fa / df;
    }
    (f(a).abs() < 1e-11 * scale.max(1.0)).then_some(a)
}

impl Ctx {
    /// The curve where the blend meets an end face's surface between two positions, with its tolerance
    /// and parameter curve there.
    fn cut(&self, s: &Seg, surf: &Surface, gs: &Surface, from: (f64, P3), to: (f64, P3), hint: P2) -> R<(Curve, f64, f64, f64, Option<PCurve>)> {
        if let Surface::Plane(gax) = gs {
            let (a0, a1) = (s.coords(from.1).0, s.coords(to.1).0);
            let flat = |a: f64| len(cross(s.dir_at(a), gax.z)) < 1e-12;
            if !s.fillet && matches!(s.path, Path::Line { .. }) {
                return Ok((Curve::Line { p: from.1, d: unit(sub(to.1, from.1)) }, 0.0, dist(from.1, to.1), 0.0, None));
            }
            if (a1 - a0).abs() < 1e-9 * self.scale && flat(a0) {
                let (c, t0, t1) = s.section(a0, from.0, to.0);
                let dev = dist(c.at(t0), from.1).max(dist(c.at(t1), to.1));
                return Ok((c, t0, t1, dev, None));
            }
            // A face along the blend, met where it stays at one place across: a ruling.
            if matches!(s.path, Path::Line { .. }) && dot(s.dir_at(0.0), gax.z).abs() < 1e-9 && (from.0 - to.0).abs() < 1e-9 {
                return Ok((Curve::Line { p: from.1, d: unit(sub(to.1, from.1)) }, 0.0, dist(from.1, to.1), 0.0, None));
            }
            if let (Path::Line { d, .. }, true) = (&s.path, s.styled()) {
                // The section, drawn along the edge onto the plane.
                let k = dot(*d, gax.z);
                if k.abs() > 1e-6 {
                    let p: Vec<[f64; 4]> = s.poles_at(0.0).into_iter().map(|p| {
                        let q = [p[0] / p[3], p[1] / p[3], p[2] / p[3]];
                        crate::gfillet_sweep::hom(madd(q, *d, dot(sub(gax.o, q), gax.z) / k), p[3])
                    }).collect();
                    let (c, t0, t1) = shape::curve(&p, from.0, to.0);
                    let dev = dist(c.at(t0), from.1).max(dist(c.at(t1), to.1));
                    return Ok((c, t0, t1, dev, None));
                }
            }
            if let (Path::Line { .. }, Surface::Cyl(ax, r)) = (&s.path, surf) {
                let c = crate::gfillet::cyl_plane(ax, *r, gax, from.1, to.1)?;
                let t0 = c.project(from.1, None);
                let mut t1 = c.project(to.1, Some(t0));
                while t1 - t0 > PI {
                    t1 -= TAU;
                }
                while t0 - t1 > PI {
                    t1 += TAU;
                }
                if t1 <= t0 {
                    return Err("blend: unexpected arc direction".into());
                }
                let dev = dist(c.at(t0), from.1).max(dist(c.at(t1), to.1));
                return Ok((c, t0, t1, dev, None));
            }
        }
        // Followed across the blend, ruling by ruling; or, where it does not get on across (the
        // curve bends back), along it.
        let (a0, a1) = (s.coords(from.1).0, s.coords(to.1).0);
        let w = dist(s.point(a0, s.contact(0)), s.point(a0, s.contact(1)));
        let across = |l: f64, a: f64| s.point(a, s.on_blend(from.0 + (to.0 - from.0) * l));
        let along = |l: f64, x: f64| s.point(a0 + (a1 - a0) * l, s.on_blend(x / w));
        let mut xe = Err("blend: an end's cut does not get on".to_string());
        if (to.0 - from.0).abs() > 1e-3 {
            xe = crate::gfillet::cut_on(surf, &across, (a0, a1), gs, from.1, to.1, hint, self.scale);
        }
        if xe.is_err() && (a1 - a0).abs() > 1e-3 * w {
            xe = crate::gfillet::cut_on(surf, &along, (from.0 * w, to.0 * w), gs, from.1, to.1, hint, self.scale);
        }
        let xe = xe?;
        Ok((xe.curve, 0.0, xe.t1, xe.dev, Some(xe.pb)))
    }

    /// Parameters of an edge's point on a face, from its parameter curve there.
    fn uv_on(&self, e: usize, f: usize, t: f64) -> P2 {
        let ed = &self.g.edges[e];
        let fc = &self.g.faces[f];
        if let Surface::Plane(ax) = &fc.surf {
            return local2(ax, ed.curve.as_ref().unwrap().at(t));
        }
        match ed.pcs.iter().find(|x| x.0 == f) {
            Some(x) => {
                let fw = fc.wires.iter().flatten().find(|u| u.0 == e).map_or(true, |u| u.1);
                let pc = if fw { &x.1 } else { x.2.as_ref().unwrap_or(&x.1) };
                fc.surf.invert(ed.curve.as_ref().unwrap().at(t), Some(pc.at(t)))
            }
            None => fc.surf.invert(ed.curve.as_ref().unwrap().at(t), None),
        }
    }

    /// Edge a, cut back (or continued) at its end u to parameter t and vertex nv.
    fn trim(&mut self, a: usize, u: usize, t: f64, nv: usize) -> R<()> {
        self.fresh.push(a);
        let tol = self.tol;
        let ed = &self.g.edges[a];
        let (lo, hi) = (ed.t0.min(ed.t1), ed.t0.max(ed.t1));
        let grown = t < lo - 1e-12 * (hi - lo) || t > hi + 1e-12 * (hi - lo);
        if grown {
            // The parameter curves follow a curve only over its old range: made again.
            let (n0, n1) = if ed.v0 == u { (t, ed.t1) } else { (ed.t0, t) };
            let c = ed.curve.clone().unwrap();
            let mut pcs = Vec::new();
            for (f, pc, p2) in &ed.pcs {
                if p2.is_some() && crate::budget::env_on!("BZK_NO_BLEND_SEAM_ON") {
                    return Err("blend: a seam to extend at an end".into());
                }
                let keep = if ed.v0 == u { ed.t1 } else { ed.t0 };
                let sf = &self.g.faces[*f].surf;
                let at = |pc: &PCurve| pc.at(keep);
                let on = |pc: &PCurve| {
                    let (np, dev) = pcurve(&c, n0, n1, sf, 1e-9 * self.scale, Some(at(pc)));
                    let d = [at(&np)[0] - at(pc)[0], at(&np)[1] - at(pc)[1]];
                    if d[0].abs().max(d[1].abs()) > 1e-6 * (1.0 + self.scale) || dev > 10.0 * tol {
                        return Err("blend: an edge does not extend on its face".to_string());
                    }
                    Ok(np)
                };
                pcs.push((*f, on(pc)?, p2.as_ref().map(on).transpose()?));
            }
            self.g.edges[a].pcs = pcs.into();
        }
        let ed = &mut self.g.edges[a];
        if ed.v0 == u {
            ed.v0 = nv;
            ed.t0 = t;
        } else {
            ed.v1 = nv;
            ed.t1 = t;
        }
        let c = ed.curve.as_ref().unwrap();
        if !(ed.t1 - ed.t0 > 1e-6 * (hi - lo)) || dist(c.at(ed.t0), c.at(0.5 * (ed.t0 + ed.t1))) < 10.0 * tol {
            return Err("blend: the blend uses up a side edge".into());
        }
        Ok(())
    }

    /// Replaces the uses at the corner between edges `a` and `b` (after dropping `gone`) of a face by
    /// a path of new edges leading from a's end to b's, given in that order with their directions.
    fn splice(&mut self, f: usize, a: usize, b: usize, gone: &[usize], path: &[(usize, bool)]) -> R<()> {
        self.touched.push(f);
        for w in self.g.faces[f].wires.iter_mut() {
            if !w.iter().any(|x| x.0 == a) {
                continue;
            }
            w.retain(|x| !gone.contains(&x.0));
            let n = w.len();
            // Both corners of a two-edge wire join a and b: the path goes where its ends are.
            let first = path.first().map(|&(e, fw)| if fw { self.g.edges[e].v0 } else { self.g.edges[e].v1 });
            let last = path.last().map(|&(e, fw)| if fw { self.g.edges[e].v1 } else { self.g.edges[e].v0 });
            let fits = |j: usize| {
                let (e, fw) = w[j];
                let v = if fw { self.g.edges[e].v1 } else { self.g.edges[e].v0 };
                Some(v) == if e == a { first } else { last }
            };
            let known = if n == 2 { (0..2).find(|&j| fits(j) && !fits(1 - j)) } else { None };
            for j in 0..n {
                let (x, y) = (w[j].0, w[(j + 1) % n].0);
                // The corner a new path goes into has no joint there any more.
                if (x == a && y == b) || (x == b && y == a) {
                    if n == 2 && path.len() > 0 && known.map_or(x == b, |k| k != j) {
                        continue;
                    }
                    let p: Vec<(usize, bool)> = if x == a { path.to_vec() } else { path.iter().rev().map(|&(e, fw)| (e, !fw)).collect() };
                    for (i, q) in p.into_iter().enumerate() {
                        w.insert(j + 1 + i, q);
                    }
                    return Ok(());
                }
            }
        }
        Err("blend: the edges at an end are not next to each other".into())
    }
}

/// One end of the run as built: the new vertices on the two contacts, their points, and the cuts from
/// contact 0 to contact 1 (edge, direction).
struct Cap {
    v: [usize; 2],
    a: [f64; 2],
    cuts: Vec<(usize, bool)>,
    /// On either blended face: the boundary taken away, from the old vertex to the new one, and its
    /// edges.
    side: [Vec<P3>; 2],
    skip: Vec<usize>,
    /// Corners beyond the run's that the blend covers or ends in.
    under: Vec<usize>,
}

/// Points of an edge from its end u to parameter t.
fn stretch(ed: &GEdge, u: usize, t: f64) -> Vec<P3> {
    let Some(c) = &ed.curve else { return Vec::new() };
    let t0 = if ed.v0 == u { ed.t0 } else { ed.t1 };
    let m = if matches!(c, Curve::Line { .. }) { 1 } else { 32 };
    (0..=m).map(|k| c.at(t0 + (t - t0) * k as f64 / m as f64)).collect()
}

impl Ctx {
    /// Blends one run.
    fn blend_run(&mut self, run: &[Seg], closed: bool) -> R<()> {
        let run = &self.rims(run.to_vec())?[..];
        let old = self.g.clone();
        let live = live_edges(&old);
        let run = &self.settle(run.to_vec(), closed)?[..];
        let run = &self.run_out(run.to_vec(), closed)?[..];
        let run = &self.bend(run.to_vec(), closed)?[..];
        let n = run.len();
        let fits: Vec<Fit> = run.iter().map(|s| self.fits(s)).collect();
        if dbg_on() && fits.iter().any(|f| *f != Fit::Free) {
            eprintln!("fits: {:?}", run.iter().zip(&fits).map(|(s, f)| (s.e, if let Path::Arc { r, .. } = s.path { r } else { 0.0 }, s.len, s.c, *f)).collect::<Vec<_>>());
        }
        let mut surfs: Vec<(Surface, bool, P2)> = Vec::new();
        // At a tip: its vertex, its line of parameters in the blend's face, the crease above it.
        let mut tips: Vec<Option<(usize, Option<PCurve>)>> = Vec::new();
        for (k, (s, &f)) in run.iter().zip(&fits).enumerate() {
            let Some(t) = f.side() else {
                surfs.push(s.surface()?);
                tips.push(None);
                continue;
            };
            if s.styled() || n < 3 || (!closed && (k == 0 || k + 1 == n)) || fits[(k + 1) % n] != Fit::Free {
                return Err("blend: the ball does not fit round a curved edge".into());
            }
            let (sf, rev, uv, line) = self.tipped(s, f)?;
            surfs.push((sf, rev, uv));
            let p = match f {
                _ if s.tip.is_some() => s.end_point(0, t),
                _ if s.over.is_some() => s.over.as_ref().unwrap().p,
                Fit::Tip(_) => s.point(0.0, s.contact(t)),
                _ => s.point(0.0, s.on_blend(self.tip(s, t)?)),
            };
            tips.push(Some((self.vert(p, 0.0), line)));
        }
        let mut creases: Vec<Option<Crease>> = Vec::new();
        for (k, f) in fits.iter().enumerate() {
            let (a, b) = ((k + n - 1) % n, (k + 1) % n);
            creases.push(match f {
                Fit::Over(t) => Some(self.over_corner([&run[a], &run[k], &run[b]], [&surfs[a].0, &surfs[b].0], *t, tips[k].as_ref().unwrap().0)?),
                _ => None,
            });
        }
        // Parts of faces removed or gained: (face, boundary points, edges that may touch it).
        let mut regions: Vec<(usize, Vec<P3>, Vec<usize>)> = Vec::new();
        let overs = self.overs(run)?;
        // The joints between neighbouring segments, then the open ends.
        let mut caps: Vec<[Option<Cap>; 2]> = (0..n).map(|_| [None, None]).collect();
        let run_edges: Vec<usize> = run.iter().map(|s| s.e).collect();
        for k in 0..n {
            if k + 1 == n && !closed {
                break;
            }
            let (s, q) = (&run[k], &run[(k + 1) % n]);
            let v = s.v[1];
            if s.mitre[1] && s.joint[1].is_some() {
                let [a, b] = self.crease_caps(s, q)?;
                caps[k][1] = Some(a);
                caps[(k + 1) % n][0] = Some(b);
                continue;
            }
            if s.mitre[1] {
                let [a, b] = self.mitre(s, q, [&surfs[k].0, &surfs[(k + 1) % n].0])?;
                caps[k][1] = Some(a);
                caps[(k + 1) % n][0] = Some(b);
                continue;
            }
            let mut p: Vec<P3> = (0..2).map(|i| s.end_point(1, i)).collect();
            let gap = (0..2).map(|i| dist(p[i], q.end_point(0, i))).fold(0.0, f64::max);
            // At a corner whose blend has a tip, the section starts there.
            let tight = [k, (k + 1) % n].into_iter().find(|&k| fits[k] != Fit::Free);
            let mut section = if s.tip.is_some() { q.end_section(0) } else { s.end_section(1) };
            if let Some(m) = tight {
                let (t, tv) = (fits[m].side().unwrap(), tips[m].as_ref().unwrap().0);
                p[t] = self.g.verts[tv].p;
                if creases[m].is_some() {
                    let c = usize::from(m == k);
                    let f = if run[m].over.is_some() { 0.0 } else { self.tip(&run[m], t)? };
                    section = if let Some(o) = &run[m].over { o.ends[c].clone() } else { run[m].section(run[m].span[c], if t == 0 { f } else { 0.0 }, if t == 0 { 1.0 } else { f }) };
                }
            }
            let far = if s.loose[1] { (100.0 * self.tol).max(2e-3 * self.size) } else { 100.0 * self.tol };
            if gap > far {
                if dbg_on() {
                    eprintln!("joint at v{v}: {p:?} and {:?}", [q.end_point(0, 0), q.end_point(0, 1)]);
                }
                return Err("blend: neighbouring blends do not meet".into());
            }
            let mut apart = gap;
            if [s, q].iter().any(|s| s.styled() || s.law.is_some()) {
                // The same contacts, and the same curve between them.
                let none = "blend: neighbouring blends do not meet";
                let (a, b) = (s.section_points(1).ok_or(none)?, q.section_points(0).ok_or(none)?);
                if (0..3).any(|i| !(dist(a[i], b[i]) < 100.0 * self.tol)) {
                    return Err("blend: the curvature of a face beside the run jumps".into());
                }
                apart = (0..3).map(|i| dist(a[i], b[i])).fold(apart, f64::max);
            }
            let mut nv = [0; 2];
            let mut sides: Vec<usize> = Vec::new();
            let mut side = [0, 1].map(|i| vec![old.verts[v].p, p[i]]);
            for i in 0..2 {
                // A rim keeps its vertices.
                let pin = [(s, 1), (q, 0)].iter().find_map(|(s, end)| s.rim.as_ref().filter(|r| r.side == i).map(|r| r.v[*end]));
                nv[i] = match pin {
                    Some(v) => {
                        self.g.verts[v].tol = self.g.verts[v].tol.max(1.5 * gap);
                        v
                    }
                    None => match tight.filter(|&m| fits[m].side() == Some(i)) {
                        Some(m) => tips[m].as_ref().unwrap().0,
                        None => self.vert(p[i], 1.5 * gap),
                    },
                };
                // The smooth edge between the two faces is cut back to the contact; so is a face's seam.
                let x = if s.f[i] == q.f[i] {
                    // At a piece's other end the contact is still beside it.
                    let beside = |x: usize| (s.part || q.part) && old.edges[x].curve.as_ref().is_some_and(|c| dist(c.at(c.project(p[i], None)), p[i]) > far);
                    match free::seam_at(&old, &live, v, s.f[i]) {
                        Some(x) if !beside(x) => x,
                        _ => continue,
                    }
                } else {
                    Self::side_edge(&old, &live, v, s.f[i], q.f[i])?
                };
                let ed = &old.edges[x];
                let c = ed.curve.as_ref().ok_or("blend: a side edge has no curve")?;
                let t = c.project(p[i], Some(if ed.v0 == v { ed.t0 } else { ed.t1 }));
                if dist(c.at(t), p[i]) > far.max(ed.tol) {
                    if dbg_on() {
                        eprintln!("joint at v{v} of edges {} and {}, side {i}: {:?} is {:e} off side edge {x} {} of tolerance {:e} ({:?} at {t})", s.e, q.e, p[i], dist(c.at(t), p[i]), kind_c(c), ed.tol, c.at(t));
                    }
                    return Err("blend: a joint does not lie on the edge between its faces".into());
                }
                let nt = dist(c.at(t), p[i]);
                self.g.verts[nv[i]].tol = self.g.verts[nv[i]].tol.max(1.5 * nt);
                self.trim(x, v, t, nv[i])?;
                sides.push(x);
                side[i] = stretch(ed, v, t);
            }
            // Between two pieces of one edge nothing changes: the other joint at v is checked.
            if (!(s.part || q.part) || !sides.is_empty()) && at_vertex(&old, &live, v).len() != sides.len() + 2 {
                return Err("blend: more edges at a joint than its faces".into());
            }
            let e = self.edge(section, nv[0], nv[1]);
            let off = [s, q].iter().filter_map(|s| s.sweep.as_ref()).map(|w| w.off).fold(0.0, f64::max);
            self.g.edges[e].tol = self.tol.max(1.5 * apart).max(2.0 * off);
            let mut own = [[s.span[1]; 2], [q.span[0]; 2]].map(|a| Cap { v: nv, a, cuts: vec![(e, true)], side: side.clone(), skip: Vec::new(), under: Vec::new() });
            if let Some((m, c)) = tight.and_then(|m| creases[m].as_ref().map(|c| (m, c))) {
                // The contact lines on the flat face end where they meet; the neighbour's blend goes
                // down the crease before the section.
                let t = fits[m].side().unwrap();
                let flat = vec![old.verts[v].p, self.g.verts[c.top].p];
                for o in own.iter_mut() {
                    o.side[t] = flat.clone();
                }
                let j = usize::from(m == k);
                let o = &mut own[j];
                o.v[t] = c.top;
                o.a[t] = c.at[j];
                if t == 0 {
                    o.cuts.insert(0, (c.e, true));
                } else {
                    o.cuts.push((c.e, false));
                }
            }
            let [a, b] = own;
            caps[k][1] = Some(a);
            caps[(k + 1) % n][0] = Some(b);
        }
        // The contact lines take the edges' places; their ends follow.
        let mut lines: Vec<[usize; 2]> = Vec::new();
        for (k, s) in run.iter().enumerate() {
            lines.push([0, 1].map(|i| match s.rim.as_ref().filter(|r| r.side == i) {
                Some(r) => r.e,
                // No contact line at a tip: only a line of parameters.
                None if fits[k].side() == Some(i) => match tips[k].as_ref().unwrap() {
                    (v, Some(_)) => {
                        self.g.edges.push(GEdge { curve: None, t0: 0.0, t1: 1.0, v0: *v, v1: *v, tol: self.tol, pcs: Vec::new().into() });
                        self.g.edges.len() - 1
                    }
                    _ => usize::MAX,
                },
                None => self.edge((Curve::Line { p: [0.0; 3], d: [0.0; 3] }, 0.0, 0.0), usize::MAX, usize::MAX),
            }));
        }
        let mut parted: Vec<[usize; 3]> = Vec::new();
        let first = (0..n).find(|&k| closed && run[k].e != run[(k + n - 1) % n].e).unwrap_or(0);
        let order: Vec<usize> = (0..n).map(|k| (first + k) % n).collect();
        for part in order.chunk_by(|&a, &b| run[a].e == run[b].e) {
            let s = part.iter().map(|&k| &run[k]).find(|s| !s.part).unwrap();
            for i in 0..2 {
                let (f, wi, pos, fw) = uses_of(&self.g, s.e).into_iter().find(|u| u.0 == s.f[i]).ok_or("blend: edge lost")?;
                let along = fw == s.fwd;
                // At a rim the face keeps the rest of the hole's boundary, now part of this one.
                let mut l: Vec<&[(usize, bool)]> = Vec::new();
                let own: Vec<(usize, bool)> = part.iter().map(|&k| (lines[k][i], along)).collect();
                for (j, &k) in part.iter().enumerate() {
                    match run[k].rim.as_ref().filter(|r| r.side == i) {
                        _ if fits[k].side() == Some(i) => {}
                        Some(r) => l.push(&r.rest),
                        None => l.push(&own[j..=j]),
                    }
                }
                if !along {
                    l.reverse();
                }
                let l = l.concat();
                self.g.faces[f].wires[wi].splice(pos..=pos, l);
                let holes: Vec<usize> = part.iter().filter_map(|&k| run[k].rim.as_ref()).filter(|r| r.side == i).map(|r| r.e).collect();
                let mut apart = Vec::new();
                for w in self.g.faces[f].wires.iter_mut() {
                    let Some(k) = w.iter().position(|x| x.0 == FRESH) else { continue };
                    w.rotate_left(k);
                    let n0 = w.iter().position(|x| holes.contains(&x.0)).ok_or("blend: a hole's boundary is broken")?;
                    let n1 = w.iter().rposition(|x| holes.contains(&x.0)).unwrap() + 1;
                    if w[n0..n1].iter().any(|x| !holes.contains(&x.0)) || w[1..].iter().any(|x| x.0 == FRESH) {
                        return Err("blend: a face falls into more than two parts".into());
                    }
                    apart.push(w[n1..].to_vec());
                    *w = w[1..n0].to_vec();
                }
                let fw = &mut self.g.faces[f].wires;
                fw.retain(|w| !w.iter().any(|x| holes.contains(&x.0)));
                for z in apart {
                    fw.push(z);
                    parted.push([f, lines[*part.first().unwrap()][i], lines[*part.last().unwrap()][i]]);
                }
                self.touched.push(f);
            }
        }
        for (k, end) in [(0, 0), (n - 1, 1)] {
            if closed {
                break;
            }
            let cap = match self.corner_end(&run[k], end, &surfs[k].0) {
                _ if run[k].fade == Some(end) => {
                    // The blend ends in the old vertex, with an edge that has no length.
                    let v = run[k].v[end];
                    self.g.edges.push(GEdge { curve: None, t0: 0.0, t1: 1.0, v0: v, v1: v, tol: self.tol, pcs: Vec::new().into() });
                    let p = vec![self.g.verts[v].p];
                    Cap { v: [v; 2], a: [run[k].span[end]; 2], cuts: vec![(self.g.edges.len() - 1, true)], side: [p.clone(), p], skip: Vec::new(), under: Vec::new() }
                }
                Some(c) => c?,
                None => self.end(&run[k], end, &surfs[k].0, &lines[k], &mut regions)?,
            };
            caps[k][end] = Some(cap);
        }
        // Contact lines between their ends, with parameter curves on curved faces.
        for (k, s) in run.iter().enumerate() {
            let (c0, c1) = (caps[k][0].as_ref().unwrap(), caps[k][1].as_ref().unwrap());
            for i in 0..2 {
                if fits[k].side() == Some(i) {
                    continue;
                }
                if s.sweep.is_none() && (!(c1.a[i] - c0.a[i] > 1e-6 * s.len) || c1.a[i] - c0.a[i] < 10.0 * self.tol) {
                    return Err("blend: the ends of a blend meet".into());
                }
                let (c, t0, t1) = match &s.sweep {
                    Some(w) => (w.lines[i].clone(), w.lt[i][0], w.lt[i][1]),
                    None => s.along(s.contact(i), c0.a[i], c1.a[i]),
                };
                if s.rim.as_ref().is_some_and(|r| r.side == i) {
                    continue;
                }
                let sf = &self.g.faces[s.f[i]].surf;
                let mut pcs = Vec::new();
                let mut dev = 0.0;
                if !matches!(sf, Surface::Plane(_)) {
                    let t = if s.fwd { old.edges[s.e].t0 } else { old.edges[s.e].t1 };
                    // A piece beside a seam lies on the other side of it than its edge's own faces.
                    let h = match s.free.as_ref().filter(|_| s.part).and_then(|b| b.contact_uv(b.t[0], i)) {
                        Some(uv) => uv,
                        None => {
                            let c = Ctx { g: old.clone(), touched: vec![], fresh: vec![], made: self.made.clone(), corners: vec![], legs: None, opened: vec![], ..*self };
                            c.uv_on(s.e, s.f[i], t)
                        }
                    };
                    let (pc, d) = pcurve(&c, t0, t1, sf, 1e-9 * self.scale, Some(h));
                    dev = d;
                    pcs.push((s.f[i], pc, None));
                } else if let Surface::Plane(ax) = sf {
                    for t in [t0, 0.5 * (t0 + t1), t1] {
                        dev = f64::max(dev, dot(sub(c.at(t), ax.o), ax.z).abs());
                    }
                }
                if dev > 100.0 * self.tol {
                    return Err("blend: a contact line leaves its face".into());
                }
                let e = lines[k][i];
                self.g.edges[e] = GEdge { curve: Some(c), t0, t1, v0: c0.v[i], v1: c1.v[i], tol: self.tol.max(1.5 * dev).max(s.sweep.as_ref().map_or(0.0, |w| 2.0 * w.off)), pcs: pcs.into() };
            }
        }
        for [f, a, b] in parted {
            let at = |l: usize| self.g.faces[f].wires.iter().position(|w| w.iter().any(|x| x.0 == l)).ok_or("blend: edge lost");
            let (y, z) = (at(a)?, at(b)?);
            if y == z {
                return Err("blend: a face does not come apart".into());
            }
            self.part_face(f, y, z)?;
        }
        // The strips removed from the faces: one for neighbouring segments on the same face.
        for i in 0..2 {
            let first = (0..n).find(|&k| closed && run[k].f[i] != run[(k + n - 1) % n].f[i]).unwrap_or(0);
            let mut k = 0;
            while k < n {
                let f = run[(first + k) % n].f[i];
                let mut j = k + 1;
                // Each by itself where they go all the way round a curved face: no single region there.
                let round = closed && !matches!(old.faces[f].surf, Surface::Plane(_)) && run.iter().all(|s| s.f[i] == f);
                while !round && j < n && run[(first + j) % n].f[i] == f {
                    j += 1;
                }
                let (mut poly, mut back): (Vec<P3>, Vec<P3>) = (Vec::new(), Vec::new());
                let mut skip = run_edges.clone();
                skip.extend(overs.iter().flat_map(|o| &o.hole));
                for q in (k..j).map(|q| (first + q) % n) {
                    let s = &run[q];
                    let ed = &old.edges[s.e];
                    let ec = ed.curve.as_ref().unwrap();
                    // Nothing in a contact line's place: the caps' boundaries meet.
                    let l = (fits[q].side() != Some(i)).then(|| match &s.sweep {
                        Some(w) => (&w.lines[i], w.lt[i][0], w.lt[i][1]),
                        None => { let l = &self.g.edges[lines[q][i]]; (l.curve.as_ref().unwrap(), l.t0, l.t1) }
                    });
                    let on = |x: f64| l.map(|(c, t0, t1)| c.at(t0 + (t1 - t0) * x));
                    if let Some(r) = &s.rim {
                        skip.push(r.e);
                        skip.extend(r.v.iter().flat_map(|&v| at_vertex(&old, &live, v)));
                    }
                    let m = if matches!(s.path, Path::Line { .. }) { 1 } else { 48 };
                    // A part of an edge's segment starts and ends at the edge's vertex.
                    let m = if s.sweep.is_some() { 48 } else { m };
                    if q == (first + k) % n {
                        let c = caps[q][0].as_ref().unwrap();
                        poly.extend(c.side[i].iter().rev());
                        skip.extend(&c.skip);
                    } else {
                        poly.push(old.verts[s.v[0]].p);
                    }
                    back.extend(on(0.0));
                    for x in (1..m).map(|x| x as f64 / m as f64) {
                        if !s.part {
                            poly.push(ec.at(ed.t0 + (ed.t1 - ed.t0) * if s.fwd { x } else { 1.0 - x }));
                        }
                        back.extend(on(x));
                    }
                    if q == (first + j - 1) % n {
                        let c = caps[q][1].as_ref().unwrap();
                        poly.extend(&c.side[i]);
                        skip.extend(&c.skip);
                        back.extend(on(1.0));
                    }
                    for x in s.v {
                        skip.extend(at_vertex(&old, &live, x).into_iter().filter(|&y| uses_of(&old, y).iter().any(|u| u.0 == f)));
                    }
                }
                poly.extend(back.into_iter().rev());
                regions.push((f, poly, skip));
                k = j;
            }
        }
        crate::gfillet::check_regions(&old, &regions, self.tol)?;
        let under: Vec<usize> = caps.iter().flatten().flatten().flat_map(|c| c.under.iter().copied()).collect();
        self.clear_corner(run, &old, &live, &under)?;
        if closed && overs.is_empty() && fits.iter().all(|f| *f == Fit::Free) {
            let joints: Vec<usize> = caps.iter().map(|c| c[1].as_ref().unwrap().cuts[0].0).collect();
            let one = self.whole_circle(run, &surfs, &lines, &joints)?;
            let one = if one.is_none() { self.whole_ring(run, &surfs, &lines, &joints)? } else { one };
            if let Some(f) = one {
                self.made.push(f);
                return Ok(());
            }
        }
        let mut faces: Vec<usize> = Vec::new();
        // The blend faces: contact line 0 against its use in the face, round over the cuts.
        for (k, s) in run.iter().enumerate() {
            let (surf, rev, mid) = &match s.spindle().filter(|_| fits[k] == Fit::Free) {
                Some(x) => x,
                None => surfs[k].clone(),
            };
            let (c0, c1) = (caps[k][0].as_ref().unwrap(), caps[k][1].as_ref().unwrap());
            let l = lines[k];
            // The first face is to the left of the run: whichever way it is turned, the blend face
            // has the same loop.
            let fw0 = *rev;
            let dir = [0, 1].map(|i| s.rim.as_ref().filter(|r| r.side == i).is_none_or(|r| r.along));
            // Loop: line 0 forward, end 1 from contact 0 to 1, line 1 back, end 0 from 1 to 0.
            let mut lp: Vec<(usize, bool)> = vec![(l[0], dir[0])];
            lp.extend(&c1.cuts);
            lp.push((l[1], !dir[1]));
            lp.extend(c0.cuts.iter().rev().map(|&(e, fw)| (e, !fw)));
            lp.retain(|x| x.0 != usize::MAX);
            if !fw0 {
                lp = lp.into_iter().rev().map(|(e, fw)| (e, !fw)).collect();
            }
            let mut uses: Vec<Use> = Vec::new();
            for (e, fw) in lp {
                let re = &self.g.edges[e];
                let Some(c) = &re.curve else {
                    let pc = match (s.fade, &s.sweep) {
                        (Some(end), Some(w)) => PCurve::Line { o: [w.t[end], 0.0], d: [0.0, 1.0] },
                        _ => tips[k].as_ref().and_then(|t| t.1.clone()).ok_or("blend: an edge without a curve")?,
                    };
                    let (a, b) = (pc.at(0.0), pc.at(1.0));
                    let (uv0, uv1) = if fw { (a, b) } else { (b, a) };
                    uses.push(Use { e, fw, pc, pc2: None, v0: re.v0, v1: re.v1, uv0, uv1 });
                    continue;
                };
                let mut dev = 0.0;
                let pc = match surf {
                    Surface::Plane(_) => PCurve::Line { o: [0.0; 2], d: [0.0; 2] },
                    // Contact lines and surface share their parameter.
                    Surface::Nurbs(_) if s.sweep.is_some() && s.tip.is_none() && l.contains(&e) => {
                        let i = usize::from(e != l[0]);
                        PCurve::Line { o: [0.0, i as f64], d: [if dir[i] { 1.0 } else { -1.0 }, 0.0] }
                    }
                    // Sections from a tip are the surface's own: in the tip no other parameter is told.
                    Surface::Nurbs(_) if s.over.is_some() && c0.cuts.iter().chain(&c1.cuts).any(|x| x.0 == e) => {
                        let t = s.sweep.as_ref().unwrap().t;
                        PCurve::Line { o: [t[usize::from(!c0.cuts.iter().any(|x| x.0 == e))], 0.0], d: [0.0, 1.0 / (re.t1 - re.t0)] }
                    }
                    sf @ (Surface::Extrusion(..) | Surface::Revolution(..)) if s.styled() && shape::straight(c, [re.t0, re.t1], sf, *mid, 1e-10 * self.scale).is_some() => {
                        shape::straight(c, [re.t0, re.t1], sf, *mid, 1e-10 * self.scale).unwrap()
                    }
                    sf => {
                        // A section from a tip: along the line of parameters it keeps further on.
                        let near = if tips[k].is_some() { sf.invert(c.at(0.5 * (re.t0 + re.t1)), Some(*mid)) } else { *mid };
                        // Its error adds to that of the joint: closer than the edge's tolerance.
                        let close = if s.styled() || s.law.is_some() { 0.3 } else { 1.0 };
                        let (pc, d) = pcurve(c, re.t0, re.t1, sf, close * 1e-9 * self.scale, Some(sf.invert(c.at(re.t0), Some(near))));
                        dev = d;
                        pc
                    }
                };
                let uv = |t: f64| match surf {
                    Surface::Plane(ax) => local2(ax, c.at(t)),
                    _ => pc.at(t),
                };
                let (a, b) = (uv(re.t0), uv(re.t1));
                let (v0, v1, uv0, uv1) = if fw { (re.v0, re.v1, a, b) } else { (re.v1, re.v0, b, a) };
                uses.push(Use { e, fw, pc, pc2: None, v0, v1, uv0, uv1 });
                self.strays(e, dev)?;
            }
            let nf = crate::gbool::faces_from_uses(&mut self.g, surf, *rev, self.tol, &uses, self.scale)?;
            if nf.len() != 1 {
                return Err("blend: the blend face did not close".into());
            }
            let sh = self.g.shells.iter().position(|x| x.contains(&s.f[0])).ok_or("blend: a face without a shell")?;
            self.g.shells[sh].push(nf[0]);
            faces.push(nf[0]);
        }
        self.made.extend(&faces);
        for o in &overs {
            self.pass_over(&run[o.k], o, lines[o.k][o.i], faces[o.k])?;
        }
        Ok(())
    }

    /// Where a contact line crosses a hole of its face, the segment is divided: over the hole the
    /// ball touches the part of the rim lying in the strip instead of the face.
    fn rims(&mut self, run: Vec<Seg>) -> R<Vec<Seg>> {
        if !self.fillet || !rims_on() {
            return Ok(run);
        }
        let mut out = Vec::new();
        let all: Vec<usize> = run.iter().map(|s| s.e).collect();
        for s in run {
            let flat = |g: &GBrep, f: usize| matches!(g.faces[f].surf, Surface::Plane(_));
            if s.sweep.is_some() || s.bent || !matches!(s.path, Path::Line { .. }) || !flat(&self.g, s.f[0]) || !flat(&self.g, s.f[1]) {
                out.push(s);
                continue;
            }
            // Pieces along the segment: from, to, rim segments between.
            let mut cuts: Vec<(f64, f64, Vec<Seg>)> = Vec::new();
            for i in 0..2 {
                let f = s.f[i];
                for w in self.g.faces[f].wires.clone() {
                    let Some(h) = self.dips(&s, i, &w, &all)? else { continue };
                    if let Some(c) = self.rim(&s, i, &h)? {
                        cuts.push(c);
                    }
                }
            }
            if cuts.is_empty() {
                out.push(s);
                continue;
            }
            cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut at = 0.0;
            let mut first = true;
            for (a0, a1, mid) in cuts {
                if a0 - at < 10.0 * self.tol || s.len - a1 < 10.0 * self.tol {
                    return Err("blend: a hole's rim reaches the end of a blend".into());
                }
                let mut q = s.clone();
                q.span = [at, a0];
                q.mitre = [first && s.mitre[0], false];
                if !first {
                    q.part = true;
                    q.v[0] = s.v[1];
                }
                out.push(q);
                out.extend(mid);
                first = false;
                at = a1;
            }
            let mut q = s.clone();
            q.span = [at, s.len];
            q.mitre[0] = false;
            q.part = true;
            q.v[0] = s.v[1];
            out.push(q);
        }
        Ok(out)
    }

    fn rim(&mut self, s: &Seg, i: usize, hole: &[usize]) -> R<Option<(f64, f64, Vec<Seg>)>> {
        let (mut cross, deep) = self.crossings(s, i, hole)?;
        // Clear of the strip (a hole near it is found by the region check), or not a plain rim.
        if cross.len() != 2 || deep > -1e-3 * s.t {
            return Ok(None);
        }
        // A boss's foot: the ball touches it from below.
        let boss = self.concave(s.f[i], cross[0].0) == Some(true);
        if boss && !over::on() {
            return Err("blend: the ball on a hole's rim cuts into its wall".into());
        }
        if deep < -0.95 * s.t {
            if dbg_on() {
                for &e in hole {
                    let ed = &self.g.edges[e];
                    eprintln!("  hole of face {} edge {e}: {:?} to {:?} {}", s.f[i], self.g.verts[ed.v0].p, self.g.verts[ed.v1].p, ed.curve.as_ref().map_or("none", kind_c));
                }
                eprintln!("  deep {deep}, crossings {}", cross.len());
            }
            return Err("blend: a hole reaches the blended edge".into());
        }
        // Split at the crossings, the later one on a common edge first.
        cross.sort_by(|a, b| b.1.total_cmp(&a.1));
        let mut ends = Vec::new();
        for &(e, t) in &cross {
            let ed = &self.g.edges[e];
            let m = 1e-6 * (ed.t1 - ed.t0);
            if t - ed.t0 < m || ed.t1 - t < m {
                return Err("blend: a hole's corner lies on the contact line".into());
            }
            let v = self.vert(self.g.edges[e].curve.as_ref().unwrap().at(t), 0.0);
            self.split_at(e, t, v);
            ends.push(v);
        }
        let g = &self.g;
        let w = g.faces[s.f[i]].wires.iter().find(|w| w.iter().any(|x| x.0 == cross[0].0)).unwrap().clone();
        let along = |v: usize| s.coords(g.verts[v].p).0;
        if along(ends[0]) > along(ends[1]) {
            ends.swap(0, 1);
        }
        // The wire from one crossing to the other, twice: the near part in the strip and the rest.
        let head = |x: &(usize, bool)| if x.1 { g.edges[x.0].v0 } else { g.edges[x.0].v1 };
        let chain = |from: usize, to: usize| -> R<Vec<(usize, bool)>> {
            let k = w.iter().position(|x| head(x) == from).ok_or("blend: a hole's boundary is broken")?;
            let mut l = Vec::new();
            for j in 0..w.len() {
                let x = w[(k + j) % w.len()];
                if j > 0 && head(&x) == to {
                    break;
                }
                l.push(x);
            }
            Ok(l)
        };
        let parts = [chain(ends[0], ends[1])?, chain(ends[1], ends[0])?];
        let own = parts.iter().position(|p| p.iter().any(|x| x.0 == s.e));
        let near = own.map(|k| 1 - k).or_else(|| parts.iter().position(|p| {
            let ed = &g.edges[p[0].0];
            s.across(i, s.coords(ed.curve.as_ref().unwrap().at(0.5 * (ed.t0 + ed.t1))).1) < 0.0
        })).ok_or("blend: a hole's rim is not in the strip")?;
        // In the outer boundary there is no rest: it comes apart there.
        let rest = if own.is_some() { vec![(FRESH, true)] } else { parts[1 - near].clone() };
        // The near part in run order, each edge with its direction along the run.
        let mut nb: Vec<(usize, bool)> = parts[near].clone();
        if near == 1 {
            nb = nb.into_iter().rev().map(|(e, fw)| (e, !fw)).collect();
        }
        // The section with the ball on a rim point: q at distance w from the edge on face i, the
        // ball's contact at distance b on the other face j, its centre r off that face.
        let j = 1 - i;
        let (di, dj) = (s.d[i], s.d[j]);
        let (co, si) = ((2.0 * s.half).cos(), (2.0 * s.half).sin());
        let mj = m2([di[0] / si, di[1] / si], dj, -co / si);
        let r = s.size;
        let mut segs: Vec<Seg> = Vec::new();
        for (n, &(e, fw)) in nb.iter().enumerate() {
            let ed = &g.edges[e];
            let c = ed.curve.clone().unwrap();
            let u = if fw { 1.0 } else { -1.0 };
            let rim = match (&c, fw) {
                (Curve::Line { .. } | Curve::Circle { .. } | Curve::Ellipse { .. }, true) => c.clone(),
                (Curve::Line { p, d }, false) => Curve::Line { p: *p, d: mul(*d, -1.0) },
                (Curve::Circle { ax, r }, false) => Curve::Circle { ax: Ax { y: mul(ax.y, -1.0), z: mul(ax.z, -1.0), ..*ax }, r: *r },
                (Curve::Ellipse { ax, a, b }, false) => Curve::Ellipse { ax: Ax { y: mul(ax.y, -1.0), z: mul(ax.z, -1.0), ..*ax }, a: *a, b: *b },
                _ => return Err("blend: a hole's rim is a free curve".into()),
            };
            let t = if fw { [ed.t0, ed.t1] } else { [-ed.t1, -ed.t0] };
            let at = |x: f64| {
                let q3 = c.at(u * x);
                let (a, q) = s.coords(q3);
                let w = d2(q, di);
                let k = r - w * si;
                let b = w * co + (r * r - k * k).max(0.0).sqrt();
                [q3, s.point(a, m2([dj[0] * b, dj[1] * b], mj, r)), s.point(a, [dj[0] * b, dj[1] * b])]
            };
            let sw = roll(&at, rim, i, t, r, 0.1 * self.tol)?;
            // The rim advances along the edge, and the wall below it stays clear of the ball's arc.
            let wall = self.other_face(e, s.f[i])?;
            let wf = &g.faces[wall];
            let sign = if wf.rev { -1.0 } else { 1.0 };
            let mut last = f64::NEG_INFINITY;
            for k in 0..=32 {
                let x = t[0] + (t[1] - t[0]) * k as f64 / 32.0;
                let [q, c, b] = at(x);
                let a = s.coords(q).0;
                if a <= last {
                    return Err("blend: a hole's rim turns back".into());
                }
                last = a;
                for f in (1..=16).filter(|_| !boss) {
                    let f = f as f64 / 16.0;
                    let p = madd(c, unit(add(mul(sub(q, c), 1.0 - f), mul(sub(b, c), f))), r);
                    let d = crate::gxsect::implicit(&wf.surf, p).ok_or("blend: a hole's wall is not analytic")? * sign;
                    if d > -1e-3 * f * dist(p, q) {
                        if dbg_on() {
                            eprintln!("rim of face {} at {x} in {t:?}: q {q:?} c {c:?} b {b:?}, {f} of the arc is {d:e} beyond wall {wall} {:?}", s.f[i], wf.surf);
                        }
                        return Err("blend: the ball on a hole's rim cuts into its wall".into());
                    }
                }
            }
            let v = if fw { [ed.v0, ed.v1] } else { [ed.v1, ed.v0] };
            let mut q = s.clone();
            q.sweep = Some(Box::new(sw));
            q.part = true;
            q.v = [s.v[1]; 2];
            q.mitre = [false; 2];
            q.rim = Some(Rim { side: i, e, along: fw, v, rest: if n == 0 { rest.clone() } else { Vec::new() } });
            segs.push(q);
        }
        Ok(Some((along(ends[0]), along(ends[1]), segs)))
    }

    /// Whether p lies near a corner in which the edge leaves a side edge of an end just beyond the contact line:
    /// so near to it that only the line itself tells.
    fn leaves_beside(&self, g: &GBrep, live: &[bool], s: &Seg, e: &GEdge, p: P3) -> bool {
        let Some(free) = &s.free else { return false };
        [e.v0, e.v1].into_iter().filter(|&u| dist(g.verts[u].p, p) < 0.25 * s.size).any(|u| {
            (0..2).any(|end| at_vertex(g, live, s.v[end]).into_iter().filter(|&x| x != s.e && (g.edges[x].v0 == u || g.edges[x].v1 == u)).any(|x| {
                let i = (0..2).find(|&i| uses_of(g, x).iter().any(|w| w.0 == s.f[i]));
                i.and_then(|i| free.covers(end, i, g.verts[u].p)).is_some_and(|c| !c.1 && c.0 < s.size)
            }))
        })
    }

    /// Whether p may lie in what the blend round an oblique corner takes away: below the flat face, within
    /// the corner's wall, and on the outer side of the blend.
    fn round_holds(&self, s: &Seg, p: P3) -> bool {
        let (Some(w), None, false) = (&s.sweep, &s.free, s.still || s.part || crate::budget::env_on!("BZK_NO_BLEND_ROUND_HOLDS")) else { return true };
        let Ok(h) = self.host(s) else { return true };
        let m = 1e-3 * s.size;
        let v = sub(p, h.cax.o);
        let rho = len(sub(v, mul(h.cax.z, dot(v, h.cax.z))));
        if dot(sub(p, h.pax.o), h.n) > m || h.side * (rho - h.r) > m {
            return false;
        }
        if let Some(o) = &s.over {
            // Beside the sections at its ends the walls' blends are.
            let d = [0, 1].map(|k| dot(sub(p, o.p), unit(w.lines[1 - o.side].d1(w.t[k]).1)));
            if d[0] < -m || d[1] > m {
                return false;
            }
        }
        let q = w.surf.invert(p, None);
        let n = unit(w.surf.normal(q[0], q[1]));
        let by = dot(sub(p, w.surf.at(q[0], q[1])), n) * if w.rev { -1.0 } else { 1.0 };
        !(by < -m)
    }

    /// Nothing else of the solid may reach into the removed corner: edges of faces apart from the run.
    /// Of the edges the ends cut, only what is left.
    fn clear_corner(&self, run: &[Seg], g: &GBrep, live: &[bool], under: &[usize]) -> R<()> {
        let left = live_edges(&self.g);
        let verts: Vec<usize> = run.iter().flat_map(|s| s.v.into_iter().chain(s.rim.iter().flat_map(|r| r.v))).chain(under.iter().copied()).chain(self.corners.iter().filter(|c| run.iter().any(|s| s.v.contains(&c.v))).flat_map(|c| c.at.iter().map(|x| x.1))).collect();
        let faces: Vec<usize> = run.iter().flat_map(|s| s.f).collect();
        let boxes: Vec<Vec<(P3, P3)>> = run
            .iter()
            .map(|s| {
                let none = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
                if let Some(w) = &s.sweep {
                    // Piece by piece round the contact lines and the edge.
                    let ed = &g.edges[s.e];
                    let c = ed.curve.as_ref().unwrap();
                    let row = |k: usize| {
                        let x = k as f64 / 16.0;
                        let [a, b] = [0, 1].map(|i| w.lines[i].at(w.t[0] + (w.t[1] - w.t[0]) * x));
                        // A part does not say where on the edge it lies: the points between, then.
                        let e = if s.part { mul(add(a, b), 0.5) } else { c.at(ed.t0 + (ed.t1 - ed.t0) * if s.fwd { x } else { 1.0 - x }) };
                        [a, b, e]
                    };
                    return (0..16)
                        .map(|k| {
                            let (mut lo, mut hi) = none;
                            for p in [row(k), row(k + 1)].concat() {
                                for j in 0..3 {
                                    lo[j] = lo[j].min(p[j] - s.size);
                                    hi[j] = hi[j].max(p[j] + s.size);
                                }
                            }
                            (lo, hi)
                        })
                        .collect();
                }
                // Along an arc piece by piece: one box round a whole rim would hold all within.
                let (n, sag) = if let Path::Arc { r, .. } = &s.path {
                    let n = (4.0 * s.len / r).ceil().clamp(1.0, 32.0);
                    (n as usize, 1.01 * (r + s.legs[0].max(s.legs[1])) * (1.0 - (0.5 * s.len / r / n).cos()))
                } else {
                    (1, 0.0)
                };
                (0..n)
                    .map(|k| {
                        let (mut lo, mut hi) = none;
                        for x in [k, k + 1] {
                            for q in [[0.0; 2], s.contact(0), s.contact(1)] {
                                let p = s.point(s.len * x as f64 / n as f64, q);
                                for j in 0..3 {
                                    lo[j] = lo[j].min(p[j] - sag);
                                    hi[j] = hi[j].max(p[j] + sag);
                                }
                            }
                        }
                        (lo, hi)
                    })
                    .collect()
            })
            .collect();
        for (i, e) in g.edges.iter().enumerate() {
            if !live[i] || !left[i] || verts.contains(&e.v0) || verts.contains(&e.v1) {
                continue;
            }
            let Some(c) = &e.curve else { continue };
            // Far from the whole run: no point of it need be looked at.
            if crate::gxsect::box_of_edge(e).is_some_and(|x| !boxes.iter().flatten().any(|b| (0..3).all(|j| x.0[j] <= b.1[j] && x.1[j] >= b.0[j]))) {
                continue;
            }
            let us = uses_of(g, i);
            if us.iter().any(|u| faces.contains(&u.0)) {
                continue; // on a blended face: the region check
            }
            let m = if matches!(c, Curve::Line { .. }) { 64 } else { 256 };
            let now = &self.g.edges[i];
            let (t0, t1) = (e.t0.max(now.t0), e.t1.min(now.t1));
            for k in 0..=m {
                let p = c.at(t0 + (t1 - t0) * k as f64 / m as f64);
                for (s, b) in run.iter().zip(&boxes) {
                    if s.rim.is_some() {
                        // The hole's wall is tested where the rim is made.
                        continue;
                    }
                    let near = b.iter().any(|b| (0..3).all(|j| p[j] >= b.0[j] && p[j] <= b.1[j]));
                    if s.sweep.is_some() {
                        // Nothing may come near that is not clearly out of the way.
                        if near && s.free.as_ref().is_none_or(|b| b.holds(p)) && still::holds(g, s, p) != Some(false) && self.round_holds(s, p) && !self.leaves_beside(g, live, s, e, p) {
                            if dbg_on() {
                                eprintln!("edge {i} at {p:?} near edge {}", s.e);
                            }
                            return Err("blend: another part of the solid is near a rounded corner".into());
                        }
                        continue;
                    }
                    if near {
                        let (a, q) = s.coords(p);
                        if a > 0.0 && a < s.len && s.in_corner(q, 10.0 * self.tol) {
                            return Err("blend: another part of the solid reaches the blend".into());
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Closes the run at an open end.
    fn end(&mut self, s: &Seg, end: usize, surf: &Surface, lines: &[usize; 2], regions: &mut Vec<(usize, Vec<P3>, Vec<usize>)>) -> R<Cap> {
        if s.sweep.is_some() {
            return self.oblique_end(s, end, regions);
        }
        // The contact lines stand where the edge was: the walk looks for the edge.
        let mut probe = s.clone();
        let mut side = [Vec::new(), Vec::new()];
        let mut skip = Vec::new();
        let (pieces, start) = {
            // With the edge itself in the two faces' wires.
            let mut back = self.g.clone();
            for i in 0..2 {
                for u in back.faces[s.f[i]].wires.iter_mut().flatten() {
                    if u.0 == lines[i] {
                        *u = (s.e, u.1 == s.fwd);
                    }
                }
            }
            let c = Ctx { g: back, touched: vec![], fresh: vec![], made: self.made.clone(), corners: vec![], legs: None, opened: vec![], ..*self };
            probe.e = s.e;
            let ex = [c.exit(&probe, end, 0), c.exit(&probe, end, 1)];
            if dbg_on() {
                c.show(s.v[end], &s.f);
                for i in 0..2 {
                    eprintln!("end {end} v{} at {:?} side {i} face {}: {:?}", s.v[end], c.g.verts[s.v[end]].p, s.f[i], ex[i].as_ref().map(|x| (x.a, x.s, &x.skipped, x.u)));
                }
            }
            let r = match &ex {
                [Some(a), Some(b)] => {
                    let both = c.walk(&probe, end, 0, a, Some(b), None).map(|p| (p, 0)).or_else(|e| c.walk(&probe, end, 1, b, Some(a), None).map(|p| (p, 1)).map_err(|_| e));
                    // A contact line that leaves its face far beyond a wall the other side stops at.
                    match both {
                        Ok(p) => Ok(p),
                        Err(e) => {
                            if dbg_on() {
                                eprintln!("  from both sides: {e}");
                            }
                            let at = |x: &Exit| Some(s.coords(c.g.edges[x.a].curve.as_ref()?.at(x.s)).0);
                            let w0 = c.walk(&probe, end, 0, a, None, at(b));
                            let w1 = c.walk(&probe, end, 1, b, None, at(a));
                            if dbg_on() {
                                eprintln!("  into walls: {:?}, {:?}", w0.as_ref().err(), w1.as_ref().err());
                            }
                            match (w0, w1) {
                                (Ok(p), Err(_)) if a.skipped.is_empty() => Ok((p, 0)),
                                (Err(_), Ok(p)) if b.skipped.is_empty() => Ok((p, 1)),
                                // Either side can close the end with its wall: the one met first.
                                (Ok(p), Ok(q)) if a.skipped.is_empty() && b.skipped.is_empty() && near_walls() => {
                                    let far = |p: &[Piece]| (s.coords(p.last().unwrap().to.1).0 - s.coords(c.g.verts[s.v[end]].p).0).abs();
                                    // Best where the wall's boundary on the other face is there already.
                                    let there = |p: &[Piece], i: usize| self.in_line(&c.g, s.f[i], s.v[end], p.last().unwrap().to.1).is_none();
                                    if (there(&p, 1), far(&p)) < (there(&q, 0), far(&q)) { Ok((p, 0)) } else { Ok((q, 1)) }
                                }
                                _ => Err(e),
                            }
                        }
                    }
                }
                [Some(a), None] => c.walk(&probe, end, 0, a, None, None).map(|p| (p, 0)),
                [None, Some(b)] => c.walk(&probe, end, 1, b, None, None).map(|p| (p, 1)),
                _ => Err("blend: neither side of an end closes".into()),
            };
            let (p, st) = r?;
            let mut skipped: Vec<usize> = Vec::new();
            for (i, x) in ex.iter().enumerate() {
                if let Some(x) = x {
                    // The far side's exit counts only if the walk ends there.
                    if i == st || [p.last().unwrap().to.2, p.last().unwrap().also].contains(&Some(x.a)) {
                        skipped.extend(&x.skipped);
                    }
                }
            }
            for (i, x) in ex.iter().enumerate() {
                side[i] = match x {
                    Some(x) if i == st || [p.last().unwrap().to.2, p.last().unwrap().also].contains(&Some(x.a)) => {
                        let mut l = Vec::new();
                        let mut u = s.v[end];
                        for &e in &x.skipped {
                            let ed = &c.g.edges[e];
                            let (t, z) = if ed.v0 == u { (ed.t1, ed.v1) } else { (ed.t0, ed.v0) };
                            l.extend(stretch(ed, u, t));
                            u = z;
                        }
                        skip.extend(&x.skipped);
                        skip.push(x.a);
                        l.extend(stretch(&c.g.edges[x.a], x.u, x.s));
                        l
                    }
                    _ => vec![c.g.verts[s.v[end]].p, p.last().unwrap().to.1],
                };
            }
            // Skipped edges leave the two blended faces.
            let mut to_drop: Vec<(usize, usize)> = Vec::new();
            for i in 0..2 {
                if let Some(x) = &ex[i] {
                    for &e in &x.skipped {
                        if skipped.contains(&e) {
                            to_drop.push((s.f[i], e));
                        }
                    }
                }
            }
            for (f, e) in to_drop {
                for w in self.g.faces[f].wires.iter_mut() {
                    w.retain(|x| x.0 != e);
                }
                // The face across a skipped edge must be on the walk.
                let o = c.other_face(e, f)?;
                if !p.iter().any(|x| x.f == o && x.gone.contains(&e)) {
                    return Err("blend: a face between the contact lines is left out".into());
                }
            }
            (p, st)
        };
        if dbg_on() {
            for p in &pieces {
                eprintln!("  face {}: {:?} -> {:?} gone {:?}", p.f, p.from, p.to, p.gone);
            }
        }
        let old = self.g.clone();
        let last = 1 - start;
        let v = s.v[end];
        // The corner each edge leaves from: the end still at a removed vertex.
        let dead: Vec<usize> = std::iter::once(v).chain(pieces.iter().flat_map(|p| p.gone.iter()).flat_map(|&e| [old.edges[e].v0, old.edges[e].v1])).collect();
        let p0 = &pieces[0];
        let first_v = self.vert(p0.from.1, 0.0);
        let corner = |a: usize, near: P3| -> R<usize> {
            let ed = &old.edges[a];
            let c: Vec<usize> = [ed.v0, ed.v1].into_iter().filter(|x| dead.contains(x)).collect();
            match c[..] {
                [x] => Ok(x),
                [x, y] => Ok(if dist(old.verts[x].p, near) <= dist(old.verts[y].p, near) { x } else { y }),
                _ => Err("blend: an edge at an end does not reach the corner".into()),
            }
        };
        let par = |a: usize, u: usize, p: P3| {
            let ed = &old.edges[a];
            ed.curve.as_ref().unwrap().project(p, Some(if ed.v0 == u { ed.t0 } else { ed.t1 }))
        };
        let u0 = corner(p0.from.2, p0.from.1)?;
        self.trim(p0.from.2, u0, par(p0.from.2, u0, p0.from.1), first_v)?;
        let mut cur = first_v;
        let mut cuts: Vec<(usize, bool)> = Vec::new();
        let (mut wall, mut side_skip) = (None, None);
        // The fresh edge the walk came over, from the blend to the old vertex.
        let mut came = None;
        for p in &pieces {
            let nv = self.vert(p.to.1, 0.0);
            let hint = if p.from.2 == FRESH {
                // As the face has its edge at the old vertex.
                let sf = &self.g.faces[p.f].surf;
                let q = sf.invert(p.from.1, None);
                match self.uv_at(&old, p.by, p.f, v) {
                    Some(h) => near_period(sf, q, h),
                    None => q,
                }
            } else {
                let u = corner(p.from.2, p.from.1)?;
                let c = Ctx { g: old.clone(), touched: vec![], fresh: vec![], made: self.made.clone(), corners: vec![], legs: None, opened: vec![], ..*self };
                c.uv_on(p.from.2, p.f, par(p.from.2, u, p.from.1))
            };
            let (c, t0, t1, dev, pb) = self.cut(s, surf, &old.faces[p.f].surf, (p.from.0, p.from.1), (p.to.0, p.to.1), hint)?;
            // An imported edge can lie off its faces by far more than the tolerance; the cut, pinned to
            // the point on the edge, then leaves the face beside it, and the two can cross there.
            let miss = dist(c.at(t0), self.g.verts[cur].p).max(dist(c.at(t1), p.to.1));
            if dbg_on() {
                eprintln!("  cut on face {}: misses its ends by {miss:e}, off by {dev:e}, from {:?} tolerance {:e}", p.f, p.from.1, self.tol);
            }
            // As far as the file itself puts that edge off its faces, and too little to matter for the blend.
            let file = [Some(p.from.2), p.to.2].into_iter().flatten().filter_map(|e| old.edges.get(e)).map(|e| e.tol).fold(0.0, f64::max);
            let slack = if file_slack() { (1.5 * file).min(1e-3 * s.t) } else { 0.0 };
            if miss.max(dev) > slack.max(50.0 * self.tol) {
                return Err("blend: an edge at an end lies off its face".into());
            }
            let e = self.edge((c, t0, t1), cur, nv);
            self.g.edges[e].tol = self.tol.max(1.5 * dev);
            if let Some(pb) = pb {
                self.g.edges[e].pcs.push((p.f, pb, None));
            } else if !matches!(old.faces[p.f].surf, Surface::Plane(_)) {
                return Err("blend: a cut without a parameter curve".into());
            }
            cuts.push((e, true));
            let cc = self.g.edges[e].curve.clone().unwrap();
            let mut poly: Vec<P3> = Vec::new();
            let piece = |a: usize, u: usize, q: P3| -> Vec<P3> {
                let ed = &old.edges[a];
                let (n0, t) = (if ed.v0 == u { ed.t0 } else { ed.t1 }, par(a, u, q));
                let c = ed.curve.as_ref().unwrap();
                let m = if matches!(c, Curve::Line { .. }) { 1 } else { 32 };
                (0..=m).map(|k| c.at(n0 + (t - n0) * k as f64 / m as f64)).collect()
            };
            if p.from.2 == FRESH {
                poly.extend([old.verts[v].p, p.from.1]);
            } else {
                poly.extend(piece(p.from.2, corner(p.from.2, p.from.1)?, p.from.1));
            }
            let m = if matches!(cc, Curve::Line { .. }) { 1 } else { 32 };
            poly.extend((1..m).map(|k| cc.at(t0 + (t1 - t0) * k as f64 / m as f64)));
            let mut skip = vec![p.by];
            skip.extend(&p.gone);
            if let Some(x) = came {
                self.lay(x, p.f, p.by, v, &old)?;
            }
            // Into the face: the cut, after the fresh edge if the walk came over one.
            let mut path: Vec<(usize, bool)> = came.take().map(|x| (x, false)).into_iter().collect();
            path.push((e, true));
            // The next edge of the face at the old vertex, when the walk does not cut one.
            let beside = || -> R<usize> {
                let by = p.gone.last().copied().unwrap_or(p.by);
                let w = old.faces[p.f].wires.iter().find(|w| w.iter().any(|x| x.0 == by)).unwrap();
                let (k, a_first) = arrive(&old, w, v, by).ok_or("blend: a wall without a corner")?;
                Ok(if a_first { w[(k + 1) % w.len()].0 } else { w[k].0 })
            };
            // Back along the removed edges.
            let back = |poly: &mut Vec<P3>, mut u: usize| {
                for &e in p.gone.iter().rev() {
                    let ed = &old.edges[e];
                    let c = ed.curve.as_ref().unwrap();
                    let (a, z) = if ed.v0 == u { (ed.t0, ed.t1) } else { (ed.t1, ed.t0) };
                    poly.extend((1..=16).map(|k| c.at(a + (z - a) * k as f64 / 16.0)));
                    u = if ed.v0 == u { ed.v1 } else { ed.v0 };
                }
            };
            match p.to.2 {
                Some(FRESH) => {
                    let (a, b) = (p.to.1, old.verts[v].p);
                    poly.push(a);
                    let ne = self.edge((Curve::Line { p: a, d: unit(sub(b, a)) }, 0.0, dist(a, b)), nv, v);
                    self.lay(ne, p.f, p.by, v, &old)?;
                    path.push((ne, true));
                    let b = beside()?;
                    skip.push(b);
                    self.splice(p.f, p.by, b, &[], &path)?;
                    came = Some(ne);
                }
                Some(b) => {
                    let ub = corner(b, p.to.1)?;
                    poly.extend(piece(b, ub, p.to.1).into_iter().rev());
                    back(&mut poly, ub);
                    skip.push(b);
                    self.trim(b, ub, par(b, ub, p.to.1), nv)?;
                    self.splice(p.f, p.by, b, &p.gone, &path)?;
                }
                None => {
                    // Into a wall: a new edge from the contact to the old vertex, between the wall
                    // and the second blended face.
                    poly.push(p.to.1);
                    if dist(p.to.1, old.verts[v].p) < 10.0 * self.tol {
                        return Err("blend: the blend ends at a wall's corner".into());
                    }
                    if !p.gone.is_empty() {
                        poly.push(old.verts[v].p);
                        back(&mut poly, v);
                    }
                    let b = beside()?;
                    if let Some((o, m, ne)) = self.wall_in_line(&old, s, last, p.f, b, v, nv, p.to.1)? {
                        skip.push(b);
                        side_skip = Some(o);
                        path.push(ne);
                        self.splice(p.f, p.by, b, &p.gone, &path)?;
                        self.splice(m.0, o, m.1, &[], &[ne])?;
                    } else {
                        let ne = self.wall_edge(&old, p.f, s.f[last], b, v, nv, p.to.1)?;
                        skip.push(b);
                        path.push(ne);
                        self.splice(p.f, p.by, b, &p.gone, &path)?;
                        wall = Some(ne);
                    }
                }
            }
            regions.push((p.f, poly, skip));
            if let Some(o) = p.also {
                let u = corner(o, p.to.1)?;
                self.trim(o, u, par(o, u, p.to.1), nv)?;
            }
            cur = nv;
        }
        // The wall's new edge in the second blended face, between the contact line and the old
        // boundary.
        if let Some(ne) = wall {
            let f = s.f[last];
            let l = lines[last];
            let w = self.g.faces[f].wires.iter_mut().find(|w| w.iter().any(|x| x.0 == l)).ok_or("blend: edge lost")?;
            let k = w.iter().position(|x| x.0 == l).unwrap();
            // The line runs with the run: its end 1 is met forwards.
            if w[k].1 == (end == 1) {
                w.insert(k + 1, ne);
            } else {
                w.insert(k, (ne.0, !ne.1));
            }
            self.touched.push(f);
        }
        skip.extend(side_skip);
        let mut vs = [first_v, cur];
        let pts = [pieces[0].from.1, pieces.last().unwrap().to.1];
        let mut a = [s.coords(pts[0]).0, s.coords(pts[1]).0];
        if start == 1 {
            vs.swap(0, 1);
            a.swap(0, 1);
            cuts = cuts.into_iter().rev().map(|(e, fw)| (e, !fw)).collect();
        }
        Ok(Cap { v: vs, a, cuts, side, skip, under: Vec::new() })
    }

    /// Parameters of an edge's end v on a face.
    fn uv_at(&self, old: &GBrep, e: usize, f: usize, v: usize) -> Option<P2> {
        let ed = old.edges.get(e)?;
        let t = if ed.v0 == v { ed.t0 } else { ed.t1 };
        let c = Ctx { g: old.clone(), touched: vec![], fresh: vec![], made: vec![], corners: vec![], legs: None, opened: vec![], ..*self };
        ed.curve.as_ref().map(|_| c.uv_on(e, f, t))
    }

    /// The parameter curve of a new edge that ends in vertex v on a curved face f, whose edge `by`
    /// ends there too.
    fn lay(&mut self, e: usize, f: usize, by: usize, v: usize, old: &GBrep) -> R<()> {
        let sf = &old.faces[f].surf;
        if matches!(sf, Surface::Plane(_)) {
            return Ok(());
        }
        let at = self.uv_at(old, by, f, v).ok_or("blend: an edge without a curve")?;
        let ed = &self.g.edges[e];
        let c = ed.curve.as_ref().unwrap();
        let start = if ed.v0 == v { at } else { near_period(sf, sf.invert(c.at(ed.t0), Some(at)), at) };
        let (pc, dev) = pcurve(c, ed.t0, ed.t1, sf, 1e-9 * self.scale, Some(start));
        let end = pc.at(if ed.v0 == v { ed.t0 } else { ed.t1 });
        if dev > 10.0 * self.tol || (end[0] - at[0]).abs().max((end[1] - at[1]).abs()) > 1e-6 * (1.0 + self.scale) {
            return Err("blend: an edge does not lie on its face".into());
        }
        self.g.edges[e].tol = self.g.edges[e].tol.max(1.5 * dev);
        self.g.edges[e].pcs.push((f, pc, None));
        Ok(())
    }

    /// The edge of face o at vertex v that passes through q, and q's parameter on it.
    fn in_line(&self, g: &GBrep, o: usize, v: usize, q: P3) -> Option<(usize, f64)> {
        g.faces[o].wires.iter().flatten().find_map(|x| {
            let ed = &g.edges[x.0];
            let c = ed.curve.as_ref()?;
            if ed.v0 == ed.v1 || (ed.v0 != v && ed.v1 != v) || !matches!(c, Curve::Line { .. } | Curve::Circle { .. } | Curve::Ellipse { .. }) {
                return None;
            }
            let t = c.project(q, Some(if ed.v0 == v { ed.t0 } else { ed.t1 }));
            (t > ed.t0.min(ed.t1) && t < ed.t0.max(ed.t1) && dist(c.at(t), q) < 10.0 * self.tol && dist(g.verts[v].p, q) > 10.0 * self.tol).then_some((x.0, t))
        })
    }

    /// The wall f, continued, can meet the second blended face right in that face's own edge at v (the walls
    /// of a pyramid whose foot lies in the wall's plane). No edge is new then: the piece of that edge up to
    /// the contact point q joins the wall to the face m beyond instead. Returns the edge, m with
    /// its next edge at v, and the piece between q and v (true from q). b is the wall's edge at v.
    #[allow(clippy::too_many_arguments)]
    fn wall_in_line(&mut self, old: &GBrep, s: &Seg, last: usize, f: usize, b: usize, v: usize, nv: usize, q: P3) -> R<Option<(usize, (usize, usize), (usize, bool))>> {
        let Some((o, tq)) = self.in_line(old, s.f[last], v, q) else { return Ok(None) };
        let m = self.other_in(old, o, s.f[last]).ok_or("blend: edge lost")?;
        if m == f || !wall_lines() {
            return Err("blend: the blend runs back over an edge at a wall".into());
        }
        let w = old.faces[m].wires.iter().find(|w| w.iter().any(|x| x.0 == o)).ok_or("blend: edge lost")?;
        let (k, first) = arrive(old, w, v, o).ok_or("blend: a wall without a corner")?;
        let next = if first { w[(k + 1) % w.len()].0 } else { w[k].0 };
        let ed = &old.edges[o];
        let tv = if ed.v0 == v { ed.t0 } else { ed.t1 };
        self.trim(o, v, tq, nv)?;
        let c = ed.curve.clone().unwrap();
        let from = tq < tv;
        let ne = if from { self.edge((c, tq, tv), nv, v) } else { self.edge((c, tv, tq), v, nv) };
        self.g.edges[ne].tol = ed.tol.max(self.tol);
        // On m as before, on the wall from where its edge ends in v.
        self.g.edges[ne].pcs.extend(ed.pcs.iter().filter(|x| x.0 == m).cloned());
        self.lay(ne, f, b, v, old)?;
        Ok(Some((o, (m, next), (ne, from))))
    }

    /// The new edge between a wall f and the face `o` beside the blend, from the contact point q (vertex
    /// nv) to the old vertex v: where the two have edge b there, that edge goes on; else a line of two
    /// flat faces. With its direction: true from nv to v.
    #[allow(clippy::too_many_arguments)]
    fn wall_edge(&mut self, old: &GBrep, f: usize, o: usize, b: usize, v: usize, nv: usize, q: P3) -> R<(usize, bool)> {
        let vp = old.verts[v].p;
        let flat = |f: usize| matches!(old.faces[f].surf, Surface::Plane(_));
        if flat(f) && flat(o) {
            return Ok((self.edge((Curve::Line { p: q, d: unit(sub(vp, q)) }, 0.0, dist(q, vp)), nv, v), true));
        }
        let bad = "blend: the blend runs into a curved wall";
        let ed = &old.edges[b];
        let c = ed.curve.clone().ok_or(bad)?;
        // Or with a face flush with o.
        let beside = |x: usize| x == o || match (&old.faces[x].surf, &old.faces[o].surf) {
            (Surface::Plane(a), Surface::Plane(b)) => len(cross(a.z, b.z)) < 1e-9 && dot(sub(a.o, b.o), b.z).abs() < self.tol,
            _ => false,
        };
        if !self.other_in(old, b, f).is_some_and(beside) || !matches!(c, Curve::Line { .. } | Curve::Circle { .. } | Curve::Ellipse { .. }) || !curved_walls() {
            return self.wall_curve(old, f, o, b, v, nv, q);
        }
        let (tv, out) = if ed.v0 == v { (ed.t0, -1.0) } else { (ed.t1, 1.0) };
        let mut tq = c.project(q, Some(tv));
        // On from the vertex, not back over the edge.
        if let Some(p) = c.period() {
            while (tq - tv) * out < 0.0 {
                tq += out * p;
            }
            if (tq - tv).abs() > 0.5 * p {
                return Err(bad.into());
            }
        }
        if (tq - tv) * out <= 0.0 || dist(c.at(tq), q) > 10.0 * self.tol {
            return Err(bad.into());
        }
        let e = if out < 0.0 { self.edge((c.clone(), tq, tv), nv, v) } else { self.edge((c.clone(), tv, tq), v, nv) };
        for x in [f, o] {
            if flat(x) {
                continue;
            }
            // Its parameters go on from the old edge's.
            let at = { let k = Ctx { g: old.clone(), touched: vec![], fresh: vec![], made: self.made.clone(), corners: vec![], legs: None, opened: vec![], ..*self }; k.uv_on(b, x, tv) };
            let sf = &old.faces[x].surf;
            let (t0, t1) = (tv.min(tq), tv.max(tq));
            let start = if out < 0.0 { let r = sf.invert(c.at(tq), Some(at)); near_period(sf, r, at) } else { at };
            let (pc, dev) = pcurve(&c, t0, t1, sf, 1e-9 * self.scale, Some(start));
            let end = pc.at(tv);
            if dev > 10.0 * self.tol || (end[0] - at[0]).abs().max((end[1] - at[1]).abs()) > 1e-6 * (1.0 + self.scale) {
                return Err(bad.into());
            }
            self.g.edges[e].tol = self.g.edges[e].tol.max(1.5 * dev);
            self.g.edges[e].pcs.push((x, pc, None));
        }
        Ok((e, out < 0.0))
    }

    /// The new edge between a wall f and the face o where the two, continued, meet in a curve no edge has
    /// yet: from q (vertex nv) to v, solved in planes across the line from one to the other.
    #[allow(clippy::too_many_arguments)]
    fn wall_curve(&mut self, old: &GBrep, f: usize, o: usize, b: usize, v: usize, nv: usize, q: P3) -> R<(usize, bool)> {
        let bad = "blend: the blend runs into a curved wall";
        if !wall_curves() {
            return Err(bad.into());
        }
        let vp = old.verts[v].p;
        let l = dist(q, vp);
        let along = mul(sub(vp, q), 1.0 / l);
        let eps = 1e-13 * self.scale;
        let sf = [f, o].map(|x| Level::new(&old.faces[x].surf, 4.0 * l));
        let slope = |x: &Level, p: P3| {
            let h = 1e-4 * l;
            [0, 1, 2].map(|k| {
                let mut d = [0.0; 3];
                d[k] = h;
                (x.at(add(p, d)) - x.at(sub(p, d))) / (2.0 * h)
            })
        };
        let on = |x: f64| -> P3 {
            let at = madd(q, along, x * l);
            let mut p = at;
            for _ in 0..30 {
                let n = [slope(&sf[0], p), slope(&sf[1], p)];
                // At a slight angle the two faces do not say where they meet.
                if !(len(cross(n[0], n[1])) > 0.05) {
                    return [f64::NAN; 3];
                }
                let Some(d) = free::solve3([n[0], n[1], along], [-sf[0].at(p), -sf[1].at(p), -dot(sub(p, at), along)]) else { return [f64::NAN; 3] };
                p = add(p, d);
                if !(len(d) > eps) {
                    break;
                }
            }
            if dist(p, at) < 0.3 * l { p } else { [f64::NAN; 3] }
        };
        // The file's vertex is where the faces' own edges say; the curve must end there.
        if !(dist(on(0.0), q) < 10.0 * self.tol && dist(on(1.0), vp) < 50.0 * self.tol) {
            return Err(bad.into());
        }
        let (c, t0, t1) = crate::gfillet_sweep::through(&on, 0.1 * self.tol)?;
        // Not back over an edge that is there.
        let out = unit(sub(c.at(t1 - 1e-3 * (t1 - t0)), vp));
        let edges = at_vertex(old, &live_edges(old), v);
        if edges.into_iter().any(|e| uses_of(old, e).iter().any(|u| u.0 == f || u.0 == o) && away(old, e, v).is_some_and(|d| dot(unit(d), out) > 1.0 - 1e-6)) {
            return Err(bad.into());
        }
        let e = self.edge((c, t0, t1), nv, v);
        self.g.edges[e].tol = self.tol.max(1.5 * dist(on(1.0), vp));
        self.lay(e, f, b, v, old)?;
        let by = old.faces[o].wires.iter().flatten().map(|x| x.0).find(|&e| old.edges[e].v0 == v || old.edges[e].v1 == v).ok_or(bad)?;
        self.lay(e, o, by, v, old)?;
        Ok((e, true))
    }

    fn other_in(&self, g: &GBrep, e: usize, f: usize) -> Option<usize> {
        uses_of(g, e).iter().map(|u| u.0).find(|&x| x != f)
    }

    /// Every edge joins two faces that use it in opposite directions, and the changed faces'
    /// boundaries meet end to end without crossing.
    fn check(&self) -> R<()> {
        let g = &self.g;
        let mut cnt: Vec<(u32, i32)> = vec![(0, 0); g.edges.len()];
        for f in &g.faces {
            for &(e, fw) in f.wires.iter().flatten() {
                cnt[e].0 += 1;
                cnt[e].1 += if fw != f.rev { 1 } else { -1 };
            }
        }
        // Singular edges (a cone's tip) have one use.
        if let Some(e) = (0..cnt.len()).find(|&e| cnt[e].0 != 0 && g.edges[e].curve.is_some() && (cnt[e].0 != 2 || cnt[e].1 != 0)) {
            if dbg_on() {
                eprintln!("edge {e} {:?} fresh {} uses {:?}", g.edges[e], self.fresh.contains(&e), uses_of(g, e).iter().map(|u| (u.0, u.3, g.faces[u.0].rev)).collect::<Vec<_>>());
            }
            return Err("blend: an edge of the result does not join two faces".into());
        }
        let mut faces = self.touched.clone();
        faces.sort_unstable();
        faces.dedup();
        for f in faces {
            let fc = &g.faces[f];
            // Samples of each use, in order: (use id, whether its edge is new).
            let mut polys: Vec<Vec<P2>> = Vec::new();
            let mut fresh: Vec<bool> = Vec::new();
            let mut e_of: Vec<usize> = Vec::new();
            let mut ends: Vec<(usize, usize)> = Vec::new();
            for w in &fc.wires {
                for (k, &(e, fw)) in w.iter().enumerate() {
                    let ed = &g.edges[e];
                    let (nx, nfw) = w[(k + 1) % w.len()];
                    let end = if fw { ed.v1 } else { ed.v0 };
                    let start = if nfw { g.edges[nx].v0 } else { g.edges[nx].v1 };
                    if end != start {
                        return Err("blend: a face boundary does not close".into());
                    }
                    ends.push((ed.v0, ed.v1));
                    let m = match &ed.curve {
                        Some(Curve::Line { .. }) if matches!(fc.surf, Surface::Plane(_)) => 1,
                        _ => 64,
                    };
                    polys.push((0..=m).filter_map(|j| {
                        let t = ed.t0 + (ed.t1 - ed.t0) * j as f64 / m as f64;
                        match &fc.surf {
                            Surface::Plane(ax) => ed.curve.as_ref().map(|c| local2(ax, c.at(t))),
                            _ => ed.pcs.iter().find(|x| x.0 == f).map(|x| (if fw { &x.1 } else { x.2.as_ref().unwrap_or(&x.1) }).at(t)),
                        }
                    }).collect());
                    fresh.push(self.fresh.contains(&e));
                    e_of.push(e);
                }
            }
            // Boundaries that go round an axis come in pairs. One alone: a cut has gone round the wrong
            // side of a wall, where the face is not.
            if let Surface::Cyl(..) | Surface::Cone(..) = fc.surf {
                let turned: f64 = polys.iter().zip(fc.wires.iter().flatten()).map(|(p, u)| p.last().map_or(0.0, |q| q[0] - p[0][0]) * if u.1 { 1.0 } else { -1.0 }).sum();
                if turned.abs() > PI {
                    return Err("blend: a cut goes round the wrong side of a wall".into());
                }
            }
            let at3 = |q: P2| fc.surf.at(q[0], q[1]);
            // Metric directions of the uses at their ends, to tell a clean corner from a cusp.
            let near = |p: P3, i: usize, j: usize| {
                [ends[i].0, ends[i].1].into_iter().any(|v| {
                    let d = dist(p, g.verts[v].p);
                    if v != ends[j].0 && v != ends[j].1 {
                        return d <= 100.0 * self.tol.max(g.verts[v].tol);
                    }
                    let at = |k: usize| {
                        let (a, b) = (at3(polys[k][0]), at3(polys[k][polys[k].len() - 1]));
                        let (a, b) = if ends[k].0 == ends[k].1 || dist(a, g.verts[v].p) <= dist(b, g.verts[v].p) { (a, at3(polys[k][1])) } else { (b, at3(polys[k][polys[k].len() - 2])) };
                        unit(sub(b, a))
                    };
                    // Edges leaving a vertex at an angle do not meet again beside it.
                    let clean = ends[i].0 != ends[i].1 && ends[j].0 != ends[j].1 && len(cross(at(i), at(j))) > 0.1;
                    d <= if clean { 30.0 * self.tol } else { 100.0 * self.tol.max(g.verts[v].tol) }
                })
            };
            // Only where the boxes meet, of the uses and then of their chords.
            let boxed = |p: &[P2]| p.iter().fold([f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY], |b, q| [b[0].min(q[0]), b[1].min(q[1]), b[2].max(q[0]), b[3].max(q[1])]);
            let sl = self.tol;
            let apart = |a: &[f64; 4], b: &[f64; 4]| a[0] > b[2] + sl || b[0] > a[2] + sl || a[1] > b[3] + sl || b[1] > a[3] + sl;
            let boxes: Vec<[f64; 4]> = polys.iter().map(|p| boxed(p)).collect();
            for i in 0..polys.len() {
                for j in 0..polys.len() {
                    if !fresh[i] || (fresh[j] && j <= i) || i == j || apart(&boxes[i], &boxes[j]) {
                        continue;
                    }
                    for a in polys[i].windows(2) {
                        let ba = boxed(a);
                        if apart(&ba, &boxes[j]) {
                            continue;
                        }
                        for b in polys[j].windows(2) {
                            if b[0][0].min(b[1][0]) > ba[2] + sl || b[0][0].max(b[1][0]) < ba[0] - sl || b[0][1].min(b[1][1]) > ba[3] + sl || b[0][1].max(b[1][1]) < ba[1] - sl {
                                continue;
                            }
                            let (o, r, q, w) = (a[0], s2(a[1], a[0]), b[0], s2(b[1], b[0]));
                            let k = cr2(r, w);
                            let (lr, lw) = (r[0].hypot(r[1]), w[0].hypot(w[1]));
                            if k.abs() <= 1e-9 * lr * lw {
                                // One along the other: nothing is left of the face between them.
                                let along = |x: P2| (x[0] * r[0] + x[1] * r[1]) / (lr * lr);
                                let (x, y) = (along(s2(q, o)), along(s2(b[1], o)));
                                let (lo, hi) = (x.min(y).max(0.0), x.max(y).min(1.0));
                                if hi > lo && e_of[i] != e_of[j] {
                                    let on = |t: f64| (at3(m2(o, r, t)), at3(m2(q, w, if y == x { 0.0 } else { (t - x) / (y - x) })));
                                    let ((a0, b0), (a1, b1)) = (on(lo), on(hi));
                                    if dist(a0, a1) > 200.0 * self.tol && dist(a0, b0).max(dist(a1, b1)) <= self.tol {
                                        return Err("blend: a changed face's boundary runs along itself".into());
                                    }
                                }
                                continue;
                            }
                            let (t, u) = (cr2(s2(q, o), w) / k, cr2(s2(q, o), r) / k);
                            if t > 0.0 && t < 1.0 && u > 0.0 && u < 1.0 {
                                let p = at3(m2(o, r, t));
                                // Meeting at a shared vertex is no crossing.
                                if !near(p, i, j) && !near(p, j, i) {
                                    if dbg_on() {
                                        eprintln!("face {f}: uses {i} and {j} cross at {p:?}, ends {:?} {:?}", ends[i], ends[j]);
                                    }
                                    crate::gfillet_cut::over_rim(Some(p));
                                    return Err("blend: a changed face's boundary crosses itself".into());
                                }
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

/// Parameters moved by whole periods to lie nearest h.
fn near_period(s: &Surface, q: P2, h: P2) -> P2 {
    let m = |x: f64, h: f64, p: Option<f64>| p.map_or(x, |p| x + p * ((h - x) / p).round());
    [m(q[0], h[0], s.uperiod()), m(q[1], h[1], s.vperiod())]
}

/// End faces that meet in a new edge from the end vertex (off: BZK_NO_BLEND_JUMP).
fn jumps_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_JUMP").is_none())
}

/// Runs that go on with a slight turn, and end at a larger one (off: BZK_NO_BLEND_SLIGHT_TURN).
fn slight_turns() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_SLIGHT_TURN").is_none())
}

/// End faces that are parts of one round surface and join in the corner (off: BZK_NO_BLEND_ONE_SURFACE).
fn one_surface() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_ONE_SURFACE").is_none())
}

/// Blends that run into walls tangent to their side face (off: BZK_NO_BLEND_TANGENT_WALL).
fn tangent_walls() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_TANGENT_WALL").is_none())
}

/// Ends on edges that the file has off their faces (off: BZK_NO_BLEND_FILE_SLACK).
fn file_slack() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_FILE_SLACK").is_none())
}

/// Curved walls that meet the face beside the blend in a new curve (off: BZK_NO_BLEND_WALL_CURVE).
fn wall_curves() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_WALL_CURVE").is_none())
}

/// Walls that meet the face beside the blend in an edge it has (off: BZK_NO_BLEND_WALL_LINE).
fn wall_lines() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_WALL_LINE").is_none())
}

/// Ends that a wall on either side could close (off: BZK_NO_BLEND_NEAR_WALL).
fn near_walls() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_NEAR_WALL").is_none())
}

/// Blends that run into curved walls (off: BZK_NO_BLEND_CURVED_WALL).
fn curved_walls() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_CURVED_WALL").is_none())
}

/// Balls wider than the rounded corner they go round (off: BZK_NO_BLEND_SPINDLE).
fn spindles() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_SPINDLE").is_none())
}

/// Off: BZK_NO_BLEND_FADE.
fn fades_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_FADE").is_none())
}

fn rims_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_RIMS").is_none())
}

/// Whether a continuation far beyond the picked edges is refused (opt-in, for comparison). By
/// default a blend follows its tangent edges to their end, however far that is.
fn bounded() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_CHAIN_NEAR").is_some())
}

pub(crate) use body::pieces;
pub(crate) use shape::Style;
pub(crate) use tool::Changing;
pub(crate) use with::blend_with;
pub(crate) use free::{Level, carried, traced};
pub(crate) use vary::blend_linear;

/// Blends of whole circles as runs.
pub(crate) fn rounds_on() -> bool {
    round::on()
}

/// What a blend is made with.
pub(crate) struct Shape {
    /// The ball's radius, or a chamfer's leg on both faces.
    pub(crate) size: f64,
    pub(crate) fillet: bool,
    pub(crate) legs: Option<Legs>,
    /// The radius goes linearly from the first value at the start of the edge's curve to the second at its
    /// end (one edge only; `size` is the larger one).
    pub(crate) taper: Option<[f64; 2]>,
}

/// A chamfer's legs on the given faces of its edges and on the other ones.
#[derive(Clone)]
pub(crate) struct Legs {
    pub(crate) first: f64,
    pub(crate) second: Second,
    /// Edges with the face the first leg lies on.
    pub(crate) on: Vec<(usize, usize)>,
}

#[derive(Clone, Copy)]
pub(crate) enum Second {
    Leg(f64),
    /// The angle between the chamfer and the first face.
    Angle(f64),
}

impl Legs {
    /// The second leg, the faces meeting at an angle `open` in the solid.
    fn second(&self, open: f64) -> R<f64> {
        match self.second {
            Second::Leg(l) => Ok(l),
            Second::Angle(a) => {
                // The triangle of the edge and the two contacts.
                let b = PI - open - a;
                if !(a > 1e-6 && b > 1e-6) {
                    return Err("blend: the chamfer's angle does not reach the second face".into());
                }
                Ok(self.first * a.sin() / b.sin())
            }
        }
    }
}

/// No run goes on beyond the picked edges.
pub(crate) const ENDS_HERE: &str = "blend: no run continues";

/// Blends the runs through the given edges one after another. With `continued` only if one of them
/// goes on beyond the picked edges; runs that meet at a sharp vertex are then left to the direct
/// construction first, which ends at the picked edges (see `meet::first`).
impl Ctx {
    /// Radii linear along a whole run over pieces of one line or one circle. Where the edge's curvature
    /// changes, the balls' centres would change their pace, and the blend would break.
    fn taper_over(&self, run: &mut [Seg], r: [f64; 2]) -> R<()> {
        let curve = |s: &Seg| self.g.edges[s.e].curve.as_ref();
        let one = curve(&run[0]).ok_or("blend: an edge without a curve")?;
        let on = |s: &Seg| match (one, curve(s)) {
            (Curve::Line { .. }, Some(Curve::Line { .. })) => true,
            (Curve::Circle { ax, r }, Some(Curve::Circle { ax: b, r: q })) => dist(ax.o, b.o) <= 10.0 * self.tol && (r - q).abs() <= 10.0 * self.tol,
            _ => false,
        };
        if !run.iter().all(on) || run.iter().any(|s| s.mitre[0] || s.mitre[1] || s.rim.is_some()) {
            return Err("blend: an edge with a changing radius goes on over another kind of edge".into());
        }
        let r = if run.iter().any(|s| s.picked && !s.fwd) { [r[1], r[0]] } else { r };
        let all: f64 = run.iter().map(|s| s.len).sum();
        let mut l = 0.0;
        for s in run.iter_mut() {
            let at = |l: f64| r[0] + (r[1] - r[0]) * l / all;
            s.taper = Some([at(l), at(l + s.len)]);
            l += s.len;
            s.bent = true;
            let c = self.g.edges[s.e].curve.as_ref().unwrap();
            let ed = &self.g.edges[s.e];
            let (p, d) = c.d1(if s.fwd { ed.t0 } else { ed.t1 });
            let ax = Ax::new(p, mul(unit(d), if s.fwd { 1.0 } else { -1.0 }), None);
            s.path = Path::Line { p, d: ax.z, x: ax.x, y: ax.y };
        }
        Ok(())
    }
}

pub(crate) fn blend(g: &GBrep, edges: &[usize], shape: &Shape, scale: f64, tol: f64, continued: bool) -> R<GBrep> {
    crate::budget::check("blend")?;
    let (size, fillet) = (shape.size, shape.fillet);
    let mut c = Ctx { g: g.clone(), fillet, size, scale, tol, made: Vec::new(), touched: Vec::new(), fresh: Vec::new(), corners: Vec::new(), legs: shape.legs.clone(), opened: Vec::new() };
    let mut runs: Vec<(Vec<Seg>, bool)> = Vec::new();
    let (mut extra, mut allow) = (0.0, 0.0);
    let mut picks = edges.to_vec();
    if !continued && round::on() {
        c.open_circles(&mut picks)?;
    }
    let edges = &picks[..];
    let joined = !continued || meet::first();
    // All edges the runs go over: at a sharp vertex two runs join, three meet in a corner.
    let mut blended: Vec<usize> = Vec::new();
    for &e in edges {
        if !blended.contains(&e) {
            blended.extend(c.run(e, edges)?.0.iter().map(|s| s.e));
        }
    }
    for &e in edges {
        if runs.iter().any(|r| r.0.iter().any(|s| s.e == e)) {
            continue;
        }
        let r = if joined { c.whole(e, edges, &blended)? } else { c.run(e, edges)? };
        for s in &r.0 {
            if s.picked {
                allow += 4.0 * size.powi(3) * (1.0 + 1.0 / s.half.tan().powi(2));
            } else {
                extra += s.corner_area() * s.len;
            }
        }
        runs.push(r);
    }
    if let Some(r) = shape.taper {
        let [(run, closed)] = &mut runs[..] else { return Err("blend: one edge with a changing radius at a time".into()) };
        if *closed {
            return Err("blend: a changing radius round a closed edge".into());
        }
        c.taper_over(run, r)?;
        extra = 0.0;
    }
    if continued && runs.iter().all(|r| r.0.iter().all(|s| s.picked)) {
        return Err(ENDS_HERE.into());
    }
    if dbg_on() {
        for r in &runs {
            eprintln!("run closed {}: {:?}", r.1, r.0.iter().map(|s| (s.e, s.picked, s.f, s.len)).collect::<Vec<_>>());
        }
        eprintln!("continued volume {extra:e}, end allowance {allow:e}");
    }
    // The caller picked edges, the run goes on over their neighbours. Where that takes away more
    // than the ends of a blend leave open anyway, what is meant is not certain.
    if bounded() && extra > allow {
        return Err("blend: the run continues far beyond the picked edges".into());
    }
    // One way after another comes to the same runs: what failed once fails again.
    let key = (shape.legs.is_none() && shape.taper.is_none()).then(|| failed::key(&c.g, edges, &runs, size, fillet, joined));
    if let Some(e) = key.and_then(failed::known) {
        return Err(e);
    }
    // Beside a section that is found place by place, one in closed form may stand otherwise at their joint
    // (off: BZK_NO_OBLIQUE_FREE).
    let again = match &runs[..] {
        [(r, _)] if free::on() && r.iter().any(closed_form) && r.iter().any(|s| s.bent && s.sweep.is_none()) && !crate::budget::env_on!("BZK_NO_OBLIQUE_FREE") => Some(c.clone()),
        _ => None,
    };
    let mut r = blend_runs(c, edges, &blended, &runs, joined);
    if let (Err(e), Some(c)) = (&r, again) {
        if !e.contains("time budget") {
            for s in runs[0].0.iter_mut().filter(|s| closed_form(s)) {
                s.sweep = None;
                s.bent = true;
            }
            r = blend_runs(c, edges, &blended, &runs, joined).or(r);
        }
    }
    if let (Err(e), Some(k)) = (&r, key) {
        failed::keep(k, e);
    }
    r
}

/// The section between a flat face and a cylinder, as one formula.
fn closed_form(s: &Seg) -> bool {
    s.sweep.is_some() && !s.still && s.over.is_none()
}

/// The runs one after another, and what comes at their corners.
fn blend_runs(mut c: Ctx, edges: &[usize], blended: &[usize], runs: &[(Vec<Seg>, bool)], joined: bool) -> R<GBrep> {
    let mut ends: Vec<(Seg, usize)> = runs.iter().filter(|r| !r.1).flat_map(|r| [(r.0[0].clone(), 0), (r.0[r.0.len() - 1].clone(), 1)]).collect();
    ends.sort_by_key(|(s, end)| s.v[*end]);
    for l in ends.chunk_by(|a, b| a.0.v[a.1] == b.0.v[b.1]) {
        if l.len() > 1 && !joined {
            return Err("blend: blended edges share a vertex".into());
        }
        if l.len() > 1 {
            c.corner(l[0].0.v[l[0].1], l)?;
        }
    }
    for (i, (r, closed)) in runs.iter().enumerate() {
        // Later runs see the edges as the earlier ones left them.
        let now = if i == 0 {
            (r.clone(), *closed)
        } else {
            let mut x = if joined { c.whole(r[0].e, edges, blended)? } else { c.run(r[0].e, edges)? };
            if x.0.len() != r.len() || x.1 != *closed {
                return Err("blend: two blends meet".into());
            }
            for s in x.0.iter_mut() {
                s.picked = edges.contains(&s.e);
            }
            x
        };
        c.blend_run(&now.0, now.1)?;
    }
    c.corner_faces()?;
    c.check()?;
    crate::gfillet::compact(&mut c.g);
    c.g.fix_tolerances();
    Ok(c.g)
}
