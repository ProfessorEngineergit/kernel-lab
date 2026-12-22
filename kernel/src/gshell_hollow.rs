//! The hollow of a shell built from its walls, where the moved faces no longer keep the edges they
//! had: a wall thicker than the land between two holes, an edge shorter than its corners take away.
//!
//! The hollow is what lies in the solid at the distance t or more from every kept face. Its
//! boundary lies on the moved faces, on pipes of radius t round the concave edges, on balls round
//! their corners and on the opened faces. So its edges are parts of the curves in which two of
//! these walls meet, and of the lines where one goes over smoothly into the next. Every such curve
//! is cut where it crosses a further wall, and a part of it is an edge of the hollow where both its
//! walls are really there (their feet lie in their faces) and no kept face is nearer than t. The
//! parts are then joined up to faces. Nothing of the solid's own arrangement of edges is assumed;
//! where a part is missing or one too many the boundaries do not close and the shell is refused.
//!
//! Beside an opened face the kept ones count as going on beyond it (the moved walls run out through
//! the opening), as in the ordinary way of building the offset.

use crate::gbool::Use;
use crate::gbrep::*;
use crate::geom::*;
use crate::gshell::{Kind, aligned, edge_faces, grad, kind_of, n_out, offset_surface, sdist, wire_polys};
use crate::gshell_clear::{Bx, Meet, Side, apart, has, keeps_distance, nearest, rails, sides};
use crate::gshell_free::normal;
use crate::gshell_meet::{Meets, meet, trace, zeros};
use std::f64::consts::{PI, TAU};

type R<T> = Result<T, String>;

#[derive(Clone, Copy, PartialEq, Debug)]
enum Of {
    /// A kept face moved inward.
    Face(usize),
    Open(usize),
    /// Round a concave edge.
    Pipe(usize),
    /// Round a corner of concave edges, or the tip of a cone that points into the solid.
    Ball(usize),
    /// Straight across a kept face along its smooth edge to an opened one: there the wall ends.
    Rib(usize),
}

struct Wall {
    of: Of,
    surf: Surface,
    /// Sign that turns the gradient of the surface's distance out of the hollow.
    out: f64,
    bx: Bx,
    /// Surfaces across the wall where it may end without another wall crossing it.
    ends: Vec<Surface>,
    /// Where its parameters start over: at a seam of its own (true) or somewhere it does not reach.
    cut: [Option<(f64, bool)>; 2],
}

/// Why two walls join along a curve.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Join {
    /// They cross.
    Cross,
    /// Smoothly, beside an edge of the solid: the first wall is that of face f.
    Side { e: usize, f: usize },
    /// The end of a pipe at a vertex: against the next pipe or the ball there.
    End { e: usize, v: usize },
    /// The end of a cone's wall, against the ball round its tip v.
    Tip { f: usize, v: usize },
    /// The foot of a rib, against the wall of the kept face f: the hollow goes round it.
    Under { e: usize, f: usize },
    /// The edge itself, where the rib meets the opened face.
    Top { e: usize },
    /// From one rib smoothly into the next, at the vertex v.
    Next { v: usize },
    /// One wall with itself.
    Seam { e: usize },
}

struct Cand {
    c: Curve,
    w: [usize; 2],
    join: Join,
    s: (f64, f64),
    closed: bool,
    /// A traced curve's parameter curves on both walls, whether it comes back to its start, and how
    /// far it strays from them.
    pcs: Option<([PCurve; 2], bool, f64)>,
}

struct Hollow<'a> {
    g: &'a GBrep,
    ef: &'a [Vec<(usize, bool)>],
    kinds: &'a [Kind],
    open: &'a [usize],
    t: f64,
    scale: f64,
    /// Lengths below it are none.
    near: f64,
    sides: Vec<Side<'a>>,
    /// Sign that turns each face's distance outward.
    sg: Vec<f64>,
    /// Whether each face has an edge to an opened one.
    at_open: Vec<bool>,
    /// The concave edges, with the box of those that do not go on past an opened face.
    concave: Vec<(usize, Option<Bx>)>,
    /// The tips of kept cones that point into the solid: the vertex, the face, and its wall's end.
    tips: Vec<(usize, usize, Ax, f64)>,
    /// Per edge with a rib its surface, and the sign that turns its distance out of the hollow.
    ribs: Vec<Option<(Surface, f64)>>,
    ribbed: bool,
    /// Rounds smaller than t between an opened face and others: they have no wall.
    gone: Vec<bool>,
    /// The kept face last found too near.
    last: std::cell::Cell<usize>,
    /// Faces at each vertex.
    vf: Vec<Vec<usize>>,
}

/// How far p is from a box at least.
fn away(b: &Bx, p: P3) -> f64 {
    len([0, 1, 2].map(|k| (b[0][k] - p[k]).max(p[k] - b[1][k]).max(0.0)))
}

fn debug() -> bool {
    std::env::var_os("BZK_DEBUG_SHELL").is_some()
}

/// The surface of the normals of a face along one of its edges.
fn across(c: &Curve, p: P3, tan: P3, n: P3) -> Option<Surface> {
    match c {
        Curve::Line { .. } => Some(Surface::Plane(Ax::new(p, cross(tan, n), Some(n)))),
        Curve::Circle { ax, r } => {
            let w = sub(p, ax.o);
            let rad = unit(sub(w, mul(ax.z, dot(w, ax.z))));
            let (a, b) = (dot(n, rad), dot(n, ax.z));
            Some(if a.abs() < 1e-7 {
                Surface::Cyl(*ax, *r)
            } else if b.abs() < 1e-7 {
                Surface::Plane(*ax)
            } else {
                // A cone through the circle whose radius grows along the axis by a / b.
                Surface::Cone(*ax, *r, (a / b).atan())
            })
        }
        _ => None,
    }
}

impl Hollow<'_> {
    fn edge(&self, e: usize) -> (&GEdge, &Curve) {
        let ed = &self.g.edges[e];
        (ed, ed.curve.as_ref().unwrap())
    }
    fn is_open(&self, f: usize) -> bool {
        self.open.contains(&f)
    }
    /// How far p lies outside face f's surface.
    fn above(&self, f: usize, p: P3) -> f64 {
        self.sg[f] * sdist(&self.g.faces[f].surf, p).unwrap()
    }
    /// Unit vector in face f across its edge e, into the face.
    fn into(&self, f: usize, e: usize, t: f64) -> P3 {
        let (ed, c) = self.edge(e);
        let fw = self.ef[e].iter().find(|u| u.0 == f).unwrap().1;
        let (p, tan) = c.d1(t);
        let tan = mul(unit(tan), if fw == (ed.t1 >= ed.t0) { 1.0 } else { -1.0 });
        let s = &self.g.faces[f].surf;
        unit(cross(normal(s, s.invert(p, None)), tan))
    }
    /// The nearest of the face's edges to p (seams left out), and all as near, where one is nearer
    /// than `most`.
    fn border(&self, f: usize, p: P3, most: f64) -> (f64, Vec<(usize, f64)>) {
        let mut all: Vec<(f64, usize, f64)> = Vec::new();
        let mut best = most;
        for (&(e, _), bx) in self.g.faces[f].wires.iter().flatten().zip(&self.sides[f].ebx) {
            if self.kinds[e] == Kind::Seam || away(bx, p) > best + self.near {
                continue;
            }
            let (ed, c) = self.edge(e);
            let (d, t) = nearest(ed, c, p);
            best = best.min(d);
            all.push((d, e, t));
        }
        (best, all.into_iter().filter(|x| x.0 <= best + self.near).map(|x| (x.1, x.2)).collect())
    }
    /// The foot of p on face f's surface lies in the face.
    fn foot_in(&self, f: usize, p: P3) -> bool {
        let s = &self.g.faces[f].surf;
        let uv = s.invert(p, None);
        if has(self.g, &self.sides[f], uv) {
            return true;
        }
        let q = s.at(uv[0], uv[1]);
        self.g.faces[f].wires.iter().flatten().zip(&self.sides[f].ebx).any(|(&(e, _), bx)| {
            let ed = &self.g.edges[e];
            let tol = self.near + ed.tol;
            away(bx, q) <= tol && ed.curve.as_ref().is_some_and(|c| nearest(ed, c, q).0 <= tol)
        })
    }
    /// The foot of p lies beyond an edge at which the face counts as going on: that to an opened
    /// face, on the inner side of which p lies.
    fn beyond(&self, f: usize, p: P3) -> bool {
        let (_, at) = self.border(f, p, f64::INFINITY);
        let s = &self.g.faces[f].surf;
        let uv = s.invert(p, None);
        let foot = s.at(uv[0], uv[1]);
        let mut found = false;
        // How far beyond its border the face can matter: at a blunt edge the walls beside it are
        // cut off that much farther out.
        let mut far = 4.0 * self.near;
        let mut from = foot;
        for &(e, t) in &at {
            from = self.edge(e).1.at(t);
            let other = self.ef[e].iter().map(|u| u.0).find(|&x| x != f).unwrap_or(f);
            if self.kinds[e] == Kind::Convex {
                // (A round face that dips back into the solid is no longer there.)
                if self.above(other, p) > self.near || self.is_open(other) && self.above(other, foot) < -self.near {
                    return false;
                }
                found |= self.is_open(other);
                let c = dot(n_out(&self.g.faces[f], from, None), n_out(&self.g.faces[other], from, None));
                far += 1.5 * self.t * c.max(0.0) / (1.0 - c * c).max(1e-6).sqrt();
            } else if self.gone[other] && self.kinds[e] == Kind::Tangent && self.g.faces[other].wires.iter().flatten().any(|&(x, _)| self.open_side(x, p)) {
                // A round between this face and the opening, no longer there on the opening's side
                // of its rib: this face goes on instead, straight to the opening.
                if self.open.iter().any(|&o| self.above(o, p) > self.near && self.g.faces[other].wires.iter().flatten().any(|u| self.ribs[u.0].is_some() && self.ef[u.0].iter().any(|x| x.0 == o))) {
                    return false;
                }
                found = true;
                far += 1.5 * self.t;
            } else {
                // Past a corner the pipe of a concave edge goes on instead, or the face beyond a
                // smooth one.
                if dot(sub(foot, from), self.into(f, e, t)) < -self.near {
                    return false;
                }
            }
        }
        found && dist(foot, from) <= far
    }
    /// The point of the concave edge e whose distance counts for p (its curve goes on beyond an
    /// opened face), and whether it lies on the edge itself or on such a part.
    fn on_edge(&self, e: usize, p: P3) -> (P3, bool) {
        let (ed, c) = self.edge(e);
        let (lo, hi) = (ed.t0.min(ed.t1), ed.t0.max(ed.t1));
        let t = c.project(p, Some(0.5 * (lo + hi)));
        let q = c.at(t);
        let slack = self.near / len(c.d1(t).1).max(1e-300);
        if t >= lo - slack && t <= hi + slack {
            return (q, true);
        }
        let v = if (t < lo) == (ed.t0 <= ed.t1) { ed.v0 } else { ed.v1 };
        let opened = self.vf[v].iter().any(|&o| self.is_open(o) && !self.ef[e].iter().any(|u| u.0 == o) && self.above(o, p) <= self.near);
        (q, opened)
    }
    /// The wall is really there at a point p of its surface: its foot lies in its face or edge.
    fn owns(&self, w: &Wall, p: P3) -> bool {
        match w.of {
            Of::Face(f) => self.foot_in(f, p) || self.beyond(f, p),
            Of::Open(f) => self.foot_in(f, p),
            Of::Pipe(e) => self.on_edge(e, p).1,
            Of::Ball(_) => true,
            Of::Rib(e) => self.on_rib(e, p).is_some(),
        }
    }
    /// The foot of a point of the wall.
    fn foot(&self, w: &Wall, p: P3) -> P3 {
        match w.of {
            Of::Face(f) | Of::Open(f) => {
                let s = &self.g.faces[f].surf;
                let uv = s.invert(p, None);
                s.at(uv[0], uv[1])
            }
            Of::Pipe(e) => self.on_edge(e, p).0,
            Of::Ball(v) => self.g.verts[v].p,
            Of::Rib(e) => self.on_rib(e, p).map_or(p, |x| x.0),
        }
    }
    /// p lies on the opened side of the rib along e, or in it.
    fn open_side(&self, e: usize, p: P3) -> bool {
        self.ribs[e].as_ref().is_some_and(|(s, out)| out * sdist(s, p).unwrap() <= self.near)
    }
    /// The foot of p on face f lies on an edge with a rib, and p on the opened side of it.
    fn past(&self, f: usize, p: P3) -> bool {
        let s = &self.g.faces[f].surf;
        let uv = s.invert(p, None);
        let q = s.at(uv[0], uv[1]);
        self.g.faces[f].wires.iter().flatten().any(|&(e, _)| {
            let ed = &self.g.edges[e];
            self.open_side(e, p) && nearest(ed, self.edge(e).1, q).0 <= self.near + ed.tol
                || [ed.v0, ed.v1].iter().any(|&v| dist(self.g.verts[v].p, q) <= self.near + ed.tol && self.end_of_rib(v, p))
        })
    }
    /// The way from the point q of a face that rises above an opened one to p goes in through that,
    /// or past a rib from the side where the wall ends.
    fn through(&self, q: P3, p: P3) -> bool {
        let past = self.ribs.iter().enumerate().any(|(e, rib)| rib.as_ref().is_some_and(|(s, out)| {
            let (ed, c) = self.edge(e);
            out * sdist(s, q).unwrap() > self.near
                && self.open_side(e, p)
                && nearest(ed, c, p).0 <= self.t + self.near
                && self.ef[e].iter().any(|u| self.is_open(u.0) && self.above(u.0, q) > self.near)
        }));
        if past {
            return true;
        }
        self.open.iter().any(|&o| {
            let (a, b) = (self.above(o, q), self.above(o, p));
            a > self.near && b <= self.near && self.foot_in(o, add(p, mul(sub(q, p), (-b / (a - b)).clamp(0.0, 1.0))))
        })
    }
    fn foot_on(&self, f: usize, p: P3) -> P3 {
        let s = &self.g.faces[f].surf;
        let uv = s.invert(p, None);
        s.at(uv[0], uv[1])
    }
    /// Ribs end at the vertex v, and p lies on the opened side of all of them.
    fn end_of_rib(&self, v: usize, p: P3) -> bool {
        let mut there = (0..self.ribs.len()).filter(|&x| self.ribs[x].is_some() && [self.g.edges[x].v0, self.g.edges[x].v1].contains(&v)).peekable();
        there.peek().is_some() && there.all(|x| self.open_side(x, p))
    }
    /// The distance of p from the face's edges (or `most`), without those with a rib that ends the
    /// wall before p, and their ends.
    fn near_border(&self, f: usize, p: P3, most: f64) -> f64 {
        let mut best = most;
        for (&(e, _), bx) in self.g.faces[f].wires.iter().flatten().zip(&self.sides[f].ebx) {
            if self.kinds[e] == Kind::Seam || away(bx, p) > best || self.open_side(e, p) {
                continue;
            }
            let (ed, c) = self.edge(e);
            let (d, t) = nearest(ed, c, p);
            if d >= best {
                continue;
            }
            let slack = self.near / len(c.d1(t).1).max(1e-300);
            let v = if (t - ed.t0).abs() <= slack { ed.v0 } else if (t - ed.t1).abs() <= slack { ed.v1 } else { usize::MAX };
            if self.end_of_rib(v, p) || self.through(c.at(t), p) {
                continue;
            }
            best = d;
        }
        best
    }
    /// Where p lies in the rib along e: its place on the edge and how far it is below it.
    fn on_rib(&self, e: usize, p: P3) -> Option<(P3, f64)> {
        let (ed, c) = self.edge(e);
        let t = c.project(p, Some(0.5 * (ed.t0 + ed.t1)));
        let (q, d) = c.d1(t);
        let slack = self.near / len(d).max(1e-300);
        if t < ed.t0.min(ed.t1) - slack || t > ed.t0.max(ed.t1) + slack {
            return None;
        }
        let k = self.ef[e].iter().map(|u| u.0).find(|&f| !self.is_open(f))?;
        let h = -dot(sub(p, q), n_out(&self.g.faces[k], q, None));
        (h >= -self.near && h <= self.t + self.near).then_some((q, h))
    }
    /// How much nearer than t the nearest kept face is to p (below zero then, else none).
    fn gap(&self, p: P3) -> f64 {
        self.gap_from(p, f64::NEG_INFINITY)
    }
    /// The gap at p is below x.
    fn short(&self, p: P3, x: f64) -> bool {
        self.gap_from(p, x) < x
    }
    /// The gap, or any value below `stop` where it is less.
    fn gap_from(&self, p: P3, stop: f64) -> f64 {
        let mut least = self.t;
        // Points come in rows: what was too near to the last one is asked first.
        let last = self.last.get();
        for f in std::iter::once(last).chain((0..self.g.faces.len()).filter(|&f| f != last)).filter(|&f| !self.is_open(f)) {
            if apart(&self.sides[f].bx, &[p, p], 4.0 * self.t) {
                continue;
            }
            let d = sdist(&self.g.faces[f].surf, p).unwrap().abs();
            if d >= least {
                continue;
            }
            let past = || self.ribbed && (self.past(f, p) || self.through(self.foot_on(f, p), p));
            least = if self.foot_in(f, p) && !past() || self.at_open[f] && self.above(f, p) <= 0.0 && self.beyond(f, p) {
                d
            } else if self.ribbed {
                self.near_border(f, p, least)
            } else {
                self.border(f, p, least).0
            };
            if least - self.t < stop {
                self.last.set(f);
                return least - self.t;
            }
        }
        for &(v, ..) in &self.tips {
            least = least.min(dist(self.g.verts[v].p, p));
        }
        for (e, bx) in &self.concave {
            if bx.is_some_and(|b| away(&b, p) >= least) {
                continue;
            }
            let (q, there) = self.on_edge(*e, p);
            if there {
                least = least.min(dist(q, p));
            }
        }
        least - self.t
    }
    /// Where round a closed concave edge its pipe is parted: where it was, or else where most of
    /// the pipe is clear, so that no other wall cuts the seam.
    fn turn(&self, e: usize) -> f64 {
        let (ed, c) = self.edge(e);
        let clear = |t: f64| {
            let p = c.at(t);
            let n = [0, 1].map(|k| n_out(&self.g.faces[self.ef[e][k.min(self.ef[e].len() - 1)].0], p, None));
            let to = |k: usize| madd(p, unit(add(mul(n[0], (4 - k) as f64), mul(n[1], k as f64))), -self.t);
            (0..=4).filter(|&k| !self.short(to(k), -4.0 * self.near)).count()
        };
        let mut best = (clear(ed.t0), ed.t0);
        for k in 1..16 {
            let t = ed.t0 + TAU * k as f64 / 16.0;
            if best.0 == 5 {
                break;
            }
            let n = clear(t);
            if n > best.0 {
                best = (n, t);
            }
        }
        best.1
    }
    /// The way from the foot q of a wall to its point p does not leave the solid through an opened
    /// face.
    fn inside(&self, q: P3, p: P3) -> bool {
        self.open.iter().all(|&o| {
            let (a, b) = (self.above(o, q), self.above(o, p));
            if b <= self.near || a > self.near {
                return true;
            }
            // A kept face that rises from the opened one has the solid behind it.
            if a > -self.near {
                let (d, at) = self.border(o, q, f64::INFINITY);
                let behind = |e: usize| self.ef[e].iter().all(|u| u.0 == o || self.above(u.0, p) <= self.near);
                if d <= self.near && at.iter().any(|x| self.kinds[x.0] == Kind::Concave && behind(x.0)) {
                    return true;
                }
            }
            let x = add(q, mul(sub(p, q), (-a / (b - a)).clamp(0.0, 1.0)));
            !self.foot_in(o, x)
        })
    }
}

/// The widest gap between directions (each in one turn), and where it starts.
fn widest(mut at: Vec<f64>) -> Option<(f64, f64)> {
    at.sort_by(|a, b| a.total_cmp(b));
    (0..at.len()).map(|i| (if i + 1 < at.len() { at[i + 1] } else { at[0] + TAU } - at[i], at[i])).max_by(|a, b| a.0.total_cmp(&b.0))
}

/// Axes of a ball so that the face f on it (centre o) lies round the first one, away from the poles
/// and the seam. None where it takes up too much of the ball.
fn facing(h: &Hollow, f: usize, o: P3) -> Option<Ax> {
    let mut at: Vec<P3> = Vec::new();
    for &(e, _) in h.g.faces[f].wires.iter().flatten() {
        let ed = &h.g.edges[e];
        let Some(c) = ed.curve.as_ref().filter(|_| h.kinds[e] != Kind::Seam) else { continue };
        at.extend((0..=32).map(|k| unit(sub(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0), o))));
    }
    let m = at.iter().fold([0.0; 3], |m, d| add(m, *d));
    if !(len(m) > 1e-3 * at.len() as f64) {
        return None;
    }
    let x = unit(m);
    // Its far side must be outside the face: then the face is what the edges enclose round x.
    if at.iter().any(|d| dot(*d, x) < 0.1) || h.foot_in(f, sub(o, x)) {
        return None;
    }
    let z = Ax::new(o, x, None).x;
    Some(Ax { o, z, x, y: cross(z, x) })
}

/// The hollow's walls.
fn walls(h: &Hollow) -> R<Vec<Wall>> {
    let g = h.g;
    let t = h.t;
    let grown = |b: &Bx, d: f64| [sub(b[0], [d; 3]), add(b[1], [d; 3])];
    let mut out = Vec::new();
    for (f, face) in g.faces.iter().enumerate() {
        let bx = grown(&h.sides[f].bx, if h.at_open[f] { 4.0 * t } else { 1.01 * t });
        if h.is_open(f) {
            if !matches!(face.surf, Surface::Plane(_)) {
                return Err("shell: walls meet beside a curved opening".into());
            }
            out.push(Wall { of: Of::Open(f), surf: face.surf.clone(), out: h.sg[f], bx, ends: vec![], cut: [None; 2] });
            continue;
        }
        let e = face.wires.iter().flatten().map(|u| u.0).find(|&e| g.edges[e].curve.is_some()).ok_or("shell: a face without edges")?;
        let (ed, c) = h.edge(e);
        let uv = face.surf.invert(c.at(0.5 * (ed.t0 + ed.t1)), None);
        let p = face.surf.at(uv[0], uv[1]);
        let n = n_out(face, p, Some(uv));
        // A face rounder than t has no moved one: what lies in its way is nearer to others.
        let Ok(surf) = offset_surface(&face.surf, p, n, -t, 1e-7 * h.scale, ([0.0; 2], [0.0; 2]), 1e-10 * h.scale) else { continue };
        let mut ends = Vec::new();
        let mut cut = [None; 2];
        let surf = match (&surf, &face.surf) {
            (Surface::Sphere(..), Surface::Sphere(a, _)) => {
                let Surface::Sphere(_, r) = surf else { unreachable!() };
                cut[0] = Some((PI, false));
                Surface::Sphere(facing(h, f, a.o).ok_or("shell: walls that meet beside most of a ball")?, r)
            }
            _ => surf,
        };
        for &(e, _) in face.wires.iter().flatten() {
            if h.kinds[e] == Kind::Convex || g.edges[e].curve.is_none() {
                continue;
            }
            let (ed, c) = h.edge(e);
            let (p, tan) = c.d1(0.5 * (ed.t0 + ed.t1));
            if let Some(s) = across(c, p, unit(tan), n_out(face, p, None)) {
                ends.push(s);
            }
            if h.kinds[e] == Kind::Seam && !matches!(surf, Surface::Sphere(..)) {
                let uv = surf.invert(p, None);
                let k = match (c, &surf) {
                    (Curve::Circle { ax, .. }, Surface::Torus(a, ..)) if len(cross(ax.z, a.z)) < 1e-9 => 1,
                    _ => 0,
                };
                if cut[k].is_some_and(|(x, _): (f64, bool)| ((x - uv[k]) / TAU - ((x - uv[k]) / TAU).round()).abs() > 1e-7) {
                    return Err("shell: a wall with two seams".into());
                }
                cut[k] = Some((uv[k], true));
            }
        }
        for (k, per) in [surf.uperiod(), surf.vperiod()].into_iter().enumerate() {
            if per.is_none() || cut[k].is_some() {
                continue;
            }
            // The widest gap between the directions its edges take.
            let mut at: Vec<f64> = Vec::new();
            for &(e, _) in face.wires.iter().flatten() {
                let ed = &g.edges[e];
                let Some(c) = &ed.curve else { continue };
                at.extend((0..=48).map(|i| face.surf.invert(c.at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / 48.0), None)[k].rem_euclid(TAU)));
            }
            let (gap, from) = widest(at).filter(|x| x.0 > 0.2).ok_or("shell: a round wall without a seam")?;
            cut[k] = Some((from + 0.5 * gap, false));
        }
        ends.extend(h.tips.iter().filter(|x| x.1 == f).map(|x| Surface::Plane(x.2)));
        let sg = if dot(grad(&surf, madd(p, n, -t), 1e-7 * h.scale), n) > 0.0 { 1.0 } else { -1.0 };
        out.push(Wall { of: Of::Face(f), surf, out: sg, bx, ends, cut });
    }
    for (e, rib) in h.ribs.iter().enumerate() {
        let Some((surf, out_of)) = rib else { continue };
        let (ed, c) = h.edge(e);
        let closed = ed.v0 == ed.v1;
        let mut bx: Bx = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for k in 0..=32 {
            let p = c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0);
            for i in 0..3 {
                bx[0][i] = bx[0][i].min(p[i]);
                bx[1][i] = bx[1][i].max(p[i]);
            }
        }
        let bend = if matches!(c, Curve::Line { .. }) { 0.0 } else { 0.05 * dist(bx[0], bx[1]) };
        let cut = match surf {
            Surface::Plane(_) => [None; 2],
            _ => {
                let t = if closed { ed.t0 } else { 0.5 * (ed.t0 + ed.t1) + PI };
                [Some((surf.invert(c.at(t), None)[0], closed)), None]
            }
        };
        let ends = [ed.t0, ed.t1].iter().take(if closed { 1 } else { 2 }).map(|&t| {
            let (p, d) = c.d1(t);
            Surface::Plane(Ax::new(p, unit(d), None))
        }).collect();
        out.push(Wall { of: Of::Rib(e), surf: surf.clone(), out: *out_of, bx: grown(&bx, 1.01 * t + bend), ends, cut });
    }
    let mut corner = vec![false; g.verts.len()];
    for e in (0..g.edges.len()).filter(|&e| h.kinds[e] == Kind::Concave) {
        let (ed, c) = h.edge(e);
        let closed = ed.v0 == ed.v1;
        let mut bx: Bx = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for k in 0..=32 {
            let p = c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0);
            for i in 0..3 {
                bx[0][i] = bx[0][i].min(p[i]);
                bx[1][i] = bx[1][i].max(p[i]);
            }
        }
        let bend = if matches!(c, Curve::Line { .. }) { 0.0 } else { 0.05 * dist(bx[0], bx[1]) };
        let bx = grown(&bx, 1.01 * t + bend + if [ed.v0, ed.v1].iter().any(|&v| h.vf[v].iter().any(|&f| h.is_open(f))) { 3.0 * t } else { 0.0 });
        let tm = 0.5 * (ed.t0 + ed.t1);
        let (p, tan) = c.d1(tm);
        let mut ends = Vec::new();
        // The middle of the pipe's inner side.
        let mut mid = [0.0; 3];
        for &(f, _) in &h.ef[e] {
            let n = n_out(&g.faces[f], p, None);
            mid = sub(mid, n);
            if !h.is_open(f) {
                ends.extend(across(c, p, unit(tan), n));
            }
        }
        let (surf, cut) = match c {
            Curve::Line { p: o, d } => {
                let s = Surface::Cyl(Ax::new(*o, *d, Some(mid)), t);
                (s, [Some((PI, false)), None])
            }
            Curve::Circle { ax, r } => {
                let s = Surface::Torus(*ax, *r, t);
                let u0 = if closed { h.turn(e) } else { tm + PI };
                let v = s.invert(madd(p, unit(mid), t), None)[1];
                (s, [Some((u0, closed)), Some((v + PI, false))])
            }
            // The pipe round another curve is none of the elementary surfaces.
            _ => continue,
        };
        if !closed {
            for (v, tv) in [(ed.v0, ed.t0), (ed.v1, ed.t1)] {
                let (p, d) = c.d1(tv);
                ends.push(Surface::Plane(Ax::new(p, unit(d), None)));
                corner[v] = true;
            }
        } else {
            let (p, d) = c.d1(h.turn(e));
            ends.push(Surface::Plane(Ax::new(p, unit(d), None)));
        }
        out.push(Wall { of: Of::Pipe(e), surf, out: -1.0, bx, ends, cut });
    }
    // At an opened face the pipe goes on instead, but for one that runs along it.
    let along = |v: usize| (0..g.edges.len()).any(|e| h.kinds[e] == Kind::Concave && [g.edges[e].v0, g.edges[e].v1].contains(&v) && h.ef[e].iter().any(|u| h.is_open(u.0)));
    for v in (0..g.verts.len()).filter(|&v| corner[v] && (along(v) || !h.vf[v].iter().any(|&f| h.is_open(f)))) {
        let p = g.verts[v].p;
        let mut ends = Vec::new();
        let mut mid = [0.0; 3];
        for e in (0..g.edges.len()).filter(|&e| h.kinds[e] == Kind::Concave && (g.edges[e].v0 == v || g.edges[e].v1 == v)) {
            let (ed, c) = h.edge(e);
            let (q, d) = c.d1(if ed.v0 == v { ed.t0 } else { ed.t1 });
            ends.push(Surface::Plane(Ax::new(q, unit(d), None)));
        }
        for &f in &h.vf[v] {
            mid = sub(mid, n_out(&g.faces[f], p, None));
        }
        if !(len(mid) > 1e-6) {
            continue;
        }
        let x = unit(mid);
        let z = Ax::new(p, x, None).x;
        out.push(Wall { of: Of::Ball(v), surf: Surface::Sphere(Ax { o: p, z, x, y: cross(z, x) }, t), out: -1.0, bx: grown(&[p, p], 1.01 * t), ends, cut: [Some((PI, false)), None] });
    }
    for &(v, _, ax, _) in h.tips.iter().filter(|x| !corner[x.0]) {
        let p = g.verts[v].p;
        let x = unit(sub(ax.o, p));
        let z = Ax::new(p, x, None).x;
        out.push(Wall { of: Of::Ball(v), surf: Surface::Sphere(Ax { o: p, z, x, y: cross(z, x) }, t), out: -1.0, bx: grown(&[p, p], 1.01 * t), ends: vec![Surface::Plane(ax)], cut: [Some((PI, false)), None] });
    }
    Ok(out)
}

/// The curve e moved by t against the normal n of a face along it (the same all along, seen from
/// the curve's own frame).
fn beside(h: &Hollow, e: usize, f: usize) -> Option<Curve> {
    let (ed, c) = h.edge(e);
    // (Not at its ends: a cone has no normal at its tip.)
    let at = |k: usize| {
        let p = c.at(ed.t0 + (ed.t1 - ed.t0) * (0.05 + 0.225 * k as f64));
        (p, n_out(&h.g.faces[f], p, None))
    };
    match c {
        Curve::Line { p, d } => {
            let n = at(2).1;
            (0..=4).all(|k| dot(at(k).1, n) > 1.0 - 1e-10).then(|| Curve::Line { p: madd(*p, n, -h.t), d: *d })
        }
        Curve::Circle { ax, r } => {
            let shift = |k: usize| {
                let (p, n) = at(k);
                let w = sub(p, ax.o);
                (dot(n, unit(sub(w, mul(ax.z, dot(w, ax.z))))), dot(n, ax.z))
            };
            let s = shift(2);
            let same = (0..=4).all(|k| (shift(k).0 - s.0).abs() < 1e-5 && (shift(k).1 - s.1).abs() < 1e-5);
            let r = r - h.t * s.0;
            (same && r > h.near).then(|| Curve::Circle { ax: Ax { o: madd(ax.o, ax.z, -h.t * s.1), ..*ax }, r })
        }
        _ => None,
    }
}

/// What two boxes have in common.
fn both(a: &Bx, b: &Bx) -> (P3, P3) {
    ([0, 1, 2].map(|c| a[0][c].max(b[0][c])), [0, 1, 2].map(|c| a[1][c].min(b[1][c])))
}

/// All curves that may hold edges of the hollow.
fn candidates(h: &Hollow, ws: &[Wall]) -> R<Vec<Cand>> {
    let g = h.g;
    let mut out: Vec<Cand> = Vec::new();
    let of = |o: Of| ws.iter().position(|w| w.of == o);
    let mut add_to = |c: Curve, w: [usize; 2], join: Join| {
        let (a, b) = (&ws[w[0]].bx, &ws[w[1]].bx);
        let (s, closed) = match &c {
            Curve::Line { p, d } => {
                let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
                for k in 0..3 {
                    let (x, y) = (a[0][k].max(b[0][k]), a[1][k].min(b[1][k]));
                    if d[k].abs() < 1e-12 {
                        if p[k] < x - h.near || p[k] > y + h.near {
                            return;
                        }
                        continue;
                    }
                    let (u, v) = ((x - p[k]) / d[k], (y - p[k]) / d[k]);
                    lo = lo.max(u.min(v));
                    hi = hi.min(u.max(v));
                }
                if hi - lo < h.near {
                    return;
                }
                ((lo, hi), false)
            }
            _ => ((0.0, TAU), true),
        };
        out.push(Cand { c, w, join, s, closed, pcs: None });
    };
    let mut general: Vec<(usize, usize)> = Vec::new();
    for i in 0..ws.len() {
        for j in i + 1..ws.len() {
            let (a, b) = (&ws[i], &ws[j]);
            // A rib and the faces it stands between meet along known lines.
            let own = |x: Of, y: Of| matches!((x, y), (Of::Rib(e), Of::Face(f) | Of::Open(f)) if h.ef[e].iter().any(|u| u.0 == f));
            if apart(&a.bx, &b.bx, 0.0) || matches!((a.of, b.of), (Of::Open(_), Of::Open(_))) || own(a.of, b.of) || own(b.of, a.of) {
                continue;
            }
            // A surface farther from the middle of their common box than its corners has no point
            // in it.
            let (lo, hi) = both(&a.bx, &b.bx);
            let (mid, half) = (mul(add(lo, hi), 0.5), 0.5 * dist(lo, hi) + h.near);
            if [a, b].iter().any(|w| sdist(&w.surf, mid).unwrap().abs() > half) {
                continue;
            }
            match meet(&a.surf, &b.surf, h.near) {
                Meets::Curves(cs) => cs.into_iter().for_each(|c| add_to(c, [i, j], Join::Cross)),
                Meets::Open => general.push((i, j)),
            }
        }
    }
    for (e, k) in h.kinds.iter().enumerate() {
        if g.edges[e].curve.is_none() {
            continue;
        }
        let fs: Vec<usize> = h.ef[e].iter().map(|u| u.0).collect();
        match k {
            Kind::Tangent if h.ribs[e].is_some() => {
                let r = of(Of::Rib(e)).unwrap();
                for &f in &fs {
                    if h.is_open(f) {
                        add_to(g.edges[e].curve.clone().unwrap(), [r, of(Of::Open(f)).unwrap()], Join::Top { e });
                    } else if let (Some(a), Some(c)) = (of(Of::Face(f)), beside(h, e, f)) {
                        add_to(c, [a, r], Join::Under { e, f });
                    }
                }
                let (ed, c) = h.edge(e);
                let k = fs.iter().copied().find(|&f| !h.is_open(f)).unwrap();
                let down = |t: f64| {
                    let p = c.at(t);
                    Curve::Line { p, d: mul(n_out(&g.faces[k], p, None), -1.0) }
                };
                if ed.v0 == ed.v1 {
                    add_to(down(ed.t0), [r, r], Join::Seam { e });
                    continue;
                }
                for (v, t) in [(ed.v0, ed.t0), (ed.v1, ed.t1)] {
                    for x in e + 1..g.edges.len() {
                        let xd = &g.edges[x];
                        if h.ribs[x].is_none() || xd.v0 != v && xd.v1 != v {
                            continue;
                        }
                        let dx = h.edge(x).1.d1(if xd.v0 == v { xd.t0 } else { xd.t1 }).1;
                        if len(cross(unit(dx), unit(c.d1(t).1))) < 1e-6 {
                            add_to(down(t), [r, of(Of::Rib(x)).unwrap()], Join::Next { v });
                        }
                    }
                }
            }
            Kind::Tangent => {
                if let (Some(a), Some(b), Some(c)) = (of(Of::Face(fs[0])), of(Of::Face(fs[1])), beside(h, e, fs[0])) {
                    add_to(c, [a, b], Join::Side { e, f: fs[0] });
                }
            }
            Kind::Seam => {
                let ball = matches!(g.faces[fs[0]].surf, Surface::Sphere(..));
                if let (Some(a), Some(c), false) = (of(Of::Face(fs[0])), beside(h, e, fs[0]), ball) {
                    add_to(c, [a, a], Join::Seam { e });
                }
            }
            Kind::Concave => {
                let Some(b) = of(Of::Pipe(e)) else { continue };
                for &f in fs.iter().filter(|&&f| !h.is_open(f)) {
                    if let (Some(a), Some(c)) = (of(Of::Face(f)), beside(h, e, f)) {
                        add_to(c, [a, b], Join::Side { e, f });
                    }
                }
                let (ed, c) = h.edge(e);
                let ring = |t: f64| {
                    let (p, d) = c.d1(t);
                    Curve::Circle { ax: Ax::new(p, unit(d), None), r: h.t }
                };
                if ed.v0 == ed.v1 {
                    add_to(ring(h.turn(e)), [b, b], Join::Seam { e });
                    continue;
                }
                for (v, t) in [(ed.v0, ed.t0), (ed.v1, ed.t1)] {
                    // An edge that goes on straight: pipe to pipe, no ball between.
                    let mut on = false;
                    for x in (0..g.edges.len()).filter(|&x| x != e && h.kinds[x] == Kind::Concave && (g.edges[x].v0 == v || g.edges[x].v1 == v)) {
                        let (xd, xc) = h.edge(x);
                        let dx = unit(xc.d1(if xd.v0 == v { xd.t0 } else { xd.t1 }).1);
                        if let (true, Some(a)) = (dot(dx, unit(c.d1(t).1)).abs() > 1.0 - 1e-9, of(Of::Pipe(x))) {
                            on = true;
                            if x > e {
                                add_to(ring(t), [b, a], Join::End { e, v });
                            }
                        }
                    }
                    if let (false, Some(a)) = (on, of(Of::Ball(v))) {
                        add_to(ring(t), [b, a], Join::End { e, v });
                    }
                }
            }
            Kind::Convex => {}
        }
    }
    for &(v, f, ax, r) in &h.tips {
        if let (Some(a), Some(b)) = (of(Of::Face(f)), of(Of::Ball(v))) {
            add_to(Curve::Circle { ax, r }, [a, b], Join::Tip { f, v });
        }
    }
    for (i, j) in general {
        let (a, b) = (&ws[i], &ws[j]);
        // Walls that go over smoothly into each other meet along that joint.
        if out.iter().any(|x| x.join != Join::Cross && (x.w == [i, j] || x.w == [j, i])) {
            continue;
        }
        let (lo, hi) = both(&a.bx, &b.bx);
        let bx = [lo, hi];
        let Some(ts) = trace(&a.surf, &b.surf, &bx, h.near, h.scale, &|p, d| !h.ribbed && h.short(p, -d - 10.0 * h.near)) else {
            if debug() {
                eprintln!("no clear section: {:?} {:?}", a.of, b.of);
            }
            continue;
        };
        out.extend(ts.into_iter().map(|t| Cand { c: t.c, w: [i, j], join: Join::Cross, s: (0.0, t.end), closed: false, pcs: Some((t.pcs, t.closed, t.dev)) }));
    }
    Ok(out)
}

/// A kept part of a candidate's curve between two of its cuts.
struct Part {
    c: usize,
    s: (f64, f64),
    /// The ends' places (clusters of cuts); none on a whole closed curve.
    v: Option<[usize; 2]>,
    /// How much nearer than t it comes to a kept face (zero but for rounding, or the slack).
    gap: f64,
}

impl Hollow<'_> {
    /// Whether the part of the curve round p is an edge of the hollow: then its gap there.
    fn kept(&self, ws: &[Wall], x: &Cand, p: P3, slack: f64) -> Option<f64> {
        let there = |w: &Wall| self.owns(w, p) && self.inside(self.foot(w, p), p);
        let ok = match x.join {
            Join::Cross => there(&ws[x.w[0]]) && there(&ws[x.w[1]]),
            Join::Side { e, f } => self.on_edge(e, p).1 && there(&ws[x.w[0]]) && (matches!(ws[x.w[1]].of, Of::Pipe(_)) || there(&ws[x.w[1]])) && self.foot_in(f, p) | self.beyond(f, p),
            Join::End { .. } => self.inside(self.foot(&ws[x.w[0]], p), p),
            Join::Tip { f, .. } => self.foot_in(f, p) && self.inside(self.foot(&ws[x.w[0]], p), p),
            Join::Under { e, f } => self.on_rib(e, p).is_some_and(|x| self.inside(x.0, p)) && self.foot_in(f, p),
            Join::Top { .. } => self.owns(&ws[x.w[0]], p),
            Join::Next { .. } => there(&ws[x.w[0]]) && there(&ws[x.w[1]]),
            Join::Seam { .. } => there(&ws[x.w[0]]),
        };
        // (The line of a cone's wall goes on past its apex, off the wall.)
        if !ok || x.w.iter().any(|&w| sdist(&ws[w].surf, p).unwrap().abs() > 10.0 * self.near) {
            return None;
        }
        let gap = self.gap(p);
        (gap >= -slack).then_some(gap)
    }
    /// Both walls go on from the point p of their crossing into the hollow's faces: where a third
    /// wall runs along the same curve, only two of them do. (l: the length of the part.)
    fn sides_there(&self, ws: &[Wall], x: &Cand, p: P3, l: f64, slack: f64) -> bool {
        (0..2).all(|k| {
            let Some(d) = self.inward(ws, x, k, p) else { return true };
            if !(len(d) > 1e-3) || l < 0.03 * self.t {
                return true;
            }
            let w = &ws[x.w[k]];
            // (Beside a smooth joint also a very narrow strip of a face counts. At a crossing a third
            // wall may touch, and would seem clear so near to it.)
            let steps: &[f64] = if x.join == Join::Cross { &[0.03, 0.01] } else { &[0.03, 0.01, 0.002] };
            steps.iter().any(|s| {
                let q = madd(p, unit(d), s * self.t);
                let q = madd(q, unit(grad(&w.surf, q, 1e-7 * self.scale)), -sdist(&w.surf, q).unwrap());
                let ok = self.owns(w, q) && (matches!(w.of, Of::Open(_)) || self.inside(self.foot(w, q), q)) && self.gap(q) >= -slack;
                if !ok && debug() {
                    eprintln!("  not into {:?} at {q:?}: owned {} gap {} by f{}", w.of, self.owns(w, q), self.gap_from(q, -slack), self.last.get());
                }
                ok
            })
        })
    }
    /// From a point p of the curve into the hollow's face on wall w[k] (none along a seam).
    fn inward(&self, ws: &[Wall], x: &Cand, k: usize, p: P3) -> Option<P3> {
        let n = |i: usize| {
            let w = &ws[x.w[i]];
            mul(unit(grad(&w.surf, p, 1e-7 * self.scale)), w.out)
        };
        let side = |k: usize, d: P3| if k == 0 { d } else { mul(d, -1.0) };
        Some(match x.join {
            Join::Cross => {
                let (a, b) = (n(k), n(1 - k));
                sub(mul(a, dot(a, b)), b)
            }
            Join::Side { e, f } => {
                let (ed, c) = self.edge(e);
                let t = c.project(p, Some(0.5 * (ed.t0 + ed.t1)));
                side(k, self.into(f, e, t))
            }
            Join::End { e, v } => {
                let (ed, c) = self.edge(e);
                side(k, if ed.v0 == v { unit(c.d1(ed.t0).1) } else { mul(unit(c.d1(ed.t1).1), -1.0) })
            }
            // Away from the tip along the cone, and round the tip.
            Join::Tip { v, .. } => {
                let (tip, Curve::Circle { ax, .. }) = (self.g.verts[v].p, &x.c) else { return None };
                let (down, rad) = (unit(sub(ax.o, tip)), unit(sub(p, tip)));
                side(k, unit(sub(mul(rad, dot(rad, down)), down)))
            }
            // The other way than at a crossing: the hollow lies round the rib's foot.
            Join::Under { .. } => {
                let (a, b) = (n(k), n(1 - k));
                sub(b, mul(a, dot(a, b)))
            }
            Join::Top { e } if k == 0 => {
                let f = self.ef[e].iter().map(|u| u.0).find(|&f| !self.is_open(f))?;
                mul(n_out(&self.g.faces[f], p, None), -1.0)
            }
            Join::Next { v } => {
                let Of::Rib(e) = ws[x.w[k]].of else { return None };
                let (ed, c) = self.edge(e);
                if ed.v0 == v { unit(c.d1(ed.t0).1) } else { mul(unit(c.d1(ed.t1).1), -1.0) }
            }
            Join::Top { .. } | Join::Seam { .. } => return None,
        })
    }
}

/// The kept parts of all candidates, and the places where they end.
fn parts(h: &Hollow, ws: &mut [Wall], cs: &[Cand]) -> R<(Vec<Part>, Vec<P3>)> {
    let slack = 4.0 * h.near;
    let merge = 4.0 * h.near;
    let mut places: Vec<P3> = Vec::new();
    let mut out: Vec<Part> = Vec::new();
    // Where each curve is cut, and whether it goes clean through what cuts it (else by which wall).
    let mut all: Vec<(usize, Vec<(f64, Option<usize>)>)> = Vec::new();
    let mut clean: Vec<P3> = Vec::new();
    for (ci, x) in cs.iter().enumerate() {
        let speed = match &x.c {
            Curve::Line { .. } => 1.0,
            Curve::Circle { r, .. } => *r,
            Curve::Ellipse { b, .. } => *b,
            Curve::Nurbs(_) => 1.0,
        };
        // Nowhere far enough from the kept faces: the gap changes by no more than the way gone.
        let l = (x.s.1 - x.s.0) * if let Curve::Ellipse { a, .. } = &x.c { *a } else { speed };
        let m = (l / (0.5 * h.t)).ceil().clamp(16.0, 256.0);
        // (Past a rib it leaps.)
        if !h.ribbed && (0..m as usize).all(|k| h.short(x.c.at(x.s.0 + (x.s.1 - x.s.0) * (k as f64 + 0.5) / m), -0.5 * l / m - slack)) {
            continue;
        }
        let n = if x.pcs.is_some() { 160 } else { 48 };
        let mut at: Vec<f64> = Vec::new();
        // Crossings with other walls, and the walls.
        let mut grazed: Vec<(usize, f64)> = Vec::new();
        let fast = match &x.c {
            Curve::Line { .. } => 1.0,
            Curve::Circle { r, .. } => *r,
            Curve::Ellipse { a, .. } => *a,
            Curve::Nurbs(c) if !c.rational => {
                let (k, p) = (&c.kn.k, c.kn.deg);
                (1..c.pw.len()).map(|i| {
                    let (a, b) = (c.pw[i - 1], c.pw[i]);
                    p as f64 * dist([a[0], a[1], a[2]], [b[0], b[1], b[2]]) / (k[i + p] - k[i]).max(1e-300)
                }).fold(0.0, f64::max)
            }
            _ => f64::INFINITY,
        };
        let on = |s: &Surface, at: &mut Vec<f64>| at.extend(zeros(&|t| sdist(s, x.c.at(t)).unwrap(), x.s.0, x.s.1, n, h.near, fast));
        // The curve's box, against those of the walls that may cut it.
        let mut bx: Bx = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for k in 0..=32 {
            let p = x.c.at(x.s.0 + (x.s.1 - x.s.0) * k as f64 / 32.0);
            for i in 0..3 {
                bx[0][i] = bx[0][i].min(p[i]);
                bx[1][i] = bx[1][i].max(p[i]);
            }
        }
        let pad = if x.closed { 0.01 * dist(bx[0], bx[1]) } else { 0.0 } + h.near;
        for (k, w) in ws.iter().enumerate() {
            if x.w.contains(&k) || apart(&w.bx, &bx, pad) {
                continue;
            }
            let mut cuts = Vec::new();
            on(&w.surf, &mut cuts);
            grazed.extend(cuts.into_iter().map(|t| (k, t)));
        }
        for &k in &x.w {
            ws[k].ends.iter().for_each(|s| on(s, &mut at));
        }
        if let Join::Side { e, .. } = x.join {
            let (ed, c) = h.edge(e);
            if ed.v0 != ed.v1 {
                for t in [ed.t0, ed.t1] {
                    let (p, d) = c.d1(t);
                    on(&Surface::Plane(Ax::new(p, unit(d), None)), &mut at);
                }
            }
        }
        // Where the curve touches a wall that goes on smoothly from one of its own, it does so at
        // the end of that one, which is known better than the touch.
        let joint = at.clone();
        let mut at: Vec<(f64, Option<usize>)> = at.into_iter().map(|t| (t, None)).collect();
        at.extend(grazed.into_iter().filter(|&(k, r)| {
            !joint.iter().any(|&j| {
                let j = if x.closed { j + TAU * ((r - j) / TAU).round() } else { j };
                (0..=4).all(|i| sdist(&ws[k].surf, x.c.at(j + (r - j) * i as f64 / 4.0)).unwrap().abs() <= 10.0 * h.near)
            })
        }).map(|(k, r)| {
            let d = 1e-3 * h.t / speed;
            let (p, q) = (x.c.at(r - d), x.c.at(r + d));
            let through = (sdist(&ws[k].surf, q).unwrap() - sdist(&ws[k].surf, p).unwrap()).abs() > 0.1 * dist(p, q);
            (r, (!through).then_some(k))
        }));
        clean.extend(at.iter().filter(|x| x.1.is_none()).map(|&(t, _)| x.c.at(t)));
        all.push((ci, at));
    }
    for (ci, mut at) in all {
        let x = &cs[ci];
        let speed = match &x.c {
            Curve::Circle { r, .. } => *r,
            Curve::Ellipse { b, .. } => *b,
            _ => 1.0,
        };
        // A slanting cut is not known well. One through the same point known better takes its place.
        for (r, k) in at.iter_mut() {
            let Some(k) = *k else { continue };
            let p = x.c.at(*r);
            let better = clean.iter().filter(|q| dist(p, **q) < 0.05 * h.t).filter_map(|&q| {
                let t = x.c.project(q, Some(*r));
                let along = (0..=4).all(|i| sdist(&ws[k].surf, x.c.at(*r + (t - *r) * i as f64 / 4.0)).unwrap().abs() <= 2.0 * h.near);
                (along && dist(x.c.at(t), q) <= h.near).then_some((dist(p, q), t))
            });
            if let Some((_, t)) = better.min_by(|a, b| a.0.total_cmp(&b.0)) {
                *r = t;
            }
        }
        let mut at: Vec<f64> = at.into_iter().map(|x| x.0).collect();
        at.sort_by(|a, b| a.total_cmp(b));
        let mut cuts: Vec<f64> = Vec::new();
        for t in at {
            if cuts.last().is_none_or(|&l| (t - l) * speed > 0.5 * h.near) {
                cuts.push(t);
            }
        }
        if x.closed && cuts.len() > 1 && (cuts[0] + TAU - cuts[cuts.len() - 1]) * speed <= 0.5 * h.near {
            cuts.pop();
        }
        if x.closed && cuts.is_empty() {
            if let Some(gap) = h.kept(ws, x, x.c.at(1.0), slack) {
                out.push(Part { c: ci, s: (0.0, TAU), v: None, gap });
            }
            continue;
        }
        let spans: Vec<(f64, f64)> = if x.closed {
            (0..cuts.len()).map(|k| (cuts[k], if k + 1 < cuts.len() { cuts[k + 1] } else { cuts[0] + TAU })).collect()
        } else {
            let mut all = vec![x.s.0];
            all.extend(cuts);
            all.push(x.s.1);
            all.windows(2).map(|w| (w[0], w[1])).collect()
        };
        for (a, b) in spans {
            if (b - a) * speed <= merge {
                continue;
            }
            let q = [0.5, 0.29, 0.77].map(|k| h.kept(ws, x, x.c.at(a + (b - a) * k), slack));
            let [Some(g0), Some(g1), Some(g2)] = q else {
                if (q != [None; 3] || matches!(x.join, Join::Seam { .. }) || x.w.iter().any(|&w| matches!(ws[w].of, Of::Rib(_)))) && debug() {
                    eprintln!("part of {:?} {:?} {:?} kept {q:?}: {:?} .. {:?}", ws[x.w[0]].of, ws[x.w[1]].of, x.join, x.c.at(a), x.c.at(b));
                    for k in [0.5, 0.29, 0.77] {
                        let p = x.c.at(a + (b - a) * k);
                        let there = x.w.map(|w| (h.owns(&ws[w], p), h.inside(h.foot(&ws[w], p), p)));
                        eprintln!("    {p:?} gap {} by f{} there {there:?}", h.gap_from(p, -slack), h.last.get());
                    }
                }
                continue;
            };
            if matches!(x.join, Join::Cross | Join::Side { .. }) && !h.sides_there(ws, x, x.c.at(0.5 * (a + b)), (b - a) * speed, slack) {
                if debug() {
                    eprintln!("a third wall along {:?} {:?} {:?}: {:?} .. {:?}", ws[x.w[0]].of, ws[x.w[1]].of, x.join, x.c.at(a), x.c.at(b));
                }
                continue;
            }
            if !x.closed && (a == x.s.0 || b == x.s.1) && !x.pcs.as_ref().is_some_and(|p| p.1) {
                if debug() {
                    eprintln!("runs away: {:?} {:?} {:?}: {:?} .. {:?}", ws[x.w[0]].of, ws[x.w[1]].of, x.join, x.c.at(a), x.c.at(b));
                }
                return Err("shell: a wall runs away".into());
            }
            let mut place = |p: P3| {
                let k = places.iter().position(|&q| dist(p, q) <= merge).unwrap_or_else(|| {
                    places.push(p);
                    places.len() - 1
                });
                k
            };
            let v = [place(x.c.at(a)), place(x.c.at(b))];
            out.push(Part { c: ci, s: (a, b), v: Some(v), gap: g0.min(g1).min(g2) });
        }
    }
    let used = |out: &[Part], v: usize, c: usize| out.iter().any(|p| p.c != c && p.v.is_some_and(|x| x.contains(&v)));
    // Where a curve leaves a wall it touched, a short part beside the touch still counts as clear.
    // It leads nowhere.
    while let Some(k) = (0..out.len()).find(|&k| {
        let p = &out[k];
        p.gap < -1e-3 * h.near && p.v.is_some_and(|v| v.iter().any(|&v| out.iter().filter_map(|x| x.v).flatten().filter(|&x| x == v).count() == 1))
    }) {
        out.remove(k);
    }
    // A seam is needed only where a wall goes all the way round.
    for (k, w) in ws.iter_mut().enumerate() {
        for d in 0..2 {
            if !matches!(w.cut[d], Some((_, true))) {
                continue;
            }
            let mut at: Vec<f64> = Vec::new();
            for p in out.iter().filter(|p| cs[p.c].w.contains(&k) && !matches!(cs[p.c].join, Join::Seam { .. })) {
                at.extend((0..=96).map(|i| w.surf.invert(cs[p.c].c.at(p.s.0 + (p.s.1 - p.s.0) * i as f64 / 96.0), None)[d].rem_euclid(TAU)));
            }
            let Some((gap, from)) = widest(at).filter(|x| x.0 > 0.2) else { continue };
            w.cut[d] = Some((from + 0.5 * gap, false));
            let along = |c: &Curve| (matches!(c, Curve::Circle { .. }) && matches!(w.surf, Surface::Torus(..)) && {
                let (a, b) = (w.surf.invert(c.at(0.0), None), w.surf.invert(c.at(0.1), None));
                (a[0] - b[0]).abs() > 1e-3
            }) as usize;
            out.retain(|p| !(cs[p.c].w[0] == k && matches!(cs[p.c].join, Join::Seam { .. }) && along(&cs[p.c].c) == d));
        }
    }
    // A cut where no other curve's part ends is none.
    let mut i = 0;
    while i < out.len() {
        // (A traced curve does not go on past its start.)
        let on = |i: usize, j: usize| cs[out[i].c].closed || (out[j].s.0 - out[i].s.1).abs() < h.near;
        let j = (0..out.len()).find(|&j| j != i && out[j].c == out[i].c && on(i, j) && matches!((out[i].v, out[j].v), (Some(a), Some(b)) if a[1] == b[0]) && !used(&out, out[i].v.unwrap()[1], out[i].c));
        match (j, out[i].v) {
            (Some(j), Some(a)) => {
                let b = out[j].v.unwrap();
                let l = out[j].s.1 - out[j].s.0;
                out[i].s.1 += l;
                out[i].v = Some([a[0], b[1]]);
                out.remove(j);
                i -= (j < i) as usize;
            }
            (None, Some(a)) if a[0] == a[1] && !used(&out, a[0], out[i].c) => {
                out[i].v = None;
                i += 1;
            }
            _ => i += 1,
        }
    }
    // Places a little apart are neither one nor two.
    let held = |i: usize| out.iter().any(|x| x.v.is_some_and(|v| v.contains(&i)));
    for (i, p) in places.iter().enumerate().filter(|x| held(x.0)) {
        if let Some(q) = (0..i).filter(|&k| held(k)).map(|k| places[k]).find(|q| dist(*p, *q) < 2.0 * merge) {
            if debug() {
                eprintln!("nearly meet: {p:?} {q:?}, {:e} apart, near {:e}", dist(*p, q), h.near);
                for x in out.iter().filter(|x| x.v.is_some_and(|v| v.contains(&i))) {
                    let c = &cs[x.c];
                    eprintln!("  {:?} {:?} {:?} {:?} .. {:?}", ws[c.w[0]].of, ws[c.w[1]].of, c.join, c.c.at(x.s.0), c.c.at(x.s.1));
                }
            }
            return Err("shell: corners of the walls nearly meet".into());
        }
    }
    Ok((out, places))
}

/// The line or circle a spline edge is in truth, with the edge's ends on it.
fn elementary(ed: &GEdge, near: f64) -> Option<(Curve, f64, f64)> {
    let c = ed.curve.as_ref().filter(|c| matches!(c, Curve::Nurbs(_)))?;
    let at = |k: usize| c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0);
    let fits = |x: &Curve| (0..=32).all(|k| dist(x.at(x.project(at(k), None)), at(k)) <= near);
    let (a, m, b) = (at(0), at(11), at(22));
    let l = Curve::Line { p: a, d: unit(sub(at(32), a)) };
    if ed.v0 != ed.v1 && fits(&l) {
        let t = l.project(at(32), None);
        return Some((l, 0.0, t));
    }
    let (u, v) = (sub(m, a), sub(b, a));
    let n = cross(u, v);
    if !(len(n) > 1e-9 * len(u) * len(v)) {
        return None;
    }
    // The centre of the circle through three points.
    let w = add(mul(cross(v, n), dot(u, u)), mul(cross(n, u), dot(v, v)));
    let o = madd(a, w, 0.5 / dot(n, n));
    let x = Curve::Circle { ax: Ax::new(o, n, Some(sub(a, o))), r: dist(a, o) };
    if !fits(&x) {
        return None;
    }
    let end = if ed.v0 == ed.v1 { TAU } else { x.project(at(32), Some(PI)) };
    Some((x, 0.0, end))
}

/// Hollows the solid by its walls' own section (see above).
pub(crate) fn hollow(g: &GBrep, open: &[usize], t: f64, scale: f64) -> R<GBrep> {
    let near = (1e-7 * scale).max(1e-7);
    let src = g;
    let mut plain = g.clone();
    for ed in plain.edges.iter_mut() {
        if let Some((c, t0, t1)) = elementary(ed, near) {
            (ed.curve, ed.t0, ed.t1) = (Some(c), t0, t1);
        }
    }
    let g = &plain;
    let ef = edge_faces(g);
    for f in &g.faces {
        if !matches!(f.surf, Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Sphere(..) | Surface::Torus(..)) {
            return Err("shell: walls that meet beside a free-form one".into());
        }
    }
    let mut kinds = Vec::with_capacity(g.edges.len());
    for (e, ed) in g.edges.iter().enumerate() {
        let u = &ef[e];
        kinds.push(match (&ed.curve, u.len()) {
            (None, 1) => Kind::Seam,
            (Some(c), 2) => kind_of(g, ed, c, u),
            _ => return Err("shell: an edge not shared by two faces".into()),
        });
        if u.len() == 2 && u[0].0 != u[1].0 && open.contains(&u[0].0) | open.contains(&u[1].0) {
            if open.contains(&u[0].0) && open.contains(&u[1].0) {
                return Err("shell: walls that meet beside openings side by side".into());
            }
        }
    }
    if debug() {
        crate::gshell::describe(g, &ef, &kinds, open, t);
    }
    let mut vf: Vec<Vec<usize>> = vec![Vec::new(); g.verts.len()];
    for (e, ed) in g.edges.iter().enumerate() {
        for v in [ed.v0, ed.v1] {
            for u in &ef[e] {
                if !vf[v].contains(&u.0) {
                    vf[v].push(u.0);
                }
            }
        }
    }
    let dev = t / 20.0;
    let gp: Vec<Vec<Vec<P2>>> = g.faces.iter().map(|f| aligned(&f.surf, wire_polys(g, f, dev))).collect();
    let ra = rails(g, &[]);
    let sg = g
        .faces
        .iter()
        .map(|f| {
            let e = f.wires.iter().flatten().find(|u| g.edges[u.0].curve.is_some()).ok_or("shell: a face without edges")?.0;
            let ed = &g.edges[e];
            let p = ed.curve.as_ref().unwrap().at(0.5 * (ed.t0 + ed.t1));
            Ok(if dot(grad(&f.surf, p, 1e-7 * scale), n_out(f, p, None)) > 0.0 { 1.0 } else { -1.0 })
        })
        .collect::<R<Vec<f64>>>()?;
    let mut at_open: Vec<bool> = g.faces.iter().map(|f| f.wires.iter().flatten().any(|u| ef[u.0].iter().any(|x| open.contains(&x.0)))).collect();
    let sides = sides(g, &gp, &ra, &[], dev);
    let concave = (0..g.edges.len()).filter(|&e| kinds[e] == Kind::Concave).map(|e| {
        let ends = [g.edges[e].v0, g.edges[e].v1].iter().any(|&v| vf[v].iter().any(|f| open.contains(f)));
        let (f, i) = (ef[e][0].0, |f: usize| g.faces[f].wires.iter().flatten().position(|u| u.0 == e));
        (e, i(f).filter(|_| !ends).map(|i| sides[f].ebx[i]))
    }).collect();
    // Where the opening is a smooth continuation of a kept face, the wall ends straight across.
    let mut ribs = vec![None; g.edges.len()];
    for (e, ed) in g.edges.iter().enumerate().filter(|&(e, _)| kinds[e] == Kind::Tangent) {
        let (Some(o), Some(k)) = (ef[e].iter().map(|u| u.0).find(|f| open.contains(f)), ef[e].iter().map(|u| u.0).find(|f| !open.contains(f))) else { continue };
        let c = ed.curve.as_ref().unwrap();
        let err = "shell: walls that meet beside a tangent opening";
        // (The solid's own edge is cut where a rib ends: it must be the curve worked with.)
        if matches!(src.edges[e].curve, Some(Curve::Nurbs(_))) || ed.t1 <= ed.t0 {
            return Err(err.into());
        }
        let tm = 0.5 * (ed.t0 + ed.t1);
        let (p, d) = c.d1(tm);
        let s = across(c, p, unit(d), n_out(&g.faces[k], p, None)).ok_or(err)?;
        // Into the opened face, seen along its plane.
        let fw = ef[e].iter().find(|u| u.0 == o).unwrap().1;
        let to = cross(normal(&g.faces[o].surf, g.faces[o].surf.invert(p, None)), mul(unit(d), if fw { 1.0 } else { -1.0 }));
        let way = dot(grad(&s, p, 1e-7 * scale), to);
        if !(way.abs() > 0.5) {
            return Err(err.into());
        }
        ribs[e] = Some((s, -way.signum()));
    }
    let ribbed = ribs.iter().any(|r| r.is_some());
    let gone: Vec<bool> = g.faces.iter().enumerate().map(|(f, face)| {
        ribbed && !open.contains(&f) && face.wires.iter().flatten().any(|u| ribs[u.0].is_some()) && {
            let ed = &g.edges[face.wires[0][0].0];
            ed.curve.as_ref().is_some_and(|c| {
                let uv = face.surf.invert(c.at(0.5 * (ed.t0 + ed.t1)), None);
                let p = face.surf.at(uv[0], uv[1]);
                offset_surface(&face.surf, p, n_out(face, p, Some(uv)), -t, 1e-7 * scale, ([0.0; 2], [0.0; 2]), 1e-10 * scale).is_err()
            })
        }
    }).collect();
    for (e, _) in kinds.iter().enumerate().filter(|x| *x.1 == Kind::Tangent) {
        for k in 0..2 {
            if gone[ef[e][1 - k].0] {
                at_open[ef[e][k].0] = true;
            }
        }
    }
    // A cone whose solid lies outside it: round its tip the hollow keeps t from the tip alone.
    let mut tips = Vec::new();
    for (f, face) in g.faces.iter().enumerate().filter(|x| !open.contains(&x.0)) {
        let Surface::Cone(ax, r, ang) = &face.surf else { continue };
        let Some(v) = face.wires.iter().flatten().find(|u| g.edges[u.0].curve.is_none()).map(|u| g.edges[u.0].v0) else { continue };
        let o = madd(ax.o, ax.z, -r / ang.tan());
        let edge = face.wires.iter().flatten().find_map(|u| g.edges[u.0].curve.as_ref().map(|c| c.at(0.5 * (g.edges[u.0].t0 + g.edges[u.0].t1))));
        let Some(q) = edge.filter(|_| dist(o, g.verts[v].p) <= near) else { continue };
        let up = mul(ax.z, dot(sub(q, o), ax.z).signum());
        let n = n_out(face, q, None);
        let down = dot(n, up);
        if down > 0.0 {
            tips.push((v, f, Ax { o: madd(o, up, -t * down), ..*ax }, t * (1.0 - down * down).max(0.0).sqrt()));
        }
    }
    let h = Hollow { ribs, ribbed, gone, tips, at_open, concave, last: Default::default(), g, ef: &ef, kinds: &kinds, open, t, scale, near, sides, sg, vf };
    let mut ws = walls(&h)?;
    let cs = candidates(&h, &ws)?;
    let (ps, places) = parts(&h, &mut ws, &cs)?;
    if debug() {
        eprintln!("hollow: {} walls, {} curves, {} parts, {} corners", ws.len(), cs.len(), ps.len(), places.len());
        for p in &ps {
            let x = &cs[p.c];
            eprintln!("  {:?} {:?} {:?} {} corners {:?} {:.4?} .. {:.4?}", ws[x.w[0]].of, ws[x.w[1]].of, x.join, format!("{:?}", x.c).chars().take_while(|c| c.is_alphabetic()).collect::<String>(), p.v, x.c.at(p.s.0), x.c.at(p.s.1));
        }
    }
    if debug() {
        for (v, &p) in places.iter().enumerate() {
            let n = ps.iter().filter_map(|x| x.v).flatten().filter(|&x| x == v).count();
            let seam = ps.iter().filter(|x| matches!(cs[x.c].join, Join::Seam { .. })).filter_map(|x| x.v).flatten().any(|x| x == v);
            if n == 1 || n == 2 && seam {
                eprintln!("loose end {p:?}, {} from its walls:", if h.short(p, -4.0 * near) { { let f = h.last.get(); format!("nearer than t (to f{f} or an edge) {} in {} past {} beyond {} border {} sides {:?}", sdist(&g.faces[f].surf, p).unwrap(), h.foot_in(f, p), h.past(f, p), h.beyond(f, p), h.near_border(f, p, t), g.faces[f].wires.iter().flatten().map(|&(e, _)| h.ribs[e].as_ref().map(|r| r.1 * sdist(&r.0, p).unwrap())).collect::<Vec<_>>()) } } else { "clear".into() });
                for w in ws.iter().filter(|w| sdist(&w.surf, p).unwrap().abs() < 10.0 * near && !apart(&w.bx, &[p, p], near)) {
                    eprintln!("    {:?} {} there {} inside {}", w.of, format!("{:?}", w.surf).split('(').next().unwrap(), h.owns(w, p), h.inside(h.foot(w, p), p));
                }
            }
        }
    }
    if ps.is_empty() {
        return Err("shell: nothing is left to hollow out".into());
    }
    build(&h, src, &ws, &cs, &ps, &places, &gp, dev)
}

fn build(h: &Hollow, src: &GBrep, ws: &[Wall], cs: &[Cand], ps: &[Part], places: &[P3], gp: &[Vec<Vec<P2>>], dev: f64) -> R<GBrep> {
    let (g, scale) = (h.g, h.scale);
    let tol = (1e-9 * scale).max(1e-7);
    let mut out = GBrep { verts: src.verts.clone(), edges: src.edges.clone(), faces: Vec::new(), shells: Vec::new(), solids: Vec::new() };
    let mut map = vec![usize::MAX; g.faces.len()];
    for (fi, f) in g.faces.iter().enumerate().filter(|x| !h.is_open(x.0)) {
        map[fi] = out.faces.len();
        out.faces.push(f.clone());
    }
    let opened: Vec<Vec<(usize, PCurve, Option<PCurve>)>> = out
        .edges
        .iter_mut()
        .map(|e| {
            let (kept, gone) = std::mem::take(&mut e.pcs).into_iter().partition(|x| map[x.0] != usize::MAX);
            e.pcs = kept;
            e.pcs.iter_mut().for_each(|x| x.0 = map[x.0]);
            gone
        })
        .collect();
    drop(opened);
    let nv = out.verts.len();
    let nf = out.faces.len();
    out.verts.extend(places.iter().map(|&p| GVert { p, tol }));
    // The edges with a rib are cut where it ends; between, the rib comes up to the edge and leaves
    // no rim.
    let mut at_vert: Vec<usize> = (nv..nv + places.len()).collect();
    let mut pieces: Vec<Vec<(usize, bool)>> = vec![Vec::new(); src.edges.len()];
    let mut tops: Vec<(usize, f64)> = vec![(usize::MAX, 0.0); ps.len()];
    for (e, _) in h.ribs.iter().enumerate().filter(|x| x.1.is_some()) {
        let ed = src.edges[e].clone();
        let slack = h.near / len(ed.curve.as_ref().unwrap().d1(ed.t0).1).max(1e-300);
        let mut runs: Vec<(f64, f64, usize, usize, usize)> = Vec::new();
        for (i, p) in ps.iter().enumerate().filter(|x| cs[x.1.c].join == (Join::Top { e })) {
            if p.v.is_none() {
                pieces[e] = vec![(e, true)];
                tops[i] = (e, ed.t0 - p.s.0);
                continue;
            }
            let v = p.v.unwrap();
            let sh = if cs[p.c].closed { TAU * ((ed.t0 - slack - p.s.0) / TAU).ceil() } else { 0.0 };
            let (a, b) = (p.s.0 + sh, p.s.1 + sh);
            if b > ed.t1 + slack || a < ed.t0 - slack {
                return Err("shell: a rib that goes on past its edge's start".into());
            }
            for (s, t, k, w) in [(a, ed.t0, v[0], ed.v0), (b, ed.t1, v[1], ed.v1)] {
                if (s - t).abs() <= slack {
                    at_vert[k] = w;
                }
            }
            tops[i].1 = sh;
            runs.push((a, b, v[0], v[1], i));
        }
        runs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut from = (ed.t0, ed.v0);
        for (a, b, v0, v1, i) in runs {
            if a > from.0 + slack {
                pieces[e].push((out.edges.len(), false));
                out.edges.push(GEdge { t0: from.0, t1: a, v0: from.1, v1: at_vert[v0], ..out.edges[e].clone() });
            }
            tops[i].0 = out.edges.len();
            pieces[e].push((out.edges.len(), true));
            let (a, b) = (if at_vert[v0] == ed.v0 { ed.t0 } else { a }, if at_vert[v1] == ed.v1 && b > ed.t0 + slack { ed.t1.min(b + 2.0 * slack) } else { b });
            out.edges.push(GEdge { t0: a, t1: b, v0: at_vert[v0], v1: at_vert[v1], ..out.edges[e].clone() });
            from = (b, at_vert[v1]);
        }
        if !pieces[e].is_empty() && pieces[e][0].0 != e && from.0 < ed.t1 - slack {
            pieces[e].push((out.edges.len(), false));
            out.edges.push(GEdge { t0: from.0, v0: from.1, ..out.edges[e].clone() });
        }
    }
    let cut_up = |e: usize, fw: bool| -> Vec<(usize, bool)> {
        let mut all = pieces[e].clone();
        if !fw {
            all.reverse();
        }
        all
    };
    for f in out.faces.iter_mut() {
        for w in f.wires.iter_mut() {
            *w = w.iter().flat_map(|&(e, fw)| if pieces[e].is_empty() { vec![(e, fw)] } else { cut_up(e, fw).into_iter().map(|x| (x.0, fw)).collect() }).collect();
        }
    }
    let ne = out.edges.len();
    let mut uses: Vec<Vec<Use>> = ws.iter().map(|_| Vec::new()).collect();
    for (i, p) in ps.iter().enumerate() {
        let x = &cs[p.c];
        let top = tops[i];
        // (In the parameters of the edge it is.)
        let p = &Part { s: (p.s.0 + top.1, p.s.1 + top.1), ..*p };
        let v = match p.v {
            None if top.0 != usize::MAX => [out.edges[top.0].v0, out.edges[top.0].v1],
            Some(v) => v.map(|k| at_vert[k]),
            None => {
                out.verts.push(GVert { p: x.c.at(p.s.0), tol });
                [out.verts.len() - 1; 2]
            }
        };
        // Lines and circles of an imported solid lie on its faces within its tolerance only.
        let mut off = x.pcs.as_ref().map_or(0.0, |p| p.2);
        for k in 0..=16 {
            let q = x.c.at(p.s.0 + (p.s.1 - p.s.0) * k as f64 / 16.0);
            off = x.w.iter().map(|&w| sdist(&ws[w].surf, q).unwrap().abs()).fold(off, f64::max);
        }
        if off > 4.0 * h.near {
            if debug() {
                eprintln!("off {off:e}: {:?} {:?} {:?} traced {} at {:?}", ws[x.w[0]].of, ws[x.w[1]].of, x.join, x.pcs.is_some(), x.c.at(p.s.0));
            }
            return Err("shell: a wall's edge is off its faces".into());
        }
        let etol = tol.max(1.1 * off);
        for (k, s) in [(0, p.s.0), (1, p.s.1)] {
            let w = &mut out.verts[v[k]];
            w.tol = w.tol.max(etol).max(1.1 * dist(w.p, x.c.at(s)));
        }
        let e = if top.0 == usize::MAX {
            out.edges.push(GEdge { curve: Some(x.c.clone()), t0: p.s.0, t1: p.s.1, v0: v[0], v1: v[1], tol: etol, pcs: Vec::new() });
            out.edges.len() - 1
        } else {
            let ed = &mut out.edges[top.0];
            ed.tol = ed.tol.max(etol);
            top.0
        };
        let tm = 0.5 * (p.s.0 + p.s.1);
        let (q, tan) = x.c.d1(tm);
        let tan = unit(tan);
        // The parameter curve on a wall, its middle within the wall's own turn; along the turn's
        // end, on the side where the face lies.
        let place = |k: usize, into: Option<P3>| -> PCurve {
            let w = &ws[x.w[k]];
            if matches!(w.surf, Surface::Plane(_)) {
                return PCurve::Line { o: [0.0; 2], d: [0.0; 2] };
            }
            let m = w.surf.invert(q, None);
            let near = [0, 1].map(|k| match w.cut[k] {
                Some((c, _)) => {
                    let u = c + (m[k] - c).rem_euclid(TAU);
                    let (_, du, dv) = w.surf.d1(m[0], m[1]);
                    match into {
                        Some(d) if (u - c).min(c + TAU - u) < 1e-7 => c + if dot(d, [du, dv][k]) > 0.0 { 0.0 } else { TAU },
                        _ => u,
                    }
                }
                None => m[k],
            });
            let pc = match &x.pcs {
                Some((pcs, ..)) => pcs[k].clone(),
                None => {
                    let start = w.surf.invert(x.c.at(p.s.0), Some(near));
                    pcurve(&x.c, p.s.0, p.s.1, &w.surf, 1e-9 * scale, Some(start)).0
                }
            };
            let m = pc.at(tm);
            let sh = [0, 1].map(|k| if w.cut[k].is_some() { TAU * ((near[k] - m[k]) / TAU).round() } else { 0.0 });
            pc.shifted(sh[0], sh[1])
        };
        let one = |fw: bool, pc: PCurve, pc2: Option<PCurve>| -> Use {
            let c = if fw { &pc } else { pc2.as_ref().unwrap_or(&pc) };
            let (a, b) = (c.at(p.s.0), c.at(p.s.1));
            let (uv0, uv1, v0, v1) = if fw { (a, b, v[0], v[1]) } else { (b, a, v[1], v[0]) };
            Use { e, fw, pc, pc2, v0, v1, uv0, uv1 }
        };
        if let Join::Seam { .. } = x.join {
            let w = &ws[x.w[0]];
            let pc = place(0, None);
            let (a, b) = (pc.at(p.s.0), pc.at(p.s.1));
            // Counter-clockwise round the turn: at its end the seam runs up, at its start down;
            // the other way for a seam along the first parameter.
            let k = ((b[0] - a[0]).abs() > (b[1] - a[1]).abs()) as usize;
            let up = b[1 - k] > a[1 - k];
            let Some((c, true)) = w.cut[k] else { return Err("shell: a seam where the wall has none".into()) };
            let at = |x: f64| {
                let d = x - pc.at(tm)[k];
                let d = TAU * (d / TAU).round();
                if k == 0 { pc.shifted(d, 0.0) } else { pc.shifted(0.0, d) }
            };
            let (first, last) = (at(c), at(c + TAU));
            let fw_last = up == (k == 0);
            let (f, b) = if fw_last { (last, first) } else { (first, last) };
            uses[x.w[0]].extend([one(true, f.clone(), Some(b.clone())), one(false, f, Some(b))]);
            continue;
        }
        for k in 0..if top.0 == usize::MAX { 2 } else { 1 } {
            let w = &ws[x.w[k]];
            let mut into = h.inward(ws, x, k, q).unwrap();
            if let Of::Open(_) = w.of {
                // The rim is the other side.
                into = mul(into, -1.0);
            }
            let uv = w.surf.invert(q, None);
            let left = cross(unit(w.surf.normal(uv[0], uv[1])), tan);
            let d = dot(left, unit(into));
            if !(d.abs() > 1e-3) {
                return Err("shell: walls nearly touch along an edge".into());
            }
            uses[x.w[k]].push(one(d > 0.0, place(k, Some(into)), None));
        }
        if x.join == Join::Cross {
            let n = x.w.map(|w| unit(grad(&ws[w].surf, q, 1e-7 * scale)));
            if len(cross(n[0], n[1])) < 1e-3 {
                return Err("shell: walls nearly touch along an edge".into());
            }
        }
    }
    let mut mouths = 0;
    for (w, mut us) in ws.iter().zip(uses) {
        let (p, rev) = match w.of {
            Of::Open(f) => {
                mouths += (!us.is_empty() || h.ribs.iter().enumerate().any(|(e, _)| h.ef[e].iter().any(|u| u.0 == f) && pieces[e].iter().any(|x| x.1))) as usize;
                let face = &g.faces[f];
                let own = face.wires.iter().flatten().flat_map(|&(e, fw)| if pieces[e].is_empty() { vec![(e, fw)] } else { cut_up(e, fw).into_iter().filter(|x| !x.1).map(|x| (x.0, fw)).collect() });
                for (e, fw) in own {
                    let ed = &out.edges[e];
                    let (v0, v1) = if fw { (ed.v0, ed.v1) } else { (ed.v1, ed.v0) };
                    us.push(Use { e, fw, pc: PCurve::Line { o: [0.0; 2], d: [0.0; 2] }, pc2: None, v0, v1, uv0: [0.0; 2], uv1: [0.0; 2] });
                }
                // (Ribs all round leave no rim.)
                if us.is_empty() {
                    continue;
                }
                (None, face.rev)
            }
            _ => match us.iter().find(|u| !matches!(w.of, Of::Rib(_)) || u.e >= ne).or(us.first()) {
                Some(u) => (Some(out.edges[u.e].curve.as_ref().unwrap().at(out.edges[u.e].t0)), false),
                None => continue,
            },
        };
        if let Surface::Plane(ax) = &w.surf {
            for u in us.iter_mut() {
                u.uv0 = crate::gbool::local2(ax, out.verts[u.v0].p);
                u.uv1 = crate::gbool::local2(ax, out.verts[u.v1].p);
            }
        }
        let rev = p.map_or(rev, |p| {
            let uv = w.surf.invert(p, None);
            // The wall's material lies on the outer side of the hollow.
            dot(w.surf.normal(uv[0], uv[1]), mul(grad(&w.surf, p, 1e-7 * scale), w.out)) > 0.0
        });
        crate::gbool::faces_from_uses(&mut out, &w.surf, rev, tol, &us, scale).map_err(|e| {
            if debug() {
                eprintln!("wall {:?}: {e}", w.of);
            }
            format!("shell: walls do not close ({})", e.trim_start_matches("boolean: "))
        })?;
    }
    if mouths == 0 {
        return Err("shell: the hollow does not reach an opened face".into());
    }
    out.shells = vec![(0..out.faces.len()).collect()];
    out.solids = vec![vec![0]];
    // The new faces alone, against the kept ones.
    let rims: Vec<usize> = (nf..out.faces.len()).filter(|&f| out.faces[f].wires.iter().flatten().any(|u| u.0 < ne)).collect();
    let mut ig = out.clone();
    let ip: Vec<Vec<Vec<P2>>> = out.faces.iter().enumerate().map(|(k, f)| if k < nf || rims.contains(&k) { Vec::new() } else { aligned(&f.surf, wire_polys(&out, f, dev)) }).collect();
    // Numbers of their own, that no face of the solid has.
    let base = g.faces.len();
    let (mut faces, mut polys) = (vec![out.faces[0].clone(); base], vec![Vec::new(); base]);
    for (k, p) in ip.into_iter().enumerate().filter(|x| x.0 >= nf && !rims.contains(&x.0)) {
        faces.push(out.faces[k].clone());
        polys.push(p);
    }
    ig.faces = faces;
    let margin = g.edges.iter().map(|e| e.tol).fold(1e-6 * scale, f64::max).max(1e-4 * h.t).min(0.1 * h.t);
    // Along a rib the hollow comes up to the outer side.
    let at: Vec<P3> = places.iter().copied().filter(|&p| (0..h.ribs.len()).any(|e| h.ribs[e].is_some() && h.on_rib(e, p).is_some_and(|x| x.1 < h.near))).collect();
    // (On its opened side the distance from the face it ends does not count there.)
    let on = |p: P3| {
        let beside = |e: usize| h.ribs[e].is_some() && h.open_side(e, p) && {
            let (ed, c) = h.edge(e);
            nearest(ed, c, p).0 <= h.t + h.near
        };
        h.ribbed && (0..h.ribs.len()).any(beside) && h.gap(p) >= -margin
    };
    if !keeps_distance(g, gp, &ig, &polys, h.open, base, h.t, margin, dev, &Meet { faces: 0..0, at: &at, on: &on }) {
        return Err("shell: the hollow comes too near to a wall".into());
    }
    crate::gfillet::compact(&mut out);
    out.fix_tolerances();
    crate::gshell_check::sound(&out, src)?;
    Ok(out)
}
