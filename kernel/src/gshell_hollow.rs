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
use crate::gshell_free::{Moved, offset_any};
use crate::gshell_sheet::{Base, Core, Sheet, feet, foot, foot_from, foot_of, tube};
use std::f64::consts::{PI, TAU};
use std::rc::Rc;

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
    /// The faces moved onto it: those of one surface make one wall.
    fs: Vec<usize>,
    sh: Sheet,
    /// Sign that turns the gradient of the surface's distance out of the hollow.
    out: f64,
    bx: Bx,
    /// Surfaces across the wall where it may end without another wall crossing it.
    ends: Vec<End>,
    /// The part of space where each of the first ends can matter, where that is known.
    reach: Vec<Option<Bx>>,
    /// Where its parameters start over: at a seam of its own (true) or somewhere it does not reach.
    cut: [Option<(f64, bool)>; 2],
}

enum End {
    On(Surface),
    /// Across the face f along its edge e, that is no line or circle.
    Edge { e: usize, f: usize },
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
    /// One wall with itself, where its parameter k starts over.
    Seam { k: usize },
}

struct Cand {
    c: Curve,
    w: [usize; 2],
    join: Join,
    s: (f64, f64),
    closed: bool,
    /// Whether it may end at its ends: where the walls touch, or a traced one is back at its start.
    stops: [bool; 2],
    /// A traced curve's parameter curves on both walls, and how far it strays from them.
    pcs: Option<([PCurve; 2], f64)>,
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
    fs: Vec<Rc<Base>>,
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
    /// Per edge the points at which the search for a foot on it begins (`feet`).
    feet: Vec<std::cell::OnceCell<Vec<P3>>>,
    /// Per edge whether it goes on smoothly at its start and end (see `goes_on`).
    on: Vec<[std::cell::OnceCell<bool>; 2]>,
    cubes: std::cell::RefCell<std::collections::HashMap<[i64; 3], Rc<Near>>>,
    /// The kept face last found too near.
    last: std::cell::Cell<usize>,
    /// Faces at each vertex.
    vf: Vec<Vec<usize>>,
}

/// Faces, with their edges and those's places in the face; and concave edges.
type Near = (Vec<(usize, Vec<(usize, usize)>)>, Vec<usize>);

/// How far p is from a box at least.
#[inline(always)]
fn away(b: &Bx, p: P3) -> f64 {
    let x = (b[0][0] - p[0]).max(p[0] - b[1][0]).max(0.0);
    let y = (b[0][1] - p[1]).max(p[1] - b[1][1]).max(0.0);
    let z = (b[0][2] - p[2]).max(p[2] - b[1][2]).max(0.0);
    (x * x + y * y + z * z).sqrt()
}

fn debug() -> bool {
    std::env::var_os("BZK_DEBUG_SHELL").is_some()
}

/// Whether the pair of walls is asked for: BZK_DEBUG_PAIR="Face(1) Pipe(2)".
fn asked(ws: &[Wall], w: [usize; 2]) -> bool {
    std::env::var("BZK_DEBUG_PAIR").is_ok_and(|x| x == format!("{:?} {:?}", ws[w[0]].of, ws[w[1]].of))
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
    /// The outward normal of face f at the point nearest p.
    fn n_out(&self, f: usize, p: P3) -> P3 {
        n_out(&self.g.faces[f], p, Some(self.fs[f].invert(p)))
    }
    fn is_open(&self, f: usize) -> bool {
        self.open.contains(&f)
    }
    /// How far p lies outside face f's surface.
    fn above(&self, f: usize, p: P3) -> f64 {
        self.sg[f] * self.fs[f].dist(p)
    }
    /// Unit vector in face f across its edge e, into the face.
    fn into(&self, f: usize, e: usize, t: f64) -> P3 {
        let (ed, c) = self.edge(e);
        let fw = self.ef[e].iter().find(|u| u.0 == f).unwrap().1;
        let (p, tan) = c.d1(t);
        let tan = mul(unit(tan), if fw == (ed.t1 >= ed.t0) { 1.0 } else { -1.0 });
        let s = &self.g.faces[f].surf;
        unit(cross(normal(s, self.fs[f].invert(p)), tan))
    }
    /// The nearest of the face's edges to p (seams left out), and all as near, where one is nearer
    /// than `most`.
    fn border(&self, f: usize, p: P3, most: f64) -> (f64, Vec<(usize, f64)>) {
        self.border_of(&mut self.g.faces[f].wires.iter().flatten().zip(&self.sides[f].ebx).map(|(u, b)| (u.0, b)), p, most)
    }
    fn border_of(&self, edges: &mut dyn Iterator<Item = (usize, &Bx)>, p: P3, most: f64) -> (f64, Vec<(usize, f64)>) {
        let mut all: Vec<(f64, usize, f64)> = Vec::new();
        let mut best = most;
        for (e, bx) in edges {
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
        self.foot_by(f, p, &mut self.g.faces[f].wires.iter().flatten().zip(&self.sides[f].ebx).map(|(u, b)| (u.0, b)))
    }
    fn foot_by<'b>(&self, f: usize, p: P3, mut edges: impl Iterator<Item = (usize, &'b Bx)>) -> bool {
        let s = &self.g.faces[f].surf;
        let uv = self.fs[f].invert(p);
        if has(self.g, &self.sides[f], uv) {
            return true;
        }
        let q = s.at(uv[0], uv[1]);
        edges.any(|(e, bx)| {
            let ed = &self.g.edges[e];
            let tol = self.near + ed.tol;
            away(bx, q) <= tol && ed.curve.as_ref().is_some_and(|c| nearest(ed, c, q).0 <= tol)
        })
    }
    /// The point p of the wall behind f is where that wall ends at an edge of f. (Where the wall hardly moves along
    /// with its foot, close to its turning back, the foot itself is not known well enough to tell.)
    fn at_rim(&self, f: usize, p: P3) -> bool {
        if crate::budget::env_on!("BZK_NO_SHELL_AT_RIM") {
            return false;
        }
        let q = self.foot_on(f, p);
        self.g.faces[f].wires.iter().flatten().zip(&self.sides[f].ebx).any(|(&(e, _), bx)| {
            away(bx, q) <= 0.1 * self.t && {
                let (ed, c) = self.edge(e);
                let (d, x) = nearest(ed, c, q);
                let b = c.at(x);
                d <= 0.1 * self.t && dist(p, madd(b, self.n_out(f, b), -self.t)) <= self.near + ed.tol
            }
        })
    }
    /// The foot of p lies beyond an edge at which the face counts as going on: that to an opened
    /// face, on the inner side of which p lies.
    fn beyond(&self, f: usize, p: P3) -> bool {
        if !self.at_open[f] {
            return false;
        }
        let (_, at) = self.border(f, p, f64::INFINITY);
        let s = &self.g.faces[f].surf;
        let uv = self.fs[f].invert(p);
        let foot = s.at(uv[0], uv[1]);
        let mut found = false;
        // How far beyond its border the face can matter: at a blunt edge the walls beside it are
        // cut off that much farther out.
        let mut far = 4.0 * self.near;
        let mut from = foot;
        // (Where the opened face leans, the border next to p is not the one straight below the foot.)
        let mut off = f64::INFINITY;
        for &(e, t) in &at {
            from = self.edge(e).1.at(t);
            let other = self.ef[e].iter().map(|u| u.0).find(|&x| x != f).unwrap_or(f);
            if self.kinds[e] == Kind::Convex {
                // (A round face that dips back into the solid is no longer there.)
                if self.above(other, p) > self.near || self.is_open(other) && self.above(other, foot) < -self.near {
                    return false;
                }
                found |= self.is_open(other);
                // (Two kept walls that hardly turn there end where they meet.)
                if self.is_open(other) || crate::budget::env_on!("BZK_NO_SHELL_BLUNT_OPEN") {
                    let mut c = dot(self.n_out(f, from), self.n_out(other, from));
                    if self.is_open(other) && !crate::budget::env_on!("BZK_NO_SHELL_BELOW_FOOT") {
                        let (ed, curve) = self.edge(e);
                        let (d, x) = nearest(ed, curve, foot);
                        off = off.min(d);
                        c = c.max(dot(self.n_out(f, foot), self.n_out(other, curve.at(x))));
                    }
                    far += 1.5 * self.t * c.max(0.0) / (1.0 - c * c).max(1e-6).sqrt();
                }
            } else {
                // Past a corner the pipe of a concave edge goes on instead, or the face beyond a
                // smooth one.
                if dot(sub(foot, from), self.into(f, e, t)) < -self.near {
                    return false;
                }
            }
        }
        found && dist(foot, from).min(off) <= far
    }
    /// The point of the concave edge e whose distance counts for p (its curve goes on beyond an
    /// opened face), and whether it lies on the edge itself or on such a part.
    fn on_edge(&self, e: usize, p: P3) -> (P3, bool) {
        let (ed, c) = self.edge(e);
        let (lo, hi) = (ed.t0.min(ed.t1), ed.t0.max(ed.t1));
        let t = foot_from(self.feet[e].get_or_init(|| feet(c, lo, hi)), c, lo, hi, p);
        let q = c.at(t);
        let slack = self.near / len(c.d1(t).1).max(1e-300);
        if t >= lo - slack && t <= hi + slack {
            return (q, true);
        }
        let v = if (t < lo) == (ed.t0 <= ed.t1) { ed.v0 } else { ed.v1 };
        let opened = !self.goes_on(e, v) && self.vf[v].iter().any(|&o| self.is_open(o) && !self.ef[e].iter().any(|u| u.0 == o) && self.above(o, p) <= self.near);
        (q, opened)
    }
    /// The wall is really there at a point p of its surface: its foot lies in its face or edge.
    fn owns(&self, w: &Wall, p: P3) -> bool {
        match w.of {
            // (On the wall p is as far from the face as the wall is.)
            Of::Face(_) => w.fs.iter().any(|&f| away(&self.sides[f].bx, p) <= 1.01 * self.t + 20.0 * self.near && self.foot_in(f, p)) || w.fs.iter().any(|&f| self.beyond(f, p)) || !w.sh.elementary() && w.fs.iter().any(|&f| self.at_rim(f, p)),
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
                let uv = self.fs[f].invert(p);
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
        let uv = self.fs[f].invert(p);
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
        let uv = self.fs[f].invert(p);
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
        let t = foot(c, ed.t0, ed.t1, p);
        let (q, d) = c.d1(t);
        let slack = self.near / len(d).max(1e-300);
        if t < ed.t0.min(ed.t1) - slack || t > ed.t0.max(ed.t1) + slack {
            return None;
        }
        let k = self.ef[e].iter().map(|u| u.0).find(|&f| !self.is_open(f))?;
        let h = -dot(sub(p, q), self.n_out(k, q));
        (h >= -self.near && h <= self.t + self.near).then_some((q, h))
    }
    /// How much nearer than t the nearest kept face is to p (below zero then, else none).
    fn gap(&self, p: P3) -> f64 {
        self.gap_from(p, f64::NEG_INFINITY)
    }
    /// The gap at p is below x.
    fn short(&self, p: P3, x: f64) -> bool {
        x > -self.t && self.gap_from(p, x) < x
    }
    /// The kept faces, with those of their edges, and the concave edges (as numbers in their list)
    /// that may count for a point and its feet:
    /// space is parted into cubes as wide as the walls are thick, and each cube's are found once.
    fn by(&self, p: P3) -> Rc<Near> {
        let key = p.map(|x| (x / self.t).floor() as i64);
        if let Some(x) = self.cubes.borrow().get(&key) {
            return x.clone();
        }
        let mid = key.map(|k| (k as f64 + 0.5) * self.t);
        let r = 0.87 * self.t;
        let fs = (0..self.g.faces.len()).filter(|&f| !self.is_open(f) && away(&self.sides[f].bx, mid) <= r + if self.at_open[f] { 4.0 * self.t } else { self.t }).map(|f| {
            let es = self.g.faces[f].wires.iter().flatten().zip(&self.sides[f].ebx).enumerate().filter(|(_, (u, b))| away(b, mid) <= r + 2.0 * self.t + self.near + self.g.edges[u.0].tol);
            (f, es.map(|(k, (u, _))| (u.0, k)).collect())
        }).collect();
        let es = (0..self.concave.len()).filter(|&k| self.concave[k].1.is_none_or(|b| away(&b, mid) <= r + self.t)).collect();
        let x = Rc::new((fs, es));
        self.cubes.borrow_mut().insert(key, x.clone());
        x
    }
    /// The gap, or any value below `stop` where it is less.
    fn gap_from(&self, p: P3, stop: f64) -> f64 {
        // (Only what is less than `stop` counts, where that is asked: a little more for rounding.)
        self.gap_within(p, stop, if stop.is_finite() { (self.t * (1.0 + 1e-9) + stop).min(self.t) } else { self.t })
    }
    /// The gap, as far as it is less than `least` - t, or any value below `stop` where it is less than that.
    fn gap_within(&self, p: P3, stop: f64, mut least: f64) -> f64 {
        // Points come in rows: what was too near to the last one is asked first.
        let last = self.last.get();
        let by = self.by(p);
        for (f, es) in by.0.iter().filter(|x| x.0 == last).chain(by.0.iter().filter(|x| x.0 != last)) {
            let f = *f;
            let es = || es.iter().map(|&(e, k)| (e, &self.sides[f].ebx[k]));
            // (Beside an opened face the kept ones go on beyond it.)
            if away(&self.sides[f].bx, p) > if self.at_open[f] { 4.0 * self.t } else { least } {
                continue;
            }
            let d = self.fs[f].dist(p).abs();
            if d >= least {
                continue;
            }
            let past = || self.ribbed && (self.past(f, p) || self.through(self.foot_on(f, p), p));
            least = if self.foot_by(f, p, &mut es()) && !past() || self.at_open[f] && self.above(f, p) <= 0.0 && self.beyond(f, p) {
                d
            } else if self.ribbed {
                self.near_border(f, p, least)
            } else {
                self.border_of(&mut es(), p, least).0
            };
            if least - self.t < stop {
                self.last.set(f);
                return least - self.t;
            }
        }
        for &(v, ..) in &self.tips {
            least = least.min(dist(self.g.verts[v].p, p));
        }
        for (e, bx) in by.1.iter().map(|&k| &self.concave[k]) {
            if bx.is_some_and(|b| away(&b, p) >= least) {
                continue;
            }
            // (As far as from the whole line or circle at least.)
            let far = match self.edge(*e).1 {
                Curve::Line { p: o, d } => {
                    let q = sub(p, *o);
                    (dot(q, q) - dot(q, *d) * dot(q, *d) / dot(*d, *d)).max(0.0).sqrt()
                }
                Curve::Circle { ax, r } => {
                    let q = sub(p, ax.o);
                    let z = dot(q, ax.z);
                    ((dot(q, q) - z * z).max(0.0).sqrt() - r).hypot(z)
                }
                // (Of a spline that ends at its ends: from its samples, less the way to the next one.)
                c if bx.is_some() => {
                    let ed = &self.g.edges[*e];
                    let at = self.feet[*e].get_or_init(|| feet(c, ed.t0.min(ed.t1), ed.t0.max(ed.t1)));
                    at.windows(2).map(|w| dist(w[0], p).min(dist(w[1], p)) - 0.75 * dist(w[0], w[1])).fold(f64::INFINITY, f64::min)
                }
                _ => 0.0,
            };
            if far > least + 1e-9 * self.scale {
                continue;
            }
            let (q, there) = self.on_edge(*e, p);
            if there {
                least = least.min(dist(q, p));
            }
        }
        least - self.t
    }
    /// The concave edge e goes on smoothly in another at its vertex v: the pipes round both pass
    /// into each other and hide the ball there.
    fn goes_on(&self, e: usize, v: usize) -> bool {
        *self.on[e][(self.g.edges[e].v0 != v) as usize].get_or_init(|| self.goes_on_there(e, v))
    }
    /// Of a closed curve in several edges: whether another one goes on at the lower end of this one's range, and
    /// at the upper. What lies beyond is that one's.
    fn stops(&self, e: usize) -> [bool; 2] {
        let (ed, c) = self.edge(e);
        let (a, b) = if ed.t0 <= ed.t1 { (ed.v0, ed.v1) } else { (ed.v1, ed.v0) };
        if c.period().is_some() && ed.v0 != ed.v1 { [self.goes_on(e, a), self.goes_on(e, b)] } else { [false; 2] }
    }
    fn goes_on_there(&self, e: usize, v: usize) -> bool {
        let away = |e: usize| {
            let (ed, c) = self.edge(e);
            if ed.v0 == v { unit(c.d1(ed.t0).1) } else { mul(unit(c.d1(ed.t1).1), -1.0) }
        };
        let d = away(e);
        (0..self.g.edges.len()).any(|x| {
            let xd = &self.g.edges[x];
            x != e && self.kinds[x] == Kind::Concave && xd.v0 != xd.v1 && (xd.v0 == v || xd.v1 == v) && dot(d, away(x)) < -1.0 + 1e-9
        })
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

/// Axes of a ball so that the faces on it (centre o) lie round the first one, away from the poles
/// and the seam. None where they take up too much of the ball.
fn facing(h: &Hollow, fs: &[usize], o: P3) -> Option<Ax> {
    let mut at: Vec<P3> = Vec::new();
    for &(e, _) in fs.iter().flat_map(|&f| h.g.faces[f].wires.iter().flatten()) {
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
    if at.iter().any(|d| dot(*d, x) < 0.1) || fs.iter().any(|&f| h.foot_in(f, sub(o, x))) {
        return None;
    }
    let z = Ax::new(o, x, None).x;
    Some(Ax { o, z, x, y: cross(z, x) })
}

/// The kept faces in groups of one surface with the solid on the same side: moved they are one
/// wall. (Parted by hand in the model, or cut through by something: their walls would lie in each
/// other wherever they go on past an opening.)
fn groups(h: &Hollow) -> Vec<Vec<usize>> {
    let g = h.g;
    let alike = |a: &Surface, b: &Surface| match (a, b) {
        (Surface::Plane(_), Surface::Plane(_)) => true,
        (Surface::Cyl(_, r), Surface::Cyl(_, q)) | (Surface::Sphere(_, r), Surface::Sphere(_, q)) => (r - q).abs() < 0.1 * h.near,
        (Surface::Cone(a, _, x), Surface::Cone(b, _, y)) => (x - y * dot(a.z, b.z).signum()).abs() < 1e-9,
        (Surface::Torus(_, a, r), Surface::Torus(_, b, q)) => (a - b).abs() < 0.1 * h.near && (r - q).abs() < 0.1 * h.near,
        _ => false,
    };
    let same = |a: usize, b: usize| {
        let (fa, fb) = (&g.faces[a], &g.faces[b]);
        alike(&fa.surf, &fb.surf)
            && [(a, b), (b, a)].iter().all(|&(a, b)| {
                g.faces[b].wires.iter().flatten().filter_map(|u| g.edges[u.0].curve.as_ref().map(|c| (&g.edges[u.0], c))).all(|(ed, c)| {
                    (0..4).all(|k| {
                        let p = c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 4.0);
                        // (An edge lies on its face within its own tolerance only.)
                        let (sa, sb) = (&g.faces[a].surf, &g.faces[b].surf);
                        let uv = sb.invert(p, None);
                        let q = sb.at(uv[0], uv[1]);
                        sdist(sa, q).unwrap().abs() < 0.1 * h.near && (dot(q, q).is_finite() && dot(n_out(&g.faces[a], q, None), n_out(&g.faces[b], q, None)) > 1.0 - 1e-9 || dist(p, q) > h.near)
                    })
                })
            })
    };
    let one = std::env::var_os("BZK_NO_SHELL_ONE_WALL").is_some();
    let mut out: Vec<Vec<usize>> = Vec::new();
    for f in (0..g.faces.len()).filter(|&f| !h.is_open(f)) {
        match out.iter().position(|x| !one && x.iter().all(|&a| same(a, f))) {
            Some(k) => out[k].push(f),
            None => out.push(vec![f]),
        }
    }
    out
}

/// The wall behind the free-form face f, as far as it may be needed.
fn free_wall(h: &Hollow, f: usize) -> R<Sheet> {
    let b = &h.fs[f];
    let d = -h.sg[f] * h.t;
    let rg = b.range(if h.at_open[f] { 4.0 * h.t } else { 0.5 * h.t });
    if [(0, b.s.uperiod()), (1, b.s.vperiod())].iter().any(|&(k, p)| p.is_some_and(|p| rg[k][1] - rg[k][0] > 0.95 * p)) {
        return Err("shell: a free-form wall that goes all the way round".into());
    }
    let sh = Sheet { surf: offset_any(&b.s, rg, d, 1e-9 * h.scale)?, core: Core::Moved(b.clone(), d) };
    Ok(sh)
}

/// The hollow's walls.
fn walls(h: &Hollow) -> R<Vec<Wall>> {
    let g = h.g;
    let t = h.t;
    let grown = |b: &Bx, d: f64| [sub(b[0], [d; 3]), add(b[1], [d; 3])];
    let mut out = Vec::new();
    for &f in h.open {
        let surf = &g.faces[f].surf;
        if !matches!(surf, Surface::Plane(_)) {
            return Err("shell: walls meet beside a curved opening".into());
        }
        out.push(Wall { of: Of::Open(f), reach: vec![], fs: vec![f], sh: Sheet::plain(surf.clone()), out: h.sg[f], bx: grown(&h.sides[f].bx, 1.01 * t), ends: vec![], cut: [None; 2] });
    }
    for fs in groups(h) {
        let f = fs[0];
        let face = &g.faces[f];
        let bx = fs.iter().map(|&f| grown(&h.sides[f].bx, if h.at_open[f] { 4.0 * t } else { 1.01 * t }))
            .fold([[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]], |a: Bx, b| [[0, 1, 2].map(|k| a[0][k].min(b[0][k])), [0, 1, 2].map(|k| a[1][k].max(b[1][k]))]);
        let e = face.wires.iter().flatten().map(|u| u.0).find(|&e| g.edges[e].curve.is_some()).ok_or("shell: a face without edges")?;
        let (ed, c) = h.edge(e);
        let uv = h.fs[f].invert(c.at(0.5 * (ed.t0 + ed.t1)));
        let p = face.surf.at(uv[0], uv[1]);
        let n = n_out(face, p, Some(uv));
        // A face rounder than t has no moved one: what lies in its way is nearer to others.
        let elementary = Sheet::plain(face.surf.clone()).elementary();
        if !elementary && fs.iter().all(|&f| crate::gshell_halves::folds(g, f, t)) && !crate::budget::env_on!("BZK_NO_SHELL_UNFOLD") {
            continue;
        }
        let Ok(sh) = (if elementary {
            offset_surface(&face.surf, p, n, -t, 1e-7 * h.scale, ([0.0; 2], [0.0; 2]), 1e-10 * h.scale).map(Sheet::plain)
        } else {
            free_wall(h, f)
        }) else {
            if elementary { continue } else { return Err("shell: a free-form wall that cannot be fitted".into()) }
        };
        let mut ends = Vec::new();
        let mut cut = [None; 2];
        let sh = match (&sh.surf, &face.surf) {
            (&Surface::Sphere(_, r), Surface::Sphere(a, _)) => {
                cut[0] = Some((PI, false));
                Sheet::plain(Surface::Sphere(facing(h, &fs, a.o).ok_or("shell: walls that meet beside most of a ball")?, r))
            }
            _ => sh,
        };
        let edges = || fs.iter().flat_map(|&f| g.faces[f].wires.iter().flatten().map(move |u| (u.0, f)));
        let boxes = fs.iter().flat_map(|&f| &h.sides[f].ebx);
        let mut reach: Vec<Option<Bx>> = Vec::new();
        for ((e, f), b) in edges().zip(boxes) {
            if matches!(h.kinds[e], Kind::Convex | Kind::Seam) || g.edges[e].curve.is_none() || h.ef[e].iter().all(|u| fs.contains(&u.0)) {
                continue;
            }
            let (ed, c) = h.edge(e);
            let (p, tan) = c.d1(0.5 * (ed.t0 + ed.t1));
            ends.push(across(c, p, unit(tan), h.n_out(f, p)).map_or(End::Edge { e, f }, End::On));
            // Where the wall's foot leaves the face, the wall is no farther from the edge than from the face. (An edge
            // goes on beyond an opened face. Off: BZK_NO_SHELL_REACH.)
            let on = [ed.v0, ed.v1].iter().any(|&v| h.vf[v].iter().any(|&f| h.is_open(f)));
            reach.push((!on && !h.ribbed && b[0][0] <= b[1][0] && !crate::budget::env_on!("BZK_NO_SHELL_REACH")).then(|| grown(b, 2.0 * h.t)));
        }
        for (k, per) in [sh.surf.uperiod(), sh.surf.vperiod()].into_iter().enumerate() {
            if per.is_none() || cut[k].is_some() || !elementary {
                continue;
            }
            // The widest gap between the directions its edges take. Where there is none, the
            // seam's place is told by the parts (see `seams`).
            let mut at: Vec<f64> = Vec::new();
            for (e, _) in edges() {
                let ed = &g.edges[e];
                let Some(c) = ed.curve.as_ref().filter(|_| h.kinds[e] != Kind::Seam) else { continue };
                at.extend((0..=48).map(|i| face.surf.invert(c.at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / 48.0), None)[k].rem_euclid(TAU)));
            }
            cut[k] = Some((widest(at).map_or(0.0, |x| x.1 + 0.5 * x.0), false));
        }
        ends.extend(h.tips.iter().filter(|x| fs.contains(&x.1)).map(|x| End::On(Surface::Plane(x.2))));
        let sg = if dot(sh.grad(madd(p, n, -t), 1e-7 * h.scale), n) > 0.0 { 1.0 } else { -1.0 };
        out.push(Wall { of: Of::Face(f), reach, fs, sh, out: sg, bx, ends, cut });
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
                let t = 0.5 * (ed.t0 + ed.t1) + PI;
                [Some((surf.invert(c.at(t), None)[0], false)), None]
            }
        };
        let ends = [ed.t0, ed.t1].iter().take(if closed { 1 } else { 2 }).map(|&t| {
            let (p, d) = c.d1(t);
            End::On(Surface::Plane(Ax::new(p, unit(d), None)))
        }).collect();
        out.push(Wall { of: Of::Rib(e), reach: vec![], fs: vec![], sh: Sheet::plain(surf.clone()), out: *out_of, bx: grown(&bx, 1.01 * t + bend), ends, cut });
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
            let n = h.n_out(f, p);
            mid = sub(mid, n);
            if !h.is_open(f) {
                ends.push(across(c, p, unit(tan), n).map_or(End::Edge { e, f }, End::On));
            }
        }
        let (sh, cut) = match c {
            Curve::Line { p: o, d } => {
                let s = Surface::Cyl(Ax::new(*o, *d, Some(mid)), t);
                (Sheet::plain(s), [Some((PI, false)), None])
            }
            Curve::Circle { ax, r } => {
                let s = Surface::Torus(*ax, *r, t);
                let v = s.invert(madd(p, unit(mid), t), None)[1];
                (Sheet::plain(s), [Some((tm + PI, false)), Some((v + PI, false))])
            }
            // The pipe round another curve is none of the elementary surfaces.
            _ if closed => return Err("shell: a pipe round a closed edge that is no circle".into()),
            _ => {
                let (lo, hi) = (ed.t0.min(ed.t1), ed.t0.max(ed.t1));
                let (dl, dh) = if matches!(c, Curve::Nurbs(_)) { c.domain() } else { (f64::NEG_INFINITY, f64::INFINITY) };
                let on = |v: usize, t: f64| if h.vf[v].iter().any(|&f| h.is_open(f)) { 4.0 * h.t / len(c.d1(t).1).max(1e-300) } else { 0.0 };
                let (x, y) = (on(if ed.t0 < ed.t1 { ed.v0 } else { ed.v1 }, lo), on(if ed.t0 < ed.t1 { ed.v1 } else { ed.v0 }, hi));
                let (a, b) = ((lo - x.min(hi - lo)).max(dl), (hi + y.min(hi - lo)).min(dh));
                let sides = |s: f64| [0, 1].map(|k| mul(h.n_out(h.ef[e][k].0, c.at(s.clamp(lo, hi))), -1.0));
                (tube(c, a, b, t, &sides, h.stops(e), 1e-9 * h.scale)?, [None; 2])
            }
        };
        if !closed {
            for (v, tv) in [(ed.v0, ed.t0), (ed.v1, ed.t1)] {
                let (p, d) = c.d1(tv);
                ends.push(End::On(Surface::Plane(Ax::new(p, unit(d), None))));
                // (An edge that goes on straight needs no ball between.)
                corner[v] = corner[v] || !h.goes_on(e, v);
            }
        }
        out.push(Wall { of: Of::Pipe(e), reach: vec![], fs: vec![], sh, out: -1.0, bx, ends, cut });
    }
    for (e, ed) in g.edges.iter().enumerate().filter(|x| h.kinds[x.0] == Kind::Concave && x.1.v0 != x.1.v1) {
        for v in [ed.v0, ed.v1] {
            if h.goes_on(e, v) {
                corner[v] = false;
            }
        }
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
            ends.push(End::On(Surface::Plane(Ax::new(q, unit(d), None))));
        }
        for &f in &h.vf[v] {
            mid = sub(mid, h.n_out(f, p));
        }
        if !(len(mid) > 1e-6) {
            continue;
        }
        let x = unit(mid);
        let z = Ax::new(p, x, None).x;
        out.push(Wall { of: Of::Ball(v), reach: vec![], fs: vec![], sh: Sheet::plain(Surface::Sphere(Ax { o: p, z, x, y: cross(z, x) }, t)), out: -1.0, bx: grown(&[p, p], 1.01 * t), ends, cut: [Some((PI, false)), None] });
    }
    for &(v, _, ax, _) in h.tips.iter().filter(|x| !corner[x.0]) {
        let p = g.verts[v].p;
        let x = unit(sub(ax.o, p));
        let z = Ax::new(p, x, None).x;
        out.push(Wall { of: Of::Ball(v), reach: vec![], fs: vec![], sh: Sheet::plain(Surface::Sphere(Ax { o: p, z, x, y: cross(z, x) }, t)), out: -1.0, bx: grown(&[p, p], 1.01 * t), ends: vec![End::On(Surface::Plane(ax))], cut: [Some((PI, false)), None] });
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
        (p, h.n_out(f, p))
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

/// The curve along which the walls of the faces f behind their common edge e (or its pipe) join,
/// where that is no line or circle told by `beside`: midway between the edge moved with either.
fn joint(h: &Hollow, e: usize, f: [usize; 2]) -> R<(Curve, (f64, f64), [bool; 2])> {
    let (ed, c) = h.edge(e);
    let m = Moved::new(h.g, e, f, -h.t)?;
    // Past an end at an opened face as far as it may matter.
    let (dl, dh) = if matches!(c, Curve::Nurbs(_)) { c.domain() } else { (f64::NEG_INFINITY, f64::INFINITY) };
    let on = |v: usize, t: f64| if ed.v0 != ed.v1 && h.vf[v].iter().any(|&x| h.is_open(x)) { 4.0 * h.t / len(c.d1(t).1).max(1e-300) } else { 0.0 };
    let by = [on(ed.v0, ed.t0), on(ed.v1, ed.t1)].map(|x| x.min(ed.t1 - ed.t0));
    let (a, b) = ((ed.t0 - by[0]).max(dl), (ed.t1 + by[1]).min(dh));
    let (c, a, b) = m.curve(a, b, 0.1 * h.near)?;
    Ok((c, (a, b), by.map(|x| x == 0.0)))
}

/// What two boxes have in common.
fn both(a: &Bx, b: &Bx) -> (P3, P3) {
    ([0, 1, 2].map(|c| a[0][c].max(b[0][c])), [0, 1, 2].map(|c| a[1][c].min(b[1][c])))
}

/// The part of two walls' common box where they may meet far enough from all kept faces: the box
/// of those of its cells, halved some times, that neither wall keeps clear of nor any point of
/// which is far enough. None where there is no such cell.
fn of_use(h: &Hollow, a: &Wall, b: &Wall) -> Option<Bx> {
    let (lo, hi) = both(&a.bx, &b.bx);
    let mut cells = vec![[lo, hi]];
    for _ in 0..5 {
        let mut next: Vec<Bx> = Vec::new();
        for c in cells {
            // Along its longer sides.
            let l = [0, 1, 2].map(|k| c[1][k] - c[0][k]);
            let most = l[0].max(l[1]).max(l[2]);
            let mut parts = vec![c];
            for k in (0..3).filter(|&k| l[k] > 0.6 * most) {
                parts = parts.into_iter().flat_map(|c| {
                    let (mut x, mut y) = (c, c);
                    let m = 0.5 * (c[0][k] + c[1][k]);
                    x[1][k] = m;
                    y[0][k] = m;
                    [x, y]
                }).collect();
            }
            next.extend(parts.into_iter().filter(|c| {
                let (mid, half) = (mul(add(c[0], c[1]), 0.5), 0.5 * dist(c[0], c[1]) + 10.0 * h.near);
                a.sh.dist(mid).abs() <= half && b.sh.dist(mid).abs() <= half && (h.ribbed || !h.short(mid, -half))
            }));
        }
        cells = next;
        if cells.is_empty() || cells.len() > 400 {
            break;
        }
    }
    cells.into_iter().reduce(|a, b| [[0, 1, 2].map(|k| a[0][k].min(b[0][k])), [0, 1, 2].map(|k| a[1][k].max(b[1][k]))]).map(|b| {
        // (A curve must go on a little past its use to be cut there.)
        let d = 0.02 * dist(b[0], b[1]) + 10.0 * h.near;
        [[0, 1, 2].map(|k| (b[0][k] - d).max(lo[k])), [0, 1, 2].map(|k| (b[1][k] + d).min(hi[k]))]
    })
}

/// All curves that may hold edges of the hollow.
fn candidates(h: &Hollow, ws: &[Wall]) -> R<Vec<Cand>> {
    let g = h.g;
    let mut out: Vec<Cand> = Vec::new();
    let of = |o: Of| ws.iter().position(|w| w.of == o || matches!(o, Of::Face(f) if w.fs.contains(&f) && !matches!(w.of, Of::Open(_))));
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
        out.push(Cand { c, w, join, s, closed, stops: [false; 2], pcs: None });
    };
    let mut general: Vec<(usize, usize)> = Vec::new();
    for i in 0..ws.len() {
        for j in i + 1..ws.len() {
            let (a, b) = (&ws[i], &ws[j]);
            // A rib and the faces it stands between meet along known lines.
            let own = |x: &Wall, y: &Wall| matches!((x.of, y.of), (Of::Rib(e), Of::Face(_) | Of::Open(_)) if h.ef[e].iter().any(|u| y.fs.contains(&u.0)));
            if apart(&a.bx, &b.bx, 0.0) || matches!((a.of, b.of), (Of::Open(_), Of::Open(_))) || own(a, b) || own(b, a) {
                continue;
            }
            // A surface farther from the middle of their common box than its corners has no point
            // in it.
            let (lo, hi) = both(&a.bx, &b.bx);
            let (mid, half) = (mul(add(lo, hi), 0.5), 0.5 * dist(lo, hi) + h.near);
            if [a, b].iter().any(|w| w.sh.dist(mid).abs() > half) {
                continue;
            }
            let all = if a.sh.elementary() && b.sh.elementary() { meet(&a.sh.surf, &b.sh.surf, h.near) } else { Meets::Open };
            if asked(ws, [i, j]) {
                eprintln!("meet {} {}: {}, in {lo:?} {hi:?}", crate::gshell::name(&a.sh.surf), crate::gshell::name(&b.sh.surf), match &all { Meets::Curves(c) => format!("{c:?}"), _ => "no closed form".into() });
            }
            match all {
                Meets::Curves(cs) => cs.into_iter().for_each(|c| add_to(c, [i, j], Join::Cross)),
                Meets::Open => general.push((i, j)),
            }
        }
    }
    let mut joints: Vec<(usize, [usize; 2], [usize; 2])> = Vec::new();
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
                    Curve::Line { p, d: mul(h.n_out(k, p), -1.0) }
                };
                if ed.v0 == ed.v1 {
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
                if let (Some(a), Some(b)) = (of(Of::Face(fs[0])), of(Of::Face(fs[1]))) {
                    if a != b {
                        match beside(h, e, fs[0]).filter(|_| ws[a].sh.elementary() && ws[b].sh.elementary()) {
                            Some(c) => add_to(c, [a, b], Join::Side { e, f: fs[0] }),
                            None => joints.push((e, [fs[0], fs[1]], [a, b])),
                        }
                    }
                }
            }
            Kind::Concave => {
                let Some(b) = of(Of::Pipe(e)) else { continue };
                for &f in fs.iter().filter(|&&f| !h.is_open(f)) {
                    let Some(a) = of(Of::Face(f)) else { continue };
                    match beside(h, e, f).filter(|_| ws[a].sh.elementary() && ws[b].sh.elementary()) {
                        Some(c) => add_to(c, [a, b], Join::Side { e, f }),
                        None => joints.push((e, [f, f], [a, b])),
                    }
                }
                let (ed, c) = h.edge(e);
                let ring = |t: f64| {
                    let (p, d) = c.d1(t);
                    Curve::Circle { ax: Ax::new(p, unit(d), None), r: h.t }
                };
                if ed.v0 == ed.v1 {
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
            Kind::Convex | Kind::Seam => {}
        }
    }
    for &(v, f, ax, r) in &h.tips {
        if let (Some(a), Some(b)) = (of(Of::Face(f)), of(Of::Ball(v))) {
            add_to(Curve::Circle { ax, r }, [a, b], Join::Tip { f, v });
        }
    }
    for (e, f, w) in joints {
        let (c, s, stops) = match joint(h, e, f) {
            // Where a wall bends tighter than it is thick the moved one runs backwards, and what lies there
            // is nearer to it than t: no edge of the hollow. (Its boundary does not close if one is missing.)
            Err(x) if x.contains("turns when moved") && !crate::budget::env_on!("BZK_NO_SHELL_TURNED_JOINT") => continue,
            x => x?,
        };
        let round = matches!(c, Curve::Circle { .. }) && g.edges[e].v0 == g.edges[e].v1;
        out.push(Cand { c, w, join: Join::Side { e, f: f[0] }, s, closed: round, stops: if round { [false; 2] } else { stops }, pcs: None });
    }
    for (i, j) in general {
        // (The first is the one that a grid is laid over.)
        let (i, j) = if ws[i].sh.elementary() || !ws[j].sh.elementary() { (i, j) } else { (j, i) };
        let (a, b) = (&ws[i], &ws[j]);
        let (lo, hi) = both(&a.bx, &b.bx);
        if let Some(lines) = upright(h, a, b, &[lo, hi]) {
            // Beside a smooth joint of the two they touch only.
            let joints: Vec<P3> = out.iter().filter(|x| x.join != Join::Cross && (x.w == [i, j] || x.w == [j, i])).map(|x| x.c.at(0.5 * (x.s.0 + x.s.1))).collect();
            let wide = (8.0 * h.near * h.t).sqrt();
            for (c, s) in lines {
                let Curve::Line { p, d } = &c else { continue };
                if joints.iter().all(|q| len(cross(sub(*q, *p), *d)) > wide) {
                    out.push(Cand { c, w: [i, j], join: Join::Cross, s, closed: false, stops: [false; 2], pcs: None });
                }
            }
            continue;
        }
        // Walls that go over smoothly into each other meet along that joint.
        if out.iter().any(|x| x.join != Join::Cross && (x.w == [i, j] || x.w == [j, i])) {
            continue;
        }
        if let Some(c) = level(h, a, b) {
            let Curve::Nurbs(n) = &c else { continue };
            let (lo, hi) = n.kn.domain();
            out.push(Cand { c, w: [i, j], join: Join::Cross, s: (lo, hi), closed: false, stops: [false; 2], pcs: None });
            continue;
        }
        let Some(bx) = of_use(h, a, b) else { continue };
        crate::budget::check("shell")?;
        let Some(ts) = trace(&a.sh, &b.sh, &bx, h.near, h.scale, &|p, d| !h.ribbed && h.short(p, -d - 10.0 * h.near)) else {
            if debug() {
                eprintln!("no clear section: {:?} {:?}", a.of, b.of);
            }
            continue;
        };
        if asked(ws, [i, j]) {
            eprintln!("traced: {:?}", ts.iter().map(|t| (t.c.at(0.0), t.c.at(t.end), t.closed, t.touch, t.dev)).collect::<Vec<_>>());
        }
        out.extend(ts.into_iter().map(|t| Cand { c: t.c, w: [i, j], join: Join::Cross, s: (0.0, t.end), closed: false, stops: if t.closed { [true; 2] } else { t.touch }, pcs: Some((t.pcs, t.dev)) }));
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
        // (Most are too near to a kept face, and that is told soonest.)
        let gap = self.gap_within(p, -slack, self.t);
        if gap < -slack {
            return None;
        }
        let there = |w: &Wall| self.owns(w, p) && self.inside(self.foot(w, p), p);
        let ok = match x.join {
            Join::Cross => there(&ws[x.w[0]]) && there(&ws[x.w[1]]),
            Join::Side { e, f } => self.on_edge(e, p).1 && there(&ws[x.w[0]]) && (matches!(ws[x.w[1]].of, Of::Pipe(_)) || there(&ws[x.w[1]])) && (self.foot_in(f, p) || self.beyond(f, p) || self.at_rim(f, p)),
            Join::End { .. } => self.inside(self.foot(&ws[x.w[0]], p), p),
            Join::Tip { f, .. } => self.foot_in(f, p) && self.inside(self.foot(&ws[x.w[0]], p), p),
            Join::Under { e, f } => self.on_rib(e, p).is_some_and(|x| self.inside(x.0, p)) && self.foot_in(f, p),
            Join::Top { .. } => self.owns(&ws[x.w[0]], p),
            Join::Next { .. } => there(&ws[x.w[0]]) && there(&ws[x.w[1]]),
            Join::Seam { .. } => there(&ws[x.w[0]]),
        };
        // (The line of a cone's wall goes on past its apex, off the wall.)
        if !ok || x.w.iter().any(|&w| ws[w].sh.dist(p).abs() > 10.0 * self.near) {
            return None;
        }
        Some(gap)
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
                let q = madd(q, unit(w.sh.grad(q, 1e-7 * self.scale)), -w.sh.dist(q));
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
            mul(unit(w.sh.grad(p, 1e-7 * self.scale)), w.out)
        };
        let side = |k: usize, d: P3| if k == 0 { d } else { mul(d, -1.0) };
        Some(match x.join {
            Join::Cross => {
                let (a, b) = (n(k), n(1 - k));
                sub(mul(a, dot(a, b)), b)
            }
            Join::Side { e, f } => {
                let (ed, c) = self.edge(e);
                let t = foot(c, ed.t0.min(ed.t1), ed.t0.max(ed.t1), p);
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
                mul(self.n_out(f, p), -1.0)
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

/// How far a candidate's curve goes in one unit of its parameter.
fn pace(x: &Cand) -> f64 {
    match &x.c {
        Curve::Line { .. } => 1.0,
        Curve::Circle { r, .. } => *r,
        Curve::Ellipse { b, .. } => *b,
        // (A traced one is run through at speed one.)
        Curve::Nurbs(_) if x.pcs.is_some() => 1.0,
        Curve::Nurbs(_) => {
            let at = |k: usize| x.c.at(x.s.0 + (x.s.1 - x.s.0) * k as f64 / 32.0);
            (0..32).map(|k| dist(at(k), at(k + 1))).sum::<f64>() / (x.s.1 - x.s.0)
        }
    }
}

/// The kept parts of all candidates, and the places where they end.
fn parts(h: &Hollow, ws: &mut [Wall], cs: &mut Vec<Cand>) -> R<(Vec<Part>, Vec<P3>)> {
    let slack = 4.0 * h.near;
    let merge = 4.0 * h.near;
    let mut places: Vec<P3> = Vec::new();
    let mut out: Vec<Part> = Vec::new();
    // Where each curve is cut, and whether it goes clean through what cuts it (else by which wall).
    let mut all: Vec<(usize, Vec<(f64, Option<usize>)>)> = Vec::new();
    let mut clean: Vec<P3> = Vec::new();
    for (ci, x) in cs.iter().enumerate() {
        crate::budget::check("shell")?;
        let speed = pace(x);
        if asked(ws, x.w) {
            eprintln!("curve {:?} closed {} stops {:?}: {:?}", x.join, x.closed, x.stops, [0.0, 0.25, 0.5, 0.75, 1.0].map(|k| x.c.at(x.s.0 + (x.s.1 - x.s.0) * k)));
        }
        // Nowhere far enough from the kept faces: the gap changes by no more than the way gone.
        let l = (x.s.1 - x.s.0) * if let Curve::Ellipse { a, .. } = &x.c { *a } else { speed };
        let m = (l / (0.5 * h.t)).ceil().clamp(16.0, 256.0);
        // (Past a rib it leaps.)
        let useless = |k: usize| h.short(x.c.at(x.s.0 + (x.s.1 - x.s.0) * (k as f64 + 0.5) / m), -0.5 * l / m - slack);
        let first = if h.ribbed { Some(0) } else { (0..m as usize).find(|&k| !useless(k)) };
        let Some(first) = first else {
            if asked(ws, x.w) {
                eprintln!("nowhere clear: {:?} {:?}", x.join, x.c);
            }
            continue;
        };
        // What comes before and after the stretches of use matters to nothing.
        let mut to = x.s;
        if !h.ribbed && !x.closed {
            let last = (first..m as usize).rev().find(|&k| !useless(k)).unwrap();
            let at = |k: usize| x.s.0 + (x.s.1 - x.s.0) * k as f64 / m;
            to = (if first > 1 { at(first - 1) } else { x.s.0 }, if last + 2 < m as usize { at(last + 2) } else { x.s.1 });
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
        let zero = |f: &dyn Fn(P3) -> f64| zeros(&|t| f(x.c.at(t)), to.0, to.1, n, h.near, fast);
        let on = |s: &Surface, at: &mut Vec<f64>| at.extend(zero(&|p| sdist(s, p).unwrap()));
        // The curve's box, against those of the walls that may cut it.
        let mut bx: Bx = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for k in 0..=32 {
            let p = x.c.at(to.0 + (to.1 - to.0) * k as f64 / 32.0);
            for i in 0..3 {
                bx[0][i] = bx[0][i].min(p[i]);
                bx[1][i] = bx[1][i].max(p[i]);
            }
        }
        let pad = if x.closed { 0.01 * dist(bx[0], bx[1]) } else { 0.0 } + h.near;
        // The same piece by piece.
        let bits: Vec<Bx> = (0..8).map(|i| {
            let mut b: Bx = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
            for k in 4 * i..=4 * i + 4 {
                let p = x.c.at(to.0 + (to.1 - to.0) * k as f64 / 32.0);
                for i in 0..3 {
                    b[0][i] = b[0][i].min(p[i]);
                    b[1][i] = b[1][i].max(p[i]);
                }
            }
            b
        }).collect();
        let bend = if matches!(x.c, Curve::Line { .. }) { 0.0 } else { 0.01 * dist(bx[0], bx[1]) } + h.near;
        for (k, w) in ws.iter().enumerate() {
            if x.w.contains(&k) || apart(&w.bx, &bx, pad) {
                continue;
            }
            // Only the pieces beside the wall's box, and those between, are looked at.
            let near = |i: &usize| crate::budget::env_on!("BZK_NO_SHELL_REACH") || !apart(&w.bx, &bits[*i], bend);
            let Some(i) = (0..8).find(near) else { continue };
            let j = (i..8).rev().find(near).unwrap();
            if x.closed || i == 0 && j == 7 {
                grazed.extend(zero(&|p| w.sh.dist(p)).into_iter().map(|t| (k, t)));
            } else {
                let at = |i: usize| to.0 + (to.1 - to.0) * i as f64 / 8.0;
                let most = zeros(&|t| w.sh.dist(x.c.at(t)), at(i), if j == 7 { to.1 } else { at(j + 1) }, n / 8 * (j + 1 - i), h.near, fast);
                grazed.extend(most.into_iter().map(|t| (k, t)));
            }
            if asked(ws, x.w) {
                grazed.iter().filter(|g| g.0 == k).for_each(|g| eprintln!("{:?} cuts at {} off {:e}", w.of, g.1, w.sh.dist(x.c.at(g.1))));
            }
        }
        for &k in &x.w {
            for (i, s) in ws[k].ends.iter().enumerate() {
                if ws[k].reach.get(i).is_some_and(|b| b.is_some_and(|b| bits.iter().all(|x| apart(&b, x, bend)))) {
                    continue;
                }
                if asked(ws, x.w) {
                    let r = match s { End::On(s) => zero(&|p| sdist(s, p).unwrap()), _ => vec![] };
                    eprintln!("end of {:?} {} at {r:?}", ws[k].of, match s { End::On(s) => format!("{s:?}"), End::Edge { e, f } => format!("e{e} f{f}") });
                }
                match s {
                    End::On(s) => on(s, &mut at),
                    End::Edge { e, f } => {
                        // Seen along the edge, in the face across it.
                        let (ed, c) = h.edge(*e);
                        let (lo, hi) = (ed.t0.min(ed.t1), ed.t0.max(ed.t1));
                        let begin = h.feet[*e].get_or_init(|| feet(c, lo, hi));
                        let stop = h.stops(*e);
                        let beyond = |p: P3| {
                            let t = foot_of(begin, c, lo, hi, stop, p);
                            dot(sub(p, c.at(t)), h.into(*f, *e, t))
                        };
                        // An edge that goes on smoothly from the curve's own is left at a slant: the
                        // curve's end is known better than that cut.
                        let end = |r: f64| {
                            let d = 1e-3 * h.t / speed;
                            let (p, q) = (x.c.at((r - d).max(x.s.0)), x.c.at((r + d).min(x.s.1)));
                            if x.closed || (beyond(q) - beyond(p)).abs() > 0.1 * dist(p, q) {
                                return r;
                            }
                            [x.s.0, x.s.1].into_iter().zip(x.stops).filter(|&(s, stop)| {
                                stop && (s - r).abs() * speed < 0.05 * h.t && (0..=4).all(|i| beyond(x.c.at(r + (s - r) * i as f64 / 4.0)).abs() <= 2.0 * h.near)
                            }).map(|x| x.0).next().unwrap_or(r)
                        };
                        at.extend(zero(&beyond).into_iter().map(end));
                    }
                }
            }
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
                (0..=4).all(|i| ws[k].sh.dist(x.c.at(j + (r - j) * i as f64 / 4.0)).abs() <= 10.0 * h.near)
            })
        }).map(|(k, r)| {
            let d = 1e-3 * h.t / speed;
            let (p, q) = (x.c.at(r - d), x.c.at(r + d));
            let through = (ws[k].sh.dist(q) - ws[k].sh.dist(p)).abs() > 0.1 * dist(p, q);
            (r, (!through).then_some(k))
        }));
        clean.extend(at.iter().filter(|x| x.1.is_none()).map(|&(t, _)| x.c.at(t)));
        all.push((ci, at));
    }
    let place = |places: &mut Vec<P3>, p: P3| {
        places.iter().position(|&q| dist(p, q) <= merge).unwrap_or_else(|| {
            places.push(p);
            places.len() - 1
        })
    };
    let mut maybe: Vec<(usize, f64, f64)> = Vec::new();
    // The points known well, by cubes.
    let cube = |p: P3| p.map(|x| (x / (0.05 * h.t)).floor() as i64);
    let mut known: std::collections::HashMap<[i64; 3], Vec<usize>> = Default::default();
    clean.iter().enumerate().for_each(|(i, &p)| known.entry(cube(p)).or_default().push(i));
    for (ci, mut at) in all {
        crate::budget::check("shell")?;
        let x = &cs[ci];
        let speed = pace(x);
        // A slanting cut is not known well. One through the same point known better takes its place.
        for (r, k) in at.iter_mut() {
            let Some(k) = *k else { continue };
            let p = x.c.at(*r);
            let c = cube(p);
            let mut close: Vec<usize> = (0..27).filter_map(|i| known.get(&[c[0] + i % 3 - 1, c[1] + i / 3 % 3 - 1, c[2] + i / 9 - 1])).flatten().copied().collect();
            close.sort_unstable();
            let better = close.iter().map(|&i| &clean[i]).filter(|q| dist(p, **q) < 0.05 * h.t).filter_map(|&q| {
                let t = x.c.project(q, Some(*r));
                let along = (0..=4).all(|i| ws[k].sh.dist(x.c.at(*r + (t - *r) * i as f64 / 4.0)).abs() <= 2.0 * h.near);
                (along && dist(x.c.at(t), q) <= h.near).then_some((dist(p, q), t))
            });
            if let Some((_, t)) = better.min_by(|a, b| a.0.total_cmp(&b.0)) {
                *r = t;
            }
        }
        if asked(ws, x.w) {
            for (t, k) in &at {
                eprintln!("cut of {:?} at {t} {:.6?} by {:?}", x.join, x.c.at(*t), k.map(|k| ws[k].of));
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
            let runs = !x.closed && (a == x.s.0 && !x.stops[0] || b == x.s.1 && !x.stops[1]);
            let q = [0.5, 0.29, 0.77].map(|k| h.kept(ws, x, x.c.at(a + (b - a) * k), slack));
            let [Some(g0), Some(g1), Some(g2)] = q else {
                if !runs && [0.5, 0.29, 0.77].iter().all(|k| h.kept(ws, x, x.c.at(a + (b - a) * k), 8.0 * slack).is_some()) {
                    maybe.push((ci, a, b));
                }
                if (q != [None; 3] || x.w.iter().any(|&w| matches!(ws[w].of, Of::Rib(_)))) && debug() || asked(ws, x.w) {
                    eprintln!("part of {:?} {:?} {:?} kept {q:?}: {:?} .. {:?}", ws[x.w[0]].of, ws[x.w[1]].of, x.join, x.c.at(a), x.c.at(b));
                    for k in [0.5, 0.29, 0.77] {
                        let p = x.c.at(a + (b - a) * k);
                        let there = x.w.map(|w| (h.owns(&ws[w], p), h.inside(h.foot(&ws[w], p), p)));
                        eprintln!("    {p:?} gap {} ({:e}) by f{} there {there:?} off {:?}", h.gap_from(p, -slack), h.gap(p), h.last.get(), x.w.map(|w| ws[w].sh.dist(p)));
                    }
                }
                continue;
            };
            if matches!(x.join, Join::Cross | Join::Side { .. }) && !h.sides_there(ws, x, x.c.at(0.5 * (a + b)), (b - a) * speed, slack) {
                if debug() {
                    eprintln!("a third wall along {:?} {:?} {:?}: {:?} .. {:?}", ws[x.w[0]].of, ws[x.w[1]].of, x.join, x.c.at(a), x.c.at(b));
                }
                if !runs {
                    maybe.push((ci, a, b));
                }
                continue;
            }
            if runs {
                if debug() {
                    eprintln!("runs away: {:?} {:?} {:?}: {:?} .. {:?}", ws[x.w[0]].of, ws[x.w[1]].of, x.join, x.c.at(a), x.c.at(b));
                }
                return Err("shell: a wall runs away".into());
            }
            let v = [place(&mut places, x.c.at(a)), place(&mut places, x.c.at(b))];
            out.push(Part { c: ci, s: (a, b), v: Some(v), gap: g0.min(g1).min(g2) });
        }
    }
    for (c, a, b) in maybe {
        let v = [place(&mut places, cs[c].c.at(a)), place(&mut places, cs[c].c.at(b))];
        out.push(Part { c, s: (a, b), v: Some(v), gap: f64::NAN });
    }
    settle(h, ws, cs, &mut out);
    // Where a curve leaves a wall it touched, a short part beside the touch still counts as clear.
    // It leads nowhere.
    while let Some(k) = (0..out.len()).find(|&k| {
        let p = &out[k];
        p.gap < -1e-3 * h.near && p.v.is_some_and(|v| v.iter().any(|&v| out.iter().filter_map(|x| x.v).flatten().filter(|&x| x == v).count() == 1))
    }) {
        out.remove(k);
    }
    join_up(cs, &mut out);
    seams(h, ws, cs, &mut out, &mut places);
    join_up(cs, &mut out);
    // Places a little apart are neither one nor two.
    let held = |i: usize| out.iter().any(|x| x.v.is_some_and(|v| v.contains(&i)));
    for (i, p) in places.iter().enumerate().filter(|x| held(x.0)) {
        if let Some(q) = (0..i).filter(|&k| held(k)).map(|k| places[k]).find(|q| dist(*p, *q) < 2.0 * merge) {
            if debug() {
                eprintln!("nearly meet: {p:?} {q:?}, {:e} apart, near {:e}", dist(*p, q), h.near);
                for x in out.iter().filter(|x| x.v.is_some_and(|v| v.contains(&i) || v.iter().any(|&k| dist(places[k], q) < 2.0 * merge))) {
                    let c = &cs[x.c];
                    eprintln!("  {:?} {:?} {:?} {:?} .. {:?} curve {} {:?} places {:?} gap {:e}", ws[c.w[0]].of, ws[c.w[1]].of, c.join, c.c.at(x.s.0), c.c.at(x.s.1), x.c, x.s, x.v, x.gap);
                }
            }
            return Err("shell: corners of the walls nearly meet".into());
        }
    }
    Ok((out, places))
}

/// Where a third wall runs along a curve closer than corners are told apart, the look beside it
/// does not say whether the part is there or the ones along the third wall are. But every wall's
/// boundary closes: at each corner an even number of its parts end. Parts in doubt (those not
/// taken have no gap) are taken or left as that asks, with as few changes as will do.
fn settle(h: &Hollow, ws: &[Wall], cs: &[Cand], out: &mut Vec<Part>) {
    let taken = |p: &Part| !p.gap.is_nan();
    // One equation for each corner of each wall.
    let mut row: std::collections::HashMap<(usize, usize), usize> = Default::default();
    let mut odd: Vec<bool> = Vec::new();
    let mut ends: Vec<Vec<usize>> = Vec::new();
    for p in out.iter() {
        let mut rows = Vec::new();
        for (w, v) in cs[p.c].w.iter().flat_map(|&w| p.v.iter().flatten().map(move |&v| (w, v))) {
            let r = *row.entry((w, v)).or_insert_with(|| { odd.push(false); odd.len() - 1 });
            odd[r] ^= taken(p);
            rows.push(r);
        }
        ends.push(rows);
    }
    let done = |out: &mut Vec<Part>| out.retain(taken);
    if std::env::var_os("BZK_NO_SHELL_SETTLE").is_some() || !odd.iter().any(|&x| x) {
        return done(out);
    }
    let doubt: Vec<usize> = (0..out.len()).filter(|&k| {
        let p = &out[k];
        p.v.is_some_and(|v| v[0] != v[1]) && (!taken(p) || p.gap < -1e-3 * h.near || (p.s.1 - p.s.0) * pace(&cs[p.c]) < 0.03 * h.t)
    }).collect();
    // By elimination: the columns are the parts in doubt, the last one what is odd now.
    let n = doubt.len();
    let mut m: Vec<Vec<bool>> = odd.iter().map(|&x| { let mut r = vec![false; n + 1]; r[n] = x; r }).collect();
    for (j, &k) in doubt.iter().enumerate() {
        ends[k].iter().for_each(|&r| m[r][j] ^= true);
    }
    let mut lead: Vec<usize> = Vec::new();
    for j in 0..n {
        let r = lead.len();
        let Some(i) = (r..m.len()).find(|&i| m[i][j]) else { continue };
        m.swap(r, i);
        let top = m[r].clone();
        for (i, x) in m.iter_mut().enumerate() {
            if i != r && x[j] {
                x.iter_mut().zip(&top).for_each(|(a, b)| *a ^= b);
            }
        }
        lead.push(j);
    }
    let free: Vec<usize> = (0..n).filter(|j| !lead.contains(j)).collect();
    let solved = m[lead.len()..].iter().all(|r| !r[n]);
    if debug() {
        eprintln!("{} corners odd, {n} parts in doubt, {} free, solved {solved}", odd.iter().filter(|x| **x).count(), free.len());
        for &k in &doubt {
            let (p, x) = (&out[k], &cs[out[k].c]);
            eprintln!("  doubt {k} taken {} {:?} {:?} {:?} corners {:?} {:.6?} .. {:.6?}", taken(p), ws[x.w[0]].of, ws[x.w[1]].of, x.join, p.v.unwrap(), x.c.at(p.s.0), x.c.at(p.s.1));
        }
    }
    if !solved || free.len() > 12 {
        return done(out);
    }
    let mut best: Option<(usize, Vec<bool>)> = None;
    let mut even = false;
    for bits in 0..1usize << free.len() {
        let mut flip = vec![false; n];
        free.iter().enumerate().for_each(|(i, &j)| flip[j] = bits >> i & 1 == 1);
        for (r, &j) in lead.iter().enumerate() {
            flip[j] = free.iter().fold(m[r][n], |x, &f| x ^ (m[r][f] && flip[f]));
        }
        let k = flip.iter().filter(|x| **x).count();
        even = best.as_ref().is_some_and(|b| b.0 == k) || even && best.as_ref().is_some_and(|b| b.0 <= k);
        if best.as_ref().is_none_or(|b| k < b.0) {
            best = Some((k, flip));
        }
    }
    let Some((_, flip)) = best.filter(|_| !even) else { return done(out) };
    for (&k, &flip) in doubt.iter().zip(&flip) {
        // What is taken now is in doubt no longer.
        out[k].gap = if taken(&out[k]) != flip { 0.0 } else { f64::NAN };
    }
    done(out)
}

/// A cut where no other curve's part ends is none.
fn join_up(cs: &[Cand], out: &mut Vec<Part>) {
    let used = |out: &[Part], v: usize, c: usize| out.iter().any(|p| p.c != c && p.v.is_some_and(|x| x.contains(&v)));
    let mut i = 0;
    while i < out.len() {
        // (A traced curve does not go on past its start.)
        let on = |i: usize, j: usize| cs[out[i].c].closed || out[j].s.0 == out[i].s.1;
        let j = (0..out.len()).find(|&j| j != i && out[j].c == out[i].c && on(i, j) && matches!((out[i].v, out[j].v), (Some(a), Some(b)) if a[1] == b[0]) && !used(out, out[i].v.unwrap()[1], out[i].c));
        match (j, out[i].v) {
            (Some(j), Some(a)) => {
                let b = out[j].v.unwrap();
                // (Round a closed curve it may start a turn on; else its end as it is: a third part is told by it.)
                out[i].s.1 = if out[j].s.0 == out[i].s.1 { out[j].s.1 } else { out[i].s.1 + (out[j].s.1 - out[j].s.0) };
                out[i].v = Some([a[0], b[1]]);
                out.remove(j);
                i -= (j < i) as usize;
            }
            (None, Some(a)) if a[0] == a[1] && !used(out, a[0], out[i].c) => {
                out[i].v = None;
                i += 1;
            }
            _ => i += 1,
        }
    }
}

/// Where both walls run along one direction, as the sides of extrusions along it do, they meet along lines that do:
/// through the places where b's moved profile meets a. With each the stretch of it within the box.
fn upright(h: &Hollow, a: &Wall, b: &Wall, bx: &Bx) -> Option<Vec<(Curve, (f64, f64))>> {
    let (Surface::Nurbs(n), Of::Face(f)) = (&b.sh.surf, b.of) else { return None };
    let Surface::Extrusion(_, d) = &h.g.faces[f].surf else { return None };
    let d = unit(*d);
    let along = match &a.sh.surf {
        Surface::Plane(ax) => dot(ax.z, d).abs() < 1e-10,
        Surface::Cyl(ax, _) => len(cross(ax.z, d)) < 1e-10,
        _ => matches!(a.of, Of::Face(k) if matches!(&h.g.faces[k].surf, Surface::Extrusion(_, e) if len(cross(unit(*e), d)) < 1e-10)),
    };
    if !along || crate::budget::env_on!("BZK_NO_SHELL_UPRIGHT") {
        return None;
    }
    let (_, [v0, v1]) = b.sh.surf.domain();
    let c = crate::stepin::nurbs_line(n, 1, 0.5 * (v0 + v1))?;
    let (lo, hi) = c.domain();
    // (Both walls are as far from the same feet at every height.)
    let speed = (0..=32).map(|k| len(c.d1(lo + (hi - lo) * k as f64 / 32.0).1)).fold(0.0, f64::max);
    let at = zeros(&|t| a.sh.dist(c.at(t)), lo, hi, 480, 1e-3 * h.near, 1.5 * speed);
    let (mid, half) = (mul(add(bx[0], bx[1]), 0.5), 0.5 * dist(bx[0], bx[1]));
    Some(at.into_iter().map(|t| {
        let p = c.at(t);
        let o = madd(p, d, dot(sub(mid, p), d));
        (Curve::Line { p: o, d }, (-half, half))
    }).collect())
}

/// Where the flat wall a stands square to the way the side b of an extrusion runs, they meet along b's moved
/// profile: nothing to be traced.
fn level(h: &Hollow, a: &Wall, b: &Wall) -> Option<Curve> {
    let (Surface::Plane(ax), Surface::Nurbs(n), Of::Face(f)) = (&a.sh.surf, &b.sh.surf, b.of) else { return None };
    let Surface::Extrusion(c, d) = &h.g.faces[f].surf else { return None };
    if crate::budget::env_on!("BZK_NO_SHELL_LEVEL_CUT") || len(cross(ax.z, unit(*d))) > 1e-10 {
        return None;
    }
    let (lo, hi) = c.domain();
    let high = |t: f64| dot(sub(ax.o, c.at(t)), ax.z) / dot(*d, ax.z);
    let v = high(0.5 * (lo + hi));
    if !(0..=8).all(|k| (high(lo + (hi - lo) * k as f64 / 8.0) - v).abs() * len(*d) < 0.1 * h.near) {
        return None;
    }
    let c = crate::stepin::nurbs_line(n, 1, v)?;
    let (x, y) = c.domain();
    (0..=8).all(|k| sdist(&a.sh.surf, c.at(x + (y - x) * k as f64 / 8.0)).is_some_and(|d| d.abs() < h.near)).then_some(c)
}

/// The curve along which a round wall's parameter k has the value x.
pub(crate) fn iso(s: &Surface, k: usize, x: f64) -> Option<Curve> {
    let e = |a: &Ax| add(mul(a.x, x.cos()), mul(a.y, x.sin()));
    Some(match (s, k) {
        (Surface::Cyl(..) | Surface::Cone(..), 0) => {
            let p = s.at(x, 0.0);
            Curve::Line { p, d: unit(sub(s.at(x, 1.0), p)) }
        }
        (Surface::Sphere(a, r), 0) => Curve::Circle { ax: Ax::new(a.o, cross(e(a), a.z), Some(e(a))), r: *r },
        (Surface::Torus(a, rr, r), 0) => Curve::Circle { ax: Ax::new(madd(a.o, e(a), *rr), unit(cross(e(a), a.z)), Some(e(a))), r: *r },
        (Surface::Torus(a, rr, r), 1) => Curve::Circle { ax: Ax { o: madd(a.o, a.z, r * x.sin()), ..*a }, r: rr + r * x.cos() },
        _ => return None,
    })
}

/// Where a wall's boundary goes all the way round it, its parameters need a place to start over:
/// a seam, put as far as can be from the corners and turning points of the boundary. The parts it
/// crosses are cut there, and the stretches of it within the wall become parts themselves.
fn seams(h: &Hollow, ws: &mut [Wall], cs: &mut Vec<Cand>, out: &mut Vec<Part>, places: &mut Vec<P3>) {
    for (k, w) in ws.iter_mut().enumerate() {
        if matches!(w.sh.surf, Surface::Sphere(..) | Surface::Plane(_)) {
            continue;
        }
        for d in 0..2 {
            if w.cut[d].is_none() {
                continue;
            }
            let on: Vec<usize> = (0..out.len()).filter(|&i| cs[out[i].c].w.contains(&k)).collect();
            let turn = |c: &Curve, t: f64| w.sh.invert(c.at(t), None)[d].rem_euclid(TAU);
            // All directions, and those of corners and of where the way round turns back.
            let (mut at, mut mark) = (Vec::new(), Vec::new());
            for p in on.iter().map(|&i| &out[i]) {
                let c = &cs[p.c].c;
                let us: Vec<f64> = (0..=96).map(|i| turn(c, p.s.0 + (p.s.1 - p.s.0) * i as f64 / 96.0)).collect();
                let step = |i: usize| (us[i + 1] - us[i] + PI).rem_euclid(TAU) - PI;
                if p.v.is_some() {
                    mark.extend([us[0], us[96]]);
                }
                mark.extend((1..96).filter(|&i| step(i - 1) * step(i) < 0.0 && step(i - 1).abs() + step(i).abs() > 1e-9).map(|i| us[i]));
                at.extend(us);
            }
            if at.is_empty() {
                continue;
            }
            if let Some((gap, from)) = widest(at).filter(|x| x.0 > 0.2) {
                w.cut[d] = Some((from + 0.5 * gap, false));
                continue;
            }
            let x = match w.of {
                // (Its other side is the edge's own curve, whole.)
                Of::Rib(e) => turn(h.edge(e).1, h.g.edges[e].t0),
                _ => widest(mark).map_or(1.0, |x| x.1 + 0.5 * x.0),
            };
            let Some(c) = iso(&w.sh.surf, d, x) else { continue };
            w.cut[d] = Some((x, true));
            let mut hits: Vec<(f64, usize)> = Vec::new();
            for i in on {
                let (ci, s) = (out[i].c, out[i].s);
                let off = |t: f64| (turn(&cs[ci].c, t) - x + PI).rem_euclid(TAU) - PI;
                // (Its turns are no zeros, though the value changes sign there too.)
                let mut ts: Vec<f64> = Vec::new();
                let at = |i: usize| s.0 + (s.1 - s.0) * i as f64 / 96.0;
                for i in 0..96 {
                    let (mut a, mut b) = (at(i), at(i + 1));
                    let (fa, fb) = (off(a), off(b));
                    if fa * fb >= 0.0 && fb != 0.0 || fa.abs() > 2.0 || fb.abs() > 2.0 {
                        continue;
                    }
                    for _ in 0..80 {
                        let m = 0.5 * (a + b);
                        if (off(m) > 0.0) == (fa > 0.0) { a = m } else { b = m }
                    }
                    ts.push(0.5 * (a + b));
                }
                if ts.is_empty() {
                    continue;
                }
                let first = places.len();
                places.extend(ts.iter().map(|&t| cs[ci].c.at(t)));
                hits.extend(ts.iter().enumerate().map(|(j, &t)| (c.project(cs[ci].c.at(t), None), first + j)));
                let (v, gap) = (out[i].v, out[i].gap);
                let mut stops: Vec<(f64, usize)> = ts.iter().enumerate().map(|(j, &t)| (t, first + j)).collect();
                match v {
                    Some(v) => {
                        stops.insert(0, (s.0, v[0]));
                        stops.push((s.1, v[1]));
                    }
                    // Round it: from the first cut to it again.
                    None if cs[ci].closed => stops.push((ts[0] + TAU, first)),
                    None => {
                        places.push(cs[ci].c.at(s.0));
                        stops.insert(0, (s.0, places.len() - 1));
                        stops.push((s.1, places.len() - 1));
                    }
                }
                for (j, q) in stops.windows(2).enumerate() {
                    let part = Part { c: ci, s: (q[0].0, q[1].0), v: Some([q[0].1, q[1].1]), gap };
                    if j == 0 { out[i] = part } else { out.push(part) }
                }
            }
            hits.sort_by(|a, b| a.0.total_cmp(&b.0));
            let round = matches!(c, Curve::Circle { .. });
            cs.push(Cand { c, w: [k, k], join: Join::Seam { k: d }, s: if round { (0.0, TAU) } else { (0.0, 0.0) }, closed: round, stops: [false; 2], pcs: None });
            let (ci, x) = (cs.len() - 1, &cs[cs.len() - 1]);
            let mut spans: Vec<((f64, f64), Option<[usize; 2]>)> = hits.windows(2).map(|q| ((q[0].0, q[1].0), Some([q[0].1, q[1].1]))).collect();
            if round {
                spans.push(match (hits.first(), hits.last()) {
                    (Some(a), Some(b)) => ((b.0, a.0 + TAU), Some([b.1, a.1])),
                    _ => ((0.0, TAU), None),
                });
            }
            let inside = |p: P3| {
                let gap = if h.owns(w, p) && h.inside(h.foot(w, p), p) { h.gap(p) } else { f64::NEG_INFINITY };
                gap >= -4.0 * h.near && w.sh.dist(p).abs() <= 10.0 * h.near
            };
            for (s, v) in spans {
                if [0.5, 0.29, 0.77].iter().all(|k| inside(x.c.at(s.0 + (s.1 - s.0) * k))) {
                    out.push(Part { c: ci, s, v, gap: 0.0 });
                }
            }
        }
    }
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
    let r = in_parts(g, open, t, scale)?;
    if r.solids.len() > 1 { Err("shell: the walls fall into separate solids".into()) } else { Ok(r) }
}

/// The same where the walls may fall into separate solids.
pub(crate) fn in_parts(g: &GBrep, open: &[usize], t: f64, scale: f64) -> R<GBrep> {
    let near = (1e-7 * scale).max(1e-7);
    let src = g;
    let mut plain = g.clone();
    for ed in plain.edges.iter_mut() {
        if let Some((c, t0, t1)) = elementary(ed, near) {
            (ed.curve, ed.t0, ed.t1) = (Some(c), t0, t1);
        } else if let Some(c @ Curve::Nurbs(_)) = &ed.curve {
            // (A pipe or joint along it may go on past an opened face.)
            ed.curve = Some(crate::gextend::curve(c, 4.0 * t));
        }
    }
    for f in plain.faces.iter_mut() {
        f.surf = crate::gextend::surface(&f.surf, 4.0 * t);
    }
    let g = &plain;
    let ef = edge_faces(g);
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
    let plainly = |s: &Surface| matches!(s, Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Sphere(..) | Surface::Torus(..));
    let mut near = near;
    if !g.faces.iter().all(|f| plainly(&f.surf)) {
        if std::env::var_os("BZK_NO_SHELL_FREE_WALL").is_some() {
            return Err("shell: walls that meet beside a free-form one".into());
        }
        if g.faces.iter().any(|f| matches!(&f.surf, Surface::Extrusion(c, _) if !matches!(**c, Curve::Nurbs(_) | Curve::Ellipse { .. }))) {
            return Err("shell: walls that meet beside an extruded curve".into());
        }
    }
    // Imported splines go over into their neighbours smoothly up to small angles only: the moved
    // faces part by the thickness times that. And their edges lie beside them by a little, so that
    // a pipe round one is off the wall next to it. Lengths below are none here.
    for (e, ed) in g.edges.iter().enumerate().filter(|x| matches!(kinds[x.0], Kind::Tangent | Kind::Concave)) {
        let (c, fs) = (ed.curve.as_ref().unwrap(), [&g.faces[ef[e][0].0], &g.faces[ef[e][1].0]]);
        let smooth = kinds[e] == Kind::Tangent;
        if fs.iter().all(|f| plainly(&f.surf)) && (smooth || matches!(c, Curve::Line { .. } | Curve::Circle { .. })) || ef[e].iter().any(|u| open.contains(&u.0)) {
            continue;
        }
        for k in 0..=8 {
            let q = c.at(ed.t0 + (ed.t1 - ed.t0) * (k as f64 + 0.31) / 8.7);
            let [a, b] = fs.map(|f| { let uv = f.surf.invert(q, None); (f.surf.at(uv[0], uv[1]), n_out(f, q, Some(uv))) });
            near = near.max(1.5 * dist(a.0, q)).max(1.5 * dist(b.0, q));
            if smooth {
                near = near.max(1.5 * dist(madd(a.0, a.1, -t), madd(b.0, b.1, -t)));
            }
        }
    }
    if near > (2e-3 * t).max(1e-7 * scale) {
        return Err("shell: free-form walls that part at a smooth edge".into());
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
    let at_open: Vec<bool> = g.faces.iter().map(|f| f.wires.iter().flatten().any(|u| ef[u.0].iter().any(|x| open.contains(&x.0)))).collect();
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
    let fs = g.faces.iter().zip(&gp).map(|(f, u)| {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for q in u.iter().flatten() {
            for k in 0..2 {
                (lo[k], hi[k]) = (lo[k].min(q[k]), hi[k].max(q[k]));
            }
        }
        Rc::new(Base::new(&f.surf, lo, hi))
    }).collect();
    let h = Hollow { fs, ribs, ribbed, tips, at_open, concave, last: Default::default(), cubes: Default::default(), feet: vec![Default::default(); g.edges.len()], on: vec![Default::default(); g.edges.len()], g, ef: &ef, kinds: &kinds, open, t, scale, near, sides, sg, vf };
    let mut ws = walls(&h)?;
    let mut cs = candidates(&h, &ws)?;
    let (ps, places) = parts(&h, &mut ws, &mut cs)?;
    if debug() {
        eprintln!("hollow: {} walls, {} curves, {} parts, {} corners", ws.len(), cs.len(), ps.len(), places.len());
        for p in &ps {
            let x = &cs[p.c];
            eprintln!("  {:?} {:?} {:?} {} corners {:?} {:.4?} .. {:.4?}", ws[x.w[0]].of, ws[x.w[1]].of, x.join, format!("{:?}", x.c).chars().take_while(|c| c.is_alphabetic()).collect::<String>(), p.v, x.c.at(p.s.0), x.c.at(p.s.1));
        }
    }
    if debug() {
        loose(&h, &ws, &cs, &ps, &places);
    }
    if ps.is_empty() {
        return Err("shell: nothing is left to hollow out".into());
    }
    build(&h, src, &ws, &cs, &ps, &places, &gp, dev)
}

/// Says at which corners a wall's boundary stays open, and what lies there.
fn loose(h: &Hollow, ws: &[Wall], cs: &[Cand], ps: &[Part], places: &[P3]) {
    for (v, &p) in places.iter().enumerate() {
        let at: Vec<&Part> = ps.iter().filter(|x| x.v.is_some_and(|x| x.contains(&v))).collect();
        let ends = |k: usize| at.iter().filter(|x| cs[x.c].w.contains(&k) && cs[x.c].w[0] != cs[x.c].w[1]).map(|x| x.v.unwrap().iter().filter(|&&x| x == v).count()).sum::<usize>();
        let odd: Vec<Of> = (0..ws.len()).filter(|&k| !matches!(ws[k].of, Of::Open(_)) && ends(k) % 2 == 1).map(|k| ws[k].of).collect();
        if odd.is_empty() {
            continue;
        }
        let near = if h.short(p, -4.0 * h.near) { format!("nearer than t (to f{} or an edge)", h.last.get()) } else { "clear".into() };
        eprintln!("loose end {p:?} of {odd:?}, {near}:");
        for x in &at {
            let c = &cs[x.c];
            eprintln!("    part {:?} {:?} {:?} to {:.5?}", ws[c.w[0]].of, ws[c.w[1]].of, c.join, places[x.v.unwrap()[(x.v.unwrap()[0] == v) as usize]]);
        }
        for w in ws.iter().filter(|w| w.sh.dist(p).abs() < 100.0 * h.near && !apart(&w.bx, &[p, p], h.near)) {
            eprintln!("    wall {:?} {} off {:.1e} there {} inside {}", w.of, format!("{:?}", w.sh.surf).split('(').next().unwrap(), w.sh.dist(p), h.owns(w, p), h.inside(h.foot(w, p), p));
        }
    }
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
    for e in out.edges.iter_mut() {
        e.pcs.retain(|x| map[x.0] != usize::MAX);
        e.pcs.iter_mut().for_each(|x| x.0 = map[x.0]);
    }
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
        let mut off = x.pcs.as_ref().map_or(0.0, |p| p.1);
        for k in 0..=16 {
            let q = x.c.at(p.s.0 + (p.s.1 - p.s.0) * k as f64 / 16.0);
            off = x.w.iter().map(|&w| ws[w].sh.dist(q).abs()).fold(off, f64::max);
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
            out.edges.push(GEdge { curve: Some(x.c.clone()), t0: p.s.0, t1: p.s.1, v0: v[0], v1: v[1], tol: etol, pcs: Vec::new().into() });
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
            if matches!(w.sh.surf, Surface::Plane(_)) {
                return PCurve::Line { o: [0.0; 2], d: [0.0; 2] };
            }
            let m = w.sh.invert(q, None);
            let near = [0, 1].map(|k| match w.cut[k] {
                Some((c, _)) => {
                    let u = c + (m[k] - c).rem_euclid(TAU);
                    let (_, du, dv) = w.sh.surf.d1(m[0], m[1]);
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
                    let start = w.sh.invert(x.c.at(p.s.0), Some(near));
                    pcurve(&x.c, p.s.0, p.s.1, &w.sh.surf, 1e-9 * scale, Some(start)).0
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
        if let Join::Seam { k } = x.join {
            let w = &ws[x.w[0]];
            let pc = place(0, None);
            let (a, b) = (pc.at(p.s.0), pc.at(p.s.1));
            // Counter-clockwise round the turn: at its end the seam runs up, at its start down;
            // the other way for a seam along the first parameter.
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
            let uv = w.sh.invert(q, None);
            let left = cross(unit(w.sh.surf.normal(uv[0], uv[1])), tan);
            let d = dot(left, unit(into));
            if !(d.abs() > 1e-3) {
                return Err("shell: walls nearly touch along an edge".into());
            }
            uses[x.w[k]].push(one(d > 0.0, place(k, Some(into)), None));
        }
        if x.join == Join::Cross {
            let n = x.w.map(|w| unit(ws[w].sh.grad(q, 1e-7 * scale)));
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
        if let Surface::Plane(ax) = &w.sh.surf {
            for u in us.iter_mut() {
                u.uv0 = crate::gbool::local2(ax, out.verts[u.v0].p);
                u.uv1 = crate::gbool::local2(ax, out.verts[u.v1].p);
            }
        }
        let rev = p.map_or(rev, |p| {
            let uv = w.sh.invert(p, None);
            // The wall's material lies on the outer side of the hollow.
            dot(w.sh.surf.normal(uv[0], uv[1]), mul(w.sh.grad(p, 1e-7 * scale), w.out)) > 0.0
        });
        crate::gbool::faces_from_uses(&mut out, &w.sh.surf, rev, tol, &us, scale).map_err(|e| {
            if debug() {
                eprintln!("wall {:?}: {e}", w.of);
            }
            format!("shell: walls do not close ({})", e.trim_start_matches("boolean: "))
        })?;
    }
    if mouths == 0 {
        return Err("shell: the hollow does not reach an opened face".into());
    }
    if ws.iter().any(|w| !w.sh.elementary()) {
        crate::gshell_free::measure(&mut out, ne, |_| 4.0 * h.near)?;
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
    if !keeps_distance(g, gp, &ig, &polys, h.open, base, h.t, margin, dev, &Meet { faces: 0..0, at: &at }) {
        return Err("shell: the hollow comes too near to a wall".into());
    }
    crate::gfillet::compact(&mut out);
    out.fix_tolerances();
    out.shells = crate::gshell_check::parts(&out, src)?;
    out.solids = (0..out.shells.len()).map(|s| vec![s]).collect();
    Ok(out)
}
