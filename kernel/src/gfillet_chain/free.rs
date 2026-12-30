//! Blends along any smooth edge between any two smooth faces: splines, ellipses between curved
//! faces, arcs on faces that do not turn about the arc's axis.
//!
//! Fillet: in the plane across the edge at each of its points stands one ball that touches both faces;
//! its centre is found by Newton's method on the three conditions (the distances to the faces and to
//! the plane, whose gradients are the normals). The ball is the same whichever family of planes
//! picks it, so the surface is the true envelope: the arc from contact to contact lies on it, square to
//! the path of the centre. Chamfer: in the same plane the two points of the faces at the given
//! distance from the edge, as OCCT defines it.
//!
//! Neighbours of a run share the ball that touches the smooth edge between their side faces. It need
//! not stand at the edges' common vertex, so faces and edge go on past their ends as far as needed.

use super::*;
use crate::gfillet_sweep::{self as sw, Sweep};
use std::cell::{Cell, RefCell};
use std::collections::HashMap;

/// Off: BZK_NO_BLEND_FREE.
pub(super) fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_FREE").is_none())
}

/// Signed distance from a surface along its normal; for surfaces without a closed form by the foot
/// point, on the surface continued by some length. NaN where there is no foot.
pub(crate) struct Level {
    s: Surface,
    near: Cell<Option<P2>>,
    by: f64,
    /// Goes on from the last foot: another part of the surface may be nearer than the one that is meant.
    still: bool,
}

impl Level {
    pub(crate) fn new(s: &Surface, by: f64) -> Level {
        let s = if closed_form(s) { s.clone() } else { crate::gextend::surface(s, by) };
        Level { s, near: Cell::new(None), by, still: false }
    }
    /// Of the wall at an end, which may be narrower than the blend is wide.
    pub(super) fn wall(s: &Surface, by: f64) -> Level {
        if closed_form(s) || crate::budget::env_on!("BZK_NO_BLEND_NARROW_WALL") { Level::new(s, by) } else { Level::on(&crate::gextend::surface_to(s, by, 1e3), by) }
    }
    /// From a surface already continued far enough; `by` as the length to measure against.
    pub(super) fn on(s: &Surface, by: f64) -> Level {
        Level { s: s.clone(), near: Cell::new(None), by, still: false }
    }
    /// So from the foot at these parameters on.
    pub(super) fn from(s: &Surface, by: f64, uv: P2) -> Level {
        let still = !crate::budget::env_on!("BZK_NO_LEVEL_STILL");
        Level { still, near: Cell::new(still.then_some(uv)), ..Level::on(s, by) }
    }
    pub(crate) fn at(&self, p: P3) -> f64 {
        if let Some(d) = crate::gxsect::implicit(&self.s, p) {
            return d;
        }
        let uv = match self.near.get() {
            Some(h) if self.still => newton(&self.s, p, h),
            h => foot(&self.s, p, h),
        };
        let (q, n) = (self.s.at(uv[0], uv[1]), self.s.normal(uv[0], uv[1]));
        let l = len(n);
        let w = sub(p, q);
        let d = dot(w, n) / l;
        // At the end of the surface the foot is no foot.
        if !(l > 0.0) || dist(w, mul(n, d / l)) > 1e-7 * self.by.max(d.abs()) {
            return f64::NAN;
        }
        self.near.set(Some(uv));
        d
    }
}

/// The foot of p on a surface from the parameters h. The general inversion leaves out the curvature, and at
/// a distance close to the radius of curvature it creeps: Newton steps with it finish the search.
fn foot(s: &Surface, p: P3, h: Option<P2>) -> P2 {
    let uv = s.invert(p, h);
    if closed_form(s) { uv } else { newton(s, p, uv) }
}

fn newton(s: &Surface, p: P3, mut uv: P2) -> P2 {
    let (du, dv) = s.domain();
    let step = |d: [f64; 2]| if d[0].is_finite() && d[1].is_finite() { 1e-5 * (d[1] - d[0]) } else { 1e-5 };
    let (hu, hv) = (step(du), step(dv));
    let (pu, pv) = (s.uperiod().is_some(), s.vperiod().is_some());
    let mut left = f64::INFINITY;
    for _ in 0..12 {
        let (q, a, b) = s.d1(uv[0], uv[1]);
        let w = sub(q, p);
        let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
        let g = [dot(w, a), dot(w, b)];
        let now = (g[0] * g[0] / aa + g[1] * g[1] / bb).sqrt();
        if !(now > 1e-13 * (1.0 + len(p)) && now < left) {
            break;
        }
        left = now;
        let ((_, a1, b1), (_, a0, b0)) = (s.d1(uv[0] + hu, uv[1]), s.d1(uv[0] - hu, uv[1]));
        let ((_, _, b3), (_, _, b2)) = (s.d1(uv[0], uv[1] + hv), s.d1(uv[0], uv[1] - hv));
        let (uu, uv2, vv) = (dot(w, sub(a1, a0)) / (2.0 * hu), dot(w, sub(b1, b0)) / (2.0 * hu), dot(w, sub(b3, b2)) / (2.0 * hv));
        let (x, y, z) = (aa + uu, ab + uv2, bb + vv);
        let det = x * z - y * y;
        if !(det > 1e-9 * aa * bb) {
            break;
        }
        let n = [uv[0] - (g[0] * z - g[1] * y) / det, uv[1] - (g[1] * x - g[0] * y) / det];
        let within = |t: f64, d: [f64; 2], per: bool| per || !d[0].is_finite() || (d[0]..=d[1]).contains(&t);
        if !within(n[0], du, pu) || !within(n[1], dv, pv) {
            break;
        }
        uv = n;
    }
    uv
}

fn closed_form(s: &Surface) -> bool {
    matches!(s, Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Sphere(..) | Surface::Torus(..))
}

/// The blend at one point of the edge: the contacts, their parameters, the ball's centre.
#[derive(Clone, Copy, Debug)]
struct Ball {
    c: P3,
    /// The circle in which it touches the blend, its centre and radius: with a changing radius it lies off
    /// the ball's middle.
    m: P3,
    q: f64,
    p: [P3; 2],
    uv: [P2; 2],
}

#[derive(Clone, Debug)]
pub(super) struct Free {
    s: [Surface; 2],
    /// +1 where the surface's normal looks out of the solid.
    out: [f64; 2],
    /// The edge continued; the blend's parameter is its own, or its negative against its direction.
    guide: Curve,
    /// Where the guide only stands for an edge with many knots (`smooth`): the surfaces that meet there,
    /// for the edge's own points, and the guide's knots.
    rim: Option<(Box<[Surface; 2]>, Vec<f64>)>,
    fwd: bool,
    /// The parameters of the edge's ends, and those between which the blend runs.
    own: [f64; 2],
    pub(super) t: [f64; 2],
    size: f64,
    /// The radius at the edge's start and per parameter, where it changes.
    taper: Option<[f64; 2]>,
    /// The size where it changes otherwise. Each section then is the arc of the ball that stands there, from
    /// contact to contact, not where the balls beside it touch their envelope: it has just the size
    /// asked for, and goes on without a gap where the curvature of the run or the slope of the size jumps.
    law: Option<(shape::Law, shape::Length)>,
    style: Style,
    fillet: bool,
    scale: f64,
    grid: Vec<(f64, Ball)>,
    seen: RefCell<HashMap<u64, Option<Ball>>>,
    /// The end where the two faces become one.
    fade: Option<Fade>,
    /// The planes that hold the sections do not stand across the edge at each of its points, but turn
    /// from the one at its start to that at its end: point and direction there.
    fan: Option<[(P3, P3); 2]>,
    /// What is missing from the guide's directions at its ends to those in which the faces meet there. A
    /// section curve's own are off by some 1e-5, and the piece on the other side of the vertex by others.
    lean: Option<[P3; 2]>,
    /// Balls beyond a short edge's ends, outwards, where the blend goes on far past them (`go_on`).
    past: [Vec<(f64, Ball)>; 2],
    /// Ends at a mitre (crease.rs).
    pub(super) joint: [Option<crease::Joint>; 2],
}

/// An end of the edge where its faces have the same normal: the blend runs out in a point there. The
/// path of the ball goes on smoothly through that point, only the equations for it are singular in it:
/// next to it the ball comes from its neighbours on both sides.
#[derive(Clone, Debug)]
struct Fade {
    x: f64,
    /// Three on either side, `d` apart, in order, and the end between them.
    nodes: Vec<(f64, Ball)>,
    d: f64,
    /// Others on the way there.
    way: Vec<(f64, Ball)>,
}

const STEPS: usize = 64;
/// How many lengths of its edge a blend is followed beyond it at most.
const FAR: usize = 4;

/// The solution x of dot(m[i], x) = f[i].
pub(super) fn solve3(m: [P3; 3], f: P3) -> Option<P3> {
    let k = cross(m[1], m[2]);
    let det = dot(m[0], k);
    if !(det.abs() > 1e-6 * len(m[0]) * len(m[1]) * len(m[2])) {
        return None;
    }
    let x = add(mul(k, f[0]), add(mul(cross(m[2], m[0]), f[1]), mul(cross(m[0], m[1]), f[2])));
    Some(mul(x, 1.0 / det))
}

/// Off: BZK_NO_BLEND_FAN.
fn fans_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_FAN").is_none())
}

impl Fade {
    /// The ball at x by the polynomial through those on both sides.
    fn between(&self, x: f64) -> Ball {
        let w: Vec<f64> = (0..self.nodes.len()).map(|i| (0..self.nodes.len()).filter(|&j| j != i).map(|j| (x - self.nodes[j].0) / (self.nodes[i].0 - self.nodes[j].0)).product()).collect();
        let sum = |f: &dyn Fn(&Ball) -> f64| self.nodes.iter().zip(&w).map(|(n, w)| w * f(&n.1)).sum::<f64>();
        let c = [0, 1, 2].map(|k| sum(&|b| b.c[k]));
        Ball { c, m: c, q: self.nodes[0].1.q, p: [0, 1].map(|i| [0, 1, 2].map(|k| sum(&|b| b.p[i][k]))), uv: [0, 1].map(|i| [0, 1].map(|k| sum(&|b| b.uv[i][k]))) }
    }
}

impl Free {
    /// Across the edge at first. Those planes turn with the edge and meet at its centre of curvature: a
    /// ball rolling further from the edge than that goes back in them, though it goes on between the
    /// faces. Planes that only depend on the edge's ends do for it, unless the edge turns by more than
    /// a right angle.
    pub(super) fn new(g: &GBrep, s: &Seg, scale: f64) -> R<Free> {
        let first = Free::with(g, s, scale, false, None, false);
        if first.is_ok() || !s.fillet || s.taper.is_some() || s.law.is_some() || !fans_on() {
            return first;
        }
        Free::with(g, s, scale, true, None, false)
            // Up to a wall at the end the ball may roll far beyond the faces' own ends (off: BZK_NO_BLEND_LONG_ENDS).
            .or_else(|e| if s.open != [false; 2] && s.fade.is_none() && !crate::budget::env_on!("BZK_NO_BLEND_LONG_ENDS") { Free::with(g, s, scale, false, None, true) } else { Err(e) })
            .or_else(|e| if s.fade.is_none() { Free::with(g, s, scale, false, Some(1), false).or_else(|_| Free::with(g, s, scale, false, Some(0), false)) } else { Err(e) })
            .or(first)
    }

    /// `only`: from that end as far as the ball goes. Where the run changes faces, the ball may leave the
    /// last face beside the edge later than the edge does, and there is none that touches the next one
    /// yet: the two pairs of faces take turns where the contacts cross, not at the edge's vertex.
    fn with(g: &GBrep, s: &Seg, scale: f64, fan: bool, only: Option<usize>, long: bool) -> R<Free> {
        let ed = &g.edges[s.e];
        let c = ed.curve.as_ref().ok_or("blend: an edge without a curve")?;
        let fc = s.f.map(|f| &g.faces[f]);
        // At a mitre the blends go on until they meet: the sharper the corner, the farther.
        let (by, most) = if long || s.mitre != [false; 2] && crease::on() { (16.0 * s.size, 1e3) } else { (4.0 * s.size, 0.25) };
        let own = if s.fwd { [ed.t0, ed.t1] } else { [-ed.t1, -ed.t0] };
        let sf = fc.map(|f| crate::gextend::surface_to(&f.surf, by, most));
        let calm = smooth(c, 1e-4 * s.least.unwrap_or(s.size));
        let mut b = Free {
            rim: calm.as_ref().map(|(_, k)| (Box::new(sf.clone()), k.clone())),
            s: sf,
            out: fc.map(|f| if f.rev { -1.0 } else { 1.0 }),
            guide: crate::gextend::curve_to(calm.as_ref().map_or(c, |x| &x.0), by, most),
            fwd: s.fwd,
            own,
            t: own,
            size: s.size,
            taper: s.taper.map(|r| [r[0], (r[1] - r[0]) / (own[1] - own[0])]),
            law: None,
            style: if s.fillet { s.style } else { Style::Ball },
            fillet: s.fillet,
            scale,
            grid: Vec::new(),
            seen: RefCell::new(HashMap::new()),
            fade: None,
            fan: None,
            lean: None,
            past: [Vec::new(), Vec::new()],
            joint: [None, None],
        };
        if let Some(l) = s.law {
            let c = shape::Length::new(&b.guide, b.fwd, own, &|x| b.speed(x));
            b.law = Some((l, c));
        }
        if !s.fillet && matches!(b.guide, Curve::Nurbs(_)) && !crate::budget::env_on!("BZK_NO_BLEND_LEAN") {
            b.lean = Some(own.map(|x| b.missing(x)));
        }
        if fan {
            let f = own.map(|x| b.edge(x));
            if dot(f[0].1, f[1].1) < -1e-3 {
                return Err("blend: a curved edge turns too far".into());
            }
            b.fan = Some(f);
        }
        // From the start; from the end where the blend runs out at the start.
        let back = s.fade == Some(0) || only == Some(1);
        let x0 = own[usize::from(back)];
        // Along the edge from there, where the faces' tangent planes give the first guess.
        let (o, d) = b.edge(x0);
        let uv = [0, 1].map(|i| {
            let us = fc[i].wires.iter().flatten().find(|u| u.0 == s.e).map_or(true, |u| u.1);
            let h = ed.pcs.iter().find(|x| x.0 == s.f[i]).map(|x| (if us { &x.1 } else { x.2.as_ref().unwrap_or(&x.1) }).at(if s.fwd { x0 } else { -x0 }));
            b.s[i].invert(o, h)
        });
        let n = [0, 1].map(|i| b.normal(i, uv[i]));
        let near = if b.fillet {
            madd(o, add(n[0], n[1]), -b.radius(x0) / (1.0 + dot(n[0], n[1])))
        } else {
            o
        };
        let dirs = [cross(n[0], d), cross(d, n[1])];
        let first = if b.law.is_some() { b.radius(x0) } else { b.size };
        let mut ball = Ball { c: near, m: near, q: first, p: [0, 1].map(|i| madd(o, unit(dirs[i]), first)), uv };
        for k in 0..=STEPS {
            let k = if back { STEPS - k } else { k };
            let x = own[0] + (own[1] - own[0]) * k as f64 / STEPS as f64;
            if s.fade == Some(usize::from(k != 0)) && (k == 0 || k == STEPS) {
                let last = b.grid[b.grid.len() - 1];
                ball = b.fade_at(x, last)?;
                b.grid.push((x, ball));
                continue;
            }
            if only.is_some() && b.grid.len() > STEPS / 4 {
                let last = b.grid[b.grid.len() - 1].0;
                match b.ball(x, &ball) {
                    Some(q) if b.advances_from(last.min(x), last.max(x), if back { [&q, &ball] } else { [&ball, &q] }).is_ok() => {}
                    _ => break,
                }
            }
            ball = b.ball(x, &ball).ok_or_else(|| {
                if dbg_on() {
                    eprintln!("  no ball at edge {} parameter {x} of size {} from {ball:?}, edge {:?}", s.e, b.radius(x), b.edge(x));
                }
                "blend: no ball touches both faces of a curved edge"
            })?;
            if dbg_on() && k % 16 == 0 {
                eprintln!("  free edge {} at {x}: {:?}", s.e, ball.c);
            }
            b.grid.push((x, ball));
        }
        if back {
            b.grid.reverse();
        }
        if let Some(end) = only {
            b.t[1 - end] = if end == 0 { b.grid[b.grid.len() - 1].0 } else { b.grid[0].0 };
            if dbg_on() {
                eprintln!("  the ball only goes from {:?} on edge {} of {:?}", b.t, s.e, b.own);
            }
        }
        for w in b.grid.windows(2) {
            b.advances(w[0].0, w[1].0)?;
        }
        Ok(b)
    }

    /// Looks at the end x of the edge, where the blend runs out: its ball there, and those next to it on
    /// both sides from the last one before.
    fn fade_at(&mut self, x: f64, last: (f64, Ball)) -> R<Ball> {
        let bad = || "blend: a blend does not run out at the end of its edge".to_string();
        if !self.fillet || self.taper.is_some() || self.law.is_some() || self.style != Style::Ball {
            return Err(bad());
        }
        let d = 1e-3 * (self.own[1] - self.own[0]);
        let side = if last.0 > x { 1.0 } else { -1.0 };
        // The ball touches both faces in the end point itself.
        let p = self.edge(x).0;
        let uv = [0, 1].map(|i| self.s[i].invert(p, Some(last.1.uv[i])));
        let n = unit(add(self.normal(0, uv[0]), self.normal(1, uv[1])));
        let c = madd(p, n, -self.size);
        let end = Ball { c, m: c, q: self.size, p: [p; 2], uv };
        let mut way = Vec::new();
        let (mut at, mut ball) = ((last.0 - x).abs(), last.1);
        while at > 6.0 * d {
            at *= 0.5;
            ball = self.ball(x + side * at, &ball).ok_or_else(bad)?;
            way.push((x + side * at, ball));
        }
        let mut nodes = Vec::new();
        for k in [3.0, 2.0, 1.0] {
            ball = self.ball(x + side * k * d, &ball).ok_or_else(bad)?;
            nodes.push((x + side * k * d, ball));
        }
        for k in [1.0, 2.0, 3.0] {
            // The first by the point's reflection, the next ones from there.
            let b = nodes[nodes.len() - 1].1;
            let to = |a: P3, m: P3| if k == 1.0 { sub(mul(m, 2.0), a) } else { a };
            let uv2 = |i: usize| if k == 1.0 { [0, 1].map(|j| 2.0 * uv[i][j] - b.uv[i][j]) } else { b.uv[i] };
            let from = Ball { c: to(b.c, c), m: to(b.c, c), q: b.q, p: [to(b.p[0], p), to(b.p[1], p)], uv: [uv2(0), uv2(1)] };
            nodes.push((x - side * k * d, self.ball(x - side * k * d, &from).ok_or_else(bad)?));
        }
        if side > 0.0 {
            nodes.reverse();
        }
        let f = Fade { x, nodes, d, way };
        let near = f.between(x);
        if dbg_on() {
            eprintln!("  a blend runs out at {p:?}: off by {:e} {:e} {:e}", dist(near.c, c), dist(near.p[0], p), dist(near.p[1], p));
        }
        if !(dist(near.c, c).max(dist(near.p[0], p)).max(dist(near.p[1], p)) < 1e-9 * self.scale) {
            return Err(bad());
        }
        // The end is on the path as well: next to it a step to it, however small, would keep every fit from
        // settling.
        let mut f = f;
        if !crate::budget::env_on!("BZK_NO_FADE_END") {
            f.nodes.insert(3, (x, end));
        }
        self.fade = Some(f);
        Ok(end)
    }

    /// The blend in the middle of the edge: its contacts and the round's centre.
    pub(super) fn middle(&self) -> ([P3; 2], P3) {
        let b = self.grid[self.grid.len() / 2].1;
        (b.p, b.m)
    }

    fn speed(&self, x: f64) -> f64 {
        len(self.guide.d1(self.turned(if self.fwd { x } else { -x })).1)
    }

    fn radius(&self, x: f64) -> f64 {
        if let Some((l, c)) = &self.law {
            return l.at(c.at(x, &|x| self.speed(x)));
        }
        self.taper.map_or(self.size, |[r, k]| r + k * (x - self.own[0]))
    }

    /// The ball at x about c, that touches the faces where their normals are n. All balls next to it touch
    /// the blend too: their centres c + c' dx with radii r + r' dx leave the circle square to c' whose
    /// points q have (q - c) c' = -r r'.
    fn touching(&self, x: f64, c: P3, n: [P3; 2], uv: [P2; 2]) -> Option<Ball> {
        let r = self.radius(x);
        let p = n.map(|n| madd(c, n, r));
        let Some([_, k]) = self.taper else { return Some(Ball { c, m: c, q: r, p, uv }) };
        let (o, d) = self.edge(x);
        let v = len(self.guide.d1(self.turned(if self.fwd { x } else { -x })).1);
        // The plane across the edge that holds c turns along a circle.
        let turn = match &self.guide {
            Curve::Line { .. } => [0.0; 3],
            Curve::Circle { ax, r } => mul(sub(ax.o, o), v / (r * r)),
            _ => return None,
        };
        let go = solve3([n[0], n[1], d], [-k, -k, v - dot(turn, sub(c, o))])?;
        let l = dot(go, go);
        if k * k > 0.8 * l {
            return None;
        }
        Some(Ball { c, m: madd(c, go, -r * k / l), q: r * (1.0 - k * k / l).sqrt(), p, uv })
    }

    /// The parameter on a closed edge curve that ends where it starts: beyond its end it goes round again.
    fn turned(&self, t: f64) -> f64 {
        let Curve::Nurbs(n) = &self.guide else { return t };
        let (a, b) = n.kn.domain();
        if (a..=b).contains(&t) || dist(self.guide.at(a), self.guide.at(b)) > 1e-9 * self.scale {
            return t;
        }
        a + (t - a).rem_euclid(b - a)
    }

    fn edge(&self, x: f64) -> (P3, P3) {
        let (p, d) = self.guide.d1(self.turned(if self.fwd { x } else { -x }));
        let d = mul(d, (if self.fwd { 1.0 } else { -1.0 }) / len(d));
        let Some([a, b]) = self.lean else { return (p, d) };
        let s = ((x - self.own[0]) / (self.own[1] - self.own[0])).clamp(0.0, 1.0);
        (p, unit(add(d, add(mul(a, 1.0 - s), mul(b, s)))))
    }

    /// From the guide's direction at x to that in which the two surfaces meet there; nothing where they hardly
    /// cross, or where that is another direction.
    fn missing(&self, x: f64) -> P3 {
        let (p, d) = self.edge(x);
        let n = [0, 1].map(|i| {
            let uv = self.s[i].invert(p, None);
            unit(self.s[i].normal(uv[0], uv[1]))
        });
        let t = cross(n[0], n[1]);
        if len(t) < 0.05 {
            return [0.0; 3];
        }
        let by = sub(unit(mul(t, dot(t, d).signum())), d);
        if len(by) < 1e-3 { by } else { [0.0; 3] }
    }

    /// The plane of the section at x: a point in it and its normal, forwards.
    fn plane(&self, x: f64) -> (P3, P3) {
        let Some([a, b]) = self.fan else { return self.edge(x) };
        let s = (x - self.own[0]) / (self.own[1] - self.own[0]);
        let n = add(mul(a.1, 1.0 - s), mul(b.1, s));
        let l = len(n);
        let d = mul(n, 1.0 / l);
        (mul(d, ((1.0 - s) * dot(a.0, a.1) + s * dot(b.0, b.1)) / l), d)
    }

    /// The corner that the section at x cuts off.
    fn corner(&self, x: f64, b: &Ball) -> P3 {
        if self.fan.is_none() {
            return self.edge(x).0;
        }
        let n = [0, 1].map(|i| self.normal(i, b.uv[i]));
        madd(b.c, add(n[0], n[1]), self.size / (1.0 + dot(n[0], n[1])))
    }

    fn normal(&self, i: usize, uv: P2) -> P3 {
        let n = self.s[i].normal(uv[0], uv[1]);
        mul(n, self.out[i] / len(n))
    }

    /// Foot of p on face i: parameters, point, outward normal, signed distance.
    fn foot(&self, i: usize, p: P3, h: P2) -> Option<(P2, P3, P3, f64)> {
        let uv = foot(&self.s[i], p, Some(h));
        let (q, n) = (self.s[i].at(uv[0], uv[1]), self.normal(i, uv));
        let d = dot(sub(p, q), n);
        (dist(sub(p, q), mul(n, d)) < 1e-6 * self.size).then_some((uv, q, n, d))
    }

    /// The blend at parameter x, from a neighbour.
    fn ball(&self, x: f64, near: &Ball) -> Option<Ball> {
        let (o, d) = self.plane(x);
        let eps = 1e-14 * self.scale;
        let r = self.radius(x);
        if !(r > 0.0) {
            return None;
        }
        if self.fillet {
            let (mut c, mut uv) = (near.c, near.uv);
            // Beside a face that turns within less than the ball it can go to and fro: shorter steps then.
            let (mut was, mut part) = ([f64::INFINITY; 2], 1.0);
            for k in 0..60 {
                let f = [self.foot(0, c, uv[0])?, self.foot(1, c, uv[1])?];
                uv = [f[0].0, f[1].0];
                let mut s = solve3([f[0].2, f[1].2, d], [-r - f[0].3, -r - f[1].3, -dot(sub(c, o), d)])?;
                let l = len(s);
                if l > r {
                    s = mul(s, r / l);
                }
                if k > 6 && l > 0.7 * was[0] && l > 1e-6 * r {
                    part = f64::max(0.5 * part, 0.05);
                    was = [f64::INFINITY; 2];
                }
                was = [was[1], l];
                c = madd(c, s, part);
                if l < eps || (k > 6 && l < 100.0 * eps) {
                    return self.touching(x, c, [f[0].2, f[1].2], uv);
                }
            }
            return None;
        }
        let mut b = *near;
        let o = match &self.rim {
            Some((s, _)) => meeting(s, o, d, near.uv, eps)?,
            None => o,
        };
        // From where the neighbour's points are when they go along with the edge: the way between two
        // sections may be long against the size.
        if !crate::budget::env_on!("BZK_NO_CARRY_CUT") {
            let by = sub(o, near.c);
            b.p = b.p.map(|p| add(p, by));
        }
        for i in 0..2 {
            let mut done = false;
            for k in 0..40 {
                let (uv, _, n, h) = self.foot(i, b.p[i], b.uv[i])?;
                b.uv[i] = uv;
                let w = sub(b.p[i], o);
                let l = len(w);
                let s = solve3([n, d, mul(w, 1.0 / l)], [-h, -dot(w, d), r - l])?;
                b.p[i] = add(b.p[i], s);
                if len(s) > 2.0 * r {
                    return None;
                }
                if len(s) < eps || (k > 6 && len(s) < 100.0 * eps) {
                    done = true;
                    break;
                }
            }
            if !done {
                return None;
            }
        }
        b.c = o;
        Some(b)
    }

    fn at(&self, x: f64) -> Option<Ball> {
        if let Some(b) = self.seen.borrow().get(&x.to_bits()) {
            return *b;
        }
        let n = self.grid.len();
        let h = (self.own[1] - self.own[0]) / STEPS as f64;
        let k = (((x - self.grid[0].0) / h).round().max(0.0) as usize).min(n - 1);
        let mut from = self.grid[k];
        if let Some(f) = &self.fade {
            if x == f.x {
                return Some(from.1);
            }
            if (x - f.x).abs() <= 3.0 * f.d {
                return Some(f.between(x));
            }
            // Never from the end itself or from beyond it.
            let same = |y: f64| (y - f.x) * (x - f.x) > 0.0;
            if let Some(y) = f.nodes.iter().chain(&f.way).filter(|y| same(y.0) && (!same(from.0) || (y.0 - x).abs() < (from.0 - x).abs())).min_by(|a, b| (a.0 - x).abs().total_cmp(&(b.0 - x).abs())) {
                from = *y;
            }
        }
        let mut h = h;
        for l in &self.past {
            if let [a, b, ..] = l[..] && (x - a.0) * (b.0 - a.0) > 0.0 {
                let k = l.partition_point(|y| (y.0 - x) * (b.0 - a.0) < 0.0).min(l.len() - 1);
                from = l[if k > 0 && (l[k - 1].0 - x).abs() < (l[k].0 - x).abs() { k - 1 } else { k }];
                h = h.max((b.0 - a.0).abs());
            }
        }
        let mut b = Some(from.1);
        // Far outside in steps.
        let far = ((x - from.0).abs() / h).ceil().max(1.0) as usize;
        if far > FAR * STEPS {
            return None;
        }
        for j in 1..=far {
            b = b.and_then(|b| self.ball(from.0 + (x - from.0) * j as f64 / far as f64, &b));
        }
        self.seen.borrow_mut().insert(x.to_bits(), b);
        b
    }

    /// The point at f (0 to 1) across the blend, from the first contact to the second.
    fn across(&self, b: &Ball, f: f64) -> P3 {
        if !self.fillet {
            return madd(b.p[0], sub(b.p[1], b.p[0]), f);
        }
        if self.style != Style::Ball {
            return shape::point(&self.poles(b), f);
        }
        let (u, v) = (sub(b.p[0], b.m), sub(b.p[1], b.m));
        let r = b.q;
        let w = unit(sub(v, mul(u, dot(u, v) / (r * r))));
        let (s, c) = (f * dot(v, w).atan2(dot(u, v) / r)).sin_cos();
        madd(madd(b.m, u, c), w, r * s)
    }

    /// The point of a section as far round from its contacts as f says.
    fn seen(&self, b: &Ball, f: f64) -> P3 {
        if let Style::Conic(rho) = self.style { shape::seen(rho, b.m, b.p, f) } else { self.across(b, f) }
    }

    /// The section's poles from contact to contact.
    fn poles(&self, b: &Ball) -> Vec<[f64; 4]> {
        if !self.fillet {
            return b.p.map(|p| sw::hom(p, 1.0)).to_vec();
        }
        let s = add(sub(b.p[0], b.m), sub(b.p[1], b.m));
        let w = 0.5 * len(s) / b.q;
        let apex = madd(b.m, s, 0.5 / (w * w));
        let n = [0, 1].map(|i| self.normal(i, b.uv[i]));
        let k = if self.style == Style::Smooth {
            [0, 1].map(|i| shape::bend(&self.s[i], b.uv[i], unit(sub(apex, b.p[i])), n[i], b.q))
        } else {
            [0.0; 2]
        };
        shape::poles(self.style, b.p, apex, w, n, k)
    }

    /// The section at an end as a curve, where it is no arc of the ball.
    pub(super) fn styled(&self, end: usize) -> Option<(Curve, f64, f64)> {
        if self.style == Style::Ball {
            return None;
        }
        Some(shape::curve(&self.poles(&self.at(self.t[end])?), 0.0, 1.0))
    }

    /// Points of the section at an end, to compare with the neighbour's.
    pub(super) fn section_points(&self, end: usize) -> Option<[P3; 3]> {
        let b = self.at(self.t[end])?;
        Some([0.25, 0.5, 0.75].map(|f| self.across(&b, f)))
    }

    /// Between two parameters every part of the section goes forward, and the edge stays convex.
    fn advances(&self, a: f64, b: f64) -> R<()> {
        let bad = "blend: the ball does not fit along a curved edge";
        let (Some(p), Some(q)) = (self.at(a), self.at(b)) else {
            if dbg_on() {
                eprintln!("no ball at {a} ({}) or {b} ({}) of {:?}, runs out: {:?}", self.at(a).is_some(), self.at(b).is_some(), self.own, self.fade.as_ref().map(|f| (f.x, f.d)));
            }
            return Err(bad.into());
        };
        self.advances_from(a, b, [&p, &q])
    }

    fn advances_from(&self, a: f64, b: f64, [p, q]: [&Ball; 2]) -> R<()> {
        let bad = "blend: the ball does not fit along a curved edge";
        let d = self.plane(0.5 * (a + b)).1;
        let step = dist(self.edge(a).0, self.edge(b).0);
        if (0..=8).any(|k| dot(sub(self.across(q, k as f64 / 8.0), self.across(p, k as f64 / 8.0)), d) < 1e-2 * step) {
            if dbg_on() {
                eprintln!("from {a} to {b} of {:?} a section goes back: {:?} of {step}", self.own, [0.0, 0.5, 1.0].map(|f| dot(sub(self.across(q, f), self.across(p, f)), d)));
            }
            return Err(bad.into());
        }
        // Next to the end where the blend runs out the section is as small as one likes; there the faces
        // only have to turn the right way.
        if let Some(f) = &self.fade {
            let past = [a, b].iter().any(|x| (x - f.x) * (0.5 * (self.own[0] + self.own[1]) - f.x) < 0.0);
            if a == f.x || past {
                return Ok(());
            }
            if (a - f.x).abs().min((b - f.x).abs()) < 0.25 * (self.own[1] - self.own[0]) {
                let turned = cross(self.normal(0, p.uv[0]), self.normal(1, p.uv[1]));
                return if dot(turned, d) > 0.0 { Ok(()) } else { Err("blend: a curved edge is not convex all along".into()) };
            }
        }
        // The section is a corner cut off: the edge on one side of the chord, the centre on the other.
        let m = mul(add(p.p[0], p.p[1]), 0.5);
        let o1 = self.corner(a, p);
        let w = sub(o1, m);
        let sharp = dist(p.p[0], p.p[1]) / self.radius(a);
        let turned = cross(self.normal(0, p.uv[0]), self.normal(1, p.uv[1]));
        if len(w) < 1e-3 * self.radius(a) || sharp < 0.05 || (self.fillet && dot(w, sub(p.c, m)) > 0.0) || dot(turned, d) <= 0.0 {
            return Err("blend: a curved edge is not convex all along".into());
        }
        Ok(())
    }

    /// How far (in parameter) contact i lies from the curve between its face and the next.
    fn off(&self, x: f64, i: usize, side: &Curve, near: f64) -> Option<f64> {
        let b = self.at(x)?;
        Some(beside(side, near, b.p[i], self.normal(i, b.uv[i])))
    }

    /// The parameter near the end where contact i lies on the edge `side`.
    pub(super) fn crossing(&self, end: usize, i: usize, side: &Curve, near: f64) -> Option<f64> {
        // An edge short against the ball: the place may lie several of its lengths away.
        let l: f64 = self.grid.windows(2).map(|w| dist(self.edge(w[0].0).0, self.edge(w[1].0).0)).sum();
        let far = if self.grid.len() <= STEPS { 0.9 } else if crate::budget::env_on!("BZK_NO_FAR_JOINT") { 0.4 } else { (3.0 * self.size / l).clamp(0.4, FAR as f64 - 0.1) };
        root(&|x| self.off(x, i, side, near), self.t[end], 1e-3 * (self.own[1] - self.own[0]), far * (self.own[1] - self.own[0]))
    }

    /// From x to the end of the edge with contact i on the surface that `next` has there.
    fn onto(&self, x: f64, end: usize, i: usize, next: &Free) -> Option<Free> {
        let own = if end == 1 { [x, self.own[1]] } else { [self.own[0], x] };
        let mut b = Free { own, t: own, grid: Vec::new(), seen: RefCell::new(HashMap::new()), ..self.clone() };
        b.s[i] = next.s[i].clone();
        b.out[i] = next.out[i];
        let mut ball = self.at(x)?;
        ball.uv[i] = b.s[i].invert(ball.p[i], next.grid.get(if end == 1 { 0 } else { next.grid.len() - 1 }).map(|g| g.1.uv[i]));
        for k in 0..=STEPS {
            let k = if end == 1 { k } else { STEPS - k };
            let y = own[0] + (own[1] - own[0]) * k as f64 / STEPS as f64;
            ball = b.ball(y, &ball)?;
            b.grid.push((y, ball));
        }
        if end == 0 {
            b.grid.reverse();
        }
        b.grid.windows(2).all(|w| b.advances(w[0].0, w[1].0).is_ok()).then_some(b)
    }

    pub(super) fn centre(&self, x: f64) -> Option<P3> {
        self.at(x).map(|b| b.c)
    }

    /// The contact with a face.
    pub(super) fn contact(&self, x: f64, i: usize) -> Option<P3> {
        self.at(x).map(|b| b.p[i])
    }

    /// Its parameters on that face.
    pub(super) fn contact_uv(&self, x: f64, i: usize) -> Option<P2> {
        self.at(x).map(|b| b.uv[i])
    }

    /// Followed beyond that end of a short edge, as far as the ball goes.
    pub(super) fn go_on(&mut self, end: usize, by: f64) {
        let l: f64 = self.grid.windows(2).map(|w| dist(self.edge(w[0].0).0, self.edge(w[1].0).0)).sum();
        if l > by || self.fade.is_some() || self.law.is_some() || self.taper.is_some() || self.grid.len() <= STEPS {
            return;
        }
        let x0 = self.own[end];
        let v = self.speed(x0);
        let h = ((self.own[1] - self.own[0]) / STEPS as f64).max(0.05 * self.size / v) * if end == 0 { -1.0 } else { 1.0 };
        let mut l = vec![(x0, self.grid[if end == 0 { 0 } else { self.grid.len() - 1 }].1)];
        while l.len() < 1000 && (l.len() - 1) as f64 * h.abs() * v < by {
            let (_, last) = l[l.len() - 1];
            let y = x0 + h * l.len() as f64;
            let Some(q) = self.ball(y, &last) else { break };
            l.push((y, q));
        }
        self.past[end] = l;
        self.seen.borrow_mut().clear();
    }

    /// The size as a length of the parameter at an end.
    pub(super) fn step(&self, end: usize) -> f64 {
        self.size / self.speed(self.own[end])
    }

    /// The section's point f (0 to 1) of the way from the first contact to the second.
    pub(super) fn point_at(&self, x: f64, f: f64) -> Option<P3> {
        self.at(x).map(|b| self.seen(&b, f))
    }

    /// A face's surface, continued.
    pub(super) fn host(&self, i: usize) -> &Surface {
        &self.s[i]
    }

    pub(super) fn size(&self) -> f64 {
        self.size
    }

    /// Where the ball's centre is at c, near an end.
    pub(super) fn standing(&self, end: usize, c: P3, tol: f64) -> Option<f64> {
        let range = self.own[1] - self.own[0];
        let h = 1e-6 * range;
        let mut x = self.own[end];
        for _ in 0..60 {
            let (p, a, b) = (self.centre(x)?, self.centre(x - h)?, self.centre(x + h)?);
            let d = mul(sub(b, a), 0.5 / h);
            let dx = dot(sub(c, p), d) / dot(d, d);
            if !dx.is_finite() || (x - self.own[end]).abs() > 2.0 * range {
                return None;
            }
            x += dx.clamp(-0.25 * range, 0.25 * range);
            if dx.abs() < 1e-14 * (range + x.abs()) {
                break;
            }
        }
        (dist(self.centre(x)?, c) < tol).then_some(x)
    }

    /// Whether something is left of the blend between its ends, on both sides.
    pub(super) fn apart(&self, lt: [[f64; 2]; 2]) -> R<()> {
        let range = self.own[1] - self.own[0];
        if lt.iter().any(|l| l[1] - l[0] < 1e-3 * range) { Err("blend: the ends of a blend meet".into()) } else { Ok(()) }
    }

    /// The blend as a surface, up to the walls at open ends.
    /// `walls`: at an open end the faces it runs up to, from the first host face to the second.
    pub(super) fn sweep(&self, tol: f64, walls: [&[Wall]; 2]) -> R<Sweep> {
        let none = "blend: no ball touches both faces of a curved edge";
        let (mut t, mut lt) = (self.t, [self.t; 2]);
        let mut cut = [None, None];
        let mut also = [Vec::new(), Vec::new()];
        let range = self.own[1] - self.own[0];
        for (k, wall) in walls.iter().enumerate() {
            if let Some(j) = &self.joint[k] {
                let [lo, hi] = j.span;
                let more = 0.02 * (hi - lo);
                t[k] = if k == 0 { lo - more } else { hi + more };
                (0..2).for_each(|i| lt[i][k] = j.lt[i]);
                continue;
            }
            let wall = match wall {
                [] => continue,
                [w] => |p: P3| w.on.at(p),
                _ => {
                    let (parts, row) = self.over(k, wall, tol)?;
                    let (lo, hi) = row.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, &x| (a.0.min(x), a.1.max(x)));
                    let more = 0.05 * (hi - lo);
                    t[k] = if k == 0 { lo - more } else { hi + more };
                    (lt[0][k], lt[1][k]) = (row[0], row[row.len() - 1]);
                    let mut parts = parts.into_iter();
                    cut[k] = parts.next();
                    also[k] = parts.collect();
                    continue;
                }
            };
            let h = 1e-6 * range;
            // Short edges go on by up to twice their length: the balls there hold by the faces alone, the
            // edge only says how they are counted.
            let newton = |f: f64, near: f64| {
                let v = |x: f64| self.at(x).map_or(f64::NAN, |b| wall(self.seen(&b, f)));
                let mut x = near;
                for _ in 0..50 {
                    let dx = v(x) * 2.0 * h / (v(x + h) - v(x - h));
                    if !dx.is_finite() || dx.abs() > range || (x - self.own[k]).abs() > 2.0 * range {
                        return f64::NAN;
                    }
                    x -= dx.clamp(-0.25 * range, 0.25 * range);
                    if dx.abs() < 1e-14 * (range + x.abs()) {
                        break;
                    }
                }
                if v(x).abs() < 1e-12 * self.scale.max(1.0) { x } else { f64::NAN }
            };
            // Where the edge nearly runs along the wall the steps leap over it: the nearest place then.
            let meet = |f: f64, near: f64| {
                let x = newton(f, near);
                if !x.is_nan() || crate::budget::env_on!("BZK_NO_FREE_WALL") {
                    return x;
                }
                let v = |x: f64| self.at(x).map(|b| wall(self.seen(&b, f)));
                root(&v, near, 0.02 * range, range).filter(|&x| v(x).is_some_and(|d| d.abs() < 1e-12 * self.scale.max(1.0))).unwrap_or(f64::NAN)
            };
            const M: usize = 32;
            let mut row = vec![meet(0.0, self.own[k])];
            for j in 1..=M {
                // (Where one does not reach the wall there is nothing to start the next one from.)
                if row[j - 1].is_nan() {
                    break;
                }
                row.push(meet(j as f64 / M as f64, row[j - 1]));
            }
            if row.iter().any(|x| x.is_nan()) {
                if dbg_on() {
                    let b = self.at(self.own[k]);
                    eprintln!("end {k} of {:?} at {:?}: {row:?}; there {:?}", self.own, self.edge(self.own[k]), b.map(|b| [0.0, 0.5, 1.0].map(|f| wall(self.seen(&b, f)))));
                }
                return Err("blend: a blend with a changing section does not reach the end's wall".into());
            }
            let (lo, hi) = row.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, &x| (a.0.min(x), a.1.max(x)));
            // The surface goes on a little past the outermost point.
            let more = 0.05 * (hi - lo);
            t[k] = if k == 0 { lo - more } else { hi + more };
            for i in 0..2 {
                lt[i][k] = row[i * M];
            }
            let on = |f: f64| {
                let x = meet(f, row[((f * M as f64).round().max(0.0) as usize).min(M)]);
                self.at(x).map_or([f64::NAN; 3], |b| self.seen(&b, f))
            };
            cut[k] = Some(if (self.law.is_some() || self.style != Style::Ball) && hi - lo < 1e-10 * range {
                // The section itself.
                shape::curve(&self.poles(&self.at(0.5 * (lo + hi)).ok_or(none)?), 0.0, 1.0)
            } else {
                sw::through(&on, tol)?
            });
        }
        self.apart(lt)?;
        // Outside the edge's own range nothing has been looked at yet.
        for (a, b) in [(t[0], self.own[0]), (self.own[1], t[1])] {
            if b - a > 1e-9 * range {
                self.advances(a, b)?;
            }
        }
        if let Some(w) = self.drawn(t, lt, &cut, &also) {
            return Ok(w);
        }
        // Along a straight edge both faces follow: no fit either.
        if let (Curve::Line { d, .. }, None, None, None, None, None, Style::Ball) = (&self.guide, &self.fade, &self.taper, &self.rim, &self.fan, &self.law, self.style) {
            let d = if self.fwd { *d } else { mul(*d, -1.0) };
            let at = |x: f64| self.at(x).map(|b| about::At { p: b.p, ball: self.fillet.then_some((b.m, b.q)) });
            if let Some(mut w) = about::along(&self.s, d, t, lt, &at, self.edge(0.5 * (t[0] + t[1])).0, tol) {
                w.cut = cut;
                w.also = also;
                for (k, wall) in walls.iter().enumerate() {
                    if let ([Wall { on: Level { s: Surface::Plane(ax), .. }, .. }], Some(c)) = (wall, &mut w.cut[k]) {
                        if let Some(q) = about::flat_cut(&w.surf, ax, w.ends[k][0], w.ends[k][1]) {
                            // The same as fitted.
                            if (0..=8).map(|j| c.0.at(c.1 + (c.2 - c.1) * j as f64 / 8.0)).all(|p| dist(q.0.at(q.0.project(p, Some(0.5 * (q.1 + q.2)))), p) < 10.0 * tol) {
                                *c = q;
                            }
                        }
                    }
                }
                return Ok(w);
            }
        }
        // Round one axis with both faces: no fit.
        if let (Curve::Circle { ax, .. }, None, None, None, None, None) = (&self.guide, &self.fade, &self.taper, &self.rim, &self.fan, &self.law) {
            let ax = if self.fwd { *ax } else { Ax { z: mul(ax.z, -1.0), y: mul(ax.y, -1.0), ..*ax } };
            let at = |x: f64| self.at(x).map(|b| about::At { p: b.p, ball: self.fillet.then_some((b.m, b.q)) });
            if let Some(mut w) = about::sweep(&self.s, &ax, t, lt, &at, self.edge(0.5 * (t[0] + t[1])).0, 10.0 * tol) {
                w.cut = cut;
                w.also = also;
                if self.style != Style::Ball {
                    // The section at the start, turned.
                    let b = self.at(t[0]).ok_or(none)?;
                    let c = shape::curve(&self.poles(&b), 0.0, 1.0).0;
                    w.surf = Surface::Revolution(Box::new(c), ax.o, ax.z);
                    let u = 0.5 * (w.t[0] + w.t[1]);
                    let m = self.at(0.5 * (t[0] + t[1])).ok_or(none)?;
                    w.rev = dot(w.surf.normal(u, 0.5), sub(w.surf.at(u, 0.5), m.m)) < 0.0;
                }
                return Ok(w);
            }
        }
        let count = self.at(0.5 * (t[0] + t[1])).map_or(2, |b| self.poles(&b).len());
        let kept: RefCell<HashMap<u64, Vec<[f64; 4]>>> = RefCell::new(HashMap::new());
        let row = |i: usize| {
            let kept = &kept;
            move |x: f64| kept.borrow_mut().entry(x.to_bits()).or_insert_with(|| self.at(x).map_or(vec![[f64::NAN; 4]; count], |b| self.poles(&b)))[i]
        };
        let rows: Vec<_> = (0..count).map(row).collect();
        let rows: Vec<&dyn Fn(f64) -> [f64; 4]> = rows.iter().map(|r| r as &dyn Fn(f64) -> [f64; 4]).collect();
        let knots: Vec<f64> = self.rim.iter().flat_map(|r| &r.1).map(|&x| if self.fwd { x } else { -x }).collect();
        let fitted = |tol: f64| fit(&rows, t, &knots, tol);
        // Wavy faces and edges (within what their file means by the same place) keep the sections from
        // settling to the last digit: as near as such a model's own edges lie to their faces, then.
        let mut r = fitted(tol);
        let mut off = 0.0;
        for more in [10.0, 100.0] {
            if r.is_err() && !crate::budget::env_on!("BZK_NO_WAVY_FIT") && more * tol < 1e-5 * self.scale.max(1.0) {
                r = fitted(more * tol);
                off = more * tol;
                if dbg_on() {
                    eprintln!("  a wavy section, to {:e}: {}", more * tol, r.is_ok());
                }
            }
        }
        let (p, k) = r?;
        // Of the ball's arc: the weight is the cosine of half its angle.
        let sharp = |b: &Ball| 0.5 * dist(sub(b.p[0], b.m), sub(b.m, b.p[1])) / b.q;
        if self.fillet && (p[1].iter().any(|x| !(x[3] > if self.style == Style::Ball { 0.2 } else { 1e-3 })) || self.style != Style::Ball && self.grid.iter().any(|b| !(sharp(&b.1) > 0.2))) {
            return Err("blend: the faces at a curved edge nearly fold back".into());
        }
        let mu: Vec<usize> = (0..k.len()).map(|j| if j == 0 || j + 1 == k.len() { 6 } else { 3 }).collect();
        let deg = p.len() - 1;
        let pw: Vec<[f64; 4]> = (0..p[0].len()).flat_map(|r| p.iter().map(move |q| q[r])).collect();
        let surf = Surface::Nurbs(Shared::new(NurbsS::new(Knots::from_mults(5, &k, &mu), shape::knots(count), pw, self.fillet && self.style != Style::Smooth, tol)));
        let tm = 0.5 * (t[0] + t[1]);
        let b = self.at(tm).ok_or(none)?;
        let inside = if self.fillet { sub(surf.at(tm, 0.5), b.m) } else { sub(self.edge(tm).0, surf.at(tm, 0.5)) };
        let rev = dot(surf.normal(tm, 0.5), inside) < 0.0;
        let line = |q: &[[f64; 4]]| {
            let q: Vec<P3> = q.iter().map(|x| [x[0], x[1], x[2]]).collect();
            Curve::Nurbs(Shared::new(Nurbs::new(5, &q, None, &k, &mu)))
        };
        let lines = [line(&p[0]), line(&p[deg])];
        let ends = [0, 1].map(|k| [lines[0].at(lt[0][k]), lines[1].at(lt[1][k])]);
        let mid = [self.at(self.t[0]).ok_or(none)?.m, self.at(self.t[1]).ok_or(none)?.m].map(|c| self.fillet.then_some(c));
        Ok(Sweep { lines, t, lt, cut, also, surf, rev, ends, mid, off })
    }

    /// The end over several walls one after another: the curve on each, and places on the run where the
    /// section's points, from contact to contact, reach the wall in their way.
    fn over(&self, end: usize, walls: &[Wall], tol: f64) -> R<(Vec<(Curve, f64, f64)>, Vec<f64>)> {
        const M: usize = 64;
        let none = "blend: a blend with a changing section does not reach the end's wall";
        let range = self.own[1] - self.own[0];
        let h = 1e-6 * range;
        let meet = |i: usize, f: f64, near: f64| {
            let v = |x: f64| self.at(x).map_or(f64::NAN, |b| walls[i].on.at(self.seen(&b, f)));
            let mut x = near;
            for _ in 0..50 {
                let dx = v(x) * 2.0 * h / (v(x + h) - v(x - h));
                if !dx.is_finite() || dx.abs() > range || (x - self.own[end]).abs() > 2.0 * range {
                    return f64::NAN;
                }
                x -= dx.clamp(-0.25 * range, 0.25 * range);
                if dx.abs() < 1e-14 * (range + x.abs()) {
                    break;
                }
            }
            if v(x).abs() < 1e-12 * self.scale.max(1.0) { x } else { f64::NAN }
        };
        // Along each wall from the side it lies on; it need not be met all the way.
        let n = walls.len();
        let rows: Vec<Vec<f64>> = (0..n).map(|i| {
            let mut r = vec![f64::NAN; M + 1];
            let mut near = self.own[end];
            for j in 0..=M {
                let j = if 2 * i < n { j } else { M - j };
                r[j] = meet(i, j as f64 / M as f64, near);
                near = if r[j].is_nan() { self.own[end] } else { r[j] };
            }
            r
        }).collect();
        if dbg_on() {
            rows.iter().for_each(|r| eprintln!("  end {end} over walls: {:?}", r.iter().step_by(4).collect::<Vec<_>>()));
        }
        // Where the edge to the next wall is passed, once. (The walls may be tangent to each other there.)
        let least = self.at(self.own[end]).map_or(1e-3, |b| (1e3 * tol / dist(b.p[0], b.p[1])).min(1e-3));
        let mut at = vec![0.0];
        for i in 0..n - 1 {
            let c = walls[i].next.as_ref().ok_or(none)?;
            let hint = std::cell::Cell::new(None);
            let side = |f: f64, x: f64| {
                let Some(b) = self.at(x) else { return f64::NAN };
                let p = self.seen(&b, f);
                let t = c.project(p, hint.get());
                hint.set(Some(t));
                let (q, d) = c.d1(t);
                let e = 1e-4 * self.size;
                let g = [0, 1, 2].map(|k| {
                    let mut w = [0.0; 3];
                    w[k] = e;
                    walls[i].on.at(add(q, w)) - walls[i].on.at(sub(q, w))
                });
                dot(sub(p, q), unit(cross(g, d)))
            };
            let gap: Vec<f64> = (0..=M).map(|j| side(j as f64 / M as f64, rows[i][j])).collect();
            let turns: Vec<usize> = (0..M).filter(|&j| (j + 1) as f64 > at[i] * M as f64 && gap[j] * gap[j + 1] <= 0.0).collect();
            let &[j] = &turns[..] else {
                if dbg_on() {
                    eprintln!("  the edge to the next wall is passed at {turns:?}: {gap:?}");
                }
                return Err(none.into());
            };
            let (mut lo, mut hi) = (j as f64 / M as f64, (j + 1) as f64 / M as f64);
            let mut x = rows[i][j];
            for _ in 0..60 {
                let m = 0.5 * (lo + hi);
                x = meet(i, m, x);
                let g = side(m, x);
                if g.is_nan() {
                    return Err(none.into());
                }
                if (g > 0.0) == (gap[j] > 0.0) { lo = m } else { hi = m }
            }
            // Not a piece too short to be an edge.
            if !(lo > at[i] + least && lo < 1.0 - least) {
                if dbg_on() {
                    eprintln!("  wall {i} from {} to {lo}", at[i]);
                }
                return Err("blend: the blend ends at a wall's corner".into());
            }
            at.push(lo);
        }
        at.push(1.0);
        let near = |i: usize, f: f64| rows[i][((f * M as f64).round().max(0.0) as usize).min(M)];
        let mut all = Vec::new();
        for i in 0..n {
            let (a, b) = (at[i], at[i + 1]);
            all.push(meet(i, a, near(i, a)));
            all.extend((0..=M).filter(|&j| j as f64 > a * M as f64 && (j as f64) < b * M as f64).map(|j| rows[i][j]));
            all.push(meet(i, b, near(i, b)));
        }
        if all.iter().any(|x| x.is_nan()) {
            return Err(none.into());
        }
        let mut out = Vec::new();
        for i in 0..n {
            let (a, b) = (at[i], at[i + 1]);
            let on = |x: f64| {
                let f = a + (b - a) * x;
                self.at(meet(i, f, near(i, f))).map_or([f64::NAN; 3], |c| self.seen(&c, f))
            };
            out.push(sw::through(&on, tol)?);
        }
        Ok((out, all))
    }

    /// Along a straight edge between flat faces all sections are alike, and their points run as the size does:
    /// a surface without a fit, and flat for a chamfer whose size changes evenly.
    fn drawn(&self, t: [f64; 2], lt: [[f64; 2]; 2], cut: &[Option<(Curve, f64, f64)>; 2], also: &[Vec<(Curve, f64, f64)>; 2]) -> Option<Sweep> {
        let ((law, _), Curve::Line { .. }) = (self.law.as_ref()?, &self.guide) else { return None };
        if self.fan.is_some() || self.s.iter().any(|s| !matches!(s, Surface::Plane(_))) {
            return None;
        }
        let x0 = self.own[0];
        let (o, d) = self.edge(x0);
        let (b, r0) = (self.at(x0)?, self.radius(x0));
        // Per size: where the poles lie from the edge.
        let w: Vec<(P3, f64)> = self.poles(&b).iter().map(|p| (mul(sub([p[0] / p[3], p[1] / p[3], p[2] / p[3]], o), 1.0 / r0), p[3])).collect();
        let c = law.moved();
        let r = |l: f64| c[0] + l * (c[1] + l * (c[2] + l * c[3]));
        let even = c[2..] == [0.0; 2];
        // Both contacts run equally fast; where they are straight their length is the parameter.
        let g = if even { (1.0 + c[1] * c[1] * dot(w[0].0, w[0].0)).sqrt() } else { 1.0 };
        let [a, z] = t.map(|t| t - x0);
        let deg = if even { 1 } else { 3 };
        // Bernstein coefficients over the part: from the values and slopes at its ends.
        let along = |v: P3| -> Vec<P3> {
            let at = |l: f64| madd(madd(o, d, l), v, r(l));
            let go = |l: f64| madd(d, v, c[1] + l * (2.0 * c[2] + 3.0 * l * c[3]));
            let h = (z - a) / 3.0;
            if even { vec![at(a), at(z)] } else { vec![at(a), madd(at(a), go(a), h), madd(at(z), go(z), -h), at(z)] }
        };
        let n = w.len();
        let rows: Vec<Vec<P3>> = w.iter().map(|w| along(w.0)).collect();
        let k = Knots::from_mults(deg, &[t[0] * g, t[1] * g], &[deg + 1; 2]);
        let lines = [0, n - 1].map(|j| {
            if even {
                let u = unit(sub(rows[j][1], rows[j][0]));
                Curve::Line { p: madd(rows[j][0], u, -t[0] * g), d: u }
            } else {
                Curve::Nurbs(Shared::new(Nurbs::new(deg, &rows[j], None, &[t[0], t[1]], &[deg + 1; 2])))
            }
        });
        let tm = 0.5 * (t[0] + t[1]);
        let mid = self.at(tm)?;
        let (surf, p) = if !self.fillet && even {
            let x = unit(sub(rows[1][0], rows[0][0]));
            let z = unit(cross(x, sub(rows[0][1], rows[0][0])));
            (Surface::Plane(Ax { o: rows[0][0], z, x, y: cross(z, x) }), [0.0; 2])
        } else {
            let pw: Vec<[f64; 4]> = (0..=deg).flat_map(|i| rows.iter().zip(&w).map(move |(r, w)| sw::hom(r[i], w.1))).collect();
            let conic = self.fillet && self.style != Style::Smooth;
            (Surface::Nurbs(Shared::new(NurbsS::new(k, shape::knots(n), pw, conic, 0.0))), [tm * g, 0.5])
        };
        let inside = if self.fillet { sub(surf.at(p[0], p[1]), mid.m) } else { sub(self.edge(tm).0, self.across(&mid, 0.5)) };
        let rev = dot(surf.normal(p[0], p[1]), inside) < 0.0;
        let ends = [0, 1].map(|k| [0, 1].map(|i| lines[i].at(lt[i][k] * g)));
        let mid = [self.at(self.t[0])?.m, self.at(self.t[1])?.m].map(|c| self.fillet.then_some(c));
        Some(Sweep { lines, t: t.map(|t| t * g), lt: lt.map(|l| l.map(|x| x * g)), cut: cut.clone(), also: also.clone(), surf, rev, ends, mid, off: 0.0 })
    }

    /// How far the contacts lie from the edge at most.
    pub(super) fn reach(&self) -> f64 {
        self.grid.iter().flat_map(|(x, b)| { let o = self.edge(*x).0; b.p.map(|p| dist(p, o)) }).fold(0.0, f64::max)
    }

    pub(super) fn own(&self) -> [f64; 2] {
        self.own
    }

    /// The same blend, going on beyond ends of its edge by the lengths `on`.
    pub(super) fn longer(&self, on: [Option<f64>; 2]) -> R<Free> {
        let bad = "blend: a blend does not go on beyond its edge";
        if self.fade.is_some() || self.taper.is_some() || self.law.is_some() || (0..2).any(|k| on[k].is_some() && self.t[k] != self.own[k]) {
            return Err(bad.into());
        }
        let said = |w: &str| {
            if dbg_on() {
                eprintln!("  beyond the edge by {on:?}: {w}");
            }
            bad.to_string()
        };
        let mut b = Free { grid: self.grid.clone(), seen: RefCell::new(HashMap::new()), ..self.clone() };
        let h = (self.own[1] - self.own[0]) / STEPS as f64;
        for k in 0..2 {
            let Some(on) = on[k] else { continue };
            let x = self.own[k];
            let by = on / len(self.guide.d1(self.turned(if self.fwd { x } else { -x })).1);
            let n = (by / h).ceil() as usize;
            if n > 20 * STEPS {
                return Err(said("too far"));
            }
            let to = if k == 0 { x - by } else { x + by };
            let at = if self.fwd { to } else { -to };
            // The guide only says how the sections are counted (the faces hold the edge itself): it
            // may go on as far as they do.
            for _ in 0..12 {
                let more = match &b.guide {
                    Curve::Nurbs(c) => { let (lo, hi) = c.kn.domain(); self.turned(at) == at && !(lo..=hi).contains(&at) }
                    _ => false,
                };
                if !more {
                    break;
                }
                if crate::budget::env_on!("BZK_NO_LONG_GUIDE") {
                    return Err(said("the edge ends"));
                }
                b.rim.get_or_insert_with(|| (Box::new(self.s.clone()), Vec::new()));
                b.guide = crate::gextend::curve(&b.guide, on);
            }
            if let Curve::Nurbs(c) = &b.guide {
                let (lo, hi) = c.kn.domain();
                if self.turned(at) == at && !(lo..=hi).contains(&at) {
                    return Err(said("the edge does not go on so far"));
                }
            }
            if k == 0 {
                b.grid.reverse();
            }
            for _ in 0..n {
                let (y, last) = b.grid[b.grid.len() - 1];
                let y = if k == 0 { y - h } else { y + h };
                let q = b.ball(y, &last).ok_or_else(|| said("no ball there"))?;
                if k == 0 { b.advances_from(y, y + h, [&q, &last])? } else { b.advances_from(y - h, y, [&last, &q])? }
                b.grid.push((y, q));
            }
            if k == 0 {
                b.grid.reverse();
            }
            b.t[k] = to;
        }
        Ok(b)
    }

    /// The point of the edge in the plane of the section at x.
    fn rim_at(&self, x: f64) -> Option<P3> {
        let (o, d) = self.plane(x);
        if self.rim.is_none() && self.fan.is_none() && !matches!(self.guide, Curve::Nurbs(_)) {
            return Some(o);
        }
        let b = self.at(x)?;
        // In a fan's plane from the corner of the faces' tangents, else from the edge.
        meeting(&self.s, if self.fan.is_some() { let c = self.corner(x, &b); madd(c, d, dot(sub(o, c), d)) } else { o }, d, b.uv, 1e-14 * self.scale)
    }

    /// The section at x. A round's lies in the plane of the circle in which the ball touches it, which stands
    /// across the ball's path: that meets the edge elsewhere than the plane across the edge does.
    pub(super) fn section(&self, x: f64) -> Option<super::tool::Section> {
        let b = self.at(x)?;
        let d = self.plane(x).1;
        if !self.fillet {
            return Some(super::tool::Section { p: b.p, e: self.rim_at(x)?, x, round: None, d });
        }
        let n = unit(cross(sub(b.p[0], b.m), sub(b.p[1], b.m)));
        let n = if dot(n, d) < 0.0 { mul(n, -1.0) } else { n };
        let range = self.own[1] - self.own[0];
        let f = |y: f64| self.rim_at(y).map(|p| dot(sub(p, b.m), n));
        let y = root(&f, x, 1e-2 * range, range)?;
        Some(super::tool::Section { p: b.p, e: self.rim_at(y)?, x: y, round: Some((b.m, b.q)), d: n })
    }

    /// The edge over t, forwards.
    pub(super) fn rim_curve(&self, t: [f64; 2], tol: f64) -> R<(Curve, f64, f64)> {
        let back = |ax: &Ax| if self.fwd { *ax } else { Ax { o: ax.o, z: mul(ax.z, -1.0), x: ax.x, y: mul(ax.y, -1.0) } };
        if self.rim.is_none() && self.fan.is_none() {
            match &self.guide {
                Curve::Line { p, d } => return Ok((Curve::Line { p: *p, d: if self.fwd { *d } else { mul(*d, -1.0) } }, t[0], t[1])),
                Curve::Circle { ax, r } => return Ok((Curve::Circle { ax: back(ax), r: *r }, t[0], t[1])),
                Curve::Ellipse { ax, a, b } => return Ok((Curve::Ellipse { ax: back(ax), a: *a, b: *b }, t[0], t[1])),
                Curve::Nurbs(_) => {}
            }
        }
        sw::through(&|x| self.rim_at(t[0] + (t[1] - t[0]) * x).unwrap_or([f64::NAN; 3]), tol)
    }

    /// How far a point of face i, near an end, lies from the contact line there, and whether between that
    /// line and the edge.
    pub(super) fn covers(&self, end: usize, i: usize, p: P3) -> Option<(f64, bool)> {
        let range = self.own[1] - self.own[0];
        let far = |x: f64| self.at(x).map_or(f64::INFINITY, |b| dist(b.p[i], p));
        const M: usize = 64;
        // On the run and as far beyond as the blend may go on.
        let reach = 2.0 * self.size / len(self.guide.d1(self.turned(if self.fwd { self.own[end] } else { -self.own[end] })).1);
        let (a, b) = if end == 0 { (self.own[0] - reach, self.own[0] + reach.min(range)) } else { (self.own[1] - reach.min(range), self.own[1] + reach) };
        let h = (b - a) / M as f64;
        let k = (0..=M).min_by(|&j, &k| far(a + h * j as f64).total_cmp(&far(a + h * k as f64)))?;
        let (mut lo, mut hi) = (a + h * (k as f64 - 1.0), a + h * (k as f64 + 1.0));
        for _ in 0..80 {
            let (x, y) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if far(x) < far(y) { hi = y } else { lo = x }
        }
        let x = 0.5 * (lo + hi);
        let (b, o) = (self.at(x)?, self.edge(x).0);
        let w = sub(b.p[i], o);
        // Nor one far off, where a side edge leads round to the other side.
        // Nor one on the edge's other side: the edge to it only leads away from the contact line.
        let to = dot(sub(p, o), w);
        let away = to < -1e-6 * dot(w, w) && !crate::budget::env_on!("BZK_NO_END_GROWN");
        Some((dist(b.p[i], p), !away && to < dot(w, w) && dist(p, o) < 1.5 * len(w)))
    }

    /// Whether p may lie in the corner taken away: between the faces and the blend.
    pub(super) fn holds(&self, p: P3) -> bool {
        let n = self.grid.len();
        // The plane across the edge that p lies in: nearest of those next to it.
        let on = |k: usize| if self.fan.is_some() { self.grid[k].1.c } else { self.edge(self.grid[k].0).0 };
        let k = (0..n).min_by(|&a, &b| dist(on(a), p).total_cmp(&dist(on(b), p))).unwrap();
        let h = (self.own[1] - self.own[0]) / STEPS as f64;
        let f = |x: f64| {
            let (o, d) = self.plane(x);
            dot(sub(p, o), d)
        };
        let (mut lo, mut hi) = (self.grid[k].0 - 2.0 * h, self.grid[k].0 + 2.0 * h);
        // Up to a mitre beyond the edge.
        for (end, x) in [(0, &mut lo), (1, &mut hi)] {
            let (Some(j), true) = (&self.joint[end], k == if end == 0 { 0 } else { n - 1 }) else { continue };
            let y = j.span[end];
            if (y - *x) * if end == 0 { -1.0 } else { 1.0 } > 0.0 {
                *x = y;
            }
            if f(*x) * if end == 0 { 1.0 } else { -1.0 } <= 0.0 {
                return false;
            }
        }
        // Beyond an open end of the edge, where the blend does not come to (off: BZK_NO_BLEND_PAST_END).
        if dist(on(0), on(n - 1)) > 1e-3 * self.size && !crate::budget::env_on!("BZK_NO_BLEND_PAST_END") {
            lo = if k == 0 && self.joint[0].is_none() { lo.min(self.t[0] - h) } else { lo };
            hi = if k == n - 1 && self.joint[1].is_none() { hi.max(self.t[1] + h) } else { hi };
            if k == 0 && f(lo) <= 0.0 || k == n - 1 && f(hi) >= 0.0 {
                return false;
            }
        }
        if f(lo) <= 0.0 || f(hi) >= 0.0 {
            return true;
        }
        for _ in 0..50 {
            let m = 0.5 * (lo + hi);
            if f(m) > 0.0 { lo = m } else { hi = m }
        }
        let x = 0.5 * (lo + hi);
        let past = |end: usize| self.joint[end].as_ref().map_or(self.t[end], |j| j.span[end]);
        if x < past(0).min(self.t[0]) - h || x > past(1).max(self.t[1]) + h {
            return false;
        }
        let Some(b) = self.at(x) else { return true };
        let m = 0.02 * self.size;
        let apart = (0..2).any(|i| match self.foot(i, p, b.uv[i]) {
            Some(q) => q.3 > m,
            None => false,
        });
        let o = self.corner(x, &b);
        let mid = mul(add(b.p[0], b.p[1]), 0.5);
        let past = dot(sub(p, mid), unit(sub(o, mid))) < -m;
        // Seen from the corner nothing of it lies beyond a contact. Between faces that hardly turn the rest here
        // does not tell (off: BZK_NO_BLEND_BEYOND_CONTACT).
        let beyond = b.p.iter().any(|&c| {
            let w = sub(c, o);
            dot(sub(p, c), w) > 1e-6 * dot(w, w)
        }) && !crate::budget::env_on!("BZK_NO_BLEND_BEYOND_CONTACT");
        !(apart || past || beyond || (self.fillet && self.style == Style::Ball && dist(p, b.c) < self.radius(x) - m) || dist(p, o) > 2.0 * dist(b.p[0], o).max(dist(b.p[1], o)))
    }
}

/// A face at the end of a run, and its edge with the next one there.
pub(super) struct Wall {
    pub(super) on: Level,
    pub(super) next: Option<Curve>,
}

/// Where two surfaces meet in the plane through o across d, near o.
fn meeting(s: &[Surface; 2], o: P3, d: P3, uv: [P2; 2], eps: f64) -> Option<P3> {
    let (mut p, mut uv) = (o, uv);
    for k in 0..40 {
        let f = [0, 1].map(|i| {
            uv[i] = foot(&s[i], p, Some(uv[i]));
            let n = unit(s[i].normal(uv[i][0], uv[i][1]));
            (n, dot(sub(p, s[i].at(uv[i][0], uv[i][1])), n))
        });
        let q = solve3([f[0].0, f[1].0, d], [-f[0].1, -f[1].1, -dot(sub(p, o), d)])?;
        p = add(p, q);
        if len(q) < eps || (k > 6 && len(q) < 100.0 * eps) {
            return Some(p);
        }
    }
    None
}

/// A smoother curve with far fewer knots within `tol` of a spline, over the same parameters and with the same
/// ends and directions there; and its knots. The knots of a section curve carry its rounding: a blend
/// that follows it needs as many.
fn smooth(c: &Curve, tol: f64) -> Option<(Curve, Vec<f64>)> {
    let Curve::Nurbs(n) = c else { return None };
    let old = n.kn.k.windows(2).filter(|w| w[1] > w[0]).count();
    if old < 24 || crate::budget::env_on!("BZK_NO_BLEND_SMOOTH") {
        return None;
    }
    let (a, b) = n.kn.domain();
    let closed = dist(c.at(a), c.at(b)) < 1e-9 * (1.0 + len(c.at(a)));
    let d1 = |x: f64| c.d1(if closed { a + (x - a).rem_euclid(b - a) } else { x }).1;
    let node = |x: f64, h: f64| {
        let e = 0.05 * h;
        let (l, r) = if closed { (x - e, x + e) } else { ((x - e).max(a), (x + e).min(b)) };
        let (p, d) = c.d1(x);
        (p, d, mul(sub(d1(r), d1(l)), 1.0 / (r - l)))
    };
    let mut x: Vec<f64> = (0..=8).map(|k| if k == 8 { b } else { a + (b - a) * k as f64 / 8.0 }).collect();
    loop {
        let m = x.len();
        if 3 * m > old {
            return None;
        }
        let v: Vec<(P3, P3, P3)> = (0..m).map(|k| node(x[k], (x[(k + 1).min(m - 1)] - x[k.max(1) - 1]).min(if k > 0 && k + 1 < m { 2.0 * (x[k + 1] - x[k]).min(x[k] - x[k - 1]) } else { f64::INFINITY }))).collect();
        let mut q = vec![v[0].0];
        let mut open = vec![false; m - 1];
        for k in 0..m - 1 {
            let h = x[k + 1] - x[k];
            let to = |j: usize, h: f64| (madd(v[j].0, v[j].1, h / 5.0), madd(madd(v[j].0, v[j].1, 0.4 * h), v[j].2, h * h / 20.0));
            let ((b1, b2), (b4, b3)) = (to(k, h), to(k + 1, -h));
            let bs = [v[k].0, b1, b2, b3, b4, v[k + 1].0];
            for s in [0.25, 0.5, 0.75] {
                let w = [1.0, 5.0, 10.0, 10.0, 5.0, 1.0];
                let p = (0..6).fold([0.0; 3], |p, j| madd(p, bs[j], w[j] * f64::powi(s, j as i32) * f64::powi(1.0 - s, 5 - j as i32)));
                open[k] |= !(dist(p, c.at(x[k] + h * s)) < tol);
            }
            if k == 0 {
                q.push(b1);
            }
            q.extend([b2, b3]);
            q.push(if k + 2 < m { madd(b3, sub(b4, b3), (x[k + 2] - x[k]) / h) } else { b4 });
        }
        q.push(v[m - 1].0);
        if open.iter().all(|x| !x) {
            let mu: Vec<usize> = (0..m).map(|j| if j == 0 || j + 1 == m { 6 } else { 3 }).collect();
            return Some((Curve::Nurbs(Shared::new(Nurbs::new(5, &q, None, &x, &mu))), x));
        }
        x = (0..m - 1).flat_map(|k| if open[k] { vec![x[k], 0.5 * (x[k] + x[k + 1])] } else { vec![x[k]] }).chain([b]).collect();
    }
}

/// Fits several homogeneous curves by quintics on common spans, two derivatives from the curves, each span halved
/// until its middle and quarter points lie within `tol`: the poles and the knots. The first spans end `at`
/// the places where the curves are less smooth.
fn fit(f: &[&dyn Fn(f64) -> [f64; 4]], t: [f64; 2], at: &[f64], tol: f64) -> R<(Vec<Vec<[f64; 4]>>, Vec<f64>)> {
    let range = t[1] - t[0];
    let der = |f: &dyn Fn(f64) -> [f64; 4], x: f64, m: [f64; 4], h: f64| {
        let e = 1e-2 * h;
        let (a, b, c, d) = (f(x - 2.0 * e), f(x - e), f(x + e), f(x + 2.0 * e));
        [
            [0, 1, 2, 3].map(|i| (a[i] - 8.0 * b[i] + 8.0 * c[i] - d[i]) / (12.0 * e)),
            [0, 1, 2, 3].map(|i| (16.0 * (b[i] + c[i]) - a[i] - d[i] - 30.0 * m[i]) / (12.0 * e * e)),
        ]
    };
    let mut x: Vec<f64> = vec![t[0]];
    for y in at.iter().copied().filter(|y| y - t[0] > 1e-3 * range && t[1] - y > 1e-3 * range) {
        x.push(y);
    }
    x.push(t[1]);
    x.sort_by(f64::total_cmp);
    while x.len() < 5 {
        x = x.windows(2).flat_map(|w| [w[0], 0.5 * (w[0] + w[1])]).chain([t[1]]).collect();
    }
    loop {
        let n = x.len();
        let mut p: Vec<Vec<[f64; 4]>> = Vec::new();
        let mut open = vec![false; n - 1];
        for g in f {
            let v: Vec<[f64; 4]> = x.iter().map(|&x| g(x)).collect();
            let d: Vec<[[f64; 4]; 2]> = (0..n).map(|k| der(g, x[k], v[k], (x[(k + 1).min(n - 1)] - x[k.max(1) - 1]).min(if k > 0 && k + 1 < n { (x[k] - x[k - 1]).min(x[k + 1] - x[k]) } else { f64::INFINITY }))).collect();
            let mut q = vec![v[0]];
            for k in 0..n - 1 {
                let h = x[k + 1] - x[k];
                let to = |j: usize, h: f64| [[0, 1, 2, 3].map(|i| v[j][i] + d[j][0][i] * h / 5.0), [0, 1, 2, 3].map(|i| v[j][i] + d[j][0][i] * h * 0.4 + d[j][1][i] * h * h / 20.0)];
                let ([b1, b2], [b4, b3]) = (to(k, h), to(k + 1, -h));
                let bs = [v[k], b1, b2, b3, b4, v[k + 1]];
                for s in [0.25, 0.5, 0.75] {
                    let r = 1.0 - s;
                    let a = [0, 1, 2, 3].map(|i| (0..6).map(|j| [1.0, 5.0, 10.0, 10.0, 5.0, 1.0][j] * f64::powi(s, j as i32) * f64::powi(r, 5 - j as i32) * bs[j][i]).sum::<f64>());
                    let w = g(x[k] + h * s);
                    let e = len([0, 1, 2].map(|i| a[i] / a[3] - w[i] / w[3])).max((a[3] - w[3]).abs());
                    if !e.is_finite() {
                        if dbg_on() {
                            eprintln!("  no value near {} in {t:?}, {n} knots", x[k] + h * s);
                        }
                        return Err("blend: the changing section does not converge".into());
                    }
                    open[k] |= e > tol;
                }
                // Two smooth derivatives at the knots: each span has its two middle poles, each knot one
                // more on the line through the poles next to it.
                if k == 0 {
                    q.push(b1);
                }
                q.extend([b2, b3]);
                q.push(if k + 2 < n { let t = (x[k + 2] - x[k]) / h; [0, 1, 2, 3].map(|i| b3[i] + t * (b4[i] - b3[i])) } else { b4 });
            }
            q.push(v[n - 1]);
            p.push(q);
        }
        if open.iter().all(|x| !x) {
            return Ok((p, x));
        }
        let mut y = vec![x[0]];
        for k in 0..n - 1 {
            if open[k] {
                if x[k + 1] - x[k] < 1e-6 * range || n > 2000 {
                    if dbg_on() {
                        eprintln!("  no fit near {} in {t:?}, {n} knots", x[k]);
                    }
                    return Err("blend: the changing section does not converge".into());
                }
                y.push(0.5 * (x[k] + x[k + 1]));
            }
            y.push(x[k + 1]);
        }
        x = y;
    }
}

/// How far p lies beside a curve, in the surface with normal n there.
fn beside(side: &Curve, near: f64, p: P3, n: P3) -> f64 {
    let t = side.project(p, Some(near));
    let (q, d) = side.d1(t);
    dot(sub(p, q), unit(cross(n, d)))
}

/// A root of f near x, searched for in growing steps on both sides.
fn root(f: &dyn Fn(f64) -> Option<f64>, x: f64, step: f64, reach: f64) -> Option<f64> {
    let f0 = f(x)?;
    if f0 == 0.0 {
        return Some(x);
    }
    let (mut a, mut b) = ((x, f0), (x, f0));
    let mut h = step;
    while h <= reach {
        for (side, e) in [(1.0, &mut a), (-1.0, &mut b)] {
            let y = x + side * h;
            let Some(fy) = f(y) else { continue };
            if fy * e.1 <= 0.0 {
                let (mut lo, mut hi) = (e.0, y);
                for _ in 0..100 {
                    let m = 0.5 * (lo + hi);
                    if m == lo || m == hi {
                        break;
                    }
                    if f(m)? * f0 > 0.0 { lo = m } else { hi = m }
                }
                return Some(0.5 * (lo + hi));
            }
            *e = (y, fy);
        }
        if h == reach {
            break;
        }
        h = (1.5 * h).min(reach);
    }
    None
}

/// The seam of a face that ends at v.
pub(super) fn seam_at(g: &GBrep, live: &[bool], v: usize, f: usize) -> Option<usize> {
    at_vertex(g, live, v).into_iter().find(|&x| uses_of(g, x).iter().filter(|u| u.0 == f).count() == 2)
}

impl Ctx {
    /// Joints beside segments of this kind: the parameter where both blends hand over.
    pub(super) fn hand_over(&self, run: &mut [Seg], k: usize, j: usize) -> R<()> {
        if run[k].mitre[1] {
            // Up to their crease (crease.rs).
            if !crease::on() {
                return Err("blend: a mitre at a curved edge".into());
            }
            if !self.nearly_smooth(&run[k], &run[j]) {
                return Ok(());
            }
            // A turn too slight for one: the sections there differ by hardly anything.
            (run[k].mitre[1], run[j].mitre[0]) = (false, false);
            (run[k].loose[1], run[j].loose[0]) = (true, true);
        }
        let g = &self.g;
        let live = live_edges(g);
        let v = run[k].v[1];
        // The edges between the faces on either side, as curves near v.
        let mut sides: Vec<(usize, Curve, f64)> = Vec::new();
        for i in 0..2 {
            if run[k].f[i] != run[j].f[i] {
                let ed = &g.edges[Self::side_edge(g, &live, v, run[k].f[i], run[j].f[i])?];
                let c = ed.curve.as_ref().ok_or("blend: a side edge has no curve")?;
                sides.push((i, crate::gextend::curve(c, self.size), if ed.v0 == v { ed.t0 } else { ed.t1 }));
            }
        }
        if !self.fillet {
            sides.clear();
        }
        // Within one face its seam may end there: the contact goes over it on the seam itself.
        // A chamfer's sections stand across the edge there, and go over it beside the vertex (`between`).
        let seams = if self.fillet || unparted() { 0..2 } else { 0..0 };
        for i in seams.filter(|&i| run[k].f[i] == run[j].f[i] && !crate::budget::env_on!("BZK_NO_BLEND_SEAM")) {
            if let Some((ed, Some(c))) = seam_at(g, &live, v, run[k].f[i]).map(|x| (&g.edges[x], &g.edges[x].curve)) {
                sides.push((i, crate::gextend::curve(c, self.size), if ed.v0 == v { ed.t0 } else { ed.t1 }));
            }
        }
        if !self.fillet && sides.is_empty() {
            // The sections stand across the edges at their common vertex.
            return Ok(());
        }
        let bad = "blend: a joint does not lie on the edge between its faces";
        let was = [&run[k], &run[j]].map(|s| s.free.as_ref().map(|b| b.t));
        for (q, end) in [(k, 1), (j, 0)] {
            let s = &run[q];
            if let Some(b) = &s.free {
                let mut x = b.t[end];
                for (n, (i, c, near)) in sides.iter().enumerate() {
                    let y = b.crossing(end, *i, c, *near).ok_or_else(|| {
                        if dbg_on() {
                            let h = 1e-3 * (b.own[1] - b.own[0]);
                            eprintln!("no crossing at the end {end} of edge {}, side {i} with {} near {near}: {:?}", s.e, kind_c(c), [-900.0, -600.0, -400.0, -200.0, -100.0, -30.0, 0.0, 30.0, 100.0, 200.0, 400.0, 600.0].map(|k| b.off(b.t[end] + k * h, *i, c, *near)));
                        }
                        bad
                    })?;
                    if n > 0 && dist(b.edge(x).0, b.edge(y).0) > 10.0 * self.tol {
                        return Err("blend: the two sides of a run change faces at different places".into());
                    }
                    x = y;
                }
                run[q].free.as_mut().unwrap().t[end] = x;
            }
        }
        // Side faces that go over smoothly at the vertex but part below it, as those of a loft from a square to a
        // circle: the two balls that touch the edge between them are not the same, and the blends meet in a
        // crease (off: BZK_NO_BLEND_OPENING).
        let other: Vec<usize> = (0..2).filter(|&i| run[k].f[i] != run[j].f[i]).collect();
        if let (Some(a), Some(b), &[i], [Some(ta), Some(tb)]) = (&run[k].free, &run[j].free, &other[..], was) {
            let plain = |s: &Seg| s.law.is_none() && !s.styled() && s.rim.is_none() && !s.part;
            if crease::on() && self.fillet && plain(&run[k]) && plain(&run[j]) && !crate::budget::env_on!("BZK_NO_BLEND_OPENING") {
                let apart = a.contact(a.t[1], 1 - i).zip(b.contact(b.t[0], 1 - i)).map_or(0.0, |(p, q)| dist(p, q));
                if apart > 100.0 * self.tol && at_vertex(g, &live, v).len() == 3 {
                    run[k].free.as_mut().unwrap().t = ta;
                    run[j].free.as_mut().unwrap().t = tb;
                    (run[k].mitre[1], run[j].mitre[0]) = (true, true);
                    return Ok(());
                }
            }
        }
        // Constant sections up to the same ball.
        for (q, end, o, oe) in [(k, 1, j, 0), (j, 0, k, 1)] {
            if run[q].free.is_some() {
                continue;
            }
            if run[q].sweep.is_some() {
                continue;
            }
            let b = run[o].free.as_ref().unwrap();
            let c = b.centre(b.t[oe]).ok_or(bad)?;
            run[q].span[end] = run[q].coords(c).0;
        }
        Ok(())
    }

    /// Between two chamfers at a smooth edge between their faces on one side, or a face's seam, that does not
    /// stand across the blended edge: from where the contact goes over it to the common vertex the one edge
    /// goes with the other's face. That piece, and whether it comes from the first one's edge.
    pub(super) fn between(&self, run: &mut [Seg], k: usize, j: usize) -> R<Option<(Seg, bool)>> {
        let (Some(a), Some(b)) = (run[k].free.clone(), run[j].free.clone()) else { return Ok(None) };
        let other: Vec<usize> = (0..2).filter(|&i| run[k].f[i] != run[j].f[i]).collect();
        let g = &self.g;
        let v = run[k].v[1];
        let live = live_edges(g);
        let (i, x) = match other[..] {
            [i] => (i, Self::side_edge(g, &live, v, run[k].f[i], run[j].f[i])?),
            [] if k != j && !unparted() => {
                let seams: Vec<(usize, usize)> = (0..2).filter_map(|i| Some((i, seam_at(g, &live, v, run[k].f[i])?))).collect();
                let &[x] = &seams[..] else { return Ok(None) };
                x
            }
            _ => return Ok(None),
        };
        let ed = &g.edges[x];
        let c = crate::gextend::curve(ed.curve.as_ref().ok_or("blend: a side edge has no curve")?, self.size);
        let near = if ed.v0 == v { ed.t0 } else { ed.t1 };
        for (one, two, q, w, end) in [(&a, &b, k, j, 1), (&b, &a, j, k, 0)] {
            let range = one.own[1] - one.own[0];
            let x = root(&|x| one.off(x, i, &c, near), one.own[end], 1e-3 * range, 0.98 * range);
            if dbg_on() {
                eprintln!("  between v{v} from its end {end}: {x:?} in {:?}, {:?}", one.own, x.map(|x| one.onto(x, end, i, two).is_some()));
            }
            let Some(x) = x else { continue };
            let short = if end == 1 { one.own[1] - x } else { x - one.own[0] };
            if short <= 0.0 || dist(one.edge(x).0, one.edge(one.own[end]).0) < 10.0 * self.tol {
                continue;
            }
            let Some(p) = one.onto(x, end, i, two) else { continue };
            run[q].free.as_mut().unwrap().t[end] = x;
            let mut s = run[w].clone();
            (s.part, s.v, s.free, s.mitre, s.fade) = (true, [v; 2], Some(Box::new(p)), [false; 2], None);
            return Ok(Some((s, end == 1)));
        }
        Ok(None)
    }

    /// The surfaces of the segments of this kind, those at open ends up to the face there.
    pub(super) fn bend(&self, mut run: Vec<Seg>, closed: bool) -> R<Vec<Seg>> {
        let n = run.len();
        self.creases(&mut run, closed)?;
        for k in 0..n {
            if run[k].free.is_none() {
                continue;
            }
            let mut walls = [Vec::new(), Vec::new()];
            for end in 0..2 {
                if closed || [k == 0, k + 1 == n][end] == false || run[k].fade == Some(end) {
                    continue;
                }
                if self.corners.iter().any(|c| c.v == run[k].v[end]) {
                    // Up to the ball that stands there (`settle`), or to the flat corner of chamfers.
                    walls[end].extend(self.corner_plane(&run[k], end).map(|s| Wall { on: Level::new(&s, self.size), next: None }));
                    continue;
                }
                walls[end] = self.fan(&run[k], end)?.walls(&self.g, self.size);
            }
            let w = run[k].free.as_ref().unwrap().sweep(0.1 * self.tol, [&walls[0], &walls[1]])?;
            run[k].sweep = Some(Box::new(w));
        }
        Ok(run)
    }
}

/// A point with its feet's parameters on two surfaces: a wavy surface has several feet for a point.
type At = (P3, [Option<P2>; 2]);

/// Two surfaces that meet, one or both moved.
struct Pair {
    sf: [Level; 2],
    scale: f64,
}

impl Pair {
    /// The point in the plane through o across d that lies `off` from the two surfaces, from a guess.
    fn solve(&self, o: P3, d: P3, from: At, off: [f64; 2]) -> Option<At> {
        let (sf, scale) = (&self.sf, self.scale);
        let h = 1e-6 * scale;
        let slope = |f: &Level, p: P3| {
            [0, 1, 2].map(|k| {
                let mut d = [0.0; 3];
                d[k] = h;
                (f.at(add(p, d)) - f.at(sub(p, d))) / (2.0 * h)
            })
        };
        let mut p = from.0;
        (0..2).for_each(|i| sf[i].near.set(from.1[i]));
        let done = |p: P3| Some((p, [sf[0].near.get(), sf[1].near.get()]));
        for _ in 0..40 {
            let n = [slope(&sf[0], p), slope(&sf[1], p)];
            if !(len(cross(n[0], n[1])) > 1e-3) {
                return None;
            }
            let q = solve3([n[0], n[1], d], [off[0] - sf[0].at(p), off[1] - sf[1].at(p), -dot(sub(p, o), d)])?;
            p = add(p, q);
            if len(q) < 1e-13 * scale {
                return done(p);
            }
        }
        let left = [0, 1].map(|i| (sf[i].at(p) - off[i]).abs());
        if left[0].max(left[1]) < 1e-11 * scale { done(p) } else { None }
    }

    /// The point o of the edge before the move, carried to where the surfaces meet now: they come back from
    /// o in steps.
    fn carried(&self, o: P3, d: P3, uv: [Option<P2>; 2]) -> Option<At> {
        (0..2).for_each(|i| self.sf[i].near.set(uv[i]));
        let off = [self.sf[0].at(o), self.sf[1].at(o)];
        let mut p = Some((o, uv));
        for k in 1..=16 {
            let r = 1.0 - k as f64 / 16.0;
            let q = p.and_then(|p| self.solve(o, d, p, off.map(|x| r * x)));
            if dbg_on() && q.is_none() && p.is_some() {
                eprintln!("  lost in step {k} after {p:?}, domains {:?} {:?}", self.sf[0].s.domain(), self.sf[1].s.domain());
            }
            p = q;
        }
        if dbg_on() {
            eprintln!("  a moved edge at {o:?}: off {off:?}, now {:?}", p.map(|p| p.0));
        }
        p
    }
}

/// The point o of an edge between two faces' surfaces after they moved, in the plane across the edge.
pub(crate) fn carried(s: [&Surface; 2], o: P3, d: P3, uv: [Option<P2>; 2], by: f64, scale: f64) -> Option<P3> {
    Pair { sf: s.map(|s| Level::new(s, by)), scale }.carried(o, d, uv).map(|p| p.0)
}

/// The curve in which two faces' surfaces meet after a face has moved, from ends[0] to ends[1], next to the old
/// edge c over t: in planes across the old edge, each point found from its neighbour's, and fitted
/// where the edge needs it. The old edge's points are off the moved surface by what it moved; where
/// Newton steps do not bridge that at once, the surface comes back in steps. `near`: the old edge's
/// parameters on the two surfaces.
#[allow(clippy::too_many_arguments)]
pub(crate) fn traced(s: [&Surface; 2], c: &Curve, t: [f64; 2], near: &dyn Fn(f64) -> [Option<P2>; 2], ends: [P3; 2], by: f64, tol: f64, scale: f64) -> R<(Curve, f64, f64)> {
    let gone = "blend: a moved edge does not solve";
    let sf = s.map(|s| Level::new(s, by));
    let (lo, hi) = c.domain();
    let guide = |x: f64| {
        let y = if c.period().is_some() { x } else { x.clamp(lo, hi) };
        let (p, d) = c.d1(y);
        (madd(p, d, x - y), unit(d))
    };
    let pair = Pair { sf, scale };
    let solve = |x: f64, from: At, off: [f64; 2]| {
        let (o, d) = guide(x);
        pair.solve(o, d, from, off)
    };
    let ta = [0, 1].map(|i| {
        let mut x = c.project(ends[i], Some(t[i]));
        // Past a spline's end the edge goes on straight.
        let (o, d) = c.d1(x);
        if c.period().is_none() && (x <= lo || x >= hi) {
            x += dot(sub(ends[i], o), d) / dot(d, d);
        }
        x
    });
    if !((ta[1] - ta[0]) * (t[1] - t[0]) > 0.0) {
        return Err("blend: a moved edge turns round".into());
    }
    let n = 128;
    let at = |k: usize| ta[0] + (ta[1] - ta[0]) * k as f64 / n as f64;
    let mid = {
        let (o, d) = guide(at(n / 2));
        pair.carried(o, d, near(at(n / 2))).ok_or(gone)?
    };
    let mut grid = vec![mid; n + 1];
    let step = |grid: &mut Vec<At>, k: usize, j: usize| -> R<()> {
        let from = (add(grid[j].0, sub(guide(at(k)).0, guide(at(j)).0)), grid[j].1);
        grid[k] = solve(at(k), from, [0.0; 2]).ok_or_else(|| {
            if dbg_on() {
                eprintln!("  no point of a moved edge {k} of {n} near {from:?}, off {:?}", [0, 1].map(|i| pair.sf[i].at(from.0)));
            }
            gone
        })?;
        // On the way the old edge goes.
        if !(dot(sub(grid[k].0, grid[j].0), sub(guide(at(k)).0, guide(at(j)).0)) > 0.0) {
            return Err("blend: a moved edge turns round".into());
        }
        Ok(())
    };
    for k in n / 2 + 1..=n {
        step(&mut grid, k, k - 1)?;
    }
    for k in (0..n / 2).rev() {
        step(&mut grid, k, k + 1)?;
    }
    if dbg_on() {
        eprintln!("  traced over {ta:?} to {:?} and {:?}, ends {ends:?}", grid[0].0, grid[n].0);
    }
    if dist(grid[0].0, ends[0]).max(dist(grid[n].0, ends[1])) > 10.0 * tol {
        return Err("blend: a moved edge misses its corners".into());
    }
    // Forwards in x: 0 at the first end, 1 at the last.
    let inner = |x: f64| -> [f64; 4] {
        let k = ((x * n as f64).round().max(0.0) as usize).min(n);
        let y = ta[0] + (ta[1] - ta[0]) * x;
        solve(y, (add(grid[k].0, sub(guide(y).0, guide(at(k)).0)), grid[k].1), [0.0; 2]).map_or_else(
            || {
                if dbg_on() {
                    eprintln!("  no point of a moved edge at {x} near {:?}", grid[k]);
                }
                [f64::NAN; 4]
            },
            |p| sw::hom(p.0, 1.0),
        )
    };
    // The faces may end where the edge does: past its ends by the cubic of four points before.
    let on = |x: f64| {
        let end = if x < 0.0 { 0.0 } else if x > 1.0 { 1.0 } else { return inner(x) };
        let e = x - end;
        let (a, b, c, d) = (inner(end), inner(end - e), inner(end - 2.0 * e), inner(end - 3.0 * e));
        [0, 1, 2, 3].map(|i| 4.0 * a[i] - 6.0 * b[i] + 4.0 * c[i] - d[i])
    };
    let (p, k) = fit(&[&on], [0.0, 1.0], &[], tol)?;
    let q: Vec<P3> = p[0].iter().map(|x| [x[0], x[1], x[2]]).collect();
    let mu: Vec<usize> = (0..k.len()).map(|j| if j == 0 || j + 1 == k.len() { 6 } else { 3 }).collect();
    Ok((Curve::Nurbs(Shared::new(Nurbs::new(5, &q, None, &k, &mu))), 0.0, 1.0))
}
