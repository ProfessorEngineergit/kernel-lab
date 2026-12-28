//! An outline carried along a planar path, keeping its angle to it. The path's plane stays, so the
//! frame turns about its normal only: along a line the outline is pushed, along an arc turned about
//! the arc's axis (both exact), along an ellipse or cubic it runs on a fitted track. Two lines that
//! meet at an angle meet in the plane halfway between them (a mitre): there the pushed outline
//! before the corner and the one behind it have the same section.

use super::build::*;
use super::check::{finish, Expect, OFF};
use super::seg::*;
use super::track::Track;
use super::turn::{self, on_track, Axis, Step};
use super::{chain, Outline, Profile};
use crate::gbrep::GBrep;
use crate::geom::*;
use std::f64::consts::PI;

/// How far a line's end may lie from the section of the curve it meets.
const SLANT: f64 = 1e-5;
const SHARP: &str = "sweep: the path bends more sharply than the outline's reach";

/// The outline pushed by the vector v.
pub(crate) fn straight(s: &Outline, v: P3) -> R<GBrep> {
    let h = dot(s.ax.z, v);
    if !(h.abs() > 1e-3 * len(v)) || !(h.abs() > 10.0 * TOL) {
        return Err("the outline moves within its own plane".into());
    }
    let s = if h < 0.0 { s.flipped() } else { s.clone() };
    let d = unit(v);
    let m = Motion { pt: &|p| add(p, v), dir: &|d| d };
    let mut shapes = Vec::new();
    for sh in &s.shapes {
        let mut strips = Vec::new();
        for l in sh {
            let end: Vec<Piece> = l.iter().map(|p| p.moved(&m)).collect();
            let (rails, walls) = pushed(l, l, &end, &vec![0.0; l.len()], &vec![0.0; l.len()], d)?;
            strips.push(Strip { sec: vec![l.clone(), end], rail: vec![rails], wall: vec![walls], ..Default::default() });
        }
        shapes.push(strips);
    }
    let start = Ax { o: s.ax.o, z: mul(s.ax.z, -1.0), x: s.ax.x, y: mul(s.ax.y, -1.0) };
    let g = assemble(&shapes, Some([start, s.ax.moved(&m)]))?;
    finish(g, Expect { volume: Some(h.abs() * s.moments()[0]), apart: true, off: OFF })
}

/// Where the piece, pushed along d, meets the plane through o with normal n: a piece again, and
/// the shift s of its parameter (its own = the piece's - s).
pub(crate) fn onto(p: &Piece, d: P3, o: P3, n: P3) -> R<(Piece, f64)> {
    let k = 1.0 / dot(d, n);
    let pt = |q: P3| madd(q, d, dot(sub(o, q), n) * k);
    let vc = |q: P3| madd(q, d, -dot(q, n) * k);
    if let Some((c, a, b)) = conic_parts(&p.c) {
        if len(cross(p.c.d1(0.0).1, n)) > 0.0 && dot(a, n).abs().max(dot(b, n).abs()) <= 1e-12 * len(a) {
            // Already parallel to that plane: the curve moves as it is.
            let v = sub(pt(c), c);
            return Ok((p.moved(&Motion { pt: &|q| add(q, v), dir: &|q| q }), 0.0));
        }
        let (c, s) = conic(pt(c), vc(a), vc(b))?;
        return Ok((Piece { c, t0: p.t0 - s, t1: p.t1 - s }, s));
    }
    Ok(match poles(&p.c) {
        Some(q) => (Piece { c: cubic([pt(q[0]), pt(q[1]), pt(q[2]), pt(q[3])]), t0: p.t0, t1: p.t1 }, 0.0),
        None => (Piece::line(pt(p.a()), pt(p.b())), 0.0),
    })
}

/// Rails and walls of a loop pushed along the unit vector d. `base` is the loop as it is carried,
/// `sec` and `end` its sections at the two stations, with their parameter shifts.
pub(crate) fn pushed(base: &[Piece], sec: &[Piece], end: &[Piece], s0: &[f64], s1: &[f64], d: P3) -> R<(Vec<Rail>, Vec<Option<Wall>>)> {
    let n = base.len();
    let mut rails = Vec::new();
    for i in 0..n {
        let (a, b) = (sec[i].a(), end[i].a());
        if !(dot(sub(b, a), d) > 10.0 * TOL) {
            return Err(SHARP.into());
        }
        rails.push(Rail::Way(Piece::line(a, b)));
    }
    let walls = (0..n).map(|j| push_wall(&base[j], (&sec[j], s0[j]), (&end[j], s1[j]), d).map(Some)).collect::<R<_>>()?;
    Ok((rails, walls))
}

/// The wall of a piece pushed along the unit vector d, between two sections of it, each with the
/// shift of its parameter against the piece's.
pub(crate) fn push_wall(p: &Piece, sec: (&Piece, f64), end: (&Piece, f64), d: P3) -> R<Wall> {
    if let Curve::Line { d: t, .. } = &p.c {
        return Ok(plane(sec.0.a(), unit(cross(*t, d)), *t));
    }
    // In parameters (the curve's own, the height over the curve along d): a cylinder where the
    // arc lies across d.
    let round = match &p.c {
        Curve::Circle { ax, r } if len(cross(ax.z, d)) <= 1e-12 => Some((*ax, *r)),
        _ => None,
    };
    let (surf, dir) = match round {
        Some((ax, r)) => (Surface::Cyl(ax, r), ax.z),
        None => (Surface::Extrusion(Box::new(p.c.clone()), d), d),
    };
    let up = dot(dir, d);
    let height = |q: P3, u: f64| match round { Some((ax, _)) => dot(sub(q, ax.o), dir), None => dot(sub(q, p.c.at(u)), d) };
    // The station's curve minus the base curve, in heights: of the same kind as the curve.
    let along = |c: &Piece, s: f64| -> R<PCurve> {
        if let (Some((o, a, b)), Some((o0, a0, b0))) = (conic_parts(&c.c), conic_parts(&p.c)) {
            let (sn, cs) = s.sin_cos();
            let (a1, b1) = if round.is_some() { ([0.0; 3], [0.0; 3]) } else { (madd(mul(a0, cs), b0, sn), madd(mul(b0, cs), a0, -sn)) };
            let (h, x, y) = (dot(sub(o, o0), dir), dot(sub(a, a1), dir), dot(sub(b, b1), dir));
            let small = 1e-12 * len(a);
            return Ok(if x.abs().max(y.abs()) <= small { iso_v(s, 1.0, h) } else { PCurve::Trig { o: [s, h], d: [1.0, 0.0], x: [0.0, x], y: [0.0, y] } });
        }
        if let (Curve::Nurbs(a), Curve::Nurbs(b)) = (&c.c, &p.c) {
            // Of several spans: only ever the same curve further on.
            if a.pw.len() == b.pw.len() && a.pw.len() > a.kn.deg + 1 {
                let h: Vec<f64> = (0..a.pw.len()).map(|k| dot(sub(a.pole(k).0, b.pole(k).0), dir)).collect();
                if h.iter().all(|x| (x - h[0]).abs() <= 1e-12 * (1.0 + h[0].abs())) {
                    return Ok(iso_v(0.0, 1.0, h[0]));
                }
            }
        }
        let (Some(q), Some(q0)) = (poles(&c.c), poles(&p.c)) else { return Err("sweep: this section".into()) };
        let h: Vec<f64> = q.iter().zip(&q0).map(|(a, b)| dot(sub(*a, *b), dir)).collect();
        if h.iter().all(|x| (x - h[0]).abs() <= 1e-12 * (1.0 + h[0].abs())) {
            return Ok(iso_v(0.0, 1.0, h[0]));
        }
        Ok(PCurve::Spline { knots: vec![0.0, 1.0].into(), poles: (0..4).map(|i| [i as f64 / 3.0, h[i]]).collect() })
    };
    // Between the corners too, the way from one station to the next goes forward.
    let (c0, c1) = (along(sec.0, sec.1)?, along(end.0, end.1)?);
    for i in 1..64 {
        let x = p.t0 + (p.t1 - p.t0) * i as f64 / 64.0;
        if !(up * (c1.at(x - end.1)[1] - c0.at(x - sec.1)[1]) > 10.0 * TOL) {
            return Err(SHARP.into());
        }
    }
    let pcs = [c0, iso_u(p.t1, height(sec.0.b(), p.t1), up), c1, iso_u(p.t0, height(sec.0.a(), p.t0), up)];
    Ok(Wall { surf, pcs: Some(pcs) })
}

/// A piece of the path: its curve and what it does to a frame.
struct Leg {
    p: Piece,
    /// Direction angles at its ends about the plane's normal, against the first leg's start.
    a0: f64,
    a1: f64,
}

fn signed(a: P3, b: P3, n: P3) -> f64 { dot(cross(a, b), n).atan2(dot(a, b)) }

/// How far the direction turns along a piece.
fn turning(p: &Piece, n: P3) -> f64 {
    let m = if p.is_line() { return 0.0 } else if conic_parts(&p.c).is_some() { 16 } else { 64 };
    let t = |k: usize| p.c.d1(p.t0 + (p.t1 - p.t0) * k as f64 / m as f64).1;
    (0..m).map(|k| signed(t(k), t(k + 1), n)).sum()
}

/// Smallest and largest curvature (signed about n) of a path piece.
fn curvature(p: &Piece, n: P3) -> (f64, f64) {
    let k = |t: f64| -> f64 {
        let h = 1e-5 * (p.t1 - p.t0);
        let (a, b) = ((t - h).max(p.t0), (t + h).min(p.t1));
        let (da, db, d) = (p.c.d1(a).1, p.c.d1(b).1, p.c.d1(t).1);
        signed(da, db, n) / ((b - a) * len(d))
    };
    match &p.c {
        Curve::Line { .. } => (0.0, 0.0),
        Curve::Circle { ax, r } => { let c = dot(ax.z, n).signum() / r; (c, c) }
        _ => {
            const M: usize = 256;
            let v: Vec<f64> = (0..=M).map(|i| k(p.t0 + (p.t1 - p.t0) * i as f64 / M as f64)).collect();
            let (lo, hi) = v.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |m, x| (m.0.min(*x), m.1.max(*x)));
            // Between samples the extreme is a little larger.
            let step = v.windows(2).map(|w| (w[1] - w[0]).abs()).fold(0.0, f64::max);
            (lo - 0.5 * step, hi + 0.5 * step)
        }
    }
}

/// The nearest place on the path to which the outline belongs: where the path crosses the
/// outline's plane, or else its point nearest to the outline's middle. (leg, parameter)
fn station(legs: &[Leg], s: &Outline) -> (usize, f64) {
    let c = s.centre();
    let mut best = (f64::INFINITY, 0, 0.0);
    let mut put = |d: f64, k: usize, t: f64| {
        if d < best.0 - 1e-9 * (1.0 + d) {
            best = (d, k, t);
        }
    };
    let h0 = dot(s.ax.o, s.ax.z);
    let mut met = false;
    for (k, l) in legs.iter().enumerate() {
        let f = |t: f64| dot(l.p.c.at(t), s.ax.z) - h0;
        const M: usize = 256;
        let at = |i: usize| l.p.t0 + (l.p.t1 - l.p.t0) * i as f64 / M as f64;
        for i in 0..=M {
            if f(at(i)).abs() <= TOL {
                met = true;
                put(dist(l.p.c.at(at(i)), c) , k, at(i));
            } else if i < M && f(at(i + 1)).abs() > TOL && (f(at(i)) > 0.0) != (f(at(i + 1)) > 0.0) {
                let (mut a, mut b) = (at(i), at(i + 1));
                for _ in 0..60 {
                    let m = 0.5 * (a + b);
                    if (f(m) > 0.0) == (f(a) > 0.0) { a = m } else { b = m }
                }
                met = true;
                put(dist(l.p.c.at(a), c), k, a);
            }
        }
    }
    if !met {
        for (k, l) in legs.iter().enumerate() {
            let mut near = (f64::INFINITY, l.p.t0);
            for i in 0..=256 {
                let t = l.p.t0 + (l.p.t1 - l.p.t0) * i as f64 / 256.0;
                let d = dist(l.p.c.at(t), c);
                if d < near.0 {
                    near = (d, t);
                }
            }
            let t = l.p.c.project(c, Some(near.1)).clamp(l.p.t0, l.p.t1);
            let t = if dist(l.p.c.at(t), c) <= near.0 { t } else { near.1 };
            put(dist(l.p.c.at(t), c), k, t);
        }
    }
    (best.1, best.2)
}

/// Profile carried along a path (one chain of segments, open or closed).
pub fn sweep(profile: &Profile, path: &Profile) -> Result<GBrep, String> {
    let s = Outline::new(profile)?;
    let [c] = path.loops.as_slice() else { return Err("sweep: a path is one chain".into()) };
    if !(len(path.n) > 0.0) || !(len(cross(path.n, path.x)) > 0.0) {
        return Err("sweep: a path without a plane".into());
    }
    let pax = Ax::new(path.o, path.n, Some(path.x));
    let pieces = chain(c, &pax)?;
    let n = pax.z;
    let ring = dist(pieces[0].a(), pieces[pieces.len() - 1].b()) <= 10.0 * TOL;
    // The path itself must not touch itself: the outline would run through its own way.
    simple_path(&pieces, ring)?;
    let mut legs: Vec<Leg> = Vec::new();
    for p in pieces {
        let a0 = match legs.last() {
            None => 0.0,
            Some(l) => {
                let t = signed(l.p.tangents().1, p.tangents().0, n);
                if t.abs() > PI - 1e-3 {
                    return Err("sweep: the path turns back on itself".into());
                }
                l.a1 + t
            }
        };
        let a1 = a0 + turning(&p, n);
        legs.push(Leg { p, a0, a1 });
    }
    // The outline's place on the path. A corner belongs to the leg the outline faces best.
    let (mut k0, mut t0) = station(&legs, &s);
    let m = legs.len();
    let face = |k: usize, t: f64| dot(unit(legs[k].p.c.d1(t).1), s.ax.z).abs();
    if t0 - legs[k0].p.t0 < 1e-9 && (k0 > 0 || ring) {
        let k = (k0 + m - 1) % m;
        if face(k, legs[k].p.t1) > face(k0, t0) + 1e-6 {
            (k0, t0) = (k, legs[k].p.t1);
        }
    } else if legs[k0].p.t1 - t0 < 1e-9 && (k0 + 1 < m || ring) {
        let k = (k0 + 1) % m;
        if face(k, legs[k].p.t0) > face(k0, t0) + 1e-6 {
            (k0, t0) = (k, legs[k].p.t0);
        }
    }
    let home = legs[k0].p.c.at(t0);
    let tan0 = unit(legs[k0].p.c.d1(t0).1);
    let facing = dot(tan0, s.ax.z);
    if facing.abs() < 1e-3 {
        return Err("sweep: the path runs in the outline's plane".into());
    }
    let s = if facing < 0.0 { s.flipped() } else { s };
    let here = legs[k0].a0 + turning(&legs[k0].p.part_to(t0), n);
    // The outline at a place of the path: turned with the direction, moved with the point.
    let carry = |to: P3, ang: f64| -> (P3, f64) { (to, ang - here) };
    // Reach: at every place each point of the outline must move forward. In the frame of the path
    // (direction x, y = n x x) a point (a, b) moves with x (1 - k b) + y k a.
    let y0 = cross(n, tan0);
    let (nx, ny) = (dot(s.ax.z, tan0), dot(s.ax.z, y0));
    for l in &legs {
        let (lo, hi) = curvature(&l.p, n);
        if !lo.is_finite() || !hi.is_finite() {
            return Err("sweep: the path has a cusp".into());
        }
        for k in [lo, hi] {
            // nx (1 - k b) + ny k a over the outline.
            let d = add(mul(y0, -nx * k), mul(tan0, ny * k));
            let least = nx + s.extent(d).0 - dot(home, d);
            if !(least > 1e-4) && !(m == 1 && l.p.c.period().is_some() && matches!(l.p.c, Curve::Circle { .. })) {
                return Err(SHARP.into());
            }
        }
    }
    let at = |to: P3, ang: f64, q: &Outline| -> Outline {
        let (to, a) = carry(to, ang);
        q.moved(&Motion { pt: &|p| add(to, rotv(sub(p, home), n, a)), dir: &|d| rotv(d, n, a) })
    };
    // One arc or circle: a turn about its axis (which may touch the axis).
    if let ([l], Curve::Circle { ax, r: _ }) = (legs.as_slice(), &legs[0].p.c) {
        let axis = Axis { o: ax.o, z: ax.z };
        let start = if ring { s.clone() } else { at(l.p.a(), l.a0, &s) };
        return turn::turned(&turn::facing(start, &axis, [0.0; 3], true)?, &axis, l.p.t1 - l.p.t0);
    }
    // Joints: smooth where the directions agree so well that the sections do.
    let reach = s.pieces().flat_map(|p| [p.a(), p.mid(), p.b()]).map(|p| dist(p, home)).fold(0.0, f64::max);
    let bend = |k: usize| {
        let (a, b) = (&legs[k], &legs[(k + 1) % m]);
        signed(a.p.tangents().1, b.p.tangents().0, n)
    };
    let joints = if ring { m } else { m - 1 };
    let mut mitre = vec![false; m];
    // A line that meets a curve all but smoothly (an arc through a rounded point) ends in the
    // curve's own section; the line's differs from it by half the angle squared times the reach.
    let mut slant = vec![false; m];
    for k in 0..joints {
        let b = bend(k).abs();
        if b * reach > 0.5 * TOL {
            match (legs[k].p.is_line(), legs[(k + 1) % m].p.is_line()) {
                (true, true) => mitre[k] = true,
                (false, false) => return Err("sweep: a corner of the path between curves".into()),
                _ if b * b * reach > 2.0 * SLANT => return Err("sweep: a corner of the path at a curve".into()),
                _ => slant[k] = true,
            }
        }
    }
    let starts: Vec<Outline> = legs.iter().map(|l| at(l.p.a(), l.a0, &s)).collect();
    let ends: Vec<Outline> = legs.iter().map(|l| at(l.p.b(), l.a1, &s)).collect();
    // The plane of the section behind leg k: across the corner's halfway direction, or the outline's.
    let cut = |k: usize| -> (P3, P3) {
        if mitre[k] {
            (legs[k].p.b(), unit(add(legs[k].p.tangents().1, legs[(k + 1) % m].p.tangents().0)))
        } else if slant[k] && legs[k].p.is_line() {
            let q = &starts[(k + 1) % m].ax;
            (q.o, q.z)
        } else {
            (ends[k].ax.o, ends[k].ax.z)
        }
    };
    let mut tracks: Vec<Option<Track>> = Vec::new();
    for l in &legs {
        tracks.push(match l.p.c {
            Curve::Ellipse { .. } | Curve::Nurbs(_) => Some(Track::along(&l.p.c, l.p.t0, l.p.t1, n, 2.0 * reach)?),
            _ => None,
        });
    }
    let mut shapes = Vec::new();
    for (si, sh) in s.shapes.iter().enumerate() {
        let mut strips = Vec::new();
        for li in 0..sh.len() {
            let lp = |o: &[Outline], k: usize| o[k].shapes[si][li].clone();
            // The section at the start: a mitre's when the path closes in one.
            let flat = |p: &Vec<Piece>| (p.clone(), vec![0.0; p.len()]);
            let project = |b: &[Piece], d: P3, c: (P3, P3)| -> R<(Vec<Piece>, Vec<f64>)> { Ok(b.iter().map(|p| onto(p, d, c.0, c.1)).collect::<R<Vec<_>>>()?.into_iter().unzip()) };
            let first = if ring && mitre[m - 1] { project(&lp(&starts, 0), legs[0].p.tangents().0, cut(m - 1))? } else if ring && slant[m - 1] && legs[0].p.is_line() { flat(&lp(&ends, m - 1)) } else { flat(&lp(&starts, 0)) };
            let mut strip = Strip { sec: vec![first.0.clone()], ..Default::default() };
            for k in 0..m {
                let base = lp(&starts, k);
                let l = &legs[k];
                let last = ring && k + 1 == m;
                let (rails, walls, end) = match &l.p.c {
                    Curve::Line { d, .. } => {
                        // (A slanted end is the section of the curve next to it.)
                        let before = if k == 0 { first.clone() } else if mitre[k - 1] { project(&base, *d, cut(k - 1))? } else if slant[k - 1] { flat(&lp(&ends, k - 1)) } else { flat(&base) };
                        let after = if mitre[k] { project(&base, *d, cut(k))? } else if slant[k] { flat(&lp(&starts, (k + 1) % m)) } else { flat(&lp(&ends, k)) };
                        let (r, w) = pushed(&base, &before.0, &after.0, &before.1, &after.1, *d)?;
                        (r, w, after.0)
                    }
                    Curve::Circle { ax, .. } => {
                        let axis = Axis { o: ax.o, z: ax.z };
                        let ang = l.p.t1 - l.p.t0;
                        let r = base.iter().map(|p| turn::rail(p.a(), &axis, ang)).collect();
                        let w = base.iter().map(|p| turn::wall(p, &axis, ang)).collect::<R<Vec<_>>>()?;
                        (r, w, lp(&ends, k))
                    }
                    _ => {
                        let t = tracks[k].as_ref().unwrap();
                        let x = l.p.tangents().0;
                        let frame = Ax { o: l.p.a(), x, y: cross(n, x), z: n };
                        let (r, w) = on_track(&base, &Step { track: t, frame, level: true });
                        (r, w, lp(&ends, k))
                    }
                };
                // The section shared with a curve is the curve's.
                let end = if slant[k] && l.p.is_line() { lp(&starts, (k + 1) % m) } else { end };
                strip.rail.push(rails);
                strip.wall.push(walls);
                if !last {
                    strip.sec.push(end);
                }
            }
            strips.push(strip);
        }
        shapes.push(strips);
    }
    let a = &starts[0].ax;
    let caps = (!ring).then(|| [Ax { o: a.o, z: mul(a.z, -1.0), x: a.x, y: mul(a.y, -1.0) }, ends[m - 1].ax]);
    let g = assemble(&shapes, caps)?;
    // The volume: the area, seen along the way, times the way of the area's centre. Around a
    // corner the centre goes on past it to the mitre: the way along the lines, as the shift
    // across the path adds and takes away the same.
    let area = s.moments()[0];
    let w = sub(s.centre(), home);
    let (a, b) = (dot(w, tan0), dot(w, y0));
    let mut v = 0.0;
    for (k, l) in legs.iter().enumerate() {
        // Along a leg: nx (length - b turn) + ny a turn.
        let turn = l.a1 - l.a0;
        v += nx * (l.p.length() - b * turn) + ny * a * turn;
        if mitre[k] && (ring || k + 1 < m) {
            v -= nx * 2.0 * b * (0.5 * bend(k)).tan();
        }
        if slant[k] {
            v -= nx * b * bend(k).tan();
        }
    }
    let off = if slant.iter().any(|x| *x) { 2.0 * SLANT } else { OFF };
    finish(g, Expect { volume: Some(area * v), apart: false, off })
}

impl Piece {
    /// The piece up to the parameter t.
    fn part_to(&self, t: f64) -> Piece { Piece { c: self.c.clone(), t0: self.t0, t1: t.max(self.t0 + 1e-12) } }
}

fn simple_path(p: &[Piece], ring: bool) -> R<()> {
    let e = |_| "sweep: the path touches or crosses itself".to_string();
    if ring {
        return simple(&[p.to_vec()], TOL).map_err(e);
    }
    if p.len() == 1 && p[0].is_line() {
        return Ok(());
    }
    // An open chain: as a loop it would be closed from its end to its start; that corner is not
    // one, so the pieces are looked at as two halves of a loop with a way back out of the plane.
    let (a, b) = (p[0].a(), p[p.len() - 1].b());
    let size = p.iter().map(|q| q.length()).sum::<f64>();
    let up = {
        let n = p.iter().find_map(|q| conic_parts(&q.c).map(|c| cross(c.1, c.2))).or_else(|| {
            let q: Vec<P3> = p.iter().flat_map(|q| [q.a(), q.mid()]).chain([b]).collect();
            q.windows(3).map(|w| cross(sub(w[1], w[0]), sub(w[2], w[1]))).max_by(|x, y| len(*x).total_cmp(&len(*y)))
        });
        match n { Some(n) if len(n) > 1e-12 * size * size => unit(n), _ => Ax::new(a, sub(b, a), None).x }
    };
    let (a1, b1) = (madd(a, up, size), madd(b, up, size));
    let mut all = p.to_vec();
    all.extend([Piece::line(b, b1), Piece::line(b1, a1), Piece::line(a1, a)]);
    simple(&[all], TOL).map_err(e)
}
