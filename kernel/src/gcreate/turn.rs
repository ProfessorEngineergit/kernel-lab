//! An outline turned about an axis, in place or rising (a thread, a spring).

use super::build::*;
use super::check::{finish, Expect, OFF};
use super::seg::*;
use super::track::Track;
use super::{whole, Outline, Profile};
use crate::gbrep::{GBrep, GEdge};
use crate::geom::*;
use std::f64::consts::{PI, TAU};

/// The axis of a turn: a point and a unit direction, turning counter-clockwise about it.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Axis {
    pub o: P3,
    pub z: P3,
}

impl Axis {
    /// Height along the axis and the vector from the axis to p.
    pub fn split(&self, p: P3) -> (f64, P3) {
        let w = sub(p, self.o);
        let h = dot(w, self.z);
        (h, sub(w, mul(self.z, h)))
    }
    fn foot(&self, h: f64) -> P3 { madd(self.o, self.z, h) }
}

/// A line that rises or widens by no more than this (well below the accuracy of a vertex) is turned
/// into a plane or a cylinder, not into a cone that is hardly one.
const FLAT: f64 = 2e-8;

/// The circle of the corner p, from p on.
pub(crate) fn rail(p: P3, ax: &Axis, ang: f64) -> Rail {
    let (h, r) = ax.split(p);
    if len(r) <= TOL {
        return Rail::Still(0.0, ang);
    }
    let x = unit(r);
    Rail::Way(Piece { c: Curve::Circle { ax: Ax { o: ax.foot(h), z: ax.z, x, y: cross(ax.z, x) }, r: len(r) }, t0: 0.0, t1: ang })
}

/// The wall of a piece turned by `ang`, exactly; None for a piece on the axis. The normal of a
/// flat one faces along `out`(point, direction of the piece, direction of the turn).
pub(crate) fn wall(p: &Piece, ax: &Axis, ang: f64) -> R<Option<Wall>> {
    let (a, b, m) = (p.a(), p.b(), p.mid());
    let ((ha, ra), (hb, rb), (_, rm)) = (ax.split(a), ax.split(b), ax.split(m));
    let ends = [len(ra), len(rb), len(rm)];
    if p.is_line() && ends.iter().all(|&r| r <= 1.5 * TOL) {
        return Ok(None);
    }
    // The half-plane through the axis and the piece's farthest point.
    let far = if ends[2] >= ends[0] && ends[2] >= ends[1] { rm } else if ends[0] >= ends[1] { ra } else { rb };
    let e = unit(far);
    let side = cross(ax.z, e);
    let rad = Ax { o: ax.o, z: ax.z, x: e, y: side };
    // The four curves in (angle, own parameter v = v0 + dv t).
    let iso = |v0: f64, dv: f64| [iso_u(0.0, v0, dv), iso_v(0.0, 1.0, v0 + dv * p.t1), iso_u(ang, v0, dv), iso_v(0.0, 1.0, v0 + dv * p.t0)];
    if let Curve::Line { d, .. } = &p.c {
        if (hb - ha).abs() <= FLAT {
            // Flat: out is the piece's direction times the turn's.
            let n = dot(cross(unit(sub(b, a)), cross(ax.z, rm)), ax.z);
            if !(n.abs() > 1e-9 * len(rm)) {
                return Err("revolve: an edge runs along the turn".into());
            }
            return Ok(Some(plane(ax.foot(0.5 * (ha + hb)), mul(ax.z, n.signum()), e)));
        }
        if dot(ra, side).abs().max(dot(rb, side).abs()) <= 1e-9 {
            let (r0, r1) = (dot(ra, e), dot(rb, e));
            if (r1 - r0).abs() <= FLAT {
                let s = Surface::Cyl(Ax { o: ax.foot(0.0), ..rad }, 0.5 * (r0 + r1));
                return Ok(Some(Wall { surf: s, pcs: Some(iso(ha, dot(*d, ax.z))) }));
            }
            // A cone, its origin at the wider end. The slant grows with the height.
            let (rr, hr, tr) = if r0 >= r1 { (r0, ha, p.t0) } else { (r1, hb, p.t1) };
            let up = (hb - ha).signum();
            let half = (up * (r1 - r0)).atan2((hb - ha).abs());
            let s = Surface::Cone(Ax { o: ax.foot(hr), ..rad }, rr, half);
            return Ok(Some(Wall { surf: s, pcs: Some(iso(-up * tr, up)) }));
        }
    } else if let Curve::Circle { ax: c, r } = &p.c {
        let (hc, rc) = ax.split(c.o);
        let big = dot(rc, e);
        if len(cross(c.z, side)) <= 1e-12 && dot(rc, side).abs() <= 1e-9 {
            // The angle of the arc's start in the half-plane, and its sense.
            let phi = dot(c.x, ax.z).atan2(dot(c.x, e));
            let s = if dot(cross(c.z, e), ax.z) > 0.0 { 1.0 } else { -1.0 };
            let mid = phi + s * 0.5 * (p.t0 + p.t1);
            if big.abs() <= 1e-9 {
                let turns = (mid / TAU).round();
                let surf = Surface::Sphere(Ax { o: ax.foot(hc), ..rad }, *r);
                return Ok(Some(Wall { surf, pcs: Some(iso(phi - turns * TAU, s)) }));
            }
            // Where the tube reaches the axis the torus meets itself: a surface of revolution.
            if big > r + TOL {
                let turns = ((mid - PI) / TAU).round();
                let surf = Surface::Torus(Ax { o: ax.foot(hc), ..rad }, big, *r);
                return Ok(Some(Wall { surf, pcs: Some(iso(phi - turns * TAU, s)) }));
            }
        }
    }
    Ok(Some(Wall { surf: Surface::Revolution(Box::new(p.c.clone()), ax.o, ax.z), pcs: Some(iso(0.0, 1.0)) }))
}

/// A whole circle beside the axis, started on the side away from it, where the torus has its seam.
pub(crate) fn seam_out(l: &[Piece], ax: &Axis) -> Vec<Piece> {
    if let [p] = l {
        if p.whole() {
            if let Curve::Circle { ax: c, .. } = &p.c {
                let r = ax.split(c.o).1;
                if len(r) > TOL {
                    return vec![p.restarted(p.c.project(add(c.o, r), None))];
                }
            }
        }
    }
    l.to_vec()
}

/// The outline turned about the axis by ang in (0, 2 pi], its loops counter-clockwise about the
/// direction of the motion.
pub(crate) fn turned(s: &Outline, ax: &Axis, ang: f64) -> R<GBrep> {
    let full = ang >= TAU * (1.0 - 1e-12);
    let ang = if full { TAU } else { ang };
    let m = Motion { pt: &|p| add(ax.o, rotv(sub(p, ax.o), ax.z, ang)), dir: &|d| rotv(d, ax.z, ang) };
    let mut shapes = Vec::new();
    for sh in &s.shapes {
        let mut strips = Vec::new();
        for l in sh {
            let l = &seam_out(l, ax);
            let rails: Vec<Rail> = l.iter().map(|p| rail(p.a(), ax, ang)).collect();
            let walls: Vec<Option<Wall>> = l.iter().map(|p| wall(p, ax, ang)).collect::<R<_>>()?;
            let n = l.len();
            for i in 0..n {
                if matches!(rails[i], Rail::Way(_)) {
                    continue;
                }
                let (before, after) = (&l[(i + n - 1) % n], &l[i]);
                if full && walls[i].is_some() && walls[(i + n - 1) % n].is_some() {
                    return Err("revolve: the outline touches the axis in a point".into());
                }
                for (t, w) in [(before.tangents().1, &walls[(i + n - 1) % n]), (after.tangents().0, &walls[i])] {
                    if w.is_some() && len(cross(t, ax.z)) < 1e-3 {
                        return Err("revolve: the outline runs into the axis at a grazing angle".into());
                    }
                }
            }
            let mut sec = vec![l.clone()];
            if !full {
                sec.push(l.iter().map(|p| p.moved(&m)).collect());
            }
            strips.push(Strip { sec, rail: vec![rails], wall: vec![walls], ..Default::default() });
        }
        shapes.push(strips);
    }
    let end = s.ax.moved(&m);
    let start = Ax { o: s.ax.o, z: mul(s.ax.z, -1.0), x: s.ax.x, y: mul(s.ax.y, -1.0) };
    let g = assemble(&shapes, if full { None } else { Some([start, end]) })?;
    // The turn's volume: the angle times the first moment of the way's speed.
    let mo = s.moments();
    let speed = |p: P3| dot(s.ax.z, cross(ax.z, sub(p, ax.o)));
    let c = [speed(s.ax.o), dot(s.ax.z, cross(ax.z, s.ax.x)), dot(s.ax.z, cross(ax.z, s.ax.y))];
    let v = ang * (c[0] * mo[0] + c[1] * mo[1] + c[2] * mo[2]);
    // Beside the axis a turn takes no point twice.
    finish(g, Expect { volume: Some(v), apart: true, off: OFF })
}

/// The outline brought to run counter-clockwise about the direction it moves in, for a motion
/// whose speed at p is ax.z x (p - ax.o) + lift; None where it moves within its own plane or
/// comes to rest. With `rest`, corners and straight edges may lie on the axis.
pub(crate) fn facing(s: Outline, ax: &Axis, lift: P3, rest: bool) -> R<Outline> {
    let c = dot(s.ax.z, sub(lift, cross(ax.z, ax.o)));
    let d = cross(s.ax.z, ax.z);
    // Speed across the plane: dot(d, p) + c, up to a factor for skew planes.
    let (lo, hi) = s.extent(d);
    let (lo, hi) = (lo + c, hi + c);
    let s = if lo + hi < 0.0 { s.flipped() } else { s };
    let least = if lo + hi < 0.0 { -hi } else { lo };
    let most = (lo + hi).abs() - least;
    let floor = if rest { -TOL } else { TOL };
    if least < floor || !(most > 10.0 * TOL) {
        return Err("the outline reaches over the axis of its turn".into());
    }
    if !rest || least > TOL {
        return Ok(s);
    }
    // On the axis: straight edges along it, and corners; nothing else comes near.
    let on = |p: P3| len(ax.split(p).1) <= TOL;
    let c = dot(s.ax.z, sub(lift, cross(ax.z, ax.o)));
    let d = cross(s.ax.z, ax.z);
    for p in s.pieces() {
        let (h, t) = p.extent(d)[0];
        if h + c > TOL {
            continue;
        }
        if p.is_line() && on(p.a()) && on(p.b()) {
            continue;
        }
        let end = if (t - p.t0).abs() < 1e-6 * (p.t1 - p.t0) { p.a() } else if (p.t1 - t).abs() < 1e-6 * (p.t1 - p.t0) { p.b() } else { return Err("the outline touches the axis of its turn".into()) };
        if !on(end) {
            return Err("the outline touches the axis of its turn".into());
        }
    }
    Ok(s)
}

/// Corners within the tolerance of the axis moved onto it.
fn onto_axis(s: &Outline, ax: &Axis) -> Outline {
    let snap = |p: P3| { let (h, r) = ax.split(p); if len(r) <= TOL { ax.foot(h) } else { p } };
    let mut s = s.clone();
    for p in s.shapes.iter_mut().flatten().flatten().filter(|p| p.is_line()) {
        let (a, b) = (snap(p.a()), snap(p.b()));
        if a != p.a() || b != p.b() {
            *p = Piece::line(a, b);
        }
    }
    s
}

/// A profile turned about an axis by an angle (radians, signed), rising by `pitch` per turn.
pub fn revolve(p: &Profile, axis_o: P3, axis_d: P3, angle: f64, pitch: f64) -> Result<GBrep, String> {
    revolve_whole(p, axis_o, axis_d, angle, pitch, &[])
}

/// The same with one wall where the cubics of a spline run smoothly into each other, as in
/// `extrude_whole`. Not where the outline rises: those walls are fitted cubic by cubic.
pub fn revolve_whole(p: &Profile, axis_o: P3, axis_d: P3, angle: f64, pitch: f64, inner: &[P2]) -> Result<GBrep, String> {
    if !(len(axis_d) > 0.0) || !angle.is_finite() || !pitch.is_finite() {
        return Err("revolve: no axis or angle".into());
    }
    let s = Outline::new(p)?;
    let inner = whole::places(&s.ax, inner);
    // A turn the other way is one about the opposite axis.
    let ax = Axis { o: axis_o, z: mul(unit(axis_d), if angle < 0.0 { -1.0 } else { 1.0 }) };
    let (ang, rise) = (angle.abs(), pitch * angle.signum() * angle.signum() / TAU);
    if pitch == 0.0 {
        let s = facing(s, &ax, [0.0; 3], true)?;
        let reach = s.pieces().map(|p| len(ax.split(p.a()).1).max(len(ax.split(p.mid()).1))).fold(0.0, f64::max);
        if !(ang * reach > 100.0 * TOL) {
            return Err("revolve: no angle".into());
        }
        return turned(&whole::joined(onto_axis(&s, &ax), &inner), &ax, ang.min(TAU));
    }
    screw(s, &ax, ang, rise)
}

fn screw(s: Outline, ax: &Axis, ang: f64, rise: f64) -> R<GBrep> {
    if !(ang > 1e-6) {
        return Err("revolve: no angle".into());
    }
    let in_plane = dot(s.ax.z, ax.z).abs() < 1e-9 && dot(sub(ax.o, s.ax.o), s.ax.z).abs() < 1e-7;
    // In a plane through the axis the outline may rest on it.
    let s = onto_axis(&facing(s, ax, mul(ax.z, rise), in_plane)?, ax);
    let e = { let r = ax.split(s.centre()).1; if len(r) > 1e-6 { unit(r) } else { Ax::new(ax.o, ax.z, None).x } };
    let y = cross(ax.z, e);
    // From the second turn on, the outline must have left its own place: every shifted copy (in the
    // plane through the axis) stays clear of it.
    if in_plane && ang > TAU - 1e-9 {
        let all: Vec<Vec<Piece>> = s.loops().cloned().collect();
        let (lo, hi) = s.extent(ax.z);
        for k in 1..=(ang / TAU).ceil() as usize {
            let by = mul(ax.z, rise * TAU * k as f64);
            if len(by) > hi - lo + TOL {
                break;
            }
            let m = Motion { pt: &|p| add(p, by), dir: &|d| d };
            let mut both = all.clone();
            both.extend(all.iter().map(|l| l.iter().map(|p| p.moved(&m)).collect()));
            let far = simple(&both, 10.0 * TOL).is_ok();
            // Apart, but one inside the other?
            let nested = far && {
                let w = |l: &Vec<Piece>, p: P3| winding(l, p, s.ax.z);
                let (a, b) = both.split_at(all.len());
                let within = |r: &[Vec<Piece>], p: P3| -> R<bool> { Ok(r.iter().map(|l| w(l, p)).sum::<R<i64>>()? != 0) };
                let mut n = false;
                for l in b { n |= within(a, l[0].mid())?; }
                for l in a { n |= within(b, l[0].mid())?; }
                n
            };
            if !far || nested {
                return Err("revolve: the turns run into each other".into());
            }
        }
    }
    let reach = s.pieces().flat_map(|p| [p.a(), p.mid(), p.b()]).map(|p| len(ax.split(p).1)).fold(0.0, f64::max) * 1.5;
    let track = Track::screw(ax.o, ax.z, e, ang, rise, reach)?;
    let end = Motion { pt: &|p| madd(add(ax.o, rotv(sub(p, ax.o), ax.z, ang)), ax.z, rise * ang), dir: &|d| rotv(d, ax.z, ang) };
    let mut g = carried(&s, &[Step { track: &track, frame: Ax { o: ax.o, z: ax.z, x: e, y }, level: false }], &[&end])?;
    along_axis(&mut g, ax)?;
    let mo = s.moments();
    let speed = |p: P3| dot(s.ax.z, madd(cross(ax.z, sub(p, ax.o)), ax.z, rise));
    let c = [speed(s.ax.o), dot(s.ax.z, cross(ax.z, s.ax.x)), dot(s.ax.z, cross(ax.z, s.ax.y))];
    finish(g, Expect { volume: Some(ang * (c[0] * mo[0] + c[1] * mo[1] + c[2] * mo[2])), apart: in_plane, off: OFF })
}

/// The edges along the axis of a screw, each of one face so far (a cap's end or the way of a
/// corner on the axis), cut at each other's ends and joined in pairs.
fn along_axis(g: &mut GBrep, ax: &Axis) -> R<()> {
    let mut count = vec![0; g.edges.len()];
    g.faces.iter().flat_map(|f| f.wires.iter().flatten()).for_each(|u| count[u.0] += 1);
    let on = |p: P3| len(ax.split(p).1) <= TOL;
    let own: Vec<bool> = (0..g.edges.len())
        .map(|e| {
            let ed = &g.edges[e];
            count[e] == 1 && ed.curve.as_ref().is_some_and(|c| [ed.t0, 0.5 * (ed.t0 + ed.t1), ed.t1].iter().all(|&t| on(c.at(t))))
        })
        .collect();
    if !own.contains(&true) {
        return Ok(());
    }
    // The corners on the axis by height, one for each place.
    let height = |g: &GBrep, v: usize| ax.split(g.verts[v].p).0;
    let mut at: Vec<usize> = (0..own.len()).filter(|&e| own[e]).flat_map(|e| [g.edges[e].v0, g.edges[e].v1]).collect();
    at.sort_by(|&a, &b| height(g, a).total_cmp(&height(g, b)));
    at.dedup();
    let mut stops: Vec<usize> = Vec::new();
    let mut same: Vec<usize> = (0..g.verts.len()).collect();
    for v in at {
        match stops.last() {
            Some(&w) if height(g, v) - height(g, w) <= 10.0 * TOL => same[v] = w,
            _ => stops.push(v),
        }
    }
    g.edges.iter_mut().for_each(|e| (e.v0, e.v1) = (same[e.v0], same[e.v1]));
    let first = g.edges.len();
    for w in stops.windows(2) {
        let l = Piece::line(g.verts[w[0]].p, g.verts[w[1]].p);
        g.edges.push(GEdge { curve: Some(l.c), t0: l.t0, t1: l.t1, v0: w[0], v1: w[1], tol: TOL, pcs: Vec::new().into() });
    }
    let mut uses = vec![0; g.edges.len()];
    for f in 0..g.faces.len() {
        let mut wires = std::mem::take(&mut g.faces[f].wires);
        for w in &mut wires {
            let mut out = Vec::new();
            for &(e, fw) in w.iter() {
                if e >= first || !own[e] {
                    out.push((e, fw));
                    continue;
                }
                let ed = g.edges[e].clone();
                let place = |v: usize| stops.iter().position(|&s| s == v).ok_or("revolve: a corner off the axis");
                let (i, j) = (place(ed.v0)?, place(ed.v1)?);
                let (hi, hj) = (height(g, ed.v0), height(g, ed.v1));
                // Heights grow evenly along such an edge, and so do its parameters on a wall.
                let pc = ed.pcs.iter().find(|x| x.0 == f).map(|x| (x.1.at(ed.t0), x.1.at(ed.t1)));
                let up = i < j;
                let mut parts: Vec<(usize, bool)> = (i.min(j)..i.max(j)).map(|k| (first + k, fw == up)).collect();
                if up != fw {
                    parts.reverse();
                }
                for &(k, _) in &parts {
                    uses[k] += 1;
                    if let Some((a, b)) = pc {
                        let d = [(b[0] - a[0]) / (hj - hi), (b[1] - a[1]) / (hj - hi)];
                        let h = height(g, g.edges[k].v0) - hi;
                        g.edges[k].pcs.push((f, PCurve::Line { o: [a[0] + d[0] * h, a[1] + d[1] * h], d }, None));
                    }
                }
                out.extend(parts);
            }
            *w = out;
        }
        g.faces[f].wires = wires;
    }
    if uses[first..].iter().any(|&n| n != 0 && n != 2) {
        return Err("revolve: the turns meet along the axis".into());
    }
    // Without the edges that were cut.
    let mut new = vec![usize::MAX; g.edges.len()];
    let mut kept = Vec::new();
    for (e, ed) in std::mem::take(&mut g.edges).into_iter().enumerate() {
        if if e < first { !own[e] } else { uses[e] > 0 } {
            new[e] = kept.len();
            kept.push(ed);
        }
    }
    g.edges = kept;
    g.faces.iter_mut().flat_map(|f| f.wires.iter_mut().flatten()).for_each(|u| u.0 = new[u.0]);
    Ok(())
}

/// One step of a motion on a track, and the track's frame at the outline's first station.
pub(crate) struct Step<'a> {
    pub track: &'a Track,
    pub frame: Ax,
    /// The motion stays parallel to the plane of the frame's x and y.
    pub level: bool,
}

/// The rail and wall of each piece of a loop, given at the start of the track's step.
pub(crate) fn on_track(l: &[Piece], st: &Step) -> (Vec<Rail>, Vec<Option<Wall>>) {
    let f = &st.frame;
    let m = Motion { pt: &|p| f.local(p), dir: &|d| [dot(d, f.x), dot(d, f.y), dot(d, f.z)] };
    let own: Vec<Piece> = l.iter().map(|p| p.moved(&m)).collect();
    let (v0, v1) = st.track.range();
    let rails = own.iter().map(|p| Rail::Way(st.track.way(p.a()))).collect();
    let walls = own
        .iter()
        .zip(l)
        .map(|(p, q)| {
            // A line in the motion's plane sweeps that plane; out is to its right.
            let t = p.tangents().0;
            if st.level && p.is_line() && t[2].abs() <= 1e-12 && t[1].abs() > 1e-6 {
                return Some(plane(q.a(), mul(f.z, -t[1].signum()), sub(q.b(), q.a())));
            }
            // On the axis of a screw: only the caps and the walls beside it run there.
            if !st.level && [p.a(), p.mid(), p.b()].iter().all(|a| a[0].hypot(a[1]) <= TOL) {
                return None;
            }
            Some(Wall { surf: st.track.wall(p), pcs: Some([iso_v(0.0, 1.0, v0), iso_u(p.t1, 0.0, 1.0), iso_v(0.0, 1.0, v1), iso_u(p.t0, 0.0, 1.0)]) })
        })
        .collect();
    (rails, walls)
}

/// The outline on a chain of tracks with an end each, closed by its own copies.
fn carried(s: &Outline, steps: &[Step], at: &[&Motion]) -> R<GBrep> {
    let mut shapes = Vec::new();
    for sh in &s.shapes {
        let mut strips = Vec::new();
        for l in sh {
            let mut strip = Strip { sec: vec![l.clone()], ..Default::default() };
            for (st, m) in steps.iter().zip(at) {
                let (r, w) = on_track(strip.sec.last().unwrap(), st);
                strip.rail.push(r);
                strip.wall.push(w);
                strip.sec.push(l.iter().map(|p| p.moved(m)).collect());
            }
            strips.push(strip);
        }
        shapes.push(strips);
    }
    let start = Ax { o: s.ax.o, z: mul(s.ax.z, -1.0), x: s.ax.x, y: mul(s.ax.y, -1.0) };
    assemble(&shapes, Some([start, s.ax.moved(at[at.len() - 1])]))
}
