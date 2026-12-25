//! An outline carried along a path in space. Its frame turns no more than the path's direction
//! makes it, so nothing twists that is not asked to. Along a line the outline is pushed, along an
//! arc turned about the arc's axis, both exact; along splines, and wherever it twists, grows or
//! follows a guide, it runs on splines fitted to the motion. Two lines that meet at an angle meet
//! in the plane halfway between them.

use super::build::*;
use super::check::{finish, Expect, OFF};
use super::fit::{fit, Joint};
use super::loft::common;
use super::path::{tilt, Place, Run, Seg3};
use super::seg::*;
use super::skin::{step, Side};
use super::sweep::{onto, pushed, sweep};
use super::track::{knit, knots, FIT};
use super::turn::{self, Axis};
use super::{Outline, Profile, Seg2};
use crate::gbrep::GBrep;
use crate::geom::*;
use std::f64::consts::{PI, TAU};

pub struct SweepOptions {
    /// Turn about the path from its start to its end (radians), even along its length.
    pub twist: f64,
    /// Size at the end, as a multiple of that at the start, even along the length.
    pub scale: f64,
    /// A second curve beside the path: the outline turns so that it keeps facing it.
    pub guide: Option<Vec<Seg3>>,
    /// The outline also grows with the distance to the guide.
    pub guide_scales: bool,
}

impl Default for SweepOptions {
    fn default() -> Self { SweepOptions { twist: 0.0, scale: 1.0, guide: None, guide_scales: false } }
}

/// A joint of the path that turns by less than this is one: the outline goes on as it is.
const SLACK: f64 = 1e-4;
const SHARP: &str = "sweep: the path bends more sharply than the outline's reach; use a smaller outline or a wider bend";

/// The outline carried along the path (one chain, open or closed). The outline is met where it
/// lies: its place on the path is where the path crosses its plane.
pub fn sweep_with(profile: &Profile, path: &[Seg3], o: &SweepOptions) -> Result<GBrep, String> {
    if !o.twist.is_finite() || !(o.scale > 1e-3 && o.scale < 1e3) {
        return Err("sweep: a twist that is no number, or an end that is no size".into());
    }
    let run = Run::new(path).map_err(|e| format!("sweep: {e}"))?;
    let s = Outline::new(profile)?;
    let reach = |p: P3| s.pieces().flat_map(|q| [q.a(), q.mid(), q.b()]).map(|q| dist(q, p)).fold(0.0, f64::max);
    // The outline's place: on the piece it faces best.
    let (c, z) = (s.centre(), s.ax.z);
    let s0 = run.crossings(s.ax.o, z).into_iter().min_by(|a, b| dist(run.point(*a), c).total_cmp(&dist(run.point(*b), c))).unwrap_or_else(|| run.nearest(c));
    let faces = |k: usize| dot(run.place(k, s0).t, z).abs();
    let (k, k1) = (run.leg(s0 - 1e-9, true), run.leg(s0 + 1e-9, false));
    let k0 = if faces(k1) > faces(k) + 1e-9 { k1 } else { k };
    let home = run.place(k0, s0);
    let reach = reach(home.g);
    let facing = dot(home.t, z);
    if facing.abs() < 1e-3 {
        return Err("sweep: the path runs in the outline's plane".into());
    }
    let s = if facing < 0.0 { s.flipped() } else { s };
    let plain = o.twist == 0.0 && o.scale == 1.0 && o.guide.is_none();
    let parts = run.stretches(2.0 * reach);
    let m = parts.len();
    if plain && parts.iter().all(|p| p.n == 1) {
        if let Some(p) = flat(path) {
            return sweep(profile, &p);
        }
    }
    let ring = run.ring;
    // Joints: smooth, or a corner between lines.
    let mut mitre = vec![false; m];
    for i in 0..if ring { m } else { m - 1 } {
        let k = parts[i].at + parts[i].n - 1;
        let b = run.bend(k);
        if b * reach <= 0.5 * TOL || b <= SLACK {
            continue;
        }
        let line = |k: usize| run.piece(k).is_line();
        if !line(k) || !line((k + 1) % run.count()) {
            return Err("sweep: a corner of the path at a curve; round it, or let the curve start in the line's direction".into());
        }
        if !plain {
            return Err("sweep: an outline that twists, grows or follows a guide does not go round a sharp corner of the path; round the corner".into());
        }
        mitre[i] = true;
    }
    for p in &parts {
        for k in p.at..p.at + p.n - 1 {
            debug_assert!(run.bend(k) < 1e-6);
        }
    }
    // Back at its start, the frame has turned about the path: that is taken back along the way.
    let mut own = 0.0;
    if ring {
        let (a, b) = (run.place(run.count() - 1, run.length()), run.place(0, 0.0));
        let x = tilt(a.t, b.t)(a.x);
        own = dot(x, b.y).atan2(dot(x, b.x));
        if ((o.twist / TAU).round() * TAU - o.twist).abs() > 1e-9 {
            return Err("sweep: along a closed path only whole turns of twist come back to the start".into());
        }
        if o.scale != 1.0 || o.guide.is_some() {
            return Err("sweep: along a closed path the outline can neither grow nor follow a guide".into());
        }
        if own.abs() * reach <= 0.5 * TOL {
            own = 0.0;
        } else if mitre.iter().any(|x| *x) {
            return Err("sweep: carried round this closed path the outline comes back turned, and with sharp corners there is no even way to turn it back; round the corners".into());
        }
    }
    let spin = Spin { all: run.length(), twist: o.twist - own, scale: o.scale, guide: o.guide.as_ref().map(|g| Beside::new(g, &run, o.guide_scales)).transpose()? };
    let rigid = spin.twist == 0.0 && o.scale == 1.0 && spin.guide.is_none();

    // The outline at the start and the end of each stretch, from its own place outwards.
    let mv = |i: usize, from: f64, to: f64| Moved { a: at_leg(&run, &parts[i], from), b: at_leg(&run, &parts[i], to), f: spin.at(&run, &parts[i], from), t: spin.at(&run, &parts[i], to) };
    let h = parts.iter().position(|p| (p.at..p.at + p.n).contains(&k0)).unwrap();
    let mut starts: Vec<Option<Outline>> = vec![None; m];
    let mut ends: Vec<Option<Outline>> = vec![None; m];
    starts[h] = Some(mv(h, s0, parts[h].s0).outline(&s));
    for i in (0..h).rev() {
        let j = parts[i].at + parts[i].n - 1;
        let after = starts[i + 1].clone().unwrap();
        let end = if mitre[i] { cornered(&run, j, &after, true) } else { after };
        starts[i] = Some(mv(i, parts[i].s1, parts[i].s0).outline(&end));
        ends[i] = Some(end);
    }
    for i in h..m {
        if i > h {
            let before = ends[i - 1].clone().unwrap();
            starts[i] = Some(if mitre[i - 1] { cornered(&run, parts[i].at - 1, &before, false) } else { before });
        }
        ends[i] = Some(mv(i, parts[i].s0, parts[i].s1).outline(starts[i].as_ref().unwrap()));
    }
    let starts: Vec<Outline> = starts.into_iter().flatten().collect();
    let mut ends: Vec<Outline> = ends.into_iter().flatten().collect();
    if ring && !mitre[m - 1] {
        let off = ends[m - 1].pieces().zip(starts[0].pieces()).map(|(a, b)| dist(a.a(), b.a()).max(dist(a.mid(), b.mid()))).fold(0.0, f64::max);
        if off > 3.0 * TOL {
            return Err("sweep: the closed path's segments do not run into each other well enough for the outline to come back to its start".into());
        }
        ends[m - 1] = starts[0].clone();
    }

    // The way of every point of the outline goes forward; and the volume, which is the area times
    // the way of its middle across the outline's plane.
    let area = s.moments()[0];
    let mut volume = 0.0;
    for (i, p) in parts.iter().enumerate() {
        let out = &starts[i];
        let f0 = at_leg(&run, p, p.s0);
        let turn0 = spin.at(&run, p, p.s0);
        let local = |v: P3| [dot(v, f0.x), dot(v, f0.y), dot(v, f0.t)];
        let (n, mid) = (local(out.ax.z), local(sub(out.centre(), f0.g)));
        // In the frame at the start, how fast a point at q goes across the outline: v0 + g . q.
        let speed = |t: f64| -> (f64, P3, f64) {
            let f = at_leg(&run, p, t);
            let w = spin.at(&run, p, t);
            let (sn, cs) = (w.phi - turn0.phi).sin_cos();
            let (x, y) = (add(mul(f.x, cs), mul(f.y, sn)), sub(mul(f.y, cs), mul(f.x, sn)));
            let g = w.size / turn0.size;
            let nn = add(add(mul(x, n[0]), mul(y, n[1])), mul(f.t, n[2]));
            let grow = w.dsize / w.size;
            let dx = sub(mul(y, w.dphi), mul(f.t, dot(x, f.k)));
            let dy = sub(mul(x, -w.dphi), mul(f.t, dot(y, f.k)));
            let own = |e: P3, d: P3| g * dot(nn, madd(d, e, grow));
            (dot(nn, f.t), [own(x, dx), own(y, dy), own(f.t, f.k)], g)
        };
        let line = p.n == 1 && run.piece(p.at).is_line();
        let nodes = if line && spin.guide.is_none() { 2 } else { 128 * p.n };
        for k in 0..=nodes {
            let (v0, g, _) = speed(p.s0 + (p.s1 - p.s0) * k as f64 / nodes as f64);
            let d = add(add(mul(f0.x, g[0]), mul(f0.y, g[1])), mul(f0.t, g[2]));
            let least = v0 + out.extent(d).0 - dot(f0.g, d);
            if !(least > 1e-3 * v0) {
                return Err(if o.scale != 1.0 && line { "sweep: the outline shrinks away faster than it moves".into() } else { SHARP.into() });
            }
        }
        let grown = { let g = turn0.size / spin.at(&run, parts.iter().find(|p| (p.at..p.at + p.n).contains(&k0)).unwrap(), s0).size; g * g };
        let l = (p.s1 - p.s0) / (32 * p.n) as f64;
        for k in 0..32 * p.n {
            for (x, w) in GAUSS {
                let (v0, g, size) = speed(p.s0 + l * (k as f64 + x));
                volume += w * l * area * grown * size * size * (v0 + dot(g, mid));
            }
        }
        // Up to the planes of the corners: the middle's own way there.
        if line {
            let d = f0.t;
            let past = |k: usize, at: P3, from: P3| { let q = halfway(&run, k); dot(sub(at, from), q) / dot(d, q) };
            let c = out.centre();
            let n = dot(out.ax.z, d) * area;
            if mitre[i] {
                volume += n * (past(p.at, run.piece(p.at).b(), c) - (p.s1 - p.s0));
            }
            let before = if i > 0 { mitre[i - 1].then(|| p.at - 1) } else { (ring && mitre[m - 1]).then(|| run.count() - 1) };
            if let Some(k) = before {
                volume -= n * past(k, run.piece(p.at).a(), c);
            }
        }
    }

    let mut shapes = Vec::new();
    for (si, sh) in s.shapes.iter().enumerate() {
        let mut strips = Vec::new();
        for li in 0..sh.len() {
            let lp = |o: &Outline| o.shapes[si][li].clone();
            let project = |b: &[Piece], d: P3, k: usize| -> R<(Vec<Piece>, Vec<f64>)> { Ok(b.iter().map(|p| onto(p, d, run.piece(k).b(), halfway(&run, k))).collect::<R<Vec<_>>>()?.into_iter().unzip()) };
            let even = |p: Vec<Piece>| { let n = p.len(); (p, vec![0.0; n]) };
            let mut strip = Strip::default();
            for (i, p) in parts.iter().enumerate() {
                let base = lp(&starts[i]);
                let last = ring && i + 1 == m;
                let piece = run.piece(p.at);
                let (r, w, first, end) = match &piece.c {
                    Curve::Line { d, .. } if rigid => {
                        let k = if i > 0 { mitre[i - 1].then(|| p.at - 1) } else { (ring && mitre[m - 1]).then(|| run.count() - 1) };
                        let before = match k { Some(k) => project(&base, *d, k)?, None => even(base.clone()) };
                        let after = if mitre[i] { project(&base, *d, p.at)? } else { even(lp(&ends[i])) };
                        let (r, w) = pushed(&base, &before.0, &after.0, &before.1, &after.1, *d)?;
                        (r, w, before.0, after.0)
                    }
                    Curve::Circle { ax, .. } if rigid => {
                        let axis = Axis { o: ax.o, z: ax.z };
                        let ang = piece.t1 - piece.t0;
                        let r = base.iter().map(|p| turn::rail(p.a(), &axis, ang)).collect();
                        let w = base.iter().map(|p| turn::wall(p, &axis, ang)).collect::<R<Vec<_>>>()?;
                        (r, w, base, lp(&ends[i]))
                    }
                    _ => {
                        let end = lp(&ends[i]);
                        let (r, w) = fitted(&run, p, &spin, &base, &end)?;
                        (r, w, base, end)
                    }
                };
                if i == 0 {
                    strip.sec.push(first);
                }
                strip.rail.push(r);
                strip.wall.push(w);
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
    finish(g, Expect { volume: Some(volume), apart: false, off: OFF })
}

/// A path that lies in a plane, as a sketch of it.
fn flat(path: &[Seg3]) -> Option<Profile> {
    let mut pts: Vec<P3> = Vec::new();
    for s in path {
        match s {
            Seg3::Line { a, b } => pts.extend([*a, *b]),
            Seg3::Arc { a, m, b } => pts.extend([*a, *m, *b]),
            Seg3::Circle { c, n, r } => { let ax = Ax::new(*c, *n, None); pts.extend([*c, madd(*c, ax.x, *r), madd(*c, ax.y, *r)]) }
            Seg3::Ellipse { c, a, b, .. } => pts.extend([*c, add(*c, *a), add(*c, *b)]),
            Seg3::Spline { poles } => pts.extend(poles),
        }
    }
    let o = pts[0];
    let far = pts.iter().copied().max_by(|a, b| dist(*a, o).total_cmp(&dist(*b, o)))?;
    let x = sub(far, o);
    let size = len(x);
    let n = pts.iter().map(|p| cross(x, sub(*p, o))).max_by(|a, b| len(*a).total_cmp(&len(*b)))?;
    let n = if len(n) > 1e-9 * size * size { unit(n) } else { Ax::new(o, x, None).x };
    if pts.iter().any(|p| dot(sub(*p, o), n).abs() > 1e-10 + 1e-13 * size) {
        return None;
    }
    let ax = Ax::new(o, n, Some(x));
    let p = |q: &P3| { let l = ax.local(*q); [l[0], l[1]] };
    let v = |q: &P3| [dot(*q, ax.x), dot(*q, ax.y)];
    let l = path
        .iter()
        .map(|s| Some(match s {
            Seg3::Line { a, b } => Seg2::Line { a: p(a), b: p(b) },
            Seg3::Arc { a, m, b } => Seg2::Arc { a: p(a), m: p(m), b: p(b) },
            Seg3::Circle { c, r, .. } => Seg2::Circle { c: p(c), r: *r },
            Seg3::Spline { poles } => Seg2::Spline { poles: poles.iter().map(p).collect() },
            Seg3::Ellipse { c, a, b, from, turn } => {
                if dot(*a, *b).abs() > 1e-12 * dot(*a, *a) || !(len(*a) >= len(*b)) {
                    return None;
                }
                let s = dot(cross(*a, *b), n).signum();
                Seg2::Ellipse { c: p(c), major: v(a), minor: len(*b), arc: Some((from * s, turn * s)) }
            }
        }))
        .collect::<Option<Vec<_>>>()?;
    Some(Profile { o, n, x: ax.x, loops: vec![l] })
}

/// The normal of the plane halfway between the pieces k and the one behind it.
fn halfway(run: &Run, k: usize) -> P3 { unit(add(run.piece(k).tangents().1, run.piece((k + 1) % run.count()).tangents().0)) }

/// The outline taken round the corner behind piece k, or back.
fn cornered(run: &Run, k: usize, s: &Outline, back: bool) -> Outline {
    let (a, b) = (run.piece(k).tangents().1, run.piece((k + 1) % run.count()).tangents().0);
    let o = run.piece(k).b();
    let t = if back { tilt(b, a) } else { tilt(a, b) };
    s.moved(&Motion { pt: &|p| add(o, t(sub(p, o))), dir: &|d| t(d) })
}

fn at_leg(run: &Run, p: &super::path::Stretch, s: f64) -> Place { run.place(run.leg(s, false).clamp(p.at, p.at + p.n - 1), s) }

/// How the outline is turned against the carried frame, and its size, at a place; and how fast
/// both change by the length.
#[derive(Clone, Copy, Debug)]
struct Turned {
    phi: f64,
    dphi: f64,
    size: f64,
    dsize: f64,
}

struct Spin {
    all: f64,
    twist: f64,
    scale: f64,
    guide: Option<Beside>,
}

impl Spin {
    fn at(&self, run: &Run, p: &super::path::Stretch, s: f64) -> Turned {
        let (d, g) = (self.twist / self.all, (self.scale - 1.0) / self.all);
        let own = Turned { phi: d * s, dphi: d, size: 1.0 + g * s, dsize: g };
        let Some(b) = &self.guide else { return own };
        let w = b.at(&at_leg(run, p, s), s);
        Turned { phi: own.phi + w.phi, dphi: own.dphi + w.dphi, size: own.size * w.size, dsize: own.size * w.dsize + own.dsize * w.size }
    }
}

/// The motion of the outline from one place to another.
struct Moved {
    a: Place,
    b: Place,
    f: Turned,
    t: Turned,
}

impl Moved {
    fn outline(&self, s: &Outline) -> Outline {
        let (a, b) = (&self.a, &self.b);
        let (sn, cs) = (self.t.phi - self.f.phi).sin_cos();
        let (x, y) = (add(mul(b.x, cs), mul(b.y, sn)), sub(mul(b.y, cs), mul(b.x, sn)));
        let dir = |d: P3| add(add(mul(x, dot(d, a.x)), mul(y, dot(d, a.y))), mul(b.t, dot(d, a.t)));
        let g = self.t.size / self.f.size;
        let m = s.moved(&Motion { pt: &|p| add(b.g, dir(sub(p, a.g))), dir: &dir });
        if g == 1.0 { m } else { resized(&m, b.g, g) }
    }
}

/// The outline grown by a factor about a point.
fn resized(s: &Outline, o: P3, k: f64) -> Outline {
    let pt = |p: P3| madd(o, sub(p, o), k);
    let piece = |p: &Piece| match &p.c {
        Curve::Line { .. } => Piece::line(pt(p.a()), pt(p.b())),
        Curve::Circle { ax, r } => Piece { c: Curve::Circle { ax: Ax { o: pt(ax.o), ..*ax }, r: r * k }, ..*p },
        Curve::Ellipse { ax, a, b } => Piece { c: Curve::Ellipse { ax: Ax { o: pt(ax.o), ..*ax }, a: a * k, b: b * k }, ..*p },
        Curve::Nurbs(_) => Piece { c: p.c.moved(&Motion { pt: &pt, dir: &|d| d }), ..*p },
    };
    Outline { ax: Ax { o: pt(s.ax.o), ..s.ax }, shapes: s.shapes.iter().map(|s| s.iter().map(|l| l.iter().map(piece).collect()).collect()).collect() }
}

/// Rails and walls of a loop on a stretch where no elementary surface follows the motion.
fn fitted(run: &Run, p: &super::path::Stretch, spin: &Spin, a: &[Piece], b: &[Piece]) -> R<(Vec<Rail>, Vec<Option<Wall>>)> {
    let f0 = at_leg(run, p, p.s0);
    let t0 = spin.at(run, p, p.s0);
    let mut ku = Vec::new();
    let mut cols: Vec<Vec<P3>> = Vec::new();
    for q in a {
        let (br, deg, s) = common(&[q]);
        let kn = knots(&br, deg, if deg == 7 { 4 } else { 1 });
        cols.push(knit(&br, &s[0], &kn));
        ku.push(kn);
    }
    let n = a.len();
    for j in 0..n {
        let q = cols[(j + 1) % n][0];
        *cols[j].last_mut().unwrap() = q;
    }
    let own: Vec<P3> = cols.concat().iter().map(|q| { let d = sub(*q, f0.g); [dot(d, f0.x), dot(d, f0.y), dot(d, f0.t)] }).collect();
    let at = |s: f64| -> R<Vec<P3>> {
        let (f, t) = (at_leg(run, p, s), spin.at(run, p, s));
        let (sn, cs) = (t.phi - t0.phi).sin_cos();
        let g = t.size / t0.size;
        let (x, y) = (add(mul(f.x, cs), mul(f.y, sn)), sub(mul(f.y, cs), mul(f.x, sn)));
        Ok(own.iter().map(|q| madd(f.g, add(add(mul(x, q[0]), mul(y, q[1])), mul(f.t, q[2])), g)).collect())
    };
    // Along a line without a twist the outline only grows: straight walls.
    let line = p.n == 1 && run.piece(p.at).is_line();
    let (kv, rows) = if line && spin.twist == 0.0 && spin.guide.is_none() {
        let (x, y) = (at(p.s0)?, at(p.s1)?);
        (knots(&[p.s0, p.s1], 1, 1), x.into_iter().zip(y).map(|(x, y)| vec![x, y]).collect())
    } else {
        let mut joints: Vec<Joint> = (p.at + 1..p.at + p.n).map(|k| Joint { t: run.start(k), smooth: 1 }).collect();
        if let Some(b) = &spin.guide {
            joints.extend(b.joints.iter().map(|&t| Joint { t, smooth: 1 }));
        }
        fit(p.s0, p.s1, &joints, FIT, &mut |s| at(s))?
    };
    let mut it = rows.into_iter();
    let sides: Vec<Side> = ku.iter().map(|k| Side { ku: k.clone(), rows: it.by_ref().take(k.n()).collect() }).collect();
    step(a, b, [false; 2], &sides, &kv)
}

/// A curve beside the path, met in the plane across the path at each place.
struct Beside {
    g: Run,
    scales: bool,
    /// At even lengths of the path: the guide's length there and the angle seen from the path.
    at: Vec<(f64, f64)>,
    all: f64,
    rho: f64,
    joints: Vec<f64>,
}

const MARKS: usize = 512;

impl Beside {
    fn new(path: &[Seg3], run: &Run, scales: bool) -> R<Beside> {
        let g = Run::new(path).map_err(|e| format!("sweep: the guide is not usable: {e}"))?;
        for k in 0..g.count() - 1 {
            if g.bend(k) > 1e-7 {
                return Err("sweep: the guide has a corner; round it".into());
            }
        }
        let short = || "sweep: the guide ends before the path; it must reach the planes across the path at both its ends".to_string();
        let first = run.place(0, 0.0);
        let near = |g: &Run| g.crossings(first.g, first.t).into_iter().min_by(|a, b| dist(g.point(*a), first.g).total_cmp(&dist(g.point(*b), first.g)));
        let s = near(&g).ok_or_else(short)?;
        let forward = |g: &Run, s: f64| dot(g.along(s).1, first.t) > 0.0;
        let (g, s) = if forward(&g, s) { (g, s) } else { let g = g.reversed()?; let s = near(&g).ok_or_else(short)?; (g, s) };
        let mut b = Beside { g, scales, at: Vec::new(), all: run.length(), rho: 1.0, joints: Vec::new() };
        let mut last = (s, 0.0);
        for k in 0..=MARKS {
            let l = run.length() * k as f64 / MARKS as f64;
            // Between two marks the crossing moves in small steps.
            for i in 1..=if k == 0 { 1 } else { 8 } {
                let l = if k == 0 { 0.0 } else { l - run.length() / MARKS as f64 * (1.0 - i as f64 / 8.0) };
                let f = run.place(run.leg(l, false), l);
                let s = b.meet(&f, last.0)?;
                let w = sub(b.g.point(s), f.g);
                if !(len(w) > 1e-3 * (1.0 + b.rho)) && k > 0 || !(len(w) > 100.0 * TOL) {
                    return Err("sweep: the guide touches the path".into());
                }
                let a = dot(w, f.y).atan2(dot(w, f.x));
                let a = if k == 0 { a } else { last.1 + (a - last.1 + PI).rem_euclid(TAU) - PI };
                if (a - last.1).abs() > 1.0 && k > 0 {
                    return Err("sweep: the guide winds round the path too quickly".into());
                }
                last = (s, a);
                if k == 0 { b.rho = len(w) }
            }
            b.at.push(last);
        }
        // Where the guide passes from one segment to the next.
        for k in 1..b.g.count() {
            let s = b.g.start(k);
            let Some(i) = b.at.windows(2).position(|w| w[0].0 < s && s <= w[1].0) else { continue };
            let h = run.length() / MARKS as f64;
            let (mut x, mut y) = (h * i as f64, h * (i + 1) as f64);
            for _ in 0..60 {
                let m = 0.5 * (x + y);
                let f = run.place(run.leg(m, false), m);
                if b.meet(&f, s)? < s { x = m } else { y = m }
            }
            b.joints.push(0.5 * (x + y));
        }
        Ok(b)
    }

    /// The guide's length where it crosses the plane across the path at f, from a near one.
    fn meet(&self, f: &Place, mut s: f64) -> R<f64> {
        for _ in 0..30 {
            // Beyond an end the guide goes on straight, and must come back.
            let c = s.clamp(0.0, self.g.length());
            let (g, t) = self.g.along(c);
            let v = dot(t, f.t);
            if !(v > 0.02) {
                return Err("sweep: the guide runs across the path or back; it must go along with it".into());
            }
            let step = dot(sub(madd(g, t, s - c), f.g), f.t) / v;
            s -= step;
            if step.abs() < 1e-13 * (1.0 + self.g.length()) {
                break;
            }
        }
        if !(s > -1e-6 && s < self.g.length() + 1e-6) {
            return Err("sweep: the guide ends before the path; it must reach the planes across the path at both its ends".into());
        }
        Ok(s)
    }

    fn at(&self, f: &Place, l: f64) -> Turned {
        let k = ((l / self.all * MARKS as f64).round().max(0.0) as usize).min(MARKS);
        let (s, a0) = self.at[k];
        let s = self.meet(f, s).unwrap_or(s);
        let c = s.clamp(0.0, self.g.length());
        let (g, t) = self.g.along(c);
        let w = sub(madd(g, t, s - c), f.g);
        let r = len(w);
        let a = dot(w, f.y).atan2(dot(w, f.x));
        let phi = a0 + (a - a0 + PI).rem_euclid(TAU) - PI;
        // The crossing goes along the guide so that it stays in the plane.
        let dw = sub(mul(t, (1.0 - dot(w, f.k)) / dot(t, f.t)), f.t);
        let side = sub(mul(f.y, a.cos()), mul(f.x, a.sin()));
        let dphi = dot(dw, side) / r;
        let (size, dsize) = if self.scales { (r / self.rho, dot(dw, w) / (r * self.rho)) } else { (1.0, 0.0) };
        Turned { phi, dphi, size, dsize }
    }
}
