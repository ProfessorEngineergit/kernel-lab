//! Lofts with more to say than the outlines: how the walls leave the first and the last one, points
//! in place of outlines, curves in space the walls pass through, a centre line the outlines are
//! carried along, and lofts that come back to their start.
//!
//! The outline at a height is a mix of the given ones (`Blend`), in space or in the frame carried
//! along the centre line. Guides then move it: the points where they touch the outlines are corners
//! of the walls, and at every height one linear map brings these corners to the guides; what is
//! left goes over evenly from guide to guide. The map changes as little as it can: the side away
//! from all guides stays, and across two opposite guides nothing moves. Or it keeps the outline's
//! shape: two guides then turn and scale it as a whole, so that a round one stays round.

use super::blend::Blend;
use super::build::*;
use super::check::{finish, Expect, OFF};
use super::face::outline;
use super::fit::{fit, through, value, Joint};
use super::loft::{around, at_share, hangers, loft, matched, Section};
use super::path::{tilt, Run, Seg3};
use super::seg::*;
use super::skin::{stations, step, straight, tip_pieces, Side};
use super::track::{knit, knots, needs, spans, FIT};
use super::{Outline, Profile};
use crate::gbrep::GBrep;
use crate::geom::*;

/// What a loft goes through.
pub enum LoftSection<'a> {
    Profile(&'a Profile),
    /// A flat face of a solid.
    Face(&'a GBrep, usize),
    /// Only as the first or the last one.
    Point(P3),
}

/// How the walls leave the first outline and arrive at the last. The strength (1 is a good start)
/// says how far they keep to that direction.
#[derive(Default)]
pub enum LoftEnd<'a> {
    #[default]
    Free,
    /// Square to the outline's plane.
    Square(f64),
    /// At an angle (radians) to that, outwards where the loft goes on.
    Angle(f64, f64),
    /// In a given direction at each point of the outline.
    Along(&'a dyn Fn(P3) -> P3, f64),
    /// Tangent to the faces beside the face that is the outline.
    Tangent(f64),
    /// At a point: round, tangent to the plane with this normal.
    Plane(P3, f64),
    /// At a point: along the straight lines from the outline next to it, like a cone.
    Straight(f64),
}

#[derive(Default)]
pub struct LoftOptions<'a> {
    /// Straight lines from each outline to the next.
    pub ruled: bool,
    pub start: LoftEnd<'a>,
    pub end: LoftEnd<'a>,
    /// Curves that touch every outline.
    pub guides: Vec<Vec<Seg3>>,
    /// Guides scale the outline as a whole instead of only the way they lead.
    pub keep_shape: bool,
    pub centre: Option<Vec<Seg3>>,
    /// Back from the last outline to the first.
    pub closed: bool,
}

/// Directions must rise at least this much from the outline's plane.
const LOW: f64 = 1e-3;
/// Most a direction may lean, as a multiple of its rise.
const LEAN: f64 = 50.0;

/// The solid through the sections, in order.
pub fn loft_with(sections: &[LoftSection], o: &LoftOptions) -> Result<GBrep, String> {
    let n = sections.len();
    let free = |e: &LoftEnd| matches!(e, LoftEnd::Free);
    let plain = !o.closed && free(&o.start) && free(&o.end) && o.guides.is_empty() && o.centre.is_none();
    if plain && sections.iter().all(|s| matches!(s, LoftSection::Profile(_))) {
        let p: Vec<Profile> = sections.iter().filter_map(|s| match s { LoftSection::Profile(p) => Some((*p).clone()), _ => None }).collect();
        return loft(&p, o.ruled);
    }
    if n < 2 {
        return Err("loft: two outlines at least".into());
    }
    if o.closed && n < 3 {
        return Err("loft: a closed loft needs three outlines at least".into());
    }
    if o.ruled && !(o.guides.is_empty() && o.centre.is_none() && free(&o.start) && free(&o.end)) {
        return Err("loft: straight walls follow no guides and no directions; choose a smooth loft".into());
    }
    if o.closed && !(o.guides.is_empty() && o.centre.is_none() && free(&o.start) && free(&o.end)) {
        return Err("loft: a closed loft has no ends to give a direction, and takes no guides".into());
    }
    let mut outs: Vec<Option<Outline>> = Vec::new();
    let mut c: Vec<P3> = Vec::new();
    for (k, s) in sections.iter().enumerate() {
        let out = match s {
            LoftSection::Profile(p) => Outline::new(p)?,
            LoftSection::Face(g, f) => outline(g, *f)?,
            LoftSection::Point(p) => {
                if o.closed || (k > 0 && k + 1 < n) {
                    return Err("loft: a point can only be the first or the last section".into());
                }
                if !p.iter().all(|x| x.is_finite()) {
                    return Err("loft: a point that is no number".into());
                }
                outs.push(None);
                c.push(*p);
                continue;
            }
        };
        if out.shapes.len() != 1 {
            return Err("loft: an outline of several regions".into());
        }
        c.push(out.centre());
        outs.push(Some(out));
    }
    let tip = [outs[0].is_none(), outs[n - 1].is_none()];
    let first = tip[0] as usize;
    let holes = outs.iter().flatten().map(|s| s.shapes[0].len()).collect::<Vec<_>>();
    if holes.is_empty() {
        return Err("loft: an outline is needed between two points".into());
    }
    if holes.iter().any(|h| *h != holes[0]) {
        return Err("loft: outlines with different numbers of holes".into());
    }
    if holes[0] > 1 && (tip[0] || tip[1]) {
        return Err("loft: the holes of an outline cannot end in the point the loft ends in; loft without them and cut them out".into());
    }
    let centre = o.centre.as_ref().map(|p| Centre::new(p, &outs, &c)).transpose()?;
    // Every outline faces the way its middle goes, or the centre line.
    for k in 0..n {
        let Some(s) = outs[k].take() else { continue };
        let way = match &centre {
            Some(l) => l.run.place(l.run.leg(l.v[k], k + 1 == n), l.v[k]).t,
            None if o.closed => sub(c[(k + 1) % n], c[(k + n - 1) % n]),
            None => sub(c[(k + 1).min(n - 1)], c[k.max(1) - 1]),
        };
        let mut f = dot(s.ax.z, way);
        if !(len(way) > 10.0 * TOL) {
            return Err("loft: two outlines in one place".into());
        }
        // A wall that is given a direction may first go another way than to the next outline: out
        // of a solid's face, or along the normal of an outline whose plane holds the way.
        let given = centre.is_none() && n > 1 && ((k == 0 && !free(&o.start)) || (k + 1 == n && !free(&o.end)));
        let face = matches!(sections[k], LoftSection::Face(..));
        if given && f.abs() <= if face { 0.5 } else { 0.02 } * len(way) {
            f = if face && k > 0 { -1.0 } else { 1.0 };
        } else if !(f.abs() > 0.02 * len(way)) {
            return Err("loft: the way of the loft lies in an outline's plane; let the walls leave it square, or give a centre line".into());
        }
        outs[k] = Some(if f < 0.0 { s.flipped() } else { s });
    }
    let planes: Vec<Option<Ax>> = outs.iter().map(|s| s.as_ref().map(|s| s.ax)).collect();
    let middles: Vec<P3> = (first..n - tip[1] as usize).map(|k| c[k]).collect();
    let loops = around(outs.into_iter().flatten().collect(), &middles)?;
    let mut guides = placed(o, &loops, &planes, sections)?;
    let explained = |e: String| {
        if !e.contains("folds") && !e.contains("crosses") {
            return e;
        }
        let ends = [&o.start, &o.end];
        let more = if n > 2 && (0..2).any(|e| tip[e] && free(ends[e])) {
            "end straight at the point, or loft ruled"
        } else if o.centre.is_none() && planes[0].zip(planes[n - 1]).is_some_and(|(a, b)| dot(a.z, b.z) < 0.0) {
            "the loft turns back on itself: give a centre line, or an outline in the middle"
        } else if ends.iter().any(|e| !free(e)) {
            "use a smaller strength at the ends, or a direction that leans less"
        } else if !o.guides.is_empty() || o.centre.is_some() {
            "the guides or the centre line bend too much for these outlines"
        } else {
            "move the outlines apart, or loft ruled"
        };
        format!("loft: {}; {more}", e.trim_start_matches("loft: "))
    };
    let mut strips = Vec::new();
    for (i, mut secs) in loops.into_iter().enumerate() {
        let g: Vec<Guide> = guides.iter_mut().filter(|g| g.on == i).map(|g| Guide { on: i, run: g.run.take(), touch: std::mem::take(&mut g.touch) }).collect();
        let at = if g.is_empty() {
            if secs.len() > 1 {
                matched(&mut secs)?;
            }
            if o.closed && !comes_round(&secs) {
                return Err("loft: the last outline is turned against the first".into());
            }
            Vec::new()
        } else {
            fastened(&mut secs, &g, first)?
        };
        strips.push(Skin { o, sections, planes: &planes, c: &c, tip, secs: &secs, centre: centre.as_ref(), guides: g, at }.strip().map_err(&explained)?);
    }
    let caps = |k: usize| planes[k].map(|a| if k == 0 { Ax { o: a.o, z: mul(a.z, -1.0), x: a.x, y: mul(a.y, -1.0) } } else { a });
    let g = closed_by(&[strips], (!o.closed).then(|| [caps(0), caps(n - 1)]))?;
    finish(g, Expect { volume: None, apart: false, off: OFF }).map_err(explained)
}

/// Whether the last outline's pieces lie to the first one's as they do to the ones before.
fn comes_round(s: &[Section]) -> bool {
    let (a, b) = (&s[s.len() - 1], &s[0]);
    let m = a.l.len();
    let turn = tilt(a.ax.z, b.ax.z);
    let p: Vec<P3> = a.l.iter().map(|p| mul(turn(sub(p.a(), a.c)), 1.0 / a.r)).collect();
    let q: Vec<P3> = b.l.iter().map(|p| mul(sub(p.a(), b.c), 1.0 / b.r)).collect();
    let cost = |k: usize| (0..m).map(|i| { let d = sub(p[i], q[(i + k) % m]); dot(d, d) }).sum::<f64>();
    let own = cost(0);
    (1..m).all(|k| own <= cost(k) + 1e-9) && (m > 1 || own < 0.5)
}

// The centre line.

struct Centre {
    run: Run,
    /// Lengths at which the outlines are.
    v: Vec<f64>,
}

impl Centre {
    fn new(p: &[Seg3], outs: &[Option<Outline>], c: &[P3]) -> R<Centre> {
        let run = Run::new(p)?;
        if run.ring {
            return Err("loft: a centre line that closes in itself".into());
        }
        for k in 0..run.count() - 1 {
            if run.bend(k) > 1e-7 {
                return Err("loft: the centre line has a corner; round it, or loft in parts".into());
            }
        }
        let n = outs.len();
        let find = |run: &Run| -> R<Vec<f64>> {
            (0..n)
                .map(|k| {
                    let Some(s) = &outs[k] else {
                        let v = run.nearest(c[k]);
                        return if dist(run.point(v), c[k]) <= 1e-6 { Ok(v) } else { Err("loft: the centre line misses the point the loft ends in".into()) };
                    };
                    let at = run.crossings(s.ax.o, s.ax.z);
                    at.into_iter().min_by(|a, b| dist(run.point(*a), c[k]).total_cmp(&dist(run.point(*b), c[k]))).ok_or_else(|| "loft: the centre line does not reach an outline's plane".into())
                })
                .collect()
        };
        let mut v = find(&run)?;
        let mut run = run;
        if v[0] > v[n - 1] {
            run = run.reversed()?;
            v = find(&run)?;
        }
        if v.windows(2).any(|w| !(w[1] - w[0] > 10.0 * TOL)) {
            return Err("loft: the centre line does not meet the outlines in their order".into());
        }
        Ok(Centre { run, v })
    }
}

// Guides.

struct Guide {
    /// The loop it runs on.
    on: usize,
    run: Option<Run>,
    /// Per section: its length there, the touched piece and parameter, and what is missing to
    /// the outline.
    touch: Vec<Touch>,
}

#[derive(Clone, Copy, Debug)]
struct Touch {
    s: f64,
    piece: usize,
    t: f64,
    miss: P3,
}

fn placed(o: &LoftOptions, loops: &[Vec<Section>], planes: &[Option<Ax>], sections: &[LoftSection]) -> R<Vec<Guide>> {
    let n = planes.len();
    let first = planes[0].is_none() as usize;
    o.guides
        .iter()
        .enumerate()
        .map(|(i, path)| {
            let name = |s: &str| format!("loft: guide {} {s}", i + 1);
            let run = Run::new(path).map_err(|e| name(&format!("is not usable: {e}")))?;
            for k in 0..run.count() - 1 {
                if run.bend(k) > 1e-7 {
                    return Err(name("has a corner; round it, or loft in parts"));
                }
            }
            let find = |run: &Run| -> R<Vec<(usize, Touch)>> {
                (0..n)
                    .map(|k| {
                        let Some(ax) = &planes[k] else {
                            let LoftSection::Point(p) = &sections[k] else { return Err("loft: sections".into()) };
                            let s = run.nearest(*p);
                            let q = run.point(s);
                            if dist(q, *p) > 1e-6 {
                                return Err(name("misses the point the loft ends in"));
                            }
                            return Ok((usize::MAX, Touch { s, piece: 0, t: 0.0, miss: sub(*p, q) }));
                        };
                        let mut hits: Vec<(f64, usize, Touch)> = Vec::new();
                        for s in run.crossings(ax.o, ax.z) {
                            let q = run.point(s);
                            let near = loops.iter().enumerate().flat_map(|(l, secs)| secs[k - first].l.iter().enumerate().map(move |(j, p)| (l, j, p)));
                            let best = near
                                .map(|(l, j, p)| {
                                    let t = foot(p, q);
                                    let at = p.c.at(t);
                                    (dist(at, q), l, Touch { s, piece: j, t, miss: sub(at, q) })
                                })
                                .min_by(|a, b| a.0.total_cmp(&b.0))
                                .unwrap();
                            hits.push(best);
                        }
                        let least = hits.iter().map(|h| h.0).fold(f64::INFINITY, f64::min);
                        hits.retain(|h| h.0 <= 1e-6);
                        match hits.as_slice() {
                            [h] => Ok((h.1, h.2)),
                            [] if least.is_finite() => Err(name(&format!("does not touch outline {}: it passes at {least:.3e}", k + 1))),
                            [] => Err(name(&format!("does not reach the plane of outline {}", k + 1))),
                            _ => Err(name(&format!("touches outline {} more than once", k + 1))),
                        }
                    })
                    .collect()
            };
            let mut run = run;
            let mut hits = find(&run)?;
            if hits[0].1.s > hits[n - 1].1.s {
                run = run.reversed()?;
                hits = find(&run)?;
            }
            if hits.windows(2).any(|w| !(w[1].1.s - w[0].1.s > 10.0 * TOL)) {
                return Err(name("does not touch the outlines in their order"));
            }
            let on = hits.iter().map(|h| h.0).find(|h| *h != usize::MAX).unwrap();
            if hits.iter().any(|h| h.0 != on && h.0 != usize::MAX) {
                return Err(name("runs from an outline to a hole"));
            }
            Ok(Guide { on, run: Some(run), touch: hits.into_iter().map(|h| h.1).collect() })
        })
        .collect()
}

/// The parameter of a piece's nearest point.
fn foot(p: &Piece, q: P3) -> f64 {
    let t = |i: usize| p.t0 + (p.t1 - p.t0) * i as f64 / 32.0;
    let i = (0..=32).min_by(|a, b| dist(p.c.at(t(*a)), q).total_cmp(&dist(p.c.at(t(*b)), q))).unwrap();
    let mut x = p.c.project(q, Some(t(i)));
    if let Some(w) = p.c.period() {
        while x < p.t0 - 1e-9 { x += w }
        while x > p.t1 + 1e-9 { x -= w }
    }
    let x = x.clamp(p.t0, p.t1);
    if dist(p.c.at(x), q) <= dist(p.c.at(t(i)), q) { x } else { t(i) }
}

/// Cuts the sections where the guides touch them, brings each stretch between two guides to the
/// same count of pieces, and tells at which piece's start each guide is. `first` is the first
/// outline's place among the sections.
fn fastened(secs: &mut [Section], guides: &[Guide], first: usize) -> R<Vec<usize>> {
    let mut order: Vec<usize> = Vec::new();
    // Per section, per stretch, its pieces.
    let mut all: Vec<Vec<Vec<Piece>>> = Vec::new();
    for (k, s) in secs.iter().enumerate() {
        let at = |g: usize| guides[g].touch[k + first];
        let mut o: Vec<usize> = (0..guides.len()).collect();
        o.sort_by(|a, b| (at(*a).piece, at(*a).t).partial_cmp(&(at(*b).piece, at(*b).t)).unwrap());
        // At the last piece's end is the first one's start.
        let z = o.iter().position(|g| *g == 0).unwrap();
        o.rotate_left(z);
        if k == 0 {
            order = o.clone();
        } else if o != order {
            return Err("loft: the guides change places between two outlines".into());
        }
        // The loop cut open at each guide.
        let mut cut: Vec<Piece> = Vec::new();
        let mut marks: Vec<(usize, usize)> = Vec::new();
        for (j, p) in s.l.iter().enumerate() {
            let mut ts: Vec<(f64, Option<usize>)> = vec![(p.t0, None)];
            let mut on: Vec<(f64, usize)> = (0..guides.len()).filter(|g| at(*g).piece == j).map(|g| (at(g).t, g)).collect();
            on.sort_by(|a, b| a.0.total_cmp(&b.0));
            for (t, g) in on {
                let q = p.c.at(t);
                if p.whole() && s.l.len() == 1 {
                    ts.push((t, Some(g)));
                } else if dist(q, p.a()) <= 10.0 * TOL {
                    ts[0].1 = both(ts[0].1, g)?;
                } else if dist(q, p.b()) <= 10.0 * TOL {
                    ts.push((p.t1, Some(g)));
                } else {
                    ts.push((t, Some(g)));
                }
            }
            if p.whole() && s.l.len() == 1 {
                ts.remove(0);
                let whole = p.t1 - p.t0;
                for i in 0..ts.len() {
                    let (a, b) = (ts[i].0, if i + 1 < ts.len() { ts[i + 1].0 } else { ts[0].0 + whole });
                    if dist(p.c.at(a), p.c.at(b)) <= 10.0 * TOL && ts.len() > 1 {
                        return Err("loft: two guides touch an outline in one place".into());
                    }
                    marks.push((cut.len(), ts[i].1.unwrap()));
                    cut.push(if ts.len() == 1 { p.restarted(a) } else { p.part(a, b).normal() });
                }
                continue;
            }
            for i in 0..ts.len() {
                if let Some(g) = ts[i].1 {
                    marks.push((cut.len(), g));
                }
                let b = if i + 1 < ts.len() { ts[i + 1].0 } else { p.t1 };
                if b > ts[i].0 && (ts.len() == 1 || dist(p.c.at(ts[i].0), p.c.at(b)) > 10.0 * TOL) {
                    cut.push(if ts.len() == 1 { p.clone() } else { p.part(ts[i].0, b) });
                }
            }
        }
        let m = cut.len();
        marks.iter_mut().for_each(|x| x.0 %= m);
        marks.sort();
        if marks.windows(2).any(|w| w[0].0 == w[1].0) {
            return Err("loft: two guides touch an outline in one place".into());
        }
        let z = marks.iter().position(|x| x.1 == 0).unwrap();
        marks.rotate_left(z);
        if marks.iter().map(|x| x.1).ne(order.iter().copied()) {
            return Err("loft: the guides change places between two outlines".into());
        }
        let g = marks.len();
        all.push((0..g).map(|i| {
            let (a, b) = (marks[i].0, if g == 1 { marks[0].0 + m } else { marks[(i + 1) % g].0 });
            let b = if b <= a { b + m } else { b };
            (a..b).map(|j| cut[j % m].clone()).collect()
        }).collect());
    }
    let mut starts = vec![0; guides.len()];
    let mut at = 0;
    let mut out: Vec<Vec<Piece>> = vec![Vec::new(); secs.len()];
    for (i, g) in order.iter().enumerate() {
        starts[*g] = at;
        let r = (0..secs.len()).max_by_key(|&k| (all[k][i].len(), secs.len() - k)).unwrap();
        let want = shares(&all[r][i]);
        for k in 0..secs.len() {
            out[k].extend(divided(&all[k][i], &want));
        }
        at += want.len() + 1;
    }
    for (s, l) in secs.iter_mut().zip(out) {
        s.l = l;
    }
    Ok(starts)
}

fn both(a: Option<usize>, g: usize) -> R<Option<usize>> {
    if a.is_some() { Err("loft: two guides touch an outline in one place".into()) } else { Ok(Some(g)) }
}

/// Where a chain's inner corners are, as shares of its length.
fn shares(l: &[Piece]) -> Vec<f64> {
    let w: Vec<f64> = l.iter().map(|p| p.length()).collect();
    let all: f64 = w.iter().sum();
    let mut s = 0.0;
    w[..w.len() - 1].iter().map(|x| { s += x; s / all }).collect()
}

/// A chain with as many inner corners as wanted: its own go to the nearest wanted ones in order,
/// the others are put in between by length.
fn divided(l: &[Piece], want: &[f64]) -> Vec<Piece> {
    let have = shares(l);
    let (n, m) = (have.len(), want.len());
    if n == m {
        return l.to_vec();
    }
    // f[i][j]: the first i corners given to some of the first j places.
    let mut f = vec![vec![f64::INFINITY; m + 1]; n + 1];
    f[0].fill(0.0);
    for i in 1..=n {
        for j in i..=m {
            f[i][j] = f[i][j - 1].min(f[i - 1][j - 1] + (have[i - 1] - want[j - 1]).powi(2));
        }
    }
    let mut at = vec![0; n + 2];
    at[n + 1] = m + 1;
    let mut j = m;
    for i in (1..=n).rev() {
        while j > i && f[i][j - 1] <= f[i][j] { j -= 1 }
        at[i] = j;
        j -= 1;
    }
    // Piece i covers the places from its first corner to its second.
    let x = |j: usize| if j == 0 { 0.0 } else if j == m + 1 { 1.0 } else { want[j - 1] };
    let mut out = Vec::new();
    for (i, p) in l.iter().enumerate() {
        let (a, b) = (at[i], at[i + 1]);
        let mut t = p.t0;
        for j in a..b {
            let t1 = if j + 1 == b { p.t1 } else { at_share(p, (x(j + 1) - x(a)) / (x(b) - x(a))) };
            out.push(if b - a == 1 { p.clone() } else { p.part(t, t1) });
            t = t1;
        }
    }
    out
}

// The walls of one loop.

struct Skin<'a> {
    o: &'a LoftOptions<'a>,
    sections: &'a [LoftSection<'a>],
    planes: &'a [Option<Ax>],
    c: &'a [P3],
    tip: [bool; 2],
    /// The outlines' loops, without the points.
    secs: &'a [Section],
    centre: Option<&'a Centre>,
    guides: Vec<Guide>,
    /// The piece at whose start each guide is.
    at: Vec<usize>,
}

/// The pieces of all sections as poles: per piece, per section (or direction), per pole across.
struct Columns {
    ku: Vec<Knots>,
    p: Vec<Vec<Vec<P3>>>,
    /// Directions at the start and at the end.
    d: [Option<Vec<Vec<P3>>>; 2],
}

impl Skin<'_> {
    fn pieces(&self, k: usize) -> Option<&Vec<Piece>> {
        let i = k.wrapping_sub(self.tip[0] as usize);
        self.secs.get(i).map(|s| &s.l)
    }

    fn strip(self) -> R<Strip> {
        let n = self.planes.len();
        let m = self.secs[0].l.len();
        let ends: Vec<Vec<Piece>> = (0..n).map(|k| self.pieces(k).cloned().unwrap_or_else(|| tip_pieces(self.c[k], m))).collect();
        let count = if self.o.closed { 1 } else { 2 };
        if self.o.ruled {
            let mut s = Strip { sec: ends.clone(), tip: self.tip, ..Default::default() };
            for k in 0..if self.o.closed { n } else { n - 1 } {
                let (r, w) = straight(&ends[k], &ends[(k + 1) % n], [k == 0 && self.tip[0], k + 2 == n && self.tip[1]])?;
                s.rail.push(r);
                s.wall.push(w);
            }
            return Ok(s);
        }
        let clamp = [!matches!(self.o.start, LoftEnd::Free), !matches!(self.o.end, LoftEnd::Free)];
        let v = match self.centre {
            Some(c) => c.v.clone(),
            None => self.heights()?,
        };
        let blend = Blend::new(&v, clamp, self.o.closed, true)?;
        let cols = self.columns(&v)?;
        // How much of each guide's leftover each pole takes.
        let shares = self.shares(&cols)?;
        if self.guides.is_empty() && self.centre.is_none() {
            let sides: Vec<Side> = (0..m)
                .map(|j| {
                    let rows = (0..cols.ku[j].n()).map(|i| blend.w.iter().map(|w| cols.mix(j, i, w)).collect()).collect();
                    Side { ku: cols.ku[j].clone(), rows }
                })
                .collect();
            let (r, w) = step(&ends[0], &ends[if self.o.closed { 0 } else { n - 1 }], self.tip, &sides, &blend.kv)?;
            return Ok(Strip { sec: if count == 1 { vec![ends[0].clone()] } else { vec![ends[0].clone(), ends[n - 1].clone()] }, rail: vec![r], wall: vec![w], tip: self.tip });
        }
        let base = self.base(&cols, &blend, &v)?;
        let drive = self.drive(&cols, &v, clamp, &base, shares)?;
        let mut joints: Vec<Joint> = blend.inner.iter().map(|&t| Joint { t, smooth: 2 }).collect();
        if let Some(d) = &drive {
            joints.extend(d.joints()?);
        }
        // Where the centre line's curvature jumps, the walls have an edge.
        let mut cuts = vec![v[0]];
        if let Some(c) = self.centre {
            let reach = 2.0 * self.secs.iter().map(|s| s.r).fold(0.0, f64::max);
            for s in c.run.stretches(reach) {
                if s.s0 > v[0] + 1e-6 && s.s0 < v[n - 1] - 1e-6 {
                    cuts.push(s.s0);
                }
                for k in s.at + 1..s.at + s.n {
                    joints.push(Joint { t: c.run.start(k), smooth: 1 });
                }
            }
        }
        cuts.push(v[n - 1]);
        let mut out = Strip { sec: vec![ends[0].clone()], tip: self.tip, ..Default::default() };
        let steps = cuts.len() - 1;
        for i in 0..steps {
            let (a, b) = (cuts[i], cuts[i + 1]);
            let sizes: Vec<usize> = cols.ku.iter().map(|k| k.n()).collect();
            let (kv, rows) = fit(a, b, &joints, FIT, &mut |t| {
                let p = base(t, 0.5 * (a + b))?;
                match &drive { Some(d) => d.moved(t, p), None => Ok(p) }
            })?;
            let mut it = rows.into_iter();
            let mut sides: Vec<Side> = sizes.iter().zip(&cols.ku).map(|(n, ku)| Side { ku: ku.clone(), rows: it.by_ref().take(*n).collect() }).collect();
            let tip = [i == 0 && self.tip[0], i + 1 == steps && self.tip[1]];
            // The first and last outlines as they are given.
            for (j, s) in sides.iter_mut().enumerate() {
                for (r, row) in s.rows.iter_mut().enumerate() {
                    let l = row.len() - 1;
                    if i == 0 { row[0] = cols.p[j][0][r] }
                    if i + 1 == steps { row[l] = cols.p[j][n - 1][r] }
                }
            }
            let next = if i + 1 == steps { ends[n - 1].clone() } else { stations(&sides, true) };
            let (r, w) = step(out.sec.last().unwrap(), &next, tip, &sides, &kv)?;
            out.rail.push(r);
            out.wall.push(w);
            out.sec.push(next);
        }
        Ok(out)
    }

    /// Heights of the sections: the root mean square way of their points from one to the next.
    fn heights(&self) -> R<Vec<f64>> {
        let n = self.planes.len();
        let m = self.secs[0].l.len();
        let mut v = vec![0.0];
        for k in 0..if self.o.closed { n } else { n - 1 } {
            let mean = |q: &[P3]| (q.iter().map(|d| dot(*d, *d)).sum::<f64>() / q.len() as f64).sqrt();
            let d = match (self.pieces(k), self.pieces((k + 1) % n)) {
                (Some(a), Some(b)) => {
                    let (p, q): (Vec<P3>, Vec<P3>) = (a.iter().flat_map(hangers).collect(), b.iter().flat_map(hangers).collect());
                    if p.len() == q.len() {
                        mean(&p.iter().zip(&q).map(|(a, b)| sub(*a, *b)).collect::<Vec<_>>())
                    } else {
                        a.iter().zip(b).map(|(a, b)| dist(a.a(), b.a()) + dist(a.mid(), b.mid())).sum::<f64>() / (2 * m) as f64
                    }
                }
                (Some(a), None) => mean(&a.iter().flat_map(hangers).map(|p| sub(p, self.c[n - 1])).collect::<Vec<_>>()),
                (None, Some(b)) => mean(&b.iter().flat_map(hangers).map(|p| sub(p, self.c[0])).collect::<Vec<_>>()),
                _ => 0.0,
            };
            if !(d > 10.0 * TOL) {
                return Err("loft: two outlines in one place".into());
            }
            v.push(v[k] + d);
        }
        Ok(v)
    }

    fn columns(&self, v: &[f64]) -> R<Columns> {
        let n = self.planes.len();
        let m = self.secs[0].l.len();
        let leave = [self.leaving(0)?, self.leaving(1)?];
        let (mut ku, mut p) = (Vec::new(), Vec::new());
        let mut d = [Vec::new(), Vec::new()];
        let cubic = !self.guides.is_empty();
        for j in 0..m {
            let ps: Vec<&Piece> = self.secs.iter().map(|s| &s.l[j]).collect();
            let (mut b, mut deg) = ps.iter().map(|p| needs(p)).fold((1, if cubic { 3 } else { 1 }), |a, b| (a.0.max(b.0), a.1.max(b.1)));
            loop {
                let br: Vec<f64> = (0..=b).map(|k| k as f64 / b as f64).collect();
                let kn = knots(&br, deg, if deg == 7 { 4 } else { 1 });
                // Directions that are no polynomial of this kind need more of them.
                let mut own = [Vec::new(), Vec::new()];
                let mut good = true;
                for e in 0..2 {
                    let Some(l) = &leave[e] else { continue };
                    let mut f = |x: f64| Ok(vec![l.at(j, x)?]);
                    own[e] = through(&kn, &mut f)?.remove(0);
                    for s in 0..b {
                        for i in 0..9 {
                            let x = (s as f64 + (i as f64 + 0.5) / 9.0) / b as f64;
                            good &= dist(value(&kn, &own[e], x), l.at(j, x)?) * (v[v.len() - 1] - v[0]) <= 10.0 * FIT;
                        }
                    }
                }
                if !good {
                    if deg < 7 { deg = 7 } else { b *= 2 }
                    if b > 256 {
                        return Err("loft: the directions at an outline change too quickly".into());
                    }
                    continue;
                }
                let mut cols: Vec<Vec<P3>> = ps.iter().map(|p| knit(&br, &spans(p, b, deg), &kn)).collect();
                for e in 0..2 {
                    d[e].push(std::mem::take(&mut own[e]));
                }
                if self.tip[0] { cols.insert(0, vec![self.c[0]; kn.n()]) }
                if self.tip[1] { cols.push(vec![self.c[n - 1]; kn.n()]) }
                p.push(cols);
                ku.push(kn);
                break;
            }
        }
        // Neighbours share their corners to the last bit.
        for j in 0..m {
            let i = (j + 1) % m;
            for k in 0..n {
                let q = p[i][k][0];
                *p[j][k].last_mut().unwrap() = q;
            }
            for e in 0..2 {
                if leave[e].is_some() {
                    let q = d[e][i][0];
                    *d[e][j].last_mut().unwrap() = q;
                }
            }
        }
        let [a, b] = d;
        Ok(Columns { ku, p, d: [leave[0].is_some().then_some(a), leave[1].is_some().then_some(b)] })
    }

    /// The directions at the start (0) or the end (1).
    fn leaving(&self, e: usize) -> R<Option<Leave<'_>>> {
        let n = self.planes.len();
        let k = if e == 0 { 0 } else { n - 1 };
        let end = if e == 0 { &self.o.start } else { &self.o.end };
        let strength = match end {
            LoftEnd::Free => return Ok(None),
            LoftEnd::Square(s) | LoftEnd::Angle(_, s) | LoftEnd::Along(_, s) | LoftEnd::Tangent(s) | LoftEnd::Plane(_, s) | LoftEnd::Straight(s) => *s,
        };
        if !(strength > 0.0 && strength < 1e3) {
            return Err("loft: the strength of a direction must be positive".into());
        }
        let v = |k: usize| -> R<f64> {
            Ok(match self.centre { Some(c) => c.v[k + 1] - c.v[k], None => { let h = self.heights()?; h[k + 1] - h[k] } })
        };
        if let (true, LoftEnd::Straight(_)) = (self.tip[e], end) {
            let near = if e == 0 { 0 } else { self.secs.len() - 1 };
            let f = strength / v(if e == 0 { 0 } else { n - 2 })? * if e == 0 { 1.0 } else { -1.0 };
            let c = self.c[k];
            let s = &self.secs[near];
            return Ok(Some(Leave { l: &s.l, how: How::Flat(Box::new(move |q| mul(sub(q, c), f))), corner: Vec::new(), strength: 1.0, z: s.ax.z }));
        }
        if self.tip[e] {
            let LoftEnd::Plane(normal, _) = end else {
                return Err("loft: at a point the walls can only be round (tangent to a plane), straight or free".into());
            };
            if !(len(*normal) > 0.0) {
                return Err("loft: a plane without a normal".into());
            }
            let (z, near) = (unit(*normal), if e == 0 { 0 } else { self.secs.len() - 1 });
            let s = &self.secs[near];
            // The outline next to the point, seen flat in the plane, is how the walls run out of it.
            let f = strength / v(if e == 0 { 0 } else { n - 2 })? * if e == 0 { 1.0 } else { -1.0 };
            let c = if e == 0 { self.c[1] } else { self.c[n - 2] };
            let flat = move |q: P3| { let d = sub(q, c); mul(sub(d, mul(z, dot(d, z))), f) };
            let sign = dot(s.ax.z, z).signum();
            for p in &s.l {
                for i in 0..=16 {
                    let (q, t) = p.c.d1(p.t0 + (p.t1 - p.t0) * i as f64 / 16.0);
                    let r = mul(flat(q), 1.0 / f);
                    if !(dot(cross(r, sub(t, mul(z, dot(t, z)))), z) * sign > 1e-6 * len(r) * len(t)) || !(len(r) > 1e-6) {
                        return Err("loft: the outline is not seen whole from its middle, so its walls cannot run round out of a point".into());
                    }
                }
            }
            return Ok(Some(Leave { l: &s.l, how: How::Flat(Box::new(flat)), corner: Vec::new(), strength: 1.0, z }));
        }
        let l = self.pieces(k).unwrap();
        let ax = self.planes[k].unwrap();
        let how = match end {
            LoftEnd::Plane(..) | LoftEnd::Straight(_) => return Err("loft: only a point can be round or straight; an outline's walls can leave it square, at an angle or tangent".into()),
            LoftEnd::Square(_) => How::Same(ax.z),
            LoftEnd::Angle(a, _) => {
                if !(a.abs() < 1.5) {
                    return Err("loft: an angle of less than 85 degrees to the square direction".into());
                }
                How::Angle(a.tan() * if e == 0 { 1.0 } else { -1.0 })
            }
            LoftEnd::Along(d, _) => How::Along(*d),
            LoftEnd::Tangent(_) => {
                let LoftSection::Face(g, f) = &self.sections[k] else {
                    return Err("loft: tangent to its neighbours can only be a loft from a face of a solid".into());
                };
                How::Beside(neighbours(g, *f, l)?, g)
            }
            LoftEnd::Free => unreachable!(),
        };
        let mut out = Leave { l, how, corner: Vec::new(), strength, z: ax.z };
        out.corner = out.corners()?;
        Ok(Some(out))
    }

    /// The poles of the mixed outline at a height; the second argument is a height on the same
    /// stretch of the centre line.
    fn base<'b>(&'b self, cols: &'b Columns, blend: &'b Blend, v: &[f64]) -> R<Box<dyn Fn(f64, f64) -> R<Vec<P3>> + 'b>> {
        let Some(c) = self.centre else {
            return Ok(Box::new(move |t, _| {
                let w = blend.at(t);
                Ok(cols.each().map(|(j, i)| cols.mix(j, i, &w)).collect())
            }));
        };
        let n = v.len();
        let into = |s: f64, early: bool| c.run.place(c.run.leg(s, early), s);
        // Everything in the frame of its own place.
        let mut own = Columns { ku: cols.ku.clone(), p: cols.p.clone(), d: [None, None] };
        for k in 0..n {
            let f = into(v[k], k + 1 == n);
            for j in 0..own.p.len() {
                for q in own.p[j][k].iter_mut() {
                    let d = sub(*q, f.g);
                    *q = [dot(d, f.x), dot(d, f.y), dot(d, f.t)];
                }
            }
        }
        for e in 0..2 {
            let Some(d) = &cols.d[e] else { continue };
            let k = if e == 0 { 0 } else { n - 1 };
            let f = into(v[k], e == 1);
            let mut d = d.clone();
            for j in 0..d.len() {
                for (i, q) in d[j].iter_mut().enumerate() {
                    // What the frame's own motion does not already give.
                    let a = own.p[j][k][i];
                    let w = add(mul(f.x, a[0]), mul(f.y, a[1]));
                    let moved = add(f.t, sub(mul(f.k, a[2]), mul(f.t, dot(w, f.k))));
                    let r = sub(*q, moved);
                    *q = [dot(r, f.x), dot(r, f.y), dot(r, f.t)];
                }
            }
            own.d[e] = Some(d);
        }
        Ok(Box::new(move |t, on| {
            let f = c.run.place(c.run.leg(on, false), t);
            let w = blend.at(t);
            Ok(own.each().map(|(j, i)| { let q = own.mix(j, i, &w); madd(madd(madd(f.g, f.x, q[0]), f.y, q[1]), f.t, q[2]) }).collect())
        }))
    }

    /// Per guide the share of its leftover each pole takes: 1 at the guide, 0 at the next one on
    /// either side.
    fn shares(&self, cols: &Columns) -> R<Vec<Vec<f64>>> {
        let g = self.at.len();
        if g == 0 {
            return Ok(Vec::new());
        }
        let m = cols.ku.len();
        let first = self.secs[0].l.iter().map(|p| p.length()).collect::<Vec<_>>();
        // Round where the outlines run on without a corner.
        let smooth = |j: usize| {
            self.secs.iter().all(|s| {
                let (a, b) = (s.l[(j + m - 1) % m].tangents().1, s.l[j].tangents().0);
                len(cross(a, b)) < 1e-3 && dot(a, b) > 0.0
            })
        };
        let round = |i: usize| smooth(self.at[i]);
        let start: Vec<usize> = cols.ku.iter().scan(0, |s, k| { let a = *s; *s += k.n(); Some(a) }).collect();
        let all: usize = cols.ku.iter().map(|k| k.n()).sum();
        let mut out = vec![vec![0.0; all]; g];
        if g == 1 {
            // One guide at a corner moves that corner, and the sides to the corners beside it.
            let j0 = self.at[0];
            if round(0) || self.o.keep_shape || (1..m).all(|k| smooth((j0 + k) % m)) {
                return Ok(Vec::new());
            }
            for back in [false, true] {
                let step = |k: usize| if back { (j0 + m - 1 - k) % m } else { (j0 + k) % m };
                let far = (0..m).position(|k| !smooth(if back { step(k) } else { (step(k) + 1) % m })).unwrap() + 1;
                let whole: f64 = (0..far).map(|k| first[step(k)]).sum();
                let mut done = 0.0;
                for j in (0..far).map(step) {
                    let w = first[j] / whole;
                    let r = through(&cols.ku[j], &mut |u| Ok(vec![[1.0 - done - w * if back { 1.0 - u } else { u }, 0.0, 0.0]]))?.remove(0);
                    r.iter().enumerate().for_each(|(l, r)| out[0][start[j] + l] = r[0]);
                    done += w;
                }
            }
            return Ok(out);
        }
        let mut order: Vec<usize> = (0..g).collect();
        order.sort_by_key(|i| self.at[*i]);
        for q in 0..g {
            let (i, i1) = (order[q], order[(q + 1) % g]);
            let (a, b) = (self.at[i], if self.at[i1] > self.at[i] { self.at[i1] } else { self.at[i1] + m });
            let whole: f64 = (a..b).map(|j| first[j % m]).sum();
            let rise = |x: f64| match (round(i), round(i1)) {
                (true, true) => x * x * (3.0 - 2.0 * x),
                (false, false) => x,
                (true, false) => 0.5 * x * x * (3.0 - x),
                (false, true) => 0.5 * x * (3.0 - x * x),
            };
            let mut done = 0.0;
            for j in a..b {
                let w = first[j % m] / whole;
                let kn = &cols.ku[j % m];
                let r = through(kn, &mut |u| Ok(vec![[rise((done + u * w).min(1.0)), 0.0, 0.0]]))?.remove(0);
                for (l, r) in r.iter().enumerate() {
                    out[i][start[j % m] + l] = 1.0 - r[0];
                    out[i1][start[j % m] + l] = r[0];
                }
                done += w;
            }
        }
        Ok(out)
    }

    fn drive<'b>(&'b self, cols: &Columns, v: &[f64], clamp: [bool; 2], base: &dyn Fn(f64, f64) -> R<Vec<P3>>, shares: Vec<Vec<f64>>) -> R<Option<Drive<'b>>> {
        if self.guides.is_empty() {
            return Ok(None);
        }
        let n = v.len();
        let start: Vec<usize> = cols.ku.iter().scan(0, |s, k| { let a = *s; *s += k.n(); Some(a) }).collect();
        let even = Blend::new(v, clamp, false, false)?;
        let mut speed = Vec::new();
        for (g, at) in self.guides.iter().zip(&self.at) {
            let run = g.run.as_ref().unwrap();
            let mut s: Vec<P3> = g.touch.iter().map(|t| [t.s, 0.0, 0.0]).collect();
            // A given direction at an end must be the guide's too; it then runs as fast.
            for e in 0..2 {
                let Some(d) = &cols.d[e] else { s.push([0.0; 3]); continue };
                if self.tip[e] {
                    return Err("loft: where guides run into a point, they say how it is reached; leave its direction free".into());
                }
                let d = d[*at][0];
                let t = g.touch[if e == 0 { 0 } else { n - 1 }].s;
                let dir = run.place(run.leg(t, e == 1), t).t;
                if len(cross(dir, unit(d))) > 1e-6 || dot(dir, d) < 0.0 {
                    return Err("loft: a guide leaves its outline in another direction than the walls are to; change the guide's end, or leave the walls free there".into());
                }
                s.push([len(d), 0.0, 0.0]);
            }
            speed.push(s);
        }
        let long: Vec<f64> = self.secs[0].l.iter().map(|p| p.length()).collect();
        let all: f64 = long.iter().sum();
        let mass = cols.each().map(|(j, i)| { let k = &cols.ku[j]; long[j] / all * (k.k[i + k.deg + 1] - k.k[i]) / (k.deg + 1) as f64 }).collect();
        let mut d = Drive { guides: self.guides.iter().zip(speed).collect(), at: self.at.iter().map(|j| start[*j]).collect(), even, how: Way::Stay, still: Vec::new(), mass, shares, n };
        for g in 0..d.guides.len() {
            let s: Vec<f64> = (0..=200).map(|k| d.length(g, v[0] + (v[n - 1] - v[0]) * k as f64 / 200.0)).collect();
            if s.windows(2).any(|w| !(w[1] > w[0])) {
                return Err("loft: the outlines are spaced too unevenly along a guide".into());
            }
        }
        d.choose(self.o.keep_shape, &|k| {
            let t = v[0] + (v[n - 1] - v[0]) * k as f64 / 18.0;
            base(t, t)
        })?;
        Ok(Some(d))
    }
}

impl Columns {
    fn each(&self) -> impl Iterator<Item = (usize, usize)> + '_ { self.ku.iter().enumerate().flat_map(|(j, k)| (0..k.n()).map(move |i| (j, i))) }
    fn mix(&self, j: usize, i: usize, w: &[f64]) -> P3 {
        let n = w.len() - 2;
        let mut s = [0.0; 3];
        for k in 0..n {
            if w[k] != 0.0 {
                s = madd(s, self.p[j][k][i], w[k]);
            }
        }
        for e in 0..2 {
            if let Some(d) = &self.d[e] {
                s = madd(s, d[j][i], w[n + e]);
            }
        }
        s
    }
}

// Directions at an outline.

enum How<'a> {
    Same(P3),
    /// The tangent of the angle outwards.
    Angle(f64),
    Along(&'a dyn Fn(P3) -> P3),
    /// The face beside each piece.
    Beside(Vec<usize>, &'a GBrep),
    Flat(Box<dyn Fn(P3) -> P3>),
}

struct Leave<'a> {
    l: &'a [Piece],
    how: How<'a>,
    /// At each piece's start and end, how far the direction leans along the piece, so that it is
    /// the neighbours' too.
    corner: Vec<[f64; 2]>,
    strength: f64,
    z: P3,
}

impl Leave<'_> {
    /// The direction that rises by one from the outline's plane, at the share x of piece j.
    fn at(&self, j: usize, x: f64) -> R<P3> {
        let p = &self.l[j];
        let (q, t) = p.c.d1(p.t0 + (p.t1 - p.t0) * x);
        let d = self.own(j, q, unit(t))?;
        let d = match self.corner.get(j) {
            Some(c) => madd(d, unit(t), c[0] * (1.0 - x) + c[1] * x),
            None => d,
        };
        Ok(mul(d, self.strength))
    }

    fn own(&self, j: usize, q: P3, t: P3) -> R<P3> {
        match &self.how {
            How::Same(z) => Ok(*z),
            How::Flat(f) => Ok(f(q)),
            How::Angle(a) => Ok(madd(self.z, cross(t, self.z), *a)),
            How::Along(f) => {
                let d = f(q);
                let h = dot(d, self.z);
                if !(h > 0.02 * len(d)) || !(len(d) > 0.0) {
                    return Err("loft: a given direction does not lead away from its outline".into());
                }
                Ok(mul(d, 1.0 / h))
            }
            How::Beside(f, g) => {
                let s = &g.faces[f[j]].surf;
                let uv = s.invert(q, None);
                let n = s.normal(uv[0], uv[1]);
                let d = cross(n, t);
                let h = dot(d, self.z);
                if !(h.abs() > LOW * len(d)) || !(len(d) > 0.0) {
                    return Err("loft: a face beside the outline lies in its plane, so there is no direction to go on in; leave the walls free or square there".into());
                }
                Ok(mul(d, 1.0 / h))
            }
        }
    }

    fn corners(&self) -> R<Vec<[f64; 2]>> {
        let n = self.l.len();
        let mut out = vec![[0.0; 2]; n];
        if matches!(self.how, How::Same(_) | How::Along(_)) {
            return Ok(out);
        }
        for j in 0..n {
            let i = (j + n - 1) % n;
            let (a, b) = (&self.l[i], &self.l[j]);
            let (s, t) = (a.tangents().1, b.tangents().0);
            let (c, d) = (self.own(i, a.b(), s)?, self.own(j, b.a(), t)?);
            let sin = dot(cross(s, t), self.z);
            let gap = sub(d, c);
            if len(gap) < 1e-9 {
                continue;
            }
            if sin.abs() < 1e-6 {
                return Err("loft: two faces beside the outline that meet without a corner go on in different directions".into());
            }
            // c + x s = d + y t.
            let (x, y) = (dot(cross(gap, t), self.z) / sin, dot(cross(gap, s), self.z) / sin);
            if len(madd(c, s, x)) > LEAN {
                return Err("loft: the faces beside the outline run apart too much at a corner to go on".into());
            }
            (out[i][1], out[j][0]) = (x, y);
        }
        Ok(out)
    }
}

/// The face beside each piece of a face's outline.
fn neighbours(g: &GBrep, f: usize, l: &[Piece]) -> R<Vec<usize>> {
    let edges: Vec<usize> = g.faces[f].wires.iter().flatten().map(|u| u.0).collect();
    l.iter()
        .map(|p| {
            let m = p.mid();
            let far = |e: usize| {
                let ed = &g.edges[e];
                let Some(c) = &ed.curve else { return f64::INFINITY };
                let q = Piece { c: c.clone(), t0: ed.t0, t1: ed.t1 };
                dist(c.at(foot(&q, m)), m)
            };
            let e = edges.iter().copied().min_by(|a, b| far(*a).total_cmp(&far(*b))).ok_or("a face without a boundary")?;
            (0..g.faces.len()).find(|&i| i != f && g.faces[i].wires.iter().flatten().any(|u| u.0 == e)).ok_or_else(|| "loft: nothing beside an edge of the face".to_string())
        })
        .collect()
}

// Guides at work.

enum Way {
    /// Only the shares move anything.
    Stay,
    /// Two of the places turned and scaled as a whole to where they are to be.
    Turn(usize, usize),
    /// Even along the line through the places, nothing across it.
    Along,
    Affine,
}

struct Drive<'a> {
    /// Each with its lengths at the sections, and its speeds at the ends.
    guides: Vec<(&'a Guide, Vec<P3>)>,
    /// The pole that is to run on each.
    at: Vec<usize>,
    even: Blend,
    how: Way,
    /// Guides whose opposite place, seen from the outline's middle, stays where it is.
    still: Vec<usize>,
    /// Each pole's part in the mean along the outline.
    mass: Vec<f64>,
    shares: Vec<Vec<f64>>,
    n: usize,
}

fn farthest(q: &[P3]) -> (usize, usize) {
    let mut best = (0, 0, -1.0);
    for i in 0..q.len() {
        for j in 0..i {
            let d = dist(q[i], q[j]);
            if d > best.2 { best = (j, i, d) }
        }
    }
    (best.0, best.1)
}

/// The normal of the region a loop of poles goes round.
fn normal(p: &[P3]) -> P3 {
    let o = p[0];
    unit((0..p.len()).fold([0.0; 3], |s, i| add(s, cross(sub(p[i], o), sub(p[(i + 1) % p.len()], o)))))
}

/// The points' second moments about their mean in the plane with normal n: its axes x and y, and
/// the inverse matrix. None in a row.
fn moment(q: &[P3], n: P3) -> (P3, P3, P3, [f64; 3]) {
    let c = mul(q.iter().fold([0.0; 3], |a, b| add(a, *b)), 1.0 / q.len() as f64);
    let ax = Ax::new([0.0; 3], n, None);
    let mut m = [0.0; 3];
    for p in q {
        let d = sub(*p, c);
        let (x, y) = (dot(d, ax.x), dot(d, ax.y));
        m = [m[0] + x * x, m[1] + x * y, m[2] + y * y];
    }
    (c, ax.x, ax.y, m)
}

/// The lesser and the greater of the two principal second moments, and the angle of the latter.
fn principal(m: [f64; 3]) -> (f64, f64, f64) {
    let (a, b) = (0.5 * (m[0] + m[2]), (0.25 * (m[0] - m[2]).powi(2) + m[1] * m[1]).sqrt());
    (a - b, a + b, 0.5 * (2.0 * m[1]).atan2(m[0] - m[2]))
}

impl Drive<'_> {
    fn middle(&self, p: &[P3]) -> P3 { p.iter().zip(&self.mass).fold([0.0; 3], |s, (p, w)| madd(s, *p, *w)) }
    fn length(&self, g: usize, t: f64) -> f64 { self.even.at(t).iter().zip(&self.guides[g].1).map(|(w, s)| w * s[0]).sum() }

    /// Where guide g is at the height t.
    fn target(&self, g: usize, t: f64) -> P3 {
        let (guide, _) = &self.guides[g];
        let run = guide.run.as_ref().unwrap();
        let w = self.even.at(t);
        let p = run.point(self.length(g, t).clamp(0.0, run.length()));
        (0..self.n).fold(p, |s, k| madd(s, guide.touch[k].miss, w[k]))
    }

    /// Heights at which a guide goes from one segment to the next.
    fn joints(&self) -> R<Vec<Joint>> {
        let mut out: Vec<Joint> = self.even.inner.iter().map(|&t| Joint { t, smooth: 2 }).collect();
        let (v0, v1) = self.even.kv.domain();
        for (g, (guide, _)) in self.guides.iter().enumerate() {
            let run = guide.run.as_ref().unwrap();
            for k in 1..run.count() {
                let s = run.start(k);
                let (mut a, mut b) = (v0, v1);
                if !(self.length(g, a) < s && self.length(g, b) > s) {
                    continue;
                }
                for _ in 0..80 {
                    let m = 0.5 * (a + b);
                    if self.length(g, m) < s { a = m } else { b = m }
                }
                out.push(Joint { t: 0.5 * (a + b), smooth: 1 });
            }
        }
        Ok(out)
    }

    fn moved(&self, t: f64, p: Vec<P3>) -> R<Vec<P3>> {
        let c = mul(p.iter().fold([0.0; 3], |a, b| add(a, *b)), 1.0 / p.len() as f64);
        // In the point the loft ends in.
        if p.iter().all(|x| dist(*x, c) < 1e-12 * (1.0 + len(c))) {
            return Ok(p);
        }
        let mut q: Vec<P3> = self.at.iter().map(|i| p[*i]).collect();
        let mut to: Vec<P3> = (0..q.len()).map(|g| self.target(g, t)).collect();
        let (nm, mid) = (normal(&p), self.middle(&p));
        for i in &self.still {
            let a = sub(mul(mid, 2.0), q[*i]);
            q.push(a);
            to.push(a);
        }
        let map: Box<dyn Fn(P3) -> P3> = match self.how {
            Way::Stay => Box::new(|x| x),
            Way::Turn(i, j) => {
                let (w, u) = (sub(q[j], q[i]), sub(to[j], to[i]));
                let s = len(u) / len(w);
                let (o, e) = (mul(add(q[i], q[j]), 0.5), mul(add(to[i], to[j]), 0.5));
                let turn = tilt(unit(w), unit(u));
                Box::new(move |x| add(e, mul(turn(sub(x, o)), s)))
            }
            Way::Along => {
                let (o, x, y, m) = moment(&q, nm);
                let w = if let [a, b] = q.as_slice() { sub(*b, *a) } else { let (s, c) = principal(m).2.sin_cos(); add(mul(x, c), mul(y, s)) };
                let e = mul(to.iter().fold([0.0; 3], |a, b| add(a, *b)), 1.0 / to.len() as f64);
                let sum: f64 = q.iter().map(|a| dot(sub(*a, o), w).powi(2)).sum();
                let l = q.iter().zip(&to).fold([0.0; 3], |s, (a, b)| madd(s, sub(sub(*b, *a), sub(e, o)), dot(sub(*a, o), w) / sum));
                Box::new(move |p| { let d = sub(p, o); add(add(e, d), mul(l, dot(d, w))) })
            }
            Way::Affine => {
                let (o, x, y, m) = moment(&q, nm);
                let e = mul(to.iter().fold([0.0; 3], |a, b| add(a, *b)), 1.0 / to.len() as f64);
                let det = m[0] * m[2] - m[1] * m[1];
                let (mut lx, mut ly) = ([0.0; 3], [0.0; 3]);
                for (a, b) in q.iter().zip(&to) {
                    let d = sub(*a, o);
                    let (u, v) = (dot(d, x), dot(d, y));
                    let r = sub(sub(*b, e), d);
                    lx = madd(lx, r, (m[2] * u - m[1] * v) / det);
                    ly = madd(ly, r, (m[0] * v - m[1] * u) / det);
                }
                Box::new(move |p| { let d = sub(p, o); add(add(e, d), add(mul(lx, dot(d, x)), mul(ly, dot(d, y)))) })
            }
        };
        let left: Vec<P3> = q.iter().zip(&to).take(self.at.len()).map(|(a, b)| sub(*b, map(*a))).collect();
        let mut out: Vec<P3> = p.iter().map(|x| map(*x)).collect();
        for (r, w) in left.iter().zip(&self.shares) {
            if len(*r) > 1e-13 {
                out.iter_mut().zip(w).for_each(|(o, w)| *o = madd(*o, *r, *w));
            }
        }
        Ok(out)
    }

    /// The map for all heights, from the guides' places seen from the outline's middle at some of
    /// them (`at` gives the poles at the k-th of 18).
    fn choose(&mut self, keep: bool, at: &dyn Fn(usize) -> R<Vec<P3>>) -> R<()> {
        let g = self.at.len();
        let half = at(9)?;
        let (n, mid) = (normal(&half), self.middle(&half));
        let q: Vec<P3> = self.at.iter().map(|i| half[*i]).collect();
        let ax = Ax::new(mid, n, Some(sub(q[0], mid)));
        let angle: Vec<f64> = q.iter().map(|p| { let l = ax.local(*p); l[1].atan2(l[0]).rem_euclid(std::f64::consts::TAU) }).collect();
        let apart = |a: f64, b: f64| { let d = (a - b).rem_euclid(std::f64::consts::TAU); d.min(std::f64::consts::TAU - d) };
        match g {
            1 if !self.shares.is_empty() => return Ok(()),
            1 => {
                self.still = vec![0];
                self.how = if keep { Way::Turn(0, 1) } else { Way::Along };
                return Ok(());
            }
            2 if keep => {}
            2 if apart(angle[0], angle[1]) > 2.6 => {
                self.how = Way::Along;
                return Ok(());
            }
            2 => self.still = vec![0, 1],
            _ if keep => {}
            _ => {
                // A side without a guide over half a turn: the one opposite the guides stays.
                let mut order: Vec<usize> = (0..g).collect();
                order.sort_by(|a, b| angle[*a].total_cmp(&angle[*b]));
                for k in 0..g {
                    let (a, b) = (angle[order[k]], angle[order[(k + 1) % g]]);
                    let gap = (b - a).rem_euclid(std::f64::consts::TAU);
                    if gap > 2.9 {
                        let far = a + 0.5 * gap + std::f64::consts::PI;
                        self.still = vec![(0..g).min_by(|x, y| apart(angle[*x], far).total_cmp(&apart(angle[*y], far))).unwrap()];
                    }
                }
            }
        }
        let mut wide = true;
        let mut far = true;
        let (i, j) = farthest(&q);
        for k in 1..18 {
            let p = at(k)?;
            let (n, mid) = (normal(&p), self.middle(&p));
            let mut q: Vec<P3> = self.at.iter().map(|i| p[*i]).collect();
            for i in &self.still { q.push(sub(mul(mid, 2.0), q[*i])) }
            let size = p.iter().map(|x| dist(*x, mid)).fold(0.0, f64::max);
            far &= dist(q[i], q[j]) > 0.1 * size;
            wide &= principal(moment(&q, n).3).0 > 0.05 * size * size;
        }
        self.how = if wide && !(keep && g == 2) { Way::Affine } else if keep && far { Way::Turn(i, j) } else if far { Way::Along } else { Way::Stay };
        Ok(())
    }
}
