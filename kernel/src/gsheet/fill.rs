//! A closed run of curves closed by a face.
//!
//! In a plane, that plane. Else, by the number of corners of the run:
//! - two to four: a Coons patch over the unit square; with fewer than four sides the missing ones
//!   are points. Where the face shall go on smoothly in a neighbour, the slope across its side is
//!   turned into the neighbour's tangent plane and blended in; at a corner two sides ask for the
//!   slope to change in different ways, and Gregory's weights give each its own.
//! - none: over the unit disc, all points of a chord between two opposite places of the run (a run
//!   that a trigonometric polynomial describes gives a polynomial there), and for smoothness the
//!   slope across the rim changed by a term that vanishes on it.
//! More corners, or one, are refused, and so is a face that folds.

use crate::gbrep::*;
use crate::geom::*;
use crate::gshell::{wire_polys, wires_clear};
use crate::gshell_free::{fit, normal};
use std::f64::consts::{PI, TAU};

type R<T> = Result<T, String>;

/// A face to go on in: its surface, the edge's parameter curve on it, and whether its boundary runs
/// along the edge.
type Next<'a> = (&'a Surface, Option<&'a PCurve>, bool);

/// A curve of the run, and the face to go on in smoothly.
struct Piece<'a> {
    c: &'a Curve,
    r: [f64; 2],
    to: Option<Next<'a>>,
}

impl Piece<'_> {
    fn end(&self, k: usize) -> P3 { self.c.at(self.r[k]) }
    /// The neighbour's normal over the parameter t, and the way into it across the edge.
    fn next(&self, t: f64) -> Option<[P3; 2]> {
        let (s, pc, fw) = self.to.as_ref()?;
        let n = normal(s, pc.map_or_else(|| s.invert(self.c.at(t), None), |pc| pc.at(t)));
        Some([n, unit(mul(cross(n, self.c.d1(t).1), if *fw { 1.0 } else { -1.0 }))])
    }
    /// The knots inside the range, and how often the curve can be derived there, plus one: the fit
    /// leaves one for the derivative of what it fits, and here is none.
    fn breaks(&self) -> Vec<(f64, usize)> {
        let Curve::Nurbs(n) = self.c else { return Vec::new() };
        let (x, m) = n.kn.distinct();
        x.into_iter().zip(m).map(|(x, m)| (x, n.kn.deg.saturating_sub(m) + 1)).filter(|x| x.0 > self.r[0] && x.0 < self.r[1]).collect()
    }
}

/// Pieces that go on smoothly in each other as one curve over 0 to 1: by a single one's own
/// parameter, by the length along several.
struct Side<'a> {
    at: Vec<(&'a Piece<'a>, bool)>,
    /// For several: the lengths up to the ends of 64 stretches of each.
    sums: Vec<f64>,
}

const STEPS: usize = 64;

impl<'a> Side<'a> {
    fn new(at: Vec<(&'a Piece<'a>, bool)>) -> Side<'a> {
        let mut s = Side { at, sums: Vec::new() };
        if s.at.len() > 1 {
            let mut l = 0.0;
            s.sums.push(0.0);
            for &(p, _) in &s.at {
                for k in 0..STEPS {
                    let k = if s.at[(s.sums.len() - 1) / STEPS].1 { k } else { STEPS - 1 - k };
                    let h = (p.r[1] - p.r[0]) / STEPS as f64;
                    l += length(p.c, p.r[0] + h * k as f64, p.r[0] + h * (k + 1) as f64);
                    s.sums.push(l);
                }
            }
        }
        s
    }
    /// The piece at x and its parameter there, with the rate at which that changes.
    fn find(&self, x: f64) -> (usize, f64, f64) {
        let one = |k: usize, y: f64| { let (p, fw) = self.at[k]; let w = p.r[1] - p.r[0]; if fw { (k, p.r[0] + w * y, w) } else { (k, p.r[1] - w * y, -w) } };
        if self.at.len() == 1 {
            return one(0, x);
        }
        let all = *self.sums.last().unwrap();
        let want = x.clamp(0.0, 1.0) * all;
        let i = self.sums.partition_point(|&s| s <= want).clamp(1, self.sums.len() - 1) - 1;
        let k = i / STEPS;
        let (p, fw) = self.at[k];
        // From the start of the stretch, as far as is missing.
        let (_, t0, w) = one(k, (i % STEPS) as f64 / STEPS as f64);
        let mut t = t0 + w / STEPS as f64 * (want - self.sums[i]) / (self.sums[i + 1] - self.sums[i]);
        for _ in 0..6 {
            let d = length(p.c, t0.min(t), t0.max(t)) * if (t > t0) == fw { 1.0 } else { -1.0 } - (want - self.sums[i]);
            t -= d / len(p.c.d1(t).1) * if fw { 1.0 } else { -1.0 };
        }
        (k, t, all / len(p.c.d1(t).1) * if fw { 1.0 } else { -1.0 })
    }
    fn d1(&self, x: f64) -> (P3, P3) {
        let (k, t, w) = self.find(x);
        let (p, d) = self.at[k].0.c.d1(t);
        (p, mul(d, w))
    }
    fn p(&self, x: f64) -> P3 { self.d1(x).0 }
    fn next(&self, x: f64) -> Option<[P3; 2]> {
        let (k, t, _) = self.find(x);
        self.at[k].0.next(t)
    }
    /// Where in 0 to 1 a parameter of a piece is.
    fn place(&self, k: usize, t: f64) -> f64 {
        let (p, fw) = self.at[k];
        let y = (t - p.r[0]) / (p.r[1] - p.r[0]);
        if self.at.len() == 1 {
            return if fw { y } else { 1.0 - y };
        }
        let l = length_long(p.c, p.r[0], t);
        let (a, b) = (self.sums[k * STEPS], self.sums[(k + 1) * STEPS]);
        (if fw { a + l } else { b - l }) / self.sums.last().unwrap()
    }
    /// Where the side changes its law.
    fn breaks(&self) -> Vec<(f64, usize)> {
        let mut b: Vec<(f64, usize)> = (0..self.at.len()).flat_map(|k| self.at[k].0.breaks().into_iter().map(move |x| (k, x))).map(|(k, x)| (self.place(k, x.0), x.1)).collect();
        b.extend((1..self.at.len()).map(|k| (self.sums[k * STEPS] / self.sums.last().unwrap(), 2)));
        b
    }
}

/// By five places.
fn length(c: &Curve, a: f64, b: f64) -> f64 {
    const G: [(f64, f64); 5] = [(0.0, 0.568_888_888_888_888_9), (0.538_469_310_105_683_1, 0.478_628_670_499_366_47), (-0.538_469_310_105_683_1, 0.478_628_670_499_366_47), (0.906_179_845_938_664, 0.236_926_885_056_189_08), (-0.906_179_845_938_664, 0.236_926_885_056_189_08)];
    G.iter().map(|(x, w)| w * len(c.d1(0.5 * (a + b) + 0.5 * (b - a) * x).1)).sum::<f64>() * 0.5 * (b - a)
}

fn length_long(c: &Curve, a: f64, b: f64) -> f64 { (0..STEPS).map(|k| length(c, a + (b - a) * k as f64 / STEPS as f64, a + (b - a) * (k + 1) as f64 / STEPS as f64)).sum() }

fn sorted(mut b: Vec<(f64, usize)>) -> Vec<(f64, usize)> {
    b.sort_by(|x, y| x.0.total_cmp(&y.0));
    b.into_iter().fold(Vec::new(), |mut v: Vec<(f64, usize)>, x| {
        match v.last_mut() {
            Some(l) if x.0 - l.0 < 2e-5 => l.1 = l.1.min(x.1),
            _ => v.push(x),
        }
        v
    })
}

/// A face over the closed run the edges of a body make, in any order. It goes on smoothly in those
/// of its faces named in `smooth`, along the edges it shares with them.
pub fn fill(g: &GBrep, edges: &[usize], smooth: &[usize]) -> R<GBrep> {
    let mut pieces = Vec::new();
    let mut met = vec![false; smooth.len()];
    for &e in edges {
        let ed = g.edges.get(e).ok_or("fill: no such edge")?;
        let c = ed.curve.as_ref().ok_or("fill: an edge without a curve")?;
        let mut to = None;
        for (k, &f) in smooth.iter().enumerate() {
            let face = g.faces.get(f).ok_or("fill: no such face")?;
            if let Some(u) = face.wires.iter().flatten().find(|u| u.0 == e) {
                if to.is_some() {
                    return Err("fill: an edge between two faces to go on in".into());
                }
                met[k] = true;
                to = Some((&face.surf, ed.pcs.iter().find(|x| x.0 == f).map(|x| &x.1), u.1));
            }
        }
        pieces.push(Piece { c, r: [ed.t0, ed.t1], to });
    }
    if met.contains(&false) {
        return Err("fill: a face to go on in that has none of the edges".into());
    }
    make(&pieces)
}

/// The same for curves, each over a range of its parameter.
pub fn fill_curves(curves: &[(Curve, f64, f64)]) -> R<GBrep> {
    make(&curves.iter().map(|(c, a, b)| Piece { c, r: [*a, *b], to: None }).collect::<Vec<_>>())
}

fn make(ps: &[Piece]) -> R<GBrep> {
    let _budget = crate::budget::guard();
    if ps.is_empty() || ps.iter().any(|p| !(p.r[1] > p.r[0]) || !(p.r[1] - p.r[0]).is_finite()) {
        return Err("fill: no curves".into());
    }
    let dots: Vec<P3> = ps.iter().flat_map(|p| (0..=16).map(move |k| p.c.at(p.r[0] + (p.r[1] - p.r[0]) * k as f64 / 16.0))).collect();
    let (lo, hi) = dots.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(l, h), p| ([0, 1, 2].map(|k| l[k].min(p[k])), [0, 1, 2].map(|k| h[k].max(p[k]))));
    let size = dist(lo, hi);
    if !size.is_finite() || !(size > 0.0) {
        return Err("fill: no extent".into());
    }
    // The run: each piece starts where the one before ends.
    let join = 1e-6 * size;
    let mut run = vec![(0usize, true)];
    let mut left: Vec<usize> = (1..ps.len()).collect();
    let mut end = ps[0].end(1);
    while !left.is_empty() {
        let next: Vec<(usize, bool)> = left.iter().enumerate().flat_map(|(i, &p)| [(i, p, true), (i, p, false)]).filter(|x| dist(ps[x.1].end(!x.2 as usize), end) <= join).map(|x| (x.0, x.2)).collect();
        let [(i, fw)] = next[..] else {
            return Err(if next.is_empty() { "fill: the edges do not close".into() } else { "fill: edges that branch".to_string() });
        };
        let p = left.swap_remove(i);
        run.push((p, fw));
        end = ps[p].end(fw as usize);
    }
    if dist(end, ps[0].end(0)) > join {
        return Err("fill: the edges do not close".into());
    }
    // The body's edges and corners.
    let n = run.len();
    let mut g = GBrep::default();
    let first = |k: usize| { let (p, fw) = run[k]; ps[p].end(!fw as usize) };
    for k in 0..n {
        let (p, fw) = run[(k + n - 1) % n];
        g.verts.push(GVert { p: mul(add(first(k), ps[p].end(fw as usize)), 0.5), tol: 1e-7 });
    }
    for (k, &(p, fw)) in run.iter().enumerate() {
        let (a, b) = if fw { (k, (k + 1) % n) } else { ((k + 1) % n, k) };
        g.edges.push(GEdge { curve: Some(ps[p].c.clone()), t0: ps[p].r[0], t1: ps[p].r[1], v0: a, v1: b, tol: 1e-7, pcs: Vec::new().into() });
    }
    let wire: Vec<(usize, bool)> = run.iter().enumerate().map(|(k, r)| (k, r.1)).collect();
    if let Some(ax) = flat(ps, &run, size) {
        g.faces.push(GFace { surf: Surface::Plane(ax), rev: false, wires: vec![wire].into(), tol: 1e-7, tag: 0 });
        return done(g, size);
    }
    // Corners, where the direction changes.
    let dir = |k: usize, end: bool| { let (p, fw) = run[k]; let d = unit(ps[p].c.d1(ps[p].r[(end == fw) as usize]).1); if fw { d } else { mul(d, -1.0) } };
    let corners: Vec<usize> = (0..n).filter(|&k| dist(dir((k + n - 1) % n, true), dir(k, false)) > 2e-3).collect();
    // One piece whose own ends meet at an angle has its corner there too.
    match corners.len() {
        0 => disc(ps, &run, g, wire, size),
        1 => Err("fill: a run with one corner".into()),
        2..=4 => patch(ps, &run, &corners, g, wire, size),
        n => Err(format!("fill: a run with {n} corners that lies in no plane")),
    }
}

/// The plane of the run, about whose normal it goes against the clock, if it has one and may be used.
fn flat(ps: &[Piece], run: &[(usize, bool)], size: f64) -> Option<Ax> {
    let q: Vec<P3> = run.iter().flat_map(|&(p, fw)| (0..64).map(move |k| { let x = k as f64 / 64.0; let r = ps[p].r; ps[p].c.at(r[0] + (r[1] - r[0]) * if fw { x } else { 1.0 - x }) })).collect();
    let o = mul(q.iter().fold([0.0; 3], |s, p| add(s, *p)), 1.0 / q.len() as f64);
    let n = (0..q.len()).fold([0.0; 3], |s, i| add(s, cross(sub(q[i], o), sub(q[(i + 1) % q.len()], o))));
    if !(len(n) > 1e-9 * size * size) {
        return None;
    }
    let n = unit(n);
    // The normal of a run with small steps: exact enough only for its own plane, so that is measured.
    let n = {
        let far = q.iter().copied().max_by(|a, b| dist(*a, o).total_cmp(&dist(*b, o)))?;
        let a = unit(sub(far, o));
        let wide = q.iter().copied().max_by(|x, y| len(cross(a, sub(*x, o))).total_cmp(&len(cross(a, sub(*y, o)))))?;
        let m = unit(cross(a, sub(wide, o)));
        if dot(m, n) < 0.0 { mul(m, -1.0) } else { m }
    };
    if q.iter().any(|p| dot(sub(*p, o), n).abs() > 1e-9 * size) {
        return None;
    }
    let level = |p: &Piece| (0..=8).all(|k| p.next(p.r[0] + (p.r[1] - p.r[0]) * k as f64 / 8.0).is_none_or(|m| len(cross(m[0], n)) < 1e-6));
    ps.iter().all(level).then(|| Ax::new(o, n, None))
}

/// Tolerances, and whether the boundary keeps clear of itself.
fn done(mut g: GBrep, size: f64) -> R<GBrep> {
    g.shells = vec![vec![0]];
    crate::gsheet::tolerances(&mut g, 1e-5 * size).map_err(own)?;
    g.fix_tolerances();
    if !wires_clear(&wire_polys(&g, &g.faces[0], 1e-4 * size)) {
        return Err("fill: a run that crosses itself".into());
    }
    if !(crate::gmass::face_props(&g, 0).ok_or("fill: an area that cannot be told")?.area > 1e-9 * size * size) {
        return Err("fill: a run about nothing".into());
    }
    Ok(g)
}

fn own(e: String) -> String { e.replacen("shell: ", "fill: ", 1).replacen("thicken: ", "fill: ", 1) }

/// A slope across the edge turned about it into the neighbour, away from which the face leads. `out`:
/// whether the slope is the one towards the neighbour.
fn turned(d: P3, [n, into]: [P3; 2], out: bool) -> P3 {
    let e = cross(n, into);
    let a = dot(d, e);
    let across = (dot(d, d) - a * a).max(0.0).sqrt();
    madd(mul(e, a), into, if out { across } else { -across })
}

/// Whether a surface keeps its side all over, seen over a lattice; `on` picks the places.
fn regular(s: &Surface, r: [[f64; 2]; 2], on: &dyn Fn(P2) -> bool) -> bool {
    const N: usize = 24;
    let n = |i: usize, j: usize| {
        let q = [r[0][0] + (r[0][1] - r[0][0]) * (i as f64 + 0.5) / N as f64, r[1][0] + (r[1][1] - r[1][0]) * (j as f64 + 0.5) / N as f64];
        on(q).then(|| { let (_, a, b) = s.d1(q[0], q[1]); let c = cross(a, b); (len(c) > 0.02 * len(a) * len(b)).then(|| unit(c)) })
    };
    let at: Vec<Vec<Option<Option<P3>>>> = (0..N).map(|i| (0..N).map(|j| n(i, j)).collect()).collect();
    (0..N).all(|i| (0..N).all(|j| match at[i][j] {
        None => true,
        Some(None) => false,
        Some(Some(a)) => [(i + 1, j), (i, j + 1)].iter().all(|&(k, l)| k >= N || l >= N || match at[k][l] { Some(Some(b)) => dot(a, b) > 0.3, _ => true }),
    }))
}

/// Whether the face is as smooth with its neighbours as was asked.
fn joins(g: &GBrep, ps: &[Piece], run: &[(usize, bool)]) -> R<()> {
    for (e, &(p, _)) in run.iter().enumerate() {
        let ed = &g.edges[e];
        for x in [0.003, 0.02, 0.11, 0.25, 0.38, 0.5, 0.63, 0.75, 0.87, 0.98, 0.997] {
            let t = ed.t0 + (ed.t1 - ed.t0) * x;
            let Some([n, _]) = ps[p].next(t) else { break };
            let off = len(cross(n, normal(&g.faces[0].surf, ed.pcs[0].1.at(t))));
            if off > 2e-4 {
                if crate::budget::env_on!("BZK_DEBUG_SHEET") {
                    eprintln!("edge {e} at {x}: {off:e} off its neighbour's direction");
                }
                return Err("fill: no smooth face found".into());
            }
        }
    }
    Ok(())
}

/// Two to four sides.
fn patch(ps: &[Piece], run: &[(usize, bool)], corners: &[usize], mut g: GBrep, wire: Vec<(usize, bool)>, size: f64) -> R<GBrep> {
    let (n, m) = (run.len(), corners.len());
    // The sides as places in the run.
    let mut sides: Vec<Vec<usize>> = (0..m).map(|i| { let (a, b) = (corners[i], corners[(i + 1) % m]); (0..(b + n - a - 1) % n + 1).map(|k| (a + k) % n).collect() }).collect();
    let curve = |s: &[usize]| Side::new(s.iter().map(|&k| (&ps[run[k].0], run[k].1)).collect());
    if m == 3 {
        // The point goes to the sharpest corner: the first side starts there.
        let sharp = |i: usize| { let (a, b) = (curve(&sides[i]).d1(0.0).1, curve(&sides[(i + 2) % 3]).d1(1.0).1); dot(unit(a), unit(b)) };
        let k = (0..3).min_by(|&a, &b| sharp(a).total_cmp(&sharp(b))).unwrap();
        sides.rotate_left(k);
    }
    let run_of: Vec<Option<Side>> = match m {
        2 => vec![Some(curve(&sides[0])), None, Some(curve(&sides[1])), None],
        3 => vec![Some(curve(&sides[0])), Some(curve(&sides[1])), Some(curve(&sides[2])), None],
        _ => sides.iter().map(|s| Some(curve(s))).collect(),
    };
    let at: Vec<Vec<usize>> = match m {
        2 => vec![sides[0].clone(), vec![], sides[1].clone(), vec![]],
        3 => vec![sides[0].clone(), sides[1].clone(), sides[2].clone(), vec![]],
        _ => sides,
    };
    // Bottom and top by u, left and right by v, each from the corner at (0, 0) or next to it.
    let corner = [run_of[0].as_ref().unwrap().p(0.0), run_of[0].as_ref().unwrap().p(1.0), run_of[2].as_ref().unwrap().p(0.0), run_of[2].as_ref().unwrap().p(1.0)];
    let along = |k: usize, x: f64| -> (P3, P3) {
        match &run_of[k] {
            Some(s) if k < 2 => s.d1(x),
            Some(s) => { let (p, d) = s.d1(1.0 - x); (p, mul(d, -1.0)) }
            None => (corner[k], [0.0; 3]),
        }
    };
    let c = |i: usize, j: usize| corner[[[0, 3], [1, 2]][i][j]];
    let base = |u: f64, v: f64| {
        let mut p = [0.0; 3];
        for (q, w) in [(along(0, u).0, 1.0 - v), (along(2, u).0, v), (along(3, v).0, 1.0 - u), (along(1, v).0, u), (c(0, 0), -(1.0 - u) * (1.0 - v)), (c(1, 0), -u * (1.0 - v)), (c(0, 1), -(1.0 - u) * v), (c(1, 1), -u * v)] {
            p = madd(p, q, w);
        }
        p
    };
    // The patch's own slope across side k at x, towards growing u or v.
    let ends: Vec<[P3; 2]> = (0..4).map(|k| [along(k, 0.0).1, along(k, 1.0).1]).collect();
    let slope = |k: usize, x: f64| {
        // The two sides beside this one, and the end of each that is on it.
        let (l, r, e) = match k { 0 => (3, 1, 0), 2 => (3, 1, 1), 3 => (0, 2, 0), _ => (0, 2, 1) };
        let (o, i) = (if k % 2 == 0 { sub(along(2, x).0, along(0, x).0) } else { sub(along(1, x).0, along(3, x).0) }, 1.0 - x);
        let d = if k % 2 == 0 { [sub(c(0, 1), c(0, 0)), sub(c(1, 1), c(1, 0))] } else { [sub(c(1, 0), c(0, 0)), sub(c(1, 1), c(0, 1))] };
        [(ends[l][e], i), (ends[r][e], x), (d[0], -i), (d[1], -x)].into_iter().fold(o, |p, (q, w)| madd(p, q, w))
    };
    let next = |k: usize, x: f64| run_of[k].as_ref().and_then(|s| s.next(if k < 2 { x } else { 1.0 - x }));
    // What the neighbour changes in it.
    let change = |k: usize, x: f64| -> P3 {
        let Some(n) = next(k, x) else { return [0.0; 3] };
        let d = slope(k, x);
        sub(turned(d, n, k == 1 || k == 2), d)
    };
    let smooth = ps.iter().any(|p| p.to.is_some());
    let mut twist = [[[0.0; 3]; 2]; 4];
    if smooth {
        for k in 0..4 {
            for (e, x) in [0.0, 1.0].into_iter().enumerate() {
                // The next side leaves the corner along the neighbour, or no smooth face is there.
                if len(change(k, x)) > 1e-5 * len(slope(k, x)).max(1e-9 * size) {
                    return Err("fill: at a corner the edges and the neighbours ask for different directions".into());
                }
                let h = if e == 0 { 1e-3 } else { -1e-3 };
                for (j, w) in [-25.0, 48.0, -36.0, 16.0, -3.0].into_iter().enumerate() {
                    twist[k][e] = madd(twist[k][e], change(k, x + h * j as f64), w / (12.0 * h));
                }
            }
        }
    }
    let point = |u: f64, v: f64| {
        let mut p = base(u, v);
        if !smooth {
            return p;
        }
        // Slope one at one end, none at the other, and no height at either.
        let h = |x: f64| [x * (1.0 - x) * (1.0 - x), -x * x * (1.0 - x)];
        let (hu, hv) = (h(u), h(v));
        for (k, w) in [(0, hv[0]), (2, hv[1]), (3, hu[0]), (1, hu[1])] {
            p = madd(p, change(k, if k % 2 == 0 { u } else { v }), w);
        }
        for i in 0..2 {
            for j in 0..2 {
                // How far from the side across (u = i) and the side along (v = j).
                let (a, b) = (if i == 0 { u } else { 1.0 - u }, if j == 0 { v } else { 1.0 - v });
                if a + b > 0.0 {
                    let (across, on) = (if i == 0 { 3 } else { 1 }, if j == 0 { 0 } else { 2 });
                    let t = mul(add(mul(twist[across][j], a), mul(twist[on][i], b)), 1.0 / (a + b));
                    p = madd(p, t, -hu[i] * hv[j]);
                }
            }
        }
        p
    };
    let breaks = |k: usize| -> Vec<(f64, usize)> { run_of[k].as_ref().map_or(Vec::new(), |s| s.breaks().into_iter().map(|(x, m)| (if k < 2 { x } else { 1.0 - x }, m)).collect()) };
    let two = |a: usize, b: usize| sorted(breaks(a).into_iter().chain(breaks(b)).collect());
    let tol = if smooth { 1e-9 * size } else { (1e-9 * size).max(1e-8) };
    let s = Surface::Nurbs(Shared::new(fit(&point, [two(0, 2), two(3, 1)], [[0.0, 1.0]; 2], tol, &|_, _, _| Ok(())).map_err(own)?));
    if !regular(&s, [[0.0, 1.0]; 2], &|_| true) {
        return Err("fill: the face folds".into());
    }
    // Parameter curves: straight where a side is one edge; and the points as sides.
    let mut loop_: Vec<(usize, bool)> = Vec::new();
    let square = |k: usize, x: f64| match k { 0 => [x, 0.0], 1 => [1.0, x], 2 => [1.0 - x, 1.0], _ => [0.0, 1.0 - x] };
    for k in 0..4 {
        let Some(side) = &run_of[k] else {
            let v = if at[k].is_empty() { let last = *at[(k + 3) % 4].last().unwrap(); (last + 1) % n } else { unreachable!() };
            let (a, b) = (square(k, 0.0), square(k, 1.0));
            g.edges.push(GEdge { curve: None, t0: 0.0, t1: 1.0, v0: v, v1: v, tol: 1e-7, pcs: vec![(0, PCurve::Line { o: a, d: [b[0] - a[0], b[1] - a[1]] }, None)].into() });
            loop_.push((g.edges.len() - 1, true));
            continue;
        };
        for (i, &e) in at[k].iter().enumerate() {
            let (a, b) = (g.edges[e].t0, g.edges[e].t1);
            let (x, y) = (square(k, side.place(i, a)), square(k, side.place(i, b)));
            let pc = if at[k].len() == 1 {
                let d = [(y[0] - x[0]) / (b - a), (y[1] - x[1]) / (b - a)];
                PCurve::Line { o: [x[0] - d[0] * a, x[1] - d[1] * a], d }
            } else {
                on_side(side, i, a, b, &|x| square(k, x))
            };
            g.edges[e].pcs.push((0, pc, None));
            loop_.push(wire[e]);
        }
    }
    g.faces.push(GFace { surf: s, rev: false, wires: vec![loop_].into(), tol: 1e-7, tag: 0 });
    let g = done(g, size)?;
    joins(&g, ps, run)?;
    Ok(g)
}

/// The parameter curve of piece i of a side over its own parameter: cubic pieces through the places
/// known for it, with their rates.
fn on_side(side: &Side, i: usize, a: f64, b: f64, to: &dyn Fn(f64) -> P2) -> PCurve {
    // Pieces short enough for the length to be a cubic in the parameter.
    let mut cuts: Vec<f64> = side.at[i].0.breaks().into_iter().map(|x| x.0).chain([a, b]).collect();
    cuts.sort_by(f64::total_cmp);
    let n = (256 / cuts.len()).max(8);
    let knots: Vec<f64> = cuts.windows(2).flat_map(|w| (0..n).map(move |k| w[0] + (w[1] - w[0]) * k as f64 / n as f64)).chain([b]).collect();
    let all = *side.sums.last().unwrap();
    // On from knot to knot: the length from the start each time would take the square of the time.
    let mut x = Vec::with_capacity(knots.len());
    let fw = if side.at[i].1 { 1.0 } else { -1.0 };
    x.push(side.place(i, a));
    for w in knots.windows(2) {
        x.push(x.last().unwrap() + fw * length(side.at[i].0.c, w[0], w[1]) / all);
    }
    let rate = |t: f64| fw * len(side.at[i].0.c.d1(t).1) / all;
    let mut poles = vec![to(x[0])];
    for k in 0..knots.len() - 1 {
        let h = (knots[k + 1] - knots[k]) / 3.0;
        poles.extend([to(x[k] + rate(knots[k]) * h), to(x[k + 1] - rate(knots[k + 1]) * h), to(x[k + 1])]);
    }
    PCurve::Spline { knots: knots.into(), poles: poles.into() }
}

/// No corners: over the unit disc.
fn disc(ps: &[Piece], run: &[(usize, bool)], mut g: GBrep, wire: Vec<(usize, bool)>, size: f64) -> R<GBrep> {
    let side = Side::new(run.iter().map(|&(p, fw)| (&ps[p], fw)).collect());
    if crate::budget::env_on!("BZK_DEBUG_SHEET") {
        eprintln!("disc: {} pieces, breaks {:?}", run.len(), side.breaks());
    }
    // The two places all chords turn about: far from where the run changes its law.
    let mut changes: Vec<f64> = side.breaks().iter().map(|x| x.0).collect();
    changes.push(0.0);
    let clear = |f: f64| changes.iter().map(|b| { let d = (2.0 * (b - f)).rem_euclid(1.0); d.min(1.0 - d) }).fold(1.0, f64::min);
    let start = (0..32).map(|k| (k as f64 + 0.5) / 64.0).max_by(|a, b| clear(*a).total_cmp(&clear(*b))).unwrap();
    let round = |a: f64| (start + a / TAU).rem_euclid(1.0);
    // Along a chord across x, for something given round the rim (its rate at the two places for the
    // chords that shrink to them).
    let chord = |of: &dyn Fn(f64) -> P3, x: f64, y: f64| {
        let a = x.clamp(-1.0, 1.0).acos().clamp(1e-5, PI - 1e-5);
        let (p, q) = (of(a), of(-a));
        madd(mul(add(p, q), 0.5), sub(p, q), 0.5 * y / a.sin())
    };
    let br = sorted(side.breaks().iter().map(|b| ((b.0 - start) * TAU).cos()).zip(side.breaks().iter().map(|b| b.1)).chain([((0.0 - start) * TAU).cos()].map(|x| (x, 2))).filter(|x| x.0.abs() < 1.0 - 1e-9).collect());
    let range = [[-1.0, 1.0], [-1.1, 1.1]];
    let tol = 1e-9 * size;
    let flat = fit(&|x, y| chord(&|a| side.p(round(a)), x, y), [br, Vec::new()], range, tol, &|_, _, _| Ok(())).map_err(own)?;
    let mut s = Surface::Nurbs(Shared::new(flat));
    if ps.iter().any(|p| p.to.is_some()) {
        let first = s.clone();
        // The slope along the radius, and what must be taken off it. (1 - r r falls by 2 at the rim.)
        let off = |a: f64| -> P3 {
            let (y, x) = a.sin_cos();
            let (_, su, sv) = first.d1(x, y);
            let d = add(mul(su, x), mul(sv, y));
            side.next(round(a)).map_or([0.0; 3], |n| mul(sub(d, turned(d, n, true)), 0.5))
        };
        let Surface::Nurbs(n) = &first else { unreachable!() };
        let inner = |k: &Knots| { let (x, m) = k.distinct(); x.into_iter().zip(m).map(|(x, m)| (x, k.deg.saturating_sub(m))).collect::<Vec<_>>() };
        let r = fit(&|x, y| madd(first.at(x, y), chord(&off, x, y), 1.0 - x * x - y * y), [inner(&n.ku), inner(&n.kv)], range, tol, &|_, _, _| Ok(()));
        s = Surface::Nurbs(Shared::new(r.map_err(own)?));
    }
    if !regular(&s, [[-1.0, 1.0]; 2], &|q| q[0].hypot(q[1]) < 1.0) {
        return Err("fill: the face folds".into());
    }
    for (i, &e) in wire.iter().enumerate() {
        let (t0, t1) = (g.edges[e.0].t0, g.edges[e.0].t1);
        // The rim's place is known: the angle is a straight line or a cubic of the parameter, the
        // circle of it is followed closely.
        let angle = |t: f64| (side.place(i, t) - start) * TAU;
        let pc = if side.at.len() == 1 {
            let w = angle(t1) - angle(t0);
            rim(t0, t1, 256, &|t| (angle(t0) + w * (t - t0) / (t1 - t0), w / (t1 - t0)))
        } else {
            let p = &side.at[i];
            let all = *side.sums.last().unwrap();
            rim(t0, t1, 256, &|t| (angle(t), TAU * len(p.0.c.d1(t).1) / all * if p.1 { 1.0 } else { -1.0 }))
        };
        g.edges[e.0].pcs.push((0, pc, None));
    }
    g.faces.push(GFace { surf: s, rev: false, wires: vec![wire].into(), tol: 1e-7, tag: 0 });
    let g = done(g, size)?;
    joins(&g, ps, run)?;
    Ok(g)
}

/// The unit circle by an angle that is a function of t, in n cubic pieces.
fn rim(t0: f64, t1: f64, n: usize, angle: &dyn Fn(f64) -> (f64, f64)) -> PCurve {
    let knots: Vec<f64> = (0..=n).map(|k| t0 + (t1 - t0) * k as f64 / n as f64).collect();
    let at: Vec<(P2, P2)> = knots.iter().map(|&t| { let (a, w) = angle(t); let (s, c) = a.sin_cos(); ([c, s], [-s * w, c * w]) }).collect();
    let h = (t1 - t0) / n as f64 / 3.0;
    let mut poles = vec![at[0].0];
    for w in at.windows(2) {
        let ((p, d), (q, e)) = (w[0], w[1]);
        poles.extend([[p[0] + d[0] * h, p[1] + d[1] * h], [q[0] - e[0] * h, q[1] - e[1] * h], q]);
    }
    PCurve::Spline { knots: knots.into(), poles: poles.into() }
}
