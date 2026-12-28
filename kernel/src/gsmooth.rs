//! Faces of splines that go on smoothly in each other, as one: a wall over an outline of many short
//! spline pieces has a narrow face for each, and what is done to it next (a round at its foot wider than
//! they are) runs into every one of their borders. Lofted and other spline faces that share a whole
//! border, and extrusions of curves that do, get one surface, the same in shape; their edges with one
//! other face get one curve.

use crate::gbool::{faces_from_uses, Use};
use crate::gbrep::*;
use crate::geom::*;
use crate::gfillet::compact;

type H = [f64; 4];

/// A spline in Bezier form: per span its parameters and its rows of poles (one pole a row for a curve).
#[derive(Clone)]
struct Spans {
    deg: usize,
    s: Vec<(f64, f64, Vec<Vec<H>>)>,
}

fn lin(a: H, b: H, t: f64) -> H { [0, 1, 2, 3].map(|i| a[i] + t * (b[i] - a[i])) }
fn off(a: H, b: H) -> f64 { len([a[0] - b[0], a[1] - b[1], a[2] - b[2]]) }

fn onward(a: P3, b: P3) -> bool {
    let (la, lb) = (len(a), len(b));
    la > 0.0 && lb > 0.0 && dot(a, b) > 0.0 && len(cross(a, b)) <= 2e-5 * la * lb
}

impl Spans {
    /// Of the part [a, b] of a spline whose rows of poles are given.
    fn of(kn: &Knots, rows: &[Vec<H>], a: f64, b: f64) -> Spans {
        let (d, eps) = (kn.deg, 1e-12 * (kn.domain().1 - kn.domain().0));
        let mut s = Vec::new();
        for i in d..kn.n() {
            let (lo, hi) = (kn.k[i].max(a), kn.k[i + 1].min(b));
            if hi - lo <= eps {
                continue;
            }
            let pole = |m: usize, c: usize| {
                let mut q: Vec<H> = (0..=d).map(|j| rows[i - d + j][c]).collect();
                for r in 1..=d {
                    let x = if r <= m { hi } else { lo };
                    for j in (r..=d).rev() {
                        let (k0, k1) = (kn.k[i - d + j], kn.k[i + 1 + j - r]);
                        q[j] = lin(q[j - 1], q[j], (x - k0) / (k1 - k0));
                    }
                }
                q[d]
            };
            s.push((lo, hi, (0..=d).map(|m| (0..rows[0].len()).map(|c| pole(m, c)).collect()).collect()));
        }
        Spans { deg: d, s }
    }

    fn curve(c: &Curve, t0: f64, t1: f64) -> Option<Spans> {
        let Curve::Nurbs(n) = c else { return None };
        if n.rational || n.periodic {
            return None;
        }
        let s = Spans::of(&n.kn, &n.pw.iter().map(|p| vec![*p]).collect::<Vec<_>>(), t0, t1);
        (!s.s.is_empty()).then_some(s)
    }

    fn reversed(mut self) -> Spans {
        self.s.reverse();
        for (a, b, r) in &mut self.s {
            (*a, *b) = (-*b, -*a);
            r.reverse();
        }
        self
    }

    fn first(&self) -> &Vec<H> { &self.s[0].2[0] }
    fn last(&self) -> &Vec<H> { &self.s[self.s.len() - 1].2[self.deg] }

    /// Whether o starts where this ends, within `tol`.
    fn meets(&self, o: &Spans, tol: f64) -> bool {
        self.deg == o.deg && self.last().len() == o.first().len() && self.last().iter().zip(o.first()).all(|(a, b)| off(*a, *b) <= tol)
    }

    fn leaves(&self) -> Vec<P3> {
        let (a, b, r) = &self.s[self.s.len() - 1];
        r[self.deg].iter().zip(&r[self.deg - 1]).map(|(p, q)| mul([p[0] - q[0], p[1] - q[1], p[2] - q[2]], self.deg as f64 / (b - a))).collect()
    }
    fn enters(&self) -> Vec<P3> {
        let (a, b, r) = &self.s[0];
        r[1].iter().zip(&r[0]).map(|(p, q)| mul([p[0] - q[0], p[1] - q[1], p[2] - q[2]], self.deg as f64 / (b - a))).collect()
    }

    /// Goes on with o, whose parameters are stretched to the speed this one ends with: the parameter
    /// x of o is then at + by * x.
    fn push(&mut self, mut o: Spans) -> (f64, f64) {
        let sum = |v: Vec<P3>| v.iter().map(|d| len(*d)).sum::<f64>();
        let by = sum(o.enters()) / sum(self.leaves());
        let end = self.s[self.s.len() - 1].1;
        let at = end - by * o.s[0].0;
        let joint = self.last().clone();
        o.s[0].2[0] = joint;
        self.s.extend(o.s.into_iter().map(|(a, b, r)| (at + by * a, at + by * b, r)));
        (at, by)
    }

    /// Knots with as many repeats as the shape needs at each break, and the rows of poles.
    fn knots(&self, tol: f64) -> (Knots, Vec<Vec<H>>) {
        let d = self.deg;
        let br: Vec<f64> = self.s.iter().map(|s| s.0).chain(self.s.last().map(|s| s.1)).collect();
        let mut mu = vec![d; br.len()];
        (mu[0], mu[br.len() - 1]) = (d + 1, d + 1);
        for i in 1..self.s.len() {
            let ((a, b, p), (_, c, q)) = (&self.s[i - 1], &self.s[i]);
            // Once: the shared row divides its neighbours' way as the spans' lengths do.
            let t = (b - a) / (c - a);
            let once = (0..p[0].len()).all(|k| off(lin(p[d - 1][k], q[1][k], t), p[d][k]) <= tol);
            // Twice: the next ones on both sides, gone on with, meet.
            let twice = once && d > 2 && (0..p[0].len()).all(|k| {
                let r = (c - a) / (b - a);
                let s = (c - a) / (c - b);
                off(lin(p[d - 2][k], p[d - 1][k], r), lin(q[2][k], q[1][k], s)) <= tol
            });
            mu[i] = if twice { d - 2 } else if once { d - 1 } else { d };
        }
        let kn = Knots::from_mults(d, &br, &mu);
        // Poles as the polar form at the knots between, from the span in the middle of each one's reach.
        let rows = (0..kn.n()).map(|i| {
            let m = 0.5 * (kn.k[i] + kn.k[i + d + 1]);
            let (a, b, r) = &self.s[br.windows(2).position(|w| m < w[1]).unwrap_or(self.s.len() - 1)];
            (0..r[0].len()).map(|c| {
                let mut q: Vec<H> = r.iter().map(|x| x[c]).collect();
                for n in 1..=d {
                    let t = (kn.k[i + n] - a) / (b - a);
                    for j in 0..=d - n {
                        q[j] = lin(q[j], q[j + 1], t);
                    }
                }
                q[0]
            }).collect()
        }).collect();
        (kn, rows)
    }

    fn into_curve(self, tol: f64) -> Curve {
        let (kn, rows) = self.knots(tol);
        Curve::Nurbs(Shared::new(Nurbs { kn, pw: rows.into_iter().map(|r| r[0]).collect(), rational: false, periodic: false, spans: SpanCache::default() }))
    }
}

/// A face's surface along its first parameter.
fn along(s: &Surface) -> Option<Spans> {
    match s {
        Surface::Nurbs(n) if !n.rational && !n.uclosed && n.ku.deg > 1 => {
            let m = n.kv.n();
            let (a, b) = n.ku.domain();
            Some(Spans::of(&n.ku, &n.pw.chunks(m).map(|r| r.to_vec()).collect::<Vec<_>>(), a, b))
        }
        Surface::Extrusion(c, _) => {
            let Curve::Nurbs(n) = &**c else { return None };
            let (a, b) = n.kn.domain();
            Spans::curve(c, a, b).filter(|s| s.deg > 1 && off(s.first()[0], s.last()[0]) > 0.0)
        }
        _ => None,
    }
}

/// Whether two surfaces have the same second parameter.
fn alike(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Nurbs(a), Surface::Nurbs(b)) => a.kv.deg == b.kv.deg && a.kv.k.len() == b.kv.k.len() && a.kv.k.iter().zip(&b.kv.k).all(|(x, y)| (x - y).abs() <= 1e-12 * (1.0 + x.abs())),
        (Surface::Extrusion(_, d), Surface::Extrusion(_, e)) => dist(*d, *e) <= 1e-12,
        _ => false,
    }
}

/// The solid with the walls that begin beside the given edges in one piece as far as they go on
/// smoothly, and the edges with them; none where there is nothing to join. Of a wall that goes all the
/// way round two faces remain.
pub(crate) fn walls(g: &GBrep, edges: &[usize]) -> Option<GBrep> {
    let (lo, hi) = crate::gprim::bbox(g);
    let scale = dist(lo, hi);
    let tol = 1e-9 * scale.max(1.0);
    let mut uses = vec![Vec::new(); g.edges.len()];
    for (fi, f) in g.faces.iter().enumerate() {
        f.wires.iter().flatten().for_each(|u| uses[u.0].push(fi));
    }
    let sp: Vec<Option<Spans>> = g.faces.iter().map(|f| along(&f.surf)).collect();
    let n = g.faces.len();
    let (mut next, mut prev) = (vec![usize::MAX; n], vec![usize::MAX; n]);
    for (e, u) in uses.iter().enumerate() {
        let &[a, b] = u.as_slice() else { continue };
        if a == b || g.edges[e].curve.is_none() || g.faces[a].rev != g.faces[b].rev || !alike(&g.faces[a].surf, &g.faces[b].surf) {
            continue;
        }
        let (Some(x), Some(y)) = (&sp[a], &sp[b]) else { continue };
        // The edge lies where the one ends and the other starts.
        let on = |f: usize, end: usize| {
            let Some(p) = g.edges[e].pcs.iter().find(|p| p.0 == f) else { return false };
            let s = sp[f].as_ref().unwrap();
            let at = if end == 0 { s.s[0].0 } else { s.s[s.s.len() - 1].1 };
            [g.edges[e].t0, 0.5 * (g.edges[e].t0 + g.edges[e].t1), g.edges[e].t1].iter().all(|&t| (p.1.at(t)[0] - at).abs() < 1e-7 * (1.0 + at.abs()))
        };
        // One direction across the border all along it; how fast the parameter runs may differ.
        let smooth = |a: usize, b: usize| {
            let (r, s) = (&g.faces[a].surf, &g.faces[b].surf);
            let (ua, ub) = (sp[a].as_ref().unwrap(), sp[b].as_ref().unwrap());
            let (ua, ub) = (ua.s[ua.s.len() - 1].1, ub.s[0].0);
            let pc = &g.edges[e].pcs.iter().find(|p| p.0 == a).unwrap().1;
            let (v0, v1) = (pc.at(g.edges[e].t0)[1], pc.at(g.edges[e].t1)[1]);
            (0..=16).all(|k| {
                let v = v0 + (v1 - v0) * k as f64 / 16.0;
                onward(r.d1(ua, v).1, s.d1(ub, v).1)
            })
        };
        let (a, b) = if on(a, 1) && on(b, 0) && x.meets(y, tol) && smooth(a, b) { (a, b) } else if on(b, 1) && on(a, 0) && y.meets(x, tol) && smooth(b, a) { (b, a) } else { continue };
        // Two faces with more than one edge between them stay.
        if next[a] == usize::MAX && prev[b] == usize::MAX {
            (next[a], prev[b]) = (b, a);
        } else {
            if next[a] != usize::MAX { prev[next[a]] = usize::MAX; }
            if prev[b] != usize::MAX { next[prev[b]] = usize::MAX; }
            (next[a], prev[b]) = (usize::MAX, usize::MAX);
        }
    }
    let mut out = g.clone();
    let mut done = vec![false; n];
    let mut gone = Vec::new();
    for &f in edges.iter().flat_map(|&e| &uses[e]) {
        if done[f] || sp[f].is_none() {
            continue;
        }
        let mut a = f;
        while prev[a] != usize::MAX && prev[a] != f {
            a = prev[a];
        }
        let round = prev[a] == f;
        let mut run = vec![a];
        while next[run[run.len() - 1]] != usize::MAX && next[run[run.len() - 1]] != a {
            run.push(next[run[run.len() - 1]]);
        }
        run.iter().for_each(|&f| done[f] = true);
        // One that ends where it began, with a corner there or not, stays in two: parted where the pieces are
        // widest, away from its ends.
        let of = |f: usize| sp[f].as_ref().unwrap();
        let closed = round || of(run[0]).first().iter().zip(of(run[run.len() - 1]).last()).all(|(a, b)| off(*a, *b) <= 10.0 * tol);
        let wide = |f: usize| of(f).s.iter().map(|s| s.2.windows(2).map(|w| off(w[0][0], w[1][0])).sum::<f64>()).sum::<f64>();
        let m = run.len();
        let two = |i: &usize| wide(run[i - 1]).min(wide(run[*i]));
        let part = (1..m).filter(|&i| 4 * i >= m && 4 * i <= 3 * m).max_by(|a, b| two(a).total_cmp(&two(b)));
        for run in if closed { part.map_or(vec![], |i| vec![&run[..i], &run[i..]]) } else { vec![&run[..]] } {
            if run.len() > 1 {
                match one(&mut out, run, &sp, scale) {
                    Ok(()) => gone.extend(&run[1..]),
                    Err(e) => if crate::budget::debug_on() { eprintln!("walls {run:?} stay apart: {e}") },
                }
            }
        }
    }
    if gone.is_empty() {
        return None;
    }
    leave(&mut out, &gone);
    joined_edges(&mut out);
    compact(&mut out);
    out.fix_tolerances();
    Some(out)
}

/// The run's faces as the first of them.
fn one(g: &mut GBrep, run: &[usize], sp: &[Option<Spans>], scale: f64) -> Result<(), String> {
    let first = run[0];
    let mut all = sp[first].clone().ok_or("no spline")?;
    let mut to = vec![(0.0, 1.0)];
    for &f in &run[1..] {
        to.push(all.push(sp[f].clone().ok_or("no spline")?));
    }
    let (kn, rows) = all.knots(1e-10 * scale.max(1.0));
    let surf = match &g.faces[first].surf {
        Surface::Nurbs(n) => Surface::Nurbs(Shared::new(NurbsS::new(kn, n.kv.clone(), rows.concat(), false, 1e-9))),
        Surface::Extrusion(_, d) => Surface::Extrusion(Box::new(Curve::Nurbs(Shared::new(Nurbs { kn, pw: rows.concat(), rational: false, periodic: false, spans: SpanCache::default() }))), *d),
        _ => return Err("no spline".into()),
    };
    let mut count = vec![0; g.edges.len()];
    run.iter().flat_map(|&f| g.faces[f].wires.iter().flatten()).for_each(|u| count[u.0] += 1);
    let mut us = Vec::new();
    for (&f, &(at, by)) in run.iter().zip(&to) {
        for &(e, fw) in g.faces[f].wires.iter().flatten() {
            if count[e] == 2 {
                continue;
            }
            let ed = &g.edges[e];
            let (_, pc, pc2) = ed.pcs.iter().find(|x| x.0 == f).ok_or("no parameter curve")?;
            if pc2.is_some() {
                return Err("a seam".into());
            }
            let m = |p: P2| [at + by * p[0], p[1]];
            let w = |p: P2| [by * p[0], p[1]];
            let pc = match pc {
                PCurve::Line { o, d } => PCurve::Line { o: m(*o), d: w(*d) },
                PCurve::Trig { o, d, x, y } => PCurve::Trig { o: m(*o), d: w(*d), x: w(*x), y: w(*y) },
                PCurve::Spline { knots, poles } => PCurve::Spline { knots: knots.clone(), poles: poles.iter().map(|p| m(*p)).collect() },
            };
            for k in 0..=6 {
                let t = ed.t0 + (ed.t1 - ed.t0) * k as f64 / 6.0;
                let (p, q) = (pc.at(t), ed.pcs.iter().find(|x| x.0 == f).unwrap().1.at(t));
                if dist(surf.at(p[0], p[1]), g.faces[f].surf.at(q[0], q[1])) > 1e-8 * scale.max(1.0) {
                    return Err("another shape".into());
                }
            }
            let (v0, v1, a, b) = if fw { (ed.v0, ed.v1, ed.t0, ed.t1) } else { (ed.v1, ed.v0, ed.t1, ed.t0) };
            let (uv0, uv1) = (pc.at(a), pc.at(b));
            us.push(Use { e, fw, pc, pc2: None, v0, v1, uv0, uv1 });
        }
    }
    let ftol = run.iter().map(|&f| g.faces[f].tol).fold(0.0, f64::max);
    let n = g.faces.len();
    let before: Vec<_> = g.edges.iter().map(|e| e.pcs.clone()).collect();
    g.edges.iter_mut().for_each(|e| e.pcs.retain(|x| !run.contains(&x.0)));
    let rev = g.faces[first].rev;
    let made = faces_from_uses(g, &surf, rev, ftol, &us, scale);
    if !matches!(&made, Ok(m) if m[..] == [n]) {
        g.edges.iter_mut().zip(before).for_each(|(e, p)| e.pcs = p);
        g.faces.truncate(n);
        return Err(made.err().unwrap_or("more than one face".into()));
    }
    let mut f = g.faces.pop().unwrap();
    f.tag = g.faces[first].tag;
    g.faces[first] = f;
    g.edges.iter_mut().flat_map(|e| &mut e.pcs).filter(|x| x.0 == n).for_each(|x| x.0 = first);
    Ok(())
}

fn leave(g: &mut GBrep, gone: &[usize]) {
    let mut place = Vec::new();
    let mut n = 0;
    for f in 0..g.faces.len() {
        let stays = !gone.contains(&f);
        place.push(if stays { n } else { usize::MAX });
        n += usize::from(stays);
    }
    let mut k = 0;
    g.faces.retain(|_| { k += 1; place[k - 1] != usize::MAX });
    for s in &mut g.shells {
        s.retain(|&f| place[f] != usize::MAX);
        s.iter_mut().for_each(|f| *f = place[*f]);
    }
    for e in &mut g.edges {
        e.pcs.retain(|x| place[x.0] != usize::MAX);
        e.pcs.iter_mut().for_each(|x| x.0 = place[x.0]);
    }
}

/// Runs of spline edges between the same two faces that go on smoothly in each other, as one edge each.
fn joined_edges(g: &mut GBrep) {
    let mut sides = vec![Vec::new(); g.edges.len()];
    let mut at: Vec<Vec<usize>> = vec![Vec::new(); g.verts.len()];
    for (fi, f) in g.faces.iter().enumerate() {
        f.wires.iter().flatten().for_each(|u| sides[u.0].push(fi));
    }
    for (e, ed) in g.edges.iter().enumerate().filter(|x| !sides[x.0].is_empty()) {
        at[ed.v0].push(e);
        at[ed.v1].push(e);
    }
    sides.iter_mut().for_each(|s| s.sort_unstable());
    let goes_on = |v: usize, e: usize| match at[v][..] {
        [a, b] if a != b && sides[a] == sides[b] && sides[a].len() == 2 && sides[a][0] != sides[a][1] => Some(if a == e { b } else { a }),
        _ => None,
    };
    let mut done = vec![false; g.edges.len()];
    for e in 0..g.edges.len() {
        if done[e] || sides[e].len() != 2 {
            continue;
        }
        // Back to where the run starts, then along it: edges and whether they run its way.
        let far = |e: usize, v: usize| if g.edges[e].v0 == v { g.edges[e].v1 } else { g.edges[e].v0 };
        let (mut a, mut v) = (e, g.edges[e].v0);
        while let Some(b) = goes_on(v, a).filter(|&b| b != e) {
            (v, a) = (far(b, v), b);
        }
        let mut run = vec![(a, g.edges[a].v0 == v)];
        let mut w = far(a, v);
        while let Some(b) = goes_on(w, run[run.len() - 1].0).filter(|&b| b != a) {
            run.push((b, g.edges[b].v0 == w));
            w = far(b, w);
        }
        run.iter().for_each(|x| done[x.0] = true);
        if run.len() < 2 || v == w {
            continue;
        }
        let whole = |run: &[(usize, bool)]| -> Option<GEdge> {
            let bez = |&(e, fw): &(usize, bool)| {
                let ed = &g.edges[e];
                Spans::curve(ed.curve.as_ref()?, ed.t0, ed.t1).map(|s| if fw { s } else { s.reversed() })
            };
            let mut all = bez(&run[0])?;
            let tol = run.iter().map(|x| g.edges[x.0].tol).fold(1e-7, f64::max);
            // Where each piece's parameter goes.
            let mut to = vec![(0.0, 1.0)];
            for x in &run[1..] {
                let o = bez(x)?;
                if !all.meets(&o, 4.0 * tol) || !onward(all.leaves()[0], o.enters()[0]) {
                    return None;
                }
                to.push(all.push(o));
            }
            let (t0, t1) = (all.s[0].0, all.s[all.s.len() - 1].1);
            let c = all.into_curve(0.1 * tol);
            let mut tol = tol;
            let mut pcs = Vec::new();
            for (f, ..) in &g.edges[run[0].0].pcs {
                let (mut knots, mut poles): (Vec<f64>, Vec<P2>) = Default::default();
                for (&(e, fw), &(at, by)) in run.iter().zip(&to) {
                    let ed = &g.edges[e];
                    let (_, pc, two) = ed.pcs.iter().find(|x| x.0 == *f)?;
                    if two.is_some() {
                        return None;
                    }
                    let (mut k, mut p) = pc.cubics(ed.t0, ed.t1);
                    if !fw {
                        k = k.iter().rev().map(|x| -x).collect();
                        p.reverse();
                    }
                    k.iter_mut().for_each(|x| *x = at + by * *x);
                    if let Some(l) = poles.pop() {
                        if (l[0] - p[0][0]).abs().max((l[1] - p[0][1]).abs()) > 1e-6 * (1.0 + l[0].abs() + l[1].abs()) {
                            return None;
                        }
                        k.remove(0);
                    }
                    knots.extend(k);
                    poles.extend(p);
                }
                let pc = PCurve::Spline { knots: knots.into(), poles: poles.into() };
                let dev = (0..=8 * run.len()).map(|i| t0 + (t1 - t0) * i as f64 / (8 * run.len()) as f64).map(|t| { let q = pc.at(t); dist(c.at(t), g.faces[*f].surf.at(q[0], q[1])) }).fold(0.0, f64::max);
                if !(dev < 20.0 * tol) {
                    if crate::budget::debug_on() {
                        eprintln!("edges {run:?} stay apart: {dev:e} off face {f}");
                    }
                    return None;
                }
                tol = tol.max(1.5 * dev);
                pcs.push((*f, pc, None));
            }
            Some(GEdge { curve: Some(c), t0, t1, v0: v, v1: w, tol, pcs: pcs.into() })
        };
        let Some(new) = whole(&run) else { continue };
        let (keep, way) = run[0];
        g.edges[keep] = new;
        for wire in g.faces.iter_mut().flat_map(|f| &mut f.wires) {
            wire.retain(|u| !run[1..].iter().any(|x| x.0 == u.0));
            wire.iter_mut().filter(|u| u.0 == keep).for_each(|u| u.1 = u.1 == way);
        }
    }
}
