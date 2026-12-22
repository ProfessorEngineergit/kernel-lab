//! What a shell's inner offset puts at concave edges and where they meet.
//!
//! Moving the faces of a solid inward by t opens a gap along every concave edge. The points at
//! distance t from the edge fill it: a pipe of radius t round the edge (a cylinder round a line,
//! part of a torus round an arc), tangent to both moved faces. This file plans the ends of the
//! pipes. Round a vertex the faces and edges form a cycle; tangent faces count as one. By the
//! kinds of the edges that remain, the pipe ends are:
//!
//! - all concave: every moved face touches the ball of radius t round the vertex in one point.
//!   The pipes end on the ball's great arcs between those points; with three or more moved faces
//!   the arcs bound a patch of the ball, with two the pipes join (a tangent chain).
//! - one concave, two convex: the third face, moved, cuts the pipe off.
//! - two concave, one convex: the two pipes have crossing axes and one radius, so they meet in a
//!   plane ellipse (a mitre). Where the walls lean differently, the convex edge runs into the
//!   pipe of one wall first, and the other wall cuts that pipe from there to the mitre.
//! - concave and convex in turn, four edges: each pipe dives into the region the other wall
//!   pair leaves, and is cut by the moved face it meets there.
//!
//! Anything else is refused.

use crate::gbrep::*;
use crate::geom::*;
use crate::gshell::{Kind, n_out, sdist};

type R<T> = Result<T, String>;

/// The solid and its moved faces, as the join plan needs them.
pub(crate) struct Ctx<'a> {
    pub g: &'a GBrep,
    pub ef: &'a [Vec<(usize, bool)>],
    pub kinds: &'a [Kind],
    pub surfs: &'a [Surface],
    pub open: &'a [usize],
    pub t: f64,
    pub tol: f64,
    pub scale: f64,
}

/// An end curve of a pipe, from new vertex v0 to v1.
pub(crate) struct Cut {
    pub curve: Curve,
    pub t0: f64,
    pub t1: f64,
    pub v0: usize,
    pub v1: usize,
    /// A moved face the curve also bounds, the two edges of it the curve goes between, and their
    /// old common vertex.
    pub insert: Option<(usize, usize, usize, usize)>,
}

/// One end of a pipe: the new vertices on both moved faces and the cuts from the first to the
/// second (cut, whether it runs forward).
#[derive(Clone)]
pub(crate) struct End {
    pub a: usize,
    pub b: usize,
    pub chain: Vec<(usize, bool)>,
}

pub(crate) struct Pipe {
    pub e: usize,
    pub fa: usize,
    pub fb: usize,
    pub surf: Surface,
    /// Where the pipe touches the moved faces fa and fb.
    pub ta: Curve,
    pub tb: Curve,
    pub ends: [End; 2],
}

pub(crate) struct Ball {
    pub c: P3,
    /// Direction from the vertex to the middle of the patch.
    pub m: P3,
    pub cuts: Vec<usize>,
}

pub(crate) struct Plan {
    /// New positions: of the solid's vertices (None: not an end of a pipe), then added ones.
    pub pts: Vec<Option<P3>>,
    /// Per edge: its new end vertices.
    pub endv: Vec<[usize; 2]>,
    pub cuts: Vec<Cut>,
    pub pipes: Vec<Pipe>,
    pub balls: Vec<Ball>,
    pub paths: Vec<Path>,
}

/// Cuts that go into a wall's boundary at a corner, from the edge end arriving there to the one
/// leaving (each cut with whether it runs forward).
pub(crate) struct Path {
    pub f: usize,
    pub i: EdgeEnd,
    pub o: EdgeEnd,
    pub cuts: Vec<(usize, bool)>,
}

/// An end of an edge: (edge, 0 at its start or 1 at its end).
pub(crate) type EdgeEnd = (usize, usize);

/// Per vertex the corners of the faces there: (face, edge end arriving, edge end leaving).
pub(crate) fn corners(g: &GBrep) -> Vec<Vec<(usize, EdgeEnd, EdgeEnd)>> {
    let mut out = vec![Vec::new(); g.verts.len()];
    for (fi, f) in g.faces.iter().enumerate() {
        for w in &f.wires {
            for (k, &(e, fw)) in w.iter().enumerate() {
                let (x, xf) = w[(k + 1) % w.len()];
                let v = if fw { g.edges[e].v1 } else { g.edges[e].v0 };
                let (i, o) = ((e, fw as usize), (x, !xf as usize));
                // Wires run about the surface's normal, which a reversed face turns round.
                out[v].push(if f.rev { (fi, o, i) } else { (fi, i, o) });
            }
        }
    }
    out
}

/// The faces round a vertex, tangent neighbours in one class, and the edge ends between the
/// classes: sep[i] lies between class i and class i + 1.
pub(crate) struct Round {
    pub cls: Vec<Vec<usize>>,
    pub sep: Vec<EdgeEnd>,
}

pub(crate) fn round(corners: &[(usize, EdgeEnd, EdgeEnd)], kinds: &[Kind]) -> R<Round> {
    let mut cyc: Vec<(usize, EdgeEnd)> = Vec::new();
    let mut cur = 0;
    loop {
        cyc.push((corners[cur].0, corners[cur].2));
        cur = corners.iter().position(|c| c.1 == corners[cur].2).ok_or("shell: faces round a vertex do not close")?;
        if cur == 0 {
            break;
        }
        if cyc.len() > corners.len() {
            return Err("shell: faces round a vertex do not close".into());
        }
    }
    if cyc.len() != corners.len() {
        return Err("shell: a vertex where the solid touches itself".into());
    }
    let smooth = |e: usize| matches!(kinds[e], Kind::Tangent | Kind::Seam);
    // Start behind an edge that separates two classes.
    let s = cyc.iter().position(|c| !smooth(c.1.0)).ok_or("shell: no edge at a vertex")?;
    let n = cyc.len();
    let mut r = Round { cls: vec![Vec::new()], sep: Vec::new() };
    for k in 0..n {
        let (f, e) = cyc[(s + 1 + k) % n];
        r.cls.last_mut().unwrap().push(f);
        if !smooth(e.0) {
            r.sep.push(e);
            if k + 1 < n {
                r.cls.push(Vec::new());
            }
        }
    }
    Ok(r)
}

/// Where the line c, followed from parameter s0, meets the surface.
pub(crate) fn hit(c: &Curve, s0: f64, surf: &Surface, scale: f64) -> R<P3> {
    let mut s = s0;
    let f = |s: f64| sdist(surf, c.at(s)).ok_or("shell: a face of this kind cannot be offset yet");
    for _ in 0..60 {
        let hs = 1e-6 * scale;
        let df = (f(s + hs)? - f(s - hs)?) / (2.0 * hs);
        if df.abs() < 1e-12 {
            return Err("shell: a tangent line runs along an end face".into());
        }
        let ds = f(s)? / df;
        s -= ds;
        if ds.abs() < 1e-14 * scale {
            break;
        }
    }
    if f(s)?.abs() > 1e-9 * scale {
        return Err("shell: a tangent line misses its end face".into());
    }
    Ok(c.at(s))
}

impl Ctx<'_> {
    /// The edge's curve and range; a spline that is a straight line as one.
    pub(crate) fn plain(&self, e: usize) -> (Curve, f64, f64) {
        let ed = &self.g.edges[e];
        let c = ed.curve.as_ref().unwrap();
        if let Curve::Nurbs(_) = c {
            let (p, q) = (c.at(ed.t0), c.at(ed.t1));
            let l = dist(p, q);
            if l > 10.0 * self.tol {
                let d = mul(sub(q, p), 1.0 / l);
                let mut last = 0.0;
                let straight = (1..=32).all(|k| {
                    let w = sub(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0), p);
                    let s = dot(w, d);
                    let ok = s > last && len(sub(w, mul(d, s))) <= 0.1 * self.tol;
                    last = s;
                    ok
                });
                if straight {
                    return (Curve::Line { p, d }, 0.0, l);
                }
            }
        }
        (c.clone(), ed.t0, ed.t1)
    }

    /// The curve at an edge end: its parameter there and which way the parameter runs from the
    /// vertex on.
    pub(crate) fn plain_end(&self, e: EdgeEnd) -> (Curve, f64, f64) {
        let (c, t0, t1) = self.plain(e.0);
        let up = (t1 - t0).signum();
        if e.1 == 0 { (c, t0, up) } else { (c, t1, -up) }
    }

    /// The edge moved with its face f: a line along the wall, or a circle moved by one
    /// (radial, axial) step all along it.
    pub(crate) fn shifted(&self, e: usize, f: usize) -> R<Curve> {
        let (c, t0, t1) = self.plain(e);
        let step = |k: usize| {
            let q = c.at(t0 + (t1 - t0) * k as f64 / 4.0);
            (q, mul(n_out(&self.g.faces[f], q, None), -self.t))
        };
        match &c {
            Curve::Line { p, d } => {
                let m = step(2).1;
                if dist(step(0).1, m) > self.tol || dist(step(4).1, m) > self.tol {
                    return Err("shell: a concave edge whose faces turn along it".into());
                }
                Ok(Curve::Line { p: add(*p, m), d: *d })
            }
            Curve::Circle { ax, r } => {
                let mut first: Option<(f64, f64)> = None;
                for k in 0..=4 {
                    let (q, dl) = step(k);
                    let x = (dot(dl, unit(sub(q, ax.o))), dot(dl, ax.z));
                    let f0 = *first.get_or_insert(x);
                    if (f0.0 - x.0).abs() > 0.1 * self.tol || (f0.1 - x.1).abs() > 0.1 * self.tol {
                        return Err("shell: a concave arc whose faces are not coaxial".into());
                    }
                }
                let sh = first.unwrap();
                if r + sh.0 < 10.0 * self.tol {
                    return Err("shell: a concave arc shrinks to nothing".into());
                }
                Ok(Curve::Circle { ax: Ax { o: madd(ax.o, ax.z, sh.1), ..*ax }, r: r + sh.0 })
            }
            _ => Err("shell: a concave edge that is not straight".into()),
        }
    }

    /// The pipe round the edge e and the curves along which it touches the moved faces fa and fb.
    pub(crate) fn pipe_surface(&self, e: usize, fa: usize, fb: usize) -> R<(Surface, Curve, Curve)> {
        let (c, t0, t1) = self.plain(e);
        if t1 <= t0 {
            return Err("shell: a concave edge of this kind".into());
        }
        let surf = match &c {
            Curve::Line { p: lp, .. } => {
                // Cylinder frame: x toward the first touching line, y toward the second.
                let m = c.at(t0 + (t1 - t0) * 0.5);
                let (na, nb) = (n_out(&self.g.faces[fa], m, None), n_out(&self.g.faces[fb], m, None));
                let x = mul(na, -1.0);
                let y = unit(sub(mul(nb, -1.0), mul(x, dot(mul(nb, -1.0), x))));
                Surface::Cyl(Ax { o: *lp, z: cross(x, y), x, y }, self.t)
            }
            Curve::Circle { ax, r } => Surface::Torus(*ax, *r, self.t),
            _ => return Err("shell: a concave edge that is not straight".into()),
        };
        Ok((surf, self.shifted(e, fa)?, self.shifted(e, fb)?))
    }

    fn is_open(&self, f: usize) -> bool {
        self.open.contains(&f)
    }

    /// The line an edge end leaves its vertex along (unit direction away from it).
    pub(crate) fn away(&self, e: EdgeEnd) -> P3 {
        let ed = &self.g.edges[e.0];
        let c = ed.curve.as_ref().unwrap();
        let (t, s) = if e.1 == 0 { (ed.t0, 1.0) } else { (ed.t1, -1.0) };
        mul(unit(c.d1(t).1), s * (ed.t1 - ed.t0).signum())
    }

    /// The line along which the pipe round a straight edge touches the moved face f.
    fn touch(&self, e: EdgeEnd, v: P3, f: usize) -> Curve {
        Curve::Line { p: madd(v, n_out(&self.g.faces[f], v, None), -self.t), d: self.away(e) }
    }

    /// The plane section of the pipe round the straight edge e through v, from p to q the short way.
    pub(crate) fn section(&self, e: EdgeEnd, v: P3, gax: &Ax, p: P3, q: P3) -> R<(Curve, f64, f64)> {
        let ax = Ax::new(v, self.away(e), None);
        let gax = Ax { z: unit(cross(gax.x, gax.y)), ..*gax };
        let c = crate::gfillet::cyl_plane(&ax, self.t, &gax, p, q)?;
        let c0 = c.project(p, None);
        let mut c1 = c.project(q, Some(c0));
        while c1 - c0 > std::f64::consts::PI {
            c1 -= std::f64::consts::TAU;
        }
        while c0 - c1 > std::f64::consts::PI {
            c1 += std::f64::consts::TAU;
        }
        if !(c1 - c0 > 1e-9) {
            return Err("shell: unexpected direction of a pipe's end cut".into());
        }
        if dist(c.at(c0), p) > self.tol || dist(c.at(c1), q) > self.tol {
            return Err("shell: a pipe's end cut is off".into());
        }
        Ok((c, c0, c1))
    }
}

impl Plan {
    /// A new vertex at p for the old vertex v: the first one takes v's place.
    pub(crate) fn point(&mut self, v: usize, p: P3) -> usize {
        if self.pts[v].is_none() {
            self.pts[v] = Some(p);
            return v;
        }
        self.pts.push(Some(p));
        self.pts.len() - 1
    }
}

/// Plans the pipes round the edges `concave` (rings, closed circles on their own, left out).
pub(crate) fn plan(cx: &Ctx, concave: &[usize]) -> R<Plan> {
    let g = cx.g;
    let mut pl = Plan {
        pts: vec![None; g.verts.len()],
        endv: g.edges.iter().map(|ed| [ed.v0, ed.v1]).collect(),
        cuts: Vec::new(),
        pipes: Vec::new(),
        balls: Vec::new(),
        paths: Vec::new(),
    };
    if concave.is_empty() {
        return Ok(pl);
    }
    let cs = corners(g);
    let is_pipe = |e: EdgeEnd| concave.contains(&e.0);
    // Per pipe end: the vertices on its two faces and the cuts between, from the first face.
    let mut ends: Vec<(EdgeEnd, usize, End)> = Vec::new();
    let mut vs: Vec<usize> = concave.iter().flat_map(|&e| [g.edges[e].v0, g.edges[e].v1]).collect();
    vs.sort_unstable();
    vs.dedup();
    for v in vs {
        let p = g.verts[v].p;
        if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
            eprintln!("pipes at v{v}");
        }
        let r = round(&cs[v], cx.kinds)?;
        for e in &r.sep {
            if cx.kinds[e.0] == Kind::Concave && !is_pipe(*e) {
                return Err("shell: a concave edge of an opened face at the end of another".into());
            }
        }
        let (np, nc, ne) = (pl.pts.len(), pl.cuts.len(), ends.len());
        if let Err(why) = at_vertex(cx, &mut pl, &mut ends, v, p, r, &is_pipe) {
            if std::env::var_os("BZK_NO_SHELL_CORNER").is_some() {
                return Err(why);
            }
            // Back to where the vertex was, then by the general way.
            pl.pts.truncate(np);
            pl.pts[v] = None;
            pl.cuts.truncate(nc);
            ends.truncate(ne);
            for (e, ed) in g.edges.iter().enumerate() {
                for (k, x) in [ed.v0, ed.v1].into_iter().enumerate() {
                    if x == v {
                        pl.endv[e][k] = v;
                    }
                }
            }
            if let Err(w) = crate::gshell_corner::mixed(cx, &mut pl, &mut ends, v, &cs[v], &is_pipe) {
                if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                    eprintln!("corner at v{v}: {why} / {w}");
                }
                return Err(w);
            }
        }
    }
    for &e in concave {
        let mut es = Vec::new();
        let (fa, fb) = (cx.ef[e][0].0, cx.ef[e][1].0);
        for k in 0..2 {
            let (_, f, en) = ends.iter().find(|x| x.0 == (e, k)).ok_or("shell: a concave edge without an end")?;
            es.push(if *f == fa {
                en.clone()
            } else {
                End { a: en.b, b: en.a, chain: en.chain.iter().rev().map(|&(c, fw)| (c, !fw)).collect() }
            });
        }
        let b = es.pop().unwrap();
        let ends = [es.pop().unwrap(), b];
        let pipe = pipe(cx, &pl, e, fa, fb, ends)?;
        pl.pipes.push(pipe);
    }
    Ok(pl)
}

/// The ends of the pipes at one vertex, for the patterns with a closed form.
fn at_vertex(cx: &Ctx, pl: &mut Plan, ends: &mut Vec<(EdgeEnd, usize, End)>, v: usize, p: P3, mut r: Round, is_pipe: &dyn Fn(EdgeEnd) -> bool) -> R<()> {
    let g = cx.g;
    let m = r.sep.len();
    let np = r.sep.iter().filter(|e| is_pipe(**e)).count();
    let legacy = std::env::var_os("BZK_NO_SHELL_JOINS").is_some();
    if legacy && np > 1 && !(np == 3 && m == 3) {
        return Err("shell: concave edges meet at a vertex (corner ball not built yet)".into());
    }
    if np == m && m >= 2 {
        return all_round(cx, pl, ends, v, p, &r);
    }
    if r.cls.iter().any(|c| c.len() != 1) {
        return Err("shell: a tangent edge at the end of a concave one".into());
    }
    // Turn the cycle so the pattern starts at its first pipe.
    let turn = |r: &mut Round, k: usize| {
        r.cls.rotate_left(k);
        r.sep.rotate_left(k);
    };
    let straight = |e: EdgeEnd| -> R<()> {
        let ed = &g.edges[e.0];
        let Some(Curve::Line { .. }) = &ed.curve else { return Err("shell: a curved concave edge ends at a convex one".into()) };
        if dist(ed.curve.as_ref().unwrap().at(if e.1 == 0 { ed.t0 } else { ed.t1 }), p) > cx.tol {
            return Err("shell: a concave edge misses its vertex".into());
        }
        Ok(())
    };
    for e in r.sep.iter().filter(|e| is_pipe(**e)) {
        straight(*e)?;
    }
    let plane = |f: usize| -> R<Ax> {
        match &cx.surfs[f] {
            Surface::Plane(a) => Ok(*a),
            _ => Err("shell: a concave edge ends at a curved face".into()),
        }
    };
    match (np, m) {
        (1, 3) => {
            let k = r.sep.iter().position(|e| is_pipe(*e)).unwrap();
            turn(&mut r, k);
            // Class 0, pipe, class 1, edge, class 2 (the end face), edge.
            let (fa, fb, fg) = (r.cls[0][0], r.cls[1][0], r.cls[2][0]);
            let (e, xb, xa) = (r.sep[0], r.sep[1], r.sep[2]);
            let pa = hit(&cx.touch(e, p, fa), 0.0, &cx.surfs[fg], cx.scale)?;
            let pb = hit(&cx.touch(e, p, fb), 0.0, &cx.surfs[fg], cx.scale)?;
            let (a, b) = (pl.point(v, pa), pl.point(v, pb));
            let (curve, t0, t1) = cx.section(e, p, &plane(fg)?, pa, pb)?;
            pl.cuts.push(Cut { curve, t0, t1, v0: a, v1: b, insert: Some((fg, xa.0, xb.0, v)) });
            pl.endv[xa.0][xa.1] = a;
            pl.endv[xb.0][xb.1] = b;
            ends.push((e, fa, End { a, b, chain: vec![(pl.cuts.len() - 1, true)] }));
        }
        (2, 3) => {
            let k = r.sep.iter().position(|e| !is_pipe(*e)).unwrap();
            turn(&mut r, (k + 1) % 3);
            // Class 0, pipe, class 1 (between the pipes), pipe, class 2, convex edge.
            let (f1, f2, f3) = (r.cls[0][0], r.cls[1][0], r.cls[2][0]);
            let (e1, e2, x) = (r.sep[0], r.sep[1], r.sep[2]);
            let (l1, l3) = (cx.touch(e1, p, f1), cx.touch(e2, p, f3));
            let pm = madd(p, n_out(&g.faces[f2], p, None), -cx.t);
            let q1 = hit(&l1, 0.0, &cx.surfs[f3], cx.scale)?;
            let q3 = hit(&l3, 0.0, &cx.surfs[f1], cx.scale)?;
            let m0 = pl.point(v, pm);
            let mitre = |pl: &mut Plan, q: P3, qi: usize| -> R<usize> {
                // The plane through the vertex and both ends holds the common section.
                let n = cross(sub(q, p), sub(pm, p));
                if len(n) < 1e-6 * cx.t * cx.t {
                    return Err("shell: two pipes without a mitre plane".into());
                }
                let (curve, t0, t1) = cx.section(e1, p, &Ax::new(p, n, None), q, pm)?;
                let d2 = cx.away(e2);
                for k in 1..8 {
                    let w = sub(curve.at(t0 + (t1 - t0) * k as f64 / 8.0), p);
                    if (len(sub(w, mul(d2, dot(w, d2)))) - cx.t).abs() > 0.1 * cx.tol {
                        return Err("shell: two pipes do not meet in a plane".into());
                    }
                }
                pl.cuts.push(Cut { curve, t0, t1, v0: qi, v1: m0, insert: None });
                Ok(pl.cuts.len() - 1)
            };
            if dist(q1, q3) <= 0.1 * cx.tol {
                let q = pl.point(v, q1);
                let c = mitre(pl, q1, q)?;
                pl.endv[x.0][x.1] = q;
                ends.push((e1, f1, End { a: q, b: m0, chain: vec![(c, true)] }));
                ends.push((e2, f2, End { a: m0, b: q, chain: vec![(c, false)] }));
            } else {
                // The convex edge comes in along x and meets the pipe reaching out farther.
                let dx = cx.away(x);
                let first1 = dot(sub(q1, q3), dx) > 0.0;
                // Side s: the wall whose pipe is met first; o: the other wall and its pipe.
                let (es, eo, fs, fo, qs, lo) = if first1 { (e1, e2, f1, f3, q1, &l3) } else { (e2, e1, f3, f1, q3, &l1) };
                // Where the other pipe's touching line comes to distance t of the edge es.
                let (Curve::Line { p: o, d }, z) = (lo, cx.away(es)) else { unreachable!() };
                let w = sub(*o, p);
                let (wp, dp) = (sub(w, mul(z, dot(w, z))), sub(*d, mul(z, dot(*d, z))));
                let (qa, qb, qc) = (dot(dp, dp), dot(wp, dp), dot(wp, wp) - cx.t * cx.t);
                let disc = qb * qb - qa * qc;
                if !(qa > 1e-12) || !(disc > 0.0) {
                    return Err("shell: two pipes do not meet at a convex edge".into());
                }
                let qo = lo.at((-qb + disc.sqrt()) / qa);
                if dist(qs, qo) < 10.0 * cx.tol {
                    return Err("shell: a pipe's end cut is too short".into());
                }
                let (a, b) = (pl.point(v, qs), pl.point(v, qo));
                let (curve, t0, t1) = cx.section(es, p, &plane(fo)?, qs, qo)?;
                pl.cuts.push(Cut { curve, t0, t1, v0: a, v1: b, insert: Some((fo, x.0, eo.0, v)) });
                let c0 = pl.cuts.len() - 1;
                let c1 = mitre(pl, qo, b)?;
                pl.endv[x.0][x.1] = a;
                ends.push((es, fs, End { a, b: m0, chain: vec![(c0, true), (c1, true)] }));
                ends.push((eo, fo, End { a: b, b: m0, chain: vec![(c1, true)] }));
            }
        }
        (2, 4) if is_pipe(r.sep[0]) == is_pipe(r.sep[2]) => {
            if is_pipe(r.sep[0]) {
                turn(&mut r, 1);
            }
            // Class 0, convex, class 1, pipe, class 2, convex, class 3, pipe. The pipes are cut
            // by classes 0 and 2, or seen the other way round by classes 3 and 1.
            let mut why = String::new();
            let mut done = false;
            for flip in [false, true] {
                let f = |i: usize| r.cls[if flip { (7 - i) % 4 } else { i }][0];
                let s = |i: usize| r.sep[if flip { (6 - i) % 4 } else { i }];
                match cross_ends(cx, p, [f(0), f(1), f(2), f(3)], [s(0), s(1), s(2), s(3)]) {
                    Ok((q1, qs, q2, c1, c2)) => {
                        let (i1, is, i2) = (pl.point(v, q1), pl.point(v, qs), pl.point(v, q2));
                        pl.cuts.push(Cut { curve: c1.0, t0: c1.1, t1: c1.2, v0: i1, v1: is, insert: Some((f(0), s(0).0, s(3).0, v)) });
                        pl.cuts.push(Cut { curve: c2.0, t0: c2.1, t1: c2.2, v0: is, v1: i2, insert: Some((f(2), s(1).0, s(2).0, v)) });
                        let n = pl.cuts.len();
                        pl.endv[s(0).0][s(0).1] = i1;
                        pl.endv[s(2).0][s(2).1] = i2;
                        ends.push((s(1), f(1), End { a: i1, b: is, chain: vec![(n - 2, true)] }));
                        ends.push((s(3), f(0), End { a: is, b: i2, chain: vec![(n - 1, true)] }));
                        done = true;
                        break;
                    }
                    Err(e) => why = e,
                }
            }
            if !done {
                return Err(why);
            }
        }
        _ => return Err("shell: concave and convex edges meet at a vertex in a way not built yet".into()),
    }
    Ok(())
}

/// All edges at the vertex concave (or tangent): the pipes end on arcs of the ball round it.
fn all_round(cx: &Ctx, pl: &mut Plan, ends: &mut Vec<(EdgeEnd, usize, End)>, v: usize, p: P3, r: &Round) -> R<()> {
    let g = cx.g;
    let m = r.sep.len();
    let mut q = Vec::with_capacity(m);
    for c in &r.cls {
        let at = |f: usize| madd(p, n_out(&g.faces[f], p, None), -cx.t);
        let q0 = at(c[0]);
        if c.iter().any(|&f| cx.is_open(f) || dist(at(f), q0) > cx.tol) {
            return Err("shell: tangent faces at a vertex part when moved".into());
        }
        q.push((pl.point(v, q0), q0));
    }
    // Tangent and seam edges move with their class.
    for (e, ed) in g.edges.iter().enumerate() {
        for (k, ev) in [ed.v0, ed.v1].into_iter().enumerate() {
            if ev == v && matches!(cx.kinds[e], Kind::Tangent | Kind::Seam) {
                let i = r.cls.iter().position(|c| c.contains(&cx.ef[e][0].0)).ok_or("shell: a tangent edge outside its faces")?;
                pl.endv[e][k] = q[i].0;
            }
        }
    }
    let mut cuts = Vec::new();
    for i in 0..m {
        let j = (i + 1) % m;
        let (f, e) = (*r.cls[i].last().unwrap(), r.sep[i]);
        if m == 2 && i == 1 {
            // The second pipe of a tangent chain goes on from the first one's arc.
            ends.push((e, f, End { a: q[i].0, b: q[j].0, chain: vec![(cuts[0], false)] }));
            break;
        }
        let ((ia, pa), (ib, pb)) = (q[i], q[j]);
        let x = unit(sub(pa, p));
        let w = sub(pb, p);
        let y = sub(w, mul(x, dot(w, x)));
        if len(y) < 1e-6 * cx.t {
            return Err("shell: a concave edge with opposite faces".into());
        }
        let y = unit(y);
        let curve = Curve::Circle { ax: Ax { o: p, z: cross(x, y), x, y }, r: cx.t };
        let t1 = curve.project(pb, Some(1.0));
        if !(t1 > 1e-9 && t1 < std::f64::consts::PI) || dist(curve.at(t1), pb) > cx.tol || (dist(pa, p) - cx.t).abs() > cx.tol {
            return Err("shell: a corner arc is off".into());
        }
        pl.cuts.push(Cut { curve, t0: 0.0, t1, v0: ia, v1: ib, insert: None });
        cuts.push(pl.cuts.len() - 1);
        ends.push((e, f, End { a: ia, b: ib, chain: vec![(pl.cuts.len() - 1, true)] }));
    }
    if m >= 3 {
        let mid = q.iter().fold([0.0; 3], |a, x| add(a, sub(x.1, p)));
        if len(mid) < 1e-6 * cx.t {
            return Err("shell: a corner ball without a middle".into());
        }
        pl.balls.push(Ball { c: p, m: unit(mid), cuts });
    }
    Ok(())
}

type Sect = (Curve, f64, f64);

/// The ends of two pipes at a vertex of four edges, concave and convex in turn: f0 -s0- f1 =s1=
/// f2 -s2- f3 =s3= f0 with pipes at s1 and s3; f0 cuts the first and f2 the second. Returns the
/// new ends of s0, of both pipes in common, and of s2, and the two cuts.
fn cross_ends(cx: &Ctx, p: P3, f: [usize; 4], s: [EdgeEnd; 4]) -> R<(P3, P3, P3, Sect, Sect)> {
    let (Surface::Plane(a0), Surface::Plane(a2)) = (&cx.surfs[f[0]], &cx.surfs[f[2]]) else {
        return Err("shell: a concave edge ends at a curved face".into());
    };
    let q1 = hit(&cx.touch(s[1], p, f[1]), 0.0, &cx.surfs[f[0]], cx.scale)?;
    let qs = hit(&cx.touch(s[1], p, f[2]), 0.0, &cx.surfs[f[0]], cx.scale)?;
    let qt = hit(&cx.touch(s[3], p, f[0]), 0.0, &cx.surfs[f[2]], cx.scale)?;
    let q2 = hit(&cx.touch(s[3], p, f[3]), 0.0, &cx.surfs[f[2]], cx.scale)?;
    if dist(qs, qt) > 0.1 * cx.tol {
        return Err("shell: two pipes cross at a vertex of four edges".into());
    }
    let c1 = cx.section(s[1], p, a0, q1, qs)?;
    let c2 = cx.section(s[3], p, a2, qs, q2)?;
    Ok((q1, qs, q2, c1, c2))
}

/// The pipe round edge e with its ends planned.
fn pipe(cx: &Ctx, pl: &Plan, e: usize, fa: usize, fb: usize, ends: [End; 2]) -> R<Pipe> {
    let g = cx.g;
    let (surf, ta, tb) = cx.pipe_surface(e, fa, fb)?;
    let ed = &g.edges[e];
    for (k, en) in ends.iter().enumerate() {
        for (c, i) in [(&ta, en.a), (&tb, en.b)] {
            let q = pl.pts[i].unwrap();
            let s = c.project(q, Some(if k == 0 { ed.t0 } else { ed.t1 }));
            if dist(c.at(s), q) > cx.tol {
                return Err("shell: a pipe's end is off its tangent line".into());
            }
        }
    }
    Ok(Pipe { e, fa, fb, surf, ta, tb, ends })
}
