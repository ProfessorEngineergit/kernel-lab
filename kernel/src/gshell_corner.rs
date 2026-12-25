//! Ends of the pipes at a vertex where concave and convex edges meet, for curved walls and pipes
//! round arcs too, with any number of edges.
//!
//! Near the vertex the inner side is the set of points at distance t or more from the walls and
//! concave edges there. So a pipe goes on, from the edge towards the vertex, until its point at
//! the angle phi round it comes to distance t from something else: a moved wall, or another
//! pipe. Where the pipe ends at phi is the farthest of these from the vertex. The end is a chain
//! of cuts, one per wall or pipe that is met first over a range of phi; between two of them lies
//! a new vertex, on the pipe and both others. The convex edges now end at those vertices, and a
//! wall's boundary goes round its corner along the cuts it makes.

use crate::gbool::{XS, build_edge};
use crate::geom::*;
use crate::gshell::{Con, Kind, grad, n_out, sdist, solve_point};
use crate::gshell_joins::{Ball, Ctx, Cut, EdgeEnd, End, Path, Plan, hit};
use std::f64::consts::PI;

type R<T> = Result<T, String>;

/// A corner of a face at the vertex: its edges there, arriving and leaving.
struct Corner {
    f: usize,
    i: EdgeEnd,
    o: EdgeEnd,
    /// The sign of the surface's distance outside the solid.
    sg: f64,
    /// Turns by more than half a circle.
    reflex: bool,
    /// Where the vertex lies on the moved surface, for one of free form.
    at: Option<P2>,
}

/// The pipe round a concave edge, seen from the vertex: the point at way s along the edge and
/// angle phi from the first wall's side to the second's.
struct Tube {
    e: EdgeEnd,
    /// Corners of the walls on both sides.
    c: [usize; 2],
    surf: Surface,
    /// Touching curves on these walls.
    touch: [Curve; 2],
    curve: Curve,
    /// Parameter of the edge at the vertex, and its change per unit of way.
    t0: f64,
    dt: f64,
    /// Directions at phi = 0 and a right angle on, for a circle (radial, axial).
    a: P3,
    b: P3,
    span: f64,
    len: f64,
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Prim {
    Corner(usize),
    Tube(usize),
    /// The ball round the vertex.
    Ball,
}

/// A new vertex and what it lies on.
struct Point {
    p: P3,
    id: usize,
    on: Vec<Prim>,
}

/// A cut across tube `tube` made by `by`, between two points.
struct Piece {
    tube: usize,
    by: Prim,
    from: usize,
    to: usize,
    cut: usize,
    fw: bool,
}

impl Tube {
    fn base(&self, s: f64) -> (P3, P3) {
        self.curve.d1(self.t0 + self.dt * s)
    }

    /// The directions a and b at a point of the edge.
    fn frame(&self, q: P3) -> (P3, P3) {
        match &self.curve {
            Curve::Circle { ax, .. } => {
                let w = sub(q, ax.o);
                let rad = unit(sub(w, mul(ax.z, dot(w, ax.z))));
                let on = |x: P3| add(mul(rad, x[0]), mul(ax.z, x[1]));
                (on(self.a), on(self.b))
            }
            _ => (self.a, self.b),
        }
    }

    fn at(&self, s: f64, phi: f64, t: f64) -> P3 {
        let q = self.base(s).0;
        let (a, b) = self.frame(q);
        madd(madd(q, a, t * phi.cos()), b, t * phi.sin())
    }

    /// The way along the edge and the angle of a point.
    fn locate(&self, p: P3) -> (f64, f64) {
        let u = self.curve.project(p, Some(self.t0));
        let q = self.curve.at(u);
        let (a, b) = self.frame(q);
        let w = sub(p, q);
        ((u - self.t0) / self.dt, dot(w, b).atan2(dot(w, a)))
    }
}

struct Site<'a> {
    cx: &'a Ctx<'a>,
    corners: Vec<Corner>,
    tubes: Vec<Tube>,
    p: P3,
}

impl Site<'_> {
    /// How much farther than allowed the point lies from what the primitive stands for.
    fn clear(&self, k: Prim, q: P3) -> f64 {
        match k {
            Prim::Corner(c) => {
                let c = &self.corners[c];
                let s = &self.cx.surfs[c.f];
                -c.sg * if c.at.is_some() { crate::gshell_free::distance(s, q, c.at).0 } else { sdist(s, q).unwrap_or(f64::NAN) }
            }
            Prim::Tube(i) => sdist(&self.tubes[i].surf, q).unwrap_or(f64::NAN),
            Prim::Ball => dist(q, self.p) - self.cx.t,
        }
    }

    fn surf(&self, k: Prim) -> &Surface {
        match k {
            Prim::Corner(c) => &self.cx.surfs[self.corners[c].f],
            Prim::Tube(i) => &self.tubes[i].surf,
            Prim::Ball => unreachable!("the ball meets a pipe in its first circle"),
        }
    }

    /// Whether the point's foot lies on the primitive itself: on the wall's side of its edges, or
    /// on the edge and between the walls for a pipe. (Next to an opened face, which does not
    /// move, a moved wall's foot may lie past their edge.)
    fn holds(&self, k: Prim, q: P3) -> bool {
        let eps = 1e-9 * self.cx.scale;
        match k {
            Prim::Corner(c) => {
                let c = &self.corners[c];
                let side = |(e, sg): (EdgeEnd, f64)| {
                    if self.cx.kinds[e.0] == Kind::Convex && self.cx.ef[e.0].iter().any(|u| self.cx.open.contains(&u.0)) {
                        return true;
                    }
                    let (cv, tv, dir) = self.cx.plain_end(e);
                    let (foot, tan) = cv.d1(cv.project(q, Some(tv)));
                    let tan = mul(unit(tan), sg * dir);
                    let n = n_out(&self.cx.g.faces[c.f], foot, None);
                    dot(cross(n, tan), sub(q, foot)) >= -eps
                };
                // A corner of more than a half turn is all that lies on either edge's side.
                if c.reflex { side((c.i, -1.0)) || side((c.o, 1.0)) } else { side((c.i, -1.0)) && side((c.o, 1.0)) }
            }
            Prim::Tube(i) => {
                let (s, phi) = self.tubes[i].locate(q);
                let e = eps / self.cx.t;
                s >= -eps && phi >= -e && phi <= self.tubes[i].span + e
            }
            // Nothing else is nearer: the point lies behind every edge.
            Prim::Ball => {
                let w = sub(q, self.p);
                self.corners.iter().all(|c| dot(self.cx.away(c.o), w) <= eps)
            }
        }
    }

    /// Where the tube's line at angle phi, followed from the vertex, gets clear of the primitive.
    /// (Its point beside the vertex lies at t from the vertex, so no farther than that from
    /// anything that passes through it.)
    fn reach(&self, i: usize, phi: f64, k: Prim) -> R<Option<f64>> {
        let (tb, t) = (&self.tubes[i], self.cx.t);
        let far = tb.len.min(30.0 * t);
        let far = if let Curve::Circle { r, .. } = &tb.curve { far.min(0.9 * PI * r) } else { far };
        let f = |s: f64| self.clear(k, tb.at(s, phi, t));
        const N: usize = 32;
        // An opened face stays where it is and may lean over the vertex.
        let open = matches!(k, Prim::Corner(c) if self.cx.open.contains(&self.corners[c].f));
        let (f0, eps) = (f(0.0), 1e-12 * self.cx.scale);
        let (mut x, mut y);
        if f0 >= -eps {
            if !open || f0 <= eps {
                return Ok(self.holds(k, tb.at(0.0, phi, t)).then_some(0.0));
            }
            let Some(j) = (1..=N).find(|&j| f(-4.0 * t * j as f64 / N as f64) < 0.0) else { return Ok(None) };
            (x, y) = (-4.0 * t * j as f64 / N as f64, -4.0 * t * (j - 1) as f64 / N as f64);
        } else {
            let at = |j: usize| far * (j as f64 / N as f64).powi(2);
            let Some(j) = (1..=N).find(|&j| f(at(j)) >= 0.0) else {
                return if self.holds(k, tb.at(far, phi, t)) { Err("shell: a pipe is too short for its ends".into()) } else { Ok(None) };
            };
            (x, y) = (at(j - 1), at(j));
        }
        for _ in 0..80 {
            let m = 0.5 * (x + y);
            if m <= x || m >= y {
                break;
            }
            if f(m) < 0.0 { x = m } else { y = m }
        }
        Ok(self.holds(k, tb.at(y, phi, t)).then_some(y))
    }

    /// What ends the tube's line at angle phi, and where.
    fn first(&self, i: usize, phi: f64) -> R<(Prim, f64)> {
        let own = self.tubes[i].c;
        let mut best: Option<(Prim, f64)> = None;
        let corners = (0..self.corners.len()).filter(|c| !own.contains(c)).map(Prim::Corner);
        for k in corners.chain((0..self.tubes.len()).filter(|&j| j != i).map(Prim::Tube)) {
            if let Some(s) = self.reach(i, phi, k)? {
                if best.is_none_or(|b| s > b.1) {
                    best = Some((k, s));
                }
            }
        }
        // Past the vertex the vertex itself is nearest.
        match best {
            Some(b) => Ok(b),
            None if self.holds(Prim::Ball, self.tubes[i].at(0.0, phi, self.cx.t)) => Ok((Prim::Ball, 0.0)),
            None => Err("shell: a pipe runs past its vertex".into()),
        }
    }

    /// The curve two primitives touch along when they join smoothly: a moved tangent edge between
    /// two walls, or where a pipe touches its wall.
    fn smooth_line(&self, x: Prim, y: Prim) -> R<Option<Curve>> {
        match (x, y) {
            (Prim::Corner(a), Prim::Corner(b)) => {
                let (a, b) = (&self.corners[a], &self.corners[b]);
                let e = if a.o == b.i { a.o } else if a.i == b.o { a.i } else { return Ok(None) };
                match self.cx.kinds[e.0] {
                    Kind::Tangent | Kind::Seam => self.cx.shifted(e.0, a.f).map(Some),
                    _ => Ok(None),
                }
            }
            (Prim::Corner(c), Prim::Tube(j)) | (Prim::Tube(j), Prim::Corner(c)) => {
                let tb = &self.tubes[j];
                Ok(tb.c.iter().position(|&x| x == c).map(|k| tb.touch[k].clone()))
            }
            _ => Ok(None),
        }
    }

    /// The point of tube i where the cut by x goes over into the one by y, near q.
    fn between(&self, i: usize, x: Prim, y: Prim, q: P3) -> R<P3> {
        let (scale, tube) = (self.cx.scale, &self.tubes[i].surf);
        if let (Prim::Ball, o) | (o, Prim::Ball) = (x, y) {
            // On the first circles of two pipes.
            let Prim::Tube(j) = o else { return Err("shell: a corner ball next to a wall".into()) };
            let n = cross(self.cx.away(self.tubes[i].e), self.cx.away(self.tubes[j].e));
            if len(n) < 1e-6 {
                return Err("shell: a corner ball between pipes in one line".into());
            }
            let n = mul(unit(n), self.cx.t);
            return Ok(if dot(n, sub(q, self.p)) > 0.0 { add(self.p, n) } else { sub(self.p, n) });
        }
        if let Some(c) = self.smooth_line(x, y)? {
            return hit(&c, c.project(q, Some(0.0)), tube, scale);
        }
        let cons = [Con::Surf(tube), Con::Surf(self.surf(x)), Con::Surf(self.surf(y))];
        match solve_point(&cons, q, scale) {
            Some((r, cond)) if cond > 1e-10 => Ok(r),
            _ => Err("shell: the ends of two cuts of a pipe do not solve".into()),
        }
    }

    /// The cut of tube i by k between two of its points.
    fn cut(&self, i: usize, k: Prim, p: P3, q: P3) -> R<(Curve, f64, f64)> {
        let (cx, tb) = (self.cx, &self.tubes[i]);
        if k == Prim::Ball {
            let x = unit(sub(p, self.p));
            let w = sub(q, self.p);
            let y = unit(sub(w, mul(x, dot(w, x))));
            let c = Curve::Circle { ax: Ax { o: self.p, z: cross(x, y), x, y }, r: cx.t };
            let t1 = c.project(q, Some(1.0));
            if !(t1 > 1e-9 && t1 < PI) || dist(c.at(t1), q) > cx.tol {
                return Err("shell: a corner arc is off".into());
            }
            return Ok((c, 0.0, t1));
        }
        if let (Surface::Cyl(..), Curve::Line { .. }) = (&tb.surf, &tb.curve) {
            let flat = match k {
                Prim::Corner(_) => match self.surf(k) {
                    Surface::Plane(a) => Some(*a),
                    _ => None,
                },
                // Two pipes on crossing axes meet in a plane through the vertex.
                Prim::Tube(j) if matches!(self.tubes[j].surf, Surface::Cyl(..)) => {
                    let n = cross(sub(p, self.p), sub(q, self.p));
                    (len(n) > 1e-6 * cx.t * cx.t).then(|| Ax::new(self.p, n, None))
                }
                _ => None,
            };
            if let Some(a) = flat {
                if let Ok(c) = cx.section(tb.e, self.p, &a, p, q) {
                    let on = |x: f64| sdist(self.surf(k), c.0.at(c.1 + (c.2 - c.1) * x)).is_some_and(|d| d.abs() < 0.1 * cx.tol);
                    if [0.2, 0.4, 0.6, 0.8].into_iter().all(on) {
                        return Ok(c);
                    }
                }
            }
        }
        // Samples at equal steps of the angle, each on both surfaces.
        let ((s0, f0), (s1, f1)) = (tb.locate(p), tb.locate(q));
        const N: usize = 16;
        let mut pts = vec![p];
        let mut last = s0;
        for j in 1..N {
            let x = j as f64 / N as f64;
            let phi = f0 + (f1 - f0) * x;
            let f = |s: f64| self.clear(k, tb.at(s, phi, cx.t));
            let mut s = if j == 1 { s0 + (s1 - s0) * x } else { last };
            let h = 1e-6 * cx.t;
            for _ in 0..40 {
                let ds = f(s) * 2.0 * h / (f(s + h) - f(s - h));
                s -= ds.clamp(-cx.t, cx.t);
                if !(ds.abs() > 1e-15 * cx.scale) {
                    break;
                }
            }
            if !(f(s).abs() < 1e-9 * cx.scale) {
                return Err("shell: a cut across a pipe does not solve".into());
            }
            last = s;
            pts.push(tb.at(s, phi, cx.t));
        }
        pts.push(q);
        let sk = self.surf(k);
        let (mut ha, mut hb) = (None, None);
        let mut xs = Vec::with_capacity(N + 1);
        for j in 0..=N {
            let (ua, ub) = (tb.surf.invert(pts[j], ha), sk.invert(pts[j], hb));
            (ha, hb) = (Some(ua), Some(ub));
            // Along the samples; at the ends by the parabola through the first three.
            let along = match j {
                0 => sub(mul(sub(pts[1], pts[0]), 4.0), sub(pts[2], pts[0])),
                N => sub(mul(sub(pts[N], pts[N - 1]), 4.0), sub(pts[N], pts[N - 2])),
                _ => sub(pts[j + 1], pts[j - 1]),
            };
            let along = unit(along);
            let w = cross(unit(tb.surf.normal(ua[0], ua[1])), unit(sk.normal(ub[0], ub[1])));
            let d = if len(w) > 1e-3 {
                let w = unit(w);
                if dot(w, along) < 0.0 { mul(w, -1.0) } else { w }
            } else {
                along
            };
            if dot(d, along) < 0.5 {
                return Err("shell: a cut across a pipe turns".into());
            }
            xs.push(XS { p: pts[j], ua, ub, d });
        }
        let tol = cx.tol.min(1e-7_f64.max(1e-10 * cx.scale));
        let x = build_edge(&tb.surf, sk, xs, tol, cx.scale).map_err(|e| format!("shell: {e}"))?;
        if x.dev > 10.0 * cx.tol {
            return Err("shell: a cut across a pipe is off its surfaces".into());
        }
        Ok((x.curve, 0.0, x.t1))
    }
}

/// Plans every pipe end, every cut and the new ends of the other edges at the vertex v. `cs` are
/// the corners there: (face, edge end arriving, edge end leaving).
pub(crate) fn mixed(cx: &Ctx, pl: &mut Plan, ends: &mut Vec<(EdgeEnd, usize, End)>, v: usize, cs: &[(usize, EdgeEnd, EdgeEnd)], is_pipe: &dyn Fn(EdgeEnd) -> bool) -> R<()> {
    let g = cx.g;
    let p = g.verts[v].p;
    let h = 1e-7 * cx.scale;
    let corners: Vec<Corner> = cs
        .iter()
        .map(|&(f, i, o)| {
            let n = n_out(&g.faces[f], p, None);
            let (mut x, mut y) = (cx.away(o), cx.away(i));
            if dot(x, y) > 1.0 - 1e-9 {
                // A cusp: a little way along, the edges tell its inside.
                let along = |e: EdgeEnd| {
                    let ((c, t, _), (_, t0, t1)) = (cx.plain_end(e), cx.plain(e.0));
                    sub(c.at(t + 0.02 * if e.1 == 0 { t1 - t0 } else { t0 - t1 }), p)
                };
                (x, y) = (along(o), along(i));
            }
            let sg = if dot(grad(&g.faces[f].surf, p, h), n) >= 0.0 { 1.0 } else { -1.0 };
            let s = &cx.surfs[f];
            let at = crate::gshell_free::free(s).then(|| s.invert(p, None));
            Corner { f, i, o, sg, reflex: dot(cross(x, y), n) < 0.0, at }
        })
        .collect();
    let mut tubes = Vec::new();
    for (k, c) in corners.iter().enumerate() {
        if !is_pipe(c.o) {
            continue;
        }
        let k1 = corners.iter().position(|x| x.i == c.o).ok_or("shell: faces round a vertex do not close")?;
        tubes.push(tube(cx, p, c.o, [k, k1], [c.f, corners[k1].f])?);
    }
    let st = Site { cx, corners, tubes, p };
    let mut pts: Vec<Point> = Vec::new();
    let mut add_point = |pl: &mut Plan, q: P3, on: &[Prim]| -> usize {
        let k = pts.iter().position(|x| dist(x.p, q) <= cx.tol).unwrap_or_else(|| {
            pts.push(Point { p: q, id: pl.point(v, q), on: Vec::new() });
            pts.len() - 1
        });
        for &o in on {
            if !pts[k].on.contains(&o) {
                pts[k].on.push(o);
            }
        }
        pts[k].id
    };
    let mut pieces: Vec<Piece> = Vec::new();
    let mut balls = 0;
    for (i, tb) in st.tubes.iter().enumerate() {
        // What ends the pipe, at angles between the walls: runs of one primitive, and a point near
        // the middle of each and near where each begins.
        const N: usize = 24;
        let step = tb.span / N as f64;
        let mut runs: Vec<Prim> = Vec::new();
        let mut near: Vec<P3> = Vec::new();
        let mut last = [0.0; 3];
        for j in 0..N {
            let (k, s) = st.first(i, step * (j as f64 + 0.5))?;
            let q = tb.at(s, step * (j as f64 + 0.5), cx.t);
            if runs.last() != Some(&k) {
                near.push(if j == 0 { q } else { mul(add(last, q), 0.5) });
                runs.push(k);
            }
            last = q;
        }
        near.push(last);
        // The two ends, on the touching curves.
        let side = |k: Prim, m: usize, near: P3| -> R<P3> {
            let q = tb.at(0.0, tb.span * m as f64, cx.t);
            let away = cx.away(tb.e);
            if k == Prim::Ball || st.clear(k, q).abs() < 1e-9 * cx.scale && dot(grad(st.surf(k), q, h), away).abs() < 1e-6 {
                // A wall that goes on smoothly from this one.
                return Ok(q);
            }
            let c = &tb.touch[m];
            hit(c, c.project(near, Some(tb.t0)), st.surf(k), cx.scale)
        };
        let prims: Vec<Prim> = (0..st.corners.len()).map(Prim::Corner).chain((0..st.tubes.len()).map(Prim::Tube)).collect();
        let at = 'found: loop {
            let mut at: Vec<(P3, Vec<Prim>)> = Vec::with_capacity(runs.len() + 1);
            for m in 0..=runs.len() {
                let q = if m == 0 {
                    side(runs[0], 0, near[0])?
                } else if m == runs.len() {
                    side(runs[m - 1], 1, near[m])?
                } else {
                    st.between(i, runs[m - 1], runs[m], near[m])?
                };
                let mut on = vec![Prim::Tube(i)];
                if m == 0 || m == runs.len() {
                    on.push(Prim::Corner(tb.c[(m > 0) as usize]));
                }
                on.extend_from_slice(&runs[m.saturating_sub(1)..(m + 1).min(runs.len())]);
                // Whatever else is met there: more walls through the point, or, nearer to the
                // vertex than the point, a cut too short for the samples to show.
                let mut worst = (-cx.tol, None);
                for &k in &prims {
                    if !on.contains(&k) && st.holds(k, q) {
                        let c = st.clear(k, q);
                        if c < worst.0 {
                            worst = (c, Some(k));
                        } else if c <= cx.tol {
                            on.push(k);
                        }
                    }
                }
                if let Some(k) = worst.1 {
                    if runs.len() > 8 || runs.contains(&k) {
                        return Err("shell: the end of a pipe meets something else first".into());
                    }
                    runs.insert(m, k);
                    near[m] = q;
                    near.insert(m, q);
                    continue 'found;
                }
                at.push((q, on));
            }
            break at;
        };
        for w in at.windows(2) {
            if dist(w[0].0, w[1].0) < 10.0 * cx.tol {
                return Err("shell: a pipe's end cut is too short".into());
            }
        }
        let ids: Vec<usize> = at.iter().map(|(q, on)| add_point(pl, *q, on)).collect();
        let mut chain = Vec::new();
        for (k, r) in runs.iter().enumerate() {
            let (from, to) = (ids[k], ids[k + 1]);
            // The other pipe's cut, if it has been made.
            let old = match *r {
                Prim::Tube(j) => pieces.iter().find(|x| x.tube == j && x.by == Prim::Tube(i) && [x.from, x.to] == [to, from]),
                _ => None,
            };
            let (cut, fw) = match old {
                Some(x) => (x.cut, !x.fw),
                None => {
                    if matches!(r, Prim::Tube(j) if *j < i) {
                        return Err("shell: two pipes do not end on each other".into());
                    }
                    let (curve, t0, t1) = st.cut(i, *r, at[k].0, at[k + 1].0)?;
                    pl.cuts.push(Cut { curve, t0, t1, v0: from, v1: to, insert: None });
                    (pl.cuts.len() - 1, true)
                }
            };
            chain.push((cut, fw));
            pieces.push(Piece { tube: i, by: *r, from, to, cut, fw });
        }
        if runs.contains(&Prim::Ball) {
            balls += 1;
        }
        ends.push((tb.e, st.corners[tb.c[0]].f, End { a: ids[0], b: *ids.last().unwrap(), chain }));
    }
    if balls > 0 {
        let arcs: Vec<&Piece> = pieces.iter().filter(|x| x.by == Prim::Ball).collect();
        let mid = arcs.iter().fold([0.0; 3], |a, x| {
            let c = &pl.cuts[x.cut];
            add(a, sub(c.curve.at(0.5 * (c.t0 + c.t1)), p))
        });
        if arcs.len() < 2 || len(mid) < 1e-6 * cx.t {
            return Err("shell: a corner ball without a middle".into());
        }
        pl.balls.push(Ball { c: p, m: unit(mid), cuts: arcs.iter().map(|x| x.cut).collect() });
    }
    // A cut by another pipe is that pipe's own cut too.
    let paired = |x: &Piece| match x.by {
        Prim::Tube(j) => pieces.iter().any(|y| y.tube == j && y.cut == x.cut),
        _ => true,
    };
    if !pieces.iter().all(paired) {
        return Err("shell: two pipes do not end on each other".into());
    }
    // The other edges end where both their walls meet a pipe.
    for (k, c) in st.corners.iter().enumerate().filter(|(_, c)| !is_pipe(c.o)) {
        let k1 = st.corners.iter().position(|x| x.i == c.o).ok_or("shell: faces round a vertex do not close")?;
        let mut on = pts.iter().filter(|x| x.on.contains(&Prim::Corner(k)) && x.on.contains(&Prim::Corner(k1)));
        match (on.next(), on.next()) {
            (Some(x), None) => pl.endv[c.o.0][c.o.1] = x.id,
            _ => return Err("shell: an edge at the end of a pipe does not meet it".into()),
        }
    }
    // Each wall's boundary goes round its corner along the cuts it makes.
    for (k, c) in st.corners.iter().enumerate() {
        let end = |e: EdgeEnd| -> usize {
            match st.tubes.iter().position(|t| t.e == e) {
                Some(i) => {
                    let en = &ends.iter().find(|x| x.0 == e).unwrap().2;
                    if st.tubes[i].c[0] == k { en.a } else { en.b }
                }
                None => pl.endv[e.0][e.1],
            }
        };
        let (mut at, goal) = (end(c.i), end(c.o));
        let mut left: Vec<&Piece> = pieces.iter().filter(|x| x.by == Prim::Corner(k)).collect();
        let mut path = Vec::new();
        while !left.is_empty() {
            let j = left.iter().position(|x| x.from == at || x.to == at).ok_or("shell: the cuts in a wall do not join")?;
            let x = left.swap_remove(j);
            let fw = x.from == at;
            at = if fw { x.to } else { x.from };
            path.push((x.cut, fw == x.fw));
        }
        if at != goal {
            return Err("shell: the cuts in a wall do not reach its edge".into());
        }
        if !path.is_empty() {
            pl.paths.push(Path { f: c.f, i: c.i, o: c.o, cuts: path });
        }
    }
    Ok(())
}

fn tube(cx: &Ctx, p: P3, e: EdgeEnd, c: [usize; 2], f: [usize; 2]) -> R<Tube> {
    let (curve, t0, _) = cx.plain_end(e);
    if dist(curve.at(t0), p) > cx.tol {
        return Err("shell: a concave edge misses its vertex".into());
    }
    let dir = cx.plain_end(e).2;
    let [na, nb] = f.map(|f| mul(n_out(&cx.g.faces[f], curve.at(t0), None), -1.0));
    let w = sub(nb, mul(na, dot(nb, na)));
    if len(w) < 1e-6 {
        return Err("shell: a concave edge with opposite faces".into());
    }
    let span = len(w).atan2(dot(nb, na));
    let w = unit(w);
    let (a, b, dt) = match &curve {
        Curve::Circle { ax, r } => {
            let rad = unit(sub(p, ax.o));
            let on = |x: P3| [dot(x, rad), dot(x, ax.z), 0.0];
            (on(na), on(w), dir / r)
        }
        _ => (na, w, dir),
    };
    let fs = [cx.ef[e.0][0].0, cx.ef[e.0][1].0];
    let (surf, ta, tb) = cx.pipe_surface(e.0, fs[0], fs[1])?;
    let touch = if fs[0] == f[0] { [ta, tb] } else { [tb, ta] };
    let (_, u0, u1) = cx.plain(e.0);
    let len = (u1 - u0).abs() * if let Curve::Circle { r, .. } = &curve { *r } else { 1.0 };
    Ok(Tube { e, c, surf, touch, curve, t0, dt, a, b, span, len })
}
