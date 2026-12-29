//! Edges that lie off their own faces. Some exporters write edge curves and vertices to a coarse
//! tolerance: the curve runs a few micrometres beside the surfaces it bounds, or ends beside its
//! vertices. Trimming both faces at such a curve leaves a gap between them and a volume that
//! depends on how it is measured. The faces carry the design, the curve is only their common
//! boundary: where a file cannot be read as it is, its poor edges are recomputed from the faces.
//! A vertex moves to the point nearest to all its faces, an edge to the common curve of its two
//! faces, each by no more than the error found in the file. Where faces touch each other
//! tangentially the common curve is not determined across the edge; there the file's stays.

use super::{known::Key, *};

pub(super) fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_HEAL").is_none())
}

fn tenth_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_HEAL_TENTH").is_none())
}

fn coarsest_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_HEAL_COARSEST").is_none())
}

fn debug() -> bool {
    std::env::var_os("BZK_DEBUG_HEAL").is_some()
}

/// Distances up to this are exact enough to leave an edge alone.
const CLEAN: f64 = 5e-7;

/// A recomputed edge lies this close to its faces, a recomputed vertex usually.
const CLOSE: f64 = 1e-5;

/// Faces that pass each other at a vertex by more than this are not one corner.
const LOOSE: f64 = 2e-4;

/// Steps towards the point nearest to several faces: at a corner; and along the common curve of two. Where
/// those hardly cross, as a round and the wall it runs out into, a point moves on and on along them, in
/// each step by nearly as much as in the last: a few steps give more curves that lie on both, and sooner.
pub(crate) const CORNER: usize = 40;
const ALONG: usize = 6;

/// Solves the symmetric positive definite 3x3 system m x = b.
fn solve(m: &[P3; 3], b: P3) -> P3 {
    let c = [cross(m[1], m[2]), cross(m[2], m[0]), cross(m[0], m[1])];
    let det = dot(m[0], c[0]);
    if !(det.abs() > 0.0) {
        return [0.0; 3];
    }
    [0, 1, 2].map(|i| (b[0] * c[0][i] + b[1] * c[1][i] + b[2] * c[2][i]) / det)
}

/// The point nearest to all the surfaces (least squares), from p. With `slide`, a direction and a
/// point: only in the plane through the point across the direction. Directions the surfaces hardly
/// determine are left almost as they are, the more so the fewer steps it takes.
pub(crate) fn settle(faces: &mut [(&Surface, P2)], p: P3, slide: Option<(P3, P3)>, steps: usize) -> P3 {
    let mut p = p;
    let hold = 1e-3;
    let mut last = f64::INFINITY;
    for _ in 0..steps {
        let mut m = [[hold, 0.0, 0.0], [0.0, hold, 0.0], [0.0, 0.0, hold]];
        let mut b = [0.0; 3];
        let mut pull = |n: P3, d: f64| {
            for i in 0..3 {
                for j in 0..3 {
                    m[i][j] += n[i] * n[j];
                }
                b[i] += n[i] * d;
            }
        };
        for (s, h) in faces.iter_mut() {
            let uv = s.invert(p, Some(*h));
            *h = uv;
            let (q, su, sv) = s.d1(uv[0], uv[1]);
            let r = sub(q, p);
            let n = cross(su, sv);
            let ln = len(n);
            let n = if ln > 1e-12 * len(su) * len(sv) && ln > 0.0 { mul(n, 1.0 / ln) } else { [0.0; 3] };
            pull(n, dot(r, n));
            // Beyond the end of a bounded surface the nearest point also pulls along it.
            let along = sub(r, mul(n, dot(r, n)));
            let la = len(along);
            if la > 1e-10 + 1e-3 * len(r) {
                pull(mul(along, 1.0 / la), la);
            }
        }
        if let Some((d, at)) = slide {
            pull(d, dot(sub(at, p), d));
        }
        let step = solve(&m, b);
        p = add(p, step);
        // Done, or as near as rounding lets it come: the steps no longer shrink.
        let l = len(step);
        if l < 1e-13 * (1.0 + len(p)) || l < 1e-11 * (1.0 + len(p)) && l > 0.5 * last {
            break;
        }
        last = l;
    }
    p
}

struct Poor {
    faces: [usize; 2],
    /// Largest distance from the edge's faces found on it, and with its vertices.
    off: f64,
    err: f64,
    len: f64,
}

/// How far a curve of this length may lie off its faces to be recomputed from them.
fn allowed(c: &Curve, len: f64) -> f64 {
    match c {
        Curve::Nurbs(_) => f64::INFINITY,
        Curve::Line { .. } => (1e-4 * len).min(1e-3),
        Curve::Circle { .. } | Curve::Ellipse { .. } => (1e-4 * len).clamp(1e-5, 1e-3),
    }
}

impl Imp<'_> {
    fn foot_curve(&mut self, e: usize, f: usize) -> Option<PCurve> {
        if let Surface::Plane(_) = self.b.faces[f].surf {
            return Some(PCurve::Line { o: [0.0; 2], d: [0.0; 2] });
        }
        let (pc, _) = self.base_pc(e, f);
        Some(pc.clone())
    }

    /// Continues the surfaces that end before the poor edges they carry.
    fn reach_out(&mut self, poor: &[Option<Poor>]) -> R<()> {
        let mut need: FxMap<usize, [[f64; 2]; 2]> = FxMap::default();
        for (e, p) in poor.iter().enumerate() {
            let Some(p) = p.as_ref().filter(|p| p.err > CLEAN) else { continue };
            let ed = self.b.edges[e].clone();
            let Some(c) = &ed.curve else { continue };
            let ends = [self.b.verts[ed.v0].p, self.b.verts[ed.v1].p];
            for f in p.faces {
                let surf = self.b.faces[f].surf.clone();
                let (du, dv) = surf.domain();
                let bounded = [du[0].is_finite() && surf.uperiod().is_none(), dv[0].is_finite() && surf.vperiod().is_none()];
                if !matches!(surf, Surface::Nurbs(_) | Surface::Revolution(..) | Surface::Extrusion(..)) || bounded == [false; 2] {
                    continue;
                }
                let Some(pc) = self.foot_curve(e, f) else { continue };
                for i in 0..=34 {
                    let t = ed.t0 + (ed.t1 - ed.t0) * (i.min(32)) as f64 / 32.0;
                    let q = match i { 33 => ends[0], 34 => ends[1], _ => c.at(t) };
                    let uv = surf.invert(q, Some(pc.at(if i == 33 { ed.t0 } else { t })));
                    let (s, su, sv) = surf.d1(uv[0], uv[1]);
                    for (d, (dom, along)) in [(du, su), (dv, sv)].into_iter().enumerate() {
                        let la = len(along);
                        if !bounded[d] || !(la > 0.0) {
                            continue;
                        }
                        let past = dot(sub(q, s), along) / la;
                        let end = if uv[d] <= dom[0] && past < 0.0 { 0 } else if uv[d] >= dom[1] && past > 0.0 { 1 } else { continue };
                        if past.abs() > 0.1 * CLEAN {
                            let by = (4.0 * p.err.max(past.abs()) / la).max(need.get(&f).map_or(0.0, |n| n[d][end]));
                            // Too short, or hardly any surface per parameter: left as it is.
                            if by > 0.25 * (dom[1] - dom[0]) {
                                continue;
                            }
                            need.entry(f).or_default()[d][end] = by;
                        }
                    }
                }
            }
        }
        for (f, by) in need {
            if debug() {
                eprintln!("heal: face {f} continued by {by:?}");
            }
            if let Some(s) = extend::surface(&self.b.faces[f].surf, by) {
                self.b.faces[f].surf = s;
            }
        }
        Ok(())
    }

    /// Recomputes the edges that lie off their faces or vertices, from the faces.
    pub(super) fn heal(&mut self) -> R<()> {
        let fail = |why: &str| -> R<()> {
            if debug() {
                eprintln!("heal: {why}");
            }
            Err("STEP: edges off their faces".into())
        };
        let ne = self.b.edges.len();
        let mut faces_of: Vec<Vec<usize>> = vec![Vec::new(); ne];
        for (f, fc) in self.b.faces.iter().enumerate() {
            for &(e, _) in fc.wires.iter().flatten() {
                if !faces_of[e].contains(&f) {
                    faces_of[e].push(f);
                }
            }
        }
        let mut poor: Vec<Option<Poor>> = Vec::with_capacity(ne);
        for e in 0..ne {
            let ed = self.b.edges[e].clone();
            let (Some(c), [fa, fb]) = (&ed.curve, faces_of[e].as_slice()) else {
                poor.push(None);
                continue;
            };
            let mut err = dist(c.at(ed.t0), self.b.verts[ed.v0].p).max(dist(c.at(ed.t1), self.b.verts[ed.v1].p));
            let n = match c {
                Curve::Nurbs(nb) => (2 * nb.pw.len()).clamp(32, 4000),
                _ => 32,
            };
            let mut worst = [0.0f64; 2];
            for (k, &f) in [*fa, *fb].iter().enumerate() {
                let Some(pc) = self.foot_curve(e, f) else { continue };
                let s = &self.b.faces[f].surf;
                worst[k] = self.known.get(Key::new(10).curve(c).surface(s).pcurve(&pc).nums(&[ed.t0, ed.t1]), || (0..=n).map(|i| {
                    let t = ed.t0 + (ed.t1 - ed.t0) * i as f64 / n as f64;
                    let p = c.at(t);
                    let uv = s.invert(p, Some(pc.at(t)));
                    dist(p, s.at(uv[0], uv[1]))
                }).fold(0.0, f64::max));
            }
            let off = worst[0].max(worst[1]);
            err = err.max(off);
            let length: f64 = (0..32).map(|i| dist(c.at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / 32.0), c.at(ed.t0 + (ed.t1 - ed.t0) * (i + 1) as f64 / 32.0))).sum();
            if debug() && err > CLEAN {
                eprintln!("heal: edge {e} faces {fa} {fb} ({:?} {:?}) off {worst:?} with ends {err:e} length {length} curve {:?}", std::mem::discriminant(&self.b.faces[*fa].surf), std::mem::discriminant(&self.b.faces[*fb].surf), std::mem::discriminant(c));
            }
            poor.push(Some(Poor { faces: [*fa, *fb], off, err, len: length }));
        }
        // What contradicts its faces is left as it is where the gaps are taken: edges, and their ends.
        let gaps = self.gaps;
        let mut stay = vec![false; self.b.verts.len()];
        if gaps {
            for (e, p) in poor.iter_mut().enumerate() {
                let ed = &self.b.edges[e];
                if p.as_ref().is_some_and(|p| p.err > CLEAN && !(p.err <= 5e-2 * p.len && p.off <= ed.curve.as_ref().map_or(0.0, |c| allowed(c, p.len)).max(CLEAN))) {
                    *p = None;
                    (stay[ed.v0], stay[ed.v1]) = (true, true);
                }
            }
        }
        self.reach_out(&poor)?;
        let bad = |p: &Option<Poor>| p.as_ref().is_some_and(|p| p.err > CLEAN);
        if !poor.iter().any(bad) {
            return fail("no edge is off its faces");
        }
        if poor.iter().flatten().any(|p| p.err > CLEAN && !(p.err <= 5e-2 * p.len)) {
            return fail("an edge is further off than its length allows");
        }
        // Only a curve fitted through points is off by design. Lines and arcs are written out
        // exactly; one that misses its faces contradicts them, and neither is to be preferred.
        for (e, p) in poor.iter().enumerate() {
            let (Some(p), Some(c)) = (p, &self.b.edges[e].curve) else { continue };
            let most = allowed(c, p.len);
            if p.off > most.max(CLEAN) {
                if debug() {
                    eprintln!("heal: edge {e} off {:e} of length {}, allowed {most:e}", p.off, p.len);
                }
                return fail("a line or arc contradicts its faces");
            }
        }
        // How coarse the file is: an edge close to its faces by chance is no better known than the others.
        let coarsest = if coarsest_on() { poor.iter().flatten().map(|p| p.err).fold(0.0, f64::max) } else { 0.0 };
        // A rest that counts as none on a large part.
        let loose = if coarsest_on() {
            let far = |i: usize, f: fn(f64, f64) -> f64, x: f64| self.b.verts.iter().map(|v| v.p[i]).fold(x, f);
            LOOSE.max(1e-6 * dist([0, 1, 2].map(|i| far(i, f64::min, f64::INFINITY)), [0, 1, 2].map(|i| far(i, f64::max, f64::NEG_INFINITY))))
        } else {
            LOOSE
        };
        // Vertices of poor edges.
        let nv = self.b.verts.len();
        let mut allow = vec![0.0f64; nv];
        let mut rest = vec![0.0f64; nv];
        for (e, p) in poor.iter().enumerate() {
            if let Some(p) = p {
                if p.err > CLEAN {
                    for v in [self.b.edges[e].v0, self.b.edges[e].v1] {
                        allow[v] = allow[v].max(p.err);
                    }
                }
            }
        }
        for v in 0..nv {
            if allow[v] == 0.0 || stay[v] {
                allow[v] = 0.0;
                continue;
            }
            let p0 = self.b.verts[v].p;
            let mut around: Vec<(usize, P2)> = Vec::new();
            for e in 0..ne {
                let ed = self.b.edges[e].clone();
                for (w, t) in [(ed.v0, ed.t0), (ed.v1, ed.t1)] {
                    if w != v {
                        continue;
                    }
                    for &f in &faces_of[e] {
                        if around.iter().all(|x| x.0 != f) {
                            if let Some(pc) = self.foot_curve(e, f) {
                                around.push((f, pc.at(t)));
                            }
                        }
                    }
                }
            }
            let mut sites: Vec<(&Surface, P2)> = around.iter().map(|&(f, h)| (&self.b.faces[f].surf, h)).collect();
            let p = settle(&mut sites, p0, None, CORNER);
            let left = sites.iter().map(|(s, h)| dist(p, s.at(h[0], h[1]))).fold(0.0, f64::max);
            if debug() {
                eprintln!("heal: vertex {v} moves {:e} of {:e}, still off {left:e}, faces {:?}", dist(p, p0), allow[v], around.iter().map(|x| x.0).collect::<Vec<_>>());
            }
            if !(dist(p, p0) <= (3.0 * allow[v] + CLEAN).max(coarsest)) {
                if gaps {
                    allow[v] = 0.0;
                    continue;
                }
                return fail("a vertex moves too far");
            }
            // Faces that do not meet in a point leave a rest, never more than the file's error (a vertex
            // that is already best placed, in a file written from a healed solid, has just that).
            if left > 1.2 * allow[v].max(coarsest).min(loose) {
                if gaps {
                    allow[v] = 0.0;
                    continue;
                }
                return fail("the faces of a vertex do not meet");
            }
            rest[v] = left;
            self.b.verts[v].p = p;
        }
        for e in 0..ne {
            let Some(pr) = &poor[e] else { continue };
            let ed = self.b.edges[e].clone();
            if allow[ed.v0] == 0.0 && allow[ed.v1] == 0.0 {
                continue;
            }
            let Some(c) = &ed.curve else { continue };
            let (p0, p1) = (self.b.verts[ed.v0].p, self.b.verts[ed.v1].p);
            if pr.off <= CLEAN {
                // A curve on both faces, between new vertices: only its ends change. One that stops
                // short of them goes on by itself.
                let ends = |c: &Curve| -> (f64, f64) {
                    if ed.v0 == ed.v1 && c.period().is_some() {
                        let t = c.project(p0, Some(ed.t0));
                        (t, t + ed.t1 - ed.t0)
                    } else {
                        (nearest(c, p0, ed.t0, ed.t1 - ed.t0), nearest(c, p1, ed.t1, ed.t1 - ed.t0))
                    }
                };
                let past = |c: &Curve, t: f64, p: P3| 2.0 * dist(c.at(t), p) / len(c.d1(t).1).max(1e-300);
                let (t0, t1) = ends(c);
                let by = [past(c, t0, p0), past(c, t1, p1)];
                let long = if by[0].max(by[1]) <= 1e-2 * (ed.t1 - ed.t0) { extend::curve(c, by) } else { None };
                let kept = [Some(c.clone()), long].into_iter().flatten().find_map(|c| {
                    let (t0, t1) = ends(&c);
                    (t1 > t0 && dist(c.at(t0), p0) <= 1e-7 && dist(c.at(t1), p1) <= 1e-7).then_some((c, t0, t1))
                });
                if let Some((c, t0, t1)) = kept {
                    let x = &mut self.b.edges[e];
                    (x.curve, x.t0, x.t1, x.tol) = (Some(c), t0, t1, 1e-7);
                    continue;
                }
            }
            let (fa, fb) = (pr.faces[0], pr.faces[1]);
            let reach = (3.0 * pr.err.max(allow[ed.v0]).max(allow[ed.v1]) + CLEAN).max(coarsest);
            let (Some(ha), Some(hb)) = (self.foot_curve(e, fa), self.foot_curve(e, fb)) else { return fail("no start on a face") };
            let (s, rest, err) = ([&self.b.faces[fa].surf, &self.b.faces[fb].surf], [ed.v0, ed.v1].map(|v| rest[v]), pr.err.max(coarsest));
            let key = Key::new(11).curve(c).surface(s[0]).surface(s[1]).pcurve(&ha).pcurve(&hb).nums(&p0).nums(&p1);
            match self.known.get(key.nums(&[ed.t0, ed.t1, rest[0], rest[1], reach, err]), || common_curve(c, ed.t0, ed.t1, s, [&ha, &hb], p0, p1, rest, reach, err)) {
                Ok((c, t0, t1)) => {
                    let x = &mut self.b.edges[e];
                    (x.curve, x.t0, x.t1, x.tol) = (Some(c), t0, t1, 1e-7);
                }
                Err(why) if gaps => {
                    if debug() {
                        eprintln!("heal: edge {e} stays: {why}");
                    }
                }
                Err(why) => return fail(&format!("edge {e} (faces {fa} {fb}, vertices {} {}): {why}", ed.v0, ed.v1)),
            }
        }
        self.pcs.clear();
        self.vuv.clear();
        self.healed = true;
        Ok(())
    }
}

/// A curve of pieces that meet at an angle, however small, replaced by one through the same points
/// with the mean tangent at each. It only says which place on the faces is meant.
fn without_kinks(c: &Curve, t0: f64, t1: f64) -> Option<Curve> {
    let Curve::Nurbs(nb) = c else { return None };
    let span = t1 - t0;
    let mut ks = vec![t0];
    ks.extend(nb.kn.distinct().0.into_iter().filter(|&t| t > t0 + 1e-6 * span && t < t1 - 1e-6 * span));
    ks.push(t1);
    let mut kinks = false;
    let n = ks.len();
    let tangent: Vec<P3> = (0..n).map(|i| {
        let side = |j: usize| c.d1(ks[i] + (ks[j] - ks[i]) * 1e-7).1;
        if i == 0 {
            return side(1);
        }
        if i == n - 1 {
            return side(n - 2);
        }
        let (a, b) = (side(i - 1), side(i + 1));
        kinks |= dist(a, b) > 1e-4 * len(a).min(len(b));
        mul(add(a, b), 0.5)
    }).collect();
    if !kinks {
        return None;
    }
    let mut poles = vec![c.at(t0)];
    for i in 0..n - 1 {
        let w = (ks[i + 1] - ks[i]) / 3.0;
        poles.push(madd(c.at(ks[i]), tangent[i], w));
        poles.push(madd(c.at(ks[i + 1]), tangent[i + 1], -w));
    }
    poles.push(c.at(t1));
    let mut mults = vec![2; n];
    (mults[0], mults[n - 1]) = (4, 4);
    Some(Curve::Nurbs(Shared::new(Nurbs::new(3, &poles, None, &ks, &mults))))
}

/// The largest distance between an edge and its parameter curve in the middle and at quarters of
/// every piece of the edge: a recomputed edge has short pieces that evenly spread samples miss.
pub(super) fn between_knots(c: &Curve, t0: f64, t1: f64, s: &Surface, pc: &PCurve) -> f64 {
    let Curve::Nurbs(nb) = c else { return 0.0 };
    let ks = nb.kn.distinct().0;
    let off = |t: f64| {
        let q = pc.at(t);
        dist(c.at(t), s.at(q[0], q[1]))
    };
    ks.windows(2).filter(|w| w[1] > t0 && w[0] < t1).flat_map(|w| (0..=4).map(|i| w[0] + (w[1] - w[0]) * i as f64 / 4.0)).map(|t| off(t.clamp(t0, t1))).fold(0.0, f64::max)
}

/// The parameter of the point of c nearest p, close to t. The stepping of `project` can hop to and
/// fro over a corner of the curve; then the interval around the best of many points is halved.
fn nearest(c: &Curve, p: P3, t: f64, span: f64) -> f64 {
    let t0 = c.project(p, Some(t));
    let d = |t: f64| dist(c.at(t), p);
    if d(t0) <= 1e-9 || c.period().is_some() {
        return t0;
    }
    let (lo, hi) = c.domain();
    let w = 1e-2 * span;
    let at = |i: usize| (t + w * (i as f64 / 128.0 - 1.0)).clamp(lo, hi);
    let i = (0..=256).min_by(|&i, &j| d(at(i)).total_cmp(&d(at(j)))).unwrap_or(128);
    let (mut a, mut b) = (at(i.saturating_sub(1)), at((i + 1).min(256)));
    for _ in 0..100 {
        let (x, y) = (a + 0.382 * (b - a), a + 0.618 * (b - a));
        if d(x) < d(y) { b = y } else { a = x }
    }
    let t1 = 0.5 * (a + b);
    if d(t1) < d(t0) { t1 } else { t0 }
}

/// The common curve of two faces beside c over [t0, t1], from p0 to p1: the points of both faces
/// (or nearest to both) in the planes across c, as a C1 cubic spline on c's parameter.
pub(crate) fn common_curve(c: &Curve, t0: f64, t1: f64, s: [&Surface; 2], h: [&PCurve; 2], p0: P3, p1: P3, rest: [f64; 2], reach: f64, err: f64) -> Result<(Curve, f64, f64), String> {
    let span = t1 - t0;
    let loose = rest.map(|x| x > CLOSE);
    let smooth = without_kinks(c, t0, t1);
    let c = smooth.as_ref().unwrap_or(c);
    let dir = |t: f64| unit(c.d1(t).1);
    let steps = if crate::budget::env_on!("BZK_NO_SHORT_SETTLE") { CORNER } else { ALONG };
    let raw = |t: f64, by: f64| -> P3 {
        let (p, d) = (c.at(t), dir(t));
        let q = madd(p, d, by);
        settle(&mut [(s[0], h[0].at(t)), (s[1], h[1].at(t))], q, Some((d, q)), steps)
    };
    // Along the curve the points are spread between the new ends; what then still separates the
    // ends from the common curve is spread as well.
    let (b0, b1) = (dot(sub(p0, c.at(t0)), dir(t0)), dot(sub(p1, c.at(t1)), dir(t1)));
    let (e0, e1) = (sub(p0, raw(t0, b0)), sub(p1, raw(t1, b1)));
    if debug() && len(e0).max(len(e1)) > 1e-7 {
        eprintln!("heal: ends beside the common curve by {:e} {:e}", len(e0), len(e1));
    }
    // At a vertex its faces do not all meet in, the way to it is short; where the faces touch each
    // other tangentially the whole curve is as undetermined as its end, and shifts with it.
    let share = |far: f64, e: P3, t: f64, loose: bool| -> (f64, f64) {
        let w = if loose { (50.0 * len(e) / len(c.d1(t).1).max(1e-300)).min(0.5 * span) } else { span };
        let y = (far / w).min(1.0);
        (if loose { 1.0 - y * y * (3.0 - 2.0 * y) } else { 1.0 - y }, w)
    };
    let point = |t: f64| -> P3 {
        let p = raw(t, b0 + (b1 - b0) * (t - t0) / span);
        add(p, add(mul(e0, share(t - t0, e0, t0, loose[0]).0), mul(e1, share(t1 - t, e1, t1, loose[1]).0)))
    };
    let mut ks = vec![t0];
    if let Curve::Nurbs(nb) = c {
        ks.extend(nb.kn.distinct().0.into_iter().filter(|&t| t > t0 + 1e-6 * span && t < t1 - 1e-6 * span));
    } else {
        ks.extend((1..4).map(|i| t0 + span * i as f64 / 4.0));
    }
    ks.push(t1);
    for x in [t0 + share(0.0, e0, t0, loose[0]).1, t1 - share(0.0, e1, t1, loose[1]).1] {
        if x > t0 && x < t1 && ks.iter().all(|k| (k - x).abs() > 1e-9 * span) {
            ks.push(x);
        }
    }
    ks.sort_by(f64::total_cmp);
    // Straight: the common line of two planes, or a ruling.
    let chord = dist(p0, p1);
    if chord > 0.0 {
        let d = mul(sub(p1, p0), 1.0 / chord);
        let straight = ks.windows(2).all(|w| {
            [0.21, 0.5, 0.83].iter().all(|x| {
                let p = sub(point(w[0] + (w[1] - w[0]) * x), p0);
                len(sub(p, mul(d, dot(p, d)))) <= 1e-8
            })
        });
        if straight {
            return Ok((Curve::Line { p: p0, d }, 0.0, chord));
        }
    }
    let slope = |t: f64, w: f64| -> P3 {
        let k = 1e-3 * w;
        if t - k < t0 {
            let (a, b, d) = (point(t), point(t + k), point(t + 2.0 * k));
            mul(sub(sub(mul(b, 4.0), mul(a, 3.0)), d), 0.5 / k)
        } else if t + k > t1 {
            let (a, b, d) = (point(t), point(t - k), point(t - 2.0 * k));
            mul(sub(sub(mul(b, 4.0), mul(a, 3.0)), d), -0.5 / k)
        } else {
            mul(sub(point(t + k), point(t - k)), 0.5 / k)
        }
    };
    let node = |t: f64, w: f64| (t, point(t), slope(t, w));
    let width = |i: usize| (ks[(i + 1).min(ks.len() - 1)] - ks[i.min(ks.len() - 2)]).min(ks[i.max(1)] - ks[i.max(1) - 1]);
    let nodes: Vec<(f64, P3, P3)> = (0..ks.len()).map(|i| node(ks[i], width(i))).collect();
    let at = |a: &(f64, P3, P3), b: &(f64, P3, P3), x: f64| -> P3 {
        let w = b.0 - a.0;
        let (x2, x3) = (x * x, x * x * x);
        add(
            add(mul(a.1, 2.0 * x3 - 3.0 * x2 + 1.0), mul(a.2, (x3 - 2.0 * x2 + x) * w)),
            add(mul(b.1, 3.0 * x2 - 2.0 * x3), mul(b.2, (x3 - x2) * w)),
        )
    };
    // Beside the faces the curve may lie only where its ends do, or by a fifth of the file's own error:
    // that much is gained, and whether the shell is closed well enough with it is measured in the end.
    let part = if tenth_on() { err * if coarsest_on() { 0.2 } else { 0.1 } } else { 0.0 };
    let most = (CLOSE + 1.5 * rest[0].max(rest[1])).max(part);
    let beside = |t: f64, p: P3| s.iter().zip(h).map(|(s, h)| {
        let uv = s.invert(p, Some(h.at(t)));
        dist(p, s.at(uv[0], uv[1]))
    }).fold(0.0, f64::max);
    let apart = |off: f64| format!("the faces do not meet along the curve ({off:e})");
    // Told early: where the faces miss each other the curve below would follow their noise for long.
    let meets = |n: &(f64, P3, P3)| {
        let off = beside(n.0, n.1);
        if off <= most { Ok(()) } else { Err(apart(off)) }
    };
    nodes.iter().try_for_each(meets)?;
    let mut out = vec![nodes[0]];
    let (mut far, mut over) = (0.0f64, 0.0f64);
    for p in nodes.windows(2) {
        let mut todo = vec![(p[0], p[1], 0)];
        while let Some((a, b, depth)) = todo.pop() {
            let w = b.0 - a.0;
            let off = [0.25, 0.5, 0.75].iter().map(|&x| dist(at(&a, &b, x), point(a.0 + w * x))).fold(0.0, f64::max);
            if off > 2e-8 && depth < 16 && out.len() < 4000 {
                let m = node(a.0 + 0.5 * w, 0.5 * w);
                meets(&m)?;
                todo.push((m, b, depth + 1));
                todo.push((a, m, depth + 1));
                continue;
            }
            // (Points settled on faces that hardly cross scatter by a small part of the file's error.)
            if off > 1e-6f64.max(if coarsest_on() { 1e-3 * err } else { 0.0 }) {
                return Err(format!("the common curve is not smooth ({off:e} at {})", a.0));
            }
            for x in [0.25, 0.5, 0.75, 1.0] {
                let t = a.0 + w * x;
                let p = at(&a, &b, x);
                let gone = dist(p, c.at(t));
                far = far.max(gone);
                // Faces that meet at a shallow angle cross as far beside the file's curve as the
                // angle makes of its error.
                if gone > reach {
                    let n = [0, 1].map(|i| {
                        let uv = s[i].invert(p, Some(h[i].at(t)));
                        unit(s[i].normal(uv[0], uv[1]))
                    });
                    over = over.max(gone * len(cross(n[0], n[1])).max(0.05) / reach);
                }
            }
            out.push(b);
        }
    }
    let off = out.windows(2).flat_map(|w| [0.0, 0.5, 1.0].map(|x| (w[0].0 + (w[1].0 - w[0].0) * x, at(&w[0], &w[1], x)))).map(|(t, p)| beside(t, p)).fold(0.0, f64::max);
    if debug() {
        eprintln!("heal: curve moves {far:e} of {reach:e}, {} pieces, still off {off:e}", out.len() - 1);
    }
    if !(off <= most) {
        return Err(apart(off));
    }
    let slid = b0.abs().max(b1.abs());
    let length: f64 = out.windows(2).map(|w| dist(w[0].1, w[1].1)).sum();
    if !(over <= 1.0 + slid / reach) || !(far <= 1e-2 * length + reach + slid) {
        return Err(format!("the common curve is too far from the file's ({far:e} of {reach:e})"));
    }
    let mut poles = vec![out[0].1];
    for w in out.windows(2) {
        let k = (w[1].0 - w[0].0) / 3.0;
        poles.push(madd(w[0].1, w[0].2, k));
        poles.push(madd(w[1].1, w[1].2, -k));
    }
    poles.push(out[out.len() - 1].1);
    let knots: Vec<f64> = out.iter().map(|x| x.0).collect();
    let mut mults = vec![2; knots.len()];
    (mults[0], mults[knots.len() - 1]) = (4, 4);
    Ok((Curve::Nurbs(Shared::new(Nurbs::new(3, &poles, None, &knots, &mults))), t0, t1))
}
