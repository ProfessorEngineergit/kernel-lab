//! Faces on closed surfaces, cut open. A face on a surface that closes on itself may have any
//! number of boundary loops, winding round it or not, and may contain a pole or the whole surface.
//! Downstream a face is a region of one period of the parameter plane. The usual band and cap get
//! their one seam from `seam_face`; every other face is cut here along a parameter line: the
//! boundary is split where it crosses the line, and the stretches of the line that lie in the face
//! become seam edges, run through once on either side.

use super::*;

pub(super) fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_CUT_OPEN").is_none())
}

fn strips_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_CUT_STRIPS").is_none())
}

type Wire = Vec<(usize, bool)>;

const NO: &str = "STEP: a face cannot be cut open";

fn no(at: usize) -> String {
    if debug_apart() {
        eprintln!("not cut open, at check {at}");
    }
    NO.into()
}

/// A use that starts on the cut: at height h (the face lies above where the boundary crosses
/// towards the growing parameter, below where it comes back).
struct Crossing {
    wire: usize,
    at: usize,
    h: f64,
    right: bool,
}

/// The surface with its closed direction `dir` starting at c. Only splines have a start.
pub(super) fn started_at(s: &Surface, dir: usize, c: f64) -> Option<Surface> {
    match (s, dir) {
        (Surface::Nurbs(ns), _) => {
            let (a, b) = ns_dom(ns, dir);
            if (c - a).abs() <= 1e-12 * (b - a) {
                return Some(s.clone());
            }
            let nn = ns.reseamed(dir, c)?;
            let same = (0..=8).all(|i| (0..=8).all(|j| {
                let t = c + (b - a) * i as f64 / 8.0;
                let old = if t > b { t - (b - a) } else { t };
                let (o0, o1) = ns_dom(ns, 1 - dir);
                let o = o0 + (o1 - o0) * j as f64 / 8.0;
                let (p, q) = if dir == 0 { (ns.at(old, o), nn.at(t, o)) } else { (ns.at(o, old), nn.at(o, t)) };
                dist(p, q) <= 1e-9 * (1.0 + len(p))
            }));
            same.then(|| Surface::Nurbs(Shared::new(nn)))
        }
        (Surface::Extrusion(b, d), 0) => Some(Surface::Extrusion(Box::new(curve_from(b, c)?), *d)),
        (Surface::Revolution(b, o, d), 1) => Some(Surface::Revolution(Box::new(curve_from(b, c)?), *o, *d)),
        _ => Some(s.clone()),
    }
}

/// A closed spline curve starting at parameter c of its first turn; other curves as they are.
pub(super) fn curve_from(k: &Curve, c: f64) -> Option<Curve> {
    let Curve::Nurbs(n) = k else { return Some(k.clone()) };
    let (a, b) = n.kn.domain();
    if (c - a).abs() <= 1e-12 * (b - a) {
        return Some(k.clone());
    }
    // As a surface that does not change across it.
    let pw = n.pw.iter().flat_map(|q| [*q, *q]).collect();
    let flat = NurbsS { ku: n.kn.clone(), kv: Knots::from_mults(1, &[0.0, 1.0], &[2, 2]), pw, rational: n.rational, uclosed: true, vclosed: false, patches: PatchCache::default() };
    let r = flat.reseamed(0, c)?;
    // The ends of a closed curve in a file may miss each other a little.
    let gap = dist(n.d1(a).0, n.d1(b).0);
    if gap > 1e-6 {
        return None;
    }
    let nn = Nurbs { kn: r.ku.clone(), pw: r.pw.iter().step_by(2).copied().collect(), rational: n.rational, periodic: true, spans: SpanCache::default() };
    let same = (0..=16).all(|i| {
        let t = c + (b - a) * i as f64 / 16.0;
        let p = n.d1(if t > b { t - (b - a) } else { t }).0;
        dist(p, nn.d1(t).0) <= 1e-9 * (1.0 + len(p)) + 2.0 * gap
    });
    same.then(|| Curve::Nurbs(Shared::new(nn)))
}

/// The parameter of a curve nearest to `from` in the direction `sgn` at which it meets the axis
/// it is turned about.
fn on_axis(c: &Curve, o: P3, d: P3, from: f64, sgn: f64) -> Option<f64> {
    let d = unit(d);
    let r = |t: f64| {
        let q = sub(c.at(t), o);
        len(sub(q, mul(d, dot(q, d))))
    };
    let far = match c {
        Curve::Line { d: l, .. } => {
            // The foot of the axis on the line, if they meet.
            let n = cross(*l, d);
            let n2 = dot(n, n);
            if !(n2 > 1e-24) {
                return None;
            }
            let t = dot(cross(sub(o, c.at(0.0)), d), n) / n2;
            return (sgn * (t - from) > 0.0 && r(t) <= 1e-7).then_some(t);
        }
        Curve::Nurbs(n) if !n.periodic => {
            let (a, b) = n.kn.domain();
            if sgn > 0.0 { b } else { a }
        }
        _ => from + sgn * c.period()?,
    };
    let n = 256;
    let at = |i: usize| from + (far - from) * i as f64 / n as f64;
    let rs: Vec<f64> = (0..=n).map(|i| r(at(i))).collect();
    for i in 1..=n {
        if rs[i] <= 1e-7 && (i == n || rs[i] <= rs[i + 1]) {
            return Some(at(i));
        }
        if i < n && rs[i] < rs[i - 1] && rs[i] <= rs[i + 1] {
            let (mut a, mut b) = (at(i - 1), at(i + 1));
            for _ in 0..100 {
                let (x, y) = (a + 0.382 * (b - a), a + 0.618 * (b - a));
                if r(x) < r(y) { b = y } else { a = x }
            }
            let t = 0.5 * (a + b);
            if r(t) <= 1e-7 {
                return Some(t);
            }
        }
    }
    None
}

impl Imp<'_> {
    /// The end of the surface across direction `dir` that is one point, beyond `from` on the side
    /// `up` of the other parameter; with the file's vertex there if it has one.
    pub(super) fn pole(&self, f: usize, dir: usize, from: f64, up: bool, vloops: &[usize]) -> Option<(f64, Option<usize>)> {
        let surf = &self.b.faces[f].surf;
        let end = match (surf, dir) {
            (Surface::Sphere(..), 0) => if up { PI / 2.0 } else { -PI / 2.0 },
            (Surface::Cone(_, r, a), 0) => {
                let v = -r / a.sin();
                if (v > from) != up {
                    return None;
                }
                v
            }
            (Surface::Nurbs(ns), _) => {
                // `spline_pole` asks for the turning sense of a loop with the face on its left.
                let sgn = if up == (dir == 0) { 1 } else { -1 };
                self.spline_pole(ns, dir, sgn, None)?.0
            }
            (Surface::Revolution(c, o, d), 0) => on_axis(c, *o, *d, from, if up { 1.0 } else { -1.0 })?,
            _ => return None,
        };
        let p = if dir == 0 { surf.at(0.0, end) } else { surf.at(end, 0.0) };
        let v = vloops.iter().copied().find(|&v| dist(self.b.verts[v].p, p) <= 1e-5);
        Some((end, v))
    }

    fn line_edge(&mut self, f: usize, dir: usize, c: f64, from: (usize, f64), to: (usize, f64)) -> R<usize> {
        let curve = iso(&self.b.faces[f].surf, dir, c).ok_or(NO)?;
        if let Curve::Nurbs(n) = &curve {
            let ((a, b), (lo, hi)) = (n.kn.domain(), (from.1.min(to.1), from.1.max(to.1)));
            if !n.periodic && (lo < a - 1e-6 * (b - a) || hi > b + 1e-6 * (b - a)) {
                return Err(no(1));
            }
        }
        let gap = dist(curve.at(from.1), self.b.verts[from.0].p).max(dist(curve.at(to.1), self.b.verts[to.0].p));
        self.b.edges.push(GEdge { curve: Some(curve), t0: from.1, t1: to.1, v0: from.0, v1: to.0, tol: gap.max(1e-7), pcs: Vec::new().into() });
        let e = self.b.edges.len() - 1;
        let (mut o, mut d) = ([0.0; 2], [0.0; 2]);
        o[dir] = c;
        d[1 - dir] = 1.0;
        self.pcs.insert((e, f), (PCurve::Line { o, d }, 0.0));
        Ok(e)
    }

    fn pole_edge(&mut self, f: usize, dir: usize, c: f64, per: f64, at: f64, v: usize) -> usize {
        self.b.edges.push(GEdge { curve: None, t0: 0.0, t1: per, v0: v, v1: v, tol: 1e-7, pcs: Vec::new().into() });
        let e = self.b.edges.len() - 1;
        let (mut o, mut d) = ([0.0; 2], [0.0; 2]);
        o[dir] = c;
        o[1 - dir] = at;
        d[dir] = 1.0;
        self.pcs.insert((e, f), (PCurve::Line { o, d }, 0.0));
        e
    }

    fn vertex_on(&mut self, f: usize, uv: P2, known: Option<usize>) -> usize {
        known.unwrap_or_else(|| {
            let p = self.b.faces[f].surf.at(uv[0], uv[1]);
            self.b.verts.push(GVert { p, tol: 1e-7 });
            self.b.verts.len() - 1
        })
    }

    /// The boundary of a face that is the whole of its closed surface.
    pub(super) fn whole(&mut self, f: usize, vloops: &[usize]) -> R<Wire> {
        let surf = self.b.faces[f].surf.clone();
        let per = [surf.uperiod(), surf.vperiod()];
        let dom = surf.domain();
        let start = [dom.0[0], dom.1[0]].map(|x| if x.is_finite() { x } else { 0.0 });
        if let [Some(pu), Some(pv)] = per {
            let v = self.vertex_on(f, start, None);
            let up = self.line_edge(f, 0, start[0], (v, start[1]), (v, start[1] + pv))?;
            let round = self.line_edge(f, 1, start[1], (v, start[0]), (v, start[0] + pu))?;
            return Ok(vec![(round, true), (up, true), (round, false), (up, false)]);
        }
        for dir in 0..2 {
            let Some(p) = per[dir] else { continue };
            let mid = match dom {
                (_, [a, b]) if dir == 0 && a.is_finite() => 0.5 * (a + b),
                ([a, b], _) if dir == 1 && a.is_finite() => 0.5 * (a + b),
                _ => continue,
            };
            let (Some(lo), Some(hi)) = (self.pole(f, dir, mid, false, vloops), self.pole(f, dir, mid, true, vloops)) else { continue };
            let uv = |h: f64| if dir == 0 { [start[0], h] } else { [h, start[1]] };
            let (v0, v1) = (self.vertex_on(f, uv(lo.0), lo.1), self.vertex_on(f, uv(hi.0), hi.1));
            let s = self.line_edge(f, dir, start[dir], (v0, lo.0), (v1, hi.0))?;
            let (d0, d1) = (self.pole_edge(f, dir, start[dir], p, lo.0, v0), self.pole_edge(f, dir, start[dir], p, hi.0, v1));
            let w = vec![(d0, true), (s, true), (d1, false), (s, false)];
            return Ok(if dir == 0 { w } else { w.into_iter().rev().map(|(e, fw)| (e, !fw)).collect() });
        }
        Err("STEP: face without a boundary on an open surface".into())
    }

    /// Only holes and no loop winding round: the face is the rest of a closed surface.
    pub(super) fn inside_out(&mut self, f: usize, wires: &[Wire]) -> bool {
        wires.iter().all(|w| self.chain(f, w).1 == [0, 0]) && !wires.iter().any(|w| self.wire_area(f, w) > 0.0)
    }

    /// Whether the face, taken as the file has it, folds back onto a neighbour: along an edge both
    /// faces are tangent, but their outer sides are opposite. The file's sense of it is wrong.
    pub(super) fn folded(&mut self, f: usize, w: &Wire) -> bool {
        let (mut back, mut smooth) = (0, 0);
        for &(e, _) in w {
            let ed = self.b.edges[e].clone();
            let Some(c) = &ed.curve else { continue };
            let Some(g) = (0..self.b.faces.len()).find(|&g| g != f && self.b.faces[g].wires.iter().flatten().any(|u| u.0 == e)) else { continue };
            let t = 0.5 * (ed.t0 + ed.t1);
            let p = c.at(t);
            let outer = |i: usize| {
                let s = &self.b.faces[i].surf;
                let uv = s.invert(p, None);
                let n = s.normal(uv[0], uv[1]);
                mul(n, if self.b.faces[i].rev { -1.0 } else { 1.0 } / len(n).max(1e-300))
            };
            let d = dot(outer(f), outer(g));
            back += usize::from(d < -0.99);
            smooth += usize::from(d > 0.99);
        }
        back > smooth
    }

    pub(super) fn folded_any(&mut self, f: usize, wires: &[Wire]) -> bool {
        wires.iter().any(|w| self.folded(f, w))
    }

    /// A face whose outer loop runs with the face on its right, on a surface that goes on without
    /// end there: only its sense can be meant the other way. The boundary keeps its direction.
    pub(super) fn set_sense(&mut self, f: usize, wires: &mut [Wire]) {
        let plane = match &self.b.faces[f].surf {
            Surface::Plane(a) => Some(*a),
            _ => None,
        };
        let mut outer = 0.0f64;
        for w in wires.iter() {
            let a = match plane {
                Some(ax) => self.flat_area(&ax, w),
                None => {
                    if self.chain(f, w).1 != [0, 0] {
                        return;
                    }
                    self.wire_area(f, w)
                }
            };
            if a.abs() > outer.abs() {
                outer = a;
            }
        }
        if outer < 0.0 {
            for w in wires.iter_mut() {
                w.reverse();
                w.iter_mut().for_each(|u| u.1 = !u.1);
            }
            self.b.faces[f].rev = !self.b.faces[f].rev;
        }
    }

    pub(super) fn flat_area(&self, ax: &Ax, w: &Wire) -> f64 {
        let mut ps: Vec<P3> = Vec::new();
        for &(e, fw) in w {
            let ed = &self.b.edges[e];
            let Some(c) = &ed.curve else { continue };
            let n = if matches!(c, Curve::Line { .. }) { 1 } else { 16 };
            ps.extend((0..n).map(|i| {
                let x = i as f64 / n as f64;
                ax.local(c.at(if fw { ed.t0 + (ed.t1 - ed.t0) * x } else { ed.t1 - (ed.t1 - ed.t0) * x }))
            }));
        }
        let q = |i: usize| { let (a, b) = (ps[i], ps[0]); [a[0] - b[0], a[1] - b[1]] };
        (0..ps.len()).map(|i| { let (a, b) = (q(i), q((i + 1) % ps.len())); 0.5 * (a[0] * b[1] - a[1] * b[0]) }).sum()
    }

    /// Cuts the face open so that no loop winds round the surface any more. Returns the wires of
    /// each region: more than one where the cuts take the face apart.
    pub(super) fn cut_open(&mut self, f: usize, wires: Vec<Wire>, vloops: &[usize]) -> R<Vec<Vec<Wire>>> {
        let mut wires = wires;
        let per = [self.b.faces[f].surf.uperiod(), self.b.faces[f].surf.vperiod()];
        // Where the surface is cut open already.
        let mut strip = None;
        let whole = self.inside_out(f, &wires);
        for dir in 0..2 {
            let Some(p) = per[dir] else { continue };
            if (whole && dir == 0) || wires.iter().any(|w| self.chain(f, w).1[dir] != 0) {
                let c;
                (wires, c) = self.cut_along(f, wires, dir, p, strip, vloops)?;
                strip = Some(c);
            }
        }
        self.regions(f, wires)
    }

    /// Cuts along the line where parameter `dir` is constant, and returns where. The line closes on
    /// itself if the other parameter does; `strip`: unless the face was cut open there already.
    pub(super) fn cut_along(&mut self, f: usize, wires: Vec<Wire>, dir: usize, per: f64, strip: Option<f64>, vloops: &[usize]) -> R<(Vec<Wire>, f64)> {
        let mut wires = wires;
        let o = 1 - dir;
        // Left of the way forwards in u is +v; in v it is -u.
        let up = if dir == 0 { 1.0 } else { -1.0 };
        let per_o = if o == 0 { self.b.faces[f].surf.uperiod() } else { self.b.faces[f].surf.vperiod() };
        let round = per_o.is_some() && strip.is_none();
        let red = |x: f64| x - per * (x / per).round();
        // The boundary at samples, and the places no cut may come near.
        struct Track { edge: usize, at: Vec<(f64, f64)> }
        let mut tracks: Vec<Track> = Vec::new();
        let mut blocked: Vec<f64> = Vec::new();
        for w in &wires {
            for &(e, _) in w {
                let ed = self.b.edges[e].clone();
                let pc = self.base_pc(e, f).0.clone();
                let turns = (pc.at(ed.t1)[dir] - pc.at(ed.t0)[dir]).abs() / per;
                let n = (4.0 * match &pc { PCurve::Spline { knots, .. } => knots.len() as f64, _ => 16.0 }).max(64.0).max(16.0 * turns).min(1e5) as usize;
                let at: Vec<(f64, f64)> = (0..=n).map(|i| {
                    let t = if i == n { ed.t1 } else { ed.t0 + (ed.t1 - ed.t0) * i as f64 / n as f64 };
                    (t, pc.at(t)[dir])
                }).collect();
                blocked.push(at[0].1);
                blocked.push(at[n].1);
                blocked.extend(at.windows(3).filter(|w| (w[1].1 - w[0].1) * (w[2].1 - w[1].1) <= 0.0).map(|w| w[1].1));
                tracks.push(Track { edge: e, at });
            }
        }
        for b in &mut blocked {
            *b = b.rem_euclid(per);
        }
        blocked.sort_by(f64::total_cmp);
        let hits = |at: &[(f64, f64)], c: f64| -> Vec<usize> {
            (0..at.len() - 1).filter(|&i| {
                let (a, b) = (at[i].1 - c, at[i + 1].1 - c);
                (a / per).floor() != (b / per).floor()
            }).collect()
        };
        // The widest free place, but rather one where the line meets the boundary seldom; it must
        // meet it somewhere to tell the inside.
        let mut best = (0.0, 0.0);
        for i in 0..blocked.len() {
            let next = if i + 1 < blocked.len() { blocked[i + 1] } else { blocked[0] + per };
            let (gap, c) = (next - blocked[i], 0.5 * (next + blocked[i]));
            if gap / 2.0 <= best.0 {
                continue;
            }
            let n: usize = tracks.iter().map(|t| hits(&t.at, c).len()).sum();
            if n > 0 && gap / n as f64 > best.0 {
                best = (gap / n as f64, c);
            }
        }
        if !(best.0 > 1e-6 * per) {
            return Err(no(2));
        }
        if debug_apart() {
            for t in &tracks {
                eprintln!("cut face {f} across {dir} at {}: e{} runs {} to {}, meets it at {:?}", best.1, t.edge, t.at[0].1, t.at[t.at.len() - 1].1, hits(&t.at, best.1));
            }
        }
        let start = match self.b.faces[f].surf.domain() {
            (u, _) if dir == 0 => u[0],
            (_, v) => v[0],
        };
        let start = if start.is_finite() { start } else { 0.0 };
        let c = start + (best.1 - start).rem_euclid(per);
        // Split the boundary at the line, the last place on each edge first.
        let mut done: Vec<usize> = Vec::new();
        for t in &tracks {
            if done.contains(&t.edge) {
                continue;
            }
            done.push(t.edge);
            let pc = self.base_pc(t.edge, f).0.clone();
            let mut ts: Vec<f64> = Vec::new();
            for i in hits(&t.at, c) {
                let (mut a, mut b) = (t.at[i].0, t.at[i + 1].0);
                let k = ((t.at[i].1.max(t.at[i + 1].1) - c) / per).floor() * per + c;
                let side = t.at[i].1 < k;
                for _ in 0..80 {
                    let m = 0.5 * (a + b);
                    if (pc.at(m)[dir] < k) == side { a = m } else { b = m }
                }
                ts.push(self.exactly_at(f, t.edge, 0.5 * (a + b), dir, c, per));
            }
            ts.sort_by(f64::total_cmp);
            for &x in ts.iter().rev() {
                // A seam from an earlier cut carries its parameter curve on to both parts.
                let known = self.pcs.get(&(t.edge, f)).filter(|p| p.1 == 0.0).cloned();
                let e2 = self.split_edge(t.edge, x, &mut wires);
                if let Some(k @ (PCurve::Line { .. }, _)) = known {
                    self.pcs.insert((t.edge, f), k.clone());
                    self.pcs.insert((e2, f), k);
                }
            }
        }
        if let Some(s) = started_at(&self.b.faces[f].surf, dir, c) {
            self.b.faces[f].surf = s;
        } else {
            return Err(no(3));
        }
        // Where the boundary crosses the line, in order along it.
        let mut on: Vec<Crossing> = Vec::new();
        for (wi, w) in wires.iter().enumerate() {
            let (sh, _, _) = self.chain(f, w);
            // The two sides of an earlier cut are a period apart: every loop lies between them.
            let home = match (strip, per_o) {
                (Some(c), Some(p)) if strips_on() => p * ((c - self.wire_range(f, w, o, 32).0) / p - 1e-6).ceil(),
                _ => 0.0,
            };
            // Which way each use sets off from its start, and comes to its end. (A piece may go right
            // round from the line to the line.)
            let ways: Vec<(f64, f64)> = w.iter().map(|&(e, fw)| {
                let ed = &self.b.edges[e];
                let pc = &self.pcs[&(e, f)].0;
                let (a, b) = ends(pc, ed, fw);
                let mid = pc.at(0.5 * (ed.t0 + ed.t1))[dir];
                (mid - a[dir], mid - b[dir])
            }).collect();
            for i in 0..w.len() {
                let (e, fw) = w[i];
                let ed = &self.b.edges[e];
                let a = ends(&self.pcs[&(e, f)].0, ed, fw).0;
                let a = [a[0] + sh[i][0], a[1] + sh[i][1]];
                if red(a[dir] - c).abs() > 1e-6 * per {
                    continue;
                }
                let before = ways[(i + w.len() - 1) % w.len()].1;
                let after = ways[i].0;
                if before * after >= 0.0 {
                    return Err(no(4));
                }
                let h = if round { a[o].rem_euclid(per_o.unwrap_or(1.0)) } else { a[o] + home };
                on.push(Crossing { wire: wi, at: i, h: up * h, right: after > 0.0 });
            }
        }
        on.sort_by(|a, b| a.h.total_cmp(&b.h));
        let n = on.len();
        if n == 0 || (0..n - 1).any(|i| on[i].right == on[i + 1].right || !(on[i + 1].h > on[i].h)) {
            if debug_apart() {
                eprintln!("crossings on {dir} = {c}: {:?}", on.iter().map(|x| (x.wire, x.at, x.h, x.right)).collect::<Vec<_>>());
            }
            return Err(no(5));
        }
        let vertex = |me: &Self, x: &Crossing| {
            let (e, fw) = wires[x.wire][x.at];
            if fw { me.b.edges[e].v0 } else { me.b.edges[e].v1 }
        };
        // What follows the use that ends in a crossing.
        let mut next: FxMap<(usize, usize), (Wire, (usize, usize))> = FxMap::default();
        let before = |x: &Crossing| (x.wire, (x.at + wires[x.wire].len() - 1) % wires[x.wire].len());
        for i in 0..n {
            let x = &on[i];
            let to = if x.right {
                match on.get(i + 1) {
                    Some(y) => Some((y, y.h)),
                    None if round => Some((&on[0], on[0].h + per_o.unwrap_or(0.0))),
                    None => None,
                }
            } else if i == 0 && !round {
                None
            } else {
                continue;
            };
            let vx = vertex(self, x);
            // Parameters along the line run against the height where `up` is negative.
            let run = |me: &mut Self, a: (usize, f64), b: (usize, f64)| -> R<(usize, bool)> {
                let (a, b) = ((a.0, up * a.1), (b.0, up * b.1));
                if a.1 <= b.1 { Ok((me.line_edge(f, dir, c, a, b)?, true)) } else { Ok((me.line_edge(f, dir, c, b, a)?, false)) }
            };
            match to {
                Some((y, h)) => {
                    let vy = vertex(self, y);
                    let (s, fw) = run(self, (vx, x.h), (vy, h))?;
                    next.insert(before(x), (vec![(s, fw)], (y.wire, y.at)));
                    next.insert(before(y), (vec![(s, !fw)], (x.wire, x.at)));
                }
                None => {
                    // The face reaches to the end of the surface.
                    let above = x.right;
                    let (end, known) = self.pole(f, dir, up * x.h, above == (up > 0.0), vloops).ok_or("STEP: an open face on a closed surface")?;
                    let uv = if dir == 0 { [c, end] } else { [end, c] };
                    let vp = self.vertex_on(f, uv, known);
                    let (s, fw) = run(self, (vx, x.h), (vp, up * end))?;
                    let d = self.pole_edge(f, dir, c, per, end, vp);
                    next.insert(before(x), (vec![(s, fw), (d, !above), (s, !fw)], (x.wire, x.at)));
                }
            }
        }
        let mut seen: Vec<Vec<bool>> = wires.iter().map(|w| vec![false; w.len()]).collect();
        let mut out = Vec::new();
        for wi in 0..wires.len() {
            for i0 in 0..wires[wi].len() {
                let (mut at, mut w) = ((wi, i0), Vec::new());
                while !seen[at.0][at.1] {
                    seen[at.0][at.1] = true;
                    w.push(wires[at.0][at.1]);
                    at = match next.get(&at) {
                        Some((line, to)) => {
                            w.extend(line);
                            *to
                        }
                        None => (at.0, (at.1 + 1) % wires[at.0].len()),
                    };
                }
                if !w.is_empty() {
                    if at != (wi, i0) {
                        return Err(no(6));
                    }
                    out.push(w);
                }
            }
        }
        Ok((out, c))
    }

    /// An edge into a plane face and back again, on which nothing else stands, bounds nothing.
    pub(super) fn drop_slits(&mut self, f: usize, wires: &mut Vec<Wire>) {
        if !matches!(self.b.faces[f].surf, Surface::Plane(_)) {
            return;
        }
        for w in wires.iter_mut() {
            while let Some(i) = (0..w.len()).find(|&i| w.len() > 2 && { let j = (i + 1) % w.len(); w[i].0 == w[j].0 && w[i].1 != w[j].1 }) {
                let j = (i + 1) % w.len();
                w.remove(i.max(j));
                w.remove(i.min(j));
            }
        }
    }

    /// Loops of a plane that turn the same way as the outer one, though they are holes: the file has
    /// them the wrong way round, and what stands on them as well. True where one was turned.
    pub(super) fn turn_holes(&mut self, f: usize, wires: &mut [Wire]) -> bool {
        let Surface::Plane(ax) = self.b.faces[f].surf else { return false };
        if wires.len() < 2 {
            return false;
        }
        let areas: Vec<f64> = wires.iter().map(|w| self.flat_area(&ax, w)).collect();
        let Some(o) = (0..wires.len()).max_by(|&a, &b| areas[a].abs().total_cmp(&areas[b].abs())) else { return false };
        if (0..wires.len()).all(|i| i == o || !(areas[i] * areas[o] > 0.0)) {
            return false;
        }
        let line = self.outline(f, &wires[o].clone());
        let mut any = false;
        if debug_apart() { eprintln!("holes: face {f} areas {areas:?} first {:?}", (0..wires.len()).map(|i| within(&line, self.outline(f, &wires[i].clone())[0])).collect::<Vec<_>>()); }
        for i in 0..wires.len() {
            if i == o || !(areas[i] * areas[o] > 1e-12 * areas[o] * areas[o]) || !within(&line, self.outline(f, &wires[i].clone())[0]) {
                continue;
            }
            wires[i].reverse();
            wires[i].iter_mut().for_each(|u| u.1 = !u.1);
            any = true;
        }
        any
    }

    /// Loops that come back to a place they have been at, taken apart there; where that leaves
    /// several outer loops, the regions they bound.
    pub(super) fn apart(&mut self, f: usize, wires: &[Wire]) -> Option<Vec<Vec<Wire>>> {
        let mut loops: Vec<Wire> = Vec::new();
        for w in wires {
            let (sh, wind, _) = self.chain(f, w);
            if wind != [0, 0] {
                return None;
            }
            let from: Vec<(usize, P2)> = w.iter().zip(&sh).map(|(&(e, fw), s)| {
                let pc = self.base_pc(e, f).0.clone();
                let ed = &self.b.edges[e];
                let a = ends(&pc, ed, fw).0;
                (if fw { ed.v0 } else { ed.v1 }, [a[0] + s[0], a[1] + s[1]])
            }).collect();
            let surf = self.b.faces[f].surf.clone();
            let same = |a: &(usize, P2), b: &(usize, P2)| a.0 == b.0 && {
                let (_, su, sv) = surf.d1(a.1[0], a.1[1]);
                (a.1[0] - b.1[0]).abs() * len(su) + (a.1[1] - b.1[1]).abs() * len(sv) < 1e-3
                    && (a.1[0] - b.1[0]).abs() < 1.0
            };
            let mut open: Vec<usize> = Vec::new();
            for i in 0..w.len() {
                if let Some(k) = open.iter().position(|&o| same(&from[o], &from[i])) {
                    loops.push(open.split_off(k).into_iter().map(|j| w[j]).collect());
                }
                open.push(i);
            }
            loops.push(open.into_iter().map(|j| w[j]).collect());
        }
        // A slit's two sides, or a pole's line alone, are no loops of their own.
        if loops.len() == wires.len() && loops.len() < 2 || loops.iter().any(|w| w.iter().all(|u| self.b.edges[u.0].curve.is_none())) {
            return None;
        }
        let areas: Vec<f64> = loops.iter().map(|w| self.wire_area(f, w)).collect();
        let most = areas.iter().fold(0.0f64, |a, b| a.max(b.abs()));
        if areas.iter().any(|a| a.abs() <= 1e-9 * most) || areas.iter().filter(|a| **a > 0.0).count() < 2 {
            return None;
        }
        self.regions(f, loops).ok()
    }

    /// Outer loops with the holes in them.
    pub(super) fn regions(&mut self, f: usize, wires: Vec<Wire>) -> R<Vec<Vec<Wire>>> {
        let per = [self.b.faces[f].surf.uperiod(), self.b.faces[f].surf.vperiod()];
        let mut outer: Vec<(Vec<P2>, Vec<Wire>)> = Vec::new();
        let mut holes: Vec<(Vec<P2>, Wire)> = Vec::new();
        for w in wires {
            if self.wire_area(f, &w) > 0.0 {
                outer.push((self.outline(f, &w), vec![w]));
            } else {
                holes.push((self.outline(f, &w), w));
            }
        }
        if outer.is_empty() {
            return Err(no(7));
        }
        for (line, w) in holes {
            let p = line[0];
            let home = if outer.len() == 1 { Some(0) } else {
                outer.iter().position(|(o, _)| {
                    let mid = [0, 1].map(|d| 0.5 * (o.iter().map(|q| q[d]).fold(f64::INFINITY, f64::min) + o.iter().map(|q| q[d]).fold(f64::NEG_INFINITY, f64::max)));
                    let q = [0, 1].map(|d| p[d] + per_shift(mid[d] - p[d], per[d]));
                    within(o, q)
                })
            };
            outer[home.ok_or(NO)?].1.push(w);
        }
        Ok(outer.into_iter().map(|x| x.1).collect())
    }

    fn outline(&mut self, f: usize, w: &Wire) -> Vec<P2> {
        let (sh, _, _) = self.chain(f, w);
        // A ring may be narrow beside its size.
        const STEPS: usize = 512;
        let mut out = Vec::new();
        for (k, &(e, fw)) in w.iter().enumerate() {
            let pc = self.base_pc(e, f).0.clone();
            let ed = &self.b.edges[e];
            out.extend((0..STEPS).map(|i| {
                let x = i as f64 / STEPS as f64;
                let p = pc.at(if fw { ed.t0 + (ed.t1 - ed.t0) * x } else { ed.t1 - (ed.t1 - ed.t0) * x });
                [p[0] + sh[k][0], p[1] + sh[k][1]]
            }));
        }
        out
    }

    /// Gives face f the first region, and a new face in the same shell every other.
    pub(super) fn take_regions(&mut self, f: usize, regions: Vec<Vec<Wire>>) -> R<()> {
        for (k, ws) in regions.into_iter().enumerate() {
            if k == 0 {
                self.b.faces[f].wires = ws.into();
                continue;
            }
            let copy = GFace { wires: Vec::new().into(), ..self.b.faces[f].clone() };
            self.b.faces.push(copy);
            let g = self.b.faces.len() - 1;
            let shell = self.b.shells.iter().position(|s| s.contains(&f)).ok_or("STEP: face without shell")?;
            self.b.shells[shell].push(g);
            for &(e, _) in ws.iter().flatten() {
                let pc = self.base_pc(e, f).clone();
                self.pcs.insert((e, g), pc);
            }
            self.b.faces[g].wires = ws.into();
        }
        Ok(())
    }
}

fn debug_apart() -> bool {
    std::env::var_os("BZK_DEBUG_APART").is_some()
}

fn within(o: &[P2], q: P2) -> bool {
    let mut odd = false;
    for i in 0..o.len() {
        let (a, b) = (o[i], o[(i + 1) % o.len()]);
        if (a[1] > q[1]) != (b[1] > q[1]) && q[0] < a[0] + (q[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]) {
            odd = !odd;
        }
    }
    odd
}
