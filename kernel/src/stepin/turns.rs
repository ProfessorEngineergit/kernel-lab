//! Faces that wind around their surface more than once: the crest and root of a thread are one
//! strip of a cylinder or cone between two helices, many turns long. Its boundary is simple only
//! on the unrolled surface, and everything downstream expects a face to fit in one period. Such a
//! strip is cut along rulings (iso-lines at fixed u) into pieces shorter than a turn. The cuts lie
//! on the surface itself, so the point set of the solid does not change.

use super::*;

pub(super) fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_TURN_SPLIT").is_none())
}

pub(super) const TOO_LONG: &str = "STEP: a face winds more than once round its surface";

/// Cutting open faces of any kind that reach further than one turn, not only simple strips.
pub(super) fn wide_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_WIDE_CUT").is_none())
}

fn too_long(f: usize, at: usize) -> String {
    if std::env::var_os("BZK_DEBUG").is_some() {
        eprintln!("winds: face {f} not cut into turns, at check {at}");
    }
    TOO_LONG.into()
}

/// Whether a spline surface that is c in truth goes round it more than once: a thread's crest.
pub(super) fn more_than_one(s: &Surface, c: &Surface) -> bool {
    let (Surface::Nurbs(n), Some(per)) = (s, c.uperiod()) else { return false };
    if !on() {
        return false;
    }
    let ((u0, u1), (v0, v1)) = (n.ku.domain(), n.kv.domain());
    // Along both parameters, in steps well below half a turn.
    let walk = |at: &dyn Fn(f64) -> P2, k: usize| {
        let mut last = c.invert(s.at(at(0.0)[0], at(0.0)[1]), None);
        let (first, steps) = (last[0], 8 * k.max(1));
        for i in 1..=steps {
            let q = at(i as f64 / steps as f64);
            last = c.invert(s.at(q[0], q[1]), Some(last));
        }
        (last[0] - first).abs() > per * (1.0 + 1e-6)
    };
    let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
    walk(&|x| [u0 + (u1 - u0) * x, vm], n.ku.k.len()) || walk(&|x| [um, v0 + (v1 - v0) * x], n.kv.k.len())
}

/// The pieces of a fitted parameter curve that cover [t0, t1].
fn slice(pc: &PCurve, t0: f64, t1: f64) -> PCurve {
    let PCurve::Spline { knots, poles } = pc else { return pc.clone() };
    let n = knots.len() - 1;
    let a = (0..n).rev().find(|&k| knots[k] <= t0).unwrap_or(0);
    let b = (a + 1..=n).find(|&k| knots[k] >= t1).unwrap_or(n);
    PCurve::Spline { knots: knots[a..=b].to_vec().into(), poles: poles[3 * a..=3 * b].to_vec().into() }
}

/// A place where the boundary crosses a cut: the use starting there, the height, and whether the
/// boundary goes on in the direction of growing u.
struct Crossing {
    at: usize,
    v: f64,
    right: bool,
}

impl Imp<'_> {
    /// Splits edge e at t like `split_edge`, and hands the parameter curves already known on its
    /// faces on to both parts.
    fn split_keeping(&mut self, e: usize, t: f64) -> usize {
        let faces: Vec<usize> = (0..self.b.faces.len()).filter(|&f| self.b.faces[f].wires.iter().flatten().any(|u| u.0 == e)).collect();
        let (t0, t1) = (self.b.edges[e].t0, self.b.edges[e].t1);
        let known: Vec<(usize, PCurve, f64)> = faces.iter().map(|&f| {
            let (pc, dev) = self.base_pc(e, f).clone();
            (f, pc, dev)
        }).collect();
        let e2 = self.split_edge(e, t, &mut Vec::new());
        let vn = self.b.edges[e].v1;
        for (f, pc, dev) in known {
            if dev.is_finite() {
                self.vuv.insert((f, vn), pc.at(t));
            }
            self.pcs.insert((e, f), (slice(&pc, t0, t), dev));
            self.pcs.insert((e2, f), (slice(&pc, t, t1), dev));
        }
        e2
    }

    /// The direction in which a loop of the face reaches further than one period, and the period.
    pub(super) fn wider(&mut self, f: usize, wires: &[Vec<(usize, bool)>]) -> Option<(usize, f64)> {
        let per = [self.b.faces[f].surf.uperiod(), self.b.faces[f].surf.vperiod()];
        (0..2).find_map(|d| {
            let p = per[d]?;
            wires.iter().any(|w| { let (lo, hi) = self.wire_range(f, w, d, 32); hi - lo > p * (1.0 + 1e-6) }).then_some((d, p))
        })
    }

    /// Cuts a face whose loops do not wind, but reach further than one period, along one line across.
    fn cut_wide(&mut self, f: usize) -> R<()> {
        let mut wires = self.b.faces[f].wires.to_vec();
        let mut strip = None;
        for _ in 0..2 {
            let Some((dir, p)) = self.wider(f, &wires) else { break };
            let c;
            (wires, c) = self.cut_along(f, wires, dir, p, strip, &[])?;
            strip = Some(c);
        }
        let regions = self.regions(f, wires)?;
        self.take_regions(f, regions)
    }

    /// Cuts face f into pieces of less than one turn, if it is longer.
    pub(super) fn split_turns(&mut self, f: usize) -> R<()> {
        if self.wide {
            let wires = self.b.faces[f].wires.clone();
            if (wires.len() > 1 || !matches!(self.b.faces[f].surf, Surface::Cyl(..) | Surface::Cone(..))) && self.wider(f, &wires).is_some() {
                return self.cut_wide(f);
            }
        }
        let surf = self.b.faces[f].surf.clone();
        if !matches!(surf, Surface::Cyl(..) | Surface::Cone(..) | Surface::Revolution(..)) {
            return Ok(());
        }
        let Some(per) = surf.uperiod() else { return Ok(()) };
        let wires = self.b.faces[f].wires.clone();
        let ranges: Vec<(f64, f64)> = wires.iter().map(|w| self.wire_range(f, w, 0, 4)).collect();
        if !ranges.iter().any(|r| r.1 - r.0 > per * (1.0 + 1e-6)) {
            return Ok(());
        }
        // Where a hole belongs along the strip is ambiguous by whole turns: not handled.
        let [wire] = wires.as_slice() else { return Err(too_long(f, 1)) };
        let gap = self.chain(f, wire).2;
        if gap > 1e-4 {
            // Its ends miss each other: the file's error, not the turns'.
            self.tell_chain(f, wire);
            return Err(format!("STEP: wire not closed in parameter space ({gap:e})"));
        }
        let (lo, hi) = self.wire_range(f, wire, 0, 32);
        let (sh, _, _) = self.chain(f, wire);
        // The boundary's u at samples, and the u no cut may come near: vertices, and turning
        // points, where a cut would touch the boundary instead of crossing it.
        let mut tracks: Vec<Vec<(f64, f64)>> = Vec::new();
        let mut blocked: Vec<f64> = Vec::new();
        for (k, &(e, _)) in wire.iter().enumerate() {
            let ed = self.b.edges[e].clone();
            let pc = self.base_pc(e, f).0.clone();
            let n = (4.0 * match &pc { PCurve::Spline { knots, .. } => knots.len() as f64, _ => 16.0 }).max(64.0) as usize;
            let tr: Vec<(f64, f64)> = (0..=n).map(|i| {
                let t = if i == n { ed.t1 } else { ed.t0 + (ed.t1 - ed.t0) * i as f64 / n as f64 };
                (t, pc.at(t)[0] + sh[k][0])
            }).collect();
            blocked.push(tr[0].1);
            blocked.push(tr[n].1);
            blocked.extend(tr.windows(3).filter(|w| (w[1].1 - w[0].1) * (w[2].1 - w[1].1) <= 0.0).map(|w| w[1].1));
            tracks.push(tr);
        }
        let parts = ((hi - lo) / (0.9 * per)).floor() as usize + 1;
        if parts > 2000 {
            return Err(too_long(f, 3));
        }
        let step = (hi - lo) / parts as f64;
        let mut cuts: Vec<f64> = Vec::new();
        for k in 1..parts {
            let c = (-10..=10).map(|j| lo + step * (k as f64 + 0.005 * j as f64)).map(|c| {
                (blocked.iter().map(|b| (b - c).abs()).fold(f64::INFINITY, f64::min), c)
            }).fold((0.0, 0.0), |a, b| if b.0 > a.0 { b } else { a });
            if !(c.0 > 1e-4 * per) {
                return Err(too_long(f, 4));
            }
            cuts.push(c.1);
        }
        // Split the boundary at the cuts, the last place on each edge first: the edge keeps its
        // number and the part before the new vertex.
        for (k, &(e, _)) in wire.iter().enumerate() {
            let pc = self.base_pc(e, f).0.clone();
            let mut ts: Vec<f64> = Vec::new();
            for s in tracks[k].windows(2) {
                for &c in &cuts {
                    if (s[0].1 < c) == (s[1].1 < c) {
                        continue;
                    }
                    let (mut a, mut b) = (s[0].0, s[1].0);
                    for _ in 0..80 {
                        let m = 0.5 * (a + b);
                        if (pc.at(m)[0] + sh[k][0] < c) == (s[0].1 < c) { a = m } else { b = m }
                    }
                    ts.push(0.5 * (a + b));
                }
            }
            if !ts.is_empty() && wire.iter().filter(|u| u.0 == e).count() > 1 {
                return Err(too_long(f, 5));
            }
            ts.sort_by(f64::total_cmp);
            for &t in ts.iter().rev() {
                self.split_keeping(e, t);
            }
        }
        // The crossings on every cut, from below: the boundary has the face on its left, so it
        // crosses to the right below a stretch of the face and to the left above it.
        let wire = self.b.faces[f].wires[0].clone();
        let n = wire.len();
        let (sh, _, _) = self.chain(f, &wire);
        let place: Vec<(P2, P2, f64)> = wire.iter().enumerate().map(|(k, &(e, fw))| {
            let pc = self.base_pc(e, f).0.clone();
            let ed = &self.b.edges[e];
            let (a, b) = ends(&pc, ed, fw);
            let mid = pc.at(0.5 * (ed.t0 + ed.t1))[0] + sh[k][0];
            ([a[0] + sh[k][0], a[1] + sh[k][1]], [b[0] + sh[k][0], b[1] + sh[k][1]], mid)
        }).collect();
        let mut on: Vec<Vec<Crossing>> = cuts.iter().map(|_| Vec::new()).collect();
        for i in 0..n {
            let a = place[i].0;
            if let Some(j) = cuts.iter().position(|c| (a[0] - c).abs() < 1e-7 * per) {
                let before = place[(i + n - 1) % n].2;
                if (before < cuts[j]) == (place[i].2 < cuts[j]) {
                    return Err(too_long(f, 6));
                }
                on[j].push(Crossing { at: i, v: a[1], right: place[i].2 > cuts[j] });
            }
        }
        let start = |me: &Self, i: usize| -> usize {
            let (e, fw) = wire[i];
            if fw { me.b.edges[e].v0 } else { me.b.edges[e].v1 }
        };
        // What follows each use: the next one, or at a cut the ruling to the other crossing.
        let mut next: Vec<(Option<(usize, bool)>, usize)> = (0..n).map(|i| (None, (i + 1) % n)).collect();
        let mut rulings: Vec<(usize, f64)> = Vec::new();
        for (j, xs) in on.iter_mut().enumerate() {
            xs.sort_by(|a, b| a.v.total_cmp(&b.v));
            if xs.is_empty() || xs.len() % 2 != 0 {
                return Err(too_long(f, 7));
            }
            for p in xs.chunks(2) {
                if !p[0].right || p[1].right || !(p[1].v > p[0].v) {
                    return Err(too_long(f, 8));
                }
                let curve = iso(&surf, 0, cuts[j]).ok_or(TOO_LONG)?;
                let (v0, v1) = (start(self, p[0].at), start(self, p[1].at));
                let gap = dist(curve.at(p[0].v), self.b.verts[v0].p).max(dist(curve.at(p[1].v), self.b.verts[v1].p));
                self.b.edges.push(GEdge { curve: Some(curve), t0: p[0].v, t1: p[1].v, v0, v1, tol: gap.max(1e-7), pcs: Vec::new().into() });
                let r = self.b.edges.len() - 1;
                rulings.push((r, cuts[j]));
                next[(p[0].at + n - 1) % n] = (Some((r, true)), p[1].at);
                next[(p[1].at + n - 1) % n] = (Some((r, false)), p[0].at);
            }
        }
        let mut seen = vec![false; n];
        let mut loops: Vec<Vec<(usize, bool)>> = Vec::new();
        for i0 in 0..n {
            let mut w = Vec::new();
            let mut i = i0;
            while !seen[i] {
                seen[i] = true;
                w.push(wire[i]);
                if let Some(r) = next[i].0 {
                    w.push(r);
                }
                i = next[i].1;
            }
            if !w.is_empty() {
                if i != i0 {
                    return Err(too_long(f, 9));
                }
                loops.push(w);
            }
        }
        let shell = self.b.shells.iter().position(|s| s.contains(&f)).ok_or("STEP: face without shell")?;
        for (k, w) in loops.into_iter().enumerate() {
            let g = if k == 0 { f } else {
                let copy = GFace { wires: Vec::new().into(), ..self.b.faces[f].clone() };
                self.b.faces.push(copy);
                let g = self.b.faces.len() - 1;
                self.b.shells[shell].push(g);
                g
            };
            for &(e, _) in &w {
                let pc = match rulings.iter().find(|r| r.0 == e) {
                    Some(&(_, c)) => (PCurve::Line { o: [c, 0.0], d: [0.0, 1.0] }, 0.0),
                    None => self.base_pc(e, f).clone(),
                };
                self.pcs.insert((e, g), pc);
            }
            self.b.faces[g].wires = vec![w].into();
            // Turns apart on the strip, two places of its boundary may be one on the surface.
            let wires = self.b.faces[g].wires.clone();
            if let Some(regions) = if wide_on() { self.apart(g, &wires) } else { None } {
                self.take_regions(g, regions)?;
            }
        }
        Ok(())
    }
}
