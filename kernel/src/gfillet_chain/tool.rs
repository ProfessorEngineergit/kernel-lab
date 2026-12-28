//! What a run whose section changes takes away, as a body to cut with (for `gfillet_cut.rs`): the
//! blends, the faces from their contacts to the edges, and the sections at both ends. It goes on
//! beyond them, as the faces' surfaces do; so a wall there needs no special care. Where the run
//! changes faces, the blends hand over at the smooth edge between those (`Ctx::settle`).

use super::free::Free;
use super::*;
use crate::gbrep::{GEdge, GFace, GVert};

/// A run's blend, its joints settled, ready to be made into a body of any length.
#[derive(Clone)]
pub(crate) struct Changing {
    run: Vec<Seg>,
    closed: bool,
    /// The faces beside each segment and which way they look (+1: their normals out of the solid), and the
    /// edges on them that part one segment's from the next one's.
    host: Vec<[(Surface, f64); 2]>,
    side: Vec<[Option<Curve>; 2]>,
    /// The vertices between the segments, from the start of the first one.
    at: Vec<P3>,
    tol: f64,
}

/// One segment as it goes into the body: everything runs forwards.
struct Part {
    contact: [(Curve, f64, f64); 2],
    /// None for a piece that has no edge of its own.
    rim: Option<(Curve, f64, f64)>,
    surf: Surface,
    rev: bool,
    /// The sections at both ends.
    ends: [Section; 2],
}

/// A place between two segments, or an end: the edges there.
#[derive(Clone, Copy, Default)]
struct Station {
    e: usize,
    p: [usize; 2],
    arc: usize,
    side: [usize; 2],
}

impl Ctx {
    /// The body of a run some of whose sections change.
    pub(super) fn changing(&self, run: &[Seg], closed: bool) -> R<Changing> {
        let g = &self.g;
        let mut run = run.to_vec();
        for s in &mut run {
            if s.taper.is_some() || s.fade.is_some() || s.rim.is_some() || s.mitre != [false; 2] {
                return Err("a run of another kind".into());
            }
            if s.sweep.take().is_some() {
                s.bent = true;
            }
        }
        let run = self.settle(run, closed)?;
        if run.iter().any(|s| s.still || (s.sweep.is_some() && s.free.is_none())) {
            return Err("a ball that stands still".into());
        }
        let live = live_edges(g);
        let mut side = Vec::new();
        for (k, s) in run.iter().enumerate() {
            let mut at = [None, None];
            if k > 0 || closed {
                let o = &run[if k > 0 { k - 1 } else { run.len() - 1 }];
                for i in 0..2 {
                    if o.f[i] != s.f[i] {
                        let x = Self::side_edge(g, &live, s.v[0], o.f[i], s.f[i])?;
                        at[i] = Some(crate::gextend::curve(g.edges[x].curve.as_ref().ok_or("a side edge without a curve")?, self.size));
                    }
                }
            }
            side.push(at);
        }
        let host: Vec<[(Surface, f64); 2]> = run.iter().map(|s| s.f.map(|f| (g.faces[f].surf.clone(), if g.faces[f].rev { -1.0 } else { 1.0 }))).collect();
        // A freeform face of the solid and its continuation are not known as one surface.
        if host.iter().flatten().any(|h| crate::gxsect::implicit(&h.0, [0.0; 3]).is_none()) {
            return Err("a changing section beside a freeform face".into());
        }
        let at = run.iter().map(|s| g.verts[s.v[0]].p).collect();
        Ok(Changing { run, closed, host, side, at, tol: 0.1 * self.tol })
    }
}

impl Changing {
    /// How far the contacts lie from the edges at most.
    pub(super) fn reach(&self) -> f64 {
        self.run.iter().map(|s| s.free.as_ref().map_or_else(|| (0..2).map(|i| { let q = s.contact(i); q[0].hypot(q[1]) }).fold(0.0, f64::max), |f| f.reach())).fold(0.0, f64::max)
    }

    /// The segments with a changing section, by their edges.
    pub(super) fn free(&self, e: usize) -> Vec<Box<Free>> {
        self.run.iter().filter(|s| s.e == e).filter_map(|s| s.free.clone()).collect()
    }

    /// The contacts as curves.
    pub(crate) fn contacts(&self) -> R<Vec<[Curve; 2]>> {
        Ok(self.parts([0.0; 2])?.into_iter().map(|p| p.contact.map(|c| c.0)).collect())
    }

    /// The segments, those at open ends going on beyond them by the lengths `on`.
    fn parts(&self, on: [f64; 2]) -> R<Vec<Part>> {
        let n = self.run.len();
        let none = "no section at an end";
        let mut out = Vec::new();
        for (k, s) in self.run.iter().enumerate() {
            let on = [(!self.closed && k == 0).then_some(on[0]), (!self.closed && k + 1 == n).then_some(on[1])];
            if let Some(f) = &s.free {
                let f = f.longer(on)?;
                let w = f.sweep(self.tol, [&[], &[]])?;
                let ends = [f.section(f.t[0]).ok_or(none)?, f.section(f.t[1]).ok_or(none)?];
                let x = [0, 1].map(|k| if on[k].is_some() { ends[k].x } else { f.own()[k] });
                let rim = if s.part { None } else { Some(f.rim_curve(x, self.tol)?) };
                let contact = [0, 1].map(|i| (w.lines[i].clone(), w.t[0], w.t[1]));
                out.push(Part { contact, rim, surf: w.surf, rev: w.rev, ends });
                continue;
            }
            let a = [s.span[0] - on[0].unwrap_or(0.0), s.span[1] + on[1].unwrap_or(0.0)];
            if !(a[1] - a[0] > 1e-3 * s.t) {
                return Err("a segment without length".into());
            }
            let line = |q: P2, a: [f64; 2]| -> R<(Curve, f64, f64)> {
                Ok(match &s.path {
                    Path::Line { d, .. } => (Curve::Line { p: s.point(0.0, q), d: *d }, a[0], a[1]),
                    Path::Arc { ax, r } => {
                        if a[1] - a[0] > (TAU - 0.05) * r {
                            return Err("an arc goes on over its own start".into());
                        }
                        if !(r + q[0] > 1e-6 * r) {
                            return Err("the ring reaches its axis".into());
                        }
                        (Curve::Circle { ax: Ax { o: madd(ax.o, ax.z, q[1]), ..*ax }, r: r + q[0] }, a[0] / r, a[1] / r)
                    }
                })
            };
            let ends = a.map(|a| Section { p: [0, 1].map(|i| s.point(a, s.contact(i))), e: s.point(a, [0.0; 2]), x: a, round: s.fillet.then(|| (s.point(a, s.c), s.size)), d: s.dir_at(a) });
            let (surf, rev, _) = s.surface()?;
            let x = [0, 1].map(|k| if on[k].is_some() { a[k] } else { [0.0, s.len][k] });
            out.push(Part { contact: [line(s.contact(0), a)?, line(s.contact(1), a)?], rim: if s.part { None } else { Some(line([0.0; 2], x)?) }, surf, rev, ends });
        }
        Ok(out)
    }

    /// The body, going on beyond the run's open ends by the lengths `on`, its ends marked.
    pub(crate) fn body(&self, on: [f64; 2], caps: [u32; 2]) -> R<GBrep> {
        let parts = self.parts(on)?;
        let n = parts.len();
        let tol = self.tol;
        let mut g = GBrep::default();
        let vert = |g: &mut GBrep, p: P3| {
            g.verts.push(GVert { p, tol });
            g.verts.len() - 1
        };
        let edge = |g: &mut GBrep, (c, t0, t1): (Curve, f64, f64), v0: usize, v1: usize| -> R<usize> {
            let off = dist(c.at(t0), g.verts[v0].p).max(dist(c.at(t1), g.verts[v1].p));
            if !(off < 1e3 * tol) {
                return Err(format!("a changing section's body: a {} {off:e} off its corners", kind_c(&c)));
            }
            for v in [v0, v1] {
                g.verts[v].tol = g.verts[v].tol.max(1.01 * off);
            }
            g.edges.push(GEdge { curve: Some(c), t0, t1, v0, v1, tol: tol.max(1.01 * off), pcs: Vec::new().into() });
            Ok(g.edges.len() - 1)
        };
        let mut st: Vec<Station> = Vec::new();
        for k in 0..if self.closed { n } else { n + 1 } {
            // Between the segments o and k, or at an end.
            let (part, end) = if k < n { (&parts[k], 0) } else { (&parts[n - 1], 1) };
            let open = !self.closed && (k == 0 || k == n);
            let s = &part.ends[end];
            // The two blends' contacts there.
            if !open {
                let o = &parts[(k + n - 1) % n].ends[1];
                let gap = (0..2).map(|i| dist(o.p[i], s.p[i])).fold(0.0, f64::max);
                if !(gap < 1e2 * tol) {
                    if dbg_on() {
                        eprintln!("a joint of a changing body {gap:e} apart: {:?} and {:?}", o.p, s.p);
                    }
                    return Err("two pieces with different sections".into());
                }
            }
            let e = if open { s.e } else { self.at[k] };
            let mut x = Station { e: vert(&mut g, e), p: s.p.map(|p| vert(&mut g, p)), ..Default::default() };
            x.arc = edge(&mut g, s.arc(), x.p[0], x.p[1])?;
            for i in 0..2 {
                let c = match (open, self.side.get(k).and_then(|c| c[i].as_ref())) {
                    (false, Some(c)) => along(c, e, s.p[i], tol)?,
                    _ => across(&self.host[k.min(n - 1)][i].0, e, s.p[i], open.then_some(s.d), tol)?,
                };
                // From the edge to the contact.
                x.side[i] = edge(&mut g, c, x.e, x.p[i])?;
            }
            st.push(x);
        }
        let face = |g: &mut GBrep, surf: Surface, rev: bool, mut wire: Vec<(usize, bool)>, tag: u32| {
            if rev {
                wire.reverse();
                wire.iter_mut().for_each(|u| u.1 = !u.1);
            }
            g.faces.push(GFace { surf, rev, wires: vec![wire].into(), tol, tag });
        };
        for (k, p) in parts.iter().enumerate() {
            let (a, b) = (st[k], st[(k + 1) % st.len()]);
            let mut contact = [0; 2];
            for i in 0..2 {
                contact[i] = edge(&mut g, p.contact[i].clone(), a.p[i], b.p[i])?;
            }
            let (mut l, mut r) = (Vec::new(), Vec::new());
            if let Some(c) = &p.rim {
                let rim = edge(&mut g, c.clone(), a.e, b.e)?;
                l.push((rim, true));
                r.push((rim, false));
            } else if a.e != b.e {
                // Both stations are at the one vertex.
                for ed in &mut g.edges {
                    for v in [&mut ed.v0, &mut ed.v1] {
                        *v = if *v == b.e { a.e } else { *v };
                    }
                }
                st.iter_mut().for_each(|s| if s.e == b.e { s.e = a.e });
            }
            l.extend([(b.side[0], true), (contact[0], false), (a.side[0], false)]);
            r.extend([(a.side[1], true), (contact[1], true), (b.side[1], false)]);
            for (i, w) in [l, r].into_iter().enumerate() {
                let (s, out) = &self.host[k][i];
                face(&mut g, s.clone(), *out < 0.0, w, 0);
            }
            face(&mut g, p.surf.clone(), !p.rev, vec![(contact[0], true), (b.arc, true), (contact[1], false), (a.arc, false)], 0);
        }
        if !self.closed {
            for (k, s, x) in [(0, &parts[0].ends[0], st[0]), (1, &parts[n - 1].ends[1], st[n])] {
                let d = if k == 0 { mul(s.d, -1.0) } else { s.d };
                let wire = if k == 0 { vec![(x.arc, true), (x.side[1], false), (x.side[0], true)] } else { vec![(x.arc, false), (x.side[0], false), (x.side[1], true)] };
                face(&mut g, Surface::Plane(Ax::new(s.e, d, None)), false, wire, caps[k]);
            }
        }
        for f in 0..g.faces.len() {
            put_pcurves(&mut g, f, tol)?;
        }
        crate::gfillet::compact(&mut g);
        let size = { let (lo, hi) = crate::gprim::bbox(&g); dist(lo, hi) };
        crate::gbool::assemble(&mut g, 1e-3 * size)?;
        let vol = crate::gmass::volume(&g).or_else(|| crate::gmass::volume_estimate(&g, parts[0].ends[0].e));
        if g.solids.len() != 1 || vol.is_some_and(|v| !(v > 0.0)) {
            if dbg_on() {
                eprintln!("a changing body: {} solids, volume {vol:?}", g.solids.len());
            }
            return Err("a changing section's body does not close".into());
        }
        Ok(g)
    }
}

pub(super) fn line(a: P3, b: P3) -> (Curve, f64, f64) {
    let l = dist(a, b);
    (Curve::Line { p: a, d: mul(sub(b, a), 1.0 / l) }, 0.0, l)
}

/// The part of a curve from a to b, forwards.
fn along(c: &Curve, a: P3, b: P3, tol: f64) -> R<(Curve, f64, f64)> {
    if let Curve::Line { .. } = c {
        return Ok(line(a, b));
    }
    let t0 = c.project(a, None);
    let mut t1 = c.project(b, Some(t0));
    if let Some(w) = c.period() {
        t1 += w * ((t0 - t1) / w).round();
    }
    if t1 > t0 {
        return Ok((c.clone(), t0, t1));
    }
    crate::gfillet_sweep::through(&|x| c.at(t0 + (t1 - t0) * x), tol)
}

/// A curve on a surface from a to b, in the plane through them with normal d, or in the one that holds the
/// surface's normal.
fn across(s: &Surface, a: P3, b: P3, d: Option<P3>, tol: f64) -> R<(Curve, f64, f64)> {
    if matches!(s, Surface::Plane(_)) {
        return Ok(line(a, b));
    }
    let w = unit(sub(b, a));
    let uv = s.invert(mul(add(a, b), 0.5), None);
    let d = d.unwrap_or_else(|| unit(cross(s.normal(uv[0], uv[1]), w)));
    let size = dist(a, b);
    let on = |y: f64| -> Option<P3> {
        if y == 0.0 || y == 1.0 {
            return Some(if y == 0.0 { a } else { b });
        }
        let o = madd(a, sub(b, a), y);
        let (mut q, mut uv) = (o, uv);
        for k in 0..40 {
            uv = s.invert(q, Some(uv));
            let n = unit(s.normal(uv[0], uv[1]));
            let r = sub(q, o);
            let c = super::free::solve3([n, d, w], [-dot(sub(q, s.at(uv[0], uv[1])), n), -dot(r, d), -dot(r, w)])?;
            q = add(q, c);
            if len(c) < 1e-14 * (1.0 + len(q)) || (k > 6 && len(c) < 1e-10 * size) {
                return Some(q);
            }
        }
        None
    };
    crate::gfillet_sweep::through(&|y| on(y).unwrap_or([f64::NAN; 3]), tol)
}

/// The parameter curves of a face's only wire, in one piece round it.
fn put_pcurves(g: &mut GBrep, f: usize, tol: f64) -> R<()> {
    let surf = g.faces[f].surf.clone();
    let wire = g.faces[f].wires[0].clone();
    let mut near: Option<P2> = None;
    for (e, fw) in wire {
        let ed = &g.edges[e];
        let c = ed.curve.as_ref().unwrap();
        let from = if fw { ed.t0 } else { ed.t1 };
        let q = surf.invert(c.at(from), near);
        let at = near.map_or(q, |n| near_period(&surf, q, n));
        // Backwards: the curve's start on the same turn as its end.
        let start = if fw { at } else { (0..16).rev().fold(at, |n, k| near_period(&surf, surf.invert(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0), Some(n)), n)) };
        let (pc, dev) = pcurve(c, ed.t0, ed.t1, &surf, 0.1 * tol, Some(start));
        if !(dev < 10.0 * tol) {
            if dbg_on() {
                eprintln!("  face {f} {} edge {e} {} over {:?} fw {fw}, start {start:?} ends {:?} {:?}", kind_s(&surf), kind_c(c), [ed.t0, ed.t1], c.at(ed.t0), c.at(ed.t1));
            }
            return Err(format!("a changing section's body: an edge {dev:e} off its face"));
        }
        near = Some(pc.at(if fw { ed.t1 } else { ed.t0 }));
        let ed = &mut g.edges[e];
        ed.tol = ed.tol.max(1.01 * dev);
        ed.pcs.push((f, pc, None));
    }
    Ok(())
}

/// The section of a blend: its contacts, the round's circle, the way through.
pub(super) struct Section {
    pub(super) p: [P3; 2],
    /// The edge's point and its parameter.
    pub(super) e: P3,
    pub(super) x: f64,
    pub(super) round: Option<(P3, f64)>,
    pub(super) d: P3,
}

impl Section {
    /// The blend's own part of it, from the first contact to the second.
    fn arc(&self) -> (Curve, f64, f64) {
        let Some((m, q)) = self.round else { return line(self.p[0], self.p[1]) };
        let ax = Ax::new(m, self.d, Some(unit(sub(self.p[0], m))));
        let to = sub(self.p[1], m);
        let a = dot(to, ax.y).atan2(dot(to, ax.x));
        let (ax, a) = if a < 0.0 { (Ax { z: mul(ax.z, -1.0), y: mul(ax.y, -1.0), ..ax }, -a) } else { (ax, a) };
        (Curve::Circle { ax, r: q }, 0.0, a)
    }
}
