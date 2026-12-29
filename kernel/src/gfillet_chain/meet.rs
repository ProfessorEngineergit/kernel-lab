//! Blended edges that meet at a sharp vertex.
//!
//! - Two, the third edge there sharp: a mitre. Both blends touch the common face T, where their
//!   contact lines meet; from there they are cut by one another, down to the first blend's contact
//!   with its other face A. If the second one ends further down the third edge, it goes on alone,
//!   cut by A. The two runs are joined into one, with the mitre as a joint.
//! - All three, between planes: the ball stands still and leaves a triangle of a sphere, a chamfer
//!   a flat one. Each run ends on a side of it.

use super::*;
use crate::gfillet_chain::over::root;

/// A vertex where three blends or more end.
#[derive(Clone)]
pub(super) struct Corner {
    pub(super) v: usize,
    /// The contact point in each face: a new vertex.
    pub(super) at: Vec<(usize, usize)>,
    /// The ball's centre.
    c: Option<P3>,
    /// Sides made so far.
    sides: Vec<usize>,
}

/// Joints of the runs' ends with one another (off: BZK_NO_BLEND_MEET).
fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_MEET").is_none())
}

/// Whether runs that meet are followed to their end even where the direct construction can blend the
/// picked edges alone (off: BZK_NO_BLEND_MEET_FIRST). It is what runs that do not meet do, and OCCT.
pub(super) fn first() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_MEET_FIRST").is_none())
}

const APART: &str = "blend: neighbouring blends do not meet at a corner";

impl Ctx {
    /// The run through e0, taken on over mitres at its ends to other runs of the `blended` edges.
    pub(super) fn whole(&self, e0: usize, picks: &[usize], blended: &[usize]) -> R<(Vec<Seg>, bool)> {
        let (mut run, closed) = self.run(e0, picks)?;
        if closed || !on() {
            return Ok((run, closed));
        }
        let live = live_edges(&self.g);
        for end in [1, 0] {
            loop {
                let l = if end == 1 { run.last().unwrap() } else { &run[0] };
                let v = l.v[end];
                let at = at_vertex(&self.g, &live, v);
                let next: Vec<usize> = at.iter().copied().filter(|x| *x != l.e && blended.contains(x)).collect();
                let &[x] = &next[..] else { break };
                if at.len() != 3 {
                    break;
                }
                let start = if end == 1 { &run[0] } else { run.last().unwrap() };
                if x == start.e && start.v[1 - end] == v && run.len() > 1 {
                    run[0].mitre[0] = true;
                    run.last_mut().unwrap().mitre[1] = true;
                    return Ok((run, true));
                }
                if run.iter().any(|s| s.e == x) {
                    return Err("blend: a run of edges meets itself".into());
                }
                let (mut more, _) = self.run(x, picks)?;
                let e = if end == 1 { 0 } else { more.len() - 1 };
                if more[e].e != x || more[e].v[1 - end] != v {
                    // The other way round.
                    more = more.iter().rev().map(|s| self.seg(s.e, s.v[1], s.picked).map(|q| Seg { mitre: [s.mitre[1], s.mitre[0]], ..q })).collect::<R<_>>()?;
                    self.give_legs(&mut more)?;
                }
                if end == 1 {
                    run.last_mut().unwrap().mitre[1] = true;
                    more[0].mitre[0] = true;
                    run.extend(more);
                } else {
                    run[0].mitre[0] = true;
                    more.last_mut().unwrap().mitre[1] = true;
                    more.extend(run);
                    run = more;
                }
            }
        }
        Ok((run, false))
    }

    /// Where contact line i of s, near its end, meets contact line j of q in their common flat face:
    /// the length along s.
    pub(super) fn contacts_meet(&self, s: &Seg, end: usize, i: usize, q: &Seg, j: usize) -> R<f64> {
        let f = |a: f64| q.across(j, q.coords(s.point(a, s.contact(i))).1);
        let mut a = end as f64 * s.len;
        let h = 1e-4 * s.size;
        for _ in 0..50 {
            let fa = f(a);
            if fa.abs() < 1e-13 * self.scale {
                break;
            }
            let k = (f(a + h) - f(a - h)) / (2.0 * h);
            // The slightest turn followed is 1e-5.
            if k.abs() < 1e-6 {
                return Err(APART.into());
            }
            a -= fa / k;
        }
        if f(a).abs() > 0.1 * self.tol || (a - end as f64 * s.len).abs() > 0.5 * s.len.max(4.0 * s.size) {
            return Err(APART.into());
        }
        Ok(a)
    }

    /// The curve in which the blends of s and q meet, from their common face (side t, point pt) down to
    /// pa, and how far it strays from them.
    pub(super) fn crease(&self, segs: [&Seg; 2], surfs: [&Surface; 2], t: usize, pt: P3, pa: P3) -> R<((Curve, f64, f64), f64)> {
        let [s, q] = segs;
        let straight = |s: &Seg| matches!(s.path, Path::Line { .. });
        let (curve, dev) = if !self.fillet && straight(s) && straight(q) {
            ((Curve::Line { p: pt, d: unit(sub(pa, pt)) }, 0.0, dist(pt, pa)), 0.0)
        } else if straight(s) && straight(q) {
            // In the plane that mirrors one blend's axis into the other's.
            let Surface::Cyl(ax, r) = surfs[0] else { return Err(APART.into()) };
            let z = unit(add(s.dir_at(0.0), q.dir_at(0.0)));
            let c = crate::gfillet::cyl_plane(ax, *r, &Ax::new(pt, z, None), pt, pa)?;
            let u0 = c.project(pt, None);
            let u1 = c.project(pa, Some(u0));
            let u1 = u1 + TAU * ((u0 - u1) / TAU).round();
            if !(u1 > u0) {
                return Err("blend: a mitre arc of unexpected span".into());
            }
            let on = |s: &Seg, p: P3| s.beyond(s.coords(p).1).abs();
            let mut dev = dist(c.at(u0), pt).max(dist(c.at(u1), pa));
            for j in 0..=8 {
                let p = c.at(u0 + (u1 - u0) * j as f64 / 8.0);
                dev = dev.max(on(s, p)).max(on(q, p));
            }
            ((c, u0, u1), dev)
        } else {
            // Ruling by ruling of a straight blend, if there is one.
            let m = usize::from(!straight(s));
            let (u, w) = (segs[m], surfs[1 - m]);
            let hint = w.invert(pt, None);
            let (c, u0, u1, dev, _) = self.cut(u, surfs[m], w, (t as f64, pt), (u.phi(u.coords(pa).1), pa), hint)?;
            ((c, u0, u1), dev)
        };
        if dev > 50.0 * self.tol {
            return Err(APART.into());
        }
        Ok((curve, dev))
    }

    /// The mitre between s and q, whose end 0 it is: the caps of both. Changes the third edge and
    /// the face the second cut lies in.
    pub(super) fn mitre(&mut self, s: &Seg, q: &Seg, surfs: [&Surface; 2]) -> R<[Cap; 2]> {
        if s.sweep.is_some() || q.sweep.is_some() {
            return Err("blend: a mitre at a rounded corner".into());
        }
        let v = s.v[1];
        let old = self.g.clone();
        let live = live_edges(&old);
        let t = (0..2).find(|&i| s.f[i] == q.f[i] && s.f[1 - i] != q.f[1 - i]).ok_or("blend: two blends at a vertex share no face")?;
        let o = 1 - t;
        let x = Self::side_edge(&old, &live, v, s.f[o], q.f[o])?;
        if !matches!(old.faces[s.f[t]].surf, Surface::Plane(_)) {
            return Err("blend: a mitre over a curved face".into());
        }
        // The common face's point.
        let at = [self.contacts_meet(s, 1, t, q, t)?, self.contacts_meet(q, 0, t, s, t)?];
        let pt = s.point(at[0], s.contact(t));
        if dist(pt, q.point(at[1], q.contact(t))) > 10.0 * self.tol {
            return Err(APART.into());
        }
        // Where either contact line reaches the third edge.
        let ed = &old.edges[x];
        let c = ed.curve.as_ref().ok_or("blend: a side edge has no curve")?;
        let t0 = if ed.v0 == v { ed.t0 } else { ed.t1 };
        let mut par = [0.0; 2];
        for (k, w) in [s, q].into_iter().enumerate() {
            par[k] = first_crossing(ed, v, w.t, &|p| w.across(o, w.coords(p).1), &|_| true).flatten().ok_or("blend: the blend runs past a side edge")?;
        }
        let p = par.map(|t| c.at(t));
        let one = dist(p[0], p[1]) < 10.0 * self.tol;
        // The blend that ends first, and the other.
        let k = usize::from((par[1] - t0).abs() < (par[0] - t0).abs());
        let segs = [s, q];
        let (a, b) = (segs[k], segs[1 - k]);
        let (mut pa, mut ea) = (p[k], a.coords(p[k]).0);
        if !one {
            // On a's contact line, into the solid as seen from the end of the third edge: there b's
            // surface comes up to the face.
            let g = |l: f64| b.beyond(b.coords(a.point(l, a.contact(o))).1);
            let back = if k == 0 { 1.0 } else { -1.0 };
            let reflex = (at[k] - (1 - k) as f64 * a.len) * back > 0.0;
            let dir = if reflex { back } else { -back };
            let l = root(&g, ea, dir, 4.0 * (a.t + b.t)).ok_or(APART)?;
            (ea, pa) = (l, a.point(l, a.contact(o)));
            let f = b.phi(b.coords(pa).1);
            if !(f > 1e-6 && f < 1.0 - 1e-6) {
                return Err(APART.into());
            }
        }
        let (curve, dev) = self.crease(segs, surfs, t, pt, pa)?;
        let vt = self.vert(pt, 0.0);
        let va = self.vert(pa, 0.0);
        let e = self.edge(curve, vt, va);
        self.g.edges[e].tol = self.tol.max(1.5 * dev);
        let edge_of = |ks: Vec<(usize, bool)>| if t == 0 { ks } else { ks.into_iter().rev().map(|(e, fw)| (e, !fw)).collect() };
        let place = |va: usize, a: f64, at: f64| if t == 0 { ([vt, va], [at, a]) } else { ([va, vt], [a, at]) };
        let cap = |(v, a): ([usize; 2], [f64; 2]), cuts, down: Vec<P3>| {
            let flat = vec![old.verts[segs[0].v[1]].p, pt];
            Cap { v, a, cuts, side: if t == 0 { [flat, down] } else { [down, flat] }, skip: Vec::new(), under: Vec::new() }
        };
        if one {
            self.trim(x, v, par[k], va)?;
            let down = stretch(ed, v, par[k]);
            return Ok([s, q].map(|w| {
                let i = usize::from(std::ptr::eq(w, q));
                cap(place(va, w.coords(pa).0, at[i]), edge_of(vec![(e, true)]), down.clone())
            }));
        }
        // b goes on over a's face, down to the third edge.
        let pb = p[1 - k];
        let vb = self.vert(pb, 0.0);
        self.trim(x, v, par[1 - k], vb)?;
        let f = a.f[o];
        let hint = { let c = Ctx { g: old.clone(), touched: vec![], fresh: vec![], made: vec![], corners: vec![], legs: None, opened: vec![], ..*self }; near_period(&old.faces[f].surf, old.faces[f].surf.invert(pa, None), c.uv_on(x, f, par[1 - k])) };
        let (cc, u0, u1, dev, pc) = self.cut(b, surfs[1 - k], &old.faces[f].surf, (b.phi(b.coords(pa).1), pa), (o as f64, pb), hint)?;
        if dev > 50.0 * self.tol {
            return Err("blend: an edge at an end lies off its face".into());
        }
        let mut over = stretch(ed, v, par[1 - k]);
        over.extend((0..32).map(|j| cc.at(u1 + (u0 - u1) * j as f64 / 32.0)));
        over.push(pa);
        let e2 = self.edge((cc, u0, u1), va, vb);
        self.g.edges[e2].tol = self.tol.max(1.5 * dev);
        if let Some(pc) = pc {
            self.g.edges[e2].pcs.push((f, pc, None));
        } else if !matches!(old.faces[f].surf, Surface::Plane(_)) {
            return Err("blend: a cut without a parameter curve".into());
        }
        // In the face: between a's contact line and the third edge.
        let (_, wi, pos, fw) = uses_of(&self.g, a.e).into_iter().find(|u| u.0 == f).ok_or("blend: edge lost")?;
        let after = (fw == a.fwd) == (k == 0);
        self.g.faces[f].wires[wi].insert(if after { pos + 1 } else { pos }, (e2, after));
        self.touched.push(f);
        let ca = cap(place(va, ea, at[k]), edge_of(vec![(e, true)]), over);
        let cb = cap(place(vb, b.coords(pb).0, at[1 - k]), edge_of(vec![(e, true), (e2, true)]), stretch(ed, v, par[1 - k]));
        Ok(if k == 0 { [ca, cb] } else { [cb, ca] })
    }

    /// The vertex v where the runs' ends `ends` (segment and end) meet, as a corner.
    pub(super) fn corner(&mut self, v: usize, ends: &[(Seg, usize)]) -> R<()> {
        let live = live_edges(&self.g);
        let refuse = || "blend: blended edges share a vertex".to_string();
        let at = at_vertex(&self.g, &live, v).into_iter().filter(|&e| self.g.edges[e].curve.is_some()).count();
        if !on() || ends.len() < 3 || at != ends.len() || at > 3 && crate::budget::env_on!("BZK_NO_BLEND_WIDE_CORNER") {
            return Err(refuse());
        }
        let flat = ends.iter().all(|(s, _)| s.sweep.is_none() && !s.bent && matches!(s.path, Path::Line { .. }));
        let round = free::on() && self.legs.is_none() && !crate::budget::env_on!("BZK_NO_ROUND_CORNER");
        if !flat && (!round || ends.iter().any(|(s, _)| s.styled() || s.taper.is_some() || s.law.is_some() || s.fade.is_some())) {
            return Err(refuse());
        }
        let mut faces: Vec<usize> = ends.iter().flat_map(|(s, _)| s.f).collect();
        faces.sort_unstable();
        faces.dedup();
        if faces.len() != ends.len() {
            return Err(refuse());
        }
        let mut at = vec![(0, 0); faces.len()];
        if !flat && !self.fillet {
            // A flat face through the three points where contact lines meet.
            let lines = ends.iter().map(|(s, end)| self.lines_to(s, *end)).collect::<R<Vec<_>>>()?;
            for (k, &f) in faces.iter().enumerate() {
                let two: Vec<(usize, usize)> = ends.iter().enumerate().filter_map(|(m, (s, _))| s.f.iter().position(|&x| x == f).map(|i| (m, i))).collect();
                let &[(a, i), (b, j)] = &two[..] else { return Err(refuse()) };
                let p = lines[a].meets(i, &lines[b], j, self.tol).ok_or(APART)?;
                at[k] = (f, self.vert(p, 0.0));
            }
            self.level(&at)?;
            self.corners.push(Corner { v, at, c: None, sides: Vec::new() });
            return Ok(());
        }
        if !flat {
            let none = "blend: no ball touches the faces at a corner";
            let (c, _) = self.ball_on([faces[0], faces[1], faces[2]], v).ok_or(none)?;
            // One that touches three of them touches the others too, or there is no round corner.
            let mut at = Vec::new();
            for k in 0..faces.len() {
                let (o, p) = self.ball_on([faces[k], faces[(k + 1) % faces.len()], faces[(k + 2) % faces.len()]], v).ok_or(none)?;
                if dist(o, c) > 10.0 * self.tol {
                    return Err(none.into());
                }
                at.push((faces[k], self.vert(p[0], 0.0)));
            }
            self.corners.push(Corner { v, at, c: Some(c), sides: Vec::new() });
            return Ok(());
        }
        let mut c: Option<P3> = None;
        for (k, &f) in faces.iter().enumerate() {
            let two: Vec<(&Seg, usize, usize)> = ends.iter().filter_map(|(s, end)| s.f.iter().position(|&x| x == f).map(|i| (s, *end, i))).collect();
            let &[(s, end, i), (q, _, j)] = &two[..] else { return Err(refuse()) };
            let a = self.contacts_meet(s, end, i, q, j)?;
            let p = s.point(a, s.contact(i));
            if self.fillet {
                let o = s.point(a, s.c);
                if c.is_some_and(|c| dist(c, o) > 10.0 * self.tol) {
                    return Err("blend: the corner's ball does not touch all its faces".into());
                }
                c = Some(o);
            }
            at[k] = (f, self.vert(p, 0.0));
        }
        if !self.fillet {
            self.level(&at)?;
        }
        self.corners.push(Corner { v, at, c, sides: Vec::new() });
        Ok(())
    }

    /// A bevelled corner is closed by a flat face: whether its corners lie in one.
    fn level(&self, at: &[(usize, usize)]) -> R<()> {
        let p: Vec<P3> = at.iter().map(|x| self.g.verts[x.1].p).collect();
        let n = unit(cross(sub(p[1], p[0]), sub(p[2], p[0])));
        if p[3..].iter().any(|&q| !(dot(sub(q, p[0]), n).abs() < self.tol)) {
            return Err("blend: bevels do not meet in a flat corner".into());
        }
        Ok(())
    }

    /// The contact lines of a segment near its end.
    fn lines_to<'a>(&self, s: &'a Seg, end: usize) -> R<Lines<'a>> {
        let free = if s.bent || s.sweep.is_some() { Some(free::Free::new(&self.g, &Seg { bent: true, sweep: None, ..s.clone() }, self.scale)?) } else { None };
        let x = match &free {
            Some(b) => b.own()[end],
            None => end as f64 * s.len,
        };
        let range = free.as_ref().map_or(s.len, |b| b.own()[1] - b.own()[0]);
        Ok(Lines { s, free, x, range })
    }

    /// The plane of a chamfer's corner at that end.
    pub(super) fn corner_plane(&self, s: &Seg, end: usize) -> Option<Surface> {
        let co = self.corners.iter().find(|c| c.v == s.v[end] && c.c.is_none())?;
        let p: Vec<P3> = co.at.iter().map(|x| self.g.verts[x.1].p).collect();
        Some(Surface::Plane(Ax::new(p[0], unit(cross(sub(p[1], p[0]), sub(p[2], p[0]))), None)))
    }

    /// The ball that touches three faces near their common vertex: its centre and the points it touches.
    fn ball_on(&self, f: [usize; 3], v: usize) -> Option<(P3, [P3; 3])> {
        let g = &self.g;
        let r = self.size;
        let on = f.map(|f| (free::Level::new(&g.faces[f].surf, 4.0 * r), if g.faces[f].rev { -1.0 } else { 1.0 }));
        // How far out of each face, less the ball's radius: grows outward.
        let f = |k: usize, p: P3| on[k].1 * on[k].0.at(p) + r;
        let h = 1e-6 * r;
        let slope = |k: usize, p: P3| {
            [0, 1, 2].map(|i| {
                let mut d = [0.0; 3];
                d[i] = h;
                (f(k, add(p, d)) - f(k, sub(p, d))) / (2.0 * h)
            })
        };
        let v = g.verts[v].p;
        let mut c = v;
        for _ in 0..60 {
            let q = free::solve3([slope(0, c), slope(1, c), slope(2, c)], [-f(0, c), -f(1, c), -f(2, c)])?;
            let l = len(q);
            // Not past the next sheet of a face in one step.
            c = madd(c, q, (r / l).min(1.0));
            if !(dist(c, v) < 40.0 * r) {
                return None;
            }
            if l < 1e-13 * self.scale {
                break;
            }
        }
        if (0..3).any(|k| !(f(k, c).abs() < 0.1 * self.tol)) {
            return None;
        }
        Some((c, [0, 1, 2].map(|k| madd(c, unit(slope(k, c)), r))))
    }

    /// The parameter at which a blend with a changing section has its ball at the corner at its end.
    pub(super) fn to_corner(&self, s: &Seg, end: usize) -> Option<R<f64>> {
        let c = self.corners.iter().find(|c| c.v == s.v[end])?.c?;
        Some(s.free.as_ref()?.standing(end, c, 10.0 * self.tol).ok_or_else(|| APART.to_string()))
    }

    /// The end of a run at a corner.
    pub(super) fn corner_end(&mut self, s: &Seg, end: usize, surf: &Surface) -> Option<R<Cap>> {
        let k = self.corners.iter().position(|c| c.v == s.v[end])?;
        let co = self.corners[k].clone();
        let v = s.f.map(|f| co.at.iter().find(|x| x.0 == f).map(|x| x.1));
        let [Some(v0), Some(v1)] = v else { return Some(Err(APART.into())) };
        let p = [v0, v1].map(|v| self.g.verts[v].p);
        let a = p.map(|p| s.coords(p).0);
        let mut tol = self.tol;
        let (c, u0, u1) = if let Some(c) = s.sweep.as_ref().and_then(|w| w.cut[end].clone()) {
            c
        } else if !self.fillet && matches!(s.path, Path::Arc { .. }) {
            let wall = self.corner_plane(s, end).unwrap();
            let hint = surf.invert(p[0], None);
            match self.cut(s, surf, &wall, (0.0, p[0]), (1.0, p[1]), hint) {
                Ok((_, _, _, dev, _)) if dev > 50.0 * self.tol => return Some(Err(APART.into())),
                Ok((c, u0, u1, dev, _)) => {
                    tol = tol.max(1.5 * dev);
                    (c, u0, u1)
                }
                Err(e) => return Some(Err(e)),
            }
        } else if s.sweep.is_some() { s.end_section(end) } else if self.fillet { s.section(a[0], 0.0, 1.0) } else { (Curve::Line { p: p[0], d: unit(sub(p[1], p[0])) }, 0.0, dist(p[0], p[1])) };
        if dist(c.at(u0), p[0]).max(dist(c.at(u1), p[1])) > 10.0 * self.tol {
            return Some(Err(APART.into()));
        }
        let e = self.edge((c, u0, u1), v0, v1);
        self.g.edges[e].tol = tol;
        self.corners[k].sides.push(e);
        // Lines of earlier runs in the same faces end in the same points.
        let live = live_edges(&self.g);
        let skip = [v0, v1].iter().flat_map(|&v| at_vertex(&self.g, &live, v)).collect();
        let old = self.g.verts[co.v].p;
        Some(Ok(Cap { v: [v0, v1], a, cuts: vec![(e, true)], side: p.map(|p| vec![old, p]), skip, under: Vec::new() }))
    }

    /// An edge as far off a face made between edges that were there before: its tolerance holds that too.
    pub(super) fn strays(&mut self, e: usize, dev: f64) -> R<()> {
        if crate::budget::env_on!("BZK_NO_BLEND_STRAY_TOL") {
            return Ok(());
        }
        if !(dev < 50.0 * self.tol) {
            return Err("blend: an edge lies off the blend's face".into());
        }
        let t = &mut self.g.edges[e].tol;
        *t = t.max(1.5 * dev);
        Ok(())
    }

    /// The corners' own faces, once all runs are made.
    pub(super) fn corner_faces(&mut self) -> R<()> {
        for co in self.corners.clone() {
            if co.sides.len() != co.at.len() {
                return Err("blend: a corner without all its sides".into());
            }
            let pv = self.g.verts[co.v].p;
            let p: Vec<P3> = co.at.iter().map(|x| self.g.verts[x.1].p).collect();
            let (surf, rev) = match co.c {
                Some(c) => {
                    // Around the direction to the old vertex: away from the seam and the poles.
                    let x = unit(sub(pv, c));
                    let z = unit(cross(x, if x[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }));
                    (Surface::Sphere(Ax { o: c, z, x, y: cross(z, x) }, self.size), false)
                }
                None => {
                    let ax = Ax::new(p[0], unit(cross(sub(p[1], p[0]), sub(p[2], p[0]))), None);
                    let rev = dot(ax.z, sub(pv, p[0])) < 0.0;
                    (Surface::Plane(ax), rev)
                }
            };
            let mut uses: Vec<Use> = Vec::new();
            let mut beside = 0;
            for e in co.sides {
                let u = uses_of(&self.g, e);
                let &[(bf, _, _, ufw)] = &u[..] else { return Err("blend: a corner's side is not used once".into()) };
                beside = bf;
                let fw = !(ufw ^ self.g.faces[bf].rev) ^ rev;
                let re = &self.g.edges[e];
                let c = re.curve.as_ref().unwrap();
                let (pc, dev) = match &surf {
                    Surface::Plane(_) => (PCurve::Line { o: [0.0; 2], d: [0.0; 2] }, 0.0),
                    sf => pcurve(c, re.t0, re.t1, sf, 1e-9 * self.scale, Some([0.0; 2])),
                };
                let uv = |t: f64| match &surf {
                    Surface::Plane(ax) => local2(ax, c.at(t)),
                    _ => pc.at(t),
                };
                let (a, b) = (uv(re.t0), uv(re.t1));
                let (v0, v1, uv0, uv1) = if fw { (re.v0, re.v1, a, b) } else { (re.v1, re.v0, b, a) };
                uses.push(Use { e, fw, pc, pc2: None, v0, v1, uv0, uv1 });
                self.strays(e, dev)?;
            }
            let nf = crate::gbool::faces_from_uses(&mut self.g, &surf, rev, self.tol, &uses, self.scale)?;
            if nf.len() != 1 {
                return Err("blend: a corner face did not close".into());
            }
            let sh = self.g.shells.iter().position(|x| x.contains(&beside)).ok_or("blend: a face without a shell")?;
            self.g.shells[sh].push(nf[0]);
        }
        Ok(())
    }
}

/// A segment's contact lines beyond its end, by a parameter of its own.
struct Lines<'a> {
    s: &'a Seg,
    free: Option<free::Free>,
    /// The parameter of the edge's end, and how far the edge goes.
    x: f64,
    range: f64,
}

impl Lines<'_> {
    fn at(&self, i: usize, x: f64) -> Option<P3> {
        match &self.free {
            Some(b) => b.contact(x, i),
            None => Some(self.s.point(x, self.s.contact(i))),
        }
    }

    /// Where line i comes to line j of the other segment, in the face they share.
    fn meets(&self, i: usize, o: &Lines, j: usize, tol: f64) -> Option<P3> {
        let (mut x, mut y) = (self.x, o.x);
        let (h, k) = (1e-6 * self.range, 1e-6 * o.range);
        for _ in 0..60 {
            let (p, q) = (self.at(i, x)?, o.at(j, y)?);
            let a = mul(sub(self.at(i, x + h)?, self.at(i, x - h)?), 0.5 / h);
            let b = mul(sub(o.at(j, y + k)?, o.at(j, y - k)?), 0.5 / k);
            let w = sub(q, p);
            // The nearest points of the two tangents.
            let (aa, ab, bb, aw, bw) = (dot(a, a), dot(a, b), dot(b, b), dot(a, w), dot(b, w));
            let d = aa * bb - ab * ab;
            if !(d > 1e-6 * aa * bb) {
                return None;
            }
            let (dx, dy) = ((aw * bb - bw * ab) / d, (aw * ab - bw * aa) / d);
            x += dx.clamp(-0.25 * self.range, 0.25 * self.range);
            y += dy.clamp(-0.25 * o.range, 0.25 * o.range);
            if (x - self.x).abs() > 0.6 * self.range.max(4.0 * self.s.size) || (y - o.x).abs() > 0.6 * o.range.max(4.0 * o.s.size) {
                return None;
            }
            if dx.abs() < 1e-14 * self.range && dy.abs() < 1e-14 * o.range {
                break;
            }
        }
        let (p, q) = (self.at(i, x)?, o.at(j, y)?);
        (dist(p, q) < tol).then_some(p)
    }
}
