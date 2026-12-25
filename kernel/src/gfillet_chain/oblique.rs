//! Ends of a run on an elliptical edge, between a plane and a cylinder oblique to it: the rolling ball
//! goes on, or stops short, until each point of its arc is on the face the edge ends at.

use super::*;

/// An end over several walls, for sections that change. Off: BZK_NO_BLEND_END_WALLS.
fn walls_on() -> bool {
    !crate::budget::env_on!("BZK_NO_BLEND_END_WALLS")
}

/// Off: BZK_NO_BLEND_OBLIQUE_END.
fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_OBLIQUE_END").is_none())
}

/// An edge that ends at the corner where a run does, or at the next one: the cut leads from one such edge to
/// the next.
#[derive(Clone, Debug)]
pub(super) struct Side {
    e: usize,
    /// The corner it comes from.
    u: usize,
    /// The edge from the run's corner to this one, which goes, as it lies under the blend.
    gone: Option<usize>,
    /// The contact line ends just in the corner u: it stays, and the edge as it is.
    just: bool,
}

/// The faces at the end of a run one after another, from the first blended face to the second, and the edges
/// before, between and after them.
#[derive(Clone, Debug)]
pub(super) struct Fan {
    pub(super) h: Vec<usize>,
    x: Vec<Side>,
}

impl Fan {
    pub(super) fn walls(&self, g: &GBrep, size: f64) -> Vec<free::Wall> {
        self.h.iter().enumerate().map(|(i, &h)| free::Wall {
            on: Level::new(&g.faces[h].surf, 4.0 * size),
            next: if i + 1 < self.h.len() { g.edges[self.x[i + 1].e].curve.as_ref().map(|c| crate::gextend::curve(c, size)) } else { None },
        }).collect()
    }
}

impl Ctx {
    /// The end's faces as the blend meets them: a contact line may pass the edge beside the run's, and meets
    /// the next one of its face then.
    pub(super) fn fan(&self, s: &Seg, end: usize) -> R<Fan> {
        let (h, x) = self.end_walls(s, end)?;
        let mut fan = Fan { h, x: x.into_iter().map(|e| Side { e, u: s.v[end], gone: None, just: false }).collect() };
        let Some(free) = s.free.as_ref().filter(|_| walls_on()) else { return Ok(fan) };
        for i in 0..2 {
            let k = if i == 0 { 0 } else { fan.x.len() - 1 };
            let e = fan.x[k].e;
            let ed = &self.g.edges[e];
            let u = if ed.v0 == s.v[end] { ed.v1 } else { ed.v0 };
            let Some((off, under)) = free.covers(end, i, self.g.verts[u].p) else { continue };
            if off < 100.0 * self.tol {
                fan.x[k] = Side { e, u, gone: Some(e), just: true };
                continue;
            }
            if !under {
                continue;
            }
            // The next edge of the face there, and that between the wall and the one beyond it. At any other
            // corner the end is as it is without; where it does not come out the cut says so.
            let g = &self.g;
            let at: Vec<usize> = at_vertex(g, &live_edges(g), u).into_iter().filter(|&x| x != e).collect();
            let [a, b] = at[..] else { continue };
            let on = |x: usize, f: usize| uses_of(g, x).iter().any(|u| u.0 == f);
            let wall = if i == 0 { fan.h[0] } else { fan.h[fan.h.len() - 1] };
            let (y, z) = if on(a, s.f[i]) && on(b, wall) { (a, b) } else { (b, a) };
            if !on(y, s.f[i]) || !on(z, wall) {
                continue;
            }
            let next = self.other_face(y, s.f[i])?;
            if next != self.other_face(z, wall)? || s.f.contains(&next) || fan.h.contains(&next) {
                continue;
            }
            let new = [Side { e: y, u, gone: Some(e), just: false }, Side { e: z, u, gone: None, just: false }];
            if i == 0 {
                fan.h.insert(0, next);
                fan.x.splice(0..1, new);
            } else {
                fan.h.push(next);
                fan.x.splice(k..=k, new.into_iter().rev());
            }
        }
        Ok(fan)
    }

    /// The face at the end of a segment and its edges there with the two blended faces.
    pub(super) fn end_wall(&self, s: &Seg, end: usize) -> R<(usize, [usize; 2])> {
        match &self.end_walls(s, end)? {
            (h, x) if h.len() == 1 => Ok((h[0], [x[0], x[1]])),
            _ => Err("blend: a run ends in a rounded corner".into()),
        }
    }

    /// The faces at the end of a segment one after another, from the first blended face to the second, and
    /// the edges before, between and after them.
    pub(super) fn end_walls(&self, s: &Seg, end: usize) -> R<(Vec<usize>, Vec<usize>)> {
        let bad = || "blend: a run ends in a rounded corner".to_string();
        let g = &self.g;
        let mut at: Vec<usize> = at_vertex(g, &live_edges(g), s.v[end]).into_iter().filter(|&x| x != s.e).collect();
        if dbg_on() {
            self.show(s.v[end], &s.f);
        }
        if !(self.fillet || s.bent) || at.len() < 2 || (at.len() > 2 && !walls_on()) {
            return Err(bad());
        }
        let (mut h, mut x) = (Vec::new(), Vec::new());
        let mut f = s.f[0];
        while f != s.f[1] {
            let i = at.iter().position(|&x| uses_of(g, x).iter().any(|u| u.0 == f)).ok_or_else(bad)?;
            // One way on only.
            if at.iter().filter(|&&x| uses_of(g, x).iter().any(|u| u.0 == f)).count() != 1 {
                return Err(bad());
            }
            x.push(at.remove(i));
            f = self.other_face(x[x.len() - 1], f)?;
            h.push(f);
        }
        h.pop();
        if !at.is_empty() || h.is_empty() || (0..h.len()).any(|i| s.f.contains(&h[i]) || h[..i].contains(&h[i])) {
            return Err(bad());
        }
        Ok((h, x))
    }

    /// Open ends on elliptical edges: the blend up to the face there.
    pub(super) fn run_out(&self, mut run: Vec<Seg>, closed: bool) -> R<Vec<Seg>> {
        if closed {
            return Ok(run);
        }
        let n = run.len();
        for k in 0..n {
            let s = &run[k];
            let open = [(k == 0, 0), (k + 1 == n, 1)].map(|(x, end)| x && s.sweep.is_some() && s.fade != Some(end));
            if open == [false; 2] || !on() || self.corners.iter().any(|c| s.v.contains(&c.v)) {
                continue;
            }
            let mut walls: [Option<Box<dyn Fn(P3) -> f64>>; 2] = [None, None];
            for end in (0..2).filter(|&e| open[e]) {
                walls[end] = Some(match &self.g.faces[self.end_wall(s, end)?.0].surf {
                    Surface::Plane(a) => {
                        let a = *a;
                        Box::new(move |p| dot(sub(p, a.o), a.z))
                    }
                    Surface::Cyl(a, r) => {
                        let (a, r) = (*a, *r);
                        Box::new(move |p| {
                            let q = a.local(p);
                            q[0].hypot(q[1]) - r
                        })
                    }
                    _ => return Err("blend: a run ends in a rounded corner".into()),
                });
            }
            let [pa, pb] = s.v.map(|v| self.g.verts[v].p);
            let ed = &self.g.edges[s.e];
            let d = ed.curve.as_ref().ok_or("blend: an edge without a curve")?.d1(if s.fwd { ed.t0 } else { ed.t1 }).1;
            let w = self.host(s)?.fillet(pa, pb, mul(d, if s.fwd { 1.0 } else { -1.0 }), self.size, 0.1 * self.tol, [walls[0].as_deref(), walls[1].as_deref()])?;
            run[k].sweep = Some(Box::new(w));
        }
        Ok(run)
    }

    /// The end of a segment that `run_out` led up to the wall.
    pub(super) fn oblique_end(&mut self, s: &Seg, end: usize, regions: &mut Vec<(usize, Vec<P3>, Vec<usize>)>) -> R<Cap> {
        let w = s.sweep.as_ref().unwrap();
        let cut = w.cut[end].clone().ok_or("blend: a run ends in a rounded corner")?;
        let fan = self.fan(s, end)?;
        if fan.h.len() == 1 && fan.x.iter().all(|x| x.gone.is_none()) {
            return self.close_end(s, end, w.ends[end], cut, regions);
        }
        self.close_over(s, end, w.ends[end], &[&[cut][..], &w.also[end]].concat(), &fan, regions)
    }

    /// The end's topology: one cut across the face there, between the edges on either side, from the
    /// first contact to the second. The two blended faces have the contact lines in the edge's place already.
    pub(super) fn close_end(&mut self, s: &Seg, end: usize, ends: [P3; 2], (c, t0, t1): (Curve, f64, f64), regions: &mut Vec<(usize, Vec<P3>, Vec<usize>)>) -> R<Cap> {
        let v = s.v[end];
        let vp = self.g.verts[v].p;
        let old = self.g.clone();
        let (h, x) = self.end_wall(s, end)?;
        let mut nv = [0; 2];
        let mut side = [Vec::new(), Vec::new()];
        let mut from = 0.0;
        for i in 0..2 {
            let p = ends[i];
            let ed = &old.edges[x[i]];
            let ec = ed.curve.as_ref().ok_or("blend: a side edge has no curve")?;
            let (tv, far) = if ed.v0 == v { (ed.t0, ed.t1) } else { (ed.t1, ed.t0) };
            let t = ec.project(p, Some(tv));
            let miss = dist(ec.at(t), p);
            if miss > 100.0 * self.tol {
                return Err("blend: an edge at an end lies off its face".into());
            }
            let at = (t - tv) / (far - tv);
            // The contact line just ends in the corner: it stays, and the edge as it is.
            let off = dist(p, vp);
            if off < 10.0 * self.tol && !crate::budget::env_on!("BZK_NO_SWEEP_TOUCH") {
                if i == 0 {
                    from = tv;
                }
                self.g.verts[v].tol = self.g.verts[v].tol.max(1.5 * off);
                nv[i] = v;
                continue;
            }
            // Beyond the corner the flat face there goes on, and its straight edge with it.
            let grows = at <= 0.0 && miss < 10.0 * self.tol && matches!((ec, &old.faces[h].surf), (Curve::Line { .. }, Surface::Plane(_))) && !crate::budget::env_on!("BZK_NO_END_GROWN");
            if !(at > 0.0 || grows) || !(at < 1.0) {
                return Err("blend: the blend runs past a side edge".into());
            }
            if i == 0 {
                from = t;
            }
            nv[i] = self.vert(p, 1.5 * miss);
            self.trim(x[i], v, t, nv[i])?;
            side[i] = stretch(ed, v, t);
        }
        let e = self.edge((c.clone(), t0, t1), nv[0], nv[1]);
        let sf = &old.faces[h].surf;
        let dev = if let Surface::Plane(ax) = sf {
            (0..=32).map(|k| dot(sub(c.at(t0 + (t1 - t0) * k as f64 / 32.0), ax.o), ax.z).abs()).fold(0.0, f64::max)
        } else {
            let k = Ctx { g: old.clone(), touched: vec![], fresh: vec![], made: vec![], corners: vec![], legs: None, opened: vec![], ..*self };
            let (pc, dev) = pcurve(&c, t0, t1, sf, 1e-9 * self.scale, Some(k.uv_on(x[0], h, from)));
            self.g.edges[e].pcs.push((h, pc, None));
            dev
        };
        if dev > 10.0 * self.tol {
            return Err("blend: a cut leaves its face".into());
        }
        self.g.edges[e].tol = self.tol.max(1.5 * dev);
        self.splice(h, x[0], x[1], &[], &[(e, true)])?;
        let mut poly = vec![vp];
        poly.extend(side[0].iter().skip(1));
        poly.extend((1..32).map(|k| c.at(t0 + (t1 - t0) * k as f64 / 32.0)));
        poly.extend(side[1].iter().skip(1).rev());
        regions.push((h, poly, x.to_vec()));
        Ok(Cap { v: nv, a: s.span, cuts: vec![(e, true)], side, skip: x.to_vec(), under: Vec::new() })
    }

    /// The same over several walls: a cut across each, from edge to edge between them.
    fn close_over(&mut self, s: &Seg, end: usize, ends: [P3; 2], cuts: &[(Curve, f64, f64)], fan: &Fan, regions: &mut Vec<(usize, Vec<P3>, Vec<usize>)>) -> R<Cap> {
        let v = s.v[end];
        let vp = self.g.verts[v].p;
        let old = self.g.clone();
        let (h, x) = (&fan.h, &fan.x);
        let n = cuts.len();
        if n != h.len() {
            return Err("blend: a run ends in a rounded corner".into());
        }
        // An edge from one of its ends to the other.
        let whole = |e: usize, u: usize| {
            let ed = &old.edges[e];
            stretch(ed, u, if ed.v0 == u { ed.t1 } else { ed.t0 })
        };
        // On each edge the cut's place, the parameter there, and the piece that goes.
        let (mut nv, mut par, mut side) = (Vec::new(), Vec::new(), Vec::new());
        for i in 0..=n {
            let p = if i == 0 { ends[0] } else if i == n { ends[1] } else { cuts[i].0.at(cuts[i].1) };
            let u = x[i].u;
            let ed = &old.edges[x[i].e];
            let ec = ed.curve.as_ref().ok_or("blend: a side edge has no curve")?;
            if x[i].just {
                let off = dist(old.verts[u].p, p);
                self.g.verts[u].tol = self.g.verts[u].tol.max(1.5 * off);
                nv.push(u);
                par.push(if ed.v0 == u { ed.t0 } else { ed.t1 });
                side.push(Vec::new());
                continue;
            }
            let (tv, far) = if ed.v0 == u { (ed.t0, ed.t1) } else { (ed.t1, ed.t0) };
            let t = ec.project(p, Some(tv));
            let miss = dist(ec.at(t), p);
            if miss > 100.0 * self.tol {
                return Err("blend: an edge at an end lies off its face".into());
            }
            let at = (t - tv) / (far - tv);
            if !(at > 0.0 && at < 1.0) {
                return Err("blend: the blend runs past a side edge".into());
            }
            nv.push(self.vert(p, 1.5 * miss));
            self.trim(x[i].e, u, t, nv[i])?;
            par.push(t);
            side.push(stretch(ed, u, t));
        }
        // The edges under the blend leave the two faces beside it.
        for (i, k) in [(0, 0), (1, n)] {
            if let Some(e) = x[k].gone {
                self.g.faces[s.f[i]].wires.iter_mut().for_each(|w| w.retain(|u| u.0 != e));
            }
        }
        let mut made = Vec::new();
        for (i, (c, t0, t1)) in cuts.iter().enumerate() {
            let e = self.edge((c.clone(), *t0, *t1), nv[i], nv[i + 1]);
            let sf = &old.faces[h[i]].surf;
            let on = |k: usize| c.at(t0 + (t1 - t0) * k as f64 / 32.0);
            let dev = if let Surface::Plane(ax) = sf {
                (0..=32).map(|k| dot(sub(on(k), ax.o), ax.z).abs()).fold(0.0, f64::max)
            } else {
                let k = Ctx { g: old.clone(), touched: vec![], fresh: vec![], made: vec![], corners: vec![], legs: None, opened: vec![], ..*self };
                let (pc, dev) = pcurve(c, *t0, *t1, sf, 1e-9 * self.scale, Some(k.uv_on(x[i].e, h[i], par[i])));
                self.g.edges[e].pcs.push((h[i], pc, None));
                dev
            };
            if dev > 10.0 * self.tol {
                return Err("blend: a cut leaves its face".into());
            }
            self.g.edges[e].tol = self.tol.max(1.5 * dev);
            // Into the wall between its edges before and after. One of them goes where the blend covers it.
            let (a, b) = (&x[i], &x[i + 1]);
            let mut poly: Vec<P3> = Vec::new();
            let mut skip = Vec::new();
            let mut gone = Vec::new();
            // Its neighbours in the wall where it goes itself.
            let mut ends = [a.e, b.e];
            // The edge beside a corner further on, which goes: it leads back to the run's corner.
            let back = |k: Option<&Side>| k.and_then(|x| x.gone).filter(|&e| uses_of(&old, e).iter().any(|u| u.0 == h[i]));
            // From there out along the first edge, over the cut, and back along the second.
            if a.just {
                gone.push(a.e);
                poly.extend(whole(a.e, v));
                ends[0] = self.beside(&old, h[i], a.e, a.u)?;
            } else {
                if let Some(e) = back(i.checked_sub(1).map(|i| &x[i])) {
                    gone.push(e);
                    poly.extend(whole(e, v));
                }
                poly.extend(&side[i]);
            }
            poly.extend((1..32).map(on));
            if b.just {
                gone.push(b.e);
                poly.extend(whole(b.e, v).into_iter().rev());
                ends[1] = self.beside(&old, h[i], b.e, b.u)?;
            } else {
                poly.extend(side[i + 1].iter().rev());
                if let Some(e) = back(x.get(i + 2)) {
                    gone.push(e);
                    poly.extend(whole(e, b.u));
                }
            }
            skip.extend([a.e, b.e]);
            skip.extend(ends);
            skip.extend(&gone);
            self.splice(h[i], ends[0], ends[1], &gone, &[(e, true)])?;
            regions.push((h[i], poly, skip));
            made.push((e, true));
        }
        let mut skip: Vec<usize> = x.iter().flat_map(|x| [Some(x.e), x.gone]).flatten().collect();
        let sides = [0, n].map(|k| {
            let mut l = x[k].gone.map_or(Vec::new(), |e| whole(e, v));
            l.extend(&side[k]);
            if l.is_empty() { vec![vp] } else { l }
        });
        for (i, k) in [(0, 0), (1, n)] {
            if x[k].just {
                skip.push(self.beside(&old, s.f[i], x[k].e, x[k].u)?);
            }
        }
        Ok(Cap { v: [nv[0], nv[n]], a: s.span, cuts: made, side: sides, skip, under: x.iter().filter(|x| x.u != v).map(|x| x.u).collect() })
    }

    /// The edge after e in a face's border at the corner u.
    fn beside(&self, g: &GBrep, f: usize, e: usize, u: usize) -> R<usize> {
        let at = at_vertex(g, &live_edges(g), u);
        at.into_iter().find(|&x| x != e && uses_of(g, x).iter().any(|y| y.0 == f)).ok_or_else(|| "blend: a wall without a corner".into())
    }
}
