//! Holes and bosses in a blend's way. The blend is built as if they were not there; then the piece
//! of the contact line inside the hole's boundary is replaced.
//!
//! - A boss standing on the blended face: the chamfer passes under it. What the strip takes away
//!   from the face lays bare the boss's underside there: a flat piece between the contact line and
//!   the boss's foot, looking the other way. (Only where the boss cannot be kept whole down to the
//!   chamfer, see `gfillet_cut::filled`.)
//! - A hole: the chamfer's surface goes on to the hole's wall and is cut by it.
//!
//! A ball rolls on the hole's rim or the boss's foot instead: `rims`.

use super::*;

pub(super) struct Over {
    /// The segment and which of its faces has the hole.
    pub(super) k: usize,
    pub(super) i: usize,
    /// All edges of the hole's boundary.
    pub(super) hole: Vec<usize>,
    /// Where it crosses the contact line: edge, parameter, length along the run.
    cross: [(usize, f64, f64); 2],
    boss: bool,
}

/// Off: BZK_NO_BLEND_OVER.
pub(super) fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_OVER").is_none())
}

impl Ctx {
    /// Where the boundary of a hole crosses contact line i (edge, parameter), and how far it reaches
    /// towards the blended edge (offset from the contact line, negative beyond it; where nothing
    /// is beyond it, only that the value is not negative counts).
    pub(super) fn crossings(&self, s: &Seg, i: usize, hole: &[usize]) -> R<(Vec<(usize, f64)>, f64)> {
        let mut cross: Vec<(usize, f64)> = Vec::new();
        let mut deep = f64::INFINITY;
        for &e in hole {
            let ed = &self.g.edges[e];
            let c = ed.curve.as_ref().ok_or("blend: an edge without a curve")?;
            let h = |t: f64| {
                let (a, q) = s.coords(c.at(t));
                (s.across(i, q), a)
            };
            let n = 256;
            let t = |k: usize| if k == n { ed.t1 } else { ed.t0 + (ed.t1 - ed.t0) * k as f64 / n as f64 };
            // The way a step takes at most: samples within the last one's offset need no look.
            let step = match c {
                Curve::Line { d, .. } => len(*d),
                Curve::Circle { r, .. } => *r,
                Curve::Ellipse { a, b, .. } => a.max(*b),
                Curve::Nurbs(_) => f64::INFINITY,
            } * (ed.t1 - ed.t0).abs() / n as f64;
            let mut last = h(ed.t0).0;
            let mut next = 1;
            for k in 1..=n {
                if k < next && k < n {
                    continue;
                }
                let (x, a) = h(t(k));
                if x > 0.0 && step > 0.0 {
                    next = k + ((x / step) as usize).max(1);
                }
                if a > -s.t && a < s.len + s.t {
                    deep = deep.min(x);
                }
                if (x < 0.0) != (last < 0.0) && a > 0.0 && a < s.len {
                    let (mut lo, mut hi) = (t(k - 1), t(k));
                    for _ in 0..200 {
                        let m = 0.5 * (lo + hi);
                        if m == lo || m == hi {
                            break;
                        }
                        if (h(m).0 < 0.0) == (last < 0.0) {
                            lo = m;
                        } else {
                            hi = m;
                        }
                    }
                    cross.push((e, 0.5 * (lo + hi)));
                }
                last = x;
            }
        }
        Ok((cross, deep))
    }

    /// Whether the solid goes on over edge e of face f with a concave turn (a boss's foot).
    pub(super) fn concave(&self, f: usize, e: usize) -> Option<bool> {
        let g = &self.g;
        let (_, _, _, fw) = uses_of(g, e).into_iter().find(|u| u.0 == f)?;
        let ed = &g.edges[e];
        let (p, d) = ed.curve.as_ref()?.d1(0.5 * (ed.t0 + ed.t1));
        let n = out_n(g, f, p)?;
        let m = out_n(g, self.other_face(e, f).ok()?, p)?;
        // The face lies to the left of its use, seen along the surface's normal.
        let left = cross(n, if fw != g.faces[f].rev { d } else { mul(d, -1.0) });
        Some(dot(left, m) > 1e-6 * len(d))
    }

    /// The edges of a face's boundary w that can cross contact line i as a hole does. In the face's
    /// own outer boundary: what comes in from the other side, as the foot of a boss does that an
    /// earlier blend already passed.
    pub(super) fn dips(&self, s: &Seg, i: usize, w: &[(usize, bool)], run: &[usize]) -> R<Option<Vec<usize>>> {
        let mut hole: Vec<usize> = w.iter().map(|x| x.0).collect();
        if hole.iter().any(|x| run.contains(x)) {
            if !on() || !hole.contains(&s.e) || run.iter().any(|&x| x != s.e && hole.contains(&x)) {
                return Ok(None);
            }
            let ends = |x: usize| [self.g.edges[x].v0, self.g.edges[x].v1];
            let mut near = Vec::new();
            for x in hole {
                if !ends(x).iter().any(|v| s.v.contains(v)) && self.crossings(s, i, &[x])?.1 < 0.0 {
                    near.push(x);
                }
            }
            hole = near;
        }
        Ok((!hole.is_empty()).then_some(hole))
    }

    /// The holes and bosses the run's strips cross.
    pub(super) fn overs(&self, run: &[Seg]) -> R<Vec<Over>> {
        let mut out = Vec::new();
        if !on() {
            return Ok(out);
        }
        let edges: Vec<usize> = run.iter().map(|s| s.e).chain(run.iter().filter_map(|s| s.rim.as_ref()).map(|r| r.e)).collect();
        for (k, s) in run.iter().enumerate() {
            if s.sweep.is_some() {
                continue;
            }
            for i in 0..2 {
                let fc = &self.g.faces[s.f[i]];
                if !matches!(fc.surf, Surface::Plane(_)) {
                    continue;
                }
                for w in &fc.wires {
                    let Some(hole) = self.dips(s, i, w, &edges)? else { continue };
                    let (mut cross, deep) = self.crossings(s, i, &hole)?;
                    let along = |&(e, t): &(usize, f64)| s.coords(self.g.edges[e].curve.as_ref().unwrap().at(t)).0;
                    cross.retain(|c| { let a = along(c); a > s.span[0] && a < s.span[1] });
                    // Not a plain crossing: the check of the strips refuses it.
                    if cross.len() != 2 || deep > -1e-3 * s.t {
                        continue;
                    }
                    let inner = |&(e, t): &(usize, f64)| {
                        let ed = &self.g.edges[e];
                        (t - ed.t0).min(ed.t1 - t) > 1e-6 * (ed.t1 - ed.t0)
                    };
                    if !cross.iter().all(inner) {
                        return Err("blend: a hole's corner lies on the contact line".into());
                    }
                    let kinds: Vec<Option<bool>> = cross.iter().map(|c| self.concave(s.f[i], c.0)).collect();
                    let boss = match kinds[..] {
                        [Some(a), Some(b)] if a == b => a,
                        _ => return Err("blend: a hole's wall changes sides at a blend".into()),
                    };
                    if self.fillet {
                        continue;
                    }
                    let mut c = [0, 1].map(|j| (cross[j].0, cross[j].1, along(&cross[j])));
                    if c[0].2 > c[1].2 {
                        c.swap(0, 1);
                    }
                    if c[1].2 - c[0].2 < 100.0 * self.tol {
                        return Err("blend: a hole barely touches the contact line".into());
                    }
                    if boss && !crate::gfillet_cut::under_bosses() {
                        let ed = &self.g.edges[c[0].0];
                        crate::gfillet_cut::in_way(ed.curve.as_ref().map(|x| x.at(0.5 * (ed.t0 + ed.t1))));
                        return Err("blend: a boss stands over the chamfer".into());
                    }
                    out.push(Over { k, i, hole, cross: c, boss });
                }
            }
        }
        // The last along a line first: splitting there leaves the line's start in place.
        out.sort_by(|a, b| b.cross[0].2.total_cmp(&a.cross[0].2));
        Ok(out)
    }

    /// Splits edge e at parameter t at vertex v: the edge keeps its first part, the new edge has the
    /// rest.
    pub(super) fn split_at(&mut self, e: usize, t: f64, v: usize) -> usize {
        let mut b = self.g.edges[e].clone();
        b.v0 = v;
        b.t0 = t;
        self.g.edges[e].v1 = v;
        self.g.edges[e].t1 = t;
        self.g.edges.push(b);
        let n = self.g.edges.len() - 1;
        for w in self.g.faces.iter_mut().flat_map(|f| f.wires.iter_mut()) {
            let mut k = 0;
            while k < w.len() {
                if w[k].0 == e {
                    let fw = w[k].1;
                    w.insert(if fw { k + 1 } else { k }, (n, fw));
                    k += 1;
                }
                k += 1;
            }
        }
        n
    }

    /// Parts a flat face whose outer boundary has fallen into two loops (wires y and z); its holes go with
    /// the loop round them.
    pub(super) fn part_face(&mut self, f: usize, y: usize, z: usize) -> R<()> {
        let Surface::Plane(ax) = self.g.faces[f].surf else { return Err("blend: a curved face falls apart".into()) };
        let g = &self.g;
        let poly: Vec<P2> = g.faces[f].wires[y].iter().flat_map(|&(e, fw)| {
            let ed = &g.edges[e];
            (0..64).map(move |k| {
                let x = k as f64 / 64.0;
                local2(&ax, ed.curve.as_ref().unwrap().at(ed.t0 + (ed.t1 - ed.t0) * if fw { x } else { 1.0 - x }))
            })
        }).collect();
        let inside = |p: P2| {
            let n = poly.len();
            (0..n).filter(|&k| {
                let (a, b) = (poly[k], poly[(k + 1) % n]);
                (a[1] > p[1]) != (b[1] > p[1]) && a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]) > p[0]
            }).count() % 2 == 1
        };
        let mut wires = std::mem::take(&mut self.g.faces[f].wires);
        let (mut a, mut b) = (vec![std::mem::take(&mut wires[y])], vec![std::mem::take(&mut wires[z])]);
        for w in wires.into_iter().filter(|w| !w.is_empty()) {
            let ed = &self.g.edges[w[0].0];
            let p = ed.curve.as_ref().ok_or("blend: an edge without a curve")?.at(0.5 * (ed.t0 + ed.t1));
            if inside(local2(&ax, p)) { a.push(w) } else { b.push(w) }
        }
        let fc = GFace { wires: b.into(), ..self.g.faces[f].clone() };
        self.g.faces[f].wires = a.into();
        self.g.faces.push(fc);
        let n = self.g.faces.len() - 1;
        let sh = self.g.shells.iter().position(|x| x.contains(&f)).ok_or("blend: a face without a shell")?;
        self.g.shells[sh].push(n);
        self.touched.push(n);
        Ok(())
    }

    /// Works one hole or boss into the finished blend: `line` is the contact line, `blend` the
    /// blend's face.
    pub(super) fn pass_over(&mut self, s: &Seg, o: &Over, line: usize, blend: usize) -> R<()> {
        let f = uses_of(&self.g, line).iter().map(|u| u.0).find(|&f| f != blend).ok_or("blend: edge lost")?;
        // Vertices on the hole's boundary, the later one on a common edge first.
        let p = o.cross.map(|(e, t, _)| self.g.edges[e].curve.as_ref().unwrap().at(t));
        let v = p.map(|p| self.vert(p, 0.0));
        let order = if o.cross[0].0 == o.cross[1].0 && o.cross[0].1 < o.cross[1].1 { [1, 0] } else { [0, 1] };
        for j in order {
            self.split_at(o.cross[j].0, o.cross[j].1, v[j]);
        }
        let lc = self.g.edges[line].clone();
        let c = lc.curve.as_ref().ok_or("blend: an edge without a curve")?;
        let t = p.map(|p| c.project(p, Some(0.5 * (lc.t0 + lc.t1))));
        for j in 0..2 {
            let off = dist(c.at(t[j]), p[j]);
            if off > 100.0 * self.tol {
                return Err("blend: a hole does not meet the contact line".into());
            }
            self.g.verts[v[j]].tol = self.g.verts[v[j]].tol.max(1.5 * off);
        }
        if !(lc.t0 < t[0] && t[0] < t[1] && t[1] < lc.t1) {
            return Err("blend: a hole reaches past the end of a blend".into());
        }
        let l2 = self.split_at(line, t[1], v[1]);
        let mid = self.split_at(line, t[0], v[0]);
        self.fresh.extend([line, mid, l2]);
        // The hole's boundary from one crossing to the other: the part in the strip and the rest.
        let g = &self.g;
        let head = |x: &(usize, bool)| if x.1 { g.edges[x.0].v0 } else { g.edges[x.0].v1 };
        let hw = g.faces[f].wires.iter().position(|w| w.iter().any(|x| x.0 == o.cross[0].0)).ok_or("blend: a hole's boundary is lost")?;
        let w = g.faces[f].wires[hw].clone();
        let chain = |from: usize, to: usize| -> R<Vec<(usize, bool)>> {
            let k = w.iter().position(|x| head(x) == from).ok_or("blend: a hole's boundary is broken")?;
            let mut l = Vec::new();
            for j in 0..w.len() {
                let x = w[(k + j) % w.len()];
                if j > 0 && head(&x) == to {
                    break;
                }
                l.push(x);
            }
            Ok(l)
        };
        let fw = g.faces[f].wires.iter().flatten().find(|x| x.0 == mid).ok_or("blend: edge lost")?.1;
        let (a, b) = if fw { (v[0], v[1]) } else { (v[1], v[0]) };
        // In the outer boundary itself: from the contact line on to the boss, along it, and back.
        let two = w.iter().position(|x| x.0 == mid).map(|k| {
            let mut w = w.clone();
            w.rotate_left(k);
            let n0 = (2..w.len()).find(|&j| head(&w[j]) == b)?;
            let n1 = (n0 + 1..w.len()).find(|&j| head(&w[j]) == a)?;
            Some([w[1..n0].to_vec(), w[n0..n1].to_vec(), w[n1..].to_vec()])
        });
        let (rest, near) = match &two {
            Some(t) => (Vec::new(), t.as_ref().ok_or("blend: a hole's boundary is broken")?[1].clone()),
            None => (chain(a, b)?, chain(b, a)?),
        };
        let inside = |l: &[(usize, bool)], sg: f64| l.iter().all(|x| {
            let ed = &g.edges[x.0];
            let c = ed.curve.as_ref().unwrap();
            (1..16).all(|k| sg * s.across(o.i, s.coords(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0)).1) > 0.0)
        });
        if !inside(&near, -1.0) || !inside(&rest, 1.0) {
            return Err("blend: a hole's boundary turns the wrong way".into());
        }
        // The face keeps the rest of the hole's boundary, now part of its outer one.
        if let Some(Some([y, _, z])) = two {
            self.g.faces[f].wires[hw] = y;
            self.g.faces[f].wires.push(z);
            let last = self.g.faces[f].wires.len() - 1;
            self.part_face(f, hw, last)?;
        } else {
            let fc = &mut self.g.faces[f];
            for w in fc.wires.iter_mut() {
                if let Some(k) = w.iter().position(|x| x.0 == mid) {
                    w.splice(k..=k, rest.iter().copied());
                }
            }
            fc.wires.remove(hw);
        }
        self.touched.push(f);
        if o.boss {
            let mut w: Vec<(usize, bool)> = near.iter().rev().map(|&(e, fw)| (e, !fw)).collect();
            w.push((mid, !fw));
            let fc = &self.g.faces[f];
            let nf = GFace { surf: fc.surf.clone(), rev: !fc.rev, wires: vec![w].into(), tol: fc.tol, tag: fc.tag };
            self.g.faces.push(nf);
            let n = self.g.faces.len() - 1;
            let sh = self.g.shells.iter().position(|x| x.contains(&f)).ok_or("blend: a face without a shell")?;
            self.g.shells[sh].push(n);
            self.touched.push(n);
            return Ok(());
        }
        // The wall below the hole loses what lies above the chamfer.
        let g = &self.g;
        let on: Vec<usize> = near.iter().map(|x| self.other_face(x.0, f)).collect::<R<_>>()?;
        let wall = on[0];
        if on.iter().any(|&x| x != wall) || self.made.contains(&wall) {
            return Err("blend: a chamfer cuts a hole with several walls".into());
        }
        let (e0, t0) = {
            let e = near.iter().map(|x| x.0).find(|&e| g.edges[e].v0 == v[0] || g.edges[e].v1 == v[0]).ok_or("blend: a hole's boundary is broken")?;
            (e, if g.edges[e].v0 == v[0] { g.edges[e].t0 } else { g.edges[e].t1 })
        };
        let hint = self.uv_on(e0, wall, t0);
        let (surf, rev) = (g.faces[blend].surf.clone(), g.faces[blend].rev);
        let phi = o.i as f64;
        let (cc, c0, c1, dev, pb) = self.cut(s, &surf, &self.g.faces[wall].surf, (phi, p[0]), (phi, p[1]), hint)?;
        if dist(cc.at(c0), p[0]).max(dist(cc.at(c1), p[1])).max(dev) > 50.0 * self.tol {
            return Err("blend: a hole's rim lies off its wall".into());
        }
        let pts: Vec<P3> = (0..=64).map(|k| cc.at(c0 + (c1 - c0) * k as f64 / 64.0)).collect();
        if pts[1..64].iter().any(|&q| { let x = (s.phi(s.coords(q).1) - phi).abs(); !(x > 0.0 && x < 0.98) }) {
            return Err("blend: a chamfer cuts a hole beyond its other side".into());
        }
        // The part of the wall taken away holds no other edge of it.
        let mut poly = pts.clone();
        let mut u = v[1];
        for _ in 0..near.len() {
            let &(e, _) = near.iter().find(|x| (g.edges[x.0].v0 == u) != (g.edges[x.0].v1 == u) && !poly.is_empty()).ok_or("blend: a hole's boundary is broken")?;
            let ed = &g.edges[e];
            let (a, b, z) = if ed.v0 == u { (ed.t0, ed.t1, ed.v1) } else { (ed.t1, ed.t0, ed.v0) };
            poly.extend((1..32).map(|k| ed.curve.as_ref().unwrap().at(a + (b - a) * k as f64 / 32.0)));
            u = z;
        }
        let mut skip: Vec<usize> = near.iter().map(|x| x.0).collect();
        skip.extend((0..g.edges.len()).filter(|&e| [g.edges[e].v0, g.edges[e].v1].iter().any(|x| v.contains(x))));
        crate::gfillet::check_regions(g, &[(wall, poly, skip)], self.tol)?;
        let e = self.edge((cc, c0, c1), v[0], v[1]);
        self.g.edges[e].tol = self.tol.max(1.5 * dev);
        if let Some(pb) = pb {
            self.g.edges[e].pcs.push((wall, pb, None));
        } else if !matches!(self.g.faces[wall].surf, Surface::Plane(_)) {
            return Err("blend: a cut without a parameter curve".into());
        }
        if !matches!(surf, Surface::Plane(_)) {
            // Beside the contact line's own parameters.
            let ed = &self.g.edges[mid];
            let h = ed.pcs.iter().find(|x| x.0 == blend).map(|x| x.1.at(ed.t0));
            let ed = &self.g.edges[e];
            let (pc, d) = pcurve(ed.curve.as_ref().unwrap(), ed.t0, ed.t1, &surf, 1e-9 * self.scale, h);
            if d > 50.0 * self.tol {
                return Err("blend: a hole's cut leaves the chamfer".into());
            }
            self.g.edges[e].pcs.push((blend, pc, None));
        }
        let mut bw = None;
        for x in self.g.faces[blend].wires.iter_mut().flatten() {
            if x.0 == mid {
                x.0 = e;
                bw = Some(x.1);
            }
        }
        let bw = bw.ok_or("blend: edge lost")?;
        let wrev = self.g.faces[wall].rev;
        let gone: Vec<usize> = near.iter().map(|x| x.0).collect();
        for w in self.g.faces[wall].wires.iter_mut() {
            let n = w.len();
            let Some(k) = (0..n).find(|&k| gone.contains(&w[k].0) && (!gone.contains(&w[(k + n - 1) % n].0) || n == gone.len())) else { continue };
            w.rotate_left(k);
            w.splice(..gone.len(), [(e, (bw == rev) != wrev)]);
            break;
        }
        self.touched.extend([wall, blend]);
        Ok(())
    }
}

/// The first zero of f from a on in direction `dir` (a sign), no further than `most`.
pub(super) fn root(f: &dyn Fn(f64) -> f64, a: f64, dir: f64, most: f64) -> Option<f64> {
    let n = 256;
    let pos = f(a) > 0.0;
    let at = |k: usize| a + dir * most * k as f64 / n as f64;
    let k = (1..=n).find(|&k| (f(at(k)) > 0.0) != pos)?;
    let (mut lo, mut hi) = (at(k - 1), at(k));
    for _ in 0..200 {
        let m = 0.5 * (lo + hi);
        if m == lo || m == hi {
            break;
        }
        if (f(m) > 0.0) == pos {
            lo = m;
        } else {
            hi = m;
        }
    }
    Some(0.5 * (lo + hi))
}
