//! Edges that are whole circles: the rim of a hole or a boss. They are divided into three arcs, a run
//! that closes, and the result is put together again.

use super::*;

/// Off: BZK_NO_BLEND_ROUND.
pub(super) fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_ROUND").is_none())
}

impl Ctx {
    /// Divides the picked closed circles; the picks then name the arcs.
    pub(super) fn open_circles(&mut self, picks: &mut Vec<usize>) -> R<()> {
        for k in 0..picks.len() {
            let e = picks[k];
            let ed = &self.g.edges[e];
            let Some(c @ Curve::Circle { .. }) = &ed.curve else { continue };
            if ed.v0 != ed.v1 || (ed.t1 - ed.t0 - TAU).abs() > 1e-9 {
                continue;
            }
            // The last third first: the edge keeps its start.
            let (c, t0) = (c.clone(), ed.t0);
            let mut arcs = [e; 3];
            for j in [2.0, 1.0] {
                let t = t0 + TAU * j / 3.0;
                let v = self.vert(c.at(t), 0.0);
                let x = self.split_at(e, t, v);
                picks.push(x);
                arcs[j as usize] = x;
                if let Some(l) = &mut self.legs {
                    if let Some(f) = l.on.iter().find(|x| x.0 == e).map(|x| x.1) {
                        l.on.push((x, f));
                    }
                }
            }
            self.opened.push(arcs);
        }
        Ok(())
    }

    /// One blend face round a whole circle that was divided: the contact lines made whole again, the
    /// section at the edge's own vertex as the seam.
    pub(super) fn whole_circle(&mut self, run: &[Seg], surfs: &[(Surface, bool, P2)], lines: &[[usize; 2]], joints: &[usize]) -> R<Option<usize>> {
        if run.len() != 3 || run.iter().any(|s| s.sweep.as_ref().is_some_and(|w| matches!(w.surf, Surface::Nurbs(_)) || w.t[0] != 0.0) || s.rim.is_some() || s.mitre[0]) || !self.opened.iter().any(|o| run.iter().all(|s| o.contains(&s.e))) {
            return Ok(None);
        }
        // The arc that starts at the edge's own vertex: the first one made from the edge keeps it.
        let arcs = *self.opened.iter().find(|o| o.contains(&run[0].e)).unwrap();
        let own = run.iter().position(|s| s.e == arcs[0]).unwrap();
        let k = if run[own].fwd { own } else { (own + 1) % 3 };
        let s = &run[k];
        let seam = joints[(k + 2) % 3];
        let (surf, rev, mid) = &surfs[k];
        let turned = |a: &Ax| match &s.path {
            Path::Arc { ax, .. } => Ax { o: a.o, z: ax.z, x: ax.x, y: ax.y },
            // Made round the axis from the start (`about`).
            _ => *a,
        };
        let surf = match surf {
            Surface::Torus(a, big, small) if *big > small * (1.0 + 1e-6) => Surface::Torus(turned(a), *big, *small),
            Surface::Cone(a, r, al) => Surface::Cone(turned(a), *r, *al),
            Surface::Cyl(a, r) if s.sweep.is_some() => Surface::Cyl(*a, *r),
            _ => return Ok(None),
        };
        let nf = self.g.faces.len();
        let v = |p: P3| near_period(&surf, surf.invert(p, Some(*mid)), *mid)[1];
        for i in 0..2 {
            let (l, gone) = (lines[k][i], [lines[(k + 1) % 3][i], lines[(k + 2) % 3][i]]);
            let c = self.g.edges[l].curve.clone().unwrap();
            let sf = self.g.faces[s.f[i]].surf.clone();
            let mut pcs = Vec::new();
            if !matches!(sf, Surface::Plane(_)) {
                let h = self.g.edges[l].pcs.iter().find(|x| x.0 == s.f[i]).map(|x| x.1.at(0.0)).ok_or("blend: a contact line without parameters")?;
                let (pc, dev) = pcurve(&c, 0.0, TAU, &sf, 1e-9 * self.scale, Some(h));
                if dev > 10.0 * self.tol {
                    return Err("blend: a contact line leaves its face".into());
                }
                pcs.push((s.f[i], pc, None));
            }
            pcs.push((nf, PCurve::Line { o: [0.0, v(c.at(0.0))], d: [1.0, 0.0] }, None));
            let v0 = self.g.edges[l].v0;
            let ed = &mut self.g.edges[l];
            (ed.t0, ed.t1, ed.v1, ed.pcs) = (0.0, TAU, v0, pcs.into());
            for w in self.g.faces[s.f[i]].wires.iter_mut() {
                w.retain(|x| !gone.contains(&x.0));
            }
        }
        let ed = &mut self.g.edges[seam];
        let c = ed.curve.as_ref().unwrap();
        let (a, b) = (v(c.at(ed.t0)), v(c.at(ed.t1)));
        let k0 = (b - a) / (ed.t1 - ed.t0);
        let at = |u: f64| PCurve::Line { o: [u, a - k0 * ed.t0], d: [0.0, k0] };
        // As every blend face: line 0 forward, the seam, line 1 back, the seam; turned round unless the
        // surface looks inwards.
        let [l0, l1] = lines[k];
        let (wire, pcs) = if *rev {
            (vec![(l0, true), (seam, true), (l1, false), (seam, false)], (nf, at(TAU), Some(at(0.0))))
        } else {
            (vec![(seam, true), (l1, true), (seam, false), (l0, false)], (nf, at(0.0), Some(at(TAU))))
        };
        ed.pcs = vec![pcs].into();
        self.g.faces.push(GFace { surf, rev: *rev, wires: vec![wire].into(), tol: self.tol, tag: 0 });
        let sh = self.g.shells.iter().position(|x| x.contains(&s.f[0])).ok_or("blend: a face without a shell")?;
        self.g.shells[sh].push(nf);
        Ok(Some(nf))
    }

    /// One blend face round a circle that was already in several arcs (the seams of the faces beside it
    /// end there): the contact lines keep their corners, the section at the first arc's start is the seam.
    pub(super) fn whole_ring(&mut self, run: &[Seg], surfs: &[(Surface, bool, P2)], lines: &[[usize; 2]], joints: &[usize]) -> R<Option<usize>> {
        let n = run.len();
        let plain = |s: &Seg| s.rim.is_none() && !s.part && !s.mitre[0] && !s.mitre[1] && match &s.sweep {
            Some(w) => !matches!(w.surf, Surface::Nurbs(_)) && w.cut.iter().all(|c| c.is_none()) && s.tip.is_none(),
            None => matches!(s.path, Path::Arc { .. }),
        };
        if crate::budget::env_on!("BZK_NO_BLEND_RING") || n < 2 || !run.iter().all(plain) || surfs.iter().any(|x| x.1 != surfs[0].1) {
            return Ok(None);
        }
        let turn: f64 = lines.iter().map(|l| self.g.edges[l[0]].t1 - self.g.edges[l[0]].t0).sum();
        let round = |l: usize| matches!(self.g.edges[l].curve, Some(Curve::Circle { .. }));
        if (turn - TAU).abs() > 1e-7 || !lines.iter().flatten().all(|&l| round(l)) {
            return Ok(None);
        }
        let ed = &self.g.edges[lines[0][0]];
        let c = ed.curve.as_ref().unwrap();
        for (k, s) in surfs.iter().enumerate().skip(1) {
            let l = &self.g.edges[lines[k][0]];
            if !crate::gunify::same(&surfs[0].0, &s.0, l.curve.as_ref().unwrap().at(l.t0), self.scale) {
                return Ok(None);
            }
        }
        // Counted along the run from its first joint.
        let (p, along) = c.d1(ed.t0);
        let turned = |a: &Ax| {
            let w = sub(p, a.o);
            let x = unit(sub(w, mul(a.z, dot(w, a.z))));
            let z = if dot(cross(a.z, x), along) < 0.0 { mul(a.z, -1.0) } else { a.z };
            (Ax { o: a.o, z, x, y: cross(z, x) }, dot(z, a.z))
        };
        let surf = match &surfs[0].0 {
            Surface::Torus(a, big, small) if *big > small * (1.0 + 1e-6) => Surface::Torus(turned(a).0, *big, *small),
            Surface::Cone(a, r, al) => { let (a, s) = turned(a); Surface::Cone(a, *r, al * s) }
            Surface::Cyl(a, r) => Surface::Cyl(turned(a).0, *r),
            _ => return Ok(None),
        };
        let mid = |p: P3, near: f64| { let w = surf.invert(p, None); near_period(&surf, w, [w[0], near])[1] };
        let seam = joints[n - 1];
        let sc = self.g.edges[seam].curve.clone().ok_or("blend: a section without a curve")?;
        let (t0, t1) = (self.g.edges[seam].t0, self.g.edges[seam].t1);
        let m = mid(sc.at(0.5 * (t0 + t1)), 0.0);
        let (a, b) = (mid(sc.at(t0), m), mid(sc.at(t1), m));
        let nf = self.g.faces.len();
        for i in 0..2 {
            let mut u = 0.0;
            let v = if i == 0 { a } else { b };
            for l in lines {
                let ed = &mut self.g.edges[l[i]];
                ed.pcs.push((nf, PCurve::Line { o: [u - ed.t0, v], d: [1.0, 0.0] }, None));
                u += ed.t1 - ed.t0;
            }
        }
        // The turn of the surface may be the other way than the first piece's: then its normal is too.
        let rev = {
            let (old, q) = (&surfs[0].0, sc.at(0.5 * (t0 + t1)));
            let n = |s: &Surface| { let w = s.invert(q, None); s.normal(w[0], w[1]) };
            surfs[0].1 ^ (dot(n(old), n(&surf)) < 0.0)
        };
        let k0 = (b - a) / (t1 - t0);
        let at = |u: f64| PCurve::Line { o: [u, a - k0 * t0], d: [0.0, k0] };
        let (fore, back) = (lines.iter().map(|l| (l[0], true)).collect::<Vec<_>>(), lines.iter().rev().map(|l| (l[1], false)).collect::<Vec<_>>());
        // As the blend faces of single pieces: the first face is to the left of the run.
        let mut wire = fore;
        wire.push((seam, true));
        wire.extend(back);
        wire.push((seam, false));
        let pcs = if rev {
            (nf, at(TAU), Some(at(0.0)))
        } else {
            wire = wire.into_iter().rev().map(|(e, fw)| (e, !fw)).collect();
            (nf, at(0.0), Some(at(TAU)))
        };
        self.g.edges[seam].pcs = vec![pcs].into();
        self.g.faces.push(GFace { surf, rev, wires: vec![wire].into(), tol: self.tol, tag: 0 });
        let sh = self.g.shells.iter().position(|x| x.contains(&run[0].f[0])).ok_or("blend: a face without a shell")?;
        self.g.shells[sh].push(nf);
        Ok(Some(nf))
    }
}
