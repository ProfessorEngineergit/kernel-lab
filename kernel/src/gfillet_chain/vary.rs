//! A radius that changes linearly along a straight edge between two planes.
//!
//! The balls touch both planes, so their centres lie on a line through the point of the edge's line
//! where the radius is zero: their envelope is a cone with its tip there. It touches the planes
//! along two lines from the tip, at the distance a ball of the radius there has in every section.
//! A flat face at an end cuts the cone in a conic, whose tangents at the two contacts lie in the
//! planes and so meet in the old vertex: a rational quadratic with the vertex as its middle pole. Other
//! faces are met ruling by ruling.

use super::*;

pub(crate) fn blend_linear(g: &GBrep, edges: &[(usize, [f64; 2])], scale: f64, tol: f64) -> R<GBrep> {
    let mut c = Ctx { g: g.clone(), fillet: true, size: 0.0, scale, tol, made: Vec::new(), touched: Vec::new(), fresh: Vec::new(), corners: Vec::new(), legs: None, opened: Vec::new() };
    let mut verts: Vec<usize> = edges.iter().flat_map(|x| [g.edges[x.0].v0, g.edges[x.0].v1]).collect();
    verts.sort_unstable();
    if verts.windows(2).any(|w| w[0] == w[1]) {
        return Err("blend: edges with a changing radius share a vertex".into());
    }
    for &(e, r) in edges {
        c.taper(e, r)?;
    }
    c.check()?;
    crate::gfillet::compact(&mut c.g);
    c.g.fix_tolerances();
    Ok(c.g)
}

impl Ctx {
    fn taper(&mut self, e: usize, [ra, rb]: [f64; 2]) -> R<()> {
        // The tests for other parts of the solid take the larger radius all along.
        self.size = ra.max(rb);
        let s = self.seg(e, self.g.edges[e].v0, true)?;
        let Path::Line { p, d, .. } = s.path else { return Err("blend: a changing radius on a curved edge".into()) };
        if s.f.iter().any(|&f| !matches!(self.g.faces[f].surf, Surface::Plane(_))) {
            return Err("blend: a changing radius beside a curved face".into());
        }
        let k = (rb - ra) / s.len;
        let r = |a: f64| ra + k * a;
        let mid = unit(add(s.vec_at(0.0, s.d[0]), s.vec_at(0.0, s.d[1])));
        // The centres' line, per length of the edge; the contacts.
        let go = madd(d, mid, k / s.half.sin());
        let centre = |a: f64| madd(madd(p, d, a), mid, r(a) / s.half.sin());
        let on = |a: f64, i: usize| madd(madd(p, d, a), s.vec_at(0.0, s.d[i]), r(a) / s.half.tan());
        let o = centre(0.5 * s.len);
        let (rm, l) = (r(0.5 * s.len), len(go));
        let sin = k.abs() / l;
        if sin > 0.9 {
            return Err("blend: the radius changes too fast".into());
        }
        let z = mul(go, if k < 0.0 { -1.0 / l } else { 1.0 / l });
        // The parameters count from the middle of the blend.
        let x = unit(sub(mul(z, dot(mid, z)), mid));
        let ax = Ax { o, z, x, y: cross(z, x) };
        let cos = (1.0 - sin * sin).sqrt();
        let surf = if k.abs() * s.len < 1e-9 * self.scale { Surface::Cyl(ax, rm) } else { Surface::Cone(ax, rm / cos, sin.asin()) };
        let out = |q: P3| {
            let w = ax.local(q);
            w[0].hypot(w[1]) - (rm / cos + w[2] * sin / cos)
        };

        // Every ruling runs from the balls' centres in one direction: from the one plane's normal to the
        // other's about the axis.
        let normal = |x: f64| {
            let [n0, n1] = [0, 1].map(|i| unit(sub(on(0.0, i), centre(0.0))));
            let lift = dot(n0, z);
            let (u, w) = (madd(n0, z, -lift), madd(n1, z, -lift));
            let v = cross(z, u);
            let (sa, ca) = (x * dot(w, v).atan2(dot(w, u))).sin_cos();
            add(mul(z, lift), add(mul(u, ca), mul(v, sa)))
        };

        let old = self.g.clone();
        let live = live_edges(&old);
        let mut ends = [[[0.0; 3]; 2]; 2];
        let mut cuts = Vec::new();
        for end in 0..2 {
            let (h, side) = self.end_wall(&s, end)?;
            let Surface::Plane(w) = old.faces[h].surf else {
                let c = self.curved_end(&s, end, h, side, [0, 1].map(|i| [on(0.0, i), on(s.len, i)]), &surf, &|x, a| madd(centre(a), normal(x), r(a)))?;
                ends[end] = [c.0.at(c.1), c.0.at(c.2)];
                cuts.push(c);
                continue;
            };
            for i in 0..2 {
                let (q0, q1) = (on(0.0, i), on(s.len, i));
                let a = dot(sub(w.o, q0), w.z) / dot(sub(q1, q0), w.z) * s.len;
                if !a.is_finite() || (a - s.span[end]).abs() > 0.5 * s.len || r(a) < 10.0 * self.tol {
                    return Err("blend: the ends of a blend meet".into());
                }
                ends[end][i] = on(a, i);
            }
            // The point of the conic on the line from the chord's middle to the vertex: its weight.
            let v = old.verts[s.v[end]].p;
            let [a, b] = ends[end];
            let m = mul(add(a, b), 0.5);
            let (mut lo, mut hi) = (0.0, 1.0);
            if out(m) >= 0.0 || out(v) <= 0.0 {
                return Err("blend: a wall too slanted for the blend".into());
            }
            for _ in 0..100 {
                let x = 0.5 * (lo + hi);
                if out(madd(m, sub(v, m), x)) < 0.0 {
                    lo = x;
                } else {
                    hi = x;
                }
            }
            let c = Nurbs::new(2, &[a, v, b], Some(&[1.0, lo / (1.0 - lo), 1.0]), &[0.0, 1.0], &[3, 3]);
            cuts.push((Curve::Nurbs(Shared::new(c)), 0.0, 1.0));
        }
        let lines = [0, 1].map(|i| {
            let (a, b) = (ends[0][i], ends[1][i]);
            self.edge((Curve::Line { p: a, d: unit(sub(b, a)) }, 0.0, dist(a, b)), usize::MAX, usize::MAX)
        });
        if (0..2).any(|i| dot(sub(ends[1][i], ends[0][i]), d) < 1e-3 * s.len) {
            return Err("blend: the ends of a blend meet".into());
        }
        for i in 0..2 {
            let (f, w, pos, _) = uses_of(&self.g, e).into_iter().find(|u| u.0 == s.f[i]).ok_or("blend: edge lost")?;
            self.g.faces[f].wires[w][pos].0 = lines[i];
            self.touched.push(f);
        }
        let mut regions = Vec::new();
        let mut caps = Vec::new();
        for (end, cut) in cuts.into_iter().enumerate() {
            caps.push(self.close_end(&s, end, ends[end], cut, &mut regions)?);
        }
        for i in 0..2 {
            let ed = &mut self.g.edges[lines[i]];
            (ed.v0, ed.v1) = (caps[0].v[i], caps[1].v[i]);
            let mut poly: Vec<P3> = caps[0].side[i].iter().rev().copied().collect();
            poly.extend(&caps[1].side[i]);
            let mut skip = vec![e];
            skip.extend(s.v.iter().flat_map(|&v| at_vertex(&old, &live, v)));
            regions.push((s.f[i], poly, skip));
        }
        crate::gfillet::check_regions(&old, &regions, self.tol)?;
        self.clear_corner(&[s.clone()], &old, &live, &[])?;

        // As in a run: line 0 back, the first cut, line 1, the second cut back.
        let (c0, c1) = (caps[0].cuts[0].0, caps[1].cuts[0].0);
        let uses: Vec<Use> = [(c0, true), (lines[1], true), (c1, false), (lines[0], false)]
            .into_iter()
            .map(|(e, fw)| {
                let ed = &self.g.edges[e];
                let c = ed.curve.as_ref().unwrap();
                let pc = pcurve(c, ed.t0, ed.t1, &surf, 1e-9 * self.scale, Some(near_period(&surf, surf.invert(c.at(ed.t0), None), [0.0; 2]))).0;
                let (a, b) = (pc.at(ed.t0), pc.at(ed.t1));
                let (v0, v1, uv0, uv1) = if fw { (ed.v0, ed.v1, a, b) } else { (ed.v1, ed.v0, b, a) };
                Use { e, fw, pc, pc2: None, v0, v1, uv0, uv1 }
            })
            .collect();
        let nf = crate::gbool::faces_from_uses(&mut self.g, &surf, false, self.tol, &uses, self.scale)?;
        let [nf] = nf[..] else { return Err("blend: the blend face did not close".into()) };
        let sh = self.g.shells.iter().position(|x| x.contains(&s.f[0])).ok_or("blend: a face without a shell")?;
        self.g.shells[sh].push(nf);
        self.made.push(nf);
        Ok(())
    }

    /// The cut by a wall that is not flat, between the points where the contact lines (two points of each)
    /// meet its edges; `at` gives the blend's point at x across and a along the edge.
    #[allow(clippy::too_many_arguments)]
    fn curved_end(&self, s: &Seg, end: usize, h: usize, side: [usize; 2], on: [[P3; 2]; 2], surf: &Surface, at: &dyn Fn(f64, f64) -> P3) -> R<(Curve, f64, f64)> {
        let g = &self.g;
        let v = s.v[end];
        let mut q = [[0.0; 3]; 2];
        let mut a = [0.0; 2];
        let mut hint = [0.0; 2];
        for i in 0..2 {
            let [p, z] = on[i];
            let l = unit(sub(z, p));
            // Off the contact line in its plane.
            let off = cross(l, unit(cross(l, sub(g.verts[v].p, p))));
            let ed = &g.edges[side[i]];
            let t = first_crossing(ed, v, s.t, &|x| dot(sub(x, p), off), &|_| true).flatten().ok_or("blend: the blend runs past a side edge")?;
            q[i] = ed.curve.as_ref().ok_or("blend: a side edge has no curve")?.at(t);
            a[i] = dot(sub(q[i], p), l) / dist(p, z) * s.len;
            if i == 0 {
                hint = self.uv_on(side[0], h, t);
            }
        }
        // By lengths along the rulings, which all have the same measure.
        let k = dist(at(0.0, 0.0), at(0.0, s.len)) / s.len;
        let xe = crate::gfillet::cut_on(surf, &|x, w| at(x, w / k), (a[0] * k, a[1] * k), &g.faces[h].surf, q[0], q[1], hint, self.scale)?;
        if xe.dev > 50.0 * self.tol {
            return Err("blend: an edge at an end lies off its face".into());
        }
        Ok((xe.curve, 0.0, xe.t1))
    }
}
