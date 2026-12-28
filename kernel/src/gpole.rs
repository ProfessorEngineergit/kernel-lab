//! Spheres turned so that their poles are out of the way. A ball corner between three rounds is mostly written with a pole of
//! its sphere in one of its corners, where the parameters are of no use for telling directions. About an axis square to the
//! middle of the face it is a patch like any other.

use crate::gbrep::*;
use crate::geom::*;

/// The body with every sphere's patch that has a pole on its boundary, and keeps well within half the sphere, on an axis away
/// from it; None if it has none.
pub(crate) fn elsewhere(g: &GBrep) -> Option<GBrep> {
    if crate::budget::env_on!("BZK_NO_POLE_TURN") {
        return None;
    }
    let mut out: Option<GBrep> = None;
    for (f, face) in g.faces.iter().enumerate() {
        let Surface::Sphere(a, r) = &face.surf else { continue };
        let [wire] = face.wires.as_slice() else { continue };
        let pole = |e: usize| g.edges[e].curve.is_none();
        let twice = |e: usize| wire.iter().filter(|x| x.0 == e).count() > 1;
        if !wire.iter().any(|x| pole(x.0)) {
            continue;
        }
        if wire.iter().all(|x| pole(x.0) || twice(x.0)) {
            // The whole ball: any other axis.
            out.get_or_insert_with(|| g.clone()).turn_ball(f);
            continue;
        }
        // (The seam of a cap goes with its pole.)
        let mut dirs: Vec<P3> = Vec::new();
        for ed in wire.iter().filter(|x| !pole(x.0) && !twice(x.0)).map(|x| &g.edges[x.0]) {
            let c = ed.curve.as_ref()?;
            dirs.extend((0..=24).map(|i| unit(sub(c.at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / 24.0), a.o))));
        }
        let m = unit(dirs.iter().fold([0.0; 3], |s, d| add(s, *d)));
        // The part within the boundary, not the rest of the sphere: known where that part has the middle.
        if !(dirs.iter().all(|d| dot(*d, m) > 0.2)) || !holds_middle(g, f, madd(a.o, m, *r)) {
            continue;
        }
        // Of the axes square to the middle the one furthest from the boundary's corners.
        let (x, y) = { let t = if m[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }; let x = unit(cross(m, t)); (x, cross(m, x)) };
        let z = (0..12).map(|i| { let w = std::f64::consts::PI * i as f64 / 12.0; add(mul(x, w.cos()), mul(y, w.sin())) })
            .min_by(|p, q| { let far = |z: &P3| dirs.iter().map(|d| dot(*d, *z).abs()).fold(0.0, f64::max); far(p).total_cmp(&far(q)) })?;
        if !(dirs.iter().all(|d| dot(*d, z).abs() < 0.98)) {
            continue;
        }
        let surf = Surface::Sphere(Ax::new(a.o, z, Some(mul(m, -1.0))), *r);
        let mut n = out.clone().unwrap_or_else(|| g.clone());
        let kept: Vec<(usize, bool)> = wire.iter().copied().filter(|x| !pole(x.0) && !twice(x.0)).collect();
        let mut fine = true;
        for &(e, _) in &kept {
            let ed = &g.edges[e];
            // The middle is half a turn from the seam, so the parameters run on without a jump.
            let (pc, dev) = pcurve(ed.curve.as_ref()?, ed.t0, ed.t1, &surf, 1e-8, None);
            let turns = (0..=8).map(|i| pc.at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / 8.0)[0]).any(|u| !(u > 0.05 && u < std::f64::consts::TAU - 0.05));
            fine &= !turns && dev <= 2.0 * ed.tol.max(1e-7);
            let x = &mut n.edges[e];
            x.tol = x.tol.max(1.01 * dev);
            x.pcs.retain(|p| p.0 != f);
            x.pcs.push((f, pc, None));
        }
        if !fine {
            continue;
        }
        n.faces[f].surf = surf;
        n.faces[f].wires = vec![kept].into();
        out = Some(n);
    }
    let mut n = out?;
    // The poles' edges are gone.
    let mut used = vec![false; n.edges.len()];
    for &(e, _) in n.faces.iter().flat_map(|f| f.wires.iter().flatten()) {
        used[e] = true;
    }
    let mut new = vec![0; used.len()];
    let mut k = 0;
    for (e, u) in used.iter().enumerate() {
        new[e] = k;
        k += *u as usize;
    }
    let mut i = 0;
    n.edges.retain(|_| { i += 1; used[i - 1] });
    for x in n.faces.iter_mut().flat_map(|f| f.wires.iter_mut().flatten()) {
        x.0 = new[x.0];
    }
    let mut at = vec![usize::MAX; n.verts.len()];
    n.edges.iter().for_each(|d| (at[d.v0], at[d.v1]) = (0, 0));
    let mut i = 0;
    for a in at.iter_mut().filter(|a| **a == 0) {
        *a = i;
        i += 1;
    }
    let mut i = 0;
    n.verts.retain(|_| { i += 1; at[i - 1] != usize::MAX });
    n.edges.iter_mut().for_each(|d| (d.v0, d.v1) = (at[d.v0], at[d.v1]));
    n.fix_tolerances();
    Some(n)
}

impl GBrep {
    /// A face that is a whole sphere, with its seam and poles, turned to an axis along no direction parts are drawn in.
    fn turn_ball(&mut self, f: usize) {
        let Surface::Sphere(a, r) = &self.faces[f].surf else { return };
        let (a, r) = (*a, *r);
        let z = unit(add(add(mul(a.x, 0.3719), mul(a.y, 0.6143)), mul(a.z, 0.6959)));
        let to = Ax::new(a.o, z, Some(sub(mul(a.x, 0.8177), mul(a.y, 0.5411))));
        let dir = |d: P3| add(add(mul(to.x, dot(d, a.x)), mul(to.y, dot(d, a.y))), mul(to.z, dot(d, a.z)));
        let mut vs = Vec::new();
        let mut es: Vec<usize> = self.faces[f].wires[0].iter().map(|x| x.0).collect();
        es.sort_unstable();
        es.dedup();
        if !es.iter().all(|&e| matches!(&self.edges[e].curve, None | Some(Curve::Circle { .. }))) {
            return;
        }
        for e in es {
            let ed = &mut self.edges[e];
            vs.extend([ed.v0, ed.v1]);
            if let Some(Curve::Circle { ax, .. }) = &mut ed.curve {
                *ax = Ax { o: ax.o, z: dir(ax.z), x: dir(ax.x), y: dir(ax.y) };
            }
        }
        vs.sort_unstable();
        vs.dedup();
        for v in vs {
            self.verts[v].p = add(a.o, dir(sub(self.verts[v].p, a.o)));
        }
        self.faces[f].surf = Surface::Sphere(to, r);
    }
}

/// Whether a point of face f's surface lies in the face, by the winding of its boundary in the parameters it has now.
fn holds_middle(g: &GBrep, f: usize, p: P3) -> bool {
    let face = &g.faces[f];
    let q = face.surf.invert(p, None);
    let mut poly: Vec<P2> = Vec::new();
    for &(e, fw) in &face.wires[0] {
        let ed = &g.edges[e];
        let Some(x) = ed.pcs.iter().find(|p| p.0 == f) else { return false };
        for i in 0..32 {
            let x_ = i as f64 / 32.0;
            let t = if fw { ed.t0 + (ed.t1 - ed.t0) * x_ } else { ed.t1 - (ed.t1 - ed.t0) * x_ };
            let mut u = x.1.at(t);
            if let Some(l) = poly.last() {
                u[0] += std::f64::consts::TAU * ((l[0] - u[0]) / std::f64::consts::TAU).round();
            }
            poly.push(u);
        }
    }
    // On one of the turns next to it.
    [-1.0, 0.0, 1.0].iter().any(|k| {
        let q = [q[0] + k * std::f64::consts::TAU, q[1]];
        let mut inside = false;
        for i in 0..poly.len() {
            let (a, b) = (poly[i], poly[(i + 1) % poly.len()]);
            if (a[1] > q[1]) != (b[1] > q[1]) && q[0] < a[0] + (b[0] - a[0]) * (q[1] - a[1]) / (b[1] - a[1]) {
                inside = !inside;
            }
        }
        inside
    })
}
