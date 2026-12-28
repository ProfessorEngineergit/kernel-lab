//! Seams moved out of the way. Where a full turn of coaxial faces (cylinders, cones, spheres,
//! tori) is cut open, along a seam or along the lines between its halves, is bookkeeping, not
//! shape: turning the faces with all their edges about their own axis changes no point set, and
//! every parameter curve stays valid. A boolean that meets such an edge in a special position (a
//! seam through the point where two equal pipes cross) is tried again with the edges elsewhere.

use crate::gbrep::GBrep;
use crate::geom::*;

/// The solid with every free full turn of coaxial faces rotated by `angle` about its axis; None
/// if it has none.
///
/// Where another angle takes those edges clear of the `other` solid altogether, that one: they then leave no
/// corners behind on the edges of the result.
pub(crate) fn turned(g: &GBrep, angle: f64, other: &GBrep) -> Option<GBrep> {
    let (lo, hi) = crate::gprim::bbox(other);
    let margin = 1e-3 * dist(lo, hi);
    let clear = |p: P3| (0..3).any(|k| p[k] < lo[k] - margin || p[k] > hi[k] + margin);
    let nf = g.faces.len();
    let mut faces_of: Vec<Vec<usize>> = vec![Vec::new(); g.edges.len()];
    let mut edges_at: Vec<Vec<usize>> = vec![Vec::new(); g.verts.len()];
    for (f, fc) in g.faces.iter().enumerate() {
        for &(e, _) in fc.wires.iter().flatten() {
            if !faces_of[e].contains(&f) {
                faces_of[e].push(f);
            }
        }
    }
    for (e, ed) in g.edges.iter().enumerate() {
        edges_at[ed.v0].push(e);
        edges_at[ed.v1].push(e);
    }
    let axis = |s: &Surface| -> Option<(P3, P3)> {
        match s {
            Surface::Cyl(a, _) | Surface::Cone(a, _, _) | Surface::Sphere(a, _) | Surface::Torus(a, _, _) => Some((a.o, unit(a.z))),
            _ => None,
        }
    };
    let same = |(o, z): (P3, P3), (p, w): (P3, P3)| -> bool {
        let r = sub(p, o);
        len(cross(z, w)) < 1e-12 && len(sub(r, mul(z, dot(r, z)))) < 1e-9 * (1.0 + len(r))
    };
    let mut out: Option<GBrep> = None;
    let mut seen = vec![false; nf];
    for f0 in 0..nf {
        let Some(ax) = axis(&g.faces[f0].surf) else { continue };
        if seen[f0] {
            continue;
        }
        // The coaxial faces connected to it.
        let mut set = vec![f0];
        seen[f0] = true;
        let mut i = 0;
        while i < set.len() {
            for &(e, _) in g.faces[set[i]].wires.iter().flatten() {
                for &h in &faces_of[e] {
                    if !seen[h] && axis(&g.faces[h].surf).is_some_and(|b| same(ax, b)) {
                        seen[h] = true;
                        set.push(h);
                    }
                }
            }
            i += 1;
        }
        let mut es: Vec<usize> = set.iter().flat_map(|&f| g.faces[f].wires.iter().flatten().map(|x| x.0)).collect();
        es.sort_unstable();
        es.dedup();
        let inset = |e: usize| es.binary_search(&e).is_ok();
        // Every other face at these edges: a plane across the axis, whose wire there is made of
        // circles about the axis alone.
        let ring = |e: usize| match &g.edges[e].curve {
            Some(Curve::Circle { ax: c, .. }) => same(ax, (c.o, unit(c.z))) || same(ax, (c.o, mul(unit(c.z), -1.0))),
            _ => false,
        };
        let free = es.iter().all(|&e| {
            faces_of[e].iter().all(|&h| {
                set.contains(&h)
                    || (ring(e)
                        && matches!(&g.faces[h].surf, Surface::Plane(p) if len(cross(unit(p.z), ax.1)) < 1e-12)
                        && g.faces[h].wires.iter().filter(|w| w.iter().any(|x| x.0 == e)).all(|w| w.iter().all(|x| inset(x.0) && ring(x.0))))
            })
        });
        let mut vs: Vec<usize> = es.iter().flat_map(|&e| [g.edges[e].v0, g.edges[e].v1]).collect();
        vs.sort_unstable();
        vs.dedup();
        if !free || !vs.iter().all(|&v| edges_at[v].iter().all(|&e| inset(e))) {
            continue;
        }
        let (o, z) = ax;
        let across: Vec<P3> = es.iter().filter(|&&e| !ring(e)).filter_map(|&e| g.edges[e].curve.as_ref().map(|c| (c, &g.edges[e]))).flat_map(|(c, ed)| (0..=4).map(move |k| c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 4.0))).collect();
        let angle = (0..8).map(|k| angle + std::f64::consts::TAU * k as f64 / 8.0).find(|&x| across.iter().all(|&p| clear(add(o, rotv(sub(p, o), z, x))))).unwrap_or(angle);
        let r = out.get_or_insert_with(|| g.clone());
        let dir = |w: P3| rotv(w, z, angle);
        let pt = |p: P3| add(o, rotv(sub(p, o), z, angle));
        let m = Motion { pt: &pt, dir: &dir };
        for &f in &set {
            r.faces[f].surf = g.faces[f].surf.moved(&m);
        }
        for &e in &es {
            if let Some(c) = &g.edges[e].curve {
                r.edges[e].curve = Some(c.moved(&m));
            }
        }
        for &v in &vs {
            r.verts[v].p = pt(g.verts[v].p);
        }
    }
    out
}

/// The solid with the seams of round faces moved into the middle of the widest gap between the
/// other boundaries there (holes, bosses); None if no seam moves. The surfaces turn with their
/// seams and rims, everything else stays where it is and only its parameters shift.
pub(crate) fn into_gaps(g: &GBrep) -> Option<GBrep> {
    use std::f64::consts::TAU;
    let mut at: Vec<Vec<usize>> = vec![Vec::new(); g.verts.len()];
    for (e, ed) in g.edges.iter().enumerate() {
        at[ed.v0].push(e);
        at[ed.v1].push(e);
    }
    let mut uses: Vec<Vec<usize>> = vec![Vec::new(); g.edges.len()];
    for (f, fc) in g.faces.iter().enumerate() {
        for &(e, _) in fc.wires.iter().flatten() {
            uses[e].push(f);
        }
    }
    let axis = |f: usize| match &g.faces[f].surf {
        Surface::Cyl(a, _) | Surface::Cone(a, _, _) | Surface::Sphere(a, _) | Surface::Torus(a, _, _) => Some((a.o, unit(a.z))),
        _ => None,
    };
    let same = |(o, z): (P3, P3), (p, w): (P3, P3)| {
        let r = sub(p, o);
        len(cross(z, w)) < 1e-12 && len(sub(r, mul(z, dot(r, z)))) < 1e-9 * (1.0 + len(r))
    };
    let mut out: Option<GBrep> = None;
    let mut seen = vec![false; g.faces.len()];
    for f0 in 0..g.faces.len() {
        let Some(ax) = axis(f0) else { continue };
        if seen[f0] {
            continue;
        }
        let seam = |e: usize| uses[e].len() == 2 && uses[e][0] == uses[e][1];
        let ring = |e: usize| match &g.edges[e].curve {
            Some(Curve::Circle { ax: c, .. }) => same(ax, (c.o, unit(c.z))) || same(ax, (c.o, mul(unit(c.z), -1.0))),
            Some(_) => false,
            None => true,
        };
        // The coaxial faces whose seams meet, and the wires that turn with them.
        let mut set = vec![f0];
        seen[f0] = true;
        let mut turning: Vec<usize> = Vec::new();
        let mut i = 0;
        while i < set.len() {
            for w in g.faces[set[i]].wires.iter().filter(|w| w.iter().any(|u| seam(u.0))) {
                for &(e, _) in w {
                    turning.push(e);
                    for &h in uses[e].iter().filter(|&&h| axis(h).is_some_and(|b| same(ax, b))) {
                        if !seen[h] {
                            seen[h] = true;
                            set.push(h);
                        }
                    }
                }
            }
            i += 1;
        }
        turning.sort_unstable();
        turning.dedup();
        let turns = |e: usize| turning.binary_search(&e).is_ok();
        let ends = |e: usize| [g.edges[e].v0, g.edges[e].v1];
        let free = !turning.is_empty()
            && turning.iter().all(|&e| (seam(e) || ring(e)) && ends(e).iter().all(|&v| at[v].iter().all(|&x| turns(x))))
            && turning.iter().flat_map(|&e| &uses[e]).all(|h| set.contains(h) || matches!(g.faces[*h].surf, Surface::Plane(_)))
            && set.iter().all(|&f| g.faces[f].wires.iter().all(|w| w.iter().all(|u| turns(u.0)) || !w.iter().any(|u| turns(u.0))));
        if !free {
            continue;
        }
        // Where the other wires lie, as angles from the first face's x axis.
        let x0 = |f: usize| -> f64 {
            let (a, b) = match (&g.faces[f].surf, &g.faces[f0].surf) {
                (
                    Surface::Cyl(a, _) | Surface::Cone(a, _, _) | Surface::Sphere(a, _) | Surface::Torus(a, _, _),
                    Surface::Cyl(b, _) | Surface::Cone(b, _, _) | Surface::Sphere(b, _) | Surface::Torus(b, _, _),
                ) => (a, b),
                _ => unreachable!(),
            };
            dot(a.x, cross(b.z, b.x)).atan2(dot(a.x, b.x))
        };
        let turned_over = set.iter().any(|&f| dot(axis(f).unwrap().1, ax.1) < 0.0);
        let on = |e: usize, f: usize| g.edges[e].pcs.iter().find(|p| p.0 == f);
        let mut taken: Vec<[f64; 2]> = Vec::new();
        let mut known = !turned_over;
        for &f in &set {
            for w in g.faces[f].wires.iter().filter(|w| !w.iter().any(|u| turns(u.0))) {
                let mut r = [f64::INFINITY, f64::NEG_INFINITY];
                for &(e, _) in w {
                    let Some((_, pc, None)) = on(e, f) else {
                        known = false;
                        continue;
                    };
                    for k in 0..=32 {
                        let u = pc.at(g.edges[e].t0 + (g.edges[e].t1 - g.edges[e].t0) * k as f64 / 32.0)[0] + x0(f);
                        r = [r[0].min(u), r[1].max(u)];
                    }
                }
                let lo = r[0].rem_euclid(TAU);
                taken.push([lo, lo + r[1] - r[0]]);
            }
        }
        if !known || taken.is_empty() {
            continue;
        }
        taken.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let mut gap = [0.0, 0.0];
        let mut end = taken.iter().map(|r| r[1] - TAU).fold(f64::NEG_INFINITY, f64::max);
        for r in &taken {
            if r[0] - end > gap[1] - gap[0] {
                gap = [end, r[0]];
            }
            end = end.max(r[1]);
        }
        let Some(&s0) = turning.iter().find(|&&e| seam(e)) else { continue };
        let Some((f, pc, _)) = g.edges[s0].pcs.first() else { continue };
        if gap[1] - gap[0] < 0.05 {
            continue;
        }
        let from = pc.at(g.edges[s0].t0)[0] + x0(*f);
        let angle = 0.5 * (gap[0] + gap[1]) - from;
        let angle = angle - (angle / TAU).round() * TAU;
        if angle.abs() < 1e-3 {
            continue;
        }
        let r = out.get_or_insert_with(|| g.clone());
        let (o, z) = ax;
        let dir = |w: P3| rotv(w, z, angle);
        let pt = |p: P3| add(o, rotv(sub(p, o), z, angle));
        let m = Motion { pt: &pt, dir: &dir };
        for &f in &set {
            r.faces[f].surf = g.faces[f].surf.moved(&m);
            // The turning wires keep their parameters; the others come into the same period.
            let mut lo = f64::INFINITY;
            for &(e, _) in g.faces[f].wires.iter().flatten().filter(|u| turns(u.0)) {
                for (_, a, b) in g.edges[e].pcs.iter().filter(|p| p.0 == f) {
                    for p in std::iter::once(a).chain(b) {
                        lo = lo.min(p.at(g.edges[e].t0)[0]).min(p.at(g.edges[e].t1)[0]);
                    }
                }
            }
            for w in g.faces[f].wires.iter().filter(|w| !w.iter().any(|u| turns(u.0))) {
                let e0 = &g.edges[w[0].0];
                let u = on(w[0].0, f).unwrap().1.at(0.5 * (e0.t0 + e0.t1))[0] - angle;
                let du = -angle - ((u - lo) / TAU).floor() * TAU;
                for &(e, _) in w {
                    for p in r.edges[e].pcs.iter_mut().filter(|p| p.0 == f) {
                        p.1 = p.1.shifted(du, 0.0);
                    }
                }
            }
        }
        let mut vs: Vec<usize> = turning.iter().flat_map(|&e| ends(e)).collect();
        vs.sort_unstable();
        vs.dedup();
        for &e in &turning {
            r.edges[e].curve = g.edges[e].curve.as_ref().map(|c| c.moved(&m));
            // On a plane parameters follow from the curve.
            r.edges[e].pcs.retain(|p| set.contains(&p.0));
        }
        for v in vs {
            r.verts[v].p = pt(g.verts[v].p);
        }
    }
    out
}

/// The solid with the seams of cylinders and cones moved away from what is on them, also where the
/// boundary the seam ends in is no circle; None if no seam moves. The surfaces stay, the edges
/// under the new seam's ends are split. With it the given edges as they are there.
pub(crate) fn reseated(g: &GBrep, edges: &[usize]) -> Option<(GBrep, Vec<usize>)> {
    let mut out: Option<GBrep> = None;
    let mut es = edges.to_vec();
    for f in 0..g.faces.len() {
        if matches!(g.faces[f].surf, Surface::Cyl(..) | Surface::Cone(..)) {
            if let Some((h, split)) = reseat(out.as_ref().unwrap_or(g), f) {
                out = Some(h);
                es.extend(split.iter().filter(|x| es.contains(&x.0)).map(|x| x.1).collect::<Vec<_>>());
            }
        }
    }
    let mut h = out?;
    let mut used = vec![false; h.edges.len()];
    h.faces.iter().flat_map(|f| f.wires.iter().flatten()).for_each(|u| used[u.0] = true);
    let es = es.into_iter().filter(|&e| used[e]).map(|e| used[..e].iter().filter(|x| **x).count()).collect();
    crate::gfillet::compact(&mut h);
    Some((h, es))
}

/// The parameters at which an edge's curve on face f crosses the line u (or its turns).
fn crossings(g: &GBrep, e: usize, f: usize, u: f64) -> Option<Vec<f64>> {
    use std::f64::consts::TAU;
    let ed = &g.edges[e];
    let (_, pc, None) = ed.pcs.iter().find(|p| p.0 == f)? else { return None };
    const N: usize = 64;
    let at = |k: usize| ed.t0 + (ed.t1 - ed.t0) * k as f64 / N as f64;
    let off = |t: f64| (pc.at(t)[0] - u) / TAU;
    let mut r = Vec::new();
    for k in 0..N {
        let (a, b) = (at(k), at(k + 1));
        let (x, y) = (off(a), off(b));
        if (x - y).abs() > 0.4 {
            return None;
        }
        let n = x.max(y).floor();
        if (x - n) * (y - n) > 0.0 {
            continue;
        }
        let (mut a, mut b) = (a, b);
        for _ in 0..60 {
            let m = 0.5 * (a + b);
            if (off(m) - n) * (off(a) - n) > 0.0 { a = m } else { b = m }
        }
        r.push(0.5 * (a + b));
    }
    Some(r)
}

fn reseat(g: &GBrep, f: usize) -> Option<(GBrep, [(usize, usize); 2])> {
    use crate::gbrep::{GEdge, GVert};
    use std::f64::consts::TAU;
    let fc = &g.faces[f];
    let twice = |w: &[(usize, bool)], e: usize| w.iter().filter(|x| x.0 == e).count() == 2;
    let wi = fc.wires.iter().position(|w| w.iter().any(|x| twice(w, x.0)))?;
    let w = &fc.wires[wi];
    // Without the seam, or its pieces between holes that lie on it, the wire falls into loops: those round the
    // face at both ends, and the holes.
    let start = |x: (usize, bool)| if x.1 { g.edges[x.0].v0 } else { g.edges[x.0].v1 };
    let end = |x: (usize, bool)| start((x.0, !x.1));
    let mut seams: Vec<usize> = w.iter().map(|x| x.0).filter(|&e| twice(w, e)).collect();
    seams.sort_unstable();
    seams.dedup();
    let first = (0..w.len()).find(|&i| twice(w, w[i].0) && !twice(w, w[(i + 1) % w.len()].0))?;
    let mut runs: Vec<Vec<(usize, bool)>> = vec![Vec::new()];
    for k in 1..=w.len() {
        let x = w[(first + k) % w.len()];
        if !twice(w, x.0) {
            runs.last_mut().unwrap().push(x);
        } else if !runs.last().unwrap().is_empty() {
            runs.push(Vec::new());
        }
    }
    runs.retain(|r| !r.is_empty());
    let wind = |l: &[(usize, bool)]| -> f64 {
        l.iter().filter_map(|x| { let ed = &g.edges[x.0]; let pc = &ed.pcs.iter().find(|p| p.0 == f)?.1; Some((pc.at(ed.t1)[0] - pc.at(ed.t0)[0]) * if x.1 { 1.0 } else { -1.0 }) }).sum()
    };
    let mut loops: Vec<Vec<(usize, bool)>> = Vec::new();
    let mut holes: Vec<Vec<(usize, bool)>> = Vec::new();
    while let Some(mut l) = runs.pop() {
        while end(*l.last()?) != start(l[0]) {
            let q = runs.iter().position(|r| start(r[0]) == end(*l.last().unwrap()))?;
            l.extend(runs.swap_remove(q));
        }
        if (wind(&l).abs() - TAU).abs() < 1e-6 {
            loops.push(l);
        } else {
            holes.push(l);
        }
    }
    let loops: [Vec<(usize, bool)>; 2] = loops.try_into().ok()?;
    holes.extend(fc.wires.iter().enumerate().filter(|x| x.0 != wi).map(|x| x.1.clone()));
    let others: Vec<usize> = holes.iter().flatten().map(|x| x.0).collect();
    let on_seam: Vec<usize> = seams.iter().flat_map(|&e| [g.edges[e].v0, g.edges[e].v1]).collect();
    // As far as can be from the holes, from the ends of the edges that go round, and where those are steep.
    let mut taken: Vec<f64> = Vec::new();
    for e in loops.iter().flatten().map(|x| x.0).chain(others.iter().copied()) {
        let ed = &g.edges[e];
        let pc = &ed.pcs.iter().find(|p| p.0 == f)?.1;
        let old = |v: usize| on_seam.contains(&v);
        if !others.contains(&e) {
            taken.extend([(ed.t0, ed.v0), (ed.t1, ed.v1)].iter().filter(|x| !old(x.1)).map(|x| pc.at(x.0)[0]));
            for k in 0..32 {
                let [a, b] = [k, k + 1].map(|k| pc.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0));
                let (_, du, dv) = fc.surf.d1(a[0], a[1]);
                if (b[1] - a[1]).abs() * len(dv) > (b[0] - a[0]).abs() * len(du) {
                    taken.push(a[0]);
                }
            }
        } else {
            taken.extend((0..=32).map(|k| pc.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0)[0]));
        }
    }
    let seam = seams[0];
    let u0 = g.edges[seam].pcs.iter().find(|p| p.0 == f)?.1.at(g.edges[seam].t0)[0];
    let round = |a: f64| (a - (a / TAU).round() * TAU).abs();
    let room = |u: f64| taken.iter().map(|&x| round(x - u)).fold(f64::INFINITY, f64::min);
    let once = |u: f64| -> Option<[(usize, f64); 2]> {
        let mut r = [(0, 0.0); 2];
        for (l, r) in loops.iter().zip(&mut r) {
            let mut all = Vec::new();
            for &(e, _) in l {
                all.extend(crossings(g, e, f, u)?.into_iter().map(|t| (e, t)));
            }
            let &[one] = &all[..] else { return None };
            *r = one;
        }
        others.iter().all(|&e| crossings(g, e, f, u).is_some_and(|x| x.is_empty())).then_some(r)
    };
    let (u, at) = (1..48)
        .map(|k| u0 + TAU * k as f64 / 48.0)
        .filter_map(|u| once(u).map(|x| (u, x)))
        .max_by(|a, b| room(a.0).total_cmp(&room(b.0)))?;
    if room(u) < 1.2 * room(u0) || room(u) < 0.05 {
        return None;
    }
    let mut h = g.clone();
    let mut split = [(0, 0); 2];
    let mut ends = [0; 2];
    let mut new: Vec<Vec<(usize, bool)>> = Vec::new();
    for (k, l) in loops.iter().enumerate() {
        let (e, t) = at[k];
        let ed = h.edges[e].clone();
        let range = ed.t1 - ed.t0;
        if (t - ed.t0).min(ed.t1 - t) < 1e-6 * range {
            return None;
        }
        h.verts.push(GVert { p: ed.curve.as_ref()?.at(t), tol: ed.tol });
        let (v, n) = (h.verts.len() - 1, h.edges.len());
        ends[k] = v;
        split[k] = (e, n);
        h.edges[e] = GEdge { v1: v, t1: t, ..ed.clone() };
        h.edges.push(GEdge { v0: v, t0: t, ..ed });
        for w in h.faces.iter_mut().flat_map(|f| &mut f.wires) {
            if let Some(q) = w.iter().position(|x| x.0 == e) {
                let fw = w[q].1;
                w.splice(q..=q, if fw { [(e, true), (n, true)] } else { [(n, false), (e, false)] });
            }
        }
        // The loop from the new vertex on.
        let q = l.iter().position(|x| x.0 == e)?;
        let (a, b) = if l[q].1 { ((n, true), (e, true)) } else { ((e, false), (n, false)) };
        new.push([&[a], &l[q + 1..], &l[..q], &[b]].concat());
    }
    // The parameters along each loop go on from edge to edge.
    let from_to = |g: &GBrep, x: (usize, bool)| {
        let ed = &g.edges[x.0];
        let pc = &ed.pcs.iter().find(|p| p.0 == f).unwrap().1;
        if x.1 { [pc.at(ed.t0), pc.at(ed.t1)] } else { [pc.at(ed.t1), pc.at(ed.t0)] }
    };
    let shift = |h: &mut GBrep, e: usize, du: f64| {
        for p in h.edges[e].pcs.iter_mut().filter(|p| p.0 == f) {
            p.1 = p.1.shifted(du, 0.0);
        }
    };
    let mut span = [[0.0; 2]; 2];
    for (k, l) in new.iter().chain(&holes).enumerate() {
        // The loops run against each other: one from u, the other from a turn further on.
        let go: f64 = l.iter().map(|&x| from_to(&h, x)).map(|p| p[1][0] - p[0][0]).sum();
        let turns = if k < 2 { 1.0 } else { 0.0 };
        if (go.abs() - turns * TAU).abs() > 1e-6 {
            return None;
        }
        let from = if k >= 2 { from_to(&h, l[0])[0][0] } else if go > 0.0 { u } else { u + TAU };
        if k < 2 {
            span[k] = [from, from + go];
        }
        let (mut next, mut lo) = (from, from);
        for &x in l {
            let p = from_to(&h, x);
            let du = ((next - p[0][0]) / TAU).round() * TAU;
            if (p[0][0] + du - next).abs() > 1e-6 {
                return None;
            }
            shift(&mut h, x.0, du);
            next = p[1][0] + du;
            lo = lo.min(next);
        }
        if k >= 2 {
            let du = -((lo - u) / TAU).floor() * TAU;
            l.iter().for_each(|x| shift(&mut h, x.0, du));
        }
    }
    if span[0][0] == span[1][0] {
        return None;
    }
    // The new seam from the end of the first loop to the start of the second.
    let (a, b) = (from_to(&h, *new[0].last()?)[1], from_to(&h, *new[1].last()?)[1]);
    let v = [a[1], b[1]];
    let p = v.map(|v| g.faces[f].surf.at(u, v));
    let l = dist(p[0], p[1]);
    let line = |u: f64| PCurve::Line { o: [u, v[0]], d: [0.0, (v[1] - v[0]) / l] };
    let old = &g.edges[seam];
    h.edges[seam] = GEdge {
        curve: Some(Curve::Line { p: p[0], d: mul(sub(p[1], p[0]), 1.0 / l) }),
        t0: 0.0,
        t1: l,
        v0: ends[0],
        v1: ends[1],
        tol: old.tol,
        pcs: vec![(f, line(a[0]), Some(line(b[0])))].into(),
    };
    h.faces[f].wires = vec![[&new[0][..], &[(seam, true)], &new[1], &[(seam, false)]].concat()].into();
    h.faces[f].wires.extend(holes);
    Some((h, split))
}
