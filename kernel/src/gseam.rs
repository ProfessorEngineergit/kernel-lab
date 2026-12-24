//! Seams moved out of the way. Where a full turn of coaxial faces (cylinders, cones, spheres,
//! tori) is cut open, along a seam or along the lines between its halves, is bookkeeping, not
//! shape: turning the faces with all their edges about their own axis changes no point set, and
//! every parameter curve stays valid. A boolean that meets such an edge in a special position (a
//! seam through the point where two equal pipes cross) is tried again with the edges elsewhere.

use crate::gbrep::GBrep;
use crate::geom::*;

/// The solid with every free full turn of coaxial faces rotated by `angle` about its axis; None
/// if it has none.
pub(crate) fn turned(g: &GBrep, angle: f64) -> Option<GBrep> {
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
        let r = out.get_or_insert_with(|| g.clone());
        let (o, z) = ax;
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
