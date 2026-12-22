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
