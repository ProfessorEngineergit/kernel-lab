//! A round between two faces that share no edge.
//!
//! A step, a groove, a lip, a chamfer or an old round may lie between two faces that a ball reaches over: it
//! touches both beyond what parts them. What lies between is taken away first, the two faces go on until they
//! meet, and the edge they meet in is rounded. That is the ball's result wherever its contacts lie on the
//! two faces as they were: beyond the contacts nothing has changed, and between them the ball's surface
//! takes the place of whatever was there. Just this is checked at the end.

use super::*;
use crate::gfillet_chain::Level;

/// A blend between the faces a and b, which share no edge. The size is that of `blend_with`, for the edge in
/// which the two faces would meet.
pub fn blend_faces(g: &GBrep, a: usize, b: usize, size: f64, section: Section) -> R<GBrep> {
    let _budget = crate::budget::guard();
    if a == b || a.max(b) >= g.faces.len() {
        return Err("blend: two faces are needed".into());
    }
    if !(size > 0.0 && size.is_finite()) {
        return Err("blend: a radius must be positive".into());
    }
    if matches!(section, Section::Conic(r) if !(0.05..=0.95).contains(&r)) {
        return Err("blend: rho must lie between 0.05 and 0.95".into());
    }
    let mut at: Vec<Vec<usize>> = vec![Vec::new(); g.edges.len()];
    g.faces.iter().enumerate().for_each(|(f, fc)| fc.wires.iter().flatten().for_each(|u| at[u.0].push(f)));
    let (scale, tol) = sizes(g);
    // They may share pieces of an edge beside a notch.
    let shared = at.iter().any(|f| f.contains(&a) && f.contains(&b));
    let between = between(g, [a, b], &at, size, section == Section::Chamfer).map_err(|e| if shared { "blend: the two faces share an edge: that can be rounded".into() } else { e })?;
    let mut h = crate::gedit::remove(g, &between).map_err(|e| format!("blend: what lies between the faces does not come off: {e}"))?;
    crate::gunify::edges(&mut h, scale);
    // The edges in which the two faces meet now.
    let on = [a, b].map(|f| Level::new(&g.faces[f].surf, 4.0 * size));
    let lies = |g: &GBrep, e: usize, on: &Level| {
        let ed = &g.edges[e];
        ed.curve.as_ref().is_some_and(|c| (0..=8).all(|k| on.at(c.at(ed.t0 + (ed.t1 - ed.t0) * (0.03 + 0.94 * k as f64 / 8.0))).abs() < 1e2 * tol))
    };
    // Not such an edge of other faces that lie in the same surfaces.
    let other = |e: usize| mark(&h, e).and_then(|m| find_mark(g, m)).is_some_and(|e| at[e].iter().any(|f| *f != a && *f != b && !between.contains(f)));
    let edges: Vec<usize> = (0..h.edges.len()).filter(|&e| lies(&h, e, &on[0]) && lies(&h, e, &on[1]) && !smooth_edge(&h, e) && !other(e)).collect();
    if edges.is_empty() {
        return Err("blend: the two faces do not meet without what lies between them".into());
    }
    let r = one_blend(&h, &edges, &Size::Constant(size), section, scale, tol)?;
    // The contacts: new edges on either face. They lie where the face was before.
    let old: Vec<(P3, P3)> = (0..h.edges.len()).filter_map(|e| mark(&h, e)).collect();
    let mut found = [false; 2];
    for e in 0..r.edges.len() {
        let ed = &r.edges[e];
        let Some(c) = &ed.curve else { continue };
        if old.iter().any(|m| crate::gbool::near_curve(c, ed.t0, ed.t1, m.0).0 < tol) {
            continue;
        }
        for (i, f) in [a, b].into_iter().enumerate() {
            // Along the face, and not where the blend ends at an edge of it.
            if !lies(&r, e, &on[i]) || !smooth_edge(&r, e) {
                continue;
            }
            found[i] = true;
            for k in 1..16 {
                let p = c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0);
                if crate::gshell::pick_faces(g, &[p]) != Ok(vec![f]) {
                    return Err("blend: the ball does not reach over what lies between the faces".into());
                }
            }
        }
    }
    if section != Section::Chamfer && found != [true; 2] {
        return Err("blend: the ball does not touch both faces".into());
    }
    if r.solids.len() != g.solids.len() {
        return Err("blend: the solid falls apart".into());
    }
    settled(g, r)
}

/// The faces between a and b under the ball: connected ones that lie wholly within the corner between the
/// two faces as deep as it reaches, and that touch both.
fn between(g: &GBrep, ab: [usize; 2], at: &[Vec<usize>], size: f64, flat: bool) -> R<Vec<usize>> {
    let on = ab.map(|f| Level::new(&g.faces[f].surf, 4.0 * size));
    let out = ab.map(|f| if g.faces[f].rev { -1.0 } else { 1.0 });
    let normal = |i: usize, p: P3| {
        let e = 1e-4 * size;
        unit([0, 1, 2].map(|k| {
            let mut w = [0.0; 3];
            w[k] = e;
            on[i].at(add(p, w)) - on[i].at(sub(p, w))
        }))
    };
    // How deep under one face the ball's contact with the other lies; a chamfer's lies its size from the edge.
    let near = |p: P3| {
        let d = [0, 1].map(|i| on[i].at(p));
        let c = out[0] * out[1] * dot(normal(0, p), normal(1, p));
        let deep = size * if flat { (1.0 - c * c).max(0.0).sqrt() } else { 1.0 - c };
        d.iter().all(|d| d.abs() < 1.01 * deep.max(1e-6 * size))
    };
    let small: Vec<bool> = (0..g.faces.len()).map(|f| {
        !ab.contains(&f) && g.faces[f].wires.iter().flatten().all(|&(e, _)| {
            let ed = &g.edges[e];
            ed.curve.as_ref().is_none_or(|c| (0..=16).all(|k| near(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0))))
        })
    }).collect();
    let mut all: Vec<usize> = Vec::new();
    for f in (0..g.faces.len()).filter(|&f| small[f]) {
        if all.contains(&f) {
            continue;
        }
        let (mut part, mut k, mut met) = (vec![f], 0, [false; 2]);
        while k < part.len() {
            for &(e, _) in g.faces[part[k]].wires.iter().flatten() {
                for &o in &at[e] {
                    (0..2).filter(|&i| o == ab[i]).for_each(|i| met[i] = true);
                    if small[o] && !part.contains(&o) {
                        part.push(o);
                    }
                }
            }
            k += 1;
        }
        if met == [true; 2] {
            all.extend(part);
        }
    }
    if all.is_empty() {
        return Err("blend: nothing between the two faces that a ball of this size reaches over".into());
    }
    Ok(all)
}
