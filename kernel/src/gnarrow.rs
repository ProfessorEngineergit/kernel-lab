//! Faces without any width or extent, as a blend leaves them that is exactly as large as the face
//! has room for: the rounds of an end face twice as wide as their radius meet in a line, those of a
//! square end in a point. Corners in one place become one, edges on each other too, and the face goes.
use crate::{gbrep::*, geom::*};

type R<T> = Result<T, String>;

const TOL: f64 = 1e-7;

fn at(ed: &GEdge, x: f64) -> Option<P3> {
    Some(ed.curve.as_ref()?.at(ed.t0 + (ed.t1 - ed.t0) * x))
}

/// Whether the edge has no length.
fn short(g: &GBrep, e: usize) -> bool {
    let ed = &g.edges[e];
    let Some(p) = at(ed, 0.0) else { return false };
    dist(g.verts[ed.v0].p, g.verts[ed.v1].p) < TOL && [0.25, 0.5, 0.75, 1.0].iter().all(|&x| at(ed, x).is_some_and(|q| dist(p, q) < TOL))
}

/// Whether two edges run through the same places.
fn same(a: &GEdge, b: &GEdge) -> bool {
    let turned = if a.v0 == b.v0 && a.v1 == b.v1 {
        false
    } else if a.v0 == b.v1 && a.v1 == b.v0 {
        true
    } else {
        return false;
    };
    a.v0 != a.v1
        && [0.25, 0.5, 0.75].iter().all(|&x| {
            let Some(p) = at(a, x) else { return false };
            let Some(c) = &b.curve else { return false };
            let q = at(b, if turned { 1.0 - x } else { x });
            q.is_some_and(|q| dist(p, q) < TOL) || {
                let (t, _) = near(c, b, p);
                dist(c.at(t), p) < TOL
            }
        })
}

/// The place on an edge nearest to p, among some, made finer.
fn near(c: &Curve, ed: &GEdge, p: P3) -> (f64, f64) {
    let (mut lo, mut hi) = (ed.t0, ed.t1);
    let mut best = (lo, f64::INFINITY);
    for _ in 0..12 {
        let step = (hi - lo) / 16.0;
        for i in 0..=16 {
            let t = lo + step * i as f64;
            let d = dist(c.at(t), p);
            if d < best.1 {
                best = (t, d);
            }
        }
        (lo, hi) = ((best.0 - step).max(ed.t0), (best.0 + step).min(ed.t1));
    }
    best
}

/// The solid without its faces that have no width.
pub(crate) fn without(g: GBrep) -> R<GBrep> {
    if crate::budget::env_on!("BZK_NO_NARROW") {
        return Ok(g);
    }
    let mut used = vec![false; g.edges.len()];
    g.faces.iter().flat_map(|f| &f.wires).flatten().for_each(|u| used[u.0] = true);
    let points: Vec<usize> = (0..g.edges.len()).filter(|&e| used[e] && short(&g, e)).collect();
    let pair = |g: &GBrep| {
        (0..g.faces.len()).find(|&f| match &g.faces[f].wires[..] {
            [w] => w.is_empty() || w.len() == 2 && w[0].0 != w[1].0 && same(&g.edges[w[0].0], &g.edges[w[1].0]),
            _ => false,
        })
    };
    if points.is_empty() && pair(&g).is_none() {
        return Ok(g);
    }
    let mut h = g;
    for e in points {
        let (a, b) = (h.edges[e].v0, h.edges[e].v1);
        for ed in &mut h.edges {
            for v in [&mut ed.v0, &mut ed.v1] {
                if *v == b {
                    *v = a;
                }
            }
        }
        h.verts[a].tol = h.verts[a].tol.max(h.verts[b].tol).max(TOL);
        h.faces.iter_mut().flat_map(|f| &mut f.wires).for_each(|w| w.retain(|u| u.0 != e));
    }
    while let Some(f) = pair(&h) {
        let w = std::mem::take(&mut h.faces[f].wires[0]);
        if let [(a, _), (b, _)] = w[..] {
            let turned = h.edges[a].v0 != h.edges[b].v0;
            let Some(o) = (0..h.faces.len()).find(|&o| h.faces[o].wires.iter().flatten().any(|u| u.0 == b)) else {
                return Err("blend: a face without width that nothing lies beside".into());
            };
            let ed = &h.edges[a];
            let surf = h.faces[o].surf.clone();
            if !matches!(surf, Surface::Plane(_)) {
                let c = ed.curve.as_ref().ok_or("blend: an edge without a curve")?;
                // Near where the other edge has its parameters on that face.
                let eb = &h.edges[b];
                let own = eb.pcs.iter().find(|x| x.0 == o).filter(|x| x.2.is_none()).ok_or("blend: a seam beside a face without width")?;
                let hint = own.1.at(if turned { eb.t1 } else { eb.t0 });
                let (pc, off) = pcurve(c, ed.t0, ed.t1, &surf, TOL, Some(hint));
                if !(off < 1e-6) {
                    return Err("blend: an edge that does not lie on both its faces".into());
                }
                h.edges[a].pcs.push((o, pc, None));
            }
            h.edges[a].pcs.retain(|x| x.0 != f);
            h.edges[a].tol = h.edges[a].tol.max(h.edges[b].tol).max(TOL);
            for u in h.faces[o].wires.iter_mut().flatten().filter(|u| u.0 == b) {
                *u = (a, u.1 != turned);
            }
        }
        // The face leaves, and the numbers behind it move up.
        h.faces.remove(f);
        for s in &mut h.shells {
            s.retain(|&x| x != f);
            s.iter_mut().filter(|x| **x > f).for_each(|x| *x -= 1);
        }
        for ed in &mut h.edges {
            ed.pcs.retain(|x| x.0 != f);
            ed.pcs.iter_mut().filter(|x| x.0 > f).for_each(|x| x.0 -= 1);
        }
    }
    if h.faces.iter().any(|f| f.wires.iter().any(|w| w.is_empty())) {
        return Err("blend: a face shrinks to a point in another one".into());
    }
    crate::gfillet::compact(&mut h);
    h.fix_tolerances();
    Ok(h)
}
