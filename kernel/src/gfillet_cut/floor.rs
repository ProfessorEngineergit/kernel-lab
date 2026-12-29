//! Blends of edges that end on a floor. The floor has to go on under the blend there, and its own border with it. So
//! the solid is divided at the floor: what stands on it is blended by itself, where its edges end at a flat end,
//! and put back.
use super::{BoolOp, R, note};
use crate::gbrep::GBrep;
use crate::geom::*;

/// The solid with the edges blended that way, or None. `blend` is the direct way.
pub(crate) fn on_floor(g: &GBrep, edges: &[usize], blend: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> Option<GBrep> {
    if crate::budget::env_on!("BZK_NO_BLEND_FLOOR") {
        return None;
    }
    let (o, n) = floor(g, edges)?;
    let r = parted(g, edges, o, n, blend);
    note(|| format!("on a floor at {o:?}: {:?}", r.as_ref().map(|_| ())));
    r.ok()
}

/// The one flat face that edges end on from above, with all of them above it.
fn floor(g: &GBrep, edges: &[usize]) -> Option<(P3, P3)> {
    let (lo, hi) = crate::gprim::bbox(g);
    let tol = 1e-7 * dist(lo, hi).max(1.0);
    let mut found: Option<(P3, P3)> = None;
    for &e in edges {
        let ed = &g.edges[e];
        let c = ed.curve.as_ref()?;
        for (v, t, s) in [(ed.v0, ed.t0, 1.0), (ed.v1, ed.t1, -1.0)] {
            let up = mul(unit(c.d1(t).1), s);
            for f in &g.faces {
                let Surface::Plane(a) = &f.surf else { continue };
                let n = if f.rev { mul(a.z, -1.0) } else { a.z };
                let there = f.wires.iter().flatten().any(|u| g.edges[u.0].v0 == v || g.edges[u.0].v1 == v);
                if !there || dot(n, up) < 0.1 {
                    continue;
                }
                match found {
                    Some((o, m)) if dot(m, n) > 1.0 - 1e-12 && dot(sub(a.o, o), m).abs() < tol => {}
                    Some(_) => return None,
                    None => found = Some((a.o, n)),
                }
            }
        }
    }
    let (o, n) = found?;
    let above = |e: usize| {
        let ed = &g.edges[e];
        ed.curve.as_ref().is_some_and(|c| (0..=16).all(|k| dot(sub(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0), o), n) > -tol))
    };
    edges.iter().all(|&e| above(e)).then_some((o, n))
}

fn parted(g: &GBrep, edges: &[usize], o: P3, n: P3, blend: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> R<GBrep> {
    let marks: Vec<_> = edges.iter().map(|&e| crate::gfillet::mark(g, e)).collect::<Option<_>>().ok_or("an edge without a middle")?;
    // The faces by number, to join their halves again.
    let mut h = g.clone();
    h.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let (below, above) = crate::gsplit::split_plane(&h, o, n)?;
    if below.faces.is_empty() || above.faces.is_empty() {
        return Err("nothing below the floor".into());
    }
    let mut es = marks.iter().map(|m| crate::gfillet::find_mark(&above, *m)).collect::<Option<Vec<_>>>().ok_or("an edge that is not above the floor")?;
    es.sort_unstable();
    es.dedup();
    let top = blend(&above, &es)?;
    let r = crate::gbool::boolean(&top, &below, BoolOp::Fuse)?;
    if r.solids.len() != g.solids.len() {
        return Err("a piece comes off".into());
    }
    let (mut r, _) = crate::gunify::unify_where(&r, &|a, b| r.faces[a].tag > 0 && r.faces[a].tag == r.faces[b].tag);
    r.faces.iter_mut().for_each(|f| f.tag = (f.tag as usize).checked_sub(1).map_or(0, |k| g.faces[k].tag));
    Ok(r)
}
