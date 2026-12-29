//! Blends beside the border of the solid: a boss whose foot reaches the side of the plate it stands on, or touches it.
//! The solid is made wider there, blended, and cut off again where it ended.
use super::{BoolOp, R, note};
use crate::gbrep::GBrep;
use crate::geom::*;

/// At most so many sides at once.
const SIDES: usize = 3;

/// The solid with the edges blended that way, or None. `blend` is the direct way.
pub(crate) fn widened(g: &GBrep, edges: &[usize], size: f64, blend: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> Option<GBrep> {
    if crate::budget::env_on!("BZK_NO_BLEND_WIDEN") {
        return None;
    }
    // What goes on smoothly from the edges is blended with them, and has to go on in the wider solid as well.
    let run = crate::gfillet_chain::wide(|| crate::gfillet_chain::onward(g, edges));
    let sides = sides(g, &run, 2.5 * size);
    if sides.is_empty() || sides.len() > SIDES {
        return None;
    }
    let r = between(g, &run, size, &sides, blend);
    note(|| format!("widened at {} sides: {:?}", sides.len(), r.as_ref().map(|_| ())));
    r.ok()
}

/// The flat faces that end the solid within `reach` of the edges, and none of the edges on them.
fn sides(g: &GBrep, edges: &[usize], reach: f64) -> Vec<(usize, P3, P3)> {
    let (lo, hi) = crate::gprim::bbox(g);
    let tol = 1e-6 * dist(lo, hi).max(1.0);
    let points = |e: usize| -> Vec<P3> {
        let ed = &g.edges[e];
        ed.curve.as_ref().map_or(Vec::new(), |c| (0..=24).map(|k| c.at(ed.t0 + (ed.t1 - ed.t0) * f64::from(k) / 24.0)).collect())
    };
    let picked: Vec<P3> = edges.iter().flat_map(|&e| points(e)).collect();
    let mut found = Vec::new();
    for (f, face) in g.faces.iter().enumerate() {
        let Surface::Plane(a) = &face.surf else { continue };
        let n = if face.rev { mul(a.z, -1.0) } else { a.z };
        let high = |p: &P3| dot(sub(*p, a.o), n);
        if !picked.iter().any(|p| high(p) > -reach) || face.wires.iter().flatten().any(|u| edges.contains(&u.0)) {
            continue;
        }
        // Near the face itself, not only near its plane.
        let near = face.wires.iter().flatten().any(|u| {
            let Some(c) = &g.edges[u.0].curve else { return false };
            picked.iter().filter(|p| high(p) > -reach).any(|p| crate::gbool::near_curve(c, g.edges[u.0].t0, g.edges[u.0].t1, *p).0 < reach)
        });
        if near && (0..g.edges.len()).all(|e| points(e).iter().all(|p| high(p) < tol)) {
            found.push((f, a.o, n));
        }
    }
    found
}

fn between(g: &GBrep, edges: &[usize], size: f64, sides: &[(usize, P3, P3)], blend: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> R<GBrep> {
    let marks: Vec<_> = edges.iter().map(|&e| crate::gfillet::mark(g, e)).collect::<Option<_>>().ok_or("an edge without a middle")?;
    let (lo, hi) = crate::gprim::bbox(g);
    let tol = 1e-7 * dist(lo, hi).max(1.0);
    let flat = |s: &Surface, o: P3, n: P3| matches!(s, Surface::Plane(a) if len(cross(a.z, n)) < 1e-9 && dot(sub(a.o, o), n).abs() < tol);
    // The faces by number, so that what goes on in the wider part is one face with what it goes on from.
    let mut h = g.clone();
    h.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let one = |r: &GBrep| crate::gunify::unify_where(r, &|a, b| r.faces[a].tag > 0 && r.faces[a].tag == r.faces[b].tag).0;
    for &(f, ..) in sides {
        let at = (0..h.faces.len()).find(|&k| h.faces[k].tag == f as u32 + 1).ok_or("a side is gone")?;
        let mut slab = crate::gcreate::extrude_face(&h, at, 2.5 * size)?;
        for k in 0..slab.faces.len() {
            let e = slab.faces[k].wires.iter().flatten().find(|u| slab.edges[u.0].curve.is_some()).ok_or("a face without a border")?.0;
            let ed = &slab.edges[e];
            let p = ed.curve.as_ref().map_or(slab.verts[ed.v0].p, |c| c.at(0.5 * (ed.t0 + ed.t1)));
            let surf = slab.faces[k].surf.clone();
            // Beside the side, or its continuation: never the far end.
            let from = h.faces.iter().enumerate().filter(|&(j, _)| j != at).find(|(_, x)| crate::gunify::same(&x.surf, &surf, p, dist(lo, hi)));
            slab.faces[k].tag = from.map_or(0, |x| x.1.tag);
        }
        h = one(&crate::gbool::boolean(&h, &slab, BoolOp::Fuse)?);
    }
    let mut es = marks.iter().map(|m| crate::gfillet::find_mark(&h, *m)).collect::<Option<Vec<_>>>().ok_or("an edge that goes with a side")?;
    es.sort_unstable();
    es.dedup();
    let mut r = blend(&h, &es)?;
    for &(f, o, n) in sides {
        r = match crate::gsplit::split_plane(&r, o, n) {
            Ok(x) => x.0,
            // The plane along a round wall that just touches it.
            Err(_) => {
                let a = Ax::new(o, n, None);
                let l = 4.0 * dist(lo, hi);
                let beyond = crate::gprim::box_brep(add(o, add(mul(a.x, -0.5 * l), mul(a.y, -0.5 * l))), a.x, a.y, a.z, [l, l, l]);
                crate::gbool::boolean(&r, &beyond, BoolOp::Cut)?
            }
        };
        r.faces.iter_mut().filter(|x| flat(&x.surf, o, n)).for_each(|x| x.tag = f as u32 + 1);
    }
    if r.solids.len() != g.solids.len() {
        return Err("a piece comes off".into());
    }
    let mut r = one(&r);
    r.faces.iter_mut().for_each(|f| f.tag = (f.tag as usize).checked_sub(1).map_or(0, |k| g.faces[k].tag));
    Ok(r)
}
