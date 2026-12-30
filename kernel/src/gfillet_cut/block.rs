//! The body of a blend taken from a plain block.
//!
//! Where walls stand upright on a flat face, what a blend along the face's border takes away does not
//! depend on what else the solid has there: it is that of a block of the face's outline, with nothing in
//! the way. The block is blended the direct way, corners smaller than the blend and mitres included, and
//! what it loses is the body. At a concave edge the block is the space over the face.

use super::*;

fn on() -> bool {
    !crate::budget::env_on!("BZK_NO_BLEND_BLOCK")
}

/// The body for all of `run` that borders one flat face with the edge e in one loop, and those edges.
pub(super) fn body(g: &GBrep, e: usize, run: &[usize], size: f64, fillet: bool, inner: bool) -> R<Body> {
    if !on() {
        return Err("off".into());
    }
    let of = |f: usize| g.faces[f].wires.iter().position(|w| w.iter().any(|u| u.0 == e));
    let mut best: Option<(usize, usize, Vec<usize>, Vec<usize>)> = None;
    for f in (0..g.faces.len()).filter(|&f| matches!(g.faces[f].surf, Surface::Plane(_))) {
        let Some(w) = of(f) else { continue };
        let mine: Vec<usize> = g.faces[f].wires[w].iter().map(|u| u.0).filter(|x| run.contains(x)).collect();
        let Some(walls) = mine.iter().map(|&x| upright(g, f, x)).collect::<Option<Vec<_>>>() else { continue };
        if best.as_ref().is_none_or(|b| b.2.len() < mine.len()) {
            best = Some((f, w, mine, walls));
        }
    }
    let (f, w, edges, walls) = best.ok_or("no upright walls round a flat face")?;
    once(2, g, &edges, size, [fillet, inner, false], || {
        let beside = around(g, f, walls, &edges, size, inner)?;
        of_block(g, (f, w), edges.clone(), beside, size, fillet, inner)
    })
}

fn of_block(g: &GBrep, (f, w): (usize, usize), edges: Vec<usize>, beside: walls::Walls, size: f64, fillet: bool, inner: bool) -> R<Body> {
    let depth = 1.5 * size;
    let block = crate::gcreate::over_loop(g, f, w, if inner { depth } else { -depth }, 4.0 * size)?;
    let Surface::Plane(pl) = &g.faces[f].surf else { unreachable!() };
    let at = |ed: &crate::gbrep::GEdge| -> Option<Vec<P3>> { ed.curve.as_ref().map(|c| [0.23, 0.5, 0.81].map(|x| c.at(ed.t0 + (ed.t1 - ed.t0) * x)).to_vec()) };
    let along = |g: &GBrep, es: &[usize], p: P3| es.iter().any(|&e| g.edges[e].curve.as_ref().is_some_and(|c| dist(c.at(c.project(p, None)), p) < 1e-6));
    let flat = |ps: &[P3]| ps.iter().all(|p| dot(sub(*p, pl.o), pl.z).abs() < 1e-6);
    let picks: Vec<usize> = (0..block.edges.len()).filter(|&x| at(&block.edges[x]).is_some_and(|ps| flat(&ps) && ps.iter().all(|&p| along(g, &edges, p)))).collect();
    if picks.is_empty() {
        return Err("a block without the edge".into());
    }
    let blended = crate::gfillet::blend_plain(&block, &picks, size, fillet)?;
    let tool = crate::gbool::boolean_in_contact(&block, &blended, BoolOp::Cut).or_else(|_| crate::gbool::boolean(&block, &blended, BoolOp::Cut))?;
    if !measure(&tool).is_some_and(|v| v > 0.0) {
        return Err("a block that loses nothing".into());
    }
    // Where the blend leaves the face, and the walls.
    let old: Vec<usize> = (0..block.edges.len()).collect();
    let mut lines: [Vec<Curve>; 2] = Default::default();
    for ed in &blended.edges {
        let Some(ps) = at(ed) else { continue };
        if ps.iter().all(|&p| along(&block, &old, p)) {
            continue;
        }
        let wall = || block.faces.iter().any(|b| !matches!(&b.surf, Surface::Plane(a) if len(cross(a.z, pl.z)) < 1e-9) && ps.iter().all(|&p| crate::gshell::sdist(&b.surf, p).is_some_and(|d| d.abs() < 1e-6)));
        if flat(&ps) {
            lines[0].extend(ed.curve.clone());
        } else if wall() {
            lines[1].extend(ed.curve.clone());
        }
    }
    let wide = Wide { out: [lines[0].is_empty(), lines[1].is_empty()], size, ..Default::default() };
    if wide.out == [true; 2] {
        return Err("a block without contacts".into());
    }
    let some = |i: usize, k: usize| lines[i].get(k).or(lines[i].last()).or(lines[1 - i].last()).cloned();
    let pairs = (0..lines[0].len().max(lines[1].len())).filter_map(|k| Some([some(0, k)?, some(1, k)?])).collect();
    Ok(Body::Block(tool, edges, Touch(Vec::new(), pairs, wide), beside))
}

/// What else comes near.
fn around(g: &GBrep, f: usize, walls: Vec<usize>, edges: &[usize], size: f64, inner: bool) -> R<walls::Walls> {
    let far = 1.001 * size * 2f64.sqrt();
    // (Most of a long outline is far off: a box round each edge says so.)
    let boxes: Vec<_> = edges.iter().map(|&x| crate::gxsect::box_of_edge(&g.edges[x])).collect();
    let off = |b: &Option<(P3, P3)>, p: P3| b.is_some_and(|(lo, hi)| (0..3).map(|k| (lo[k] - p[k]).max(p[k] - hi[k]).max(0.0).powi(2)).sum::<f64>() > far * far);
    let near = |p: P3| edges.iter().zip(&boxes).any(|(&x, b)| {
        if off(b, p) {
            return false;
        }
        let ed = &g.edges[x];
        ed.curve.as_ref().is_some_and(|c| {
            let t = c.project(p, None);
            let t = if let Some(w) = c.period() { t + w * ((0.5 * (ed.t0 + ed.t1) - t) / w).round() } else { t };
            dist(c.at(t.clamp(ed.t0, ed.t1)), p) < far
        })
    });
    let mut faces = walls;
    faces.push(f);
    faces.sort_unstable();
    faces.dedup();
    clear(g, &faces, edges, inner, &near)
}

/// The face at the edge besides the flat f, if it stands upright on it all along.
fn upright(g: &GBrep, f: usize, e: usize) -> Option<usize> {
    let Surface::Plane(a) = &g.faces[f].surf else { return None };
    let ed = &g.edges[e];
    let c = ed.curve.as_ref()?;
    let mut us = (0..g.faces.len()).filter(|&w| w != f && g.faces[w].wires.iter().flatten().any(|u| u.0 == e));
    let (w, None) = (us.next()?, us.next()) else { return None };
    let straight = match &g.faces[w].surf {
        Surface::Plane(b) => dot(a.z, b.z).abs() < 1e-9,
        Surface::Cyl(b, _) => len(cross(a.z, b.z)) < 1e-9,
        Surface::Extrusion(_, d) => len(cross(a.z, unit(*d))) < 1e-9,
        _ => return None,
    };
    (straight && [0.1, 0.5, 0.9].iter().all(|x| crate::gfillet_chain::out_n(g, w, c.at(ed.t0 + (ed.t1 - ed.t0) * x)).is_some_and(|n| dot(n, a.z).abs() < 1e-9))).then_some(w)
}
