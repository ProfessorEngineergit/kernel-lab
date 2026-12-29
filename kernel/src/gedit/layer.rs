//! Pushed faces that cannot take their neighbours along: a layer of that thickness put on or cut off.
//!
//! A wall that goes over smoothly into one that cannot move, or that ends on a slanted face with no
//! room to go on, leaves a step there. The layer stands on the face with walls along its normals, as
//! `gsheet::thicken` makes it. Refused where that would be nothing anyone asked for: a round (its size is
//! what changes when it is pulled), and a face cut down behind a neighbour that falls away outwards, which
//! would leave a thin ridge standing along the edge.

use super::*;

/// The faces pushed by d as a layer of their own.
pub(super) fn layer(g: &GBrep, faces: &[usize], d: f64) -> R<GBrep> {
    if crate::budget::env_on!("BZK_NO_LAYER") {
        return no("no layer");
    }
    // A flat face takes along those of its neighbours that can go on.
    if let &[f] = faces {
        match target(g, f, &Edit::Offset(d)).and_then(|to| cells::put(g, f, &to, true)) {
            Some(Ok(h)) => return Ok(h),
            Some(Err(x)) => debug(|| format!("by cells with steps: {x}")),
            None => {}
        }
    }
    let sz = size(g);
    let ef = edge_faces(g);
    for &f in faces {
        fits(g, &ef, faces, f, d, &sz)?;
    }
    let mut body = crate::gsheet::thicken(g, faces, d.min(0.0), d.max(0.0))?;
    // Every face of the layer goes on from one of the solid's: the moved ones from the picked, a wall from
    // the neighbour it lies in.
    let beside: Vec<usize> = faces.iter().flat_map(|&f| g.faces[f].wires.iter().flatten()).flat_map(|u| ef[u.0].iter().map(|x| x.0)).filter(|q| !faces.contains(q)).collect();
    let near = |s: &Surface, p: P3, to: f64| sdist(s, p).is_some_and(|x| (x - to).abs() <= 1e-6 * sz.scale);
    for k in 0..body.faces.len() {
        let ps = places(&body, k)?;
        let side = |f: usize| if g.faces[f].rev { -1.0 } else { 1.0 };
        let moved = faces.iter().find(|&&f| ps.iter().all(|&p| near(&g.faces[f].surf, p, d * side(f)) || near(&g.faces[f].surf, p, 0.0)));
        let wall = || beside.iter().find(|&&q| ps.iter().all(|&p| near(&g.faces[q].surf, p, 0.0)));
        body.faces[k].tag = moved.or_else(wall).map_or(0, |&f| f as u32 + 1);
    }
    let volume = |g: &GBrep| crate::gmass::volume(g).or_else(|| crate::gmass::props(g).map(|p| p.volume)).ok_or("no volume");
    let most = volume(&body)?;
    let r = with_body(g, body, d > 0.0, &sz)?;
    let by = (volume(&r)? - volume(g)?) * d.signum();
    if !(by > 0.0 && by <= most * (1.0 + 1e-6) + sz.tol) {
        return no("not what the layer holds");
    }
    Ok(r)
}

/// Places on a face: inside of it, and along its edges.
fn places(g: &GBrep, f: usize) -> R<Vec<P3>> {
    let mut ps = vec![on_face(g, &g.faces[f])?];
    for &(e, _) in g.faces[f].wires.iter().flatten() {
        let ed = &g.edges[e];
        ps.extend(ed.curve.as_ref().map(|c| c.at(ed.t0 + 0.37 * (ed.t1 - ed.t0))));
    }
    Ok(ps)
}

/// Whether a layer on this face is what pushing it means.
fn fits(g: &GBrep, ef: &[Vec<(usize, bool)>], faces: &[usize], f: usize, d: f64, sz: &Size) -> R<()> {
    let face = &g.faces[f];
    let flat = matches!(face.surf, Surface::Plane(_));
    let mut smooth: Vec<usize> = Vec::new();
    for &(e, fw) in face.wires.iter().flatten() {
        let ed = &g.edges[e];
        let Some(c) = &ed.curve else { continue };
        let &[a, b] = ef[e].as_slice() else { return no("an edge without two faces") };
        let q = if a.0 == f { b.0 } else { a.0 };
        if q == f || faces.contains(&q) {
            continue;
        }
        if kind_of(g, ed, c, &[a, b]) == Kind::Tangent && !smooth.contains(&q) {
            smooth.push(q);
        }
        if d > 0.0 {
            continue;
        }
        for i in [0.1, 0.5, 0.9] {
            let (p, t) = c.d1(ed.t0 + (ed.t1 - ed.t0) * i);
            let n = n_out(face, p, None);
            // Out of the face, across its edge; the material lies left of the way round it.
            let out = unit(mul(cross(t, n), if fw != face.rev { 1.0 } else { -1.0 }));
            let s = &g.faces[q].surf;
            let nq = n_out(&g.faces[q], p, None);
            let along = sub(out, mul(nq, dot(out, nq)));
            let way = if len(along) > 1e-3 { unit(along) } else { mul(n, -1.0) };
            let uv = s.invert(madd(p, way, 0.5 * -d), None);
            let x = sub(s.at(uv[0], uv[1]), p);
            if dot(x, n) < 1e-3 * d && dot(x, out) > -1e-3 * d {
                return no("cut down there it would leave a ridge");
            }
        }
    }
    if !flat && smooth.len() > 1 && faces.len() == 1 {
        return no("a round between two faces");
    }
    if sz.scale * 1e-6 > d.abs() {
        return no("no thickness");
    }
    Ok(())
}
