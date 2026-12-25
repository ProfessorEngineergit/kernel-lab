//! Sheets sewn: edges that lie on each other within a tolerance become one, faces that share them a
//! shell, and a shell without an open edge a solid. The joining itself is that of loose faces read
//! from IGES. (A part of `stepin::sew`.)

use super::*;

/// Shells inside of shells, in pairs.
fn within(g: &GBrep, a: usize, b: usize) -> R<bool> {
    let (x, y) = (part(g, &g.shells[a]), part(g, &g.shells[b]));
    let (p, q) = (crate::gextent::bounds(&x), crate::gextent::bounds(&y));
    if (0..3).any(|k| p.lo[k] < q.lo[k] || p.hi[k] > q.hi[k]) {
        return Ok(false);
    }
    let rays = crate::gxsect::RayClass::new(&y, dist(q.lo, q.hi)).ok_or("sew: no way to tell inside from outside")?;
    x.edges.iter().filter(|e| e.curve.is_some()).take(20).find_map(|e| rays.inside(at(e, 0.37))).ok_or_else(|| "sew: no way to tell inside from outside".into())
}

/// The parameter curves the joined edges need on their faces, `was` being the faces before.
fn on_faces(g: &mut GBrep, was: &GBrep) -> R<()> {
    for fi in 0..g.faces.len() {
        let surf = g.faces[fi].surf.clone();
        if matches!(surf, Surface::Plane(_)) {
            continue;
        }
        let own: Vec<usize> = g.faces[fi].wires.iter().flatten().map(|u| u.0).collect();
        // Places on the old boundary, in space and in the face's parameters.
        let mut known: Vec<(P3, P2)> = Vec::new();
        for e in own {
            if g.edges[e].pcs.iter().any(|x| x.0 == fi) {
                continue;
            }
            let ed = &g.edges[e];
            let Some(c) = &ed.curve else { return Err("sew: a pole without a parameter curve".into()) };
            if known.is_empty() {
                for &(o, fw) in was.faces[fi].wires.iter().flatten() {
                    let od = &was.edges[o];
                    let Some((_, pc, pc2)) = od.pcs.iter().find(|x| x.0 == fi) else { continue };
                    let pc = if fw { pc } else { pc2.as_ref().unwrap_or(pc) };
                    known.extend((1..64).map(|k| od.t0 + (od.t1 - od.t0) * k as f64 / 64.0).map(|t| pc.at(t)).map(|q| (surf.at(q[0], q[1]), q)));
                }
            }
            // From the middle, where no seam is near, to the start.
            let place = |x: f64| c.at(ed.t0 + (ed.t1 - ed.t0) * x);
            let m = place(0.5);
            let near = known.iter().min_by(|a, b| dist(a.0, m).total_cmp(&dist(b.0, m))).ok_or("sew: a face without a boundary")?.1;
            let start = (0..=16).fold(near, |q, k| surf.invert(place(0.5 - k as f64 / 32.0), Some(q)));
            let (pc, off) = pcurve(c, ed.t0, ed.t1, &surf, (0.1 * ed.tol).clamp(1e-9, 1e-6), Some(start));
            if !off.is_finite() {
                if crate::budget::env_on!("BZK_DEBUG_SHEET") {
                    eprintln!("edge {e} on face {fi}: {:?} {:?} on {surf:?}, from {start:?}, middle {near:?}", ed.t0, ed.t1);
                }
                return Err("sew: an edge without a parameter curve".into());
            }
            let ed = &mut g.edges[e];
            ed.tol = ed.tol.max(off);
            ed.pcs.push((fi, pc, None));
        }
    }
    Ok(())
}

/// Whether the boundaries of the curved faces close in their parameters too; a new parameter curve a
/// whole turn away is brought back.
fn chained(g: &mut GBrep, most: f64) -> R<()> {
    for fi in 0..g.faces.len() {
        let surf = g.faces[fi].surf.clone();
        if matches!(surf, Surface::Plane(_)) {
            continue;
        }
        for w in g.faces[fi].wires.clone() {
            let ends = |g: &GBrep, (e, fw): (usize, bool)| -> Option<[P2; 2]> {
                let ed = &g.edges[e];
                let (_, a, b) = ed.pcs.iter().find(|x| x.0 == fi)?;
                let twice = w.iter().filter(|x| x.0 == e).count() == 2;
                let pc = if twice && !fw { b.as_ref()? } else { a };
                Some(if fw { [pc.at(ed.t0), pc.at(ed.t1)] } else { [pc.at(ed.t1), pc.at(ed.t0)] })
            };
            // Twice round: the first edge may be the one that is off.
            for i in 0..2 * w.len() {
                let (a, b) = (w[i % w.len()], w[(i + 1) % w.len()]);
                let (Some([_, p]), Some([q, _])) = (ends(g, a), ends(g, b)) else { return Err("sew: a face without parameter curves".into()) };
                let turn = |k: usize| [surf.uperiod(), surf.vperiod()][k].map_or(0.0, |per| per * ((p[k] - q[k]) / per).round());
                let by = [turn(0), turn(1)];
                if by != [0.0; 2] && a.0 != b.0 && w.iter().filter(|x| x.0 == b.0).count() == 1 {
                    if let Some(x) = g.edges[b.0].pcs.iter_mut().find(|x| x.0 == fi) {
                        x.1 = x.1.shifted(by[0], by[1]);
                    }
                }
            }
            for i in 0..w.len() {
                let (a, b) = (w[i], w[(i + 1) % w.len()]);
                let (Some([_, p]), Some([q, _])) = (ends(g, a), ends(g, b)) else { return Err("sew: a face without parameter curves".into()) };
                let (_, su, sv) = surf.d1(q[0], q[1]);
                // A long way in the parameters is one in space also half-way, where no pole is.
                let m = surf.at(0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]));
                let far = (len(su) * (p[0] - q[0]).abs() + len(sv) * (p[1] - q[1]).abs()).max(dist(m, surf.at(q[0], q[1])));
                let v = if b.1 { g.edges[b.0].v0 } else { g.edges[b.0].v1 };
                if crate::budget::env_on!("BZK_DEBUG_SHEET") && far > 1e-6 {
                    eprintln!("face {fi} {a:?} {b:?}: {p:?} to {q:?}, {far:e}, corner {:e}", g.verts[v].tol);
                }
                if far > most {
                    return Err("sew: a boundary that does not close on its face".into());
                }
                // The corner covers the gap.
                g.verts[v].tol = g.verts[v].tol.max(1.05 * far);
            }
        }
    }
    Ok(())
}

/// Sheets joined where their edges lie on each other within `tol`. What closes becomes a solid, a
/// closed shell inside of another its hollow; what stays open stays a sheet.
pub fn sew(parts: &[&GBrep], tol: f64) -> R<GBrep> {
    let _budget = crate::budget::guard();
    let own = |e: String| e.replacen("IGES: ", "sew: ", 1).replacen("thicken: ", "sew: ", 1);
    if !(tol > 0.0) || !tol.is_finite() {
        return Err("sew: needs a tolerance".into());
    }
    if parts.iter().any(|p| !p.solids.is_empty()) {
        return Err("sew: a solid among the sheets".into());
    }
    let was = crate::gprim::merge_all(parts.iter().copied());
    let faces: Vec<usize> = (0..was.faces.len()).collect();
    if faces.is_empty() {
        return Err("sew: no faces".into());
    }
    let b = crate::gextent::bounds(&was);
    let size = dist(b.lo, b.hi);
    if !(tol < 1e-2 * size) {
        return Err("sew: a tolerance as large as the sheets".into());
    }
    // The smallest tolerance after which the fewest edges are open: a larger one than needed would
    // draw together what lies apart.
    let mut best = (open_edges(&was, &uses(&was, &faces)), was.clone());
    let mut at_tol = tol.min((1e-6f64).max(1e-9 * size));
    while best.0 > 0 {
        let mut g = was.clone();
        if !weld(&mut g, &faces, at_tol) {
            break;
        }
        pair(&mut g, &faces, at_tol);
        if open_edges(&g, &uses(&g, &faces)) > 0 {
            divide(&mut g, &faces, at_tol);
            pair(&mut g, &faces, at_tol);
        }
        let n = open_edges(&g, &uses(&g, &faces));
        if n < best.0 {
            best = (n, g);
        }
        if at_tol >= tol {
            break;
        }
        at_tol = (10.0 * at_tol).min(tol);
    }
    let mut g = best.1;
    // An edge left over that runs along a joined one has a third face.
    let u = uses(&g, &faces);
    let (open, shared): (Vec<usize>, Vec<usize>) = (0..g.edges.len()).filter(|&e| g.edges[e].curve.is_some() && !u[e].is_empty()).partition(|&e| u[e].len() == 1);
    if shared.iter().any(|&e| u[e].len() > 2) || open.iter().any(|&e| shared.iter().any(|&s| {
        let (a, b) = (&g.edges[e], &g.edges[s]);
        (a.v0, a.v1) == (b.v0, b.v1) && along(a, b, tol).is_some() || (a.v0, a.v1) == (b.v1, b.v0) && along(a, b, tol).is_some()
    })) {
        return Err("sew: more than two faces at an edge".into());
    }
    // Which faces hang together.
    let mut left = faces.clone();
    let mut shells: Vec<Vec<usize>> = Vec::new();
    while !left.is_empty() {
        let mut list = vec![left.remove(0)];
        let mut i = 0;
        while i < list.len() {
            for e in g.faces[list[i]].wires.iter().flatten().map(|x| x.0) {
                for &(h, ..) in &u[e] {
                    if let Some(k) = left.iter().position(|&x| x == h) {
                        list.push(left.remove(k));
                    }
                }
            }
            i += 1;
        }
        list.sort_unstable();
        shells.push(list);
    }
    // Used edges' curves on the faces they came to.
    for (e, ed) in g.edges.iter_mut().enumerate() {
        ed.pcs.retain(|x| u[e].iter().any(|y| y.0 == x.0));
    }
    on_faces(&mut g, &was)?;
    chained(&mut g, 6.0 * tol + 1e-7 * size)?;
    for s in &shells {
        let before: Vec<bool> = s.iter().map(|&f| g.faces[f].rev).collect();
        orient(&mut g, s).map_err(own)?;
        // Most faces keep their side.
        if 2 * s.iter().zip(&before).filter(|(f, r)| g.faces[**f].rev != **r).count() > s.len() {
            s.iter().for_each(|&f| g.faces[f].rev = !g.faces[f].rev);
        }
    }
    // Two faces at an edge that lie on each other.
    for &e in &shared {
        let (ed, [x, y]) = (&g.edges[e], &u[e][..]) else { continue };
        if x.0 == y.0 {
            continue;
        }
        let t = ed.t0 + 0.43 * (ed.t1 - ed.t0);
        let (p, d) = ed.curve.as_ref().unwrap().d1(t);
        let into = |x: &(usize, usize, usize)| {
            let f = &g.faces[x.0];
            let hint = ed.pcs.iter().find(|y| y.0 == x.0).map(|y| y.1.at(t));
            let q = f.surf.invert(p, hint);
            let n = unit(f.surf.normal(q[0], q[1]));
            mul(unit(cross(n, d)), if f.wires[x.1][x.2].1 { 1.0 } else { -1.0 })
        };
        if dist(into(x), into(y)) < 1e-5 {
            return Err("sew: faces that lie on each other".into());
        }
    }
    g.shells = shells;
    g.solids.clear();
    let mut out = tidy(&g);
    crate::gshell_free::pin_poles(&mut out);
    crate::gsheet::tolerances(&mut out, 3.0 * tol + 1e-7 * size).map_err(own)?;
    out.fix_tolerances();
    let u = crate::gsheet::uses(&out);
    let closed: Vec<usize> = (0..out.shells.len()).filter(|&s| out.shells[s].iter().flat_map(|&f| out.faces[f].wires.iter().flatten()).all(|x| out.edges[x.0].curve.is_none() || u[x.0] == 2)).collect();
    let mut inside = vec![Vec::new(); closed.len()];
    for (i, &a) in closed.iter().enumerate() {
        for (j, &b) in closed.iter().enumerate() {
            if i != j && within(&out, a, b)? {
                inside[i].push(j);
            }
        }
    }
    if inside.iter().any(|x| x.len() > 1) {
        return Err("sew: shells inside of a hollow".into());
    }
    for (i, &s) in closed.iter().enumerate() {
        let p = crate::gmass::props(&part(&out, &out.shells[s])).ok_or("sew: a volume that cannot be told")?;
        if !(p.volume.abs() > 2.0 * tol * p.area) {
            return Err("sew: a shell that closes about nothing".into());
        }
        // Normals point out of a solid, and into a hollow.
        if (p.volume > 0.0) != inside[i].is_empty() {
            for f in out.shells[s].clone() {
                out.faces[f].rev = !out.faces[f].rev;
            }
        }
        if inside[i].is_empty() {
            out.solids.push(std::iter::once(s).chain((0..closed.len()).filter(|&k| inside[k].contains(&i)).map(|k| closed[k])).collect());
        }
    }
    // Where the pieces were drawn together, no boundary was drawn over another.
    if out.faces.iter().any(|f| !crate::gshell::wires_clear(&crate::gshell::wire_polys(&out, f, 2e-5 * size))) {
        return Err("sew: the boundaries of a face cross".into());
    }
    let all: Vec<usize> = (0..out.faces.len()).collect();
    let mut pairs = crate::gcheck::near_pairs(&out, &all, &all, 1e-9 * size);
    pairs.retain(|p| p.0 < p.1);
    // On a coarse mesh faces close to each other may cross that do not; a finer one is nearer the truth.
    let mut said = Ok(true);
    for fine in [1e-3, 2e-4, 4e-5] {
        said = crate::gcheck::pairs_cross(&out, &pairs, fine * size);
        if said == Ok(false) {
            return Ok(out);
        }
    }
    Err(said.map_or_else(|e| format!("sew: {e}"), |_| "sew: the sheets run into each other".into()))
}

/// The body without the edges and corners that joining left over.
fn tidy(g: &GBrep) -> GBrep {
    let order: Vec<usize> = g.shells.iter().flatten().copied().collect();
    let mut out = part(g, &order);
    out.solids.clear();
    let mut n = 0;
    out.shells = g.shells.iter().map(|s| { n += s.len(); (n - s.len()..n).collect() }).collect();
    out
}
