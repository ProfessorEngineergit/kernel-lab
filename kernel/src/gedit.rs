//! Edits of single faces of a general B-rep: moving faces along their normal, giving walls a
//! draft, and taking faces away, with the faces around them extended or cut back to fit.
//!
//! An edit gives the selected faces new surfaces (or removes them and closes the gap) and keeps
//! everything else: the other surfaces, and how faces, edges and corners are connected. So only
//! the corners and edges beside the edited faces are solved again. A corner between unchanged
//! faces slides along the edge they share until it meets the moved face; any other corner is
//! where its surfaces meet. An edge is the section of its two surfaces between its new corners.
//!
//! Where the edit would need another arrangement (an edge shrinks to nothing or turns round,
//! wires of a face meet, a moved face runs into another part of the solid) it is refused.

use crate::gbrep::*;
use crate::geom::*;
use crate::gshell::{Con, Kind, aligned, circles_clear, edge_faces, kind_of, n_out, offset_surface, poly_in, sdist, solve_point, wire_polys, wires_clear};
use crate::gshell_free::free;
use crate::gshell_meet::{Meets, meet};
use std::f64::consts::TAU;

type R<T> = Result<T, String>;

pub enum Edit {
    /// Along the outward normal; negative cuts back.
    Offset(f64),
    /// Unit pull direction, height of the neutral plane along it, angle in radians: walls lean
    /// in along the pull for positive angles.
    Draft(P3, f64, f64),
}

fn no<T>(what: &str) -> R<T> {
    Err(format!("face edit: {what}"))
}

struct Size {
    scale: f64,
    tol: f64,
}

fn size(g: &GBrep) -> Size {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    let mut grow = |p: P3| {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    };
    for e in &g.edges {
        let Some(c) = &e.curve else { continue };
        (0..=8).for_each(|k| grow(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 8.0)));
    }
    let scale = dist(lo, hi);
    Size { scale, tol: (1e-9 * scale).max(1e-7) }
}

/// The solid without vertices and edges no face uses.
fn clean(g: &GBrep) -> GBrep {
    let mut c = g.clone();
    crate::gfillet::compact(&mut c);
    c
}

/// Moves the given faces as `edit` says; their neighbours follow.
pub fn edit(g: &GBrep, faces: &[usize], edit: Edit) -> R<GBrep> {
    let _budget = crate::budget::guard();
    if faces.is_empty() || faces.iter().any(|&f| f >= g.faces.len()) {
        return no("no such face");
    }
    let g = &clean(g);
    let sz = size(g);
    let mut surfs: Vec<Surface> = g.faces.iter().map(|f| f.surf.clone()).collect();
    let mut shift = vec![0.0; g.faces.len()];
    for &fi in faces {
        let f = &g.faces[fi];
        let p = on_face(g, f)?;
        let n = n_out(f, p, None);
        surfs[fi] = match edit {
            Edit::Offset(d) => {
                shift[fi] = d;
                if sdist(&f.surf, p).is_none() {
                    return no("a face of this kind cannot be moved yet");
                }
                let span = if matches!(f.surf, Surface::Extrusion(..)) || free(&f.surf) {
                    let (lo, hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
                    wire_polys(g, f, f64::INFINITY).iter().flatten().fold((lo, hi), |m, q| ([m.0[0].min(q[0]), m.0[1].min(q[1])], [m.1[0].max(q[0]), m.1[1].max(q[1])]))
                } else {
                    ([0.0; 2], [0.0; 2])
                };
                offset_surface(&f.surf, p, n, d, 1e-7 * sz.scale, span, 1e-10 * sz.scale).map_err(|e| e.replace("shell:", "face edit:"))?
            }
            Edit::Draft(z, h, a) => leaning(&f.surf, p, n, z, h, a)?,
        };
    }
    let was: Vec<usize> = (0..g.faces.len()).collect();
    let h = refit(g.clone(), &surfs, faces, &shift, &[], &[], &sz)?;
    let grows = if let Edit::Offset(d) = edit { d } else { 0.0 };
    sound(g, h, &was, grows, &sz)
}

/// A point of the face, on its boundary.
fn on_face(g: &GBrep, f: &GFace) -> R<P3> {
    let Some(&(e, _)) = f.wires.iter().flatten().find(|&&(e, _)| g.edges[e].curve.is_some()) else {
        return no("a face without edges");
    };
    let ed = &g.edges[e];
    let p = ed.curve.as_ref().unwrap().at(0.5 * (ed.t0 + ed.t1));
    let uv = f.surf.invert(p, None);
    Ok(f.surf.at(uv[0], uv[1]))
}

/// The wall turned about its line (or circle) in the neutral plane.
fn leaning(s: &Surface, p: P3, n: P3, z: P3, h: f64, angle: f64) -> R<Surface> {
    if (len(z) - 1.0).abs() > 1e-9 || !(angle.abs() < 0.24 * TAU) {
        return no("not a draft");
    }
    match s {
        Surface::Plane(a) => {
            // Its normal turned towards the pull, about the line it has in the neutral plane.
            let across = sub(n, mul(z, dot(n, z)));
            let w = len(across);
            if w < 1e-9 {
                return no("draft of a face across the pull");
            }
            let lean = dot(n, z).atan2(w) + angle;
            if lean.abs() > 0.249 * TAU {
                return no("draft past the pull's plane");
            }
            let flat = mul(across, 1.0 / w);
            // Down the wall to the neutral plane.
            let down = sub(z, mul(n, dot(z, n)));
            let o = madd(p, down, (h - dot(p, z)) / dot(down, z));
            let m = add(mul(flat, lean.cos()), mul(z, lean.sin()));
            let m = if dot(n, a.z) >= 0.0 { m } else { mul(m, -1.0) };
            let right = dot(cross(a.x, a.y), a.z) > 0.0;
            let b = Ax::new(o, m, Some(a.x));
            Ok(Surface::Plane(if right { b } else { Ax { y: mul(b.y, -1.0), ..b } }))
        }
        Surface::Cyl(a, r) if len(cross(a.z, z)) < 1e-9 => {
            let up = dot(a.z, z).signum();
            let o = madd(a.o, a.z, up * (h - dot(a.o, z)));
            let outward = dot(n, sub(p, a.o)) > 0.0;
            Ok(Surface::Cone(Ax { o, ..*a }, *r, if outward { -up * angle } else { up * angle }))
        }
        _ => no("draft of a face of this kind"),
    }
}

/// Where the curve, followed from t0, meets the surface.
fn slide(c: &Curve, t0: f64, s: &Surface, sz: &Size) -> Option<f64> {
    let speed = len(c.d1(t0).1).max(1e-300);
    let h = 1e-6 * sz.scale / speed;
    let mut t = t0;
    for _ in 0..60 {
        let f = sdist(s, c.at(t))?;
        let df = (sdist(s, c.at(t + h))? - sdist(s, c.at(t - h))?) / (2.0 * h);
        if !(df.abs() > 1e-4 * speed) {
            return None;
        }
        // A step of an eighth of a turn at most, so as not to leap to the other crossing.
        let most = c.period().map_or(f64::INFINITY, |p| p / 8.0);
        let dt = (f / df).clamp(-most, most);
        t -= dt;
        if dt.abs() * speed < 1e-13 * sz.scale {
            break;
        }
    }
    (sdist(s, c.at(t))?.abs() <= 1e-10 * sz.scale).then_some(t)
}

/// The half plane beside the axis of a surface of revolution that p lies in, as (point, normal).
fn meridian(s: &Surface, p: P3) -> Option<(P3, P3)> {
    let a = match s {
        Surface::Cyl(a, _) | Surface::Cone(a, ..) | Surface::Sphere(a, _) | Surface::Torus(a, ..) => a,
        _ => return None,
    };
    let w = sub(p, a.o);
    let n = cross(a.z, w);
    (len(n) > 1e-9 * len(w).max(1e-300)).then(|| (a.o, unit(n)))
}

/// `h` has the solid's connections after the edit and, for its corners and edges, the old places;
/// `surfs` its new surfaces. Solves the corners and edges beside the faces `changed` again, and
/// those at the corners `set` (with their new places) and the edges `fresh`. `shift` is how far
/// each face moved along its normal. Returns the solid and which faces it touched.
fn refit(mut h: GBrep, surfs: &[Surface], changed: &[usize], shift: &[f64], set: &[(usize, P3)], fresh: &[usize], sz: &Size) -> R<(GBrep, Vec<bool>)> {
    let (scale, tol) = (sz.scale, sz.tol);
    let is = |f: usize| changed.contains(&f);
    let ef = edge_faces(&h);
    let nv = h.verts.len();
    let mut vfaces: Vec<Vec<usize>> = vec![Vec::new(); nv];
    let mut vedges: Vec<Vec<usize>> = vec![Vec::new(); nv];
    for (e, ed) in h.edges.iter().enumerate() {
        for v in [ed.v0, ed.v1] {
            if !vedges[v].contains(&e) {
                vedges[v].push(e);
            }
            for &(f, _) in &ef[e] {
                if !vfaces[v].contains(&f) {
                    vfaces[v].push(f);
                }
            }
        }
    }
    // A face that goes over smoothly into one that stays would no longer do so.
    for (e, ed) in h.edges.iter().enumerate() {
        let &[(a, da), (b, db)] = ef[e].as_slice() else {
            if ed.curve.is_none() && ef[e].len() == 1 {
                continue;
            }
            return no("an edge not shared by two faces");
        };
        if a != b && is(a) != is(b) {
            let c = ed.curve.as_ref().ok_or("face edit: a degenerate edge")?;
            if kind_of(&h, ed, c, &[(a, da), (b, db)]) == Kind::Tangent {
                return no("a face tangent to one that stays");
            }
        }
    }

    // Corners.
    let mut moved: Vec<Option<P3>> = vec![None; nv];
    for v in 0..nv {
        let faces = &vfaces[v];
        if !faces.iter().any(|&f| is(f)) {
            moved[v] = set.iter().find(|x| x.0 == v).map(|x| x.1);
            continue;
        }
        let p = h.verts[v].p;
        if let Some(&e) = vedges[v].iter().find(|&&e| h.edges[e].curve.is_none()) {
            let f = ef[e][0].0;
            let q = match &surfs[f] {
                Surface::Cone(a, r, ang) => madd(a.o, a.z, -r / ang.tan()),
                Surface::Sphere(a, r) => madd(a.o, a.z, r * dot(sub(p, a.o), a.z).signum()),
                _ => return no("a pole of this kind"),
            };
            if faces.iter().any(|&f| sdist(&surfs[f], q).is_none_or(|d| d.abs() > tol)) {
                return no("another face at a pole");
            }
            moved[v] = Some(q);
            continue;
        }
        // Along the edges of unchanged faces that end here.
        let mut at: Vec<P3> = Vec::new();
        for &e in &vedges[v] {
            let ed = &h.edges[e];
            let Some(c) = &ed.curve else { continue };
            if ef[e].iter().any(|u| is(u.0)) || ed.v0 == ed.v1 {
                continue;
            }
            if matches!(c, Curve::Nurbs(_)) {
                continue;
            }
            let t0 = if ed.v0 == v { ed.t0 } else { ed.t1 };
            let mut ts: Vec<f64> = Vec::new();
            for &f in faces.iter().filter(|&&f| is(f)) {
                let Some(t) = slide(c, t0, &surfs[f], sz) else { return no("a moved face misses an edge that ends on it") };
                ts.push(t);
            }
            if ts.iter().any(|t| dist(c.at(*t), c.at(ts[0])) > tol) {
                return no("moved faces part at a corner");
            }
            at.push(c.at(ts[0]));
        }
        let near = tol.max(h.verts[v].tol.min(1e-4 * scale) * 4.0);
        if let Some(&q) = at.first() {
            if at.iter().any(|x| dist(*x, q) > near) {
                return no("edges at a corner part");
            }
            let n = at.len() as f64;
            let q = mul(at.iter().fold([0.0; 3], |s, x| add(s, *x)), 1.0 / n);
            if faces.iter().any(|&f| sdist(&surfs[f], q).is_some_and(|d| d.abs() > near)) {
                return no("a corner needs another edge");
            }
            moved[v] = Some(q);
            continue;
        }
        let mut cons: Vec<Con> = faces.iter().filter(|&&f| sdist(&surfs[f], p).is_some()).map(|&f| Con::Surf(&surfs[f])).collect();
        if cons.len() != faces.len() {
            return no("a corner on a face of this kind");
        }
        // A corner a seam runs from stays in the seam's plane; one that only divides an edge, or
        // lies on a closed one, goes straight across it.
        let seam = vedges[v].iter().find_map(|&e| match ef[e].as_slice() {
            &[a, b] if a.0 == b.0 => meridian(&surfs[a.0], p),
            _ => None,
        });
        if let Some((o, n)) = seam {
            cons.push(Con::Plane(o, n));
        } else if faces.len() == 2 {
            let e = vedges[v][0];
            let ed = &h.edges[e];
            let t = if ed.v0 == v { ed.t0 } else { ed.t1 };
            cons.push(Con::Plane(p, unit(ed.curve.as_ref().unwrap().d1(t).1)));
        }
        let sum = faces.iter().filter(|&&f| shift[f] != 0.0).fold(p, |q, &f| madd(q, n_out(&h.faces[f], p, None), shift[f]));
        let hit = [p, sum].into_iter().find_map(|q| solve_point(&cons, q, scale).filter(|r| r.1 > 1e-8));
        let Some((q, _)) = hit else { return no("a corner does not solve") };
        moved[v] = Some(q);
    }

    // Edges.
    let old = h.clone();
    for (f, s) in h.faces.iter_mut().zip(surfs) {
        f.surf = s.clone();
    }
    for (v, q) in moved.iter().enumerate() {
        if let Some(q) = q {
            h.verts[v].p = *q;
        }
    }
    let mut touched = vec![false; h.faces.len()];
    changed.iter().for_each(|&f| touched[f] = true);
    for e in 0..h.edges.len() {
        let ed = old.edges[e].clone();
        let mut anew = fresh.contains(&e) || ef[e].iter().any(|u| is(u.0));
        if !anew && moved[ed.v0].is_none() && moved[ed.v1].is_none() {
            continue;
        }
        ef[e].iter().for_each(|u| touched[u.0] = true);
        let ends = [h.verts[ed.v0].p, h.verts[ed.v1].p];
        let Some(c) = &ed.curve else {
            // A pole's parameters: the same angles, at the new corner.
            let f = ef[e][0].0;
            if !matches!(surfs[f], Surface::Cone(..) | Surface::Sphere(..)) {
                return no("a pole of this kind");
            }
            let v1 = if let Surface::Cone(_, r, ang) = &surfs[f] { -r / ang.sin() } else { ed.pcs[0].1.at(ed.t0)[1] };
            for (_, pc, _) in h.edges[e].pcs.iter_mut() {
                *pc = pc.shifted(0.0, v1 - pc.at(ed.t0)[1]);
            }
            continue;
        };
        if dist(ends[0], ends[1]) < 10.0 * tol && ed.v0 != ed.v1 {
            return no("an edge shrinks to nothing");
        }
        let mut given: Option<[PCurve; 2]> = None;
        let kept = if anew { None } else { along(c, [ed.t0, ed.t1], ends, sz)? };
        anew |= kept.is_none();
        let (nc, t0, t1, off) = if let Some((a, b)) = kept {
            (c.clone(), a, b, ed.tol)
        } else {
            let (fa, fb) = (ef[e][0].0, ef[e][1].0);
            if fa == fb {
                let c = seam_curve(&surfs[fa], &ed, fa, ends)?;
                let (a, b) = between(&c, ends, ed.v0 == ed.v1)?;
                (c, a, b, tol)
            } else if let Some(c) = section(&surfs[fa], &surfs[fb], c, &ed, ends, sz)? {
                let (a, b) = between(&c, ends, ed.v0 == ed.v1)?;
                // An arc that shrank past nothing would come out as the rest of its circle.
                if let (Some(p), Some(o)) = (c.period(), &ed.curve) {
                    if way(&c, a, b) > way(o, ed.t0, ed.t1) + 0.5 * way(&c, 0.0, p) && ed.v0 != ed.v1 {
                        return no("an edge turns round");
                    }
                }
                (c, a, b, tol)
            } else {
                let (c, t1, pcs, dev) = crate::gshell::moved_section(&old, e, [fa, fb], [&surfs[fa], &surfs[fb]], [shift[fa], shift[fb]], ends, tol, scale)
                    .map_err(|x| x.replace("shell:", "face edit:").replace("offset", "result"))?;
                given = Some(pcs);
                (c, 0.0, t1, tol.max(1.1 * dev))
            }
        };
        let ne = &mut h.edges[e];
        for (fi, pc, pc2) in ne.pcs.iter_mut() {
            let start = pc.at(ed.t0);
            if let Some(g) = &given {
                let k = if ef[e][0].0 == *fi { 0 } else { 1 };
                *pc = g[k].clone();
                continue;
            }
            let (np, _) = pcurve(&nc, t0, t1, &surfs[*fi], 1e-9 * scale, Some(start));
            if let Some(p2) = pc2 {
                let a = p2.at(ed.t0);
                *p2 = np.shifted(a[0] - start[0], a[1] - start[1]);
            }
            *pc = np;
        }
        (ne.curve, ne.t0, ne.t1, ne.tol) = (Some(nc), t0, t1, if anew { off } else { ne.tol });
        let ends_off = [(ed.v0, t0), (ed.v1, t1)].map(|(v, t)| (v, 1.1 * dist(h.verts[v].p, h.edges[e].curve.as_ref().unwrap().at(t)) + h.edges[e].tol));
        for (v, d) in ends_off {
            h.verts[v].tol = h.verts[v].tol.max(d);
        }
    }
    h.fix_tolerances();
    Ok((h, touched))
}

/// The range between the new ends of an edge that keeps its curve; None where the curve ends
/// before it.
fn along(c: &Curve, t: [f64; 2], ends: [P3; 2], sz: &Size) -> R<Option<(f64, f64)>> {
    let (a, b) = (c.project(ends[0], Some(t[0])), c.project(ends[1], Some(t[1])));
    if let (Curve::Nurbs(_), None) = (c, c.period()) {
        // It does not go on past its ends.
        let (lo, hi) = (t[0].min(t[1]), t[0].max(t[1]));
        if [a, b].iter().any(|x| *x < lo || *x > hi) || dist(c.at(a), ends[0]) > 10.0 * sz.tol || dist(c.at(b), ends[1]) > 10.0 * sz.tol {
            return Ok(None);
        }
    }
    if (b - a) * (t[1] - t[0]) <= 0.0 || c.period().is_some_and(|p| (b - a).abs() > p * (1.0 + 1e-9)) {
        return no("an edge turns round");
    }
    Ok(Some((a, b)))
}

/// The range of a curve that runs from one end to the other in its own direction.
fn between(c: &Curve, ends: [P3; 2], closed: bool) -> R<(f64, f64)> {
    let a = c.project(ends[0], None);
    let Some(p) = c.period() else {
        let b = c.project(ends[1], None);
        return if b > a { Ok((a, b)) } else { no("an edge turns round") };
    };
    if closed {
        return Ok((a, a + p));
    }
    let b = c.project(ends[1], None);
    let b = a + (b - a).rem_euclid(p);
    if b - a < 1e-9 * p { no("an edge shrinks to nothing") } else { Ok((a, b)) }
}

/// About how long the curve is from a to b.
fn way(c: &Curve, a: f64, b: f64) -> f64 {
    let at = |k: usize| c.at(a + (b - a) * k as f64 / 32.0);
    (0..32).map(|k| dist(at(k), at(k + 1))).sum()
}

fn backward(c: Curve) -> Curve {
    match c {
        Curve::Line { p, d } => Curve::Line { p, d: mul(d, -1.0) },
        Curve::Circle { ax, r } => Curve::Circle { ax: Ax { z: mul(ax.z, -1.0), y: mul(ax.y, -1.0), ..ax }, r },
        Curve::Ellipse { ax, a, b } => Curve::Ellipse { ax: Ax { z: mul(ax.z, -1.0), y: mul(ax.y, -1.0), ..ax }, a, b },
        c => c,
    }
}

/// Direction in which the old edge runs, at parameter t.
fn heading(c: &Curve, ed: &GEdge, t: f64) -> P3 {
    mul(unit(c.d1(t).1), (ed.t1 - ed.t0).signum())
}

/// The whole curve in which the two surfaces meet that carries the edge from one end to the
/// other, running the way the old edge did. None where it has no closed form.
fn section(sa: &Surface, sb: &Surface, c: &Curve, ed: &GEdge, ends: [P3; 2], sz: &Size) -> R<Option<Curve>> {
    let Meets::Curves(cs) = meet(sa, sb, 1e-9 * sz.scale) else { return Ok(None) };
    let on = |x: &Curve, p: P3| dist(x.at(x.project(p, None)), p);
    // The two may cross in more than one curve with both ends on them: the one nearest the old.
    let mid = c.at(0.5 * (ed.t0 + ed.t1));
    let best = cs
        .into_iter()
        .filter(|x| ends.iter().all(|p| on(x, *p) <= 10.0 * sz.tol))
        .min_by(|x, y| on(x, mid).total_cmp(&on(y, mid)));
    let Some(x) = best else { return no("the faces no longer meet along an edge") };
    let run = if matches!(x, Curve::Line { .. }) { heading(c, ed, 0.5 * (ed.t0 + ed.t1)) } else { heading(c, ed, ed.t0) };
    let way = dot(unit(x.d1(x.project(ends[0], None)).1), run);
    if way.abs() < 0.2 {
        return no("an edge turns");
    }
    Ok(Some(if way > 0.0 { x } else { backward(x) }))
}

/// A seam of the changed surface through the edge's new ends.
fn seam_curve(s: &Surface, ed: &GEdge, f: usize, ends: [P3; 2]) -> R<Curve> {
    let pc = &ed.pcs.iter().find(|x| x.0 == f).ok_or("face edit: a seam without parameters")?.1;
    let (a, b) = (pc.at(ed.t0), pc.at(ed.t1));
    let up = (b[1] - a[1]).abs() > (b[0] - a[0]).abs();
    let forth = if up { b[1] > a[1] } else { b[0] > a[0] };
    let q = s.invert(ends[0], Some(a));
    let round = |ax: &Ax| add(mul(ax.x, q[0].cos()), mul(ax.y, q[0].sin()));
    let x = match (s, up) {
        (Surface::Cyl(..) | Surface::Cone(..), true) => return Ok(Curve::Line { p: ends[0], d: unit(sub(ends[1], ends[0])) }).and_then(|c| same_way(c, ed)),
        (Surface::Sphere(ax, r), true) => Curve::Circle { ax: Ax { o: ax.o, x: round(ax), y: ax.z, z: cross(round(ax), ax.z) }, r: *r },
        (Surface::Torus(ax, big, r), true) => Curve::Circle { ax: Ax { o: madd(ax.o, round(ax), *big), x: round(ax), y: ax.z, z: cross(round(ax), ax.z) }, r: *r },
        (Surface::Torus(ax, big, r), false) => Curve::Circle { ax: Ax { o: madd(ax.o, ax.z, r * q[1].sin()), ..*ax }, r: big + r * q[1].cos() },
        _ => return no("a seam of this kind"),
    };
    Ok(if forth { x } else { backward(x) })
}

fn same_way(c: Curve, ed: &GEdge) -> R<Curve> {
    let old = ed.curve.as_ref().unwrap();
    if dot(c.d1(0.0).1, heading(old, ed, 0.5 * (ed.t0 + ed.t1))) < 0.5 { no("a seam turns round") } else { Ok(c) }
}

fn area(p: &[P2]) -> f64 {
    (0..p.len()).map(|k| (p[k], p[(k + 1) % p.len()])).map(|(u, v)| 0.5 * (u[0] * v[1] - v[0] * u[1])).sum()
}

/// Which wire of the face is its outer one, and how that turns: the one round the most area.
fn outer(polys: &[Vec<P2>]) -> (usize, f64) {
    let a: Vec<f64> = polys.iter().map(|p| area(p)).collect();
    let k = (0..a.len()).max_by(|&i, &j| a[i].abs().total_cmp(&a[j].abs())).unwrap_or(0);
    (k, a.get(k).copied().unwrap_or(0.0))
}

/// Whether the holes lie inside the outer wire and turn against it.
fn nested(polys: &[Vec<P2>]) -> bool {
    let (k, a) = outer(polys);
    polys.iter().enumerate().all(|(i, p)| i == k || area(p) * a < 0.0 && poly_in(&polys[k], p[0]))
}

/// What the edited solid must be: the wires of every touched face clear of each other and turned
/// as before, holes inside, no face through another, hollows inside, and a volume that changed
/// the way it should. `was` gives each face's number in the solid before.
fn sound(g: &GBrep, (h, touched): (GBrep, Vec<bool>), was: &[usize], grows: f64, sz: &Size) -> R<GBrep> {
    let dev = 1e-3 * sz.scale;
    for (fi, f) in h.faces.iter().enumerate().filter(|x| touched[x.0]) {
        let old = &g.faces[was[fi]];
        let before = aligned(&old.surf, wire_polys(g, old, dev));
        let after = aligned(&f.surf, wire_polys(&h, f, dev));
        if !wires_clear(&after) || !circles_clear(&h, f, &after, sz.tol) {
            return no("wires of a face would meet");
        }
        if outer(&before).1 * outer(&after).1 <= 0.0 || nested(&before) && !nested(&after) {
            return no("a face would turn");
        }
    }
    // The edited faces against all others, then their neighbours.
    let labels = |one: &dyn Fn(usize) -> bool| -> Vec<(usize, usize)> { (0..h.faces.len()).map(|f| (usize::from(!one(f)), f)).collect() };
    let moved = |f: usize| touched[f] && !same(&h.faces[f].surf, &g.faces[was[f]].surf);
    for set in [labels(&moved), labels(&|f| touched[f] && !moved(f))] {
        if set.iter().any(|x| x.0 == 0) && crate::gcheck::operand_faces_cross(&h, &set, dev)? {
            return no("a face would run into another part of the solid");
        }
    }
    hollows(&h, sz)?;
    if let (Some(a), Some(b)) = (crate::gmass::volume(g), crate::gmass::volume(&h)) {
        if !(b > 0.0) || grows != 0.0 && !((b - a) * grows > 0.0) {
            return no("the volume would not change the right way");
        }
    }
    Ok(h)
}

fn same(a: &Surface, b: &Surface) -> bool {
    format!("{a:?}") == format!("{b:?}")
}

/// Every hollow of a solid lies inside its outer shell and outside the other hollows.
fn hollows(h: &GBrep, sz: &Size) -> R<()> {
    for solid in h.solids.iter().filter(|s| s.len() > 1) {
        let part = |s: usize| {
            let mut one = h.clone();
            one.faces = h.shells[s].iter().map(|&f| h.faces[f].clone()).collect();
            let place = |f: usize| h.shells[s].iter().position(|&x| x == f);
            for e in &mut one.edges {
                e.pcs = e.pcs.iter().filter_map(|x| Some((place(x.0)?, x.1.clone(), x.2.clone()))).collect();
            }
            one.shells = vec![(0..one.faces.len()).collect()];
            one.solids = vec![vec![0]];
            clean(&one)
        };
        let parts: Vec<GBrep> = solid.iter().map(|&s| part(s)).collect();
        let vol: Vec<f64> = parts.iter().map(|p| crate::gmass::volume(p).ok_or("face edit: a hollow of unknown size".to_string())).collect::<R<_>>()?;
        if vol.iter().filter(|v| **v > 0.0).count() != 1 {
            return no("a hollow would turn");
        }
        for (i, a) in parts.iter().enumerate() {
            let rays = crate::gxsect::RayClass::new(a, sz.scale).ok_or("face edit: a hollow cannot be checked")?;
            for b in parts.iter().enumerate().filter(|x| x.0 != i && vol[x.0] < 0.0).map(|x| x.1) {
                let p = b.verts.first().ok_or("face edit: a hollow without corners")?.p;
                if rays.inside(p) != Some(vol[i] > 0.0) {
                    return no("a hollow would come out of the solid");
                }
            }
        }
    }
    Ok(())
}

/// Takes the faces away and closes the gap with the faces around it.
pub fn remove(g: &GBrep, faces: &[usize]) -> R<GBrep> {
    let _budget = crate::budget::guard();
    if faces.is_empty() || faces.iter().any(|&f| f >= g.faces.len()) {
        return no("no such face");
    }
    let mut g = clean(g);
    let sz = size(&g);
    let mut left: Vec<usize> = faces.to_vec();
    left.sort_unstable();
    left.dedup();
    // One connected patch after another.
    while let Some(&first) = left.first() {
        let ef = edge_faces(&g);
        let mut patch = vec![first];
        let mut k = 0;
        while k < patch.len() {
            for &(e, _) in g.faces[patch[k]].wires.iter().flatten() {
                for &(f, _) in &ef[e] {
                    if left.contains(&f) && !patch.contains(&f) {
                        patch.push(f);
                    }
                }
            }
            k += 1;
        }
        let (h, was) = close(&g, &ef, &patch, &sz)?;
        left = left.iter().filter(|f| !patch.contains(f)).map(|f| was.iter().position(|w| w == f).unwrap()).collect();
        g = h;
    }
    Ok(g)
}

/// A stretch of the gap's boundary along one kept face: the face, its wire, the edges in the
/// wire's order from corner `from` to corner `to`, and whether it is the whole wire.
#[derive(Clone, Debug)]
struct Run {
    face: usize,
    wire: usize,
    edges: Vec<(usize, bool)>,
    from: usize,
    to: usize,
    whole: bool,
}

impl Run {
    /// Its corners in the order round the gap (the wires of a reversed face run the other way).
    fn around(&self, g: &GBrep) -> (usize, usize) {
        if g.faces[self.face].rev { (self.to, self.from) } else { (self.from, self.to) }
    }
}

fn runs(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize]) -> Vec<Run> {
    let cut = |e: usize| ef[e].iter().any(|u| patch.contains(&u.0));
    let ends = |&(e, fw): &(usize, bool)| if fw { (g.edges[e].v0, g.edges[e].v1) } else { (g.edges[e].v1, g.edges[e].v0) };
    let mut out = Vec::new();
    for (face, f) in g.faces.iter().enumerate().filter(|x| !patch.contains(&x.0)) {
        for (wire, w) in f.wires.iter().enumerate() {
            if !w.iter().any(|u| cut(u.0)) {
                continue;
            }
            let Some(start) = w.iter().position(|u| !cut(u.0)) else {
                let v = ends(&w[0]).0;
                out.push(Run { face, wire, edges: w.clone(), from: v, to: v, whole: true });
                continue;
            };
            let mut now: Vec<(usize, bool)> = Vec::new();
            for k in 1..=w.len() {
                let u = w[(start + k) % w.len()];
                if cut(u.0) {
                    now.push(u);
                } else if !now.is_empty() {
                    let edges = std::mem::take(&mut now);
                    out.push(Run { face, wire, from: ends(&edges[0]).0, to: ends(edges.last().unwrap()).1, edges, whole: false });
                }
            }
        }
    }
    out
}

/// The solid without the faces of one connected patch, and each face's number before.
fn close(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    let rs = runs(g, ef, patch);
    if std::env::var_os("BZK_DEBUG_EDIT").is_some() {
        let kind = |f: usize| format!("{:?}", g.faces[f].surf).chars().take_while(|c| *c != '(').collect::<String>();
        eprintln!("patch {:?}", patch.iter().map(|&f| (f, kind(f), g.faces[f].wires.len())).collect::<Vec<_>>());
        for r in &rs {
            eprintln!("  {} f{} w{}/{} v{} -> v{} whole {} edges {:?}", kind(r.face), r.face, r.wire, g.faces[r.face].wires.len(), r.from, r.to, r.whole, r.edges.iter().map(|&(e, _)| (e, g.edges[e].v0, g.edges[e].v1)).collect::<Vec<_>>());
        }
    }
    if rs.is_empty() {
        return no("nothing would be left");
    }
    // A hole, a pocket or a boss: its boundary goes all the way round in every face it stands on.
    if rs.iter().all(|r| r.whole) {
        let ways: Vec<Option<bool>> = rs
            .iter()
            .map(|r| {
                let f = &g.faces[r.face];
                let polys = aligned(&f.surf, wire_polys(g, f, 1e-3 * sz.scale));
                (f.wires.len() > 1 && nested(&polys)).then(|| outer(&polys).0 == r.wire)
            })
            .collect();
        if ways.iter().all(|w| w.is_some()) {
            return plug(g, patch, &rs, &ways, sz);
        }
    }
    match rs.len() {
        // A round between two faces that go all the way round, each with one closed run.
        2 if rs.iter().all(|r| r.from == r.to) => join(g, ef, patch, &rs, [0, 1], sz),
        3 => corner(g, patch, &rs, sz),
        4 => {
            // In order round the gap: each run of a kept face goes against the patch's own.
            let mut order = vec![0];
            while order.len() < 4 {
                let at = rs[*order.last().unwrap()].around(g).0;
                let Some(n) = (0..4).find(|k| !order.contains(k) && rs[*k].around(g).1 == at) else { return no("the gap's boundary is not one loop") };
                order.push(n);
            }
            // The two faces that meet again are those the patch went over into smoothly.
            let smooth = |r: usize| {
                rs[r].edges.iter().all(|&(e, _)| {
                    let ed = &g.edges[e];
                    ed.curve.as_ref().is_some_and(|c| ef[e].len() == 2 && kind_of(g, ed, c, &ef[e]) == Kind::Tangent)
                })
            };
            let score = |a: usize, b: usize| usize::from(smooth(order[a])) + usize::from(smooth(order[b]));
            let (x, y) = (score(0, 2), score(1, 3));
            let pairs = if x >= y { [[0, 2], [1, 3]] } else { [[1, 3], [0, 2]] };
            let first = join(g, ef, patch, &rs, pairs[0].map(|k| order[k]), sz);
            if x != y {
                return first;
            }
            // Either pair may close it: only one of them must.
            match (first, join(g, ef, patch, &rs, pairs[1].map(|k| order[k]), sz)) {
                (Ok(_), Ok(_)) => no("the gap can be closed in two ways"),
                (Ok(x), Err(_)) | (Err(_), Ok(x)) => Ok(x),
                (Err(e), Err(_)) => Err(e),
            }
        }
        _ => no("the faces around the gap do not close it"),
    }
}

/// Drops a patch that ends in whole wires. A face it left through a hole loses the hole. A face
/// it bounded from outside (`ways`: the floor of a counterbore, say) goes with it, but what went
/// on from there through a hole in that face now ends in the hole's place: a plug, the other way
/// up.
fn plug(g: &GBrep, patch: &[usize], rs: &[Run], ways: &[Option<bool>], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    let mut h = g.clone();
    let mut touched = vec![false; g.faces.len()];
    let mut was: Vec<usize> = (0..g.faces.len()).collect();
    for fi in 0..g.faces.len() {
        let here: Vec<usize> = (0..rs.len()).filter(|&k| rs[k].face == fi).collect();
        if here.is_empty() {
            continue;
        }
        touched[fi] = true;
        let rest: Vec<Vec<(usize, bool)>> = g.faces[fi].wires.iter().enumerate().filter(|x| !here.iter().any(|&k| rs[k].wire == x.0)).map(|x| x.1.clone()).collect();
        if !here.iter().any(|&k| ways[k] == Some(true)) {
            h.faces[fi].wires = rest;
            continue;
        }
        if rest.is_empty() {
            return no("nothing would be left of a face beside the gap");
        }
        for (k, w) in rest.into_iter().enumerate() {
            let wire: Vec<(usize, bool)> = w.iter().rev().map(|&(e, fw)| (e, !fw)).collect();
            let old = &g.faces[fi];
            let face = GFace { surf: old.surf.clone(), rev: !old.rev, wires: vec![wire], tol: old.tol };
            if k == 0 {
                h.faces[fi] = face;
                continue;
            }
            let id = h.faces.len();
            for &(e, _) in &w {
                h.edges[e].pcs.iter_mut().filter(|x| x.0 == fi).for_each(|x| x.0 = id);
            }
            h.faces.push(face);
            h.shells.iter_mut().filter(|s| s.contains(&fi)).for_each(|s| s.push(id));
            touched.push(true);
            was.push(fi);
        }
    }
    let (h, kept) = without(h, patch);
    let was: Vec<usize> = kept.iter().map(|&f| was[f]).collect();
    let touched = kept.iter().map(|&f| touched[f]).collect();
    Ok((sound(g, (h, touched), &was, 0.0, sz)?, was))
}

/// The solid without the faces of the patch, and each face's number before.
fn without(mut h: GBrep, patch: &[usize]) -> (GBrep, Vec<usize>) {
    let was: Vec<usize> = (0..h.faces.len()).filter(|f| !patch.contains(f)).collect();
    let mut now = vec![usize::MAX; h.faces.len()];
    was.iter().enumerate().for_each(|(k, &f)| now[f] = k);
    h.faces = was.iter().map(|&f| h.faces[f].clone()).collect();
    for e in &mut h.edges {
        e.pcs.retain(|x| now[x.0] != usize::MAX);
        e.pcs.iter_mut().for_each(|x| x.0 = now[x.0]);
    }
    for s in &mut h.shells {
        *s = s.iter().map(|&f| now[f]).filter(|&f| f != usize::MAX).collect();
    }
    crate::gfillet::compact(&mut h);
    (h, was)
}

/// The place where the given faces meet, near p.
fn common(g: &GBrep, faces: &[usize], p: P3, seam: Option<(P3, P3)>, sz: &Size) -> R<P3> {
    let mut cons: Vec<Con> = Vec::new();
    for &f in faces {
        if sdist(&g.faces[f].surf, p).is_none() {
            return no("a gap beside a face of this kind");
        }
        cons.push(Con::Surf(&g.faces[f].surf));
    }
    if let Some((o, n)) = seam {
        cons.push(Con::Plane(o, n));
    }
    match solve_point(&cons, p, sz.scale).filter(|r| r.1 > 1e-8) {
        Some((q, _)) => Ok(q),
        None => no("the faces around the gap do not meet"),
    }
}

/// The middle of a run.
fn middle(g: &GBrep, r: &Run) -> P3 {
    let pts: Vec<P3> = r.edges.iter().filter_map(|&(e, _)| { let ed = &g.edges[e]; ed.curve.as_ref().map(|c| c.at(0.5 * (ed.t0 + ed.t1))) }).collect();
    mul(pts.iter().fold([0.0; 3], |a, p| add(a, *p)), 1.0 / pts.len().max(1) as f64)
}

/// Lets every kept edge that ended at one of the corners end at `to` instead.
fn pull(h: &mut GBrep, corners: &[usize], to: usize) {
    for e in &mut h.edges {
        for v in [&mut e.v0, &mut e.v1] {
            if corners.contains(v) {
                *v = to;
            }
        }
    }
}

/// Closes a gap with three faces around it in one corner.
fn corner(g: &GBrep, patch: &[usize], rs: &[Run], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    let c = mul(rs.iter().fold([0.0; 3], |a, r| add(a, middle(g, r))), 1.0 / 3.0);
    let q = common(g, &[rs[0].face, rs[1].face, rs[2].face], c, None, sz)?;
    let mut h = g.clone();
    let v = h.verts.len();
    h.verts.push(GVert { p: q, tol: sz.tol });
    let ends: Vec<usize> = rs.iter().flat_map(|r| [r.from, r.to]).collect();
    pull(&mut h, &ends, v);
    for r in rs {
        h.faces[r.face].wires[r.wire].retain(|u| !r.edges.contains(u));
    }
    finish(g, h, patch, &[(v, q)], None, sz)
}

/// Closes a gap by letting the faces of two of its runs, `pair`, meet in a new edge; the faces
/// of the others are trimmed at its ends.
fn join(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize], rs: &[Run], pair: [usize; 2], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    let [ra, rb] = pair.map(|k| &rs[k]);
    if ra.face == rb.face {
        return no("a gap between a face and itself");
    }
    let mut h = g.clone();
    let nv = h.verts.len();
    let mut set: Vec<(usize, P3)> = Vec::new();
    let mut new_corner = |h: &mut GBrep, q: P3, ends: &[usize]| {
        let v = h.verts.len();
        h.verts.push(GVert { p: q, tol: sz.tol });
        pull(h, ends, v);
        set.push((v, q));
        v
    };
    // The new edge runs as the first face's wire did, from the corner beside the run's start.
    let mut start = rb.from;
    let (from, to) = if rs.len() == 2 {
        // A closed edge starts where a seam runs into it.
        let seam = [ra, rb].into_iter().find_map(|r| {
            let s = &g.faces[r.face];
            let v = r.from;
            let on = g.edges.iter().enumerate().any(|(e, ed)| (ed.v0 == v || ed.v1 == v) && ef[e].len() == 2 && ef[e][0].0 == ef[e][1].0 && ef[e][0].0 == r.face);
            on.then(|| meridian(&s.surf, g.verts[v].p)).flatten().map(|m| (m, g.verts[v].p))
        });
        let ((o, n), p) = match seam {
            Some(x) => x,
            None => {
                let p = g.verts[ra.from].p;
                let e = ra.edges[0].0;
                (( p, unit(g.edges[e].curve.as_ref().ok_or("face edit: a degenerate edge")?.d1(g.edges[e].t0).1)), p)
            }
        };
        let q = common(g, &[ra.face, rb.face], p, Some((o, n)), sz)?;
        let v = new_corner(&mut h, q, &[ra.from, rb.from]);
        (v, v)
    } else {
        // The runs beside the first one's start and its end.
        let side = |v: usize| rs.iter().enumerate().find(|(k, r)| !pair.contains(k) && (r.from == v || r.to == v)).map(|x| x.1);
        let (Some(rc), Some(rd)) = (side(ra.from), side(ra.to)) else { return no("the gap's boundary is not one loop") };
        if (rc.from, rc.to) == (rd.from, rd.to) {
            return no("the gap's boundary is not one loop");
        }
        start = if rc.from == ra.from { rc.to } else { rc.from };
        let mut at = [0, 0];
        for (k, r) in [rc, rd].into_iter().enumerate() {
            let q = common(g, &[ra.face, rb.face, r.face], middle(g, r), None, sz)?;
            at[k] = new_corner(&mut h, q, &[r.from, r.to]);
            h.faces[r.face].wires[r.wire].retain(|u| !r.edges.contains(u));
        }
        (at[0], at[1])
    };
    // The old edge beside the first face says where the new one runs.
    let (e, fw) = ra.edges[0];
    let mut ed = g.edges[e].clone();
    (ed.v0, ed.v1) = if fw { (from, to) } else { (to, from) };
    let (e2, fw2) = rb.edges[0];
    let eb = &g.edges[e2];
    // Edges carry no parameters on planes.
    ed.pcs.retain(|x| x.0 == ra.face);
    if let Some(other) = eb.pcs.iter().find(|x| x.0 == rb.face) {
        // The first corner's parameters on the second face, near where its run had that end.
        let same_start = (start == rb.from) == fw;
        let near = other.1.at(if same_start == fw2 { eb.t0 } else { eb.t1 });
        let ub = g.faces[rb.face].surf.invert(h.verts[ed.v0].p, Some(near));
        ed.pcs.push((rb.face, PCurve::Line { o: ub, d: [0.0; 2] }, None));
    }
    let id = h.edges.len();
    h.edges.push(ed);
    let fwb = !(fw ^ g.faces[ra.face].rev) ^ g.faces[rb.face].rev;
    for (r, f) in [(ra, fw), (rb, fwb)] {
        let w = &mut h.faces[r.face].wires[r.wire];
        let k = w.iter().position(|u| *u == r.edges[0]).unwrap();
        w[k] = (id, f);
        w.retain(|u| !r.edges.contains(u));
    }
    debug_assert!(set.iter().all(|x| x.0 >= nv));
    finish(g, h, patch, &set, Some(id), sz)
}

/// Drops the patch, solves the edges at the new corners and checks the result.
fn finish(g: &GBrep, h: GBrep, patch: &[usize], set: &[(usize, P3)], fresh: Option<usize>, sz: &Size) -> R<(GBrep, Vec<usize>)> {
    // Numbers after the unused corners and edges are gone: the new ones are the last.
    let (nv, ne) = (h.verts.len(), h.edges.len());
    let (h, was) = without(h, patch);
    let set: Vec<(usize, P3)> = set.iter().map(|&(v, q)| (v + h.verts.len() - nv, q)).collect();
    let fresh: Vec<usize> = fresh.iter().map(|&e| e + h.edges.len() - ne).collect();
    if set.iter().any(|&(v, q)| h.verts.get(v).is_none_or(|x| x.p != q)) {
        return no("a corner of the gap is not used");
    }
    let surfs: Vec<Surface> = h.faces.iter().map(|f| f.surf.clone()).collect();
    let shift = vec![0.0; surfs.len()];
    let r = refit(h, &surfs, &[], &shift, &set, &fresh, sz)?;
    Ok((sound(g, r, &was, 0.0, sz)?, was))
}
