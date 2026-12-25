//! A self-check of a boolean's result before it is returned.
//!
//! Every result face is part of a face of one operand. The operands are valid, so faces from the
//! same operand never cross; a crossing can only be between a face from A and one from B, where
//! the section missed or misplaced a curve. The check meshes the result and looks for a triangle
//! from A's faces that crosses one from B's properly (not merely touching, not sharing a
//! vertex), as the bench's checker does with OCCT's mesh.

use crate::bvh::Bvh;
use crate::fxhash::FxMap;
use crate::gbrep::GBrep;
use crate::geom::*;

/// Whether a face from operand 0 and one from operand 1 cross, on a mesh of deflection `defl`.
/// `forig` gives each result face's operand and face there.
pub fn operand_faces_cross(out: &GBrep, forig: &[(usize, usize)], defl: f64) -> Result<bool, String> {
    let ends = |k: usize| (0..forig.len()).filter(|&f| forig[f].0 == k).collect::<Vec<_>>();
    pairs_cross(out, &near_pairs(out, &ends(0), &ends(1), 1e-3 * defl), defl)
}

/// The pairs of a face in `a` and one in `b` that may run through each other.
pub(crate) fn near_pairs(out: &GBrep, a: &[usize], b: &[usize], tol: f64) -> Vec<(usize, usize)> {
    let ap = crate::gapart::Apart::new(out, tol);
    // Faces of unknown extent are paired with all.
    let all = ([f64::NEG_INFINITY; 3], [f64::INFINITY; 3]);
    let boxes = |s: &[usize]| -> Vec<(P3, P3)> { s.iter().map(|&f| ap.hull(f).map_or(all, |h| h.bounds())).collect() };
    let (ba, bb) = (boxes(a), boxes(b));
    let known = |x: &(P3, P3)| x.0.iter().chain(x.1.iter()).all(|x| x.is_finite());
    let tree = Bvh::new(&bb, |k| known(&bb[k]));
    let mut pairs = Vec::new();
    let mut cand: Vec<u32> = Vec::new();
    for (i, &f) in a.iter().enumerate() {
        cand.clear();
        if known(&ba[i]) {
            tree.query(ba[i].0, ba[i].1, &mut cand);
            cand.extend((0..b.len() as u32).filter(|&k| !known(&bb[k as usize])));
        } else {
            cand.extend(0..b.len() as u32);
        }
        pairs.extend(cand.iter().map(|&k| b[k as usize]).filter(|&g| g != f && !ap.apart(f, g)).map(|g| (f, g)));
    }
    pairs
}

/// Whether any of these pairs of faces cross, on a mesh of deflection `defl`.
pub(crate) fn pairs_cross(out: &GBrep, pairs: &[(usize, usize)], defl: f64) -> Result<bool, String> {
    if pairs.is_empty() {
        return Ok(false);
    }
    let mut keep = vec![false; out.faces.len()];
    pairs.iter().for_each(|&(a, b)| (keep[a], keep[b]) = (true, true));
    let mut sub_b = GBrep { verts: out.verts.clone(), edges: out.edges.clone(), faces: Vec::new(), shells: Vec::new(), solids: Vec::new() };
    let mut new_of = vec![usize::MAX; out.faces.len()];
    for f in 0..out.faces.len() {
        if keep[f] {
            new_of[f] = sub_b.faces.len();
            sub_b.faces.push(out.faces[f].clone());
        }
    }
    for e in sub_b.edges.iter_mut() {
        e.pcs.retain(|x| new_of[x.0] != usize::MAX);
        for x in e.pcs.iter_mut() {
            x.0 = new_of[x.0];
        }
    }
    let n = sub_b.faces.len();
    let mut asked = vec![false; n * n];
    let mut first = vec![false; n];
    let mut second = vec![false; n];
    for &(a, b) in pairs {
        let (a, b) = (new_of[a], new_of[b]);
        asked[a * n + b] = true;
        first[a] = true;
        second[b] = true;
    }
    let m = crate::tess::tessellate_labeled(&sub_b, defl, 0.5, f64::INFINITY, None)?;
    let nt = m.idx.len() / 3;
    if m.tri_face.len() != nt {
        return Err("self-check: mesh without face labels".into());
    }
    // Welded vertex ids: equal coordinates are one vertex.
    let mut ids: FxMap<[u64; 3], u32> = FxMap::default();
    let wid: Vec<u32> = m
        .pos
        .iter()
        .map(|p| {
            let k = [p[0].to_bits(), p[1].to_bits(), p[2].to_bits()];
            let n = ids.len() as u32;
            *ids.entry(k).or_insert(n)
        })
        .collect();
    let tri = |t: usize| [m.pos[m.idx[3 * t] as usize], m.pos[m.idx[3 * t + 1] as usize], m.pos[m.idx[3 * t + 2] as usize]];
    let wtri = |t: usize| [wid[m.idx[3 * t] as usize], wid[m.idx[3 * t + 1] as usize], wid[m.idx[3 * t + 2] as usize]];
    let face = |t: usize| m.tri_face[t] as usize;
    let mut boxes: Vec<(P3, P3)> = Vec::with_capacity(nt);
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for t in 0..nt {
        let q = tri(t);
        let mut l = q[0];
        let mut h = q[0];
        for p in &q[1..] {
            for k in 0..3 {
                l[k] = l[k].min(p[k]);
                h[k] = h[k].max(p[k]);
            }
        }
        for k in 0..3 {
            lo[k] = lo[k].min(l[k]);
            hi[k] = hi[k].max(h[k]);
        }
        boxes.push((l, h));
    }
    let eps = 1e-9 * dist(lo, hi);
    let tree = Bvh::new(&boxes, |t| first[face(t)]);
    let mut cand: Vec<u32> = Vec::new();
    for tb in 0..nt {
        if !second[face(tb)] {
            continue;
        }
        let (l, h) = boxes[tb];
        cand.clear();
        tree.query([l[0] - eps, l[1] - eps, l[2] - eps], [h[0] + eps, h[1] + eps, h[2] + eps], &mut cand);
        if cand.is_empty() {
            continue;
        }
        let wb = wtri(tb);
        let qb = tri(tb);
        for &ta in &cand {
            if !asked[face(ta as usize) * n + face(tb)] {
                continue;
            }
            let wa = wtri(ta as usize);
            if wa.iter().any(|x| wb.contains(x)) {
                continue;
            }
            if triangles_cross(&tri(ta as usize), &qb, eps) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Two triangles cross properly: each has corners strictly on both sides of the other's plane
/// and their intervals on the common line overlap by more than eps.
fn triangles_cross(a: &[P3; 3], b: &[P3; 3], eps: f64) -> bool {
    let na = cross(sub(a[1], a[0]), sub(a[2], a[0]));
    let nb = cross(sub(b[1], b[0]), sub(b[2], b[0]));
    let (la, lb) = (len(na), len(nb));
    if la == 0.0 || lb == 0.0 {
        return false;
    }
    let db: [f64; 3] = [0, 1, 2].map(|k| dot(na, sub(b[k], a[0])) / la);
    let da: [f64; 3] = [0, 1, 2].map(|k| dot(nb, sub(a[k], b[0])) / lb);
    let two = |d: &[f64; 3]| d.iter().any(|&x| x > eps) && d.iter().any(|&x| x < -eps);
    if !two(&db) || !two(&da) {
        return false;
    }
    let l = cross(na, nb);
    let ll = len(l);
    if ll == 0.0 {
        return false;
    }
    let l = mul(l, 1.0 / ll);
    // The interval a triangle covers on the line: where its edges cross the other plane.
    let interval = |t: &[P3; 3], d: &[f64; 3]| -> Option<(f64, f64)> {
        let mut ts: Vec<f64> = Vec::with_capacity(3);
        for i in 0..3 {
            let j = (i + 1) % 3;
            let (di, dj) = (d[i], d[j]);
            if (di > 0.0) != (dj > 0.0) && di != dj {
                let s = di / (di - dj);
                ts.push(dot(l, add(t[i], mul(sub(t[j], t[i]), s))));
            } else if di == 0.0 {
                ts.push(dot(l, t[i]));
            }
        }
        if ts.len() < 2 {
            return None;
        }
        let a = ts.iter().cloned().fold(f64::INFINITY, f64::min);
        let b = ts.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        Some((a, b))
    };
    let (Some((a0, a1)), Some((b0, b1))) = (interval(a, &da), interval(b, &db)) else { return false };
    a0.max(b0) < a1.min(b1) - eps
}

#[derive(Clone, Copy)]
pub(crate) enum Closure {
    Import,
    /// With its poor edges recomputed: what is still open is where the file's own faces miss each other.
    Healed,
    /// A result of this kernel, that was judged when it was made.
    Own,
    Split,
}

/// How far the worst shell is open: what its gaps can change in its volume, as a part of its box.
pub(crate) fn open_by(g: &GBrep) -> f64 {
    g.shells.iter().map(|s| closure_error(g, s, 128, Closure::Import).2).fold(0.0, f64::max)
}

pub(crate) fn check_closure(g: &GBrep, mode: Closure) -> Result<P3, String> {
    let mut total = [0.; 3];
    for shell in &g.shells {
        let (area, exceeds, _) = closure_error(g, shell, 32, mode);
        total = add(total, area);
        if exceeds && closure_error(g, shell, 128, mode).1 {
            let op = match mode {
                Closure::Import | Closure::Healed | Closure::Own => "STEP",
                Closure::Split => "split",
            };
            return Err(format!("{op}: shell closure exceeds tolerance"));
        }
    }
    Ok(total)
}

/// Signed tetrahedra about a nearby reference keep roundoff small even
/// when the input is far from the world origin.
pub(crate) fn mesh_volume(mesh: &crate::tess::Mesh) -> f64 {
    let Some(&origin) = mesh.pos.first() else { return 0. };
    let p = |i: u32| sub(mesh.pos[i as usize], origin);
    let sum = mesh.idx.chunks_exact(3)
        .map(|t| dot(p(t[0]), cross(p(t[1]), p(t[2]))))
        .sum::<f64>();
    sum.abs() / 6.
}

/// Changes of reference cancel on closed shells. If the two parts have
/// different local origins, even small gaps can change their combined
/// volume appreciably, especially for thin walls.
pub(crate) fn check_partition(parent: &GBrep, parts: [&GBrep; 2]) -> Result<(), String> {
    let areas = [check_closure(parts[0], Closure::Split)?, check_closure(parts[1], Closure::Split)?];
    if areas == [[0.; 3]; 2] || parent.verts.is_empty() || parts.iter().any(|g| g.verts.is_empty()) {
        return Ok(());
    }
    let mean = |g: &GBrep| {
        let p = g.verts[0].p;
        let sum = g.verts.iter().fold([0.; 3], |a, v| add(a, sub(v.p, p)));
        madd(p, sum, 1. / g.verts.len() as f64)
    };
    let origin = mean(parent);
    let shift = parts.map(|g| sub(mean(g), origin));
    let drift = |a: [P3; 2]| (dot(a[0], shift[0]) + dot(a[1], shift[1])).abs() / 3.;
    let estimate = drift(areas);
    if estimate == 0. {
        return Ok(());
    }
    let volume = if let Some(v) = crate::gmass::volume(parent) {
        v.abs()
    } else if let Some(v) = crate::gmass::volume_estimate(parent, origin) {
        v
    } else {
        let (lo, hi) = crate::gprim::bbox(parent);
        let mesh = crate::tess::tessellate(parent, dist(lo, hi).max(1e-6) * 1e-3, 0.15)?;
        mesh_volume(&mesh)
    };
    // Refine borderline cases before refusing. The coarse strip sum
    // can underestimate a gap when sample points coincide with knots.
    if estimate > 0.5e-6 * volume {
        let fine = parts.map(|g| g.shells.iter().fold([0.; 3], |a, shell| {
            add(a, closure_error(g, shell, 128, Closure::Split).0)
        }));
        if drift(fine) > 1e-6 * volume {
            return Err("split: volume depends on the reference point".into());
        }
    }
    Ok(())
}

/// Estimate the missing vector area along trims. Each gap contributes the
/// oriented strip between the shared 3D edge and its image on the face.
/// A closed shell has zero net vector area. In the divergence integral,
/// shifting the origin by r changes volume by r dot area / 3. Refuse if
/// a shift from the box centre can cost a part per million of
/// the enclosing box. Sample twice to avoid coarse quadrature artefacts.
fn closure_error(g: &GBrep, shell: &[usize], samples: usize, mode: Closure) -> (P3, bool, f64) {
    let suspect = |e: usize| g.edges[e].tol > 1.5e-7;
    if !shell.iter().any(|&i| g.faces[i].wires.iter().flatten().any(|&(e, _)| suspect(e))) {
        return ([0.; 3], false, 0.0);
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut area = [0.0; 3];
    for &i in shell {
        let f = &g.faces[i];
        for &(e, fw) in f.wires.iter().flatten() {
            let ed = &g.edges[e];
            let Some(c) = &ed.curve else { continue };
            let pc = ed.pcs.iter().find(|x| x.0 == i).map(|x| {
                if fw { &x.1 } else { x.2.as_ref().unwrap_or(&x.1) }
            });
            let n = if matches!(c, Curve::Line { .. }) && matches!(f.surf, Surface::Plane(_)) {
                1
            } else if suspect(e) { samples } else { 8 };
            let mut last = None;
            let before = area;
            for k in 0..=n {
                let t = ed.t0 + (ed.t1 - ed.t0) * (k as f64 / n as f64);
                let p = c.at(t);
                for j in 0..3 {
                    lo[j] = lo[j].min(p[j]);
                    hi[j] = hi[j].max(p[j]);
                }
                if !suspect(e) {
                    continue;
                }
                let delta = if let Surface::Plane(ax) = &f.surf {
                    mul(ax.z, dot(sub(ax.o, p), ax.z))
                } else if let Some(pc) = pc {
                    let [u, v] = pc.at(t);
                    sub(f.surf.at(u, v), p)
                } else {
                    continue;
                };
                if let Some((q, prev)) = last {
                    let tangent = add(sub(p, q), mul(sub(delta, prev), 0.5));
                    let strip = cross(add(prev, delta), tangent);
                    area = add(area, mul(strip, if fw ^ f.rev { 0.5 } else { -0.5 }));
                }
                last = Some((p, delta));
            }
            if samples > 32 && std::env::var_os("BZK_DEBUG_HEAL").is_some() && dist(area, before) > 1e-5 {
                eprintln!("closure: face {i} edge {e} tol {:e} adds {:?}", ed.tol, sub(area, before));
            }
        }
    }
    // Half an egg on its flat side: the edges alone have no height.
    if (0..3).any(|k| hi[k] - lo[k] < 1e-6 * dist(lo, hi)) {
        for &i in shell.iter().filter(|&&i| !matches!(g.faces[i].surf, Surface::Plane(_))) {
            let f = &g.faces[i];
            let mut r = [[f64::INFINITY; 2], [f64::NEG_INFINITY; 2]];
            for &(e, _) in f.wires.iter().flatten() {
                let ed = &g.edges[e];
                for pc in ed.pcs.iter().filter(|x| x.0 == i).flat_map(|x| [Some(&x.1), x.2.as_ref()]).flatten() {
                    for k in 0..=8 {
                        let q = pc.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0);
                        for j in 0..2 {
                            (r[0][j], r[1][j]) = (r[0][j].min(q[j]), r[1][j].max(q[j]));
                        }
                    }
                }
            }
            if !(r[0][0] <= r[1][0] && r[0][1] <= r[1][1]) {
                continue;
            }
            for k in 0..25 {
                let at = |j: usize, m: usize| r[0][j] + (r[1][j] - r[0][j]) * m as f64 / 4.0;
                let p = f.surf.at(at(0, k / 5), at(1, k % 5));
                for j in 0..3 {
                    (lo[j], hi[j]) = (lo[j].min(p[j]), hi[j].max(p[j]));
                }
            }
        }
    }
    let [x, y, z] = sub(hi, lo);
    let shift = match mode {
        Closure::Import | Closure::Healed | Closure::Own => len(area) * dist(lo, hi),
        // A thin slice can have a very large diagonal relative to its
        // thickness. Use the actual worst corner of its box, rather than
        // a reference point outside the box along the area vector.
        Closure::Split => dot(area.map(f64::abs), [x, y, z]),
    };
    // What a split's gaps really cost is measured on both parts together (`check_partition`);
    // here only what is open by much more is refused.
    let limit = match mode {
        Closure::Import => 6e-6,
        Closure::Own => 2e-4,
        Closure::Healed | Closure::Split => 2e-5,
    };
    if std::env::var_os("BZK_DEBUG_HEAL").is_some() && shift > 1e-7 * x * y * z {
        eprintln!("closure: open by {:e} of the box, limit {limit:e}, area {area:?}, box {:?}", shift / (x * y * z), [x, y, z]);
    }
    (area, shift > limit * x * y * z, if shift > 0.0 { shift / (x * y * z) } else { 0.0 })
}

#[test]
fn mesh_volume_is_stable_far_from_the_origin() {
    let g = crate::gprim::box_brep([1e9; 3], [1.,0.,0.], [0.,1.,0.], [0.,0.,1.], [2.,3.,5.]);
    let mesh = crate::tess::tessellate(&g, 0.01, 0.1).unwrap();
    assert!((mesh_volume(&mesh) - 30.).abs() < 1e-10);
}

/// The uses of edges whose parameter curves do not lie on them: face, edge, how far off, and that
/// in terms of the edge's tolerance above `slack`.
pub fn pcurves_off(g: &GBrep, slack: f64) -> Vec<(usize, usize, f64)> {
    let mut out = Vec::new();
    for (ei, e) in g.edges.iter().enumerate() {
        let Some(c) = &e.curve else { continue };
        for (f, pc, twin) in &e.pcs {
            let Some(face) = g.faces.get(*f) else {
                out.push((*f, ei, f64::INFINITY));
                continue;
            };
            for q in std::iter::once(pc).chain(twin.as_ref()) {
                let off = (0..=8)
                    .map(|k| e.t0 + (e.t1 - e.t0) * k as f64 / 8.0)
                    .map(|t| { let uv = q.at(t); dist(face.surf.at(uv[0], uv[1]), c.at(t)) })
                    .fold(0.0, f64::max);
                if off > e.tol + slack {
                    out.push((*f, ei, off));
                }
            }
        }
    }
    out
}
