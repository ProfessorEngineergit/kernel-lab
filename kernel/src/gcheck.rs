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
    // Only faces whose boxes meet a box of the other operand's faces can cross: mesh those.
    let fb: Vec<(P3, P3)> = (0..out.faces.len()).map(|f| crate::tess::face_box(out, f)).collect();
    let near = |i: usize, j: usize| (0..3).all(|k| fb[i].0[k] <= fb[j].1[k] && fb[j].0[k] <= fb[i].1[k]);
    // A face whose box is not finite is kept, and kept out of the tree.
    let fin: Vec<bool> = fb.iter().map(|b| b.0.iter().chain(b.1.iter()).all(|x| x.is_finite())).collect();
    let tb = Bvh::new(&fb, |f| forig[f].0 == 1 && fin[f]);
    let mut keep: Vec<bool> = fin.iter().map(|&x| !x).collect();
    let mut cand: Vec<u32> = Vec::new();
    for f in 0..out.faces.len() {
        if forig[f].0 != 0 || !fin[f] {
            continue;
        }
        cand.clear();
        tb.query(fb[f].0, fb[f].1, &mut cand);
        for &g in &cand {
            if near(f, g as usize) {
                keep[f] = true;
                keep[g as usize] = true;
            }
        }
    }
    if !keep.iter().any(|&k| k) {
        return Ok(false);
    }
    let mut sub_b = GBrep { verts: out.verts.clone(), edges: out.edges.clone(), faces: Vec::new(), shells: Vec::new(), solids: Vec::new() };
    let mut new_of = vec![usize::MAX; out.faces.len()];
    let mut sub_orig: Vec<(usize, usize)> = Vec::new();
    for f in 0..out.faces.len() {
        if keep[f] {
            new_of[f] = sub_b.faces.len();
            sub_b.faces.push(out.faces[f].clone());
            sub_orig.push(forig[f]);
        }
    }
    for e in sub_b.edges.iter_mut() {
        e.pcs.retain(|x| new_of[x.0] != usize::MAX);
        for x in e.pcs.iter_mut() {
            x.0 = new_of[x.0];
        }
    }
    let forig = &sub_orig[..];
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
    let side = |t: usize| forig.get(m.tri_face[t] as usize).map(|x| x.0);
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
    let tree = Bvh::new(&boxes, |t| side(t) == Some(0));
    let mut cand: Vec<u32> = Vec::new();
    for tb in 0..nt {
        if side(tb) != Some(1) {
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
