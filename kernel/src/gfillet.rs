//! Fillets and chamfers of straight convex edges between two planar faces, built directly on the
//! B-rep (DESIGN.md, "Edge blends on general B-reps").
//!
//! For an edge between planes F1 and F2 with interior angle theta, a fillet of radius r is the
//! cylinder tangent to both planes: it touches them along lines L1, L2 parallel to the edge at
//! r / tan(theta / 2) from it. F1 and F2 lose the strip up to L1 and L2; at each end of the edge
//! the third face G (the vertex must join exactly three faces, all planar there) loses its corner
//! and gains the curve where the cylinder meets G (an ellipse arc, a circle arc when G is normal
//! to the edge). A chamfer is the same with the plane through L1 and L2 and a straight cut in G.
//! Blended edges must not share a vertex. Anything else is refused.

use crate::gbool::{local2, Use};
use crate::gbrep::*;
use crate::geom::*;

type R<T> = Result<T, String>;

/// Faces using an edge: (face, wire, position, forward).
fn edge_uses(g: &GBrep, e: usize) -> Vec<(usize, usize, usize, bool)> {
    let mut v = Vec::new();
    for (fi, f) in g.faces.iter().enumerate() {
        for (wi, w) in f.wires.iter().enumerate() {
            for (k, &(x, fw)) in w.iter().enumerate() {
                if x == e {
                    v.push((fi, wi, k, fw));
                }
            }
        }
    }
    v
}

fn plane_of(f: &GFace) -> Option<(Ax, P3)> {
    match &f.surf {
        Surface::Plane(ax) => Some((*ax, if f.rev { mul(ax.z, -1.0) } else { ax.z })),
        _ => None,
    }
}

/// Intersection of the line p + s d with the line q + t e (coplanar): (s, t).
fn line_line(p: P3, d: P3, q: P3, e: P3) -> Option<(f64, f64)> {
    // p + s d = q + t e, least squares.
    let w = sub(q, p);
    let (dd, de, ee) = (dot(d, d), dot(d, e), dot(e, e));
    let det = dd * ee - de * de;
    if det.abs() < 1e-14 * dd * ee {
        return None;
    }
    let (wd, we) = (dot(w, d), dot(w, e));
    let s = (wd * ee - we * de) / det;
    let t = (wd * de - we * dd) / det;
    Some((s, t))
}

struct Blend {
    e: usize,
    /// Faces and their outward normals; in-face directions from the edge into each face.
    f: [usize; 2],
    d: [P3; 2],
    /// Edge direction (of the edge's curve) and its points at the ends.
    dir: P3,
    p: [P3; 2],
    /// Offset of the tangent lines from the edge in each face.
    t: f64,
}

/// One end of a blended edge: the end face and the two side edges, trimmed.
struct End {
    g: usize,
    /// Side edge in face f[i] at this end and the parameter where it meets the tangent line.
    side: [(usize, f64); 2],
    /// The points on the tangent lines.
    q: [P3; 2],
}

/// Blends (fillet: rolling ball of radius `size`; chamfer: equal distance `size`) the given
/// edges of g.
pub fn blend(g: &GBrep, edges: &[usize], size: f64, fillet: bool) -> R<GBrep> {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in &g.verts {
        for k in 0..3 {
            lo[k] = lo[k].min(v.p[k]);
            hi[k] = hi[k].max(v.p[k]);
        }
    }
    let scale = dist(lo, hi).max(1e-9);
    let tol = (1e-9 * scale).max(1e-7);
    let mut blends: Vec<Blend> = Vec::new();
    let mut used_verts: Vec<usize> = Vec::new();
    for &e in edges {
        let ed = &g.edges[e];
        let Some(Curve::Line { d, .. }) = &ed.curve else { return Err("blend: only straight edges".into()) };
        let uses = edge_uses(g, e);
        if uses.len() != 2 || uses[0].0 == uses[1].0 {
            return Err("blend: the edge is not between two faces".into());
        }
        for v in [ed.v0, ed.v1] {
            if used_verts.contains(&v) {
                return Err("blend: blended edges share a vertex".into());
            }
            used_verts.push(v);
        }
        let mut ff = [0; 2];
        let mut dd = [[0.0; 3]; 2];
        let mut nn = [[0.0; 3]; 2];
        for i in 0..2 {
            let (fi, _, _, fw) = uses[i];
            let (ax, n) = plane_of(&g.faces[fi]).ok_or("blend: a face at the edge is not planar")?;
            // The face lies to the left of the use's direction seen from the surface normal.
            let tu = if fw { *d } else { mul(*d, -1.0) };
            dd[i] = unit(cross(ax.z, tu));
            nn[i] = n;
            ff[i] = fi;
        }
        // Convex: each face runs to the inner side of the other.
        if dot(dd[0], nn[1]) >= -1e-9 || dot(dd[1], nn[0]) >= -1e-9 {
            if std::env::var("BZK_DEBUG_BLEND").is_ok() {
                eprintln!("edge {e} {:?}-{:?} d {:?} uses {:?} dd {:?} nn {:?} rev {} {}", g.verts[ed.v0].p, g.verts[ed.v1].p, d, uses, dd, nn, g.faces[uses[0].0].rev, g.faces[uses[1].0].rev);
            }
            return Err("blend: the edge is not convex".into());
        }
        let theta = dot(dd[0], dd[1]).clamp(-1.0, 1.0).acos();
        let t = if fillet { size / (0.5 * theta).tan() } else { size };
        blends.push(Blend { e, f: ff, d: dd, dir: *d, p: [g.verts[ed.v0].p, g.verts[ed.v1].p], t });
    }

    let mut out = g.clone();
    let mut new_faces: Vec<(Surface, bool, Vec<Use>)> = Vec::new();
    // Parts of faces the blends remove: (face, convex polygon, edges that may touch it).
    let mut regions: Vec<(usize, Vec<P3>, Vec<usize>)> = Vec::new();
    for b in &blends {
        let ed = g.edges[b.e].clone();
        // The ends.
        let mut ends: Vec<End> = Vec::new();
        for (k, v) in [ed.v0, ed.v1].into_iter().enumerate() {
            let at: Vec<usize> = (0..g.edges.len()).filter(|&x| g.edges[x].v0 == v || g.edges[x].v1 == v).collect();
            if at.len() != 3 {
                return Err("blend: an end of the edge does not join exactly three edges".into());
            }
            let mut side = [(usize::MAX, 0.0); 2];
            let mut q = [[0.0; 3]; 2];
            let mut gface: Option<usize> = None;
            for i in 0..2 {
                // The edge of face f[i] at v other than e.
                let a = *at
                    .iter()
                    .find(|&&x| x != b.e && edge_uses(g, x).iter().any(|u| u.0 == b.f[i]))
                    .ok_or("blend: no side edge at an end")?;
                let ad = &g.edges[a];
                let Some(Curve::Line { p: ap, d: adir }) = &ad.curve else {
                    if std::env::var("BZK_DEBUG_BLEND").is_ok() {
                        let kinds: Vec<String> = edge_uses(g, a).iter().map(|u| format!("{:?}", std::mem::discriminant(&g.faces[u.0].surf))).collect();
                        eprintln!("side edge {a} {:?} faces {kinds:?}", ad.curve.as_ref().map(|c| std::mem::discriminant(c)));
                    }
                    return Err("blend: a side edge is not straight".into());
                };
                let lp = add(b.p[k], mul(b.d[i], b.t));
                let (_, s) = line_line(lp, b.dir, *ap, *adir).ok_or("blend: a side edge is parallel to the edge")?;
                // The trimmed point must lie inside the side edge, away from its far end.
                let (t0, t1) = (ad.t0.min(ad.t1), ad.t0.max(ad.t1));
                let far = if ad.v0 == v { ad.t1 } else { ad.t0 };
                let near = if ad.v0 == v { ad.t0 } else { ad.t1 };
                if !(s > t0 && s < t1) || (s - far).abs() < 1e-6 * (t1 - t0) || (s - near).abs() < 1e-9 * (t1 - t0) {
                    return Err("blend: the blend runs past a side edge".into());
                }
                side[i] = (a, s);
                q[i] = add(*ap, mul(*adir, s));
                // The end face: the side edge's other face.
                let gf = edge_uses(g, a).iter().map(|u| u.0).find(|&f| f != b.f[i]).ok_or("blend: side edge with one face")?;
                if gface.is_some_and(|x| x != gf) {
                    return Err("blend: the side edges' other faces differ".into());
                }
                gface = Some(gf);
            }
            let gf = gface.unwrap();
            plane_of(&g.faces[gf]).ok_or("blend: an end face is not planar")?;
            if std::env::var("BZK_DEBUG_BLEND").is_ok() {
                eprintln!("blend e{} faces {:?} end {k} v{v} endface {gf} sides {:?} q {:?}", b.e, b.f, side, q);
            }
            ends.push(End { g: gf, side, q });
        }
        for i in 0..2 {
            regions.push((b.f[i], vec![b.p[0], ends[0].q[i], ends[1].q[i], b.p[1]], vec![b.e, ends[0].side[i].0, ends[1].side[i].0]));
        }
        for (k, en) in ends.iter().enumerate() {
            regions.push((en.g, vec![b.p[k], en.q[0], en.q[1]], vec![en.side[0].0, en.side[1].0]));
        }
        // New vertices: per end, the two trimmed points.
        let mut vq = [[0usize; 2]; 2];
        for (k, en) in ends.iter().enumerate() {
            for i in 0..2 {
                out.verts.push(GVert { p: en.q[i], tol });
                vq[k][i] = out.verts.len() - 1;
            }
        }
        // Trim the side edges to the new vertices.
        for (k, en) in ends.iter().enumerate() {
            let v = if k == 0 { ed.v0 } else { ed.v1 };
            for i in 0..2 {
                let (a, s) = en.side[i];
                let ae = &mut out.edges[a];
                if ae.v0 == v {
                    ae.v0 = vq[k][i];
                    ae.t0 = s;
                } else {
                    ae.v1 = vq[k][i];
                    ae.t1 = s;
                }
            }
        }
        // Tangent lines: replace the edge in each face by its line, same direction.
        let mut lines = [0usize; 2];
        for i in 0..2 {
            let p0 = en_point(&ends, 0, i);
            let len = dist(p0, en_point(&ends, 1, i));
            out.edges.push(GEdge { curve: Some(Curve::Line { p: p0, d: b.dir }), t0: 0.0, t1: len, v0: vq[0][i], v1: vq[1][i], tol, pcs: Vec::new() });
            lines[i] = out.edges.len() - 1;
            let (fi, wi, pos, fw) = edge_uses(&out, b.e).into_iter().find(|u| u.0 == b.f[i]).ok_or("blend: edge lost")?;
            out.faces[fi].wires[wi][pos] = (lines[i], fw);
        }
        // Blend surface and the cuts in the end faces.
        let (surf, axis, rev) = if fillet {
            let bis = unit(add(b.d[0], b.d[1]));
            let half = 0.5 * dot(b.d[0], b.d[1]).clamp(-1.0, 1.0).acos();
            let r = size;
            let c = add(b.p[0], mul(bis, r / half.sin()));
            // x toward the first tangent line, so u runs from the first face to the second.
            let x = unit(sub(add(b.p[0], mul(b.d[0], b.t)), c));
            // y toward the second tangent line, so the blend spans u in (0, pi).
            let x1 = sub(add(b.p[0], mul(b.d[1], b.t)), c);
            let y = unit(sub(x1, mul(x, dot(x1, x))));
            let ax = Ax { o: c, z: cross(x, y), x, y };
            (Surface::Cyl(ax, r), Some(ax), false)
        } else {
            let q0 = add(b.p[0], mul(b.d[0], b.t));
            let q1 = add(b.p[0], mul(b.d[1], b.t));
            let x = unit(sub(q1, q0));
            let ax = Ax { o: q0, z: cross(x, b.dir), x, y: b.dir };
            // Outward: toward the old edge.
            let rev = dot(ax.z, sub(b.p[0], q0)) < 0.0;
            (Surface::Plane(ax), None, rev)
        };
        let mut cuts = [0usize; 2];
        for (k, en) in ends.iter().enumerate() {
            let (gax, _) = plane_of(&g.faces[en.g]).unwrap();
            let curve = match axis {
                None => {
                    let d = sub(en.q[1], en.q[0]);
                    Curve::Line { p: en.q[0], d: unit(d) }
                }
                Some(ax) => cyl_plane(&ax, size, &gax, en.q[0], en.q[1])?,
            };
            let (t0, t1) = match &curve {
                Curve::Line { .. } => (0.0, dist(en.q[0], en.q[1])),
                c => {
                    let a0 = c.project(en.q[0], None);
                    let mut a1 = c.project(en.q[1], Some(a0));
                    // The short way round (the blend's section is less than a half turn).
                    while a1 - a0 > std::f64::consts::PI {
                        a1 -= std::f64::consts::TAU;
                    }
                    while a0 - a1 > std::f64::consts::PI {
                        a1 += std::f64::consts::TAU;
                    }
                    if a1 < a0 {
                        return Err("blend: unexpected arc direction".into());
                    }
                    (a0, a1)
                }
            };
            let dev = dist(curve.at(t0), en.q[0]).max(dist(curve.at(t1), en.q[1]));
            out.edges.push(GEdge { curve: Some(curve), t0, t1, v0: vq[k][0], v1: vq[k][1], tol: tol.max(1.5 * dev), pcs: Vec::new() });
            cuts[k] = out.edges.len() - 1;
            // In the end face: between the two side edges at the old vertex.
            let v = if k == 0 { ed.v0 } else { ed.v1 };
            let gfw = &mut out.faces[en.g].wires;
            let mut done = false;
            for w in gfw.iter_mut() {
                let n = w.len();
                for j in 0..n {
                    let (x, xf) = w[j];
                    let (y, _) = w[(j + 1) % n];
                    let xa = en.side.iter().any(|s| s.0 == x);
                    let ya = en.side.iter().any(|s| s.0 == y);
                    if xa && ya {
                        // x ends at the trimmed point on its face's tangent line.
                        let xe = &out.edges[x];
                        let xend = if xf { xe.v1 } else { xe.v0 };
                        let fw = xend == vq[k][0];
                        if !fw && xend != vq[k][1] {
                            return Err("blend: end face wire does not meet the trimmed points".into());
                        }
                        w.insert(j + 1, (cuts[k], fw));
                        done = true;
                        break;
                    }
                }
                if done {
                    break;
                }
            }
            if !done {
                return Err("blend: the side edges are not consecutive in the end face".into());
            }
            let _ = v;
        }
        // The blend face: each edge used opposite to its use in the neighbour face.
        let mut uses_e: Vec<(usize, bool)> = Vec::new();
        for i in 0..2 {
            let fi = b.f[i];
            let fw = out.faces[fi].wires.iter().flatten().find(|x| x.0 == lines[i]).unwrap().1;
            // Opposite to the neighbour's use as seen from the oriented faces.
            uses_e.push((lines[i], !(fw ^ out.faces[fi].rev) ^ rev));
        }
        for (k, en) in ends.iter().enumerate() {
            let fw = out.faces[en.g].wires.iter().flatten().find(|x| x.0 == cuts[k]).unwrap().1;
            uses_e.push((cuts[k], !(fw ^ out.faces[en.g].rev) ^ rev));
        }
        let mut uses: Vec<Use> = Vec::new();
        for (e, fw) in uses_e {
            let re = &out.edges[e];
            let c = re.curve.as_ref().unwrap();
            let pc = match &surf {
                Surface::Plane(_) => PCurve::Line { o: [0.0, 0.0], d: [0.0, 0.0] },
                s => {
                    let pc = crate::geom::pcurve(c, re.t0, re.t1, s, 1e-9 * scale, None).0;
                    // The blend spans u in [0, pi]: keep its boundary there, off the seam's far side.
                    let mid = pc.at(0.5 * (re.t0 + re.t1))[0];
                    if mid > 1.5 * std::f64::consts::PI {
                        pc.shifted(-std::f64::consts::TAU, 0.0)
                    } else {
                        pc
                    }
                }
            };
            let uvp = |t: f64| match &surf {
                Surface::Plane(ax) => local2(ax, c.at(t)),
                _ => pc.at(t),
            };
            let (a0, a1) = (uvp(re.t0), uvp(re.t1));
            let (v0, v1, uv0, uv1) = if fw { (re.v0, re.v1, a0, a1) } else { (re.v1, re.v0, a1, a0) };
            uses.push(Use { e, fw, pc, pc2: None, v0, v1, uv0, uv1 });
        }
        new_faces.push((surf, rev, uses));
    }
    check_regions(g, &regions, tol)?;
    for (surf, rev, uses) in new_faces {
        let nf = crate::gbool::faces_from_uses(&mut out, &surf, rev, tol, &uses, scale)?;
        if nf.len() != 1 {
            return Err("blend: the blend face did not close".into());
        }
        let shell = out.shells.iter().position(|s| s.contains(&blends_face_hint(&out, &uses))).unwrap_or(0);
        out.shells[shell].push(nf[0]);
    }
    // Remove the blended edges from use (they stay in the list, unused) and drop old vertices.
    compact(&mut out);
    out.fix_tolerances();
    Ok(out)
}

fn en_point(ends: &[End], k: usize, i: usize) -> P3 {
    ends[k].q[i]
}

/// A face next to the blend (for the shell it joins): the face using the first edge.
fn blends_face_hint(g: &GBrep, uses: &[Use]) -> usize {
    let e = uses[0].e;
    g.faces.iter().position(|f| f.wires.iter().flatten().any(|x| x.0 == e)).unwrap_or(0)
}

/// The curve where the cylinder (axis frame ax, radius r) meets the plane through p0, p1 with
/// frame gax: a circle when the plane is normal to the axis, else an ellipse.
pub(crate) fn cyl_plane(ax: &Ax, r: f64, gax: &Ax, p0: P3, p1: P3) -> R<Curve> {
    let n = gax.z;
    let c = dot(ax.z, n);
    if c.abs() < 1e-9 {
        return Err("blend: an end face is parallel to the edge".into());
    }
    // Axis meets the plane at o.
    let s = dot(sub(gax.o, ax.o), n) / c;
    let o = add(ax.o, mul(ax.z, s));
    if (c.abs() - 1.0).abs() < 1e-12 {
        let x = unit(sub(p0, o));
        let z = if c > 0.0 { ax.z } else { mul(ax.z, -1.0) };
        // Orient so the arc from p0 to p1 runs forward the short way.
        let mut cax = Ax { o, z, x, y: cross(z, x) };
        if dot(sub(p1, o), cax.y) < 0.0 {
            cax.z = mul(cax.z, -1.0);
            cax.y = mul(cax.y, -1.0);
        }
        return Ok(Curve::Circle { ax: cax, r });
    }
    let m = unit(cross(ax.z, n));
    let big = unit(cross(n, m));
    let a = r / c.abs();
    // Right-handed (y = z x x), as the curve is written out with z and x only.
    let mut cax = Ax { o, z: n, x: big, y: cross(n, big) };
    // Forward from p0 to p1 the short way.
    let ang = |p: P3| {
        let q = sub(p, o);
        (dot(q, cax.y) / r).atan2(dot(q, cax.x) / a)
    };
    let d = (ang(p1) - ang(p0) + 3.0 * std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI;
    if d < 0.0 {
        cax.z = mul(cax.z, -1.0);
        cax.y = mul(cax.y, -1.0);
    }
    Ok(Curve::Ellipse { ax: cax, a, b: r })
}

/// The removed parts of faces must hold no other edge of the face and must not overlap.
fn check_regions(g: &GBrep, regions: &[(usize, Vec<P3>, Vec<usize>)], tol: f64) -> R<()> {
    let margin = 10.0 * tol;
    let poly2 = |f: usize, poly: &[P3]| -> Option<(Ax, Vec<P2>)> {
        let (ax, _) = plane_of(&g.faces[f])?;
        let mut q: Vec<P2> = poly.iter().map(|p| local2(&ax, *p)).collect();
        let mut ar = 0.0;
        for k in 0..q.len() {
            let (a, b) = (q[k], q[(k + 1) % q.len()]);
            ar += a[0] * b[1] - b[0] * a[1];
        }
        if ar < 0.0 {
            q.reverse();
        }
        Some((ax, q))
    };
    // Signed distance inside a counter-clockwise convex polygon (positive inside).
    let depth = |q: &[P2], p: P2| -> f64 {
        let mut d = f64::INFINITY;
        for k in 0..q.len() {
            let (a, b) = (q[k], q[(k + 1) % q.len()]);
            let e = [b[0] - a[0], b[1] - a[1]];
            let l = (e[0] * e[0] + e[1] * e[1]).sqrt();
            if l < 1e-300 {
                continue;
            }
            d = d.min((e[0] * (p[1] - a[1]) - e[1] * (p[0] - a[0])) / l);
        }
        d
    };
    let mut polys: Vec<(usize, Ax, Vec<P2>)> = Vec::new();
    for (f, poly, skip) in regions {
        let (ax, q) = poly2(*f, poly).ok_or("blend: a face is not planar")?;
        for &(e, _) in g.faces[*f].wires.iter().flatten() {
            if skip.contains(&e) {
                continue;
            }
            let ed = &g.edges[e];
            let Some(c) = &ed.curve else { continue };
            let n = if matches!(c, Curve::Line { .. }) { 16 } else { 256 };
            for k in 0..=n {
                let p = c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / n as f64);
                if depth(&q, local2(&ax, p)) > -margin {
                    return Err("blend: the blend reaches another edge of a face".into());
                }
            }
        }
        polys.push((*f, ax, q));
    }
    // Two removed parts of one face must not overlap (separating axis test, convex polygons).
    for i in 0..polys.len() {
        for j in i + 1..polys.len() {
            if polys[i].0 != polys[j].0 {
                continue;
            }
            let a = &polys[i].2;
            let b: Vec<P2> = regions[j].1.iter().map(|p| local2(&polys[i].1, *p)).collect();
            let mut b = b;
            let mut ar = 0.0;
            for k in 0..b.len() {
                let (p, q) = (b[k], b[(k + 1) % b.len()]);
                ar += p[0] * q[1] - q[0] * p[1];
            }
            if ar < 0.0 {
                b.reverse();
            }
            let separated = |x: &[P2], y: &[P2]| (0..x.len()).any(|k| y.iter().all(|&p| {
                let (a0, a1) = (x[k], x[(k + 1) % x.len()]);
                let e = [a1[0] - a0[0], a1[1] - a0[1]];
                let l = (e[0] * e[0] + e[1] * e[1]).sqrt().max(1e-300);
                (e[0] * (p[1] - a0[1]) - e[1] * (p[0] - a0[0])) / l < margin
            }));
            if !(separated(a, &b) || separated(&b, a)) {
                return Err("blend: two blends overlap in a face".into());
            }
        }
    }
    Ok(())
}

/// Drops vertices and edges no face uses, renumbering the rest.
pub(crate) fn compact(g: &mut GBrep) {
    let mut used_e = vec![false; g.edges.len()];
    for f in &g.faces {
        for &(e, _) in f.wires.iter().flatten() {
            used_e[e] = true;
        }
    }
    let mut emap = vec![usize::MAX; g.edges.len()];
    let mut edges = Vec::new();
    for (i, e) in g.edges.iter().enumerate() {
        if used_e[i] {
            emap[i] = edges.len();
            edges.push(e.clone());
        }
    }
    let mut used_v = vec![false; g.verts.len()];
    for e in &edges {
        used_v[e.v0] = true;
        used_v[e.v1] = true;
    }
    let mut vmap = vec![usize::MAX; g.verts.len()];
    let mut verts = Vec::new();
    for (i, v) in g.verts.iter().enumerate() {
        if used_v[i] {
            vmap[i] = verts.len();
            verts.push(v.clone());
        }
    }
    for e in &mut edges {
        e.v0 = vmap[e.v0];
        e.v1 = vmap[e.v1];
    }
    for f in &mut g.faces {
        for w in &mut f.wires {
            for u in w.iter_mut() {
                u.0 = emap[u.0];
            }
        }
    }
    g.edges = edges;
    g.verts = verts;
}
