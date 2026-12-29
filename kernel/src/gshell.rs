//! Shell (hollowing) of a general B-rep by exact face offsets.
//!
//! The inner solid I has every face of the solid moved inward by the thickness t (planes shift,
//! cylinders, cones, spheres and tori change radius), except the opened faces, which stay where
//! they are. Its edges and vertices are the intersections of the moved faces, solved per vertex
//! and refitted per edge (lines and circles). Where the solid's edges are convex or tangent this
//! is exactly the offset OCCT builds with its default join; concave edges (where OCCT puts a
//! rolling-ball cylinder) are refused for now. The result is the solid's faces without the
//! opened ones, I's faces turned inside out without the opened ones, and in each opened face the
//! rim between its boundary and I's. Every change of topology the offset would need (an edge
//! that shrinks to nothing or turns round, wires that meet in a face) is refused.

use crate::gbrep::*;
use crate::geom::*;
use crate::gshell_free::{Moved, distance, free, normal};
use crate::gshell_joins::{Ctx, plan};

type R<T> = Result<T, String>;

/// Signed distance to an elementary surface (positive away from its axis or along the plane's
/// x by y normal).
pub(crate) fn sdist(s: &Surface, p: P3) -> Option<f64> {
    Some(match s {
        Surface::Plane(a) => dot(sub(p, a.o), unit(cross(a.x, a.y))),
        Surface::Cyl(a, r) => {
            let q = a.local(p);
            q[0].hypot(q[1]) - r
        }
        Surface::Cone(a, r, ang) => {
            let q = a.local(p);
            let (sa, ca) = ang.sin_cos();
            (q[0].hypot(q[1]) - r - q[2] * sa / ca) * ca
        }
        Surface::Sphere(a, r) => dist(p, a.o) - r,
        Surface::Torus(a, rr, r) => {
            let q = a.local(p);
            (q[0].hypot(q[1]) - rr).hypot(q[2]) - r
        }
        Surface::Extrusion(c, d) if matches!(**c, Curve::Nurbs(_) | Curve::Ellipse { .. }) => crate::gshell_profile::distance(c, *d, p),
        _ if free(s) => distance(s, p, None).0,
        _ => return None,
    })
}

pub(crate) fn grad(s: &Surface, p: P3, h: f64) -> P3 {
    if free(s) || matches!(s, Surface::Extrusion(c, _) if !matches!(**c, Curve::Nurbs(_))) {
        return normal(s, s.invert(p, None));
    }
    let mut g = [0.0; 3];
    for k in 0..3 {
        let (mut a, mut b) = (p, p);
        a[k] += h;
        b[k] -= h;
        g[k] = (sdist(s, a).unwrap() - sdist(s, b).unwrap()) / (2.0 * h);
    }
    g
}

/// The surface moved by `d` along the face's outward normal (n_out at the sample point p).
/// `span` is the face's range of parameters, `tol` what a fitted surface may be off by.
pub(crate) fn offset_surface(s: &Surface, p: P3, n_out: P3, d: f64, h: f64, span: (P2, P2), tol: f64) -> R<Surface> {
    let sigma = if dot(grad(s, p, h), n_out) >= 0.0 { 1.0 } else { -1.0 };
    let k = sigma * d;
    let pos = |r: f64| -> R<f64> {
        if r > 0.0 {
            Ok(r)
        } else {
            Err("shell: a face shrinks to nothing".into())
        }
    };
    Ok(match s {
        Surface::Plane(a) => Surface::Plane(Ax { o: madd(a.o, n_out, d), ..*a }),
        Surface::Cyl(a, r) => Surface::Cyl(*a, pos(r + k)?),
        Surface::Cone(a, r, ang) => Surface::Cone(*a, r + k / ang.cos(), *ang),
        Surface::Sphere(a, r) => Surface::Sphere(*a, pos(r + k)?),
        Surface::Torus(a, rr, r) => Surface::Torus(*a, *rr, pos(r + k)?),
        Surface::Extrusion(c, dir) if std::env::var_os("BZK_NO_SHELL_PROFILE").is_none() => {
            Surface::Extrusion(Box::new(crate::gshell_profile::moved(c, *dir, k, span.0[0], span.1[0], tol)?), *dir)
        }
        _ if free(s) && std::env::var_os("BZK_NO_SHELL_FREE").is_none() => crate::gshell_free::offset(s, span.0, span.1, k, 2.0 * tol)?,
        _ => return Err("shell: a face of this kind cannot be offset yet".into()),
    })
}

/// Solves small linear least squares (J^T J + lambda I) x = J^T b for 3 unknowns.
fn solve3(m: [[f64; 3]; 3], b: P3) -> Option<P3> {
    let det = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(m);
    if d.abs() < 1e-300 {
        return None;
    }
    let mut x = [0.0; 3];
    for k in 0..3 {
        let mut mk = m;
        for i in 0..3 {
            mk[i][k] = b[i];
        }
        x[k] = det(mk) / d;
    }
    Some(x)
}

pub(crate) fn dom(s: &Surface) -> Option<[f64; 4]> {
    if let Surface::Nurbs(n) = s { let (u, v) = (n.ku.domain(), n.kv.domain()); Some([u.0, u.1, v.0, v.1]) } else { None }
}

/// A constraint on a point: an offset surface (zero set of its signed distance) or a plane.
pub(crate) enum Con<'a> {
    Surf(&'a Surface),
    Plane(P3, P3),
    /// Distance from an axis (o, unit z) equal to r.
    Round(P3, P3, f64),
}

impl Con<'_> {
    /// The value at p; `near` keeps the foot found on a free-form surface for the next call.
    fn f(&self, p: P3, near: &mut Option<P2>) -> f64 {
        match self {
            Con::Surf(s) if free(s) => {
                let (x, uv) = distance(s, p, *near);
                *near = Some(uv);
                x
            }
            Con::Surf(s) => sdist(s, p).unwrap_or_else(|| distance(s, p, None).0),
            Con::Plane(o, n) => dot(sub(p, *o), *n),
            Con::Round(o, z, r) => {
                let w = sub(p, *o);
                len(sub(w, mul(*z, dot(w, *z)))) - r
            }
        }
    }
    fn g(&self, p: P3, h: f64, near: Option<P2>) -> P3 {
        match self {
            Con::Surf(s) if free(s) => normal(s, s.invert(p, near)),
            Con::Surf(s) => grad(s, p, h),
            Con::Plane(_, n) => *n,
            Con::Round(..) => {
                let mut g = [0.0; 3];
                for k in 0..3 {
                    let (mut a, mut b) = (p, p);
                    a[k] += h;
                    b[k] -= h;
                    g[k] = (self.f(a, &mut None) - self.f(b, &mut None)) / (2.0 * h);
                }
                g
            }
        }
    }
}

/// The point as far off the planes through p with normals n as d says: where flat faces would meet.
fn off_both(p: P3, n: [P3; 2], d: [f64; 2]) -> P3 {
    let c = dot(n[0], n[1]);
    let k = 1.0 / (1.0 - c * c).max(1e-3);
    madd(madd(p, n[0], k * (d[0] - c * d[1])), n[1], k * (d[1] - c * d[0]))
}

/// Damped Gauss-Newton on the constraints from p0. Returns the point and the smallest
/// eigenvalue of J^T J relative to its largest (rank: near zero when the solution is not
/// isolated).
pub(crate) fn solve_point(cons: &[Con], p0: P3, scale: f64) -> Option<(P3, f64)> {
    let h = 1e-7 * scale;
    let mut p = p0;
    let mut near = vec![None; cons.len()];
    for _ in 0..100 {
        let mut jtj = [[0.0; 3]; 3];
        let mut jtr = [0.0; 3];
        let mut worst: f64 = 0.0;
        for (c, near) in cons.iter().zip(&mut near) {
            let r = c.f(p, near);
            worst = worst.max(r.abs());
            let g = c.g(p, h, *near);
            for i in 0..3 {
                for j in 0..3 {
                    jtj[i][j] += g[i] * g[j];
                }
                jtr[i] -= g[i] * r;
            }
        }
        if worst < 1e-12 * scale {
            break;
        }
        let tr = jtj[0][0] + jtj[1][1] + jtj[2][2];
        let mut m = jtj;
        for i in 0..3 {
            m[i][i] += 1e-12 * tr;
        }
        let dx = solve3(m, jtr)?;
        p = add(p, dx);
        if len(dx) < 1e-15 * scale {
            break;
        }
    }
    // Not a number is no solution either.
    if !cons.iter().zip(&mut near).all(|(c, near)| c.f(p, near).abs() <= 1e-9 * scale) {
        return None;
    }
    // Conditioning: smallest over largest eigenvalue of J^T J (via the characteristic cubic).
    let h = 1e-7 * scale;
    let mut a = [[0.0; 3]; 3];
    for (c, near) in cons.iter().zip(&near) {
        let g = c.g(p, h, *near);
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] += g[i] * g[j];
            }
        }
    }
    Some((p, min_eig_ratio(a)))
}

fn min_eig_ratio(a: [[f64; 3]; 3]) -> f64 {
    // Symmetric 3x3 eigenvalues (trigonometric method).
    let p1 = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
    let q = (a[0][0] + a[1][1] + a[2][2]) / 3.0;
    let p2 = (a[0][0] - q).powi(2) + (a[1][1] - q).powi(2) + (a[2][2] - q).powi(2) + 2.0 * p1;
    let p = (p2 / 6.0).sqrt();
    if p < 1e-300 {
        return 1.0;
    }
    let mut b = a;
    for i in 0..3 {
        for j in 0..3 {
            b[i][j] = (a[i][j] - if i == j { q } else { 0.0 }) / p;
        }
    }
    let detb = b[0][0] * (b[1][1] * b[2][2] - b[1][2] * b[2][1]) - b[0][1] * (b[1][0] * b[2][2] - b[1][2] * b[2][0])
        + b[0][2] * (b[1][0] * b[2][1] - b[1][1] * b[2][0]);
    let r = (detb / 2.0).clamp(-1.0, 1.0);
    let phi = r.acos() / 3.0;
    let e1 = q + 2.0 * p * phi.cos();
    let e3 = q + 2.0 * p * (phi + 2.0 * std::f64::consts::PI / 3.0).cos();
    if e1 <= 0.0 {
        return 0.0;
    }
    (e3 / e1).max(0.0)
}

/// Outward unit normal of face f at the surface point nearest p.
pub(crate) fn n_out(f: &GFace, p: P3, hint: Option<P2>) -> P3 {
    let n = if let Surface::Sphere(a, _) = &f.surf {
        // Also at the poles, where the parameters give no normal.
        mul(unit(sub(p, a.o)), dot(cross(a.x, a.y), a.z).signum())
    } else {
        let uv = f.surf.invert(p, hint);
        normal(&f.surf, uv)
    };
    if f.rev {
        mul(n, -1.0)
    } else {
        n
    }
}

/// Faces using each edge, with the use's direction.
pub(crate) fn edge_faces(g: &GBrep) -> Vec<Vec<(usize, bool)>> {
    let mut ef = vec![Vec::new(); g.edges.len()];
    for (fi, f) in g.faces.iter().enumerate() {
        for &(e, fw) in f.wires.iter().flatten() {
            ef[e].push((fi, fw));
        }
    }
    ef
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub(crate) enum Kind {
    Convex,
    Concave,
    Tangent,
    Seam,
}

/// How the two faces that use the edge (with the uses' directions) meet along it.
pub(crate) fn kind_of(g: &GBrep, ed: &GEdge, c: &Curve, uses: &[(usize, bool)]) -> Kind {
    if uses[0].0 == uses[1].0 {
        return Kind::Seam;
    }
    let (kind, _) = kind_at(g, ed, c, uses, 0.5);
    // Free walls may touch in the middle of an edge and part on both sides of it.
    if kind == Kind::Tangent && uses.iter().any(|u| free(&g.faces[u.0].surf)) && !crate::budget::env_on!("BZK_NO_SHELL_TOUCH") {
        return [0.29, 0.77].iter().map(|&x| kind_at(g, ed, c, uses, x)).find(|x| x.1 < 1.0 - 1e-6).map_or(kind, |x| x.0);
    }
    kind
}

/// What the edge is at the part x of its length, and the cosine between the faces' normals there.
fn kind_at(g: &GBrep, ed: &GEdge, c: &Curve, uses: &[(usize, bool)], x: f64) -> (Kind, f64) {
    let (p, tan) = c.d1(ed.t0 + (ed.t1 - ed.t0) * x);
    let tan = unit(tan);
    let mut dd = [[0.0; 3]; 2];
    let mut nn = [[0.0; 3]; 2];
    for i in 0..2 {
        let (fi, fw) = uses[i];
        let f = &g.faces[fi];
        let uv = f.surf.invert(p, None);
        let ns = normal(&f.surf, uv);
        let tu = if fw { tan } else { mul(tan, -1.0) };
        dd[i] = unit(cross(ns, tu));
        nn[i] = if f.rev { mul(ns, -1.0) } else { ns };
    }
    let cos = dot(nn[0], nn[1]);
    let kind = if cos > 1.0 - 1e-9 {
        Kind::Tangent
    } else if dot(dd[0], nn[1]) < 0.0 && dot(dd[1], nn[0]) < 0.0 {
        Kind::Convex
    } else {
        Kind::Concave
    };
    (kind, cos)
}

/// Picks the face nearest each point (on its surface and inside its boundary).
pub fn pick_faces(g: &GBrep, picks: &[P3]) -> R<Vec<usize>> {
    // Distance to each face: to its surface where the foot lies inside, else to its boundary
    // (as a distance between shapes measures it); ties are ambiguous.
    let mut out = Vec::new();
    for &p in picks {
        let mut cands: Vec<(f64, usize)> = Vec::new();
        for (fi, f) in g.faces.iter().enumerate() {
            let de = f
                .wires
                .iter()
                .flatten()
                .map(|&(e, _)| {
                    let ed = &g.edges[e];
                    ed.curve.as_ref().map_or(f64::INFINITY, |c| {
                        let mut best = f64::INFINITY;
                        for k in 0..=64 {
                            let t = ed.t0 + (ed.t1 - ed.t0) * k as f64 / 64.0;
                            best = best.min(dist(c.at(t), p));
                        }
                        let t = c.project(p, None).clamp(ed.t0.min(ed.t1), ed.t0.max(ed.t1));
                        best.min(dist(c.at(t), p))
                    })
                })
                .fold(f64::INFINITY, f64::min);
            let uv = f.surf.invert(p, None);
            let foot = f.surf.at(uv[0], uv[1]);
            let d = if inside_face(g, fi, foot) { dist(foot, p).min(de) } else { de };
            cands.push((d, fi));
        }
        cands.sort_by(|a, b| a.0.total_cmp(&b.0));
        match cands.as_slice() {
            [] => return Err("shell: no face".into()),
            [x] => out.push(x.1),
            [x, y, ..] => {
                if (y.0 - x.0).abs() <= 1e-9 * (1.0 + x.0) {
                    return Err("shell: ambiguous pick".into());
                }
                out.push(x.1)
            }
        }
    }
    Ok(out)
}

fn bbox_diag(g: &GBrep) -> f64 {
    let (lo, hi) = crate::gprim::bbox(g);
    dist(lo, hi).max(1e-9)
}

/// Chords for an edge so that none strays from its curve by more than `dev` (32 at least where it
/// bends; 4 on a line).
pub(crate) fn chords(ed: &GEdge, c: &Curve, dev: f64) -> usize {
    if matches!(c, Curve::Line { .. }) {
        return 4;
    }
    let at = |k: usize| c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 64.0);
    let sag = match c {
        Curve::Circle { r, .. } => r * (1.0 - ((ed.t1 - ed.t0) / 64.0).cos()),
        _ if dev.is_finite() => (0..32).map(|k| dist(at(2 * k + 1), mul(add(at(2 * k), at(2 * k + 2)), 0.5))).fold(0.0, f64::max),
        _ => 0.0,
    };
    32 * ((sag / dev).sqrt().ceil().clamp(1.0, 32.0) as usize)
}

/// Sampled parameter-space polygons of a face's wires (3D samples inverted on the surface,
/// unwrapped along each wire).
pub(crate) fn wire_polys(g: &GBrep, f: &GFace, dev: f64) -> Vec<Vec<P2>> {
    let mut polys = Vec::new();
    for w in &f.wires {
        let mut poly: Vec<P2> = Vec::new();
        let mut hint: Option<P2> = None;
        // Where a free-form face comes together in a point, one parameter there is the pole's to
        // tell, not the point's: an edge that leaves it starts where the pole's line ends.
        let mut from_pole = false;
        if let (true, Some(&(e, fw))) = (free(&f.surf), w.last()) {
            let ed = &g.edges[e];
            if let (None, Some((_, pc, _))) = (&ed.curve, ed.pcs.first()) {
                hint = Some(pc.at(if fw { ed.t1 } else { ed.t0 }));
                from_pole = true;
            }
        }
        for &(e, fw) in w {
            let ed = &g.edges[e];
            let Some(c) = &ed.curve else {
                // A pole: a point in space, a line in the parameters.
                let Some((_, pc, _)) = ed.pcs.first() else { continue };
                let at = |k: usize| pc.at(if fw { ed.t0 + (ed.t1 - ed.t0) * k as f64 / 4.0 } else { ed.t1 + (ed.t0 - ed.t1) * k as f64 / 4.0 });
                let m = match (f.surf.uperiod(), hint) {
                    (Some(t), Some(h)) => t * ((h[0] - at(0)[0]) / t).round(),
                    _ => 0.0,
                };
                poly.extend((0..4).map(|k| [at(k)[0] + m, at(k)[1]]));
                hint = Some([at(4)[0] + m, at(4)[1]]);
                from_pole = free(&f.surf);
                continue;
            };
            if hint.is_none() && matches!(f.surf, Surface::Cone(..) | Surface::Sphere(..)) && g.edges.iter().any(|x| x.curve.is_none()) {
                // The wire may start at a pole, whose angle only the way from it tells.
                hint = Some(f.surf.invert(c.at(0.5 * (ed.t0 + ed.t1)), None));
            }
            let n = chords(ed, c, dev);
            for k in 0..n {
                let s = k as f64 / n as f64;
                let t = if fw { ed.t0 + (ed.t1 - ed.t0) * s } else { ed.t1 + (ed.t0 - ed.t1) * s };
                let uv = if from_pole && k == 0 { hint.unwrap() } else { f.surf.invert(c.at(t), hint) };
                hint = Some(uv);
                poly.push(uv);
            }
            from_pole = false;
        }
        polys.push(poly);
    }
    polys
}

/// The polygons of a periodic surface moved by whole periods into the span of the widest one, so
/// that a hole is compared with the boundary round it.
pub(crate) fn aligned(s: &Surface, mut polys: Vec<Vec<P2>>) -> Vec<Vec<P2>> {
    for (k, per) in [s.uperiod(), s.vperiod()].into_iter().enumerate() {
        let Some(t) = per else { continue };
        let span = |p: &[P2]| p.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |m, q| (m.0.min(q[k]), m.1.max(q[k])));
        let wide = polys.iter().map(|p| span(p)).max_by(|a, b| (a.1 - a.0).total_cmp(&(b.1 - b.0)));
        let Some((lo, hi)) = wide else { continue };
        for p in polys.iter_mut() {
            let (a, b) = span(p);
            let m = t * ((0.5 * (lo + hi) - 0.5 * (a + b)) / t).round();
            p.iter_mut().for_each(|q| q[k] += m);
        }
    }
    polys
}

fn inside_face(g: &GBrep, fi: usize, p: P3) -> bool {
    let f = &g.faces[fi];
    let polys = aligned(&f.surf, wire_polys(g, f, f64::INFINITY));
    let q = f.surf.invert(p, polys.first().and_then(|w| w.first().copied()));
    // On periodic surfaces the wires may lie a period away from the point's parameters.
    let turns = |t: Option<f64>| t.map_or(vec![0.0], |t| vec![0.0, -t, t]);
    let us = turns(f.surf.uperiod());
    turns(f.surf.vperiod()).iter().any(|dv| us.iter().any(|du| polys.iter().filter(|w| poly_in(w, [q[0] + du, q[1] + dv])).count() % 2 == 1))
}

fn segs_cross(a: P2, b: P2, c: P2, d: P2) -> bool {
    let o = |p: P2, q: P2, r: P2| (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]);
    let (d1, d2, d3, d4) = (o(c, d, a), o(c, d, b), o(a, b, c), o(a, b, d));
    ((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0)) && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))
}

/// No two sampled wire polygons of a face cross, and none crosses itself.
pub(crate) fn wires_clear(polys: &[Vec<P2>]) -> bool {
    // (Where an edge ends a rounding error past the next one's start, the chord between them would count as one
    // that the next but one runs into.)
    let one = |p: &P2, q: &P2| (0..2).all(|k| (p[k] - q[k]).abs() <= 1e-13 * (1.0 + p[k].abs()));
    if polys.iter().any(|p| p.len() > 3 && (0..p.len()).any(|k| one(&p[k], &p[(k + 1) % p.len()]))) {
        let thin: Vec<Vec<P2>> = polys.iter().map(|p| {
            let q: Vec<P2> = (0..p.len()).filter(|&k| !one(&p[k], &p[(k + 1) % p.len()])).map(|k| p[k]).collect();
            if q.len() < 3 { p.clone() } else { q }
        }).collect();
        if thin.iter().zip(polys).any(|(a, b)| a.len() < b.len()) {
            return wires_clear(&thin);
        }
    }
    // (lowest u, highest u, wire, chord, ends), swept in u.
    let mut segs: Vec<(f64, f64, usize, usize, P2, P2)> = polys
        .iter()
        .enumerate()
        .flat_map(|(wi, p)| {
            (0..p.len()).map(move |k| {
                let (a, b) = (p[k], p[(k + 1) % p.len()]);
                (a[0].min(b[0]), a[0].max(b[0]), wi, k, a, b)
            })
        })
        .collect();
    segs.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    for (i, a) in segs.iter().enumerate() {
        let (lo, hi) = (a.4[1].min(a.5[1]), a.4[1].max(a.5[1]));
        for b in segs[i + 1..].iter().take_while(|b| b.0 <= a.1) {
            if b.4[1].min(b.5[1]) > hi || b.4[1].max(b.5[1]) < lo {
                continue;
            }
            if a.2 == b.2 {
                let n = polys[a.2].len();
                if a.3.abs_diff(b.3) == 1 || a.3.abs_diff(b.3) == n - 1 {
                    continue;
                }
            }
            if segs_cross(a.4, a.5, b.4, b.5) {
                return false;
            }
        }
    }
    true
}

/// Sampled chords can miss tangencies. A bore can even grow past the outer
/// circle, leaving two disjoint wires with their containment reversed.
pub(crate) fn circles_clear(g: &GBrep, face: &GFace, polys: &[Vec<P2>], tol: f64) -> bool {
    if !matches!(face.surf, Surface::Plane(_)) || face.wires.len() < 2 {
        return true;
    }
    let mut circles = Vec::new();
    for (wire, poly) in face.wires.iter().zip(polys) {
        let &[(id, _)] = wire.as_slice() else { continue };
        let e = &g.edges[id];
        let Some(Curve::Circle { ax, r }) = &e.curve else { continue };
        if e.v0 != e.v1 { continue; }
        let outer = area(poly) > 0.0;
        for &(c, radius, other_outer) in &circles {
            let d = dist(ax.o, c);
            let gap = match (outer, other_outer) {
                (true, false) => r - radius - d,
                (false, true) => radius - r - d,
                _ => d - r - radius,
            };
            if gap <= tol { return false; }
        }
        // Straight edges that it touches.
        let touched = face.wires.iter().flatten().filter(|u| u.0 != id).any(|u| {
            let e = &g.edges[u.0];
            let Some(c @ Curve::Line { .. }) = &e.curve else { return false };
            let (a, b) = (c.at(e.t0), c.at(e.t1));
            let d = sub(b, a);
            let t = (dot(sub(ax.o, a), d) / dot(d, d)).clamp(0.0, 1.0);
            (dist(madd(a, d, t), ax.o) - r).abs() <= tol
        });
        if touched { return false; }
        circles.push((ax.o, *r, outer));
    }
    true
}

/// Point strictly inside a closed polygon (even-odd).
pub(crate) fn poly_in(poly: &[P2], q: P2) -> bool {
    let mut inside = false;
    for k in 0..poly.len() {
        let (a, b) = (poly[k], poly[(k + 1) % poly.len()]);
        if (a[1] > q[1]) != (b[1] > q[1]) {
            let x = a[0] + (q[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            if x > q[0] {
                inside = !inside;
            }
        }
    }
    inside
}

fn area(p: &[P2]) -> f64 {
    let mut a = 0.0;
    for k in 0..p.len() {
        let (u, v) = (p[k], p[(k + 1) % p.len()]);
        a += u[0] * v[1] - v[0] * u[1];
    }
    0.5 * a
}

/// The vertex at p when it is the apex of the cone all its faces lie on: the moved cone's apex.
fn moved_apex(g: &GBrep, faces: &[usize], edges: &[usize], surfs: &[Surface], p: P3, tol: f64) -> R<Option<P3>> {
    let apex = |s: &Surface| match s {
        Surface::Cone(a, r, ang) => Some(madd(a.o, a.z, -r / ang.tan())),
        _ => None,
    };
    if !edges.iter().any(|&e| g.edges[e].curve.is_none()) || !matches!(g.faces[faces[0]].surf, Surface::Cone(..)) {
        return Ok(None);
    }
    let q = apex(&surfs[faces[0]]).unwrap();
    for &f in faces {
        let (Some(a), Some(b)) = (apex(&g.faces[f].surf), apex(&surfs[f])) else { return Err("shell: another face at a cone's apex".into()) };
        if dist(a, p) > tol || dist(b, q) > tol {
            return Err("shell: cones of different apex meet".into());
        }
    }
    Ok(Some(q))
}

/// The moved edge between an extruded wall and a plane across it: the moved profile itself, over
/// the wall's own first parameter, up to `tol` from its ends. None where it is another edge or runs against that parameter.
fn moved_profile(ed: &GEdge, f: [usize; 2], s: [&Surface; 2], ends: [P3; 2], tol: [f64; 2]) -> Option<(Curve, f64, f64, [PCurve; 2])> {
    let i = s.iter().position(|s| matches!(s, Surface::Extrusion(..)))?;
    let (Surface::Extrusion(c, dir), Surface::Plane(a)) = (s[i], s[1 - i]) else { return None };
    let old = &ed.pcs.iter().find(|x| x.0 == f[i])?.1;
    let (o0, o1) = (old.at(ed.t0), old.at(ed.t1));
    if len(cross(cross(a.x, a.y), *dir)) > 1e-12 || !(o1[0] > o0[0]) {
        return None;
    }
    let (p, q) = (s[i].invert(ends[0], Some(o0)), s[i].invert(ends[1], Some(o1)));
    let lift = mul(*dir, p[1]);
    let cv = c.mapped(&|x| add(x, lift), &|x| x);
    if !(q[0] > p[0]) || dist(cv.at(p[0]), ends[0]) > tol[0] || dist(cv.at(q[0]), ends[1]) > tol[1] {
        return None;
    }
    let flat = crate::gshell_profile::in_plane(&cv, p[0], q[0], a)?;
    let wall = PCurve::Line { o: [0.0, p[1]], d: [1.0, 0.0] };
    Some((cv, p[0], q[0], if i == 0 { [wall, flat] } else { [flat, wall] }))
}

/// The moved edge e as the section of its two moved surfaces, from ends[0] to ends[1]: sampled
/// across the old edge, then fitted. Returns the curve, its last parameter (the first is 0) and
/// its parameter curves on both surfaces, and how far it is off them.
pub(crate) fn moved_section(g: &GBrep, e: usize, f: [usize; 2], s: [&Surface; 2], d: [f64; 2], ends: [P3; 2], tol: f64, scale: f64) -> R<(Curve, f64, [PCurve; 2], f64)> {
    let ed = &g.edges[e];
    let c = ed.curve.as_ref().unwrap();
    let along = (ed.t1 - ed.t0).signum();
    let n = 32;
    // Points of the moved edge and the old edge's direction there.
    let mut qs: Vec<(P3, P3)> = Vec::with_capacity(n + 1);
    for k in 0..=n {
        let (p, tan) = c.d1(ed.t0 + (ed.t1 - ed.t0) * k as f64 / n as f64);
        let tan = mul(unit(tan), along);
        let q = if k == 0 {
            ends[0]
        } else if k == n {
            ends[1]
        } else {
            let [na, nb] = f.map(|f| n_out(&g.faces[f], p, None));
            let guess = madd(madd(p, na, 0.5 * d[0]), nb, 0.5 * d[1]);
            let cons = [Con::Surf(s[0]), Con::Surf(s[1]), Con::Plane(p, tan)];
            let r = solve_point(&cons, guess, scale).or_else(|| solve_point(&cons, off_both(p, [na, nb], d), scale));
            r.ok_or("shell: an edge of the offset does not solve")?.0
        };
        qs.push((q, tan));
    }
    // Where the moved edge is shorter than the old one, the first and last points lie past its ends.
    let near = 1e-3 * dist(ends[0], ends[1]);
    let first = (1..n).find(|&k| dot(sub(qs[k].0, ends[0]), qs[k].1) > near).unwrap_or(n);
    let last = (1..n).rev().find(|&k| dot(sub(ends[1], qs[k].0), qs[k].1) > near).unwrap_or(0);
    if first > 1 {
        qs[0].1 = qs[first].1;
    }
    if last + 1 < n {
        qs[n].1 = qs[last].1;
    }
    let mut hint = f.map(|f| ed.pcs.iter().find(|x| x.0 == f).map(|x| x.1.at(ed.t0)));
    // Where the two faces touch, at an end or on the way, their normals say nothing of the edge's direction: those
    // points are left out, and at an end the points beside it say it.
    let mut xs: Vec<crate::gbool::XS> = Vec::with_capacity(n + 1);
    let mut touch = [false; 2];
    let mut left = 0;
    for k in (0..=n).filter(|&k| k == 0 || k == n || (first..=last).contains(&k)) {
        let (q, tan) = qs[k];
        let ua = s[0].invert(q, hint[0]);
        let ub = s[1].invert(q, hint[1]);
        hint = [Some(ua), Some(ub)];
        let w = cross(unit(s[0].normal(ua[0], ua[1])), unit(s[1].normal(ub[0], ub[1])));
        let w = if len(w) >= 1e-3 {
            unit(w)
        } else {
            left += 1;
            if left > n / 4 || crate::budget::env_on!("BZK_NO_SHELL_TOUCH") {
                return Err("shell: two moved faces nearly touch along an edge".into());
            }
            if k > 0 && k < n {
                continue;
            }
            touch[k / n] = true;
            tan
        };
        let w = if dot(w, tan) < 0.0 { mul(w, -1.0) } else { w };
        // The moved edge must run on the way the old one did.
        if dot(w, tan) < 1e-3 || xs.last().is_some_and(|x| dot(sub(q, x.p), x.d) <= 0.0 || dot(sub(q, x.p), w) <= 0.0) {
            return Err("shell: an edge of the offset turns".into());
        }
        xs.push(crate::gbool::XS { p: q, ua, ub, d: w });
    }
    for end in (0..2).filter(|&k| touch[k]) {
        let at = |i: usize| xs[if end == 0 { i } else { xs.len() - 1 - i }].p;
        let (a, b) = (dist(at(0), at(1)), dist(at(1), at(2)));
        // The parabola through three points, at its first.
        let d = sub(mul(sub(at(1), at(0)), (2.0 * a + b) / (a * (a + b))), mul(sub(at(2), at(1)), a / (b * (a + b))));
        let i = if end == 0 { 0 } else { xs.len() - 1 };
        xs[i].d = mul(unit(d), if end == 0 { 1.0 } else { -1.0 });
    }
    let x = crate::gbool::build_edge(s[0], s[1], xs, tol.min(1e-7_f64.max(1e-10 * scale)), scale).map_err(|e| format!("shell: {e}"))?;
    // On a spline wall the edge may be off by what the old one was, besides.
    let most = 10.0 * tol + if s.iter().any(|s| free(s)) { ed.tol } else { 0.0 };
    if x.dev > most {
        if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
            let c = &x.curve;
            eprintln!("section e{e} f{f:?} off {:e} of {tol:e}, t1 {}, ends {:?} {:?}, params {:?} {:?} / {:?} {:?}, domains {:?} {:?}", x.dev, x.t1, c.at(0.0), c.at(x.t1), x.pa.at(0.0), x.pa.at(x.t1), x.pb.at(0.0), x.pb.at(x.t1), s[0].domain(), s[1].domain());
            for k in 0..=16 {
                let t = x.t1 * k as f64 / 16.0;
                let off = |s: &Surface, pc: &PCurve| { let q = pc.at(t); dist(s.at(q[0], q[1]), c.at(t)) };
                eprintln!("  {k}/16: {:e} {:e}", off(s[0], &x.pa), off(s[1], &x.pb));
            }
        }
        return Err("shell: a moved edge is off its faces".into());
    }
    Ok((x.curve, x.t1, [x.pa, x.pb], x.dev))
}

/// Hollows the solid g: opens the faces `open` and leaves walls of thickness t > 0 inward.
pub fn shell(g: &GBrep, open: &[usize], t: f64) -> R<GBrep> {
    let _budget = crate::budget::guard();
    if !(t > 0.0) {
        return Err("shell: needs a positive thickness".into());
    }
    // Of several solids those are hollowed that own the faces; the others stay as they are.
    if g.solids.len() > 1 {
        let mut all = Vec::new();
        for s in 0..g.solids.len() {
            let (h, faces, _) = crate::gbrep::solids_from(g, &[s]);
            let on: Vec<usize> = (0..faces.len()).filter(|&k| open.contains(&faces[k])).collect();
            all.push(if on.is_empty() { h } else { shell(&h, &on, t)? });
        }
        return Ok(crate::gprim::merge_all(&all));
    }
    if g.solids.len() != 1 || g.solids[0].len() != 1 || g.shells.len() != 1 {
        return Err("shell: one solid with one shell only".into());
    }
    // An imported solid may carry vertices and edges no face uses.
    let mut used = vec![false; g.verts.len()];
    for &(e, _) in g.faces.iter().flat_map(|f| f.wires.iter().flatten()) {
        used[g.edges[e].v0] = true;
        used[g.edges[e].v1] = true;
    }
    let clean = if used.iter().all(|&u| u) {
        None
    } else {
        let mut c = g.clone();
        crate::gfillet::compact(&mut c);
        Some(c)
    };
    let g = clean.as_ref().unwrap_or(g);
    let free_on = std::env::var_os("BZK_NO_SHELL_FREE").is_none();
    let plain = if free_on { crate::gshell_free::plain_revolved(g) } else { None };
    let g = plain.as_ref().unwrap_or(g);
    let scale = bbox_diag(g);
    // A turned body with walls of free form is hollowed in its half-plane; others where their walls do not
    // simply move.
    let turned = || crate::gshell_turned::shell(g, open, t, scale);
    if open.is_empty() || g.faces.iter().any(|f| matches!(f.surf, Surface::Revolution(..))) {
        if let Some(s) = turned() {
            return Ok(s);
        }
        if open.is_empty() {
            return Err("shell: needs a face to open".into());
        }
    }
    if let Some(Ok(s)) = crate::gshell_level::shell_by_levels(g, open, t, scale) {
        return Ok(s);
    }
    // Where the hollow does not keep the solid's arrangement of edges it is built from its walls
    // (gshell_hollow.rs).
    let anew = |e: String| {
        if std::env::var_os("BZK_NO_SHELL_HOLLOW").is_some() {
            return Err(e);
        }
        let folds = (!crate::budget::env_on!("BZK_NO_SHELL_UNFOLD")).then(|| crate::gshell_halves::unfolded(g, open, t)).flatten();
        if let Some((h, of)) = folds {
            return in_pieces(g, h, &of, open, t, scale).map_err(|x| {
                if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                    eprintln!("by its walls, divided: {x}");
                }
                if x.contains("nothing is left") || x.contains("separate solids") { x } else { e }
            });
        }
        let round = |x: String| {
            if !x.contains("cannot be fitted") || crate::budget::env_on!("BZK_NO_SHELL_HALVES") {
                return Err(x);
            }
            in_halves(g, open, t, scale).unwrap_or(Err(x))
        };
        crate::gshell_hollow::hollow(g, open, t, scale).or_else(round).map_err(|x| {
            if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                eprintln!("by its walls: {x}");
            }
            // These are no failures of this way: there is no such shell.
            if x.contains("nothing is left") || x.contains("separate solids") { x } else { e }
        })
    };
    if std::env::var_os("BZK_SHELL_HOLLOW").is_some() {
        return anew("shell: not by its walls".into());
    }
    let again = |e: String| match crate::gshell_again::shell(g, open, t, false) {
        Some(Ok(s)) => Ok(s),
        _ => Err(e),
    };
    let mitred = |e: String| match crate::gshell_again::shell(g, open, t, true) {
        Some(Ok(s)) => Ok(s),
        _ => Err(e),
    };
    // Walls that go over smoothly into each other at the opened face and part below it: moved, they cross where
    // both go on past it.
    let beside = || {
        let ef = edge_faces(g);
        ef.iter().any(|u| u.iter().any(|x| open.contains(&x.0)) && u.iter().any(|x| !open.contains(&x.0) && free(&g.faces[x.0].surf)))
    };
    let wide = |e: String| {
        let parted = ["is not isolated", "does not solve", "off its faces", "leaves its faces", "lost between", "nearly touch"].iter().any(|x| e.contains(x));
        if !parted || crate::budget::env_on!("BZK_NO_SHELL_LONG") || !beside() {
            return Err(e);
        }
        moved(g, open, t, scale, Some(2.0)).map_err(|x| {
            if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                eprintln!("with longer walls: {x}");
            }
            e
        })
    };
    let mouth = |e: String| {
        if e.contains("nothing is left") || e.contains("separate solids") {
            return Err(e);
        }
        match crate::gshell_mouth::shell(g, open, t, scale) {
            Some(Ok(s)) => Ok(s),
            _ => Err(e),
        }
    };
    // Rounds of free form at the opened face that the wall swallows have no wall of their own behind them.
    if !crate::budget::env_on!("BZK_NO_SHELL_ROUNDS") && !crate::budget::env_on!("BZK_NO_SHELL_ROUNDS_FREE") && swallowed(g, open, t).iter().any(|&f| free(&g.faces[f].surf)) {
        if let Ok(s) = without_rounds(g, open, t) {
            return Ok(s);
        }
    }
    moved(g, open, t, scale, None).or_else(wide).or_else(|e| turned().ok_or(e)).or_else(again).or_else(anew).or_else(mitred).or_else(mouth).or_else(|e| {
        if crate::budget::env_on!("BZK_NO_SHELL_ROUNDS") || e.contains("nothing is left") || e.contains("separate solids") {
            return Err(e);
        }
        let said = |way: &str, x: String| {
            if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                eprintln!("{way}: {x}");
            }
        };
        without_rounds(g, open, t).or_else(|x| {
            said("without its rounds", x);
            one_by_one(g, open, t)
        }).map_err(|x| {
            said("one opening at a time", x);
            e
        })
    })
}

/// The shell built from its walls, those of free form that go all the way round in two halves. None where
/// there are none.
fn in_halves(g: &GBrep, open: &[usize], t: f64, scale: f64) -> Option<R<GBrep>> {
    Some(in_pieces(g, crate::gshell_halves::halved(g)?, &[], open, t, scale))
}

/// The shell of g built from the walls of h: the same solid with some faces divided. `of` tells which face each of
/// h's is from, where they lie on parts of its surface.
fn in_pieces(g: &GBrep, mut h: GBrep, of: &[usize], open: &[usize], t: f64, scale: f64) -> R<GBrep> {
    // Outside the parts become one face again.
    let n = g.faces.len();
    let tags: Vec<u32> = h.faces.iter().map(|f| f.tag).collect();
    h.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    crate::gshell_hollow::hollow(&h, open, t, scale).map(|mut r| {
        for f in r.faces.iter_mut().filter(|f| f.tag > 0) {
            if let Some(&k) = of.get(f.tag as usize - 1) {
                f.surf = g.faces[k].surf.clone();
            }
        }
        let (mut r, _) = crate::gunify::unify_where(&r, &|a, b| r.faces[a].tag > 0 && r.faces[b].tag > 0 && (r.faces[a].tag as usize > n || r.faces[b].tag as usize > n));
        r.faces.iter_mut().for_each(|f| f.tag = (f.tag as usize).checked_sub(1).map_or(0, |k| tags[k]));
        r
    })
}

/// The shell of a solid with openings side by side: all but one of them are pushed out until the wall
/// behind them lies outside, the solid is opened at that one, and what sticks out is cut off again.
fn one_by_one(g: &GBrep, open: &[usize], t: f64) -> R<GBrep> {
    if open.len() < 2 || crate::budget::env_on!("BZK_NO_SHELL_ONE") {
        return Err("one opening only".into());
    }
    let ef = edge_faces(g);
    // Where an opening meets a kept face in a concave edge, the wall ends there in its own way.
    let free = |f: usize| {
        g.faces[f].wires.iter().flatten().all(|&(e, _)| {
            let ed = &g.edges[e];
            let Some(c) = &ed.curve else { return false };
            ef[e].iter().all(|x| open.contains(&x.0)) || matches!(kind_of(g, ed, c, &ef[e]), Kind::Convex)
        })
    };
    // The faces by number, to know them again.
    let mut marked = g.clone();
    marked.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let mut last = "an opening beside a concave edge".to_string();
    for &stays in open {
        let out: Vec<usize> = open.iter().copied().filter(|&f| f != stays).collect();
        if !out.iter().all(|&f| free(f)) {
            continue;
        }
        for by in [2.0, 1.25] {
            let one = || -> R<GBrep> {
                let h = crate::gedit::edit(&marked, &out, crate::gedit::Edit::Offset(by * t))?;
                let at: Vec<usize> = (0..h.faces.len()).filter(|&f| h.faces[f].tag as usize == stays + 1).collect();
                if at.is_empty() {
                    return Err("the opening is not found again".into());
                }
                let s = shell(&h, &at, t)?;
                let mut r = crate::gbool::boolean(&s, &marked, crate::gbool::BoolOp::Common)?;
                if r.solids.len() != 1 {
                    return Err("shell: the result falls into separate solids".into());
                }
                r.faces.iter_mut().for_each(|f| f.tag = (f.tag as usize).checked_sub(1).map_or(0, |k| g.faces[k].tag));
                Ok(r)
            };
            match one() {
                Ok(r) => return Ok(r),
                Err(x) => last = x,
            }
        }
    }
    Err(last)
}

/// The shell of a solid whose opened face ends in rounds that the wall swallows: the hollow goes on
/// straight, as it is without the rounds.
fn without_rounds(g: &GBrep, open: &[usize], t: f64) -> R<GBrep> {
    let rounds = swallowed(g, open, t);
    if rounds.is_empty() {
        return Err("no such rounds".into());
    }
    let ef = edge_faces(g);
    // All of them, or those at the opened faces alone where the others hang on something else.
    let near: Vec<usize> = rounds.iter().copied().filter(|&f| g.faces[f].wires.iter().flatten().any(|u| ef[u.0].iter().any(|x| open.contains(&x.0)))).collect();
    let r = without(g, open, t, &rounds);
    if r.is_ok() || near.len() == rounds.len() { r } else { without(g, open, t, &near) }
}

/// The rounds at the opened faces, and those these go over into, that are no larger than the wall is thick.
fn swallowed(g: &GBrep, open: &[usize], t: f64) -> Vec<usize> {
    let ef = edge_faces(g);
    let beside = |f: usize| g.faces[f].wires.iter().flatten().flat_map(|u| ef[u.0].iter().map(|x| x.0)).filter(move |&x| x != f);
    let swallowed = |f: usize| {
        let elementary = matches!(g.faces[f].surf, Surface::Cyl(..) | Surface::Sphere(..) | Surface::Torus(..));
        (elementary || !crate::budget::env_on!("BZK_NO_SHELL_ROUNDS_FREE")) && crate::gunround::outward(g, f).is_some_and(|r| r <= t)
    };
    let mut rounds: Vec<usize> = Vec::new();
    let mut todo: Vec<usize> = open.iter().flat_map(|&f| beside(f)).collect();
    while let Some(f) = todo.pop() {
        if !rounds.contains(&f) && !open.contains(&f) && swallowed(f) {
            rounds.push(f);
            todo.extend(beside(f));
        }
    }
    rounds.sort_unstable();
    rounds
}

fn without(g: &GBrep, open: &[usize], t: f64, rounds: &[usize]) -> R<GBrep> {
    let places = open.iter().map(|&f| (g.faces[f].surf.clone(), g.faces[f].rev)).collect::<Vec<_>>();
    let mut marked = g.clone();
    marked.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let h = crate::gedit::remove(&marked, rounds)?;
    // The opened faces keep their surfaces.
    let mut there = Vec::new();
    for (s, rev) in &places {
        let Surface::Plane(a) = s else { return Err("an opened face that is not flat".into()) };
        there.extend((0..h.faces.len()).filter(|&f| matches!(&h.faces[f].surf, Surface::Plane(b) if h.faces[f].rev == *rev && dot(a.z, b.z) > 1.0 - 1e-12 && dot(sub(b.o, a.o), a.z).abs() < 1e-9 * (1.0 + len(a.o)))));
    }
    there.sort_unstable();
    there.dedup();
    if there.len() != open.len() {
        return Err("the opened faces are not found again".into());
    }
    let s = shell(&h, &there, t)?;
    // What it was hollowed by touches the solid in the opened face alone, and is taken out of it as it is.
    let hollowed = || -> R<GBrep> {
        let [way] = there[..] else { return Err("several openings".into()) };
        let room = crate::gshell_mouth::room(&s, &h, way, h.faces[way].tag, bbox_diag(g))?;
        crate::gbool::boolean(&marked, &room, crate::gbool::BoolOp::Cut)
    };
    let mut r = hollowed().or_else(|e| {
        if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
            eprintln!("without its rounds, by the hollow: {e}");
        }
        crate::gbool::boolean(&s, &marked, crate::gbool::BoolOp::Common)
    })?;
    if r.solids.len() != 1 {
        return Err("shell: the result falls into separate solids".into());
    }
    r.faces.iter_mut().for_each(|f| f.tag = (f.tag as usize).checked_sub(1).map_or(0, |k| g.faces[k].tag));
    Ok(r)
}

/// The shell whose hollow has a face, edge and corner for each of the solid's.
/// (long: by how many thicknesses walls of free form first go on past their edges.)
fn moved(g: &GBrep, open: &[usize], t: f64, scale: f64, long: Option<f64>) -> R<GBrep> {
    let mut longer = None;
    if let Some(by) = long {
        let mut h = g.clone();
        h.faces.iter_mut().filter(|f| free(&f.surf)).for_each(|f| f.surf = crate::gextend::surface_to(&f.surf, by * t, 1.0));
        longer = Some(h);
    }
    let g = longer.as_ref().unwrap_or(g);
    let free_on = std::env::var_os("BZK_NO_SHELL_FREE").is_none();
    let h = 1e-7 * scale;
    let tol = (1e-9 * scale).max(1e-7);
    let ef = edge_faces(g);
    let is_open = |f: usize| open.contains(&f);
    let d_of = |f: usize| if is_open(f) { 0.0 } else { -t };

    // Offset surfaces, checked at a boundary point of each face.
    let mut surfs: Vec<Surface> = Vec::with_capacity(g.faces.len());
    for (fi, f) in g.faces.iter().enumerate() {
        let (e, _) = *f.wires.iter().flatten().find(|&&(e, _)| g.edges[e].curve.is_some()).ok_or("shell: a face without edges")?;
        let ed = &g.edges[e];
        let pe = ed.curve.as_ref().unwrap().at(0.5 * (ed.t0 + ed.t1));
        // The surface point under the edge (edges lie on their faces only within tolerance).
        let uv = f.surf.invert(pe, None);
        let p = f.surf.at(uv[0], uv[1]);
        let n = n_out(f, p, Some(uv));
        sdist(&f.surf, p).ok_or("shell: a face of this kind cannot be offset yet")?;
        let span = if matches!(f.surf, Surface::Extrusion(..)) || free(&f.surf) && !is_open(fi) {
            let (lo, hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
            wire_polys(g, f, f64::INFINITY).iter().flatten().fold((lo, hi), |m, q| ([m.0[0].min(q[0]), m.0[1].min(q[1])], [m.1[0].max(q[0]), m.1[1].max(q[1])]))
        } else {
            ([0.0; 2], [0.0; 2])
        };
        let s = if is_open(fi) {
            f.surf.clone()
        } else if long.is_some() && free(&f.surf) {
            // As far as it goes on now.
            let k = if dot(grad(&f.surf, p, h), n) >= 0.0 { d_of(fi) } else { -d_of(fi) };
            crate::gshell_free::offset_to(&f.surf, span.0, span.1, f64::INFINITY, k, 2e-10 * scale)?
        } else {
            offset_surface(&f.surf, p, n, d_of(fi), h, span, 1e-10 * scale)?
        };
        let q = madd(p, n, d_of(fi));
        if sdist(&s, q).unwrap().abs() > 1e-9 * scale {
            if std::env::var("BZK_DEBUG_SHELL").is_ok() {
                eprintln!("offset check face {fi} {:?} rev {} miss {:e}", f.surf, f.rev, sdist(&s, q).unwrap());
            }
            return Err("shell: offset surface check failed".into());
        }
        surfs.push(s);
    }

    let poles_ok = std::env::var_os("BZK_NO_SHELL_POLES").is_none();
    // Edge kinds.
    let mut kinds = vec![Kind::Convex; g.edges.len()];
    // Edges where an opened face goes over smoothly into a kept one.
    let mut tangent_open: Vec<usize> = Vec::new();
    for (e, ed) in g.edges.iter().enumerate() {
        let uses = &ef[e];
        if ed.curve.is_none() && uses.len() == 1 && poles_ok {
            // A pole moves with its vertex.
            let s = &g.faces[uses[0].0].surf;
            if !(matches!(s, Surface::Cone(..) | Surface::Sphere(..)) || free(s)) || is_open(uses[0].0) {
                return Err("shell: a degenerate edge".into());
            }
            kinds[e] = Kind::Seam;
            continue;
        }
        if uses.len() != 2 {
            return Err("shell: an edge not shared by two faces".into());
        }
        let Some(c) = &ed.curve else { return Err("shell: a degenerate edge".into()) };
        kinds[e] = kind_of(g, ed, c, uses);
        if kinds[e] == Kind::Tangent && d_of(uses[0].0) != d_of(uses[1].0) {
            tangent_open.push(e);
        }
    }
    if !tangent_open.is_empty() && std::env::var_os("BZK_NO_SHELL_RIBBON").is_some() {
        return Err("shell: an opened face is tangent to a kept one".into());
    }

    // New vertices: on every offset face at the vertex, and on the moved tangent and seam edges.
    let mut vfaces: Vec<Vec<usize>> = vec![Vec::new(); g.verts.len()];
    let mut vedges: Vec<Vec<usize>> = vec![Vec::new(); g.verts.len()];
    for (e, ed) in g.edges.iter().enumerate() {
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
    if std::env::var("BZK_DEBUG_SHELL").is_ok() {
        describe(g, &ef, &kinds, open, t);
    }
    // Concave edges between kept faces get a rolling-ball join (gshell_joins.rs); closed circles on
    // their own (a boss on a face) get a whole ring.
    let concave: Vec<usize> = (0..g.edges.len()).filter(|&e| kinds[e] == Kind::Concave && !ef[e].iter().any(|u| is_open(u.0))).collect();
    let is_ring = |e: usize| {
        let ed = &g.edges[e];
        ed.v0 == ed.v1 && matches!(ed.curve, Some(Curve::Circle { .. }))
    };
    let (ring_edges, piped): (Vec<usize>, Vec<usize>) = concave.iter().partition(|&&e| is_ring(e));
    for &e in &ring_edges {
        let v = g.edges[e].v0;
        if vfaces[v].len() != 2 || vedges[v].iter().any(|&x| x != e && kinds[x] != Kind::Seam) {
            return Err("shell: a concave ring at a vertex with other edges".into());
        }
    }
    let cx = Ctx { g, ef: &ef, kinds: &kinds, surfs: &surfs, open, t, tol, scale };
    let mut joins = plan(&cx, &piped)?;
    if std::env::var_os("BZK_NO_SHELL_SPLIT").is_none() {
        crate::gshell_split::plan(&cx, &mut joins)?;
    }
    let mut endv = joins.endv.clone();
    let mut split: Vec<bool> = joins.pts[..g.verts.len()].iter().map(|p| p.is_some()).collect();
    for &e in &ring_edges {
        split[g.edges[e].v0] = true;
    }
    let added: Vec<P3> = joins.pts[g.verts.len()..].iter().map(|p| p.unwrap()).collect();
    let (ribbons, ribbon_verts, more) = crate::gshell_ribbon::plan(&cx, &tangent_open, g.verts.len() + added.len(), &mut endv)?;
    if ribbon_verts.iter().any(|x| split[x.0]) {
        return Err("shell: a pipe ends at a tangent edge of an opened face".into());
    }
    // Round free-form faces the smooth edges' faces part a little when moved (gshell_free.rs): at
    // these vertices the faces need to meet within this much only.
    let slack = |e: usize| g.edges[e].tol + 5e-5 * t + tol;
    // Smooth edges whose moved ones are no lines or circles are treated the same way.
    let odd = |e: usize| free_on && matches!(kinds[e], Kind::Tangent | Kind::Seam) && matches!(g.edges[e].curve, Some(Curve::Ellipse { .. } | Curve::Nurbs(_)));
    // So with splines of a sketch that go over into their neighbours up to rounding only.
    let parts = |e: usize, v: usize| {
        let (ed, fs) = (&g.edges[e], &ef[e]);
        free_on && kinds[e] == Kind::Tangent && ed.curve.is_some() && fs.iter().any(|x| matches!(g.faces[x.0].surf, Surface::Extrusion(..))) && {
            let [a, b] = [0, 1].map(|k| n_out(&g.faces[fs[k].0], g.verts[v].p, None));
            t * dist(a, b) > 0.1 * tol
        }
    };
    let mut loose: Vec<Option<f64>> = (0..g.verts.len()).map(|v| (vfaces[v].iter().any(|&f| free(&g.faces[f].surf)) || vedges[v].iter().any(|&e| odd(e) || parts(e, v))).then(|| vedges[v].iter().map(|&e| slack(e)).fold(0.0, f64::max))).collect();
    let smooth = |e: usize| matches!(kinds[e], Kind::Tangent | Kind::Seam) && g.edges[e].curve.is_some() && !tangent_open.contains(&e);
    // The moved vertex v where the faces there meet within `lim` only: across from the old one
    // where all is smooth, else where a moved smooth edge ends at another moved face. None where no
    // smooth edge ends there.
    let near_vertex = |v: usize, lim: f64| -> R<Option<P3>> {
        let p = g.verts[v].p;
        let ns: Vec<P3> = vfaces[v].iter().map(|&f| n_out(&g.faces[f], p, None)).collect();
        let d = d_of(vfaces[v][0]);
        let fits = |q: P3| vfaces[v].iter().all(|&f| sdist(&surfs[f], q).unwrap().abs() <= lim);
        if ns.iter().all(|n| dot(*n, ns[0]) > 1.0 - 1e-8) && vfaces[v].iter().all(|&f| d_of(f) == d) {
            let q = madd(p, unit(ns.iter().fold([0.0; 3], |a, n| add(a, *n))), d);
            if !fits(q) {
                return Err("shell: smooth faces part at a vertex".into());
            }
            return Ok(Some(q));
        }
        // Where a smooth edge ends at another face, its moved one ends at the moved face.
        let mut at = None;
        for &e in vedges[v].iter().filter(|&&e| smooth(e)) {
            let ed = &g.edges[e];
            let (fa, fb) = (ef[e][0].0, ef[e][1].0);
            let k = vfaces[v].iter().position(|&f| f == fa).unwrap();
            let across = |i: &usize| dot(ns[*i], ns[k]).abs();
            let Some(i) = (0..ns.len()).filter(|&i| vfaces[v][i] != fa && vfaces[v][i] != fb).min_by(|a, b| across(a).total_cmp(&across(b))) else { continue };
            let s = &surfs[vfaces[v][i]];
            let m = Moved::new(g, e, [fa, fb], d_of(fa))?;
            let q = m.meet(if ed.v0 == v { ed.t0 } else { ed.t1 }, ed.t1 - ed.t0, |q| sdist(s, q).unwrap(), 1e-11 * scale).map(|t| m.at(t));
            if let Some(q) = q.filter(|&q| fits(q) && dist(q, p) < 20.0 * t) {
                at = Some(q);
                break;
            }
        }
        if at.is_some() {
            return Ok(at);
        }
        if vedges[v].iter().any(|&e| smooth(e)) {
            if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                eprintln!("loose v{v}: within {lim:e}, edges {:?}", vedges[v].iter().map(|&e| (e, kinds[e])).collect::<Vec<_>>());
                for &e in vedges[v].iter().filter(|&&e| smooth(e)) {
                    let ed = &g.edges[e];
                    let m = Moved::new(g, e, [ef[e][0].0, ef[e][1].0], d_of(ef[e][0].0))?;
                    let (at, l) = if ed.v0 == v { (ed.t0, ed.t0 - ed.t1) } else { (ed.t1, ed.t1 - ed.t0) };
                    for x in [-0.1, -0.01, 0.0, 0.01, 0.1] {
                        eprintln!("  e{e} {x}: {:?}", vfaces[v].iter().map(|&f| (f, sdist(&surfs[f], m.at(at + x * l)).unwrap())).collect::<Vec<_>>());
                    }
                }
            }
            return Err("shell: a vertex of the offset does not solve".into());
        }
        Ok(None)
    };
    let mut nv: Vec<P3> = Vec::with_capacity(g.verts.len());
    for (v, gv) in g.verts.iter().enumerate() {
        let p = gv.p;
        if split[v] {
            nv.push(joins.pts[v].unwrap_or(p));
            continue;
        }
        if let Some(x) = ribbon_verts.iter().find(|x| x.0 == v) {
            nv.push(x.1);
            continue;
        }
        if let Some(q) = moved_apex(g, &vfaces[v], &vedges[v], &surfs, p, tol)? {
            nv.push(q);
            continue;
        }
        if let Some(lim) = loose[v] {
            if let Some(q) = near_vertex(v, lim)? {
                nv.push(q);
                continue;
            }
        }
        let mut cons: Vec<Con> = vfaces[v].iter().map(|&f| Con::Surf(&surfs[f])).collect();
        for &e in &vedges[v] {
            if kinds[e] != Kind::Tangent && kinds[e] != Kind::Seam {
                continue;
            }
            // The edge moves along the common normal; the vertex stays on the moved edge.
            let f = ef[e][0].0;
            let n = n_out(&g.faces[f], p, None);
            let q = madd(p, n, d_of(f));
            let ed = &g.edges[e];
            let Some(c) = ed.curve.as_ref() else { continue };
            let tv = if ed.v0 == v { ed.t0 } else { ed.t1 };
            let tan = unit(c.d1(tv).1);
            match c {
                Curve::Line { .. } => {
                    let a = unit(cross(tan, if tan[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }));
                    let b = cross(tan, a);
                    cons.push(Con::Plane(q, a));
                    cons.push(Con::Plane(q, b));
                }
                Curve::Circle { ax, .. } => {
                    // The moved circle: its plane and its distance from the axis.
                    cons.push(Con::Plane(q, ax.z));
                    let w = sub(q, ax.o);
                    cons.push(Con::Round(ax.o, ax.z, len(sub(w, mul(ax.z, dot(w, ax.z))))));
                }
                _ => return Err("shell: a tangent edge of this kind".into()),
            }
        }
        // A closed edge that is alone at its vertex: any point of the moved edge will do, the one
        // across from the old vertex is taken.
        if let &[e] = vedges[v].as_slice() {
            let ed = &g.edges[e];
            if ed.v0 == ed.v1 && ed.curve.is_some() && !matches!(kinds[e], Kind::Tangent | Kind::Seam) {
                cons.push(Con::Plane(p, unit(ed.curve.as_ref().unwrap().d1(ed.t0).1)));
            }
        }
        // So with a vertex that only divides an edge between two faces.
        if let (&[a, b], 2) = (vedges[v].as_slice(), vfaces[v].len()) {
            let tan = |e: usize| {
                let ed = &g.edges[e];
                ed.curve.as_ref().map(|c| unit(c.d1(if ed.v0 == v { ed.t0 } else { ed.t1 }).1))
            };
            if free_on && kinds[a] == kinds[b] && matches!(kinds[a], Kind::Convex | Kind::Concave) {
                if let Some(x) = tan(a).zip(tan(b)).filter(|x| dot(x.0, x.1).abs() > 1.0 - 1e-6) {
                    cons.push(Con::Plane(p, x.0));
                }
            }
        }
        // All faces with one normal here (tangent neighbours): the vertex moves along it.
        let n0 = n_out(&g.faces[vfaces[v][0]], p, None);
        let d0 = d_of(vfaces[v][0]);
        if vfaces[v].iter().all(|&f| dot(n_out(&g.faces[f], p, None), n0) > 1.0 - 1e-12 && d_of(f) == d0) {
            let q = madd(p, n0, d0);
            if vfaces[v].iter().all(|&f| sdist(&surfs[f], q).unwrap().abs() < 1e-9 * scale) {
                nv.push(q);
                continue;
            }
        }
        let guess = vfaces[v].iter().fold(p, |acc, &f| madd(acc, n_out(&g.faces[f], p, None), d_of(f) / vfaces[v].len() as f64));
        let solved = solve_point(&cons, guess, scale);
        if free_on && solved.is_none_or(|x| x.1 < 1e-10) && vedges[v].iter().any(|&e| smooth(e)) {
            // An imported seam or smooth edge may miss the faces' common point by a little.
            let lim = vedges[v].iter().map(|&e| slack(e)).fold(0.0, f64::max);
            if let Ok(Some(q)) = near_vertex(v, lim) {
                loose[v] = Some(lim);
                nv.push(q);
                continue;
            }
        }
        let (q, cond) = solved.ok_or_else(|| {
            if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                eprintln!("vertex v{v} {p:?} does not solve:");
                for &e in &vedges[v] {
                    eprintln!("  e{e} {:?} faces {:?}", kinds[e], ef[e].iter().map(|u| (u.0, n_out(&g.faces[u.0], p, None).map(|x| (x * 1e5).round() / 1e5), d_of(u.0), format!("{:?}", g.faces[u.0].surf).chars().take(5).collect::<String>())).collect::<Vec<_>>());
                }
            }
            "shell: a vertex of the offset does not solve"
        })?;
        if cond < 1e-10 {
            if std::env::var("BZK_DEBUG_SHELL").is_ok() {
                let ks: Vec<String> = vedges[v].iter().map(|&x| format!("{:?}/{}", kinds[x], match g.edges[x].curve { Some(Curve::Line{..}) => "L", Some(Curve::Circle{..}) => "C", Some(Curve::Ellipse{..}) => "E", _ => "O" })).collect();
                let fs: Vec<String> = vfaces[v].iter().map(|&f| format!("{:?}", std::mem::discriminant(&g.faces[f].surf))).collect();
                eprintln!("not isolated: cond {cond:e} edges {ks:?} faces {fs:?}");
                for c in &cons {
                    let mut near = None;
                    let x = c.f(q, &mut near);
                    eprintln!("  v{v} {p:?} -> {q:?}: off {x:e} normal {:?} at {near:?} of {:?}", c.g(q, 1e-7 * scale, near), if let Con::Surf(s) = c { crate::gshell::dom(s) } else { None });
                }
            }
            return Err("shell: a vertex of the offset is not isolated".into());
        }
        if dist(q, p) > 20.0 * t {
            return Err("shell: a vertex of the offset runs away".into());
        }
        nv.push(q);
    }

    let mut extra: Vec<P3> = added;
    extra.extend(more);
    // Rings: closed concave circles (a boss on a face) get a torus round them.
    struct Ring {
        e: usize,
        fa: usize,
        fb: usize,
        v: usize,
        b: usize,
        ta: Curve,
        tb: Curve,
        tor: Surface,
        va: f64,
        vb: f64,
        arc: Curve,
        arc_t1: f64,
    }
    let mut rings: Vec<Ring> = Vec::new();
    for &e in &ring_edges {
        let ed = &g.edges[e];
        let Some(Curve::Circle { ax: cax, r }) = &ed.curve else { continue };
        let v = ed.v0;
        let (fa, fb) = (ef[e][0].0, ef[e][1].0);
        // Offsets of the circle in each face: constant in the circle's (radial, axial) frame.
        let shift = |f: usize| -> R<(f64, f64)> {
            let mut first: Option<(f64, f64)> = None;
            for k in 0..4 {
                let tk = ed.t0 + (ed.t1 - ed.t0) * k as f64 / 4.0;
                let p = cax.o;
                let q = Curve::Circle { ax: *cax, r: *r }.at(tk);
                let rad = unit(sub(q, p));
                let dl = mul(n_out(&g.faces[f], q, None), d_of(f));
                let x = (dot(dl, rad), dot(dl, cax.z));
                match first {
                    None => first = Some(x),
                    Some(f0) => {
                        if (f0.0 - x.0).abs() > 1e-9 * scale || (f0.1 - x.1).abs() > 1e-9 * scale {
                            return Err("shell: a concave ring whose faces are not coaxial".into());
                        }
                    }
                }
            }
            Ok(first.unwrap())
        };
        let (sa, sb) = (shift(fa)?, shift(fb)?);
        let mk = |sh: (f64, f64)| -> R<Curve> {
            let rr = r + sh.0;
            if rr < 10.0 * tol {
                return Err("shell: a concave ring shrinks to nothing".into());
            }
            Ok(Curve::Circle { ax: Ax { o: madd(cax.o, cax.z, sh.1), ..*cax }, r: rr })
        };
        let (ta, tb) = (mk(sa)?, mk(sb)?);
        // Torus round the circle, minor radius t; tangent circles at tube angles va, vb.
        let tor = Surface::Torus(*cax, *r, t);
        let va = sa.1.atan2(sa.0);
        let mut vb = sb.1.atan2(sb.0);
        while vb - va > std::f64::consts::PI {
            vb -= std::f64::consts::TAU;
        }
        while va - vb > std::f64::consts::PI {
            vb += std::f64::consts::TAU;
        }
        // The torus's own seam arc in the meridian plane at the vertex, from ta to tb.
        let uv = ed.t0;
        let pa = ta.at(uv);
        let pb = tb.at(uv);
        let rad = unit(sub(Curve::Circle { ax: *cax, r: *r }.at(uv), cax.o));
        let cm = madd(cax.o, rad, *r);
        let x = unit(sub(pa, cm));
        let mut z = unit(cross(rad, cax.z));
        let mut y = cross(z, x);
        if dot(sub(pb, cm), y) < 0.0 {
            z = mul(z, -1.0);
            y = mul(y, -1.0);
        }
        let arc = Curve::Circle { ax: Ax { o: cm, z, x, y }, r: t };
        let arc_t1 = arc.project(pb, Some((vb - va).abs()));
        if !(arc_t1 > 1e-9) || (arc_t1 - (vb - va).abs()).abs() > 1e-6 {
            return Err("shell: a concave ring's seam arc is off".into());
        }
        if dist(arc.at(arc_t1), pb) > tol || dist(tor.at(uv, va), pa) > tol || dist(tor.at(uv, vb), pb) > tol {
            return Err("shell: a concave ring does not fit its torus".into());
        }
        nv[v] = pa;
        extra.push(pb);
        let b = g.verts.len() + extra.len() - 1;
        // Each seam there moves to the side its face is on.
        for &x in vedges[v].iter().filter(|&&x| x != e && ef[x][0].0 == fb) {
            if g.edges[x].v0 == v {
                endv[x][0] = b;
            } else {
                endv[x][1] = b;
            }
        }
        rings.push(Ring { e, fa, fb, v, b, ta, tb, tor, va, vb, arc, arc_t1 });
    }
    let vpos = |i: usize| if i < nv.len() { nv[i] } else { extra[i - nv.len()] };

    let general = std::env::var_os("BZK_NO_SHELL_SECTION").is_none();
    // New edges.
    let mut ig = g.clone();
    for (v, q) in nv.iter().enumerate() {
        ig.verts[v].p = *q;
    }
    for q in &extra {
        ig.verts.push(GVert { p: *q, tol });
    }
    for (fi, f) in ig.faces.iter_mut().enumerate() {
        f.surf = surfs[fi].clone();
    }
    // Parameter curves that came with a fitted edge.
    let mut fitted: Vec<Option<[PCurve; 2]>> = vec![None; g.edges.len()];
    for (e, ed) in g.edges.iter().enumerate() {
        if concave.contains(&e) {
            continue;
        }
        let Some(c) = ed.curve.as_ref() else {
            // A pole's parameters: the same angles, at the moved vertex.
            let f = ef[e][0].0;
            let ne = &mut ig.edges[e];
            (ne.v0, ne.v1) = (endv[e][0], endv[e][1]);
            if free(&surfs[f]) {
                // The same parameters; the moved surface must still come together there.
                let q = vpos(endv[e][0]);
                let pc = &ne.pcs.iter().find(|x| x.0 == f).ok_or("shell: a degenerate edge")?.1;
                let lim = loose[ed.v0].unwrap_or(tol);
                if (0..=8).any(|k| { let uv = pc.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0); !(dist(surfs[f].at(uv[0], uv[1]), q) <= lim) }) {
                    return Err("shell: a face's point opens up when moved".into());
                }
                continue;
            }
            let v1 = surfs[f].invert(vpos(endv[e][0]), None)[1];
            for (_, pc, _) in ne.pcs.iter_mut() {
                *pc = pc.shifted(0.0, v1 - pc.at(ed.t0)[1]);
            }
            continue;
        };
        if let Some(rb) = ribbons.iter().find(|r| r.e == e) {
            let (a, b) = (rb.moved.project(vpos(ed.v0), Some(ed.t0)), rb.moved.project(vpos(ed.v1), Some(ed.t1)));
            if !(dist(rb.moved.at(a), rb.moved.at(0.5 * (a + b))) > 5.0 * tol) || b <= a {
                return Err("shell: an edge of the offset turns".into());
            }
            let ne = &mut ig.edges[e];
            (ne.curve, ne.t0, ne.t1, ne.tol) = (Some(rb.moved.clone()), a, b, tol);
            ne.pcs.retain(|x| x.0 == rb.k);
            continue;
        }
        let (fa, fb) = (ef[e][0].0, ef[e][1].0);
        let apart = [ed.v0, ed.v1].map(|v| loose[v].is_some());
        if smooth(e) && (free(&g.faces[fa].surf) || free(&g.faces[fb].surf) || apart[0] || apart[1]) {
            let m = Moved::new(g, e, [fa, fb], d_of(fa))?;
            let l = ed.t1 - ed.t0;
            let (a, b) = if ed.v0 == ed.v1 { (ed.t0, ed.t1) } else { (m.nearest(ed.t0, l, vpos(endv[e][0])), m.nearest(ed.t1, l, vpos(endv[e][1]))) };
            if crate::budget::env_on!("BZK_DEBUG_SMOOTH") {
                eprintln!("smooth e{e} f{fa} f{fb}: {} {} -> {a} {b}, ends off {:e} {:e}, straight across {:e} {:e} tol {tol:e} {:?}", ed.t0, ed.t1, dist(m.at(a), vpos(endv[e][0])), dist(m.at(b), vpos(endv[e][1])), dist(m.at(ed.t0), vpos(endv[e][0])), dist(m.at(ed.t1), vpos(endv[e][1])), kinds[e]);
            }
            if !(b - a > 1e-3 * l) {
                return Err("shell: an edge of the offset turns".into());
            }
            let (c, t0, t1) = m.curve(a, b, tol)?;
            let ne = &mut ig.edges[e];
            (ne.curve, ne.t0, ne.t1, ne.tol) = (Some(c), t0, t1, tol);
            (ne.v0, ne.v1) = (endv[e][0], endv[e][1]);
            continue;
        }
        let ns = 6;
        let mut qs: Vec<P3> = Vec::new();
        for k in 0..=ns {
            let tk = ed.t0 + (ed.t1 - ed.t0) * k as f64 / ns as f64;
            let (p, tan) = c.d1(tk);
            let end = if k == 0 { Some(0) } else if k == ns { Some(1) } else { None };
            let q = if let Some(i) = end {
                let q = vpos(endv[e][i]);
                if apart[i] && [fa, fb].iter().any(|&f| sdist(&surfs[f], q).unwrap().abs() > 1e-10 * scale) {
                    // The vertex is only near these faces; the edge itself lies on them.
                    let near = solve_point(&[Con::Surf(&surfs[fa]), Con::Surf(&surfs[fb]), Con::Plane(q, unit(tan))], q, scale).ok_or("shell: an edge of the offset does not solve")?.0;
                    if dist(near, q) > 10.0 * loose[[ed.v0, ed.v1][i]].unwrap() {
                        return Err("shell: an edge of the offset does not solve".into());
                    }
                    near
                } else {
                    q
                }
            } else if matches!(kinds[e], Kind::Tangent | Kind::Seam) {
                madd(p, n_out(&g.faces[fa], p, None), d_of(fa))
            } else {
                let cons = [Con::Surf(&surfs[fa]), Con::Surf(&surfs[fb]), Con::Plane(p, unit(tan))];
                let guess = madd(madd(p, n_out(&g.faces[fa], p, None), 0.5 * d_of(fa)), n_out(&g.faces[fb], p, None), 0.5 * d_of(fb));
                let r = solve_point(&cons, guess, scale).or_else(|| solve_point(&cons, off_both(p, [n_out(&g.faces[fa], p, None), n_out(&g.faces[fb], p, None)], [d_of(fa), d_of(fb)]), scale));
                r.ok_or("shell: an edge of the offset does not solve")?.0
            };
            if sdist(&surfs[fa], q).unwrap().abs() > 1e-8 * scale || sdist(&surfs[fb], q).unwrap().abs() > 1e-8 * scale {
                return Err("shell: an edge of the offset leaves its faces".into());
            }
            qs.push(q);
        }
        // A line or a circle that stays one is written down; any other edge is the section of the
        // moved surfaces, fitted.
        let mut off = tol;
        let mut section = |fitted: &mut Vec<Option<[PCurve; 2]>>| -> R<(Curve, f64, f64)> {
            if matches!(kinds[e], Kind::Tangent | Kind::Seam) {
                return Err("shell: a tangent edge of this kind".into());
            }
            if let Some((cv, u0, u1, pcs)) = moved_profile(ed, [fa, fb], [&surfs[fa], &surfs[fb]], [qs[0], qs[ns]], [ed.v0, ed.v1].map(|v| loose[v].unwrap_or(tol))) {
                fitted[e] = Some(pcs);
                return Ok((cv, u0, u1));
            }
            let (cv, t1, pcs, dev) = moved_section(g, e, [fa, fb], [&surfs[fa], &surfs[fb]], [d_of(fa), d_of(fb)], [qs[0], qs[ns]], tol, scale)?;
            fitted[e] = Some(pcs);
            off = off.max(1.1 * dev);
            Ok((cv, 0.0, t1))
        };
        let straight = {
            let l = unit(sub(qs[ns], qs[0]));
            qs.iter().all(|q| len(cross(sub(*q, qs[0]), l)) <= tol)
        };
        let (curve, t0, t1) = match c {
            Curve::Line { .. } if general && !straight => section(&mut fitted)?,
            Curve::Line { d, .. } => {
                let dir = if ed.t1 >= ed.t0 { *d } else { mul(*d, -1.0) };
                let l = dist(qs[0], qs[ns]);
                if l < 10.0 * tol {
                    return Err("shell: an edge of the offset shrinks to nothing".into());
                }
                let nd = mul(sub(qs[ns], qs[0]), 1.0 / l);
                if dot(nd, unit(dir)) < 1.0 - 1e-9 {
                    if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                        eprintln!("edge e{e} {:?} f{fa} f{fb} v{} v{}: {:?} -> {:?} was {:?} -> {:?}", kinds[e], ed.v0, ed.v1, qs[0], qs[ns], g.verts[ed.v0].p, g.verts[ed.v1].p);
                    }
                    return Err("shell: an edge of the offset turns".into());
                }
                for q in &qs {
                    let w = sub(*q, qs[0]);
                    if len(sub(w, mul(nd, dot(w, nd)))) > tol {
                        return Err("shell: an offset edge is not straight".into());
                    }
                }
                (Curve::Line { p: qs[0], d: nd }, 0.0, l)
            }
            Curve::Circle { ax, .. } if general && {
                let o = madd(ax.o, ax.z, dot(sub(qs[ns / 2], ax.o), ax.z));
                let r = dist(qs[ns / 2], o);
                qs.iter().any(|q| dot(sub(*q, o), ax.z).abs() > tol || (dist(*q, o) - r).abs() > tol)
            } => section(&mut fitted)?,
            Curve::Circle { ax, r: _ } => {
                // Coaxial: centre on the old axis, same plane normal; radius from the samples.
                let z = ax.z;
                let h0 = dot(sub(qs[ns / 2], ax.o), z);
                let o = madd(ax.o, z, h0);
                let rad = dist(qs[ns / 2], o);
                if rad < 10.0 * tol {
                    return Err("shell: a circle of the offset shrinks to nothing".into());
                }
                for q in &qs {
                    if dot(sub(*q, o), z).abs() > tol || (dist(*q, o) - rad).abs() > tol {
                        return Err("shell: an offset edge is not a coaxial circle".into());
                    }
                }
                let nc = Curve::Circle { ax: Ax { o, ..*ax }, r: rad };
                let a0 = nc.project(qs[0], Some(ed.t0));
                let (a0, a1) = if ed.v0 == ed.v1 {
                    (a0, a0 + (ed.t1 - ed.t0))
                } else {
                    let a1 = nc.project(qs[ns], Some(a0 + (ed.t1 - ed.t0)));
                    (a0, a1)
                };
                if (a1 - a0) * (ed.t1 - ed.t0) <= 0.0 || (a1 - a0).abs() < 1e-9 {
                    if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                        eprintln!("arc e{e} {:?} f{fa} f{fb} v{} v{}: {:?} -> {:?} was {:?} -> {:?}", kinds[e], ed.v0, ed.v1, qs[0], qs[ns], g.verts[ed.v0].p, g.verts[ed.v1].p);
                    }
                    return Err("shell: an arc of the offset turns".into());
                }
                // Mid sample must sit on the arc between the ends.
                let am = nc.project(qs[ns / 2], Some(0.5 * (a0 + a1)));
                if (am - a0) * (a1 - am) <= 0.0 {
                    if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                        eprintln!("arc e{e} {:?} f{fa} f{fb} v{} v{}: {a0} {am} {a1}, points {qs:?} was {:?} -> {:?}", kinds[e], ed.v0, ed.v1, g.verts[ed.v0].p, g.verts[ed.v1].p);
                    }
                    return Err("shell: an arc of the offset turns".into());
                }
                (nc, a0, a1)
            }
            _ if general => section(&mut fitted)?,
            _ => return Err("shell: an edge of this kind cannot be offset yet".into()),
        };
        let ne = &mut ig.edges[e];
        ne.curve = Some(curve);
        ne.t0 = t0;
        ne.t1 = t1;
        ne.tol = off;
        ne.v0 = endv[e][0];
        ne.v1 = endv[e][1];
    }
    // Parameter curves on the moved surfaces.
    for e in 0..g.edges.len() {
        if concave.contains(&e) {
            continue;
        }
        let old = g.edges[e].clone();
        if old.curve.is_none() {
            continue;
        }
        let c = ig.edges[e].curve.clone().unwrap();
        let (t0, t1) = (ig.edges[e].t0, ig.edges[e].t1);
        let mut pcs = Vec::new();
        if let Some(new) = &fitted[e] {
            for (k, pc) in new.iter().enumerate() {
                let f = ef[e][k].0;
                if old.pcs.iter().any(|x| x.0 == f) {
                    pcs.push((f, pc.clone(), None));
                }
            }
            ig.edges[e].pcs = pcs.into();
            continue;
        }
        for (fi, pc, pc2) in old.pcs.iter().filter(|x| !ribbons.iter().any(|r| r.e == e && r.o == x.0)) {
            let start = pc.at(old.t0);
            if let (Surface::Extrusion(_, dir), Curve::Line { d, .. }) = (&surfs[*fi], &c) {
                if len(cross(*d, *dir)) < 1e-12 {
                    let uv = surfs[*fi].invert(c.at(t0), Some(start));
                    let k = dot(*d, *dir) / dot(*dir, *dir);
                    let np = PCurve::Line { o: [uv[0], uv[1] - k * t0], d: [0.0, k] };
                    // Along a seam the other side is as far away as before.
                    let np2 = pc2.as_ref().map(|p2| {
                        let a = p2.at(old.t0);
                        np.shifted(a[0] - start[0], a[1] - start[1])
                    });
                    pcs.push((*fi, np, np2));
                    continue;
                }
            }
            let (np, _) = pcurve(&c, t0, t1, &surfs[*fi], 1e-9 * scale, Some(start));
            let np2 = pc2.as_ref().map(|p2| {
                let a = p2.at(old.t0);
                np.shifted(a[0] - start[0], a[1] - start[1])
            });
            pcs.push((*fi, np, np2));
        }
        ig.edges[e].pcs = pcs.into();
    }
    crate::gshell_free::pin_poles(&mut ig);
    // Edges end at their vertices within the vertices' tolerance.
    for e in ig.edges.iter().take(g.edges.len()) {
        let Some(c) = &e.curve else { continue };
        for (v, t) in [(e.v0, e.t0), (e.v1, e.t1)] {
            if loose.get(v).is_some_and(|l| l.is_some()) {
                let w = &mut ig.verts[v];
                w.tol = w.tol.max(tol).max(e.tol).max(1.1 * dist(w.p, c.at(t)));
            }
        }
    }
    // The pipes' edges and faces.
    let mut new_edges: Vec<usize> = Vec::new();
    let mut ring_src: Vec<(usize, usize)> = Vec::new();
    let mut cut_edges: Vec<usize> = Vec::new();
    for c in &joins.cuts {
        ig.edges.push(GEdge { curve: Some(c.curve.clone()), t0: c.t0, t1: c.t1, v0: c.v0, v1: c.v1, tol, pcs: Vec::new().into() });
        let ce = ig.edges.len() - 1;
        cut_edges.push(ce);
        new_edges.push(ce);
        // A cut goes into the face that makes it, between the two edges it now joins.
        let Some((f, xa, xb, v)) = c.insert else { continue };
        let mut done = false;
        for w in ig.faces[f].wires.iter_mut() {
            let n = w.len();
            if let (Some(pa), Some(pb)) = (w.iter().position(|u| u.0 == xa), w.iter().position(|u| u.0 == xb)) {
                // The edge that ran to the old vertex comes first.
                let to_v = |u: (usize, bool)| if u.1 { g.edges[u.0].v1 == v } else { g.edges[u.0].v0 == v };
                if to_v(w[pa]) && (pa + 1) % n == pb {
                    w.insert(pa + 1, (ce, true));
                } else if to_v(w[pb]) && (pb + 1) % n == pa {
                    w.insert(pb + 1, (ce, false));
                } else {
                    return Err("shell: side edges of a join are not neighbours".into());
                }
                done = true;
                break;
            }
        }
        if !done {
            return Err("shell: side edges of a join are not in one wire".into());
        }
    }
    for p in &joins.paths {
        let mut done = false;
        for w in ig.faces[p.f].wires.iter_mut() {
            let n = w.len();
            // The wire of a reversed face runs the other way round.
            let at = (0..n).find_map(|k| {
                let ((a, af), (b, bf)) = (w[k], w[(k + 1) % n]);
                let (x, y) = ((a, af as usize), (b, !bf as usize));
                if (x, y) == (p.i, p.o) { Some((k, true)) } else if (y, x) == (p.i, p.o) { Some((k, false)) } else { None }
            });
            let Some((k, fw)) = at else { continue };
            let mut run: Vec<(usize, bool)> = p.cuts.iter().map(|&(c, f)| (cut_edges[c], f)).collect();
            if !fw {
                run.reverse();
                run.iter_mut().for_each(|u| u.1 = !u.1);
            }
            w.splice(k + 1..k + 1, run);
            done = true;
            break;
        }
        if !done {
            return Err("shell: side edges of a join are not in one wire".into());
        }
    }
    let mut cut_uses: Vec<Vec<bool>> = vec![Vec::new(); joins.cuts.len()];
    for j in &joins.pipes {
        let ed = &g.edges[j.e];
        let mut touch = [0usize; 2];
        for (k, (c, f)) in [(&j.ta, j.fa), (&j.tb, j.fb)].into_iter().enumerate() {
            let vs = [0, 1].map(|i| if k == 0 { j.ends[i].a } else { j.ends[i].b });
            let s0 = c.project(vpos(vs[0]), Some(ed.t0));
            let s1 = c.project(vpos(vs[1]), Some(ed.t1));
            if !(dist(c.at(s0), c.at(0.5 * (s0 + s1))) > 5.0 * tol) || !(s1 > s0) {
                return Err("shell: a join's tangent line turns".into());
            }
            ig.edges.push(GEdge { curve: Some(c.clone()), t0: s0, t1: s1, v0: vs[0], v1: vs[1], tol, pcs: Vec::new().into() });
            let ne = ig.edges.len() - 1;
            touch[k] = ne;
            new_edges.push(ne);
            ring_src.push((ne, j.e));
            // The touching line replaces the edge in the moved face.
            let u = ig.faces[f].wires.iter_mut().flatten().find(|u| u.0 == j.e).ok_or("shell: join edge lost")?;
            u.0 = ne;
        }
        // The pipe's face is bounded by one loop: along fa, across the end, back along fb, across.
        let rev_b = true;
        let of_a = ig.faces[j.fa].wires.iter().flatten().find(|u| u.0 == touch[0]).unwrap().1;
        let fw = !(of_a ^ ig.faces[j.fa].rev) ^ rev_b;
        let mut lp: Vec<(usize, bool)> = vec![(touch[0], true)];
        lp.extend(j.ends[1].chain.iter().map(|&(c, f)| (cut_edges[c], f)));
        lp.push((touch[1], false));
        lp.extend(j.ends[0].chain.iter().rev().map(|&(c, f)| (cut_edges[c], !f)));
        if !fw {
            lp.reverse();
            lp.iter_mut().for_each(|u| u.1 = !u.1);
        }
        for &(e, f) in &lp {
            if let Some(c) = cut_edges.iter().position(|&x| x == e) {
                cut_uses[c].push(f);
            }
        }
        let mut uses: Vec<crate::gbool::Use> = Vec::new();
        for (e, fw) in lp {
            let re = &ig.edges[e];
            let c = re.curve.as_ref().unwrap();
            let pc = match &j.surf {
                Surface::Torus(tax, rr, _) => {
                    // Straight in the torus's parameters: along the ring or round the tube, each
                    // near the middle of the patch.
                    let near = |x: f64, h: f64| x + std::f64::consts::TAU * ((h - x) / std::f64::consts::TAU).round();
                    let uv = |q: P3, h: P2| -> P2 {
                        let q = tax.local(q);
                        [near(q[1].atan2(q[0]), h[0]), near(q[2].atan2(q[0].hypot(q[1]) - rr), h[1])]
                    };
                    let across = &joins.cuts[j.ends[0].chain[0].0];
                    let vh = uv(across.curve.at(0.5 * (across.t0 + across.t1)), [0.0, 0.0])[1];
                    let m = uv(c.at(0.5 * (re.t0 + re.t1)), [0.5 * (ed.t0 + ed.t1), vh]);
                    if let Curve::Nurbs(_) = c {
                        let start = uv(c.at(re.t0), [m[0], vh]);
                        let pc = pcurve(c, re.t0, re.t1, &j.surf, 1e-9 * scale, Some(start)).0;
                        let (a0, a1) = (pc.at(re.t0), pc.at(re.t1));
                        let (uv0, uv1, w0, w1) = if fw { (a0, a1, re.v0, re.v1) } else { (a1, a0, re.v1, re.v0) };
                        uses.push(crate::gbool::Use { e, fw, pc, pc2: None, v0: w0, v1: w1, uv0, uv1 });
                        continue;
                    }
                    let (a, b) = (uv(c.at(re.t0), [m[0], vh]), uv(c.at(re.t1), [m[0], vh]));
                    let dt = re.t1 - re.t0;
                    let d = [(b[0] - a[0]) / dt, (b[1] - a[1]) / dt];
                    PCurve::Line { o: [a[0] - d[0] * re.t0, a[1] - d[1] * re.t0], d }
                }
                _ => {
                    let pc = pcurve(c, re.t0, re.t1, &j.surf, 1e-9 * scale, None).0;
                    if pc.at(0.5 * (re.t0 + re.t1))[0] > 1.5 * std::f64::consts::PI {
                        pc.shifted(-std::f64::consts::TAU, 0.0)
                    } else {
                        pc
                    }
                }
            };
            let (a0, a1) = (pc.at(re.t0), pc.at(re.t1));
            let (uv0, uv1, w0, w1) = if fw { (a0, a1, re.v0, re.v1) } else { (a1, a0, re.v1, re.v0) };
            uses.push(crate::gbool::Use { e, fw, pc, pc2: None, v0: w0, v1: w1, uv0, uv1 });
        }
        let nf = crate::gbool::faces_from_uses(&mut ig, &j.surf, rev_b, tol, &uses, scale)?;
        if nf.len() != 1 {
            return Err("shell: a join face did not close".into());
        }
    }
    for rg in &rings {
        let ed = &g.edges[rg.e];
        ig.edges.push(GEdge { curve: Some(rg.ta.clone()), t0: ed.t0, t1: ed.t1, v0: rg.v, v1: rg.v, tol, pcs: Vec::new().into() });
        let ia = ig.edges.len() - 1;
        ig.edges.push(GEdge { curve: Some(rg.tb.clone()), t0: ed.t0, t1: ed.t1, v0: rg.b, v1: rg.b, tol, pcs: Vec::new().into() });
        let ib = ig.edges.len() - 1;
        ig.edges.push(GEdge { curve: Some(rg.arc.clone()), t0: 0.0, t1: rg.arc_t1, v0: rg.v, v1: rg.b, tol, pcs: Vec::new().into() });
        let ic = ig.edges.len() - 1;
        new_edges.extend([ia, ib]);
        ring_src.push((ia, rg.e));
        ring_src.push((ib, rg.e));
        for (f, ne) in [(rg.fa, ia), (rg.fb, ib)] {
            let u = ig.faces[f].wires.iter_mut().flatten().find(|u| u.0 == rg.e).ok_or("shell: ring edge lost")?;
            u.0 = ne;
        }
        let rev_b = true;
        let fw_of = |e: usize, f: usize, ig: &GBrep| -> bool {
            let u = ig.faces[f].wires.iter().flatten().find(|u| u.0 == e).unwrap();
            !(u.1 ^ ig.faces[f].rev) ^ rev_b
        };
        let sv = (rg.vb - rg.va).signum();
        let pla = PCurve::Line { o: [0.0, rg.va], d: [1.0, 0.0] };
        let plb = PCurve::Line { o: [0.0, rg.vb], d: [1.0, 0.0] };
        let mut made = false;
        for swap in [false, true] {
            let (u_f, u_r) = if swap { (ed.t0, ed.t1) } else { (ed.t1, ed.t0) };
            let pcf = PCurve::Line { o: [u_f, rg.va], d: [0.0, sv] };
            let pcr = PCurve::Line { o: [u_r, rg.va], d: [0.0, sv] };
            let mut uses: Vec<crate::gbool::Use> = Vec::new();
            for (e, pc, f) in [(ia, pla.clone(), rg.fa), (ib, plb.clone(), rg.fb)] {
                let fw = fw_of(e, f, &ig);
                let re = &ig.edges[e];
                let (a0, a1) = (pc.at(re.t0), pc.at(re.t1));
                let (uv0, uv1) = if fw { (a0, a1) } else { (a1, a0) };
                uses.push(crate::gbool::Use { e, fw, pc, pc2: None, v0: re.v0, v1: re.v1, uv0, uv1 });
            }
            let t1 = rg.arc_t1;
            uses.push(crate::gbool::Use { e: ic, fw: true, pc: pcf.clone(), pc2: Some(pcr.clone()), v0: rg.v, v1: rg.b, uv0: pcf.at(0.0), uv1: pcf.at(t1) });
            uses.push(crate::gbool::Use { e: ic, fw: false, pc: pcf.clone(), pc2: Some(pcr.clone()), v0: rg.b, v1: rg.v, uv0: pcr.at(t1), uv1: pcr.at(0.0) });
            let mut trial = ig.clone();
            if let Ok(nf) = crate::gbool::faces_from_uses(&mut trial, &rg.tor, rev_b, tol, &uses, scale) {
                if nf.len() == 1 {
                    ig = trial;
                    made = true;
                    break;
                }
            }
        }
        if !made {
            return Err("shell: a concave ring's torus face did not close".into());
        }
    }
    for b in &joins.balls {
        let x = b.m;
        let zz = unit(cross(x, if x[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }));
        let surf = Surface::Sphere(Ax { o: b.c, z: zz, x, y: cross(zz, x) }, t);
        let mut uses: Vec<crate::gbool::Use> = Vec::new();
        for &c in &b.cuts {
            let &[ofw] = cut_uses[c].as_slice() else { return Err("shell: corner arc unused".into()) };
            let (e, fw) = (cut_edges[c], !ofw);
            let re = &ig.edges[e];
            let pc = pcurve(re.curve.as_ref().unwrap(), re.t0, re.t1, &surf, 1e-9 * scale, Some([0.0, 0.0])).0;
            let (q0, q1) = (pc.at(re.t0), pc.at(re.t1));
            let (uv0, uv1, w0, w1) = if fw { (q0, q1, re.v0, re.v1) } else { (q1, q0, re.v1, re.v0) };
            uses.push(crate::gbool::Use { e, fw, pc, pc2: None, v0: w0, v1: w1, uv0, uv1 });
        }
        let nf = crate::gbool::faces_from_uses(&mut ig, &surf, true, tol, &uses, scale)?;
        if nf.len() != 1 {
            return Err("shell: a corner ball did not close".into());
        }
    }
    // Parameter curves of the joins' edges on curved moved faces.
    for &e in &new_edges {
        let fs: Vec<usize> = (0..g.faces.len()).filter(|&fi| ig.faces[fi].wires.iter().flatten().any(|u| u.0 == e)).collect();
        for fi in fs {
            if matches!(ig.faces[fi].surf, Surface::Plane(_)) {
                continue;
            }
            let re = &ig.edges[e];
            let hint = ring_src.iter().find(|x| x.0 == e).and_then(|&(_, src)| g.edges[src].pcs.iter().find(|x| x.0 == fi).map(|x| x.1.at(g.edges[src].t0)));
            // A cut across a pipe lies next to the edge that ended at its corner.
            let hint = hint.or_else(|| {
                let c = cut_edges.iter().position(|&x| x == e)?;
                let p = joins.paths.iter().find(|p| p.f == fi && p.cuts.iter().any(|x| x.0 == c))?;
                [p.i, p.o].into_iter().find_map(|(x, k)| {
                    let ed = &g.edges[x];
                    ed.pcs.iter().find(|y| y.0 == fi && y.2.is_none()).map(|y| y.1.at(if k == 0 { ed.t0 } else { ed.t1 }))
                })
            });
            let (np, _) = pcurve(re.curve.as_ref().unwrap(), re.t0, re.t1, &ig.faces[fi].surf, 1e-9 * scale, hint);
            ig.edges[e].pcs.push((fi, np, None));
        }
    }
    let nr = ig.faces.len();
    let tops = crate::gshell_ribbon::build(&cx, &mut ig, &ribbons)?;
    crate::gshell_free::measure(&mut ig, 0, |e| if e < g.edges.len() && smooth(e) {
        slack(e)
    } else if e < g.edges.len() && ef[e].iter().any(|u| free(&g.faces[u.0].surf)) {
        1.1 * (10.0 * tol + g.edges[e].tol)
    } else {
        10.0 * tol
    })?;
    // Faces of the offset keep their wires: no wires may meet, orientation as before.
    // Walls close together, or a rim, must not seem to meet for the chords of their edges.
    let dev = t / 20.0;
    let gp: Vec<Vec<Vec<P2>>> = g.faces.iter().map(|f| aligned(&f.surf, wire_polys(g, f, dev))).collect();
    let ip: Vec<Vec<Vec<P2>>> = ig.faces.iter().map(|f| aligned(&f.surf, wire_polys(&ig, f, dev))).collect();
    for (fi, after) in ip.iter().enumerate() {
        if !wires_clear(after) || !circles_clear(&ig, &ig.faces[fi], after, tol) {
            if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                let ends = |g: &GBrep| g.faces[fi].wires.iter().map(|w| w.iter().map(|&(e, _)| { let e = &g.edges[e]; [g.verts[e.v0].p, g.verts[e.v1].p].map(|p| p.map(|x| (x * 1e4).round() / 1e4)) }).collect::<Vec<_>>()).collect::<Vec<_>>();
                let kind = |s: &Surface| format!("{s:?}").chars().take(60).collect::<String>();
                eprintln!("wires meet f{fi} {} edges {:?}", kind(&ig.faces[fi].surf), ig.faces[fi].wires);
                if fi < g.faces.len() {
                    eprintln!("  before {:?}", ends(g));
                }
                eprintln!("  after {:?}", ends(&ig));
            }
            return Err("shell: wires of an offset face meet".into());
        }
        let Some(before) = gp.get(fi) else { continue };
        for (a, b) in before.iter().zip(after) {
            if area(a).signum() != area(b).signum() || area(b).abs() < 1e-12 * scale * scale {
                return Err("shell: an offset face turns".into());
            }
        }
    }
    // Every edge of the offset lies between two faces that use it in opposite directions.
    let mut dirs = vec![(0, 0); ig.edges.len()];
    for f in &ig.faces {
        for &(e, fw) in f.wires.iter().flatten().filter(|u| ig.edges[u.0].curve.is_some()) {
            if fw ^ f.rev {
                dirs[e].0 += 1;
            } else {
                dirs[e].1 += 1;
            }
        }
    }
    if dirs.iter().any(|&d| d != (1, 1) && d != (0, 0)) {
        return Err("shell: faces of the offset do not fit together".into());
    }
    // Along a ribbon the inner side comes up to the outer one.
    let meet: Vec<P3> = ribbons.iter().flat_map(|r| r.ends.iter().map(|s| ig.verts[s.w].p)).collect();
    let margin = g.edges.iter().map(|e| e.tol).fold(1e-6 * scale, f64::max).max(1e-4 * t).min(0.1 * t);
    if std::env::var_os("BZK_NO_SHELL_CLEAR").is_none() && !crate::gshell_clear::keeps_distance(g, &gp, &ig, &ip, open, 0, t, margin, dev, &crate::gshell_clear::Meet { faces: nr..ig.faces.len(), at: &meet }) {
        return Err("shell: the offset comes too near to another wall".into());
    }

    // Assemble: kept faces of g, kept faces of the offset turned inside out, rims.
    let nvg = g.verts.len();
    let neg = g.edges.len();
    let mut out = GBrep { verts: g.verts.clone(), edges: g.edges.clone(), faces: Vec::new(), shells: Vec::new(), solids: Vec::new() };
    out.verts.extend(ig.verts.iter().cloned());
    for e in &ig.edges {
        let mut e = e.clone();
        e.v0 += nvg;
        e.v1 += nvg;
        out.edges.push(e);
    }
    // Face index maps: (old face of g) -> new index, same for the offset; open faces map per wire.
    let mut gmap = vec![usize::MAX; g.faces.len()];
    let mut imap = vec![usize::MAX; ig.faces.len()];
    for (fi, f) in g.faces.iter().enumerate() {
        if !is_open(fi) {
            gmap[fi] = out.faces.len();
            out.faces.push(f.clone());
        }
    }
    for (fi, f) in ig.faces.iter().enumerate() {
        if !is_open(fi) {
            imap[fi] = out.faces.len();
            let mut nf = f.clone();
            nf.rev = !nf.rev;
            nf.tag = 0;
            for w in nf.wires.iter_mut() {
                for u in w.iter_mut() {
                    u.0 += neg;
                }
            }
            out.faces.push(nf);
        }
    }
    // An edge with a ribbon is cut where the ribbon ends: the parts beside it belong to the rim.
    // (The ribbon's own edge there is the middle part.)
    let mut parts: Vec<[Option<usize>; 2]> = Vec::new();
    for (rb, &top) in ribbons.iter().zip(&tops) {
        let ed = &g.edges[rb.e];
        let ends = [(ed.v0, ed.t0), (ed.v1, ed.t1)];
        let mut part = [None; 2];
        for i in 0..2 {
            let s = &rb.ends[i];
            if s.wall.is_some() {
                let (a, b) = ((ends[i].0, ends[i].1), (s.w + nvg, s.t));
                let ((v0, t0), (v1, t1)) = if i == 0 { (a, b) } else { (b, a) };
                out.edges.push(GEdge { v0, v1, t0, t1, pcs: Vec::new().into(), ..ed.clone() });
                part[i] = Some(out.edges.len() - 1);
            } else {
                // Its end is the solid's own vertex.
                for e in out.edges.iter_mut() {
                    for v in [&mut e.v0, &mut e.v1] {
                        if *v == s.w + nvg {
                            *v = ends[i].0;
                        }
                    }
                }
            }
        }
        for w in out.faces[gmap[rb.k]].wires.iter_mut() {
            if let Some(at) = w.iter().position(|u| u.0 == rb.e) {
                let fw = w[at].1;
                let mut run: Vec<(usize, bool)> = [part[0], Some(top + neg), part[1]].into_iter().flatten().map(|e| (e, fw)).collect();
                if !fw {
                    run.reverse();
                }
                w.splice(at..=at, run);
            }
        }
        parts.push(part);
    }
    // Between two opened faces the hollow comes out over their common edge: of it only the parts
    // beside the hollow are left, and neither rim goes on along the middle.
    let mut between: Vec<usize> = Vec::new();
    for (e, ed) in g.edges.iter().enumerate() {
        if ef[e].len() != 2 || ef[e][0].0 == ef[e][1].0 || !ef[e].iter().all(|u| is_open(u.0)) || std::env::var_os("BZK_NO_SHELL_MOUTH").is_some() {
            continue;
        }
        let c = ed.curve.as_ref().unwrap();
        let ie = &ig.edges[e];
        let ends = [(ed.v0, ed.t0, ie.v0), (ed.v1, ed.t1, ie.v1)];
        let mut part = [None; 2];
        let mut at = [0.0; 2];
        for i in 0..2 {
            let (v, t, w) = ends[i];
            let p = ig.verts[w].p;
            let near = margin.max(g.verts[v].tol);
            at[i] = if dist(p, g.verts[v].p) <= near { t } else { c.project(p, Some(t)) };
            if dist(c.at(at[i]), p) > 100.0 * tol + ed.tol {
                return Err("shell: the opening leaves the edge between two opened faces".into());
            }
            if at[i] == t {
                for e in out.edges.iter_mut() {
                    for x in [&mut e.v0, &mut e.v1] {
                        if *x == w + nvg {
                            *x = v;
                        }
                    }
                }
                continue;
            }
            let (v0, v1, t0, t1) = if i == 0 { (v, w + nvg, t, at[0]) } else { (w + nvg, v, at[1], t) };
            if t1 <= t0 {
                return Err("shell: the opening goes past the edge between two opened faces".into());
            }
            out.edges.push(GEdge { v0, v1, t0, t1, pcs: Vec::new().into(), ..ed.clone() });
            part[i] = Some(out.edges.len() - 1);
        }
        if at[1] <= at[0] {
            return Err("shell: nothing is open between two opened faces".into());
        }
        between.push(e);
        parts.push(part);
    }
    // Rims: the opened face of g with the offset's outer wire as a hole, and per hole of the
    // opened face a ring between the offset's hole (outer) and the face's own hole.
    // (edge, face of g or offset) -> rim face, for the parameter curves.
    let mut rim_of: Vec<(usize, usize)> = Vec::new();
    // Rim faces in several parts, with their opened face.
    let mut rim_on: Vec<(usize, usize)> = Vec::new();
    for &fo in open {
        let f = &g.faces[fo];
        let fi = &ig.faces[fo];
        if f.wires.len() != fi.wires.len() {
            return Err("shell: an opened face changed".into());
        }
        let rev_wire = |w: &Vec<(usize, bool)>| -> Vec<(usize, bool)> { w.iter().rev().map(|&(e, fw)| (e + neg, !fw)).collect() };
        // The outer wire: counter-clockwise in parameter space (not always stored first).
        let ribbon_at = |e: usize| ribbons.iter().position(|r| r.e == e && r.o == fo).or_else(|| Some(ribbons.len() + between.iter().position(|&x| x == e)?));
        let whole = |k: usize| !f.wires[k].iter().any(|u| ribbon_at(u.0).is_some());
        // A wire with ribbons leaves a rim along each run of the edges between them.
        for k in (0..f.wires.len()).filter(|&k| !whole(k)) {
            let (w, iw) = (&f.wires[k], &fi.wires[k]);
            let n = w.len();
            for a in 0..n {
                let (Some(ra), None) = (ribbon_at(w[a].0), ribbon_at(w[(a + 1) % n].0)) else { continue };
                let m = (2..=n).find(|&m| ribbon_at(w[(a + m) % n].0).is_some()).ok_or("shell: an opened face changed")?;
                let b = (a + m) % n;
                let rb = ribbon_at(w[b].0).unwrap();
                // The end of the first ribbon's edge, the run, the start of the next one's.
                let (Some(pa), Some(pb)) = (parts[ra][w[a].1 as usize], parts[rb][!w[b].1 as usize]) else {
                    return Err("shell: a rim without a wall at its end".into());
                };
                let mut lp = vec![(pa, w[a].1)];
                lp.extend((1..m).map(|j| w[(a + j) % n]));
                lp.push((pb, w[b].1));
                for j in (1..m).rev() {
                    let (e, fw) = iw[(a + j) % n];
                    lp.push((e + neg, !fw));
                }
                let rim = GFace { surf: f.surf.clone(), rev: f.rev, wires: vec![lp].into(), tol: f.tol, tag: f.tag };
                let mut polys_of = out.clone();
                for &(e, src) in [(pa, w[a].0), (pb, w[b].0)].iter() {
                    polys_of.edges[e].pcs = g.edges[src].pcs.clone();
                }
                let pr = wire_polys(&polys_of, &rim, dev);
                if !wires_clear(&pr) || !(area(&pr[0]) > 0.0) {
                    return Err("shell: the rim between two ribbons folds".into());
                }
                let ri = out.faces.len();
                for &(e, _) in &rim.wires[0] {
                    rim_of.push((e, ri));
                }
                rim_on.push((ri, fo));
                out.faces.push(rim);
            }
        }
        let fpolys = wire_polys(g, f, dev);
        let outs: Vec<usize> = (0..fpolys.len()).filter(|&k| area(&fpolys[k]) > 0.0).collect();
        if outs.len() != 1 {
            return Err("shell: an opened face without a single outer wire".into());
        }
        let ko = outs[0];
        // A wall that goes all the way round (a bore, say): its boundary runs along its seam from one end to
        // the other, and a band of its own is left at each end.
        let round = {
            let w = &f.wires[ko];
            let twice = |e: usize| w.iter().filter(|u| u.0 == e).count() == 2;
            let pair = (0..w.len()).filter(|&k| twice(w[k].0)).count() == 2;
            let same = fi.wires[ko].len() == w.len() && w.iter().zip(&fi.wires[ko]).all(|(a, b)| a == b);
            w.len() == 4 && pair && same && twice(w[0].0) == twice(w[2].0) && twice(w[0].0) != twice(w[1].0) && !crate::budget::env_on!("BZK_NO_SHELL_BANDS")
        };
        if whole(ko) && round {
            let w = &f.wires[ko];
            let first = if w[0].0 == w[2].0 { 1 } else { 0 };
            let seam = &g.edges[w[1 - first].0];
            let sc = seam.curve.as_ref().ok_or("shell: a seam without a curve")?;
            let mut stops = Vec::new();
            for k in [first, first + 2] {
                let ((e, fw), (_, along)) = (w[k], w[(k + 1) % 4]);
                let (v, vi) = (g.edges[e].v0, ig.edges[e].v0);
                if g.edges[e].v1 != v || ig.edges[e].v1 != vi {
                    return Err("shell: the end of an opened round wall is not closed".into());
                }
                let t = if along { seam.t0 } else { seam.t1 };
                let ti = sc.project(ig.verts[vi].p, Some(t));
                if dist(sc.at(ti), ig.verts[vi].p) > 100.0 * tol + seam.tol {
                    return Err("shell: the opening leaves the seam of a round wall".into());
                }
                if (ti > t) != along || ti == t {
                    return Err("shell: the rim of an opened face is not a ring".into());
                }
                stops.push(if along { (t, ti) } else { (ti, t) });
                let (v0, v1, t0, t1) = if along { (v, vi + nvg, t, ti) } else { (vi + nvg, v, ti, t) };
                out.edges.push(GEdge { v0, v1, t0, t1, ..seam.clone() });
                let s = out.edges.len() - 1;
                let ri = out.faces.len();
                rim_of.extend([(e, ri), (e + neg, ri), (s, ri)]);
                out.faces.push(GFace { surf: f.surf.clone(), rev: f.rev, wires: vec![vec![(e, fw), (s, along), (e + neg, !fw), (s, !along)]].into(), tol: f.tol, tag: f.tag });
            }
            stops.sort_by(|a, b| a.0.total_cmp(&b.0));
            if stops[0].1 >= stops[1].0 {
                return Err("shell: nothing is open in a round wall".into());
            }
        } else if whole(ko) {
        let main = GFace { surf: f.surf.clone(), rev: f.rev, wires: vec![f.wires[ko].clone(), rev_wire(&fi.wires[ko])].into(), tol: f.tol, tag: f.tag };
        let polys_main = wire_polys(&out, &main, dev);
        if std::env::var("BZK_DEBUG_SHELL").is_ok() {
            eprintln!("rim: clear {} areas {:e} {:e}; open face wires {}", wires_clear(&polys_main), area(&polys_main[0]), area(&polys_main[1]), f.wires.len());
        }
        if !wires_clear(&polys_main) || area(&polys_main[1]) >= 0.0 || !poly_in(&polys_main[0], polys_main[1][0]) {
            return Err("shell: the rim of an opened face is not a ring".into());
        }
        let mi = out.faces.len();
        for &(e, _) in &main.wires[0] {
            rim_of.push((e, mi));
        }
        for &(e, _) in &fi.wires[ko] {
            rim_of.push((e + neg, mi));
        }
        out.faces.push(main);
        }
        for k in (0..f.wires.len()).filter(|&k| k != ko && whole(k)) {
            let ring = GFace { surf: f.surf.clone(), rev: f.rev, wires: vec![rev_wire(&fi.wires[k]), f.wires[k].clone()].into(), tol: f.tol, tag: f.tag };
            let pr = wire_polys(&out, &ring, dev);
            if !wires_clear(&pr) || area(&pr[0]) <= 0.0 || area(&pr[1]) >= 0.0 || !poly_in(&pr[0], pr[1][0]) {
                return Err("shell: a ring round a hole of an opened face is not a ring".into());
            }
            let ri = out.faces.len();
            for &(e, _) in &ring.wires[1] {
                rim_of.push((e, ri));
            }
            for &(e, _) in &fi.wires[k] {
                rim_of.push((e + neg, ri));
            }
            out.faces.push(ring);
        }
    }
    // The rim faces must not cross each other's wires with the main one (holes of the offset
    // inside its outer wire is already implied by the offset face check).
    // Parameter curves: renumber faces.
    for (ei, e) in out.edges.iter_mut().enumerate() {
        let (map, base) = if ei < neg { (&gmap, 0) } else { (&imap, neg) };
        let _ = base;
        let mut pcs = Vec::new();
        for (fi, pc, pc2) in e.pcs.drain(..) {
            if map[fi] != usize::MAX {
                pcs.push((map[fi], pc, pc2));
            } else if let Some(&(_, r)) = rim_of.iter().find(|x| x.0 == ei) {
                pcs.push((r, pc, pc2));
            }
        }
        e.pcs = pcs.into();
    }
    // The cut edges keep their parameters on the faces beside them.
    for ((rb, part), &top) in ribbons.iter().zip(&parts).zip(&tops) {
        for (f, pc, pc2) in &g.edges[rb.e].pcs {
            for &e in part.iter().flatten() {
                let to = if *f == rb.k { Some(gmap[rb.k]) } else { rim_of.iter().find(|x| x.0 == e).map(|x| x.1) };
                if let Some(to) = to {
                    out.edges[e].pcs.push((to, pc.clone(), pc2.clone()));
                }
            }
            if *f == rb.k {
                out.edges[top + neg].pcs.push((gmap[rb.k], pc.clone(), pc2.clone()));
            }
        }
    }
    for (&x, part) in between.iter().zip(&parts[ribbons.len()..]) {
        for (f, pc, pc2) in &g.edges[x].pcs {
            for &e in part.iter().flatten() {
                if let Some(&(_, to)) = rim_of.iter().find(|x| x.0 == e && rim_on.contains(&(x.1, *f))) {
                    out.edges[e].pcs.push((to, pc.clone(), pc2.clone()));
                }
            }
        }
    }
    out.shells = vec![(0..out.faces.len()).collect()];
    out.solids = vec![vec![0]];
    crate::gfillet::compact(&mut out);
    out.fix_tolerances();
    crate::gshell_check::sound(&out, g)?;
    Ok(out)
}

/// Prints the faces and the vertices with concave edges (debugging aid).
/// A surface's kind and size, for debug output.
pub(crate) fn name(s: &Surface) -> String {
    match s {
        Surface::Plane(_) => "Plane".to_string(),
        Surface::Cyl(_, r) => format!("Cyl {r:.4}"),
        Surface::Cone(_, r, a) => format!("Cone {r:.4} {a:.4}"),
        Surface::Sphere(_, r) => format!("Sphere {r:.4}"),
        Surface::Torus(_, a, b) => format!("Torus {a:.4} {b:.4}"),
        Surface::Nurbs(n) => format!("Spline {}x{}", n.ku.n(), n.kv.n()),
        Surface::Extrusion(..) => "Extrusion".into(),
        Surface::Revolution(..) => "Revolution".into(),
    }
}

pub(crate) fn describe(g: &GBrep, ef: &[Vec<(usize, bool)>], kinds: &[Kind], open: &[usize], t: f64) {
    let cn = |c: &Option<Curve>| match c {
        Some(Curve::Line { .. }) => "L".to_string(),
        Some(Curve::Circle { r, .. }) => format!("C{r:.4}"),
        Some(Curve::Ellipse { .. }) => "E".into(),
        Some(_) => "N".into(),
        None => "-".into(),
    };
    eprintln!("t {t} faces {} edges {} open {open:?}", g.faces.len(), g.edges.len());
    for &o in open {
        for w in &g.faces[o].wires {
            eprintln!("  opened wire");
            for &(e, _) in w {
                let k = ef[e].iter().map(|u| u.0).find(|&f| f != o).unwrap_or(o);
                eprintln!("    e{e} {:?} {} | f{k} {} rev {}", kinds[e], cn(&g.edges[e].curve), name(&g.faces[k].surf), g.faces[k].rev);
            }
        }
    }
    for (fi, f) in g.faces.iter().enumerate() {
        eprintln!("  f{fi} {} rev {} wires {:?}", name(&f.surf), f.rev, f.wires.iter().map(|w| w.iter().map(|u| u.0).collect::<Vec<_>>()).collect::<Vec<_>>());
    }
    for (v, gv) in g.verts.iter().enumerate() {
        let es: Vec<usize> = (0..g.edges.len()).filter(|&e| g.edges[e].v0 == v || g.edges[e].v1 == v).collect();
        let odd = |e: usize| kinds[e] == Kind::Concave || !matches!(g.edges[e].curve, Some(Curve::Line { .. } | Curve::Circle { .. }));
        if !es.iter().any(|&e| odd(e)) {
            continue;
        }
        eprintln!("  v{v} {:.4?}", gv.p);
        for e in es.into_iter().filter(|&e| g.edges[e].curve.is_some()) {
            let ed = &g.edges[e];
            let (tv, sg) = if ed.v0 == v { (ed.t0, 1.0) } else { (ed.t1, -1.0) };
            let c = ed.curve.as_ref().unwrap();
            let d = mul(unit(c.d1(tv).1), sg);
            let l: f64 = (0..32).map(|k| dist(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0), c.at(ed.t0 + (ed.t1 - ed.t0) * (k + 1) as f64 / 32.0))).sum();
            let ns: Vec<String> = ef[e].iter().map(|u| format!("f{}{} n {:.3?}", u.0, if open.contains(&u.0) { "(open)" } else { "" }, n_out(&g.faces[u.0], gv.p, None))).collect();
            eprintln!("    e{e} {:?} {} len {l:.4} dir {d:.3?} {ns:?}", kinds[e], cn(&ed.curve));
        }
    }
}
