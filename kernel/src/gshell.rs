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

type R<T> = Result<T, String>;

/// Signed distance to an elementary surface (positive away from its axis or along the plane's
/// x by y normal).
fn sdist(s: &Surface, p: P3) -> Option<f64> {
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
        _ => return None,
    })
}

fn grad(s: &Surface, p: P3, h: f64) -> P3 {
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
fn offset_surface(s: &Surface, p: P3, n_out: P3, d: f64, h: f64) -> R<Surface> {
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

/// A constraint on a point: an offset surface (zero set of its signed distance) or a plane.
enum Con<'a> {
    Surf(&'a Surface),
    Plane(P3, P3),
    /// Distance from an axis (o, unit z) equal to r.
    Round(P3, P3, f64),
}

impl Con<'_> {
    fn f(&self, p: P3) -> f64 {
        match self {
            Con::Surf(s) => sdist(s, p).unwrap(),
            Con::Plane(o, n) => dot(sub(p, *o), *n),
            Con::Round(o, z, r) => {
                let w = sub(p, *o);
                len(sub(w, mul(*z, dot(w, *z)))) - r
            }
        }
    }
    fn g(&self, p: P3, h: f64) -> P3 {
        match self {
            Con::Surf(s) => grad(s, p, h),
            Con::Plane(_, n) => *n,
            Con::Round(..) => {
                let mut g = [0.0; 3];
                for k in 0..3 {
                    let (mut a, mut b) = (p, p);
                    a[k] += h;
                    b[k] -= h;
                    g[k] = (self.f(a) - self.f(b)) / (2.0 * h);
                }
                g
            }
        }
    }
}

/// Damped Gauss-Newton on the constraints from p0. Returns the point and the smallest
/// eigenvalue of J^T J relative to its largest (rank: near zero when the solution is not
/// isolated).
fn solve_point(cons: &[Con], p0: P3, scale: f64) -> Option<(P3, f64)> {
    let h = 1e-7 * scale;
    let mut p = p0;
    for _ in 0..100 {
        let mut jtj = [[0.0; 3]; 3];
        let mut jtr = [0.0; 3];
        let mut worst: f64 = 0.0;
        for c in cons {
            let r = c.f(p);
            worst = worst.max(r.abs());
            let g = c.g(p, h);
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
    let worst = cons.iter().map(|c| c.f(p).abs()).fold(0.0, f64::max);
    if worst > 1e-9 * scale {
        return None;
    }
    // Conditioning: smallest over largest eigenvalue of J^T J (via the characteristic cubic).
    let h = 1e-7 * scale;
    let mut a = [[0.0; 3]; 3];
    for c in cons {
        let g = c.g(p, h);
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
fn n_out(f: &GFace, p: P3, hint: Option<P2>) -> P3 {
    let uv = f.surf.invert(p, hint);
    let n = unit(f.surf.normal(uv[0], uv[1]));
    if f.rev {
        mul(n, -1.0)
    } else {
        n
    }
}

/// Faces using each edge, with the use's direction.
fn edge_faces(g: &GBrep) -> Vec<Vec<(usize, bool)>> {
    let mut ef = vec![Vec::new(); g.edges.len()];
    for (fi, f) in g.faces.iter().enumerate() {
        for &(e, fw) in f.wires.iter().flatten() {
            ef[e].push((fi, fw));
        }
    }
    ef
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind {
    Convex,
    Concave,
    Tangent,
    Seam,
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
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in &g.verts {
        for k in 0..3 {
            lo[k] = lo[k].min(v.p[k]);
            hi[k] = hi[k].max(v.p[k]);
        }
    }
    dist(lo, hi).max(1e-9)
}

/// Sampled parameter-space polygons of a face's wires (3D samples inverted on the surface,
/// unwrapped along each wire).
fn wire_polys(g: &GBrep, f: &GFace) -> Vec<Vec<P2>> {
    let mut polys = Vec::new();
    for w in &f.wires {
        let mut poly: Vec<P2> = Vec::new();
        let mut hint: Option<P2> = None;
        for &(e, fw) in w {
            let ed = &g.edges[e];
            let Some(c) = &ed.curve else { continue };
            let n = if matches!(c, Curve::Line { .. }) { 4 } else { 32 };
            for k in 0..n {
                let s = k as f64 / n as f64;
                let t = if fw { ed.t0 + (ed.t1 - ed.t0) * s } else { ed.t1 + (ed.t0 - ed.t1) * s };
                let uv = f.surf.invert(c.at(t), hint);
                hint = Some(uv);
                poly.push(uv);
            }
        }
        polys.push(poly);
    }
    polys
}

fn inside_face(g: &GBrep, fi: usize, p: P3) -> bool {
    let f = &g.faces[fi];
    let polys = wire_polys(g, f);
    let q0 = f.surf.invert(p, polys.first().and_then(|w| w.first().copied()));
    let per = f.surf.uperiod();
    let mut inside = false;
    for poly in &polys {
        // Bring the point to the wire's u range on periodic surfaces.
        let mut q = q0;
        if let (Some(t), Some(first)) = (per, poly.first()) {
            q[0] += t * ((first[0] - q[0]) / t).round();
        }
        for k in 0..poly.len() {
            let (a, b) = (poly[k], poly[(k + 1) % poly.len()]);
            if (a[1] > q[1]) != (b[1] > q[1]) {
                let x = a[0] + (q[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
                if x > q[0] {
                    inside = !inside;
                }
            }
        }
    }
    inside
}

fn segs_cross(a: P2, b: P2, c: P2, d: P2) -> bool {
    let o = |p: P2, q: P2, r: P2| (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]);
    let (d1, d2, d3, d4) = (o(c, d, a), o(c, d, b), o(a, b, c), o(a, b, d));
    ((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0)) && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))
}

/// No two sampled wire polygons of a face cross, and none crosses itself.
fn wires_clear(polys: &[Vec<P2>]) -> bool {
    let segs: Vec<(usize, usize, P2, P2)> = polys
        .iter()
        .enumerate()
        .flat_map(|(wi, p)| (0..p.len()).map(move |k| (wi, k, p[k], p[(k + 1) % p.len()])))
        .collect();
    for i in 0..segs.len() {
        for j in i + 1..segs.len() {
            let (a, b) = (&segs[i], &segs[j]);
            if a.0 == b.0 {
                let n = polys[a.0].len();
                if b.1 == a.1 + 1 || (a.1 == 0 && b.1 == n - 1) {
                    continue;
                }
            }
            if segs_cross(a.2, a.3, b.2, b.3) {
                return false;
            }
        }
    }
    true
}

/// Sampled chords can miss tangencies. A bore can even grow past the outer
/// circle, leaving two disjoint wires with their containment reversed.
fn circles_clear(g: &GBrep, face: &GFace, polys: &[Vec<P2>], tol: f64) -> bool {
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
        circles.push((ax.o, *r, outer));
    }
    true
}

/// Point strictly inside a closed polygon (even-odd).
fn poly_in(poly: &[P2], q: P2) -> bool {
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

/// Hollows the solid g: opens the faces `open` and leaves walls of thickness t > 0 inward.
pub fn shell(g: &GBrep, open: &[usize], t: f64) -> R<GBrep> {
    let _budget = crate::budget::guard();
    if !(t > 0.0) || open.is_empty() {
        return Err("shell: needs a positive thickness and a face to open".into());
    }
    if g.solids.len() != 1 || g.solids[0].len() != 1 || g.shells.len() != 1 {
        return Err("shell: one solid with one shell only".into());
    }
    let scale = bbox_diag(g);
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
        let s = if is_open(fi) { f.surf.clone() } else { offset_surface(&f.surf, p, n, d_of(fi), h)? };
        let q = madd(p, n, d_of(fi));
        if sdist(&s, q).unwrap().abs() > 1e-9 * scale {
            if std::env::var("BZK_DEBUG_SHELL").is_ok() {
                eprintln!("offset check face {fi} {:?} rev {} miss {:e}", f.surf, f.rev, sdist(&s, q).unwrap());
            }
            return Err("shell: offset surface check failed".into());
        }
        surfs.push(s);
    }

    // Edge kinds.
    let mut kinds = vec![Kind::Convex; g.edges.len()];
    for (e, ed) in g.edges.iter().enumerate() {
        let uses = &ef[e];
        if uses.len() != 2 {
            return Err("shell: an edge not shared by two faces".into());
        }
        let Some(c) = &ed.curve else { return Err("shell: a degenerate edge".into()) };
        if uses[0].0 == uses[1].0 {
            kinds[e] = Kind::Seam;
            continue;
        }
        let tm = 0.5 * (ed.t0 + ed.t1);
        let (p, tan) = c.d1(tm);
        let tan = unit(tan);
        let mut dd = [[0.0; 3]; 2];
        let mut nn = [[0.0; 3]; 2];
        for i in 0..2 {
            let (fi, fw) = uses[i];
            let f = &g.faces[fi];
            let uv = f.surf.invert(p, None);
            let ns = unit(f.surf.normal(uv[0], uv[1]));
            let tu = if fw { tan } else { mul(tan, -1.0) };
            dd[i] = unit(cross(ns, tu));
            nn[i] = if f.rev { mul(ns, -1.0) } else { ns };
        }
        kinds[e] = if dot(nn[0], nn[1]) > 1.0 - 1e-9 {
            Kind::Tangent
        } else if dot(dd[0], nn[1]) < 0.0 && dot(dd[1], nn[0]) < 0.0 {
            Kind::Convex
        } else {
            Kind::Concave
        };

        if kinds[e] == Kind::Tangent && d_of(uses[0].0) != d_of(uses[1].0) {
            return Err("shell: an opened face is tangent to a kept one".into());
        }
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
    // Concave edges between kept faces get a rolling-ball join; their end vertices split.
    let concave: Vec<usize> = (0..g.edges.len()).filter(|&e| kinds[e] == Kind::Concave && !ef[e].iter().any(|u| is_open(u.0))).collect();
    let mut split = vec![false; g.verts.len()];
    // Corners: three concave straight edges between three planes meet; a ball of radius t sits
    // there, its three arcs end the three cylinders.
    let mut ccount = vec![0usize; g.verts.len()];
    for &e in &concave {
        let ed = &g.edges[e];
        if ed.v0 != ed.v1 {
            ccount[ed.v0] += 1;
            ccount[ed.v1] += 1;
        }
    }
    let corner: Vec<bool> = (0..g.verts.len())
        .map(|v| {
            ccount[v] == 3
                && vedges[v].len() == 3
                && vfaces[v].len() == 3
                && vedges[v].iter().all(|&e| matches!(g.edges[e].curve, Some(Curve::Line { .. })))
                && vfaces[v].iter().all(|&f| matches!(g.faces[f].surf, Surface::Plane(_)) && !is_open(f))
        })
        .collect();
    for &e in &concave {
        let ed = &g.edges[e];
        let vs: Vec<usize> = if ed.v0 == ed.v1 { vec![ed.v0] } else { vec![ed.v0, ed.v1] };
        for v in vs {
            if corner[v] {
                split[v] = true;
                continue;
            }
            if split[v] {
                if std::env::var("BZK_DEBUG_SHELL").is_ok() {
                    let nc = (0..g.edges.len()).filter(|&x| (g.edges[x].v0 == v || g.edges[x].v1 == v) && kinds[x] == Kind::Concave).count();
                    let ne = (0..g.edges.len()).filter(|&x| g.edges[x].v0 == v || g.edges[x].v1 == v).count();
                    let kc: Vec<String> = (0..g.edges.len()).filter(|&x| g.edges[x].v0 == v || g.edges[x].v1 == v).map(|x| format!("{:?}/{}", kinds[x], match g.edges[x].curve { Some(Curve::Line{..}) => "L", Some(Curve::Circle{..}) => "C", _ => "O" })).collect();
                    eprintln!("corner: {nc} concave of {ne} edges {kc:?}");
                }
                return Err("shell: concave edges meet at a vertex (corner ball not built yet)".into());
            }
            split[v] = true;
        }
    }
    let mut nv: Vec<P3> = Vec::with_capacity(g.verts.len());
    for (v, gv) in g.verts.iter().enumerate() {
        let p = gv.p;
        if split[v] {
            nv.push(p);
            continue;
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
            let c = ed.curve.as_ref().unwrap();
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
        let (q, cond) = solve_point(&cons, guess, scale).ok_or("shell: a vertex of the offset does not solve")?;
        if cond < 1e-10 {
            if std::env::var("BZK_DEBUG_SHELL").is_ok() {
                let ks: Vec<String> = vedges[v].iter().map(|&x| format!("{:?}/{}", kinds[x], match g.edges[x].curve { Some(Curve::Line{..}) => "L", Some(Curve::Circle{..}) => "C", Some(Curve::Ellipse{..}) => "E", _ => "O" })).collect();
                let fs: Vec<String> = vfaces[v].iter().map(|&f| format!("{:?}", std::mem::discriminant(&g.faces[f].surf))).collect();
                eprintln!("not isolated: cond {cond:e} edges {ks:?} faces {fs:?}");
            }
            return Err("shell: a vertex of the offset is not isolated".into());
        }
        if dist(q, p) > 20.0 * t {
            return Err("shell: a vertex of the offset runs away".into());
        }
        nv.push(q);
    }

    // Joins: per concave edge the two tangent lines, the cylinder, and per end the end face,
    // the side edges there and the two new points.
    struct JEnd {
        corner: bool,
        ia: usize,
        ib: usize,
        gface: usize,
        xa: usize,
        xb: usize,
        pa: P3,
        pb: P3,
        cut: Curve,
        c0: f64,
        c1: f64,
    }
    struct Join {
        e: usize,
        fa: usize,
        fb: usize,
        ax: Ax,
        ta: Curve,
        tb: Curve,
        ends: Vec<JEnd>,
    }
    let mut joins: Vec<Join> = Vec::new();
    let mut extra: Vec<P3> = Vec::new();
    let mut endv: Vec<[usize; 2]> = g.edges.iter().map(|ed| [ed.v0, ed.v1]).collect();
    // Per corner: (vertex, face) -> new vertex where the face's two tangent lines meet.
    let mut cq: Vec<(usize, usize, usize, P3)> = Vec::new();
    for v in 0..g.verts.len() {
        if !corner[v] {
            continue;
        }
        for &f in &vfaces[v] {
            let p = g.verts[v].p;
            let q = madd(p, n_out(&g.faces[f], p, None), d_of(f));
            extra.push(q);
            cq.push((v, f, g.verts.len() + extra.len() - 1, q));
        }
    }
    let cq_of = |v: usize, f: usize| cq.iter().find(|x| x.0 == v && x.1 == f).map(|x| (x.2, x.3)).unwrap();
    let mut corner_arcs: Vec<(usize, usize)> = Vec::new();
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
    for &e in &concave {
        let ed = &g.edges[e];
        let Some(Curve::Circle { ax: cax, r }) = &ed.curve else { continue };
        if ed.v0 != ed.v1 {
            continue;
        }
        let v = ed.v0;
        if vfaces[v].len() != 2 || vedges[v].len() != 2 {
            return Err("shell: a concave ring at a vertex with other edges".into());
        }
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
        // The seam of whichever face has it moves to the side that face is on.
        let s_e = *vedges[v].iter().find(|&&x| x != e).unwrap();
        if ef[s_e][0].0 == fb {
            if g.edges[s_e].v0 == v {
                endv[s_e][0] = b;
            } else {
                endv[s_e][1] = b;
            }
        }
        rings.push(Ring { e, fa, fb, v, b, ta, tb, tor, va, vb, arc, arc_t1 });
    }
    for &e in &concave {
        let ed = &g.edges[e];
        if ed.v0 == ed.v1 && matches!(ed.curve, Some(Curve::Circle { .. })) {
            continue;
        }
        let Some(Curve::Line { p: lp, d }) = &ed.curve else { return Err("shell: a concave edge that is not straight".into()) };
        if ed.v0 == ed.v1 || ed.t1 <= ed.t0 {
            return Err("shell: a concave edge of this kind".into());
        }
        let (fa, fb) = (ef[e][0].0, ef[e][1].0);
        let pm = ed.curve.as_ref().unwrap().at(0.5 * (ed.t0 + ed.t1));
        let na = n_out(&g.faces[fa], pm, None);
        let nb = n_out(&g.faces[fb], pm, None);
        for p in [g.verts[ed.v0].p, g.verts[ed.v1].p] {
            if dot(n_out(&g.faces[fa], p, None), na) < 1.0 - 1e-12 || dot(n_out(&g.faces[fb], p, None), nb) < 1.0 - 1e-12 {
                return Err("shell: a concave edge whose faces turn along it".into());
            }
        }
        let ta = Curve::Line { p: madd(*lp, na, -t), d: *d };
        let tb = Curve::Line { p: madd(*lp, nb, -t), d: *d };
        // Cylinder frame: x toward the first tangent line, y toward the second.
        let x = mul(na, -1.0);
        let y = unit(sub(mul(nb, -1.0), mul(x, dot(mul(nb, -1.0), x))));
        let ax = Ax { o: *lp, z: cross(x, y), x, y };
        let mut ends = Vec::new();
        for (k, v) in [ed.v0, ed.v1].into_iter().enumerate() {
            if corner[v] {
                let (ia, pa) = cq_of(v, fa);
                let (ib, pb) = cq_of(v, fb);
                let c = g.verts[v].p;
                let x = unit(sub(pa, c));
                let mut z = unit(*d);
                let mut y = cross(z, x);
                if dot(sub(pb, c), y) < 0.0 {
                    z = mul(z, -1.0);
                    y = mul(y, -1.0);
                }
                let cut = Curve::Circle { ax: Ax { o: c, z, x, y }, r: t };
                let c1 = cut.project(pb, Some(1.0));
                if !(c1 > 1e-9 && c1 < std::f64::consts::PI) || dist(cut.at(c1), pb) > tol || (dist(pa, c) - t).abs() > tol {
                    return Err("shell: a corner arc is off".into());
                }
                ends.push(JEnd { corner: true, ia, ib, gface: usize::MAX, xa: usize::MAX, xb: usize::MAX, pa, pb, cut, c0: 0.0, c1 });
                continue;
            }
            if vedges[v].len() != 3 || vfaces[v].len() != 3 {
                return Err("shell: a concave edge ends at a vertex of more than three edges".into());
            }
            let gface = *vfaces[v].iter().find(|&&f| f != fa && f != fb).unwrap();
            let side = |f: usize| -> R<usize> {
                vedges[v]
                    .iter()
                    .copied()
                    .find(|&x| x != e && ef[x].iter().any(|u| u.0 == f) && ef[x].iter().any(|u| u.0 == gface))
                    .ok_or_else(|| "shell: no side edge at a concave edge's end".to_string())
            };
            let (xa, xb) = (side(fa)?, side(fb)?);
            if kinds[xa] == Kind::Concave || kinds[xb] == Kind::Concave {
                return Err("shell: concave edges meet at a vertex (corner ball not built yet)".into());
            }
            let s0 = if k == 0 { ed.t0 } else { ed.t1 };
            let hit = |c: &Curve| -> R<P3> {
                let mut s = s0;
                for _ in 0..60 {
                    let f = sdist(&surfs[gface], c.at(s)).unwrap();
                    let hs = 1e-6 * scale;
                    let df = (sdist(&surfs[gface], c.at(s + hs)).unwrap() - sdist(&surfs[gface], c.at(s - hs)).unwrap()) / (2.0 * hs);
                    if df.abs() < 1e-12 {
                        return Err("shell: a tangent line runs along an end face".into());
                    }
                    let ds = f / df;
                    s -= ds;
                    if ds.abs() < 1e-14 * scale {
                        break;
                    }
                }
                let q = c.at(s);
                if sdist(&surfs[gface], q).unwrap().abs() > 1e-9 * scale {
                    return Err("shell: a tangent line misses its end face".into());
                }
                Ok(q)
            };
            let (pa, pb) = (hit(&ta)?, hit(&tb)?);
            let Surface::Plane(gax) = &surfs[gface] else { return Err("shell: a concave edge ends at a curved face".into()) };
            let gax = Ax { z: unit(cross(gax.x, gax.y)), ..*gax };
            let cut = crate::gfillet::cyl_plane(&ax, t, &gax, pa, pb)?;
            let c0 = cut.project(pa, None);
            let mut c1 = cut.project(pb, Some(c0));
            while c1 - c0 > std::f64::consts::PI {
                c1 -= std::f64::consts::TAU;
            }
            while c0 - c1 > std::f64::consts::PI {
                c1 += std::f64::consts::TAU;
            }
            if !(c1 > c0) {
                return Err("shell: unexpected direction of a join's end cut".into());
            }
            nv[v] = pa;
            extra.push(pb);
            let bi = g.verts.len() + extra.len() - 1;
            let xe = &g.edges[xb];
            if xe.v0 == v {
                endv[xb][0] = bi;
            } else {
                endv[xb][1] = bi;
            }
            ends.push(JEnd { corner: false, ia: v, ib: bi, gface, xa, xb, pa, pb, cut, c0, c1 });
        }
        joins.push(Join { e, fa, fb, ax, ta, tb, ends });
    }
    let vpos = |i: usize| if i < nv.len() { nv[i] } else { extra[i - nv.len()] };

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
    for (e, ed) in g.edges.iter().enumerate() {
        if concave.contains(&e) {
            continue;
        }
        let c = ed.curve.as_ref().unwrap();
        let (fa, fb) = (ef[e][0].0, ef[e][1].0);
        let ns = 6;
        let mut qs: Vec<P3> = Vec::new();
        for k in 0..=ns {
            let tk = ed.t0 + (ed.t1 - ed.t0) * k as f64 / ns as f64;
            let (p, tan) = c.d1(tk);
            let q = if k == 0 {
                vpos(endv[e][0])
            } else if k == ns {
                vpos(endv[e][1])
            } else if matches!(kinds[e], Kind::Tangent | Kind::Seam) {
                madd(p, n_out(&g.faces[fa], p, None), d_of(fa))
            } else {
                let cons = [Con::Surf(&surfs[fa]), Con::Surf(&surfs[fb]), Con::Plane(p, unit(tan))];
                let guess = madd(madd(p, n_out(&g.faces[fa], p, None), 0.5 * d_of(fa)), n_out(&g.faces[fb], p, None), 0.5 * d_of(fb));
                solve_point(&cons, guess, scale).ok_or("shell: an edge of the offset does not solve")?.0
            };
            if sdist(&surfs[fa], q).unwrap().abs() > 1e-8 * scale || sdist(&surfs[fb], q).unwrap().abs() > 1e-8 * scale {
                return Err("shell: an edge of the offset leaves its faces".into());
            }
            qs.push(q);
        }
        let (curve, t0, t1) = match c {
            Curve::Line { d, .. } => {
                let dir = if ed.t1 >= ed.t0 { *d } else { mul(*d, -1.0) };
                let l = dist(qs[0], qs[ns]);
                if l < 10.0 * tol {
                    return Err("shell: an edge of the offset shrinks to nothing".into());
                }
                let nd = mul(sub(qs[ns], qs[0]), 1.0 / l);
                if dot(nd, unit(dir)) < 1.0 - 1e-9 {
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
                    return Err("shell: an arc of the offset turns".into());
                }
                // Mid sample must sit on the arc between the ends.
                let am = nc.project(qs[ns / 2], Some(0.5 * (a0 + a1)));
                if (am - a0) * (a1 - am) <= 0.0 {
                    return Err("shell: an arc of the offset turns".into());
                }
                (nc, a0, a1)
            }
            _ => return Err("shell: an edge of this kind cannot be offset yet".into()),
        };
        let ne = &mut ig.edges[e];
        ne.curve = Some(curve);
        ne.t0 = t0;
        ne.t1 = t1;
        ne.tol = tol;
        ne.v0 = endv[e][0];
        ne.v1 = endv[e][1];
    }
    // Parameter curves on the moved surfaces.
    for e in 0..g.edges.len() {
        if concave.contains(&e) {
            continue;
        }
        let old = g.edges[e].clone();
        let c = ig.edges[e].curve.clone().unwrap();
        let (t0, t1) = (ig.edges[e].t0, ig.edges[e].t1);
        let mut pcs = Vec::new();
        for (fi, pc, pc2) in &old.pcs {
            let start = pc.at(old.t0);
            let (np, _) = pcurve(&c, t0, t1, &surfs[*fi], 1e-9 * scale, Some(start));
            let np2 = pc2.as_ref().map(|p2| {
                let a = p2.at(old.t0);
                np.shifted(a[0] - start[0], a[1] - start[1])
            });
            pcs.push((*fi, np, np2));
        }
        ig.edges[e].pcs = pcs;
    }
    // The joins' edges and faces.
    let mut new_edges: Vec<usize> = Vec::new();
    let mut ring_src: Vec<(usize, usize)> = Vec::new();
    for j in &joins {
        let ed = &g.edges[j.e];
        let (v0, v1) = (ed.v0, ed.v1);
        let _ = (v0, v1);
        let (a0, a1) = (j.ends[0].ia, j.ends[1].ia);
        let (b0, b1) = (j.ends[0].ib, j.ends[1].ib);
        let mk_line = |c: &Curve, p0: P3, p1: P3, a: usize, b: usize| -> R<GEdge> {
            let (s0, s1) = (c.project(p0, None), c.project(p1, None));
            if !(s1 - s0 > 10.0 * tol) {
                return Err("shell: a join's tangent line turns".into());
            }
            Ok(GEdge { curve: Some(c.clone()), t0: s0, t1: s1, v0: a, v1: b, tol, pcs: Vec::new() })
        };
        let ea = mk_line(&j.ta, j.ends[0].pa, j.ends[1].pa, a0, a1)?;
        let eb = mk_line(&j.tb, j.ends[0].pb, j.ends[1].pb, b0, b1)?;
        ig.edges.push(ea);
        let ia = ig.edges.len() - 1;
        ig.edges.push(eb);
        let ib = ig.edges.len() - 1;
        new_edges.extend([ia, ib]);
        let mut cuts = [0usize; 2];
        for k in 0..2 {
            let en = &j.ends[k];
            let a = if k == 0 { a0 } else { a1 };
            let b = if k == 0 { b0 } else { b1 };
            ig.edges.push(GEdge { curve: Some(en.cut.clone()), t0: en.c0, t1: en.c1, v0: a, v1: b, tol, pcs: Vec::new() });
            cuts[k] = ig.edges.len() - 1;
            new_edges.push(cuts[k]);
        }
        // Tangent lines replace the edge in the moved faces.
        for (f, ne) in [(j.fa, ia), (j.fb, ib)] {
            let u = ig.faces[f].wires.iter_mut().flatten().find(|u| u.0 == j.e).ok_or("shell: join edge lost")?;
            u.0 = ne;
        }
        // Cuts go into the end faces between the side edges.
        for k in 0..2 {
            let en = &j.ends[k];
            if en.corner {
                corner_arcs.push((g.edges[j.e].v0 * 0 + if k == 0 { g.edges[j.e].v0 } else { g.edges[j.e].v1 }, cuts[k]));
                continue;
            }
            let face = &mut ig.faces[en.gface];
            let mut done = false;
            for w in face.wires.iter_mut() {
                let n = w.len();
                let pa = w.iter().position(|u| u.0 == en.xa);
                let pb = w.iter().position(|u| u.0 == en.xb);
                if let (Some(pa), Some(pb)) = (pa, pb) {
                    if (pa + 1) % n == pb {
                        w.insert(pa + 1, (cuts[k], true));
                    } else if (pb + 1) % n == pa {
                        w.insert(pb + 1, (cuts[k], false));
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
        // The cylinder face: each edge used opposite to its other face.
        let surf = Surface::Cyl(j.ax, t);
        let rev_b = true;
        let mut uses: Vec<crate::gbool::Use> = Vec::new();
        let other = |e: usize, ig: &GBrep| -> (usize, bool) {
            for (fi, f) in ig.faces.iter().enumerate() {
                if let Some(u) = f.wires.iter().flatten().find(|u| u.0 == e) {
                    return (fi, u.1);
                }
            }
            (usize::MAX, true)
        };
        let mut ta_fw = true;
        for (k, &e) in [ia, ib, cuts[0], cuts[1]].iter().enumerate() {
            let (of, ofw) = other(e, &ig);
            let fw = if of == usize::MAX {
                // A corner arc, not in any face yet: it follows the chain of the tangent lines
                // (ta from end 0 to end 1 is followed by the arc at end 1 from a to b).
                ta_fw == (k == 3)
            } else {
                !(ofw ^ ig.faces[of].rev) ^ rev_b
            };
            if k == 0 {
                ta_fw = fw;
            }
            let re = &ig.edges[e];
            let c = re.curve.as_ref().unwrap();
            let mut pc = pcurve(c, re.t0, re.t1, &surf, 1e-9 * scale, None).0;
            if pc.at(0.5 * (re.t0 + re.t1))[0] > 1.5 * std::f64::consts::PI {
                pc = pc.shifted(-std::f64::consts::TAU, 0.0);
            }
            let (a0, a1) = (pc.at(re.t0), pc.at(re.t1));
            let (uv0, uv1, w0, w1) = if fw { (a0, a1, re.v0, re.v1) } else { (a1, a0, re.v1, re.v0) };
            uses.push(crate::gbool::Use { e, fw, pc, pc2: None, v0: w0, v1: w1, uv0, uv1 });
        }
        let nf = crate::gbool::faces_from_uses(&mut ig, &surf, rev_b, tol, &uses, scale)?;
        if nf.len() != 1 {
            return Err("shell: a join face did not close".into());
        }
    }
    for rg in &rings {
        let ed = &g.edges[rg.e];
        ig.edges.push(GEdge { curve: Some(rg.ta.clone()), t0: ed.t0, t1: ed.t1, v0: rg.v, v1: rg.v, tol, pcs: Vec::new() });
        let ia = ig.edges.len() - 1;
        ig.edges.push(GEdge { curve: Some(rg.tb.clone()), t0: ed.t0, t1: ed.t1, v0: rg.b, v1: rg.b, tol, pcs: Vec::new() });
        let ib = ig.edges.len() - 1;
        ig.edges.push(GEdge { curve: Some(rg.arc.clone()), t0: 0.0, t1: rg.arc_t1, v0: rg.v, v1: rg.b, tol, pcs: Vec::new() });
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
    for v in 0..g.verts.len() {
        if !corner[v] {
            continue;
        }
        let arcs: Vec<usize> = corner_arcs.iter().filter(|x| x.0 == v).map(|x| x.1).collect();
        if arcs.len() != 3 {
            return Err("shell: a corner without three arcs".into());
        }
        let c = g.verts[v].p;
        let m = vfaces[v].iter().fold([0.0; 3], |acc, &f| add(acc, mul(n_out(&g.faces[f], c, None), -1.0)));
        let x = unit(m);
        let zz = unit(cross(x, if x[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }));
        let ax = Ax { o: c, z: zz, x, y: cross(zz, x) };
        let surf = Surface::Sphere(ax, t);
        let rev_b = true;
        let mut uses: Vec<crate::gbool::Use> = Vec::new();
        for &e in &arcs {
            let (of, ofw) = ig.faces.iter().enumerate().find_map(|(fi, f)| f.wires.iter().flatten().find(|u| u.0 == e).map(|u| (fi, u.1))).ok_or("shell: corner arc unused")?;
            let fw = !(ofw ^ ig.faces[of].rev) ^ rev_b;
            let re = &ig.edges[e];
            let pc = pcurve(re.curve.as_ref().unwrap(), re.t0, re.t1, &surf, 1e-9 * scale, Some([0.0, 0.0])).0;
            let (q0, q1) = (pc.at(re.t0), pc.at(re.t1));
            let (uv0, uv1, w0, w1) = if fw { (q0, q1, re.v0, re.v1) } else { (q1, q0, re.v1, re.v0) };
            uses.push(crate::gbool::Use { e, fw, pc, pc2: None, v0: w0, v1: w1, uv0, uv1 });
        }
        let nf = crate::gbool::faces_from_uses(&mut ig, &surf, rev_b, tol, &uses, scale)?;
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
            let (np, _) = pcurve(re.curve.as_ref().unwrap(), re.t0, re.t1, &ig.faces[fi].surf, 1e-9 * scale, hint);
            ig.edges[e].pcs.push((fi, np, None));
        }
    }
    // Faces of the offset keep their wires: no wires may meet, orientation as before.
    for fi in 0..g.faces.len() {
        let before = wire_polys(g, &g.faces[fi]);
        let after = wire_polys(&ig, &ig.faces[fi]);
        if !wires_clear(&after) || !circles_clear(&ig, &ig.faces[fi], &after, tol) {
            return Err("shell: wires of an offset face meet".into());
        }
        for (a, b) in before.iter().zip(&after) {
            if area(a).signum() != area(b).signum() || area(b).abs() < 1e-12 * scale * scale {
                return Err("shell: an offset face turns".into());
            }
        }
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
            for w in nf.wires.iter_mut() {
                for u in w.iter_mut() {
                    u.0 += neg;
                }
            }
            out.faces.push(nf);
        }
    }
    // Rims: the opened face of g with the offset's outer wire as a hole, and per hole of the
    // opened face a ring between the offset's hole (outer) and the face's own hole.
    // (edge, face of g or offset) -> rim face, for the parameter curves.
    let mut rim_of: Vec<(usize, usize)> = Vec::new();
    for &fo in open {
        let f = &g.faces[fo];
        let fi = &ig.faces[fo];
        if f.wires.len() != fi.wires.len() {
            return Err("shell: an opened face changed".into());
        }
        let rev_wire = |w: &Vec<(usize, bool)>| -> Vec<(usize, bool)> { w.iter().rev().map(|&(e, fw)| (e + neg, !fw)).collect() };
        // The outer wire: counter-clockwise in parameter space (not always stored first).
        let fpolys = wire_polys(g, f);
        let outs: Vec<usize> = (0..fpolys.len()).filter(|&k| area(&fpolys[k]) > 0.0).collect();
        if outs.len() != 1 {
            return Err("shell: an opened face without a single outer wire".into());
        }
        let ko = outs[0];
        let main = GFace { surf: f.surf.clone(), rev: f.rev, wires: vec![f.wires[ko].clone(), rev_wire(&fi.wires[ko])], tol: f.tol };
        let polys_main = wire_polys(&out, &main);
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
        for k in (0..f.wires.len()).filter(|&k| k != ko) {
            let ring = GFace { surf: f.surf.clone(), rev: f.rev, wires: vec![rev_wire(&fi.wires[k]), f.wires[k].clone()], tol: f.tol };
            let pr = wire_polys(&out, &ring);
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
        e.pcs = pcs;
    }
    out.shells = vec![(0..out.faces.len()).collect()];
    out.solids = vec![vec![0]];
    crate::gfillet::compact(&mut out);
    out.fix_tolerances();
    Ok(out)
}
