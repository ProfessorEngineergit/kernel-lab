//! What a made solid must be before it is handed back: closed and oriented edge by edge, one fan of
//! faces round every corner, edges on their faces, spline walls that nowhere fold, no two walls
//! crossing (on a mesh), and the volume the motion gives in closed form where there is one.

use super::seg::{GAUSS, R, TOL};
use crate::bvh::Bvh;
use crate::gbrep::*;
use crate::geom::*;
use std::f64::consts::PI;

/// How far an edge may lie off a face it bounds. The splines are fitted closer by far.
pub(crate) const OFF: f64 = 5e-7;

pub(crate) struct Expect {
    /// The volume in closed form.
    pub volume: Option<f64>,
    /// The walls cannot cross by construction: no mesh is made.
    pub apart: bool,
    /// How far an edge may lie off its faces.
    pub off: f64,
}

/// Sets the tolerances and checks the solid.
pub(crate) fn finish(mut g: GBrep, e: Expect) -> R<GBrep> {
    drop_unused(&mut g);
    closed(&g)?;
    on_faces(&mut g, e.off)?;
    g.fix_tolerances();
    for fi in 0..g.faces.len() {
        no_fold(&g, fi)?;
    }
    let mut v = 0.0;
    let o = g.verts[0].p;
    for s in &g.solids {
        // The outer shell encloses, further ones are hollow.
        let vs: Vec<f64> = s.iter().map(|&sh| g.shells[sh].iter().map(|&f| flux(&g, f, o)).sum::<f64>() / 3.0).collect();
        if !(vs[0] > 0.0) || vs[1..].iter().any(|&x| !(x < 0.0)) || !(vs.iter().sum::<f64>() > 0.0) {
            return Err("the result does not enclose a volume".into());
        }
        v += vs.iter().sum::<f64>();
    }
    if std::env::var_os("BZK_DEBUG").is_some() {
        eprintln!("gcreate: volume {v} expected {:?}", e.volume);
    }
    let box_ = crate::gprim::bbox(&g);
    let size = dist(box_.0, box_.1);
    if let Some(w) = e.volume {
        let area: f64 = size * size;
        if !((v - w).abs() <= 1e-7 * w.abs() + TOL * area) {
            return Err(format!("the result's volume {v} is not the motion's {w}"));
        }
    }
    if !e.apart {
        // First with few triangles, then finer: a coarse mesh of close walls may cross itself
        // where they do not.
        let (a, b) = extent(&g);
        let size = dist(a, b);
        if (0..2).try_fold(true, |bad, k| if bad { crosses(&g, size * [4e-3, 5e-4][k], [0.4, 0.15][k]) } else { Ok(false) })? {
            return Err("the result crosses itself".into());
        }
    }
    Ok(g)
}

fn extent(g: &GBrep) -> (P3, P3) {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for e in &g.edges {
        let Some(c) = &e.curve else { continue };
        for k in 0..=8 {
            let p = c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 8.0);
            for i in 0..3 {
                lo[i] = lo[i].min(p[i]);
                hi[i] = hi[i].max(p[i]);
            }
        }
    }
    (lo, hi)
}

fn drop_unused(g: &mut GBrep) {
    let mut new = vec![usize::MAX; g.verts.len()];
    let mut verts = Vec::new();
    for e in &mut g.edges {
        for v in [&mut e.v0, &mut e.v1] {
            if new[*v] == usize::MAX {
                new[*v] = verts.len();
                verts.push(g.verts[*v].clone());
            }
            *v = new[*v];
        }
    }
    g.verts = verts;
}

fn closed(g: &GBrep) -> R<()> {
    let mut uses: Vec<Vec<bool>> = vec![Vec::new(); g.edges.len()];
    let mut degenerate = vec![0; g.verts.len()];
    for f in &g.faces {
        for w in &f.wires {
            for (k, &(e, fw)) in w.iter().enumerate() {
                uses[e].push(fw ^ f.rev);
                let (n, nfw) = w[(k + 1) % w.len()];
                let (a, b) = (&g.edges[e], &g.edges[n]);
                if (if fw { a.v1 } else { a.v0 }) != (if nfw { b.v0 } else { b.v1 }) {
                    return Err("a wire of the result is broken".into());
                }
            }
        }
    }
    for (e, u) in g.edges.iter().zip(&uses) {
        match (&e.curve, u.as_slice()) {
            (Some(c), [a, b]) if a != b => {
                let far = |v: usize, t: f64| dist(g.verts[v].p, c.at(t)) > 20.0 * TOL;
                if !(e.t1 > e.t0) || far(e.v0, e.t0) || far(e.v1, e.t1) {
                    return Err("an edge of the result misses its corners".into());
                }
            }
            (None, [_]) => degenerate[e.v0] += 1,
            _ => {
                if crate::budget::debug_on() {
                    eprintln!("edge used {u:?}: {:?} {}..{} {:?} -> {:?}", e.curve.as_ref().map(std::mem::discriminant), e.t0, e.t1, g.verts[e.v0].p, g.verts[e.v1].p);
                }
                return Err("an edge of the result does not join two faces".into());
            }
        }
    }
    if !g.second_fans().is_empty() {
        return Err("the result touches itself in a point".into());
    }
    // Walls that collapse in one point: the corners round it must still be one fan.
    for (v, _) in degenerate.iter().enumerate().filter(|x| *x.1 > 0) {
        if fans(g, v) != 1 {
            return Err("the result touches itself in a point".into());
        }
    }
    Ok(())
}

/// Fans of face corners at the vertex v; the corners before and after a degenerate edge are one.
fn fans(g: &GBrep, v: usize) -> usize {
    // Corners: (edge end in, edge end out) as nodes joined per edge end.
    let mut corners: Vec<[Option<(usize, bool)>; 2]> = Vec::new();
    for w in g.faces.iter().flat_map(|f| &f.wires) {
        let ends = |k: usize| { let (e, fw) = w[k]; let d = &g.edges[e]; if fw { (d.v0, d.v1) } else { (d.v1, d.v0) } };
        for k in 0..w.len() {
            let n = (k + 1) % w.len();
            if ends(k).1 != v || g.edges[w[k].0].curve.is_none() {
                continue;
            }
            // Skip over the collapsed edges that follow.
            let mut j = n;
            while g.edges[w[j].0].curve.is_none() && j != k {
                j = (j + 1) % w.len();
            }
            corners.push([Some((w[k].0, w[k].1)), Some((w[j].0, !w[j].1))]);
        }
    }
    let n = corners.len();
    let mut seen = vec![false; n];
    let mut count = 0;
    for s in 0..n {
        if seen[s] {
            continue;
        }
        count += 1;
        let mut todo = vec![s];
        seen[s] = true;
        while let Some(c) = todo.pop() {
            for d in 0..n {
                if !seen[d] && corners[c].iter().any(|x| corners[d].contains(x)) {
                    seen[d] = true;
                    todo.push(d);
                }
            }
        }
    }
    count
}

/// Edge tolerances from the distance to their faces.
fn on_faces(g: &mut GBrep, most: f64) -> R<()> {
    let mut on_planes: Vec<Vec<Ax>> = vec![Vec::new(); g.edges.len()];
    for f in &g.faces {
        if let Surface::Plane(ax) = &f.surf {
            f.wires.iter().flatten().for_each(|u| on_planes[u.0].push(*ax));
        }
    }
    for (e, planes) in g.edges.iter_mut().zip(on_planes) {
        let Some(c) = &e.curve else { continue };
        let spans = match c { Curve::Nurbs(n) => n.kn.distinct().0.len(), Curve::Line { .. } => 1, _ => 6 };
        let m = (4 * spans).clamp(5, 400);
        let mut off: f64 = 0.0;
        for k in 0..=m {
            // The ends, and places between that follow no pattern.
            let x = if k < 2 { k as f64 } else { (0.5 + k as f64 * 0.618_033_988_749_894_9).fract() };
            let t = e.t0 + (e.t1 - e.t0) * x;
            let p = c.at(t);
            for ax in &planes {
                off = off.max(dot(sub(p, ax.o), ax.z).abs());
            }
            for (f, a, b) in &e.pcs {
                for pc in std::iter::once(a).chain(b) {
                    let q = pc.at(t);
                    off = off.max(dist(p, g.faces[*f].surf.at(q[0], q[1])));
                }
            }
        }
        if !(off <= most) {
            return Err(format!("an edge of the result lies {off:e} off its face"));
        }
        e.tol = e.tol.max(1.2 * off);
    }
    Ok(())
}

/// The box of a face's parameters, from its parameter curves, and whether it fills the box.
fn domain(g: &GBrep, fi: usize) -> ([f64; 4], bool) {
    let mut b = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
    let mut iso = true;
    for &(e, _) in g.faces[fi].wires.iter().flatten() {
        let ed = &g.edges[e];
        for (_, p, q) in ed.pcs.iter().filter(|x| x.0 == fi) {
            for pc in std::iter::once(p).chain(q) {
                iso &= matches!(pc, PCurve::Line { d, .. } if d[0] == 0.0 || d[1] == 0.0);
                let m = if matches!(pc, PCurve::Line { .. }) { 1 } else { 16 };
                for k in 0..=m {
                    let q = pc.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / m as f64);
                    b = [b[0].min(q[0]), b[1].max(q[0]), b[2].min(q[1]), b[3].max(q[1])];
                }
            }
        }
    }
    (b, iso)
}

/// Where to cut [a, b] for quadrature or sampling: at knots, and at most `step` apart.
fn cuts(a: f64, b: f64, knots: &[f64], step: f64) -> Vec<f64> {
    let e = 1e-9 * (b - a);
    let mut t = vec![a];
    t.extend(knots.iter().copied().filter(|k| *k > a + e && *k < b - e));
    t.push(b);
    let mut out = vec![a];
    for w in t.windows(2) {
        let n = ((w[1] - w[0]) / step).ceil().max(1.0) as usize;
        out.extend((1..=n).map(|i| w[0] + (w[1] - w[0]) * i as f64 / n as f64));
    }
    out
}

fn curve_cuts(c: &Curve, a: f64, b: f64) -> Vec<f64> {
    match c {
        Curve::Line { .. } => vec![a, b],
        Curve::Nurbs(n) => cuts(a, b, &n.kn.distinct().0, f64::INFINITY),
        _ => cuts(a, b, &[], PI / 8.0),
    }
}

fn grid(s: &Surface, b: [f64; 4]) -> (Vec<f64>, Vec<f64>) {
    let round = |a, b| cuts(a, b, &[], PI / 8.0);
    match s {
        Surface::Sphere(..) | Surface::Torus(..) => (round(b[0], b[1]), round(b[2], b[3])),
        Surface::Cyl(..) | Surface::Cone(..) => (round(b[0], b[1]), vec![b[2], b[3]]),
        Surface::Extrusion(c, _) => (curve_cuts(c, b[0], b[1]), vec![b[2], b[3]]),
        Surface::Revolution(c, ..) => (round(b[0], b[1]), curve_cuts(c, b[2], b[3])),
        Surface::Nurbs(n) => (cuts(b[0], b[1], &n.ku.distinct().0, f64::INFINITY), cuts(b[2], b[3], &n.kv.distinct().0, f64::INFINITY)),
        Surface::Plane(_) => (vec![b[0], b[1]], vec![b[2], b[3]]),
    }
}

/// Three times the volume between the face and the point o, signed by the face's outside.
pub(crate) fn flux(g: &GBrep, fi: usize, o: P3) -> f64 {
    let f = &g.faces[fi];
    let sign = if f.rev { -1.0 } else { 1.0 };
    if let Surface::Plane(ax) = &f.surf {
        // Height times area; the area as a boundary integral.
        let h = dot(sub(ax.o, o), ax.z);
        let mut area = 0.0;
        for &(e, fw) in f.wires.iter().flatten() {
            let ed = &g.edges[e];
            let Some(c) = &ed.curve else { continue };
            for w in curve_cuts(c, ed.t0, ed.t1).windows(2) {
                for (x, q) in GAUSS {
                    let (p, d) = c.d1(w[0] + (w[1] - w[0]) * x);
                    let v = 0.5 * dot(cross(sub(p, ax.o), d), ax.z) * q * (w[1] - w[0]);
                    area += if fw { v } else { -v };
                }
            }
        }
        return sign * h * area;
    }
    let dens = |u: f64, v: f64| {
        let (p, a, b) = f.surf.d1(u, v);
        dot(sub(p, o), cross(a, b))
    };
    let (b, iso) = domain(g, fi);
    let mut sum = 0.0;
    if iso {
        let (us, vs) = grid(&f.surf, b);
        for u in us.windows(2) {
            for v in vs.windows(2) {
                for (x, p) in GAUSS {
                    for (y, q) in GAUSS {
                        sum += p * q * (u[1] - u[0]) * (v[1] - v[0]) * dens(u[0] + (u[1] - u[0]) * x, v[0] + (v[1] - v[0]) * y);
                    }
                }
            }
        }
        return sign * sum;
    }
    // Trimmed: the integral over v from the lower bound, then along the boundary (Green).
    for &(e, fw) in f.wires.iter().flatten() {
        let ed = &g.edges[e];
        for (_, p1, p2) in ed.pcs.iter().filter(|x| x.0 == fi) {
            let pc = if fw { p1 } else { p2.as_ref().unwrap_or(p1) };
            let knots = match pc { PCurve::Spline { knots, .. } => knots.to_vec(), _ => Vec::new() };
            let mut ts = cuts(ed.t0, ed.t1, &knots, if matches!(ed.curve, Some(Curve::Line { .. })) { f64::INFINITY } else { PI / 8.0 });
            if let Some(Curve::Nurbs(n)) = &ed.curve {
                ts = cuts(ed.t0, ed.t1, &[knots, n.kn.distinct().0].concat().into_iter().collect::<Vec<_>>(), f64::INFINITY);
                ts.sort_by(f64::total_cmp);
                ts.dedup();
            }
            for w in ts.windows(2) {
                let h = w[1] - w[0];
                for (x, q) in GAUSS {
                    let t = w[0] + h * x;
                    let uv = pc.at(t);
                    let e = 1e-6 * h;
                    let du = (pc.at(t + e)[0] - pc.at(t - e)[0]) / (2.0 * e);
                    let mut inner = 0.0;
                    for (y, r) in GAUSS {
                        inner += r * (uv[1] - b[2]) * dens(uv[0], b[2] + (uv[1] - b[2]) * y);
                    }
                    let v = -inner * du * q * h;
                    sum += if fw { v } else { -v };
                }
            }
        }
    }
    sign * sum
}

/// A spline wall's normal keeps its side: neighbouring samples never face apart, and it vanishes
/// nowhere.
fn no_fold(g: &GBrep, fi: usize) -> R<()> {
    let f = &g.faces[fi];
    let Surface::Nurbs(ns) = &f.surf else { return Ok(()) };
    let (b, _) = domain(g, fi);
    let (us, vs) = grid(&f.surf, b);
    let fine = |c: &[f64], deg: usize| -> Vec<f64> {
        // Short spans of a fitted arc turn little; one long polynomial may swing.
        let m = if c.len() > 5 { 3 } else { 8 * deg };
        let mut v: Vec<f64> = c.windows(2).flat_map(|w| (0..m).map(move |k| w[0] + (w[1] - w[0]) * k as f64 / m as f64)).collect();
        v.push(c[c.len() - 1]);
        v
    };
    let (us, mut vs) = (fine(&us, ns.ku.deg), fine(&vs, ns.kv.deg));
    // Where the wall runs into a point, the normal is looked at just before it.
    let m = vs.len() - 1;
    let shut = |v: f64| (1..=4).all(|k| dist(f.surf.at(us[0], v), f.surf.at(us[us.len() * k / 4 - 1], v)) < TOL);
    if shut(vs[0]) { vs[0] += 1e-2 * (vs[1] - vs[0]) }
    if shut(vs[m]) { vs[m] -= 1e-2 * (vs[m] - vs[m - 1]) }
    let ns: Vec<Vec<P3>> = us.iter().map(|&u| vs.iter().map(|&v| f.surf.normal(u, v)).collect()).collect();
    let most = ns.iter().flatten().map(|n| len(*n)).fold(0.0, f64::max);
    for (i, r) in ns.iter().enumerate() {
        for (j, n) in r.iter().enumerate() {
            let bad = |m: P3| dot(*n, m) <= 0.3 * len(*n) * len(m);
            if !(len(*n) > 1e-5 * most) || (j > 0 && bad(r[j - 1])) || (i > 0 && bad(ns[i - 1][j])) {
                return Err("a wall of the result folds".into());
            }
        }
    }
    Ok(())
}

/// Whether two triangles of the solid's mesh cross.
fn crosses(g: &GBrep, defl: f64, ang: f64) -> R<bool> {
    // Short triangles: a wall of lines between skew edges is curved, though straight both ways.
    let (lo, hi) = extent(g);
    let m = crate::tess::tessellate_labeled(g, defl, ang, 40.0 * ang * dist(lo, hi) / 256.0, None)?;
    let nt = m.idx.len() / 3;
    let tri = |t: usize| [0, 1, 2].map(|k| m.pos[m.idx[3 * t + k] as usize]);
    let boxes: Vec<(P3, P3)> = (0..nt)
        .map(|t| {
            let q = tri(t);
            ([0, 1, 2].map(|k| q[0][k].min(q[1][k]).min(q[2][k])), [0, 1, 2].map(|k| q[0][k].max(q[1][k]).max(q[2][k])))
        })
        .collect();
    let (a, b) = extent(g);
    let eps = 1e-9 * dist(a, b);
    let tree = Bvh::new(&boxes, |_| true);
    let mut cand: Vec<u32> = Vec::new();
    // Walls that part slowly from a common edge cross as triangles though they do not. All of one on one side of
    // the other's whole surface settles it, by points that are on the faces themselves.
    let mut beside: std::collections::HashMap<(u32, u32), bool> = Default::default();
    let mut one_sided = |x: u32, y: u32| {
        *beside.entry((x, y)).or_insert_with(|| {
            let (p, s) = (&g.faces[x as usize].surf, &g.faces[y as usize].surf);
            let mut seen = [false; 2];
            for t in (0..nt).filter(|&t| m.tri_face[t] == x) {
                let q = m.tri_uv[t];
                let c = p.at((q[0][0] + q[1][0] + q[2][0]) / 3.0, (q[0][1] + q[1][1] + q[2][1]) / 3.0);
                for v in tri(t).into_iter().chain([c]) {
                    let Some(d) = crate::gxsect::implicit(s, v) else { return false };
                    if d.abs() > eps {
                        seen[(d > 0.0) as usize] = true;
                    }
                }
            }
            seen[0] != seen[1]
        })
    };
    for t in 0..nt {
        cand.clear();
        tree.query(boxes[t].0, boxes[t].1, &mut cand);
        let q = tri(t);
        for &s in cand.iter().filter(|&&s| (s as usize) < t) {
            let r = tri(s as usize);
            if q.iter().any(|p| r.contains(p)) {
                continue;
            }
            if cross_properly(&q, &r, eps) {
                let (x, y) = (m.tri_face[t], m.tri_face[s as usize]);
                if x != y && (one_sided(x, y) || one_sided(y, x)) {
                    continue;
                }
                if crate::budget::debug_on() {
                    let far = |x: u32, y: u32| (0..nt).filter(|&t| m.tri_face[t] == x).flat_map(tri).filter_map(|v| crate::gxsect::implicit(&g.faces[y as usize].surf, v)).fold((f64::INFINITY, f64::NEG_INFINITY), |b, d| (b.0.min(d), b.1.max(d)));
                    eprintln!("faces {x} and {y} cross: {:e} apart, {:?} and {:?} from each other", eps, far(x, y), far(y, x));
                }
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Each has corners strictly on both sides of the other's plane, and their stretches of the common
/// line overlap.
fn cross_properly(a: &[P3; 3], b: &[P3; 3], eps: f64) -> bool {
    let normal = |t: &[P3; 3]| cross(sub(t[1], t[0]), sub(t[2], t[0]));
    let (na, nb) = (normal(a), normal(b));
    let (la, lb) = (len(na), len(nb));
    if la == 0.0 || lb == 0.0 {
        return false;
    }
    let db = [0, 1, 2].map(|k| dot(na, sub(b[k], a[0])) / la);
    let da = [0, 1, 2].map(|k| dot(nb, sub(a[k], b[0])) / lb);
    let two = |d: &[f64; 3]| d.iter().any(|&x| x > eps) && d.iter().any(|&x| x < -eps);
    if !two(&da) || !two(&db) {
        return false;
    }
    let l = cross(na, nb);
    if !(len(l) > 0.0) {
        return false;
    }
    let l = unit(l);
    let stretch = |t: &[P3; 3], d: &[f64; 3]| {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for i in 0..3 {
            let j = (i + 1) % 3;
            if (d[i] > 0.0) != (d[j] > 0.0) {
                let x = dot(l, madd(t[i], sub(t[j], t[i]), d[i] / (d[i] - d[j])));
                lo = lo.min(x);
                hi = hi.max(x);
            }
        }
        (lo, hi)
    };
    let ((a0, a1), (b0, b1)) = (stretch(a, &da), stretch(b, &db));
    a0.max(b0) < a1.min(b1) - eps
}
