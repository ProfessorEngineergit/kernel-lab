//! How two solids stand to each other: apart, touching, or one in the other. The nearest places
//! are found on meshes and then settled on the exact surfaces and edges.

use crate::bvh::Bvh;
use crate::gbool::{boolean, BoolOp};
use crate::gbrep::*;
use crate::geom::*;
use crate::gextent::bounds;
use crate::gxsect::{FaceDomain, RayClass};
use crate::tess::Mesh;

type R<T> = Result<T, String>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Contact {
    Apart,
    Touching,
    Overlapping,
}

/// Solids no farther apart than `tol` touch; they overlap where they share a volume above it.
pub fn contact(a: &GBrep, b: &GBrep, tol: f64) -> R<Contact> {
    let (x, y) = (bounds(a), bounds(b));
    if x.gap(&y) > tol {
        return Ok(Contact::Apart);
    }
    if let Ok(g) = boolean(a, b, BoolOp::Common) {
        if g.faces.is_empty() {
            return Ok(if distance(a, b, tol)? > tol { Contact::Apart } else { Contact::Touching });
        }
        if let Some(p) = crate::gmass::props(&g) {
            if p.volume > tol {
                return Ok(Contact::Overlapping);
            }
        }
    }
    if distance(a, b, tol)? > tol {
        // Apart, or one wholly within the other.
        let (sx, sy) = (dist(x.lo, x.hi), dist(y.lo, y.hi));
        let holds = |g: &GBrep, s: f64, h: &GBrep| RayClass::new(g, s).is_some_and(|r| h.verts.iter().find_map(|v| r.inside(v.p)) == Some(true));
        return Ok(if holds(a, sx, b) || holds(b, sy, a) { Contact::Overlapping } else { Contact::Apart });
    }
    // They meet and no common solid could be made: one is in the other if places well inside its
    // boundary are.
    let deep = |g: &GBrep, h: &GBrep, s: f64| -> R<bool> {
        let r = RayClass::new(g, s).ok_or("the contact of these solids cannot be told")?;
        let m = crate::tess::tessellate(h, 1e-2 * s, 0.4)?;
        Ok(m.idx.chunks(3).any(|t| {
            let p = mul(add(add(m.pos[t[0] as usize], m.pos[t[1] as usize]), m.pos[t[2] as usize]), 1.0 / 3.0);
            r.inside(p) == Some(true) && surface_gap(g, p) > 1e-4 * s
        }))
    };
    Ok(if deep(a, b, dist(x.lo, x.hi))? || deep(b, a, dist(y.lo, y.hi))? { Contact::Overlapping } else { Contact::Touching })
}

/// How far p is from the solid's boundary.
fn surface_gap(g: &GBrep, p: P3) -> f64 {
    let s = Side::new(g);
    (0..g.faces.len()).map(|f| dist(p, s.nearest(f, p).0)).fold(f64::INFINITY, f64::min)
}

/// One of the solids, its faces ready for nearest points.
struct Side<'a> {
    g: &'a GBrep,
    doms: Vec<std::cell::OnceCell<Option<FaceDomain<'a>>>>,
    scale: f64,
}

impl<'a> Side<'a> {
    fn new(g: &'a GBrep) -> Side<'a> {
        let (lo, hi) = crate::gprim::bbox(g);
        Side { g, doms: (0..g.faces.len()).map(|_| Default::default()).collect(), scale: dist(lo, hi) }
    }
    /// The nearest point of face f, and the edge and its parameter where it lies on one.
    fn nearest(&self, f: usize, p: P3) -> (P3, Option<(usize, f64)>) {
        let s = &self.g.faces[f].surf;
        let uv = s.invert(p, None);
        let q = s.at(uv[0], uv[1]);
        let dom = self.doms[f].get_or_init(|| FaceDomain::new(self.g, f, self.scale));
        if dom.as_ref().and_then(|d| d.holds(q)).is_some_and(|x| x.0) {
            return (q, None);
        }
        let mut best = (f64::INFINITY, q, None);
        for &(e, _) in self.g.faces[f].wires.iter().flatten() {
            let ed = &self.g.edges[e];
            let (q, t) = match &ed.curve {
                Some(c) => on_curve(c, ed.t0, ed.t1, p),
                None => (self.g.verts[ed.v0].p, ed.t0),
            };
            if dist(p, q) < best.0 {
                best = (dist(p, q), q, Some((e, t)));
            }
        }
        (best.1, best.2)
    }
}

/// The nearest point of a piece of a curve.
fn on_curve(c: &Curve, t0: f64, t1: f64, p: P3) -> (P3, f64) {
    if let Curve::Line { p: o, d } = c {
        let t = dot(sub(p, *o), *d).clamp(t0.min(t1), t0.max(t1));
        return (c.at(t), t);
    }
    const N: usize = 32;
    let at = |k: f64| t0 + (t1 - t0) * k / N as f64;
    let k = (0..=N).min_by(|&i, &j| dist(p, c.at(at(i as f64))).total_cmp(&dist(p, c.at(at(j as f64))))).unwrap() as f64;
    let t = least(&|t| dist(p, c.at(t)), at((k - 1.0).max(0.0)), at((k + 1.0).min(N as f64)));
    (c.at(t), t)
}

/// Where f is least between a and b (one valley).
fn least(f: &dyn Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    const G: f64 = 0.618_033_988_749_894_9;
    let (mut x, mut y) = (b - G * (b - a), a + G * (b - a));
    let (mut fx, mut fy) = (f(x), f(y));
    let w = (b - a).abs();
    while (b - a).abs() > 1e-12 * w.max(1e-300) && (b - a).abs() > 1e-15 {
        if fx <= fy {
            (b, y, fy) = (y, x, fx);
            x = b - G * (b - a);
            fx = f(x);
        } else {
            (a, x, fx) = (x, y, fy);
            y = a + G * (b - a);
            fy = f(y);
        }
    }
    0.5 * (a + b)
}

fn corners(m: &Mesh, t: usize) -> [P3; 3] {
    std::array::from_fn(|k| m.pos[m.idx[3 * t + k] as usize])
}

/// The least distance between two solids' boundaries. Below `enough` it is not looked at closer.
pub fn distance(a: &GBrep, b: &GBrep, enough: f64) -> R<f64> {
    let (sa, sb) = (Side::new(a), Side::new(b));
    let mesh = |g: &GBrep, s: f64| crate::tess::tessellate_labeled(g, 1e-3 * s, 0.25, f64::INFINITY, None);
    let (ma, mb) = (mesh(a, sa.scale)?, mesh(b, sb.scale)?);
    let slack = 2e-3 * (sa.scale + sb.scale);
    let boxed = |m: &Mesh| -> Vec<(P3, P3)> {
        (0..m.tri_face.len()).map(|t| { let p = corners(m, t); (std::array::from_fn(|k| p[0][k].min(p[1][k]).min(p[2][k])), std::array::from_fn(|k| p[0][k].max(p[1][k]).max(p[2][k]))) }).collect()
    };
    let (ba, bb) = (boxed(&ma), boxed(&mb));
    let tree = Bvh::new(&bb, |_| true);
    // The least distance on the meshes, and per pair of faces the nearest places.
    let mut ub = ma.pos.first().zip(mb.pos.first()).map_or(f64::INFINITY, |(p, q)| dist(*p, *q));
    let mut pairs: std::collections::BTreeMap<(u32, u32), (f64, P3, P3)> = Default::default();
    let mut hits = Vec::new();
    for t in 0..ba.len() {
        let r = ub + slack;
        hits.clear();
        tree.query(ba[t].0.map(|x| x - r), ba[t].1.map(|x| x + r), &mut hits);
        let p = corners(&ma, t);
        for &h in &hits {
            let bx = &bb[h as usize];
            let gap = len(std::array::from_fn(|k| (ba[t].0[k] - bx.1[k]).max(bx.0[k] - ba[t].1[k]).max(0.0)));
            if gap > ub + slack {
                continue;
            }
            let (d, x, y) = triangles(&p, &corners(&mb, h as usize));
            ub = ub.min(d);
            if d <= ub + slack {
                let e = pairs.entry((ma.tri_face[t], mb.tri_face[h as usize])).or_insert((f64::INFINITY, x, y));
                if d < e.0 {
                    *e = (d, x, y);
                }
            }
        }
    }
    let mut near: Vec<_> = pairs.into_iter().filter(|x| x.1.0 <= ub + slack).collect();
    near.sort_by(|x, y| x.1.0.total_cmp(&y.1.0));
    let mut best = f64::INFINITY;
    for ((fa, fb), (_, x, y)) in near {
        best = best.min(settle(&sa, fa as usize, &sb, fb as usize, x, y, enough));
        if best <= enough {
            break;
        }
    }
    Ok(best)
}

/// The distance of two faces near places x and y.
fn settle<'a>(a: &Side<'a>, fa: usize, b: &Side<'a>, fb: usize, x: P3, y: P3, enough: f64) -> f64 {
    let (mut p, mut q) = (a.nearest(fa, x), b.nearest(fb, y));
    let mut best = f64::INFINITY;
    for _ in 0..40 {
        q = b.nearest(fb, p.0);
        p = a.nearest(fa, q.0);
        let d = dist(p.0, q.0);
        if d <= enough {
            return d;
        }
        if d > best * (1.0 - 1e-6) {
            best = best.min(d);
            break;
        }
        best = best.min(d);
    }
    // Along an edge, the other solid's nearest point following.
    for ((s, on), (o, f)) in [((a, p.1), (b, fb)), ((b, q.1), (a, fa))] {
        let Some((e, t)) = on else { continue };
        let ed = &s.g.edges[e];
        let Some(c) = &ed.curve else { continue };
        let h = 0.1 * (ed.t1 - ed.t0);
        let gap = |t: f64| dist(c.at(t), o.nearest(f, c.at(t)).0);
        best = best.min(gap(least(&gap, (t - h).max(ed.t0), (t + h).min(ed.t1))));
    }
    if p.1.is_none() && q.1.is_none() {
        // Between two surfaces: where their normals are one line.
        if let Some((x, y)) = facing(&a.g.faces[fa].surf, &b.g.faces[fb].surf, p.0, q.0) {
            let (x, y) = (a.nearest(fa, x).0, b.nearest(fb, y).0);
            best = best.min(dist(x, y));
        }
    }
    best
}

/// Places on two surfaces whose connection is square to both, near p and q.
fn facing(s: &Surface, t: &Surface, p: P3, q: P3) -> Option<(P3, P3)> {
    let (a, b) = (s.invert(p, None), t.invert(q, None));
    let mut x = [a[0], a[1], b[0], b[1]];
    let eqs = |x: &[f64; 4]| -> [f64; 4] {
        let (p, u, v) = s.d1(x[0], x[1]);
        let (q, w, z) = t.d1(x[2], x[3]);
        let n = unit(cross(u, v));
        let d = sub(q, p);
        [dot(d, unit(u)), dot(d, unit(v)), dot(n, unit(w)), dot(n, unit(z))]
    };
    for _ in 0..30 {
        let f = eqs(&x);
        let mut j = [[0.0; 4]; 4];
        for k in 0..4 {
            let mut y = x;
            let h = 1e-6 * x[k].abs().max(1.0);
            y[k] += h;
            let g = eqs(&y);
            (0..4).for_each(|i| j[i][k] = (g[i] - f[i]) / h);
        }
        // Damped: along a common ruling every place is as good.
        let mut m = [[0.0; 5]; 4];
        for r in 0..4 {
            for c in 0..4 {
                m[r][c] = (0..4).map(|i| j[i][r] * j[i][c]).sum();
            }
            m[r][4] = -(0..4).map(|i| j[i][r] * f[i]).sum::<f64>();
        }
        let tr = (0..4).map(|i| m[i][i]).fold(0.0, f64::max);
        (0..4).for_each(|i| m[i][i] += 1e-10 * tr + 1e-300);
        for c in 0..4 {
            let r = (c..4).max_by(|&i, &j| m[i][c].abs().total_cmp(&m[j][c].abs()))?;
            m.swap(c, r);
            if m[c][c] == 0.0 {
                return None;
            }
            for r in (0..4).filter(|&r| r != c) {
                let k = m[r][c] / m[c][c];
                (c..5).for_each(|i| m[r][i] -= k * m[c][i]);
            }
        }
        let step: [f64; 4] = std::array::from_fn(|i| m[i][4] / m[i][i]);
        (0..4).for_each(|i| x[i] += step[i]);
        if !x.iter().all(|v| v.is_finite()) {
            return None;
        }
        if step.iter().zip(&x).all(|(s, v)| s.abs() < 1e-13 * v.abs().max(1.0)) {
            break;
        }
    }
    Some((s.at(x[0], x[1]), t.at(x[2], x[3])))
}

/// The nearest places of two segments.
fn segments(a: P3, b: P3, c: P3, d: P3) -> (P3, P3) {
    let (u, v, w) = (sub(b, a), sub(d, c), sub(a, c));
    let (uu, vv, uv, uw, vw) = (dot(u, u), dot(v, v), dot(u, v), dot(u, w), dot(v, w));
    let den = uu * vv - uv * uv;
    let mut s = if den > 1e-14 * uu * vv { ((uv * vw - vv * uw) / den).clamp(0.0, 1.0) } else { 0.0 };
    let t = if vv > 0.0 { ((uv * s + vw) / vv).clamp(0.0, 1.0) } else { 0.0 };
    if uu > 0.0 {
        s = ((uv * t - uw) / uu).clamp(0.0, 1.0);
    }
    (madd(a, u, s), madd(c, v, t))
}

/// Distance and nearest places of two triangles (0 where they cross).
fn triangles(p: &[P3; 3], q: &[P3; 3]) -> (f64, P3, P3) {
    let mut best = (f64::INFINITY, p[0], q[0]);
    let mut put = |x: P3, y: P3| {
        let d = dist(x, y);
        if d < best.0 {
            best = (d, x, y);
        }
    };
    for i in 0..3 {
        for j in 0..3 {
            let (x, y) = segments(p[i], p[(i + 1) % 3], q[j], q[(j + 1) % 3]);
            put(x, y);
        }
    }
    for (a, b, flip) in [(p, q, false), (q, p, true)] {
        let n = cross(sub(b[1], b[0]), sub(b[2], b[0]));
        let nn = dot(n, n);
        if nn == 0.0 {
            continue;
        }
        let over = |x: P3| (0..3).all(|k| dot(cross(sub(b[(k + 1) % 3], b[k]), sub(x, b[k])), n) >= 0.0);
        let h = [0, 1, 2].map(|k| dot(sub(a[k], b[0]), n));
        for k in 0..3 {
            let foot = madd(a[k], n, -h[k] / nn);
            if over(foot) {
                if flip { put(foot, a[k]) } else { put(a[k], foot) }
            }
            let l = (k + 1) % 3;
            if h[k] * h[l] < 0.0 {
                let x = madd(a[k], sub(a[l], a[k]), h[k] / (h[k] - h[l]));
                if over(x) {
                    put(x, x);
                }
            }
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gprim::*;

    #[test]
    fn stands_to_another() {
        let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
        let block = box_brep([-10.0, -10.0, -5.0], x, y, z, [20.0, 20.0, 5.0]);
        let at = |h: f64| sphere_brep([1.3, 0.7, h], z, x, 3.0);
        let rod = |c: P3, r: f64| cylinder_brep(c, x, y, r, 4.0);
        let is = |g: &GBrep, w: Contact| assert_eq!(contact(&block, g, 1e-6).unwrap(), w);
        is(&at(3.0), Contact::Touching);
        is(&at(3.00001), Contact::Apart);
        is(&at(2.9), Contact::Overlapping);
        is(&rod([0.0, 0.0, 2.0], 2.0), Contact::Touching);
        is(&rod([0.0, 0.0, 2.1], 2.0), Contact::Apart);
        is(&box_brep([10.0, 3.0, -2.0], x, y, z, [1.0; 3]), Contact::Touching);
        is(&box_brep([0.0, 0.0, -2.0], x, y, z, [1.0; 3]), Contact::Overlapping);
        let d = distance(&at(20.0), &sphere_brep([4.3, 4.7, 20.0], z, x, 1.0), 0.0).unwrap();
        assert!((d - 1.0).abs() < 1e-9, "{d}");
    }
}
