//! Points in which two surfaces touch. Where their second forms differ in sign over the directions
//! two branches of the intersection cross there (a round and its mirror image, equal tubes); where
//! not, they have only the point in common.

use super::*;
use crate::gbool::solve4;

pub(super) struct Node {
    pub p: P3,
    pub ua: P2,
    pub ub: P2,
    /// Directions in which branches leave, and whether each has been followed.
    pub rays: Vec<(P3, bool)>,
}

/// Within this distance of a node, in sizes of the solid, its branches are all there is.
pub(super) const REACH: f64 = 4e-3;

/// How far apart surfaces that touch may be.
const GAP: f64 = 1e-7;

fn unit_normal(s: &Surface, q: P2) -> P3 {
    unit(s.normal(q[0], q[1]))
}

/// The point near the parameters in which the surfaces have the same tangent plane.
pub(super) fn node(sa: &Surface, sb: &Surface, qa: P2, qb: P2, scale: f64) -> Option<Node> {
    let f = |x: [f64; 4]| {
        let (pa, au, av) = sa.d1(x[0], x[1]);
        let pb = sb.at(x[2], x[3]);
        let nb = unit_normal(sb, [x[2], x[3]]);
        let (au, av, r) = (unit(au), unit(av), mul(sub(pa, pb), 1.0 / scale));
        [dot(r, au), dot(r, av), dot(nb, au), dot(nb, av)]
    };
    let mut x = [qa[0], qa[1], qb[0], qb[1]];
    let size = |x: [f64; 4]| {
        let (_, au, av) = sa.d1(x[0], x[1]);
        let (_, bu, bv) = sb.d1(x[2], x[3]);
        [len(au), len(av), len(bu), len(bv)]
    };
    let start = (sa.at(qa[0], qa[1]), sb.at(qb[0], qb[1]));
    let mut done = false;
    for _ in 0..25 {
        let w = size(x);
        if w.iter().any(|w| !(*w > 1e-9 * scale)) {
            return None;
        }
        let r = f(x);
        let mut m = [[0.0; 4]; 4];
        for k in 0..4 {
            let h = 1e-5 * scale / w[k];
            let (mut a, mut b) = (x, x);
            a[k] -= h;
            b[k] += h;
            let (fa, fb) = (f(a), f(b));
            for i in 0..4 {
                m[i][k] = (fb[i] - fa[i]) / (2.0 * h);
            }
        }
        let d = solve4(m, r.map(|v| -v))?;
        // No farther at once than a part of the solid.
        let far = (0..4).map(|k| (d[k] * w[k]).abs()).fold(0.0, f64::max);
        let k = (0.1 * scale / far).min(1.0);
        for i in 0..4 {
            x[i] += k * d[i];
        }
        if far < 1e-11 * scale {
            done = true;
            break;
        }
    }
    let (ua, ub) = ([x[0], x[1]], [x[2], x[3]]);
    let (pa, pb) = (sa.at(ua[0], ua[1]), sb.at(ub[0], ub[1]));
    if !done || dist(pa, pb) > GAP || dist(pa, start.0) > 0.1 * scale || dist(pb, start.1) > 0.1 * scale {
        return None;
    }
    let p = mul(add(pa, pb), 0.5);
    let rays = rays(sa, sb, ua, ub, scale)?;
    Some(Node { p, ua, ub, rays: rays.into_iter().map(|d| (d, false)).collect() })
}

/// The directions in which the surfaces bend alike from a point where they touch. None where they
/// do so (nearly) along one direction only.
fn rays(sa: &Surface, sb: &Surface, ua: P2, ub: P2, scale: f64) -> Option<Vec<P3>> {
    let n = unit_normal(sa, ua);
    let x = unit(sa.d1(ua[0], ua[1]).1);
    let e = [x, cross(n, x)];
    let h = 1e-4 * scale;
    let form = |s: &Surface, q: P2| {
        let k = dot(unit_normal(s, q), n).signum();
        let row = |i: usize| {
            let d = duv(s, q, e[i]);
            let m = |k: f64| unit_normal(s, [q[0] + k * d[0] * h, q[1] + k * d[1] * h]);
            let dn = mul(sub(m(1.0), m(-1.0)), k / (2.0 * h));
            [-dot(dn, e[0]), -dot(dn, e[1])]
        };
        [row(0), row(1)]
    };
    let (fa, fb) = (form(sa, ua), form(sb, ub));
    let (a, b, c) = (fa[0][0] - fb[0][0], 0.5 * (fa[0][1] + fa[1][0] - fb[0][1] - fb[1][0]), fa[1][1] - fb[1][1]);
    let det = b * b - a * c;
    let norm = a * a + 2.0 * b * b + c * c;
    if !(norm.sqrt() * scale > 1e-2) || det.abs() < 1e-3 * norm {
        return None;
    }
    if det < 0.0 {
        return Some(Vec::new());
    }
    // a c² + 2 b c s + c s² = 0: about the form's own axis.
    let mid = 0.5 * (2.0 * b).atan2(a - c);
    let half = 0.5 * (-(a + c) / ((a - c).hypot(2.0 * b))).clamp(-1.0, 1.0).acos();
    let dirs = [mid + half, mid - half].map(|t| add(mul(e[0], t.cos()), mul(e[1], t.sin())));
    Some(dirs.iter().flat_map(|d| [*d, mul(*d, -1.0)]).collect())
}

/// The next parameter values of a point on a surface, near the last ones.
fn on(s: &Surface, p: P3, hint: P2) -> P2 {
    s.invert(p, Some(hint))
}

type Pt = (P3, P2, P2);

/// The branch leaving node i along its ray k: its points from the node, and the point from which to
/// follow it on.
pub(super) fn leave(sa: &Surface, sb: &Surface, n: &Node, k: usize, scale: f64) -> Option<Vec<Pt>> {
    let d = n.rays[k].0;
    let r = 0.5 * REACH * scale;
    let (da, db) = (duv(sa, n.ua, d), duv(sb, n.ub, d));
    let mut out = vec![(n.p, n.ua, n.ub)];
    for x in [0.125, 0.25, 0.5, 1.0] {
        let g = add(n.p, mul(d, r * x));
        let at = |q: P2, d: P2| [q[0] + d[0] * r * x, q[1] + d[1] * r * x];
        let (qa, qb, q) = surf_surf(sa, sb, at(n.ua, da), at(n.ub, db), g, d, scale)?;
        if dist(q, g) > 0.3 * r * x {
            return None;
        }
        out.push((q, qa, qb));
    }
    Some(out)
}

/// The node a branch at x, going on along t, is about to run into: with its ray there.
pub(super) fn ahead(nodes: &[Node], p: P3, t: P3, scale: f64) -> Option<(usize, usize)> {
    let (i, d) = nodes.iter().enumerate().map(|(i, n)| (i, dist(n.p, p))).min_by(|a, b| a.1.total_cmp(&b.1))?;
    if d > REACH * scale || dot(sub(nodes[i].p, p), t) < 0.95 * d {
        return None;
    }
    let k = nodes[i].rays.iter().position(|r| dot(r.0, t) < -0.95)?;
    Some((i, k))
}

/// The last points of a branch, from x into the node.
pub(super) fn arrive(sa: &Surface, sb: &Surface, n: &Node, x: Pt, scale: f64) -> Option<Vec<Pt>> {
    let mut out = Vec::new();
    let (p, mut ua, mut ub) = x;
    for k in [0.5, 0.25, 0.125] {
        let g = add(n.p, mul(sub(p, n.p), k));
        let (qa, qb) = (on(sa, g, ua), on(sb, g, ub));
        let (qa, qb, q) = surf_surf(sa, sb, qa, qb, g, unit(sub(p, n.p)), scale)?;
        if dist(q, g) > 0.3 * dist(g, n.p) {
            return None;
        }
        (ua, ub) = (qa, qb);
        out.push((q, qa, qb));
    }
    out.push((n.p, on(sa, n.p, ua), on(sb, n.p, ub)));
    Some(out)
}
