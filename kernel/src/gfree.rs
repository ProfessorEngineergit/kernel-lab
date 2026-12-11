//! Intersection of two parametric (freeform) surfaces over parameter boxes.
//!
//! Neither surface has an implicit function, so the curves are found by enclosure: each
//! parameter box is a set of points within a known distance of its centre's image (the
//! surface's speed bounded from its poles, `local_speed`), and two boxes whose spheres are
//! apart hold no common point. Pairs of boxes are split until small; every remaining pair is a
//! place where the surfaces may meet, and Newton's method from its centres finds a point there.
//! From each point found the curve is traced both ways (predictor along the tangent, Newton on
//! the plane across it) until it leaves either box or closes; points on a traced curve are not
//! traced again. Refused (None) where the surfaces come near tangency, where two branches come
//! close, where a small pair holds no point although its spheres overlap deeply, or where the
//! work would grow too large.

use crate::gbool::{duv, surf_surf, xtangent};
use crate::geom::*;
use crate::gxsect::{dbg, Comp};

/// Bounds of |S_u| and |S_v| over the box b: for a spline, from the hodograph poles of the
/// knot spans the box touches (convex hull of the derivative), else the surface's own bounds.
fn local_speed(s: &Surface, b: [f64; 4]) -> Option<[f64; 2]> {
    let Surface::Nurbs(n) = s else {
        return crate::gxsect::param_speed_bounds_hi(s, b);
    };
    let (nu, nv) = (n.ku.n(), n.kv.n());
    if nu * nv != n.pw.len() {
        return None;
    }
    let span = |k: &Knots, t: f64| -> usize {
        let (p, last) = (k.deg, k.n() - 1);
        let t = t.clamp(k.k[p], k.k[last + 1]);
        let mut s = p;
        while s < last && k.k[s + 1] <= t {
            s += 1;
        }
        s
    };
    let (pu, pv) = (n.ku.deg, n.kv.deg);
    let (iu0, iu1) = (span(&n.ku, b[0]).saturating_sub(pu), span(&n.ku, b[2]));
    let (jv0, jv1) = (span(&n.kv, b[1]).saturating_sub(pv), span(&n.kv, b[3]));
    let mut c = [0.0; 3];
    let mut wmin = f64::INFINITY;
    let mut cnt = 0.0;
    for i in iu0..=iu1 {
        for j in jv0..=jv1 {
            let h = n.pw[i * nv + j];
            if !(h[3] > 0.0) {
                return None;
            }
            wmin = wmin.min(h[3]);
            for k in 0..3 {
                c[k] += h[k] / h[3];
            }
            cnt += 1.0;
        }
    }
    c = [c[0] / cnt, c[1] / cnt, c[2] / cnt];
    let mut rr = 0.0f64;
    for i in iu0..=iu1 {
        for j in jv0..=jv1 {
            let h = n.pw[i * nv + j];
            rr = rr.max(dist([h[0] / h[3], h[1] / h[3], h[2] / h[3]], c));
        }
    }
    // Hodograph poles along one direction: (p / (k[i+p+1] - k[i+1])) (P[i+1] - P[i]).
    let dir = |u: bool| -> f64 {
        let (k, p) = if u { (&n.ku.k, pu) } else { (&n.kv.k, pv) };
        if p == 0 {
            return 0.0;
        }
        let (mut hx, mut hw) = (0.0f64, 0.0f64);
        let (a0, a1, b0, b1) = if u { (iu0, iu1, jv0, jv1) } else { (jv0, jv1, iu0, iu1) };
        for a in a0..a1 {
            let den = k[a + p + 1] - k[a + 1];
            if den <= 0.0 {
                continue;
            }
            let f = p as f64 / den;
            for o in b0..=b1 {
                let (x, y) = if u { (n.pw[a * nv + o], n.pw[(a + 1) * nv + o]) } else { (n.pw[o * nv + a], n.pw[o * nv + a + 1]) };
                let d = [(y[0] - x[0]) * f, (y[1] - x[1]) * f, (y[2] - x[2]) * f, (y[3] - x[3]) * f];
                hx = hx.max(len([d[0] - c[0] * d[3], d[1] - c[1] * d[3], d[2] - c[2] * d[3]]));
                hw = hw.max(d[3].abs());
            }
        }
        (hx + rr * hw) / wmin
    };
    Some([dir(true), dir(false)])
}

#[derive(Clone, Copy)]
struct Cell {
    b: [f64; 4],
    c: P3,
    r: f64,
}

/// A surface with its speed bounds: per knot-span box for a spline, else once over the whole
/// box (valid for every box inside it).
struct Enc<'a> {
    s: &'a Surface,
    glob: Option<[f64; 2]>,
}

impl<'a> Enc<'a> {
    fn new(s: &'a Surface, outer: [f64; 4]) -> Option<Enc<'a>> {
        let glob = if matches!(s, Surface::Nurbs(_)) { None } else { Some(local_speed(s, outer)?) };
        Some(Enc { s, glob })
    }

    fn cell(&self, b: [f64; 4]) -> Option<Cell> {
        let hi = match self.glob {
            Some(g) => g,
            None => local_speed(self.s, b)?,
        };
        let (uc, vc) = (0.5 * (b[0] + b[2]), 0.5 * (b[1] + b[3]));
        Some(Cell { b, c: self.s.at(uc, vc), r: 0.5 * (hi[0] * (b[2] - b[0]) + hi[1] * (b[3] - b[1])) })
    }

    fn split(&self, x: &Cell) -> Option<[Cell; 4]> {
        let b = x.b;
        let (um, vm) = (0.5 * (b[0] + b[2]), 0.5 * (b[1] + b[3]));
        Some([self.cell([b[0], b[1], um, vm])?, self.cell([um, b[1], b[2], vm])?, self.cell([b[0], vm, um, b[3]])?, self.cell([um, vm, b[2], b[3]])?])
    }
}

/// Balls covering a parametric surface over a box: a lower bound of the distance from any point
/// to that part of the surface (each ball holds the surface over its cell).
pub(crate) struct Hull {
    cells: Vec<Cell>,
}

impl Hull {
    pub(crate) fn new(s: &Surface, b: [f64; 4], scale: f64) -> Option<Hull> {
        let e = Enc::new(s, b)?;
        let mut cells = vec![e.cell(b)?];
        // Split the largest ball until 256 balls or all below a hundredth of the scale.
        while cells.len() < 256 {
            let (k, r) = cells.iter().enumerate().fold((0, 0.0), |m, (i, c)| if c.r > m.1 { (i, c.r) } else { m });
            if r <= 1e-2 * scale {
                break;
            }
            let x = cells.swap_remove(k);
            cells.extend(e.split(&x)?);
        }
        Some(Hull { cells })
    }

    /// Whether every ball lies on one side of the zero set of the distance-like f, clear of it.
    pub(crate) fn one_side(&self, f: impl Fn(P3) -> f64, tol: f64) -> bool {
        let mut sign = 0.0;
        for c in &self.cells {
            let v = f(c.c);
            if v.abs() <= c.r + tol || (sign != 0.0 && v.signum() != sign) {
                return false;
            }
            sign = v.signum();
        }
        true
    }

    /// No point of the covered surface is nearer p than this.
    pub(crate) fn dist_lb(&self, p: P3) -> f64 {
        self.cells.iter().map(|c| dist(p, c.c) - c.r).fold(f64::INFINITY, f64::min)
    }
}

fn inside(b: [f64; 4], q: P2, pad: [f64; 2]) -> bool {
    q[0] >= b[0] - pad[0] && q[0] <= b[2] + pad[0] && q[1] >= b[1] - pad[1] && q[1] <= b[3] + pad[1]
}

/// A common point of sa and sb from the parameters qa, qb: Newton on the plane through their
/// midpoint across the curve's tangent there (the normals' cross product).
fn seed(sa: &Surface, sb: &Surface, qa: P2, qb: P2, scale: f64) -> Option<(P2, P2, P3)> {
    let (pa, pb) = (sa.at(qa[0], qa[1]), sb.at(qb[0], qb[1]));
    let (na, nb) = (sa.normal(qa[0], qa[1]), sb.normal(qb[0], qb[1]));
    let t = cross(na, nb);
    if len(t) < 1e-9 * len(na) * len(nb) {
        return None;
    }
    surf_surf(sa, sb, qa, qb, mul(add(pa, pb), 0.5), unit(t), scale)
}

/// The traced curve from x (p, ua, ub) one way (sign of the tangent): points until one leaves
/// its box (that point included) or the curve returns to `close` (closed: true).
#[allow(clippy::too_many_arguments)]
fn trace(sa: &Surface, sb: &Surface, ba: [f64; 4], bb: [f64; 4], x: (P3, P2, P2), sign: f64, hmax: f64, close: Option<P3>, scale: f64) -> Result<(Vec<(P3, P2, P2)>, bool), &'static str> {
    let mut out = vec![x];
    let mut h = hmax;
    let mut t = xtangent(sa, sb, x.1, x.2).ok_or("surfaces tangent at a seed")?;
    t = mul(t, sign);
    let mut travelled = 0.0;
    let limit = 4e3 * scale;
    loop {
        let (p, ua, ub) = *out.last().unwrap();
        if let Some(c) = close {
            let d = sub(c, p);
            if travelled > 3.0 * hmax && len(d) <= 1.2 * h && dot(d, t) > 0.5 * len(d) {
                return Ok((out, true));
            }
        }
        if travelled > limit || out.len() > 200_000 {
            return Err("a freeform intersection too long to trace");
        }
        let g = add(p, mul(t, h));
        let (da, db) = (duv(sa, ua, t), duv(sb, ub, t));
        let ga = [ua[0] + da[0] * h, ua[1] + da[1] * h];
        let gb = [ub[0] + db[0] * h, ub[1] + db[1] * h];
        let step = surf_surf(sa, sb, ga, gb, g, t, scale).and_then(|(qa, qb, q)| {
            let ch = sub(q, p);
            let cl = len(ch);
            let tn = xtangent(sa, sb, qa, qb)?;
            let tn = if dot(tn, t) < 0.0 { mul(tn, -1.0) } else { tn };
            let turn = dot(tn, t).clamp(-1.0, 1.0).acos();
            if cl < 0.3 * h || cl > 1.5 * h || dot(ch, t) <= 0.95 * cl || dot(ch, tn) <= 0.95 * cl || turn > 0.2 {
                return None;
            }
            Some((q, qa, qb, tn, cl))
        });
        match step {
            Some((q, qa, qb, tn, cl)) => {
                // Near tangency the curve is ill-conditioned: refused.
                let (na, nb) = (unit(sa.normal(qa[0], qa[1])), unit(sb.normal(qb[0], qb[1])));
                if len(cross(na, nb)) < 0.05 {
                    return Err("freeform surfaces nearly tangent along their intersection");
                }
                out.push((q, qa, qb));
                travelled += cl;
                t = tn;
                if !inside(ba, qa, [0.0; 2]) || !inside(bb, qb, [0.0; 2]) {
                    return Ok((out, false));
                }
                h = (h * 1.5).min(hmax);
            }
            None => {
                h *= 0.5;
                if h < 1e-7 * scale {
                    return Err("tracing a freeform intersection stalled");
                }
            }
        }
    }
}

/// Distance from p to the polyline pts.
fn poly_dist(pts: &[(P3, P2, P2)], p: P3) -> f64 {
    let mut best = f64::INFINITY;
    for w in pts.windows(2) {
        let (a, b) = (w[0].0, w[1].0);
        let ab = sub(b, a);
        let l2 = dot(ab, ab);
        let t = if l2 > 0.0 { (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
        best = best.min(dist(p, add(a, mul(ab, t))));
    }
    if pts.len() == 1 {
        best = dist(p, pts[0].0);
    }
    best
}

/// The intersection of parametric surfaces sa over the box ba and sb over bb, as polylines of
/// points on both (parameters on each), open ones traced on to just outside the boxes ta and tb
/// (which hold ba and bb and may reach beyond the domains, where the surfaces are continued).
pub(crate) fn free_ssi(sa: &Surface, sb: &Surface, ba: [f64; 4], bb: [f64; 4], ta: [f64; 4], tb: [f64; 4], tau: f64, scale: f64) -> Option<Vec<Comp>> {
    let _ = tau;
    let leaf = 1e-2 * scale;
    let hmax = 1e-2 * scale;
    let (ea, eb) = (Enc::new(sa, ba)?, Enc::new(sb, bb)?);
    let mut stack: Vec<(Cell, Cell)> = vec![(ea.cell(ba)?, eb.cell(bb)?)];
    let mut leaves: Vec<(Cell, Cell)> = Vec::new();
    let mut work = 0usize;
    while let Some((x, y)) = stack.pop() {
        work += 1;
        if work > 50_000 || leaves.len() > 10_000 {
            if std::env::var_os("BZK_DEBUG").is_some() {
                let k = |s: &Surface| match s { Surface::Nurbs(n) => format!("nurbs {}x{} deg {}x{} rat {}", n.ku.n(), n.kv.n(), n.ku.deg, n.kv.deg, n.rational), Surface::Extrusion(c, d) => format!("extr {:?} dir {d:?}", std::mem::discriminant(&**c)), Surface::Revolution(..) => "rev".into(), _ => "analytic".into() };
                let mut near = 0.0f64;
                for (x, y) in leaves.iter().take(2000) {
                    near = near.max(dist(x.c, y.c));
                }
                eprintln!("free too large: a {} b {} ba {ba:?} bb {bb:?} leaves {} work {work} max centre gap {near:e}", k(sa), k(sb), leaves.len());
            }
            return dbg("a freeform pair too large to enclose");
        }
        if dist(x.c, y.c) > (x.r + y.r) * (1.0 + 1e-9) + 1e-9 * scale {
            continue;
        }
        if x.r <= leaf && y.r <= leaf {
            leaves.push((x, y));
            continue;
        }
        if x.r >= y.r {
            for k in ea.split(&x)? {
                stack.push((k, y));
            }
        } else {
            for k in eb.split(&y)? {
                stack.push((x, k));
            }
        }
    }
    if leaves.is_empty() {
        return Some(Vec::new());
    }
    // A point in each small pair, where Newton from its centres converges inside it.
    let mut seeds: Vec<(P3, P2, P2)> = Vec::new();
    for (x, y) in &leaves {
        let qa = [0.5 * (x.b[0] + x.b[2]), 0.5 * (x.b[1] + x.b[3])];
        let qb = [0.5 * (y.b[0] + y.b[2]), 0.5 * (y.b[1] + y.b[3])];
        let pad_a = [0.5 * (x.b[2] - x.b[0]), 0.5 * (x.b[3] - x.b[1])];
        let pad_b = [0.5 * (y.b[2] - y.b[0]), 0.5 * (y.b[3] - y.b[1])];
        match seed(sa, sb, qa, qb, scale) {
            Some((ua, ub, p)) if inside(x.b, ua, pad_a) && inside(y.b, ub, pad_b) && inside(ba, ua, [0.0; 2]) && inside(bb, ub, [0.0; 2]) => {
                seeds.push((p, ua, ub));
            }
            _ => {
                // The spheres overlap deeply and yet no point: a place too small to resolve.
                if dist(x.c, y.c) < 0.1 * (x.r + y.r) {
                    return dbg("a freeform pair meets where no point is found");
                }
            }
        }
    }
    let mut comps: Vec<Comp> = Vec::new();
    for &s in &seeds {
        if comps.iter().any(|c| poly_dist(&c.pts, s.0) < 0.5 * hmax) {
            continue;
        }
        let (fw, closed) = match trace(sa, sb, ta, tb, s, 1.0, hmax, Some(s.0), scale) {
            Ok(r) => r,
            Err(why) => return dbg(why),
        };
        let pts = if closed {
            fw
        } else {
            let (bw, _) = match trace(sa, sb, ta, tb, s, -1.0, hmax, None, scale) {
                Ok(r) => r,
                Err(why) => return dbg(why),
            };
            let mut v: Vec<(P3, P2, P2)> = bw.into_iter().rev().collect();
            v.pop();
            v.extend(fw);
            v
        };
        comps.push(Comp { pts, closed });
    }
    // Every seed on some branch (else a branch was lost).
    for s in &seeds {
        if !comps.iter().any(|c| poly_dist(&c.pts, s.0) < 0.5 * hmax) {
            return dbg("a freeform seed off every traced branch");
        }
    }
    // Two branches that come close: refused.
    let gap = 1e-3 * scale;
    for i in 0..comps.len() {
        for j in i + 1..comps.len() {
            for x in &comps[i].pts {
                if poly_dist(&comps[j].pts, x.0) < gap {
                    return dbg("two freeform branches nearly meet");
                }
            }
        }
    }
    if std::env::var_os("BZK_DEBUG").is_some() {
        eprintln!("free ssi: {} leaves, {} seeds, comps {:?}", leaves.len(), seeds.len(), comps.iter().map(|c| (c.closed, c.pts.len())).collect::<Vec<_>>());
    }
    Some(comps)
}
