//! Free-form faces that go all the way round (the side of a loft, of a bottle) in two halves, for the
//! ways that build a hollow from its walls: a wall that closes on itself has no ends there.

use crate::gbrep::*;
use crate::geom::*;

/// The solid with every such face divided along a line about opposite its seam, clear of its holes; None where
/// there is none, or one that is bounded in another way than by a line round each end. The first half keeps
/// the number.
pub(crate) fn halved(g: &GBrep) -> Option<GBrep> {
    let mut out = g.clone();
    let mut any = false;
    for f in 0..g.faces.len() {
        let s = &g.faces[f].surf;
        for dir in 0..2 {
            let per = if dir == 0 { s.uperiod() } else { s.vperiod() };
            let Some(per) = per else { continue };
            if let Surface::Nurbs(_) | Surface::Extrusion(..) = s {
                any |= halve(&mut out, f, s, dir, per)?;
            }
        }
    }
    any.then_some(out)
}

/// Whether the face went round, and is in two now; None where it cannot be divided.
fn halve(g: &mut GBrep, f: usize, s: &Surface, dir: usize, per: f64) -> Option<bool> {
    let wires = g.faces[f].wires.clone();
    let on = |g: &GBrep, (e, fw): (usize, bool), t: f64| -> Option<P2> {
        let (_, p, q) = g.edges[e].pcs.iter().find(|x| x.0 == f)?;
        Some(if fw { p } else { q.as_ref().unwrap_or(p) }.at(t))
    };
    // The ends of its range, from places along the whole boundary.
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &u in wires.iter().flatten() {
        let ed = &g.edges[u.0];
        for k in 0..=16 {
            let x = on(g, u, ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0)?[dir];
            (lo, hi) = (lo.min(x), hi.max(x));
        }
    }
    if hi - lo < 0.95 * per {
        return Some(false);
    }
    // The boundary round both ends is the one with the seam in it; the others are holes.
    let seam = |w: &Vec<(usize, bool)>| w.iter().any(|&(e, fw)| w.contains(&(e, !fw)));
    let k_outer = wires.iter().position(seam)?;
    let clear = 0.02 * per;
    let places = [0.5, 0.42, 0.58, 0.34, 0.66, 0.26, 0.74].map(|k| lo + k * (hi - lo));
    cut(g, f, s, dir, per, k_outer, clear, &places).map(|_| true)
}

/// The face in two along the first of the lines at `places` that is clear of its holes; the new face's number.
#[allow(clippy::too_many_arguments)]
fn cut(g: &mut GBrep, f: usize, s: &Surface, dir: usize, per: f64, k_outer: usize, clear: f64, places: &[f64]) -> Option<usize> {
    let wires = g.faces[f].wires.clone();
    let on = |g: &GBrep, (e, fw): (usize, bool), t: f64| -> Option<P2> {
        let (_, p, q) = g.edges[e].pcs.iter().find(|x| x.0 == f)?;
        Some(if fw { p } else { q.as_ref().unwrap_or(p) }.at(t))
    };
    let w = &wires[k_outer];
    let mut holes: Vec<(usize, f64, f64)> = Vec::new();
    for (i, h) in wires.iter().enumerate().filter(|x| x.0 != k_outer) {
        let (mut a, mut b) = (f64::INFINITY, f64::NEG_INFINITY);
        for &u in h {
            let ed = &g.edges[u.0];
            for k in 0..=16 {
                let x = on(g, u, ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0)?[dir];
                (a, b) = (a.min(x), b.max(x));
            }
        }
        holes.push((i, a, b));
    }
    let mid = places.iter().copied().find(|&m| holes.iter().all(|h| m < h.1 - clear || m > h.2 + clear))?;
    // Where the boundary crosses the line: at a corner, or within an edge.
    let mut at: Vec<(usize, usize, f64)> = Vec::new();
    for (i, &u) in w.iter().enumerate() {
        let ed = &g.edges[u.0];
        let x = |t: f64| on(g, u, t).map(|p| p[dir] - mid);
        let ts: Vec<f64> = (0..=32).map(|k| ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0).collect();
        let xs: Vec<f64> = ts.iter().map(|&t| x(t)).collect::<Option<_>>()?;
        if xs.iter().any(|x| x.abs() < 1e-9 * per) {
            // (Through a corner or a sample: the line a little aside would do, but this is rare.)
            let k = xs.iter().position(|x| x.abs() < 1e-9 * per)?;
            if k == 0 || k == 32 {
                return None;
            }
            at.push((i, u.0, ts[k]));
            continue;
        }
        for k in 0..32 {
            if xs[k] * xs[k + 1] < 0.0 {
                let (mut a, mut b) = (ts[k], ts[k + 1]);
                for _ in 0..60 {
                    let m = 0.5 * (a + b);
                    if x(m)? * xs[k] > 0.0 { a = m } else { b = m }
                }
                at.push((i, u.0, 0.5 * (a + b)));
            }
        }
    }
    let [(i, ei, ti), (j, ej, tj)] = at[..] else { return None };
    if ei == ej {
        return None;
    }
    let (qi, qj) = (on(g, w[i], ti)?, on(g, w[j], tj)?);
    let (vi, vj) = (divide(g, ei, ti)?, divide(g, ej, tj)?);
    // The line between the two places, along the surface's other parameter.
    let c = match s {
        Surface::Nurbs(n) => crate::stepin::nurbs_line(n, dir, mid)?,
        Surface::Extrusion(c, d) if dir == 0 => Curve::Line { p: c.at(mid), d: *d },
        _ => return None,
    };
    let k = 1 - dir;
    let up = qi[k] < qj[k];
    let (a, b, va, vb) = if up { (qi[k], qj[k], vi, vj) } else { (qj[k], qi[k], vj, vi) };
    let off = dist(c.at(a), g.verts[va].p).max(dist(c.at(b), g.verts[vb].p));
    let (o, d) = if dir == 0 { ([mid, 0.0], [0.0, 1.0]) } else { ([0.0, mid], [1.0, 0.0]) };
    let new = g.faces.len();
    let pc = PCurve::Line { o, d };
    let tol = g.edges[ei].tol.max(g.edges[ej].tol).max(off);
    g.verts[va].tol = g.verts[va].tol.max(off);
    g.verts[vb].tol = g.verts[vb].tol.max(off);
    g.edges.push(GEdge { curve: Some(c), t0: a, t1: b, v0: va, v1: vb, tol, pcs: vec![(f, pc.clone(), None), (new, pc, None)].into() });
    let line = g.edges.len() - 1;
    // The boundary from one place to the other, and back.
    let w = &g.faces[f].wires[k_outer];
    let starts = |v: usize| w.iter().position(|&(e, fw)| (if fw { g.edges[e].v0 } else { g.edges[e].v1 }) == v);
    let (x, y) = (starts(vi)?, starts(vj)?);
    let part = |x: usize, y: usize| -> Vec<(usize, bool)> { (0..w.len()).map(|k| (x + k) % w.len()).take_while(|&k| k != y).map(|k| w[k]).collect() };
    let (mut one, mut two) = (part(x, y), part(y, x));
    // Which of them lies below the line in the parameter: seen half way along its first edge.
    let &(e, fw) = one.first()?;
    let low = on(g, (e, fw), 0.5 * (g.edges[e].t0 + g.edges[e].t1))?[dir] < mid;
    let (mut ones, mut twos) = (Vec::new(), Vec::new());
    for h in &holes {
        if (h.2 < mid) == low { &mut ones } else { &mut twos }.push(g.faces[f].wires[h.0].clone());
    }
    // `one` ends at vj and goes back to vi.
    one.push((line, !up));
    two.push((line, up));
    ones.insert(0, one);
    twos.insert(0, two);
    for (wires, face) in [(&ones, f), (&twos, new)] {
        for &(e, fw) in wires.iter().flatten().filter(|u| u.0 != line) {
            let ed = &mut g.edges[e];
            let k = ed.pcs.iter().position(|x| x.0 == f)?;
            // Of a seam each half gets the curve on its side.
            let (_, p, q) = ed.pcs[k].clone();
            match q {
                Some(q) => {
                    let own = if fw { p } else { q };
                    ed.pcs.push((face + usize::MAX / 2, own, None));
                }
                None => ed.pcs[k].0 = face,
            }
        }
    }
    for ed in &mut g.edges {
        ed.pcs.retain(|x| !(x.0 == f && x.2.is_some()));
        ed.pcs.iter_mut().filter(|x| x.0 >= usize::MAX / 2).for_each(|x| x.0 -= usize::MAX / 2);
    }
    let mut other = g.faces[f].clone();
    other.wires = twos.into();
    g.faces[f].wires = ones.into();
    g.faces.push(other);
    g.shells.iter_mut().find(|s| s.contains(&f))?.push(new);
    Some(new)
}

/// How fast the wall behind the kept side of an extrusion, moved by t to the inside, goes at the parameter x of
/// the profile, against the profile itself: below zero it runs backwards. None for other faces.
fn pace(g: &GBrep, f: usize, t: f64) -> Option<impl Fn(f64, f64) -> f64 + '_> {
    let face = &g.faces[f];
    let Surface::Extrusion(c, d) = &face.surf else { return None };
    let d = unit(*d);
    let flat = move |v: P3| madd(v, d, -dot(v, d));
    // (The normal of the surface itself, and so the way to the inside, is told once.)
    let uv = face.wires.iter().flatten().find_map(|&(e, _)| {
        let ed = &g.edges[e];
        Some(ed.pcs.iter().find(|x| x.0 == f)?.1.at(0.5 * (ed.t0 + ed.t1)))
    })?;
    let p = face.surf.at(uv[0], uv[1]);
    let n = crate::gshell::n_out(face, p, Some(uv));
    let sg = dot(cross(flat(c.d1(uv[0]).1), d), n).signum();
    // h: the step of the second derivative, to the side where the profile keeps its law.
    Some(move |x: f64, h: f64| {
        let (a, b) = (flat(c.d1(x).1), flat(c.d1(x + h).1));
        let l = dot(a, a).max(1e-300);
        let bend = dot(mul(sub(b, a), 1.0 / h), cross(a, d)) * sg / (l * l.sqrt());
        1.0 + t * bend
    })
}

/// The solid with every kept side of an extrusion divided where it bends as tight as the wall is thick; None where
/// there is none. What bends tighter has no wall behind it: there others are nearer. Each part has its own part
/// of the profile only, so that a point beside it has one foot on it. Told too: the face each part is from.
pub(crate) fn unfolded(g: &GBrep, open: &[usize], t: f64) -> Option<(GBrep, Vec<usize>)> {
    let mut out = g.clone();
    let mut of: Vec<usize> = (0..g.faces.len()).collect();
    for f in (0..g.faces.len()).filter(|f| !open.contains(f)) {
        let s = &g.faces[f].surf;
        let Surface::Extrusion(c, _) = s else { continue };
        let Some(at) = turns(g, f, c, t) else { continue };
        let from = out.faces.len();
        for &x in &at {
            let parts = [f].into_iter().chain(from..out.faces.len());
            let k = parts.into_iter().find(|&k| range(&out, k).is_some_and(|r| r[0] < x && x < r[1]))?;
            let outer = {
                let ws = &out.faces[k].wires;
                (0..ws.len()).max_by(|&a, &b| wide(&out, k, a).total_cmp(&wide(&out, k, b)))?
            };
            let surf = out.faces[k].surf.clone();
            cut(&mut out, k, &surf, 0, 1.0, outer, 0.0, &[x])?;
            of.push(f);
        }
        for k in [f].into_iter().chain(from..out.faces.len()).filter(|_| !at.is_empty()) {
            let r = range(&out, k)?;
            if let Surface::Extrusion(c, _) = &mut out.faces[k].surf {
                if let Curve::Nurbs(n) = &**c {
                    **c = Curve::Nurbs(Shared::new(clipped(n, r[0], r[1])?));
                }
            }
        }
    }
    (of.len() > g.faces.len()).then_some((out, of))
}

/// The spline over [a, b] alone, with the same parameters.
fn clipped(n: &Nurbs, a: f64, b: f64) -> Option<Nurbs> {
    let (k, p) = (&n.kn.k, n.kn.deg);
    let (lo, hi) = n.kn.domain();
    let (a, b) = (a.max(lo), b.min(hi));
    let eps = 1e-12 * (b - a);
    let mut ks = vec![a];
    let mut ms = vec![p + 1];
    let (xs, xm) = n.kn.distinct();
    for (x, m) in xs.into_iter().zip(xm).filter(|x| x.0 > a + eps && x.0 < b - eps) {
        ks.push(x);
        ms.push(m);
    }
    ks.push(b);
    ms.push(p + 1);
    let new: Vec<f64> = ks.iter().zip(&ms).flat_map(|(&x, &m)| std::iter::repeat_n(x, m)).collect();
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for i in 0..new.len() - p - 1 {
        // The pole is the spline's polar form at the p knots after it, over any span it belongs to.
        let j = (i..=i + p).find(|&j| new[j + 1] > new[j])?;
        let m = 0.5 * (new[j] + new[j + 1]);
        let s = (p..n.pw.len()).find(|&s| k[s] <= m && m < k[s + 1])?;
        let mut d: Vec<[f64; 4]> = (0..=p).map(|j| n.pw[s - p + j]).collect();
        for r in 1..=p {
            for j in (r..=p).rev() {
                let (x, y) = (k[s - p + j], k[j + 1 + s - r]);
                let w = (new[i + r] - x) / (y - x);
                d[j] = [0, 1, 2, 3].map(|c| (1.0 - w) * d[j - 1][c] + w * d[j][c]);
            }
        }
        let q = d[p];
        poles.push([q[0] / q[3], q[1] / q[3], q[2] / q[3]]);
        weights.push(q[3]);
    }
    let out = Nurbs::new(p, &poles, n.rational.then_some(&weights[..]), &ks, &ms);
    let (old, out) = (Curve::Nurbs(Shared::new(n.clone())), out);
    let new = Curve::Nurbs(Shared::new(out.clone()));
    let l = dist(new.at(a), new.at(b)).max(dist(new.at(a), new.at(0.5 * (a + b))));
    (0..=8).map(|i| a + (b - a) * i as f64 / 8.0).all(|t| dist(old.at(t), new.at(t)) < 1e-9 * l.max(1e-3)).then_some(out)
}

/// Whether the whole wall behind the kept face f runs backwards.
pub(crate) fn folds(g: &GBrep, f: usize, t: f64) -> bool {
    let (Some(r), Some(v)) = (range(g, f), pace(g, f, t)) else { return false };
    let h = 1e-6 * (r[1] - r[0]);
    (1..32).all(|k| v(r[0] + (r[1] - r[0]) * k as f64 / 32.0, h) < 2.0 * SLOW)
}

/// Slower than this a moved wall counts as standing still.
const SLOW: f64 = 0.0012;

/// The range of a face's first parameter.
fn range(g: &GBrep, f: usize) -> Option<[f64; 2]> {
    let mut r = [f64::INFINITY, f64::NEG_INFINITY];
    for &(e, _) in g.faces[f].wires.iter().flatten() {
        let ed = &g.edges[e];
        let (_, p, q) = ed.pcs.iter().find(|x| x.0 == f)?;
        for p in [Some(p), q.as_ref()].into_iter().flatten() {
            for k in 0..=16 {
                let x = p.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0)[0];
                r = [r[0].min(x), r[1].max(x)];
            }
        }
    }
    Some(r)
}

/// How far one wire of a face goes in the first parameter.
fn wide(g: &GBrep, f: usize, w: usize) -> f64 {
    let mut r = [f64::INFINITY, f64::NEG_INFINITY];
    for &(e, _) in &g.faces[f].wires[w] {
        let ed = &g.edges[e];
        let Some((_, p, _)) = ed.pcs.iter().find(|x| x.0 == f) else { continue };
        for k in 0..=8 {
            let x = p.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0)[0];
            r = [r[0].min(x), r[1].max(x)];
        }
    }
    r[1] - r[0]
}

/// The parameters at which the wall behind the face begins or stops to run backwards, in order.
fn turns(g: &GBrep, f: usize, c: &Curve, t: f64) -> Option<Vec<f64>> {
    let r = range(g, f)?;
    let v = pace(g, f, t)?;
    let l = r[1] - r[0];
    let mut ks = vec![r[0]];
    if let Curve::Nurbs(n) = c {
        ks.extend(n.kn.distinct().0.into_iter().filter(|&k| k > r[0] + 1e-6 * l && k < r[1] - 1e-6 * l));
    }
    ks.push(r[1]);
    let mut out: Vec<f64> = Vec::new();
    let mut before: Option<bool> = None;
    for w in ks.windows(2) {
        let (a, b) = (w[0], w[1]);
        let h = 1e-6 * (b - a);
        // (Within the span: the bend may leap at its ends.)
        let at = |x: f64| if x + h < b { v(x, h) } else { v(x, -h) } - SLOW;
        let n = 64;
        let xs: Vec<f64> = (0..=n).map(|k| a + (b - a) * k as f64 / n as f64).collect();
        let vs: Vec<f64> = xs.iter().map(|&x| at(x)).collect();
        if before.is_some_and(|x| x != (vs[0] < 0.0)) {
            out.push(a);
        }
        for k in 0..n {
            if (vs[k] < 0.0) != (vs[k + 1] < 0.0) {
                let (mut x, mut y) = (xs[k], xs[k + 1]);
                for _ in 0..50 {
                    let m = 0.5 * (x + y);
                    if (at(m) < 0.0) == (vs[k] < 0.0) { x = m } else { y = m }
                }
                out.push(0.5 * (x + y));
            }
        }
        before = Some(vs[n] < 0.0);
    }
    out.retain(|x| x - r[0] > 1e-3 * l && r[1] - x > 1e-3 * l);
    Some(out)
}

/// The edge in two at the parameter t, in every wire; the vertex between.
fn divide(g: &mut GBrep, e: usize, t: f64) -> Option<usize> {
    let ed = g.edges[e].clone();
    let p = ed.curve.as_ref()?.at(t);
    g.verts.push(GVert { p, tol: ed.tol });
    let v = g.verts.len() - 1;
    let n = g.edges.len();
    g.edges.push(GEdge { t0: t, v0: v, ..ed.clone() });
    g.edges[e].t1 = t;
    g.edges[e].v1 = v;
    for w in g.faces.iter_mut().flat_map(|f| &mut f.wires) {
        let old = std::mem::take(w);
        for (x, fw) in old {
            match (x == e, fw) {
                (false, _) => w.push((x, fw)),
                (_, true) => w.extend([(e, true), (n, true)]),
                (_, false) => w.extend([(n, false), (e, false)]),
            }
        }
    }
    Some(v)
}
