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
    let clear = 0.02 * per;
    let mid = [0.5, 0.42, 0.58, 0.34, 0.66, 0.26, 0.74].map(|k| lo + k * (hi - lo)).into_iter().find(|&m| holes.iter().all(|h| m < h.1 - clear || m > h.2 + clear))?;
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
    g.edges.push(GEdge { curve: Some(c), t0: a, t1: b, v0: va, v1: vb, tol, pcs: vec![(f, pc.clone(), None), (new, pc, None)] });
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
    other.wires = twos;
    g.faces[f].wires = ones;
    g.faces.push(other);
    g.shells.iter_mut().find(|s| s.contains(&f))?.push(new);
    Some(true)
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
