//! Edges made as exact as the faces they bound. Many systems write the curve in which two faces meet
//! as a spline fitted to a thousandth of a millimetre. Where another solid meets such a body in a corner or along a face,
//! that is too coarse to tell contact from crossing. The faces carry the design: a corner moves to the point in which its
//! faces meet, an edge to the common curve of its two faces, each by no more than the edge was off.

use crate::gbrep::*;
use crate::geom::*;
use crate::stepin::{common_curve, settle, CORNER};
use std::f64::consts::TAU;

/// Edges this close to their faces are left as they are.
const CLEAN: f64 = 5e-7;
/// A corner's faces meet in it, and an edge lies on its faces, within this.
const CLOSE: f64 = 1e-7;

fn say(s: impl Fn() -> String) {
    if std::env::var_os("BZK_DEBUG_TRUE").is_some() {
        eprintln!("true: {}", s());
    }
}

/// The body with its coarse edges recomputed from their faces, the faces in the same order; None if it has none, or none of
/// them could be made better.
pub(crate) fn trued(g: &GBrep) -> Option<GBrep> {
    let mut stay = vec![false; g.edges.len()];
    // An edge that cannot be made better stays as it is.
    for _ in 0..12 {
        match without(g, &stay)? {
            Ok(r) => return Some(r),
            Err(e) => stay[e] = true,
        }
    }
    None
}

fn without(g: &GBrep, stay: &[bool]) -> Option<Result<GBrep, usize>> {
    if crate::budget::env_on!("BZK_NO_TRUE") || !g.edges.iter().any(|e| e.curve.is_some() && e.tol > CLEAN) {
        return None;
    }
    let mut of: Vec<Vec<usize>> = vec![Vec::new(); g.edges.len()];
    let mut uses = vec![0usize; g.edges.len()];
    for (f, fc) in g.faces.iter().enumerate() {
        for &(e, _) in fc.wires.iter().flatten() {
            uses[e] += 1;
            if !of[e].contains(&f) {
                of[e].push(f);
            }
        }
    }
    let start = |e: usize, f: usize| -> PCurve {
        let flat = PCurve::Line { o: [0.0; 2], d: [0.0; 2] };
        if matches!(g.faces[f].surf, Surface::Plane(_)) {
            return flat;
        }
        g.edges[e].pcs.iter().find(|p| p.0 == f).map_or(flat, |p| p.1.clone())
    };
    // The coarse ones that two faces which cross there determine.
    let coarse: Vec<bool> = (0..g.edges.len())
        .map(|e| {
            let ed = &g.edges[e];
            let (Some(c), [fa, fb]) = (&ed.curve, of[e].as_slice()) else { return false };
            if !(ed.tol > CLEAN) || stay[e] || uses[e] != 2 {
                return false;
            }
            let mut least = f64::INFINITY;
            for i in 0..=8 {
                let t = ed.t0 + (ed.t1 - ed.t0) * i as f64 / 8.0;
                let n = [*fa, *fb].map(|f| {
                    let s = &g.faces[f].surf;
                    let uv = s.invert(c.at(t), Some(start(e, f).at(t)));
                    unit(s.normal(uv[0], uv[1]))
                });
                least = least.min(len(cross(n[0], n[1])));
            }
            if least <= 0.02 {
                say(|| {
                    // How far it is from the faces themselves, and across them.
                    let mut w = String::new();
                    for f in [*fa, *fb] {
                        let s = &g.faces[f].surf;
                        let d = (0..=32).map(|i| ed.t0 + (ed.t1 - ed.t0) * i as f64 / 32.0).fold((0.0f64, 0.0f64), |m, t| {
                            let (p, h) = (c.at(t), start(e, f).at(t));
                            let q = s.invert(p, Some(h));
                            (m.0.max(dist(p, s.at(q[0], q[1]))), m.1.max(dist(p, s.at(h[0], h[1]))))
                        });
                        w += &format!(" face {f}: {:e} off, {:e} drawn", d.0, d.1);
                    }
                    format!("edge {e} between smooth faces:{w}")
                });
                say(|| format!("edge {e} off {:e}: its faces {fa} {fb} meet at {least:e}: {:?} {:?}", ed.tol, std::mem::discriminant(&g.faces[*fa].surf), std::mem::discriminant(&g.faces[*fb].surf)));
            }
            // Faces that go over into each other smoothly share a curve all the same, where they agree on it.
            let agree = || {
                (0..=16).all(|i| {
                    let t = ed.t0 + (ed.t1 - ed.t0) * i as f64 / 16.0;
                    let foot = |f: usize, p: P3| {
                        let s = &g.faces[f].surf;
                        let q = s.invert(p, Some(start(e, f).at(t)));
                        s.at(q[0], q[1])
                    };
                    let p = foot(*fa, c.at(t));
                    dist(foot(*fb, p), p) <= CLEAN
                })
            };
            least > 0.02 || !crate::budget::env_on!("BZK_NO_TRUE_SMOOTH") && agree()
        })
        .collect();
    // Seams of round faces, which lie where their parameter says.
    let seam: Vec<Option<Curve>> = (0..g.edges.len()).map(|e| if stay[e] { None } else { seam_of(g, e, &of[e]) }).collect();
    if !coarse.contains(&true) && seam.iter().all(|s| s.is_none()) {
        return None;
    }
    let mut r = g.clone();
    let mut by = vec![0.0f64; g.verts.len()];
    for (e, ed) in g.edges.iter().enumerate().filter(|(e, _)| coarse[*e] || seam[*e].is_some()) {
        for v in [ed.v0, ed.v1] {
            by[v] = by[v].max(g.edges[e].tol);
        }
    }
    // The corners, each from all its faces.
    let mut around: Vec<Vec<(usize, P2)>> = vec![Vec::new(); g.verts.len()];
    for (e, ed) in g.edges.iter().enumerate() {
        for (v, t) in [(ed.v0, ed.t0), (ed.v1, ed.t1)] {
            if by[v] > 0.0 {
                for &f in &of[e] {
                    if around[v].iter().all(|x| x.0 != f) {
                        around[v].push((f, start(e, f).at(t)));
                    }
                }
            }
        }
    }
    let mut moved = vec![false; g.verts.len()];
    let mut rest = vec![0.0f64; g.verts.len()];
    for v in 0..g.verts.len() {
        if by[v] == 0.0 {
            continue;
        }
        let mut sites: Vec<(&Surface, P2)> = around[v].iter().map(|&(f, h)| (&g.faces[f].surf, h)).collect();
        // Two faces leave it free along their common curve: there where the seam ends.
        let on = if around[v].len() > 2 { None } else { (0..g.edges.len()).find(|&e| seam[e].is_some() && (g.edges[e].v0 == v || g.edges[e].v1 == v)) };
        let slide = on.and_then(|e| {
            let (k, a) = (seam[e].as_ref()?, crate::gxsect::axis_of(&g.faces[of[e][0]].surf)?);
            let q = k.at(k.project(g.verts[v].p, None));
            let r = sub(q, a.o);
            let n = cross(a.z, sub(r, mul(a.z, dot(r, a.z))));
            (len(n) > 0.0).then(|| (unit(n), q))
        });
        // A pole is where its surface has it.
        let pole = g.edges.iter().enumerate().find(|(_, d)| d.curve.is_none() && d.v0 == v).and_then(|(e, d)| {
            let (f, pc, _) = d.pcs.iter().find(|p| Some(&p.0) == of[e].first())?;
            let q = pc.at(d.t0);
            Some(g.faces[*f].surf.at(q[0], q[1]))
        });
        let p = settle(&mut sites, pole.unwrap_or(g.verts[v].p), if pole.is_some() { None } else { slide }, CORNER);
        let left = sites.iter().map(|(s, h)| dist(p, s.at(h[0], h[1]))).fold(0.0, f64::max);
        let far = dist(p, g.verts[v].p);
        say(|| format!("corner {v} moves {far:e} of {:e}, faces left {left:e}", by[v]));
        if far <= 3.0 * by[v] + CLEAN && left <= CLEAN {
            r.verts[v] = GVert { p, tol: CLOSE.max(1.01 * left) };
            rest[v] = left;
            moved[v] = true;
        }
    }
    let mut better = 0;
    for e in 0..g.edges.len() {
        let ed = &g.edges[e];
        let Some(c) = &ed.curve else { continue };
        if let (Some(k), true, true) = (&seam[e], moved[ed.v0], moved[ed.v1]) {
            // Turned to where its corners are now, if these are on one ruling or meridian.
            let ends = [r.verts[ed.v0].p, r.verts[ed.v1].p];
            let t = [k.project(ends[0], None), k.project(ends[1], None)];
            let t1 = if k.period().is_some() && t[1] <= t[0] { t[1] + TAU } else { t[1] };
            let same = (0..=8).all(|i| {
                let x = i as f64 / 8.0;
                dist(k.at(t[0] + (t1 - t[0]) * x), c.at(c.project(k.at(t[0] + (t1 - t[0]) * x), Some(ed.t0 + (ed.t1 - ed.t0) * x)))) <= 3.0 * ed.tol
            });
            if t1 > t[0] && same && dist(k.at(t[0]), ends[0]).max(dist(k.at(t1), ends[1])) <= CLOSE {
                let x = &mut r.edges[e];
                (x.curve, x.t0, x.t1, x.tol) = (Some(k.clone()), t[0], t1, CLOSE);
                if !drawn(&mut r, e, g) {
                    return Some(Err(e));
                }
                better += 1;
                continue;
            }
            say(|| format!("seam {e} not between its corners"));
            return Some(Err(e));
        }
        if !(coarse[e] && moved[ed.v0] && moved[ed.v1]) {
            // Its ends follow the corners.
            if (moved[ed.v0] || moved[ed.v1]) && !ends_follow(&mut r, e, c) {
                say(|| format!("edge {e} does not reach its corner any more"));
                // Its corner stays where it is, then, and with it a coarse edge there.
                let at = |x: &GEdge| [x.v0, x.v1].iter().any(|v| moved[*v] && (*v == ed.v0 || *v == ed.v1));
                return if coarse[e] { Some(e) } else { (0..g.edges.len()).find(|&x| coarse[x] && at(&g.edges[x])) }.map(Err);
            }
            continue;
        }
        let (p0, p1) = (r.verts[ed.v0].p, r.verts[ed.v1].p);
        let s = [&g.faces[of[e][0]].surf, &g.faces[of[e][1]].surf];
        let h = [start(e, of[e][0]), start(e, of[e][1])];
        let reach = 3.0 * ed.tol.max(by[ed.v0]).max(by[ed.v1]) + CLEAN;
        let new = crate::gxsect::closed_form(s[0], s[1], c, [ed.t0, ed.t1], [p0, p1], reach)
            .map_or_else(|| common_curve(c, ed.t0, ed.t1, s, [&h[0], &h[1]], p0, p1, [rest[ed.v0], rest[ed.v1]], reach, ed.tol), Ok);
        match new {
            Ok((c, t0, t1)) => {
                let x = &mut r.edges[e];
                (x.curve, x.t0, x.t1, x.tol) = (Some(c), t0, t1, CLOSE.max(1.01 * rest[ed.v0].max(rest[ed.v1])));
                better += 1;
            }
            Err(w) => {
                say(|| format!("edge {e}: {w}"));
                return Some(Err(e));
            }
        }
        if !drawn(&mut r, e, g) {
            say(|| format!("edge {e}: no curve on its face"));
            return Some(Err(e));
        }
    }
    say(|| format!("{better} edges recomputed"));
    for (e, ed) in r.edges.iter().enumerate().filter(|(_, ed)| ed.tol > CLEAN) {
        say(|| format!("edge {e} stays {:e} off, was {:e}, coarse {}, used {}, faces {:?}, corners moved {} {}", ed.tol, g.edges[e].tol, coarse[e], uses[e], of[e], moved[ed.v0], moved[ed.v1]));
    }
    if better == 0 {
        return None;
    }
    for ed in &r.edges {
        for (v, t) in [(ed.v0, ed.t0), (ed.v1, ed.t1)] {
            if let Some(c) = &ed.curve {
                r.verts[v].tol = r.verts[v].tol.max(1.01 * dist(c.at(t), r.verts[v].p)).max(ed.tol);
            }
        }
    }
    poles_follow(&mut r, &|_| true, 1e-4);
    r.fix_tolerances();
    Some(Ok(r))
}

/// The edges in a pole go from where their neighbours on the face now end to where the next begin, on these faces
/// and where that is by less than `most`.
pub(crate) fn poles_follow(r: &mut GBrep, on: &dyn Fn(usize) -> bool, most: f64) {
    let end = |r: &GBrep, f: usize, (e, fw): (usize, bool), last: bool| {
        let ed = &r.edges[e];
        let (_, p, q) = ed.pcs.iter().find(|p| p.0 == f)?;
        let pc = if fw { p } else { q.as_ref().unwrap_or(p) };
        Some(pc.at(if fw == last { ed.t1 } else { ed.t0 }))
    };
    for f in (0..r.faces.len()).filter(|&f| on(f)) {
        for w in r.faces[f].wires.clone() {
            let n = w.len();
            for (i, &(e, fw)) in w.iter().enumerate() {
                let (before, after) = (w[(i + n - 1) % n], w[(i + 1) % n]);
                if r.edges[e].curve.is_some() || r.edges[before.0].curve.is_none() || r.edges[after.0].curve.is_none() || r.edges[e].pcs.len() != 1 {
                    continue;
                }
                let ends = [end(r, f, before, true), end(r, f, after, false), end(r, f, (e, fw), false), end(r, f, (e, fw), true)];
                let [Some(a), Some(b), Some(p), Some(q)] = ends else { continue };
                let off = [a[0] - p[0], a[1] - p[1], b[0] - q[0], b[1] - q[1]].iter().fold(0.0, |m: f64, x| m.max(x.abs()));
                let ed = &mut r.edges[e];
                let l = ed.t1 - ed.t0;
                if off > 0.0 && off < most && l > 0.0 && matches!(ed.pcs[0].1, PCurve::Line { .. }) {
                    let (a, b) = if fw { (a, b) } else { (b, a) };
                    let d = [(b[0] - a[0]) / l, (b[1] - a[1]) / l];
                    ed.pcs[0].1 = PCurve::Line { o: [a[0] - ed.t0 * d[0], a[1] - ed.t0 * d[1]], d };
                }
            }
        }
    }
}

/// The ruling or meridian of its face in which a coarse seam lies, in the seam's direction.
fn seam_of(g: &GBrep, e: usize, of: &[usize]) -> Option<Curve> {
    let ed = &g.edges[e];
    let ([f], Some(c), true) = (of, &ed.curve, ed.tol > CLEAN) else { return None };
    let s = &g.faces[*f].surf;
    let (_, pc, Some(_)) = ed.pcs.iter().find(|p| p.0 == *f)? else { return None };
    // By the corners' place: the seam's own samples are as coarse as it is.
    let u = pc.at(0.5 * (ed.t0 + ed.t1))[0];
    let k = crate::gshell_hollow::iso(s, 0, u)?;
    let ahead = dot(k.d1(k.project(c.at(0.5 * (ed.t0 + ed.t1)), None)).1, c.d1(0.5 * (ed.t0 + ed.t1)).1) > 0.0;
    Some(match k {
        k if ahead => k,
        Curve::Line { p, d } => Curve::Line { p, d: mul(d, -1.0) },
        Curve::Circle { ax, r } => Curve::Circle { ax: Ax::new(ax.o, mul(ax.z, -1.0), Some(ax.x)), r },
        _ => return None,
    })
}

/// Fits an edge's range to its corners, which moved along it by a little.
fn ends_follow(r: &mut GBrep, e: usize, c: &Curve) -> bool {
    let ed = &r.edges[e];
    let (p0, p1) = (r.verts[ed.v0].p, r.verts[ed.v1].p);
    let t0 = c.project(p0, Some(ed.t0));
    let t1 = if ed.v0 == ed.v1 && c.period().is_some() { t0 + ed.t1 - ed.t0 } else { c.project(p1, Some(ed.t1)) };
    if !(t1 > t0) {
        return false;
    }
    let off = dist(c.at(t0), p0).max(dist(c.at(t1), p1));
    if (t0, t1) != (ed.t0, ed.t1) {
        // A spline parameter curve ends where the edge ended.
        let old = r.clone();
        let x = &mut r.edges[e];
        (x.t0, x.t1) = (t0, t1);
        x.tol = x.tol.max(1.01 * off);
        let spline = x.pcs.iter().any(|p| [Some(&p.1), p.2.as_ref()].into_iter().flatten().any(|p| matches!(p, PCurve::Spline { .. })));
        if spline && !drawn(r, e, &old) {
            return false;
        }
    }
    true
}

/// The parameter curves of a new edge, beside its old ones.
fn drawn(r: &mut GBrep, e: usize, old: &GBrep) -> bool {
    let ed = r.edges[e].clone();
    let Some(c) = &ed.curve else { return true };
    let mut pcs = Vec::with_capacity(ed.pcs.len());
    let mut tol = ed.tol;
    for (f, p, q) in &old.edges[e].pcs {
        let s = &r.faces[*f].surf;
        let mut one = |p: &PCurve| {
            let (pc, dev) = pcurve(c, ed.t0, ed.t1, s, 0.1 * CLOSE, Some(p.at(old.edges[e].t0)));
            tol = tol.max(1.01 * dev);
            // On the same turn of the face as before.
            let (a, b) = (pc.at(ed.t1), p.at(old.edges[e].t1));
            let same = [(s.uperiod(), 0), (s.vperiod(), 1)].iter().all(|&(w, k)| w.is_none_or(|w| (a[k] - b[k]).abs() < 0.25 * w));
            same.then_some(pc)
        };
        let Some(p) = one(p) else { return false };
        let q = match q {
            Some(q) => match one(q) {
                Some(q) => Some(q),
                None => return false,
            },
            None => None,
        };
        pcs.push((*f, p, q));
    }
    if !(tol < 1e-5) {
        return false;
    }
    (r.edges[e].pcs, r.edges[e].tol) = (pcs.into(), tol);
    true
}
