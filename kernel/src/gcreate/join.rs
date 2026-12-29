//! A solid made on flat faces of another one, sewn to it there: the faces and the caps that lie on
//! them go, and the edges round them become one each. No surfaces are cut, so walls that go on
//! smoothly, which a boolean finds hard to tell apart, are no difficulty.

use super::check::{finish, Expect, OFF};
use super::seg::TOL;
use crate::gbrep::*;
use crate::geom::*;

/// The solid with what was made on its flat faces `on` joined to it.
pub fn joined(g: &GBrep, on: &[usize], made: &GBrep) -> Result<GBrep, String> {
    joined_from(g, on, made).map(|x| x.0)
}

/// Two solids that touch in flat faces of the same outline as one, and for every face the solid (0 or 1) and
/// the face it comes from: where a boolean cannot tell walls apart that go on in each other.
pub(crate) fn sewn(a: &GBrep, b: &GBrep) -> Option<(GBrep, Vec<(usize, usize)>)> {
    let on = shared(a, b, -1.0)?;
    said("sewn", joined_from(a, &on, b))
}

/// A solid less one that lies in it from a flat face of the same outline on: that face goes, and the other faces
/// of the second are walls of the first, seen from their other side. Or the second takes all there is down to its
/// flat end, and that end is all it leaves.
pub(crate) fn carved(a: &GBrep, b: &GBrep) -> Option<(GBrep, Vec<(usize, usize)>)> {
    let on = shared(a, b, 1.0)?;
    hollowed(a, b, &on).or_else(|| said("sliced", sliced(a, b, on[0])))
}

fn sliced(a: &GBrep, b: &GBrep, f: usize) -> Result<(GBrep, Vec<(usize, usize)>), String> {
    let e = |s: &str| Err(s.to_string());
    let Surface::Plane(p) = &a.faces[f].surf else { return e("not flat") };
    let n = if a.faces[f].rev { mul(p.z, -1.0) } else { p.z };
    let deep = |g: &GBrep| {
        let m = crate::tess::tessellate_labeled(g, 1e-3 * size(g), 0.2, f64::INFINITY, None)?;
        Ok::<_, String>((m.pos.iter().map(|q| dot(sub(p.o, *q), n)).collect::<Vec<f64>>(), m))
    };
    let (of_b, _) = deep(b)?;
    let (d, up) = of_b.iter().fold((0.0f64, 0.0f64), |x, h| (x.0.max(*h), x.1.min(*h)));
    let end = b.faces.iter().position(|w| matches!(&w.surf, Surface::Plane(q) if len(cross(q.z, n)) < 1e-9 && (dot(sub(p.o, q.o), n) - d).abs() < TOL));
    let Some(end) = end.filter(|_| up > -TOL && d > 1e3 * TOL) else { return e("no flat end") };
    let (kept, gone, from) = crate::gsplit::split_with_origins(a, madd(p.o, n, -d), n)?;
    if kept.faces.is_empty() || gone.faces.is_empty() || kept.solids.len() != 1 {
        return e("nothing left, or more than one piece");
    }
    // What goes is in the second, wherever it is not on its two ends.
    let Some(rays) = crate::gxsect::RayClass::new(b, size(b)) else { return e("no telling what is inside") };
    let (depth, m) = deep(&gone)?;
    for (t, c) in m.idx.chunks(3).enumerate() {
        let s = &gone.faces[m.tri_face[t] as usize].surf;
        if matches!(s, Surface::Plane(q) if len(cross(q.z, n)) < 1e-9) {
            continue;
        }
        let q = m.tri_uv[t];
        let mid = s.at((q[0][0] + q[1][0] + q[2][0]) / 3.0, (q[0][1] + q[1][1] + q[2][1]) / 3.0);
        let own = c.iter().filter(|&&v| depth[v as usize] > 1e-3 * d && depth[v as usize] < 0.999 * d).map(|&v| m.pos[v as usize]);
        if own.chain([mid]).any(|x| rays.inside_near(x, 1e-9 * size(b)) != Some(true)) {
            return e("some of what goes is not in the second");
        }
    }
    let of = from[..kept.faces.len()].iter().map(|f| f.map_or((1, end), |f| (0, f))).collect();
    Ok((kept, of))
}

fn size(g: &GBrep) -> f64 {
    let (lo, hi) = crate::gprim::bbox(g);
    dist(lo, hi)
}

fn hollowed(a: &GBrep, b: &GBrep, on: &[usize]) -> Option<(GBrep, Vec<(usize, usize)>)> {
    let mut hollow = b.clone();
    hollow.faces.iter_mut().for_each(|f| f.rev = !f.rev);
    let r = said("carved", joined_from(a, on, &hollow))?;
    // Nothing crosses, so what is taken away is inside or outside as a whole; along the rim, wall by wall.
    let size = size(a);
    let rays = crate::gxsect::RayClass::new(a, size)?;
    let at = |f: usize| -> Option<P3> {
        let m = b.faces[f].wires[0].iter().filter(|u| b.edges[u.0].curve.is_some()).map(|u| &b.edges[u.0]);
        let q: Vec<P3> = m.map(|e| e.curve.as_ref().unwrap().at(0.5 * (e.t0 + e.t1))).collect();
        let c = mul(q.iter().fold([0.0; 3], |s, p| add(s, *p)), 1.0 / q.len().max(1) as f64);
        let x = b.faces[f].surf.invert(c, None);
        Some(b.faces[f].surf.at(x[0], x[1]))
    };
    let gone = |f: usize| matches!(&b.faces[f].surf, Surface::Plane(p) if on.iter().any(|&k| matches!(&a.faces[k].surf, Surface::Plane(q) if len(cross(p.z, q.z)) < 1e-9 && dot(sub(p.o, q.o), q.z).abs() < TOL)));
    let inside = (0..b.faces.len()).filter(|&f| !gone(f)).all(|f| at(f).and_then(|p| rays.inside_near(p, 1e-9 * size)) == Some(true));
    inside.then_some(r)
}

fn said<T>(what: &str, r: Result<T, String>) -> Option<T> {
    if let (Err(e), true) = (&r, crate::budget::debug_on()) {
        eprintln!("{what}: {e}");
    }
    r.ok()
}

/// The flat faces of the one solid that may have the outline of one of the other, which looks the same way
/// (1) or against it (-1).
fn shared(a: &GBrep, b: &GBrep, way: f64) -> Option<Vec<usize>> {
    if a.solids.len() != 1 || b.solids.len() != 1 {
        return None;
    }
    let flat = |g: &GBrep| -> Vec<(usize, P3, P3, usize)> {
        let outer = &g.shells[g.solids[0][0]];
        let of = |&f: &usize| {
            let Surface::Plane(x) = &g.faces[f].surf else { return None };
            Some((f, x.o, if g.faces[f].rev { mul(x.z, -1.0) } else { x.z }, g.faces[f].wires.len()))
        };
        outer.iter().filter_map(of).collect()
    };
    let (pa, pb) = (flat(a), flat(b));
    let on: Vec<usize> = pa
        .iter()
        .filter(|(f, o, z, n)| {
            let rim = |g: &GBrep, f: usize| -> Vec<P3> { g.faces[f].wires.iter().flatten().map(|u| g.verts[g.edges[u.0].v0].p).collect() };
            pb.iter().any(|(k, p, w, m)| {
                // One corner in common is enough to look closer: `joined` compares the outlines.
                n == m && way * dot(*w, *z) > 1.0 - 1e-12 && dot(sub(*p, *o), *z).abs() < TOL && {
                    let theirs = rim(b, *k);
                    rim(a, *f).iter().any(|x| theirs.iter().any(|y| dist(*x, *y) < TOL))
                }
            })
        })
        .map(|x| x.0)
        .collect();
    (!on.is_empty()).then_some(on)
}

fn joined_from(g: &GBrep, on: &[usize], made: &GBrep) -> Result<(GBrep, Vec<(usize, usize)>), String> {
    let e = |s: &str| format!("join: {s}; fuse the two instead");
    if made.solids.len() != 1 {
        return Err(e("what is joined is not one solid"));
    }
    let nf = g.faces.len();
    let mut b = crate::gprim::merge(g, made);
    let outward = |b: &GBrep, f: usize| match &b.faces[f].surf {
        Surface::Plane(a) => Some((a.o, if b.faces[f].rev { mul(a.z, -1.0) } else { a.z })),
        _ => None,
    };
    let mut gone = Vec::new();
    for &f in on {
        let (o, z) = (f < nf).then(|| outward(&b, f)).flatten().ok_or_else(|| e("that face is not flat"))?;
        if gone.contains(&f) || !g.solids.iter().any(|s| g.shells[s[0]].contains(&f)) {
            return Err(e("a face inside the solid, or given twice"));
        }
        let mut found = None;
        for c in nf..b.faces.len() {
            let Some((p, n)) = outward(&b, c) else { continue };
            if !gone.contains(&c) && dot(n, z) < -1.0 + 1e-12 && dot(sub(p, o), z).abs() < TOL && weld(&mut b, f, c) {
                found = Some(c);
                break;
            }
        }
        gone.extend([f, found.ok_or_else(|| e("the outline is not the face's"))?]);
    }
    if gone.is_empty() {
        return Err(e("no face to join at"));
    }
    // One shell of all those that meet now.
    let (mut solids, mut whole, mut hollows) = (Vec::new(), Vec::new(), Vec::new());
    for s in &b.solids {
        if s.iter().any(|&k| b.shells[k].iter().any(|f| gone.contains(f))) {
            whole.extend(b.shells[s[0]].iter().copied().filter(|f| !gone.contains(f)));
            hollows.extend(s[1..].iter().map(|&k| b.shells[k].clone()));
        } else {
            solids.push(s.iter().map(|&k| b.shells[k].clone()).collect::<Vec<_>>());
        }
    }
    hollows.insert(0, whole);
    solids.insert(0, hollows);
    let (mut shells, mut own) = (Vec::new(), Vec::new());
    for s in solids {
        own.push((shells.len()..shells.len() + s.len()).collect::<Vec<_>>());
        shells.extend(s);
    }
    (b.shells, b.solids) = (shells, own);
    let which: Vec<usize> = (0..b.solids.len()).collect();
    let (h, from, _) = solids_from(&b, &which);
    let (h, was) = crate::gunify::unify_where(&h, &|a, b| (from[a] < nf) != (from[b] < nf));
    let of = was.iter().map(|w| from[w[0]]).map(|f| if f < nf { (0, f) } else { (1, f - nf) }).collect();
    Ok((finish(h, Expect { volume: None, apart: false, off: OFF }).map_err(|s| e(&s))?, of))
}

/// Makes the edges round face c (of the one solid) those round face f (of the other). False, and
/// nothing changed, where the two outlines differ.
fn weld(b: &mut GBrep, f: usize, c: usize) -> bool {
    let mut g = b.clone();
    let rim = |g: &GBrep, f: usize| g.faces[f].wires.iter().flatten().map(|u| u.0).collect::<Vec<usize>>();
    if g.faces[f].wires.len() != g.faces[c].wires.len() {
        return false;
    }
    // Every corner of either outline is one of the other too.
    for (x, y) in [(f, c), (c, f)] {
        for e in rim(&g, x) {
            for v in [g.edges[e].v0, g.edges[e].v1] {
                let p = g.verts[v].p;
                if rim(&g, y).iter().any(|&i| [g.edges[i].v0, g.edges[i].v1].iter().any(|&w| dist(g.verts[w].p, p) < TOL)) {
                    continue;
                }
                let Some((i, t)) = rim(&g, y).into_iter().find_map(|i| Some((i, inside(&g.edges[i], p)?))) else { return false };
                divide(&mut g, i, t);
            }
        }
    }
    let (of, oc) = (rim(&g, f), rim(&g, c));
    if of.len() != oc.len() {
        return false;
    }
    let mut left = of;
    for e in oc {
        let Some(i) = left.iter().position(|&i| i != e && same(&g, i, e).is_some()) else { return false };
        let i = left.swap_remove(i);
        let (k, h) = same(&g, i, e).unwrap();
        // The other faces at e get i, whose parameter s belongs to k s + h of e's.
        let old = std::mem::take(&mut g.edges[e].pcs);
        for (face, p, q) in old {
            let (Some(p), Ok(q)) = (timed(&p, k, h), q.map(|q| timed(&q, k, h).ok_or(())).transpose()) else { return false };
            g.edges[i].pcs.push((face, p, q));
        }
        g.edges[i].tol = g.edges[i].tol.max(g.edges[e].tol);
        let ends = if k > 0.0 { [g.edges[i].v0, g.edges[i].v1] } else { [g.edges[i].v1, g.edges[i].v0] };
        let was = [g.edges[e].v0, g.edges[e].v1];
        for face in &mut g.faces {
            face.wires.iter_mut().flatten().filter(|u| u.0 == e).for_each(|u| *u = (i, u.1 == (k > 0.0)));
        }
        for ed in &mut g.edges {
            for v in [&mut ed.v0, &mut ed.v1] {
                if let Some(j) = was.iter().position(|w| w == v) {
                    *v = ends[j];
                }
            }
        }
    }
    *b = g;
    true
}

/// The parameter of a point well inside an edge.
fn inside(e: &GEdge, p: P3) -> Option<f64> {
    let c = e.curve.as_ref()?;
    let mut t = c.project(p, None);
    if let Some(q) = c.period() {
        t = e.t0 + (t - e.t0).rem_euclid(q);
    }
    let eps = 1e-9 * (e.t1 - e.t0);
    (t > e.t0 + eps && t < e.t1 - eps && dist(c.at(t), p) < TOL).then_some(t)
}

/// Cuts an edge in two at a parameter.
fn divide(g: &mut GBrep, i: usize, t: f64) {
    let p = g.edges[i].curve.as_ref().unwrap().at(t);
    let (v, j) = (g.verts.len(), g.edges.len());
    g.verts.push(GVert { p, ..g.verts[g.edges[i].v0].clone() });
    let mut rest = g.edges[i].clone();
    (rest.t0, rest.v0) = (t, v);
    (g.edges[i].t1, g.edges[i].v1) = (t, v);
    g.edges.push(rest);
    for w in g.faces.iter_mut().flat_map(|f| &mut f.wires) {
        *w = w.iter().flat_map(|&(e, fw)| if e != i { vec![(e, fw)] } else if fw { vec![(i, true), (j, true)] } else { vec![(j, false), (i, false)] }).collect();
    }
}

/// Whether the edges run along each other, and how: a parameter s of i is k s + h on e.
fn same(g: &GBrep, i: usize, e: usize) -> Option<(f64, f64)> {
    let (a, b) = (&g.edges[i], &g.edges[e]);
    let (c, d) = (a.curve.as_ref()?, b.curve.as_ref()?);
    let k = (b.t1 - b.t0) / (a.t1 - a.t0);
    [(k, b.t0 - k * a.t0), (-k, b.t1 + k * a.t0)].into_iter().find(|(k, h)| {
        (0..=16).all(|n| { let s = a.t0 + (a.t1 - a.t0) * n as f64 / 16.0; dist(c.at(s), d.at(k * s + h)) < TOL })
    })
}

/// The parameter curve run so that s stands where k s + h was.
fn timed(p: &PCurve, k: f64, h: f64) -> Option<PCurve> {
    Some(match p {
        PCurve::Line { o, d } => PCurve::Line { o: [o[0] + d[0] * h, o[1] + d[1] * h], d: [d[0] * k, d[1] * k] },
        PCurve::Spline { knots, poles } => {
            let (mut knots, mut poles): (Vec<f64>, Vec<P2>) = (knots.iter().map(|t| (t - h) / k).collect(), poles.to_vec());
            if k < 0.0 {
                knots.reverse();
                poles.reverse();
            }
            PCurve::Spline { knots: knots.into(), poles: poles.into() }
        }
        PCurve::Trig { o, d, x, y } => {
            if (k.abs() - 1.0).abs() > 1e-12 {
                return None;
            }
            // cos(k s + h) and sin(k s + h) by the sums of angles.
            let ((s, c), k) = (h.sin_cos(), k.signum());
            let mix = |a: f64, b: f64| -> P2 { [a * x[0] + b * y[0], a * x[1] + b * y[1]] };
            PCurve::Trig { o: [o[0] + d[0] * h, o[1] + d[1] * h], d: [d[0] * k, d[1] * k], x: mix(c, s), y: mix(-s * k, c * k) }
        }
    })
}
