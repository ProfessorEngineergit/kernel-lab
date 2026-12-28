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
                n == m && dot(*w, *z) < -1.0 + 1e-12 && dot(sub(*p, *o), *z).abs() < TOL && {
                    let theirs = rim(b, *k);
                    rim(a, *f).iter().any(|x| theirs.iter().any(|y| dist(*x, *y) < TOL))
                }
            })
        })
        .map(|x| x.0)
        .collect();
    if on.is_empty() {
        return None;
    }
    match joined_from(a, &on, b) {
        Ok(r) => Some(r),
        Err(e) => {
            if crate::budget::debug_on() {
                eprintln!("sewn: {e}");
            }
            None
        }
    }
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
