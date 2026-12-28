//! An opened face that goes over smoothly into a kept one (the flat top of a box with rounded
//! edges). The opened face stays where it is and the kept one moves, so they no longer meet:
//! along their common edge the wall ends in a ribbon straight across it, from the edge to the
//! edge moved with the kept face, one thickness further in.
//!
//! Where the next wall of the opening meets the edge at an angle, its moved face ends the ribbon:
//! it takes the short side of the ribbon into its boundary, and the rim of the opened face
//! starts there. Where the opening goes on smoothly, the next ribbon follows.

use crate::gbrep::*;
use crate::geom::*;
use crate::gshell::{Kind, n_out, sdist};
use crate::gshell_joins::{Ctx, EdgeEnd, hit};
use std::f64::consts::TAU;

type R<T> = Result<T, String>;

/// An end of a ribbon.
#[derive(Clone)]
pub(crate) struct Stop {
    /// The inner side's vertex on the opened face (the other one has the old vertex' number).
    pub w: usize,
    /// Its parameter on the edge.
    pub t: f64,
    /// The wall that ends the ribbon, with its edges to the opened and to the kept face.
    pub wall: Option<(usize, EdgeEnd, EdgeEnd)>,
}

#[derive(Clone)]
pub(crate) struct Ribbon {
    pub e: usize,
    /// The opened and the kept face.
    pub o: usize,
    pub k: usize,
    /// The edge moved with the kept face.
    pub moved: Curve,
    pub ends: [Stop; 2],
}

/// Plans the ribbons along `edges`. New vertices get numbers from `base` on; returns also the
/// inner vertices found (old vertex, position) and the added vertices' positions.
pub(crate) fn plan(cx: &Ctx, edges: &[usize], base: usize, endv: &mut [[usize; 2]]) -> R<(Vec<Ribbon>, Vec<(usize, P3)>, Vec<P3>)> {
    let g = cx.g;
    let open = |f: usize| cx.open.contains(&f);
    let (mut out, mut inner, mut added): (Vec<Ribbon>, Vec<(usize, P3)>, Vec<P3>) = Default::default();
    let mut flat: Vec<(usize, usize)> = Vec::new();
    for &e in edges {
        let ed = &g.edges[e];
        let c = ed.curve.as_ref().unwrap();
        let (o, k) = if open(cx.ef[e][0].0) { (cx.ef[e][0].0, cx.ef[e][1].0) } else { (cx.ef[e][1].0, cx.ef[e][0].0) };
        let plain = matches!(c, Curve::Line { .. } | Curve::Circle { .. });
        if !plain && (!matches!(g.faces[o].surf, Surface::Plane(_)) || crate::budget::env_on!("BZK_NO_SHELL_RIBBON_FREE")) || ed.t1 <= ed.t0 {
            return Err("shell: an opened face is tangent to a kept one along a curve of this kind".into());
        }
        let moved = if plain { cx.shifted(e, k)? } else { level(cx, c, [ed.t0, ed.t1], o, k)? };
        let mut ends = Vec::new();
        for (i, v) in [ed.v0, ed.v1].into_iter().enumerate() {
            let (p, tv) = (g.verts[v].p, if i == 0 { ed.t0 } else { ed.t1 });
            // The edges and faces at the vertex.
            let at: Vec<EdgeEnd> = (0..g.edges.len()).flat_map(|x| [(x, 0), (x, 1)]).filter(|x| (if x.1 == 0 { g.edges[x.0].v0 } else { g.edges[x.0].v1 }) == v).collect();
            let mut fs: Vec<usize> = at.iter().flat_map(|x| cx.ef[x.0].iter().map(|u| u.0)).filter(|&f| f != o).collect();
            fs.sort_unstable();
            fs.dedup();
            if fs.iter().any(|&f| open(f)) {
                return Err("shell: another opened face at a tangent one".into());
            }
            let n = n_out(&g.faces[k], p, None);
            let q = madd(p, n, -cx.t);
            if fs.iter().all(|&f| sdist(&cx.surfs[f], q).is_some_and(|d| d.abs() <= cx.tol) && dot(n_out(&g.faces[f], p, None), n) > 1.0 - 1e-9) {
                // All walls go on smoothly from the opened face here.
                let w = match flat.iter().find(|x| x.0 == v) {
                    Some(x) => x.1,
                    None => {
                        added.push(p);
                        inner.push((v, q));
                        flat.push((v, base + added.len() - 1));
                        base + added.len() - 1
                    }
                };
                ends.push(Stop { w, t: tv, wall: None });
                continue;
            }
            let [x, y] = [o, k].map(|f| {
                let mut it = at.iter().filter(|x| x.0 != e && cx.ef[x.0].iter().any(|u| u.0 == f));
                match (it.next(), it.next()) {
                    (Some(&x), None) => Some(x),
                    _ => None,
                }
            });
            let (Some(x), Some(y), 3, 2) = (x, y, at.len(), fs.len()) else {
                return Err("shell: walls at the end of a tangent edge of an opened face, not built yet".into());
            };
            if cx.kinds[x.0] != Kind::Convex || cx.kinds[y.0] != Kind::Convex {
                return Err("shell: an opened face with a tangent and a concave edge at a vertex".into());
            }
            let f = if fs[0] == k { fs[1] } else { fs[0] };
            // Both long sides of the ribbon end on the moved wall.
            let w = hit(c, tv, &cx.surfs[f], cx.scale)?;
            let q = hit(&moved, moved.project(p, Some(tv)), &cx.surfs[f], cx.scale)?;
            for j in 1..4 {
                let m = add(w, mul(sub(q, w), j as f64 / 4.0));
                if !sdist(&cx.surfs[f], m).is_some_and(|d| d.abs() <= cx.tol) {
                    return Err("shell: a ribbon's side on a curved wall".into());
                }
            }
            if (dist(w, q) - cx.t).abs() > cx.tol {
                return Err("shell: a ribbon ends at a slanted wall".into());
            }
            added.push(w);
            inner.push((v, q));
            let id = base + added.len() - 1;
            endv[x.0][x.1] = id;
            ends.push(Stop { w: id, t: c.project(w, Some(tv)), wall: Some((f, x, y)) });
        }
        let b = ends.pop().unwrap();
        let ends = [ends.pop().unwrap(), b];
        let step = 10.0 * cx.tol / if let Curve::Circle { r, .. } = c { *r } else { 1.0 };
        if ends[1].t - ends[0].t < step || ends[0].t < ed.t0 - step || ends[1].t > ed.t1 + step {
            return Err("shell: a tangent edge of an opened face shrinks to nothing".into());
        }
        out.push(Ribbon { e, o, k, moved, ends });
    }
    Ok((out, inner, added))
}

/// The edge of any kind of a flat opened face o moved with the kept face k: straight down.
fn level(cx: &Ctx, c: &Curve, t: [f64; 2], o: usize, k: usize) -> R<Curve> {
    let down = |x: f64| {
        let q = c.at(t[0] + (t[1] - t[0]) * x);
        mul(n_out(&cx.g.faces[o], q, None), -cx.t)
    };
    let by = down(0.5);
    for x in [0.0, 0.13, 0.31, 0.5, 0.71, 0.87, 1.0] {
        let q = c.at(t[0] + (t[1] - t[0]) * x);
        // (The kept wall, where it was fitted, is as exact as that.)
        if dist(mul(n_out(&cx.g.faces[k], q, None), -cx.t), by) > 1e-4 * cx.t || sdist(&cx.surfs[k], add(q, by)).is_none_or(|d| d.abs() > 10.0 * cx.tol) {
            return Err("shell: an opened face that is not quite tangent to a kept one".into());
        }
    }
    Ok(c.mapped(&|x| add(x, by), &|x| x))
}

/// The surface straight across the edge, over the edge's own parameter; n is the kept face's
/// normal there.
fn surface(rb: &Ribbon, c: &Curve, n: P3) -> R<Surface> {
    match (c, &rb.moved) {
        (Curve::Line { p, d }, _) => Ok(Surface::Plane(Ax { o: *p, z: cross(*d, n), x: *d, y: n })),
        (Curve::Circle { ax, r }, Curve::Circle { ax: bx, r: s }) => {
            let h = dot(sub(bx.o, ax.o), ax.z);
            if (r - s).abs() < 1e-12 * r {
                Ok(Surface::Cyl(*ax, *r))
            } else if h.abs() < 1e-12 * r {
                Ok(Surface::Plane(*ax))
            } else {
                Err("shell: a ribbon on a cone, not built yet".into())
            }
        }
        (Curve::Nurbs(_) | Curve::Ellipse { .. }, _) => Ok(Surface::Extrusion(Box::new(c.clone()), n)),
        _ => Err("shell: a ribbon of this kind".into()),
    }
}

/// Puts the ribbons into the inner side `ig`, whose edges `rb.e` are already the moved ones.
/// Returns for each ribbon its edge on the opened face.
pub(crate) fn build(cx: &Ctx, ig: &mut GBrep, ribbons: &[Ribbon]) -> R<Vec<usize>> {
    let g = cx.g;
    // Short sides, from the opened face to the moved edge, by the old vertex.
    let mut posts: Vec<(usize, usize)> = Vec::new();
    let mut out = Vec::new();
    for rb in ribbons {
        let ed = &g.edges[rb.e];
        let c = ed.curve.as_ref().unwrap();
        let vs = [ed.v0, ed.v1];
        let line = |p: P3, q: P3| Curve::Line { p, d: unit(sub(q, p)) };
        let mut side = [0; 2];
        for i in 0..2 {
            let s = &rb.ends[i];
            side[i] = match posts.iter().find(|x| x.0 == vs[i]) {
                Some(x) if s.wall.is_none() => x.1,
                Some(_) => return Err("shell: two ribbons end at one wall".into()),
                None => {
                    let (p, q) = (ig.verts[s.w].p, ig.verts[vs[i]].p);
                    ig.edges.push(GEdge { curve: Some(line(p, q)), t0: 0.0, t1: dist(p, q), v0: s.w, v1: vs[i], tol: cx.tol, pcs: Vec::new().into() });
                    posts.push((vs[i], ig.edges.len() - 1));
                    ig.edges.len() - 1
                }
            };
            if let Some((f, x, y)) = s.wall {
                // Into the wall's boundary, between its edges to the opened and the kept face.
                let id = side[i];
                let done = ig.faces[f].wires.iter_mut().any(|w| {
                    let n = w.len();
                    let at = (0..n).find_map(|k| {
                        let ((a, af), (b, bf)) = (w[k], w[(k + 1) % n]);
                        let (a, b) = ((a, af as usize), (b, !bf as usize));
                        if (a, b) == (x, y) { Some((k, true)) } else if (a, b) == (y, x) { Some((k, false)) } else { None }
                    });
                    at.map(|(k, fw)| w.insert(k + 1, (id, fw))).is_some()
                });
                if !done {
                    return Err("shell: a ribbon's wall does not go round its end".into());
                }
                if !matches!(ig.faces[f].surf, Surface::Plane(_)) {
                    let re = &ig.edges[id];
                    let hint = g.edges[x.0].pcs.iter().find(|p| p.0 == f).map(|p| p.1.at(if x.1 == 0 { g.edges[x.0].t0 } else { g.edges[x.0].t1 }));
                    let pc = pcurve(re.curve.as_ref().unwrap(), re.t0, re.t1, &ig.faces[f].surf, 1e-9 * cx.scale, hint).0;
                    ig.edges[id].pcs.push((f, pc, None));
                }
            }
        }
        // The edge itself, as far as the opening goes: the opened face's side of the ribbon.
        let pcs: Vec<_> = ed.pcs.iter().filter(|x| x.0 == rb.o).cloned().collect();
        let (t0, t1) = (rb.ends[0].t, rb.ends[1].t);
        ig.edges.push(GEdge { curve: Some(c.clone()), t0, t1, v0: rb.ends[0].w, v1: rb.ends[1].w, tol: ed.tol.max(cx.tol), pcs: pcs.into() });
        let top = ig.edges.len() - 1;
        let u = ig.faces[rb.o].wires.iter_mut().flatten().find(|u| u.0 == rb.e).ok_or("shell: a tangent edge lost")?;
        u.0 = top;
        let along_o = u.1 ^ ig.faces[rb.o].rev;
        // Outward for the inner side: from the opened face over to the kept one.
        let m = 0.5 * (t0 + t1);
        let (p, tan) = c.d1(m);
        let n = n_out(&g.faces[rb.k], p, None);
        let out_dir = cross(mul(unit(tan), if along_o { 1.0 } else { -1.0 }), n);
        let surf = surface(rb, c, n)?;
        let uvm = surf.invert(madd(p, n, -0.5 * cx.t), None);
        let rev = dot(surf.normal(uvm[0], uvm[1]), out_dir) < 0.0;
        // Seen from outside: along the top against the opened face's way, then round.
        let round = if along_o {
            [(top, false), (side[0], true), (rb.e, true), (side[1], false)]
        } else {
            [(top, true), (side[1], true), (rb.e, false), (side[0], false)]
        };
        let mut w = round.to_vec();
        if rev {
            w.reverse();
            w.iter_mut().for_each(|u| u.1 = !u.1);
        }
        let fi = ig.faces.len();
        ig.faces.push(GFace { surf: surf.clone(), rev, wires: vec![w.clone()].into(), tol: cx.tol, tag: 0 });
        out.push(top);
        if matches!(surf, Surface::Plane(_)) {
            if side[0] == side[1] {
                return Err("shell: a flat ribbon all the way round".into());
            }
            continue;
        }
        // On a cylinder: along the edge the angle, across it straight up or down.
        let high = |q: P3| surf.invert(q, Some([m, 0.0]))[1];
        let (h0, h1) = (high(ig.verts[rb.ends[0].w].p), high(ig.verts[vs[0]].p));
        ig.edges[top].pcs.push((fi, PCurve::Line { o: [0.0, h0], d: [1.0, 0.0] }, None));
        let me = &ig.edges[rb.e];
        // The moved circle shares the edge's frame; its range may start elsewhere.
        let off = surf.invert(me.curve.as_ref().unwrap().at(0.5 * (me.t0 + me.t1)), Some([m, 0.0]))[0] - 0.5 * (me.t0 + me.t1);
        ig.edges[rb.e].pcs.push((fi, PCurve::Line { o: [off, h1], d: [1.0, 0.0] }, None));
        for i in 0..2 {
            if i == 1 && side[0] == side[1] {
                continue;
            }
            let l = ig.edges[side[i]].t1;
            let at = |t: f64| PCurve::Line { o: [t, h0], d: [0.0, (h1 - h0) / l] };
            let pcs = if side[0] == side[1] {
                // A ribbon all the way round: its short side is a seam, first the forward use.
                // It lies at the end the long side before that use runs to.
                let k = w.iter().position(|u| u.0 == side[0] && u.1).ok_or("shell: a seam used once")?;
                let up = w[(k + 3) % 4].1;
                if (t1 - t0 - TAU).abs() > 1e-9 && matches!(c, Curve::Circle { .. }) {
                    return Err("shell: a closed ribbon that is no circle".into());
                }
                if up { (at(t1), Some(at(t0))) } else { (at(t0), Some(at(t1))) }
            } else {
                (at([t0, t1][i]), None)
            };
            ig.edges[side[i]].pcs.push((fi, pcs.0, pcs.1));
        }
    }
    Ok(out)
}
