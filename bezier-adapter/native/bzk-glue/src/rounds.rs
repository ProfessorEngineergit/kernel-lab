//! Rounds the rolling ball has no room for: larger than the faces beside the edge, or ending
//! exactly on a neighbouring edge.

use crate::combine::combine;
use crate::evolve::{settle, Traced};
use crate::facts::flat;
use crate::general;
use crate::store::*;
use bzk::gbool::BoolOp;
use bzk::gbrep::*;
use bzk::gcreate::{extrude, Profile, Seg2};
use bzk::geom::*;

/// How much smaller a round that ends exactly on another edge is made. Far below what a part can
/// show, and the round then keeps to its faces.
const TOUCHING: f64 = 1e-3;

/// Rounds edges by a radius. Where the ball does not fit: for one straight edge between flat
/// faces the round that takes those over, elsewhere one just short of touching the next edge.
pub fn round(target: f64, ids: &[f64], r: f64, out: &mut Vec<f64>) -> R<()> {
    let ball = |r: f64, out: &mut Vec<f64>| general::edit(target, ids, out, |g, e| bzk::gfillet::blend(g, e, r, true));
    let Err(refused) = ball(r, out) else { return Ok(()) };
    let g = body(target)?;
    if let &[e] = picks(&g, ids)?.edges.as_slice() {
        if let Some((s, tool)) = overflow(&g, e, r) {
            if past(&g, s, &tool, out).is_ok() {
                return Ok(());
            }
        }
    }
    if r > 2.0 * TOUCHING && ball(r - TOUCHING, out).is_ok() {
        return Ok(());
    }
    Err(refused)
}

/// The solid with the edge, and the material between the edge and the cylinder that touches the
/// planes of both faces, running past the edge's ends. None unless the edge is straight and
/// stands out between two flat faces.
fn overflow(g: &GBrep, e: usize, r: f64) -> Option<(usize, GBrep)> {
    let ed = &g.edges[e];
    let Some(Curve::Line { .. }) = ed.curve else { return None };
    let uses: Vec<(usize, bool)> = g.faces.iter().enumerate().flat_map(|(f, x)| x.wires.iter().flatten().filter(|u| u.0 == e).map(move |u| (f, u.1))).collect();
    let &[(a, forward), (b, _)] = uses.as_slice() else { return None };
    let (n1, n2) = (flat(g, a)?, flat(g, b)?);
    let (p, q) = (g.verts[ed.v0].p, g.verts[ed.v1].p);
    let span = dist(p, q);
    let along = mul(sub(q, p), 1.0 / span);
    // Into the first face from the edge: the wire has the face on its left.
    let into = mul(cross(n1, along), if forward { 1.0 } else { -1.0 });
    let k = dot(n1, n2);
    if dot(into, n2) > -1e-9 || 1.0 + k < 1e-9 {
        return None;
    }
    // From the edge to the circle's centre, `r` inside both planes.
    let inward = mul(add(n1, n2), -r / (1.0 + k));
    let origin = madd(p, along, -(r + span));
    let x = unit(inward);
    let y = cross(along, x);
    let flat = |v: P3| [dot(v, x), dot(v, y)];
    // A little outside the corner, so that no side of the tool lies in a face.
    let corner = flat(mul(inward, -0.05));
    let [t1, t2] = [n1, n2].map(|n| flat(madd(inward, n, r)));
    let mid = [len(inward) - r, 0.0];
    let loops = vec![vec![Seg2::Line { a: corner, b: t1 }, Seg2::Arc { a: t1, m: mid, b: t2 }, Seg2::Line { a: t2, b: corner }]];
    let tool = extrude(&Profile { o: origin, n: along, x, loops }, 2.0 * r + 3.0 * span).ok()?;
    let s = g.solids.iter().position(|shells| shells.iter().any(|&sh| g.shells[sh].contains(&a)))?;
    Some((s, tool))
}

/// Cuts the tool from one solid of a body, and keeps the result.
fn past(g: &GBrep, s: usize, tool: &GBrep, out: &mut Vec<f64>) -> R<()> {
    let one = Traced::some(g, &[s], 0);
    let cut = combine(&one.g, tool, BoolOp::Cut, false)?;
    let volume = |g: &GBrep| bzk::gmass::props(g).map_or(0.0, |p| p.volume.abs());
    if !(volume(&cut.g) > 1e-6 * volume(&one.g)) {
        return Err("the round would take the whole part away".into());
    }
    let from = cut.from.into_iter().map(|ps| ps.into_iter().flat_map(|(side, f)| if side == 0 { one.from[f].clone() } else { vec![(1, f)] }).collect()).collect();
    let mut parts: Vec<Traced> = (0..g.solids.len()).map(|k| Traced::some(g, &[k], 0)).collect();
    parts[s] = Traced { g: cut.g, from };
    settle(out, &[(g, true), (tool, false)], Traced::join(parts));
    Ok(())
}
