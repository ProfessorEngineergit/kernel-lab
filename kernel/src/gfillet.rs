//! Fillets and chamfers of straight convex edges between two planar faces, built directly on the
//! B-rep (DESIGN.md, "Edge blends on general B-reps").
//!
//! For an edge between planes F1 and F2 with interior angle theta, a fillet of radius r is the
//! cylinder tangent to both planes: it touches them along lines L1, L2 parallel to the edge at
//! r / tan(theta / 2) from it. F1 and F2 lose the strip up to L1 and L2; at each end of the edge
//! the third face G (the vertex must join exactly three faces, all planar there) loses its corner
//! and gains the curve where the cylinder meets G (an ellipse arc, a circle arc when G is normal
//! to the edge). A chamfer is the same with the plane through L1 and L2 and a straight cut in G.
//! Blended edges must not share a vertex. Anything else is refused.

mod faces;
pub use faces::blend_faces;

use crate::gfillet_chain::failed::{self, left, others};
use crate::gbool::{local2, Use};
use crate::gbrep::*;
use crate::geom::*;

type R<T> = Result<T, String>;

/// Faces using an edge: (face, wire, position, forward).
fn edge_uses(g: &GBrep, e: usize) -> Vec<(usize, usize, usize, bool)> {
    let mut v = Vec::new();
    for (fi, f) in g.faces.iter().enumerate() {
        for (wi, w) in f.wires.iter().enumerate() {
            for (k, &(x, fw)) in w.iter().enumerate() {
                if x == e {
                    v.push((fi, wi, k, fw));
                }
            }
        }
    }
    v
}

fn plane_of(f: &GFace) -> Option<(Ax, P3)> {
    match &f.surf {
        Surface::Plane(ax) => Some((*ax, if f.rev { mul(ax.z, -1.0) } else { ax.z })),
        _ => None,
    }
}

/// Intersection of the line p + s d with the line q + t e (coplanar): (s, t).
fn line_line(p: P3, d: P3, q: P3, e: P3) -> Option<(f64, f64)> {
    // p + s d = q + t e, least squares.
    let w = sub(q, p);
    let (dd, de, ee) = (dot(d, d), dot(d, e), dot(e, e));
    let det = dd * ee - de * de;
    if det.abs() < 1e-14 * dd * ee {
        return None;
    }
    let (wd, we) = (dot(w, d), dot(w, e));
    let s = (wd * ee - we * de) / det;
    let t = (wd * de - we * dd) / det;
    Some((s, t))
}

struct Blend {
    e: usize,
    /// Faces and their outward normals; in-face directions from the edge into each face.
    f: [usize; 2],
    d: [P3; 2],
    /// Edge direction (of the edge's curve) and its points at the ends.
    dir: P3,
    p: [P3; 2],
    /// Offset of the tangent lines from the edge in each face.
    t: f64,
}

/// One end of a blended edge: the end face and the two side edges, trimmed.
struct End {
    g: usize,
    /// Side edge in face f[i] at this end and the parameter where it meets the tangent line.
    side: [(usize, f64); 2],
    /// The points on the tangent lines.
    q: [P3; 2],
}

/// Blends (fillet: rolling ball of radius `size`; chamfer: equal distance `size`) the given
/// edges of g.
pub fn blend(g: &GBrep, edges: &[usize], size: f64, fillet: bool) -> R<GBrep> {
    let _budget = crate::budget::guard();
    failed::forget();
    let _cuts = crate::gbool_memory::start();
    let made = |es: &[usize]| blend_any(g, es, size, fillet).and_then(|r| settled(g, r));
    // Part of a rim that goes on without a turn: all of it (off: BZK_NO_BLEND_ROUND_RIM).
    let rim = if crate::budget::env_on!("BZK_NO_BLEND_ROUND_RIM") { Vec::new() } else { crate::gfillet_chain::round_rim(g, edges) };
    let (r, edges) = match if rim.len() > edges.len() { made(&rim).ok().filter(|r| changed_far(g, r, &rim, size).is_empty()) } else { None } {
        Some(r) => (Ok(r), &rim[..]),
        None => {
            failed::afresh();
            let r = made(edges).map_err(failed::first);
            // Parted at a seam that runs close by the end of an edge, a bevel may not join its neighbour.
            (if fillet { r } else { r.or_else(|e| crate::gfillet_chain::in_one(|| made(edges)).map_err(|_| e)) }, edges)
        }
    };
    let r = match r {
        Err(e) if !fillet => {
            let _part = others(&e);
            let same: Vec<(usize, Option<usize>)> = edges.iter().map(|&e| (e, None)).collect();
            let through = crate::gfillet_through::bevel(g, &same, size, None).or_else(|| crate::gfillet_through::divided(g, edges, size, &|g, es| blend_any(g, es, size, false)));
            through.unwrap_or(Err(e.clone())).and_then(|r| settled(g, r)).map_err(|x| {
                if debug() {
                    eprintln!("straight on: {x}");
                }
                e
            })?
        }
        r => r?,
    };
    if let Some(&e) = changed_far(g, &r, edges, size).first() {
        if debug() {
            let ed = &g.edges[e];
            eprintln!("changed far from the blend: edge {e} at {:?}", ed.curve.as_ref().map(|c| c.at(0.5 * (ed.t0 + ed.t1))));
        }
        return Err("blend: it would change the solid far from the edge".into());
    }
    Ok(r)
}

/// The edges out of the reach of a blend that are not in its result: what it must not touch.
fn changed_far(g: &GBrep, r: &GBrep, edges: &[usize], size: f64) -> Vec<usize> {
    let run = crate::gfillet_chain::wide(|| crate::gfillet_chain::onward(g, edges));
    gone(g, r, &|_, p| run.iter().any(|&u| within(&g.edges[u], p, 6.0 * size)))
}

/// Whether the edge comes this near to the point.
fn within(ed: &GEdge, p: P3, d: f64) -> bool {
    ed.curve.as_ref().is_some_and(|c| {
        let t = c.project(p, None);
        let t = if let Some(w) = c.period() { t + w * ((0.5 * (ed.t0 + ed.t1) - t) / w).round() } else { t };
        [t.clamp(ed.t0.min(ed.t1), ed.t0.max(ed.t1)), ed.t0, ed.t1].iter().any(|&t| dist(c.at(t), p) <= d)
    })
}

/// The edges of g that are not in r, except where they may change.
pub(crate) fn gone(g: &GBrep, r: &GBrep, may: &dyn Fn(usize, P3) -> bool) -> Vec<usize> {
    // Most edges are there as they were: their middles are.
    let mut middles: Vec<P3> = r.edges.iter().filter_map(|ed| ed.curve.as_ref().map(|c| c.at(0.5 * (ed.t0 + ed.t1)))).collect();
    middles.sort_unstable_by(|a, b| a[0].total_cmp(&b[0]));
    let kept = |p: P3| middles[middles.partition_point(|q| q[0] < p[0] - 1e-6)..].iter().take_while(|q| q[0] <= p[0] + 1e-6).any(|q| dist(*q, p) <= 1e-6);
    (0..g.edges.len())
        .filter(|&e| {
            let ed = &g.edges[e];
            let Some(c) = &ed.curve else { return false };
            if kept(c.at(0.5 * (ed.t0 + ed.t1))) {
                return false;
            }
            // Most of the others are shorter now: the edge that ends where they do holds them.
            let pts = [0.31, 0.5, 0.69].map(|x| c.at(ed.t0 + (ed.t1 - ed.t0) * x));
            let off = |o: &GEdge| 1e-6 + ed.tol + o.tol;
            let mut left: Vec<P3> = pts.into_iter().filter(|&p| !may(e, p)).collect();
            if left.is_empty() {
                return false;
            }
            let own = [ed.v0, ed.v1].map(|v| g.verts[v].p);
            let meets = |o: &GEdge| [o.v0, o.v1].iter().any(|&v| own.iter().any(|&q| dist(r.verts[v].p, q) < off(o)));
            left.retain(|&p| !r.edges.iter().any(|o| meets(o) && within(o, p, off(o))));
            // (A seam may move, and an edge between two parts of one surface go.)
            !left.is_empty() && !smooth_edge(g, e) && left.iter().any(|&p| !r.edges.iter().any(|o| within(o, p, off(o))))
        })
        .collect()
}

/// The finished solid: without faces that have no width, and with boundaries that touch sharing the point.
fn settled(g: &GBrep, r: GBrep) -> R<GBrep> {
    if !r.in_numbers() {
        if debug() {
            let bad = |t: String| t.contains("NaN") || t.contains("inf");
            r.verts.iter().enumerate().filter(|(_, v)| bad(format!("{:?}", v.p))).for_each(|(i, _)| eprintln!("no number: vertex {i}"));
            r.edges.iter().enumerate().filter(|(_, e)| bad(format!("{:?} {} {}", e.curve, e.t0, e.t1))).for_each(|(i, e)| eprintln!("no number: edge {i} {}..{} {:.300}", e.t0, e.t1, format!("{:?}", e.curve)));
            r.faces.iter().enumerate().filter(|(_, f)| bad(format!("{:?}", f.surf))).for_each(|(i, f)| eprintln!("no number: face {i} {:.300}", format!("{:?}", f.surf)));
        }
        return Err("blend: a place that is no number".into());
    }
    crate::gtouch::welded(g, crate::gnarrow::without(r)?).map_err(|e| format!("blend: {}", e.trim_start_matches("blend: ")))
}

fn blend_any(g: &GBrep, edges: &[usize], size: f64, fillet: bool) -> R<GBrep> {
    blend_ways(g, edges, size, fillet, true)
}

/// `end`: whether an end of the solid in the way may be moved.
fn blend_ways(g: &GBrep, edges: &[usize], size: f64, fillet: bool, end: bool) -> R<GBrep> {
    // Several picks may hit one edge.
    let mut edges = edges.to_vec();
    edges.sort_unstable();
    edges.dedup();
    let whole = |g: &GBrep, edges: &[usize]| {
        let closed = |e: usize| g.edges[e].v0 == g.edges[e].v1;
        if !edges.iter().any(|&e| closed(e)) || crate::budget::env_on!("BZK_NO_BLEND_THIRDS") {
            return blend_kinds(g, edges, size, fillet);
        }
        let divided = || {
            let (h, es) = thirds(g, edges);
            blend_kinds(&h, &es, size, fillet)
        };
        // No run goes round a closed edge that is whole; circles have a way of their own
        // (off: BZK_NO_BLEND_THIRDS_FIRST).
        if edges.iter().any(|&e| closed(e) && !matches!(g.edges[e].curve, Some(Curve::Circle { .. }))) && !crate::budget::env_on!("BZK_NO_BLEND_THIRDS_FIRST") {
            return divided().or_else(|e| blend_kinds(g, edges, size, fillet).map_err(|_| e));
        }
        blend_kinds(g, edges, size, fillet).or_else(|_| divided())
    };
    // Walls over an outline of short spline pieces have a face for each. A blend wider than they are would
    // run into every border between them: there the walls are made one first, elsewhere where nothing else
    // helps (off: BZK_NO_BLEND_SMOOTH_WALLS).
    let run = crate::gfillet_chain::wide(|| crate::gfillet_chain::onward(g, &edges));
    let narrow = run.len() > 2 && run.iter().any(|&e| g.edges[e].v0 != g.edges[e].v1 && dist(g.verts[g.edges[e].v0].p, g.verts[g.edges[e].v1].p) < size);
    let smooth = || {
        if crate::budget::env_on!("BZK_NO_BLEND_SMOOTH_WALLS") {
            return None;
        }
        let h = crate::gsmooth::walls(g, &run)?;
        let mut es: Vec<usize> = edges.iter().map(|&e| mark(g, e).and_then(|m| find_mark(&h, m))).collect::<Option<_>>()?;
        es.sort_unstable();
        es.dedup();
        let r = crate::gextend::straight_first(|| whole(&h, &es));
        if debug() {
            eprintln!("smooth walls: {} faces from {}: {:?}", h.faces.len(), g.faces.len(), r.as_ref().map(|_| ()));
        }
        r.ok()
    };
    crate::gfillet_cut::over_rim(None);
    // A run that goes on smoothly is blended whole: on another solid its edges may not go on in each other.
    let all = |h: &GBrep| !run.iter().filter_map(|&e| mark(g, e)).any(|m| find_mark(h, m).is_some());
    let past = || {
        let again = |g: &GBrep, es: &[usize]| blend_ways(g, es, size, fillet, false);
        if end { crate::gfillet_cut::widened(g, &edges, size, &again).filter(all).or_else(|| crate::gfillet_cut::past_end(g, &edges, size, &again).filter(all)) } else { None }
    };
    if narrow {
        if let Some(h) = smooth().or_else(past) {
            return Ok(h);
        }
    }
    let mut r = whole(g, &edges);
    let _part = r.as_ref().err().and_then(|e| others(e));
    if r.is_err() {
        if let Some(h) = past().or_else(|| if narrow { None } else { smooth() }) {
            return Ok(h);
        }
        if let Some(h) = if end { crate::gfillet_cut::on_floor(g, &edges, &|g, es| blend_ways(g, es, size, fillet, false)).filter(all) } else { None } {
            return Ok(h);
        }
    }
    if r.is_err() && !crate::budget::env_on!("BZK_NO_BLEND_SEAMS") {
        // The seam of a round face may be what is in the way.
        if let Some(h) = crate::gseam::into_gaps(g) {
            r = whole(&h, &edges).or(r);
        }
        if r.is_err() {
            if let Some((h, es)) = crate::gseam::reseated(g, &edges) {
                r = whole(&h, &es).or(r);
            }
        }
    }
    if r.is_ok() || crate::budget::env_on!("BZK_NO_BLEND_JOINED") {
        return r;
    }
    // An edge in several pieces, as earlier rounds leave it: again with it whole.
    let mut h = g.clone();
    crate::gunify::edges(&mut h, sizes(g).0);
    compact(&mut h);
    if h.edges.len() == g.edges.len() {
        return r;
    }
    let mut es: Vec<usize> = edges.iter().filter_map(|&e| mark(g, e)).filter_map(|m| find_mark(&h, m)).collect();
    es.sort_unstable();
    es.dedup();
    blend_kinds(&h, &es, size, fillet).or(r)
}

/// The solid with those of the edges that are closed (the rim of a hole in a slanted or a round face) in three
/// pieces, as a run of edges, and the edges to blend there.
fn thirds(g: &GBrep, edges: &[usize]) -> (GBrep, Vec<usize>) {
    let mut h = g.clone();
    let mut es = edges.to_vec();
    for &e in edges.iter().filter(|&&e| g.edges[e].v0 == g.edges[e].v1) {
        let ed = g.edges[e].clone();
        let Some(c) = &ed.curve else { continue };
        let at = [1.0, 2.0].map(|k| ed.t0 + (ed.t1 - ed.t0) * k / 3.0);
        let [a, b] = at.map(|t| {
            h.verts.push(GVert { p: c.at(t), tol: ed.tol });
            h.verts.len() - 1
        });
        let n = h.edges.len();
        h.edges[e] = GEdge { v1: a, t1: at[0], ..ed.clone() };
        h.edges.push(GEdge { v0: a, v1: b, t0: at[0], t1: at[1], ..ed.clone() });
        h.edges.push(GEdge { v0: b, t0: at[1], ..ed.clone() });
        es.extend([n, n + 1]);
        for w in h.faces.iter_mut().flat_map(|f| &mut f.wires) {
            while let Some(k) = w.iter().position(|u| u.0 == e && !w.iter().any(|x| x.0 == n && x.1 == u.1)) {
                let fw = w[k].1;
                let new = if fw { [(e, true), (n, true), (n + 1, true)] } else { [(n + 1, false), (n, false), (e, false)] };
                w.splice(k..=k, new);
            }
        }
    }
    (h, es)
}

fn blend_kinds(g: &GBrep, edges: &[usize], size: f64, fillet: bool) -> R<GBrep> {
    let (inner, outer): (Vec<usize>, Vec<usize>) = edges.iter().partition(|&&e| inner_edge(g, e) == Some(true));
    if inner.is_empty() {
        return blend_outer(g, edges, size, fillet);
    }
    if outer.is_empty() {
        return blend_inner(g, edges, size, fillet);
    }
    // Both kinds: the convex ones first, so that a concave edge goes on round a rounded corner.
    let marks = |es: &[usize]| es.iter().filter_map(|&e| mark(g, e)).collect::<Vec<_>>();
    let again = |h: &GBrep, m0: &[usize]| -> R<Vec<usize>> {
        let mut v = marks(m0).into_iter().map(|m| find_mark(h, m).ok_or_else(|| "blend: an edge is gone after the others".to_string())).collect::<R<Vec<_>>>()?;
        v.sort_unstable();
        v.dedup();
        // The first blends may join picked edges smoothly to others that the run did not reach before.
        let onward = |g: &GBrep, es: &[usize]| crate::gfillet_chain::wide(|| crate::gfillet_chain::onward(g, es));
        let own = onward(g, m0);
        let more = onward(h, &v).into_iter().filter_map(|e| mark(h, e)).filter_map(|m| find_mark(g, m)).any(|e| !own.contains(&e));
        if more && !crate::budget::env_on!("BZK_NO_BLEND_ONWARD") {
            return Err("blend: the blends of the other edges lead on to edges not picked".into());
        }
        Ok(v)
    };
    // The first blends lengthen sharp edges past their old corners, in a piece of its own: where the second
    // ones would end on such a piece they do with the edge whole, which comes first (off: BZK_NO_BLEND_BETWEEN_JOINED).
    let then = |h: GBrep, m0: &[usize], blend: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>| {
        let plain = |h: &GBrep| again(h, m0).and_then(|es| blend(h, &es));
        if crate::budget::env_on!("BZK_NO_BLEND_BETWEEN_JOINED") {
            return plain(&h);
        }
        let mut k = h.clone();
        crate::gunify::edges(&mut k, sizes(g).0);
        compact(&mut k);
        if k.edges.len() == h.edges.iter().enumerate().filter(|x| !edge_uses(&h, x.0).is_empty()).count() {
            return plain(&h);
        }
        plain(&k).or_else(|_| plain(&h))
    };
    let first = blend_outer(g, &outer, size, fillet).and_then(|h| then(h, &inner, &|h, es| blend_inner(h, es, size, fillet)));
    first.or_else(|e| blend_inner(g, &inner, size, fillet).and_then(|h| then(h, &outer, &|h, es| blend_outer(h, es, size, fillet))).map_err(|_| e))
}

/// Whether the solid fills more than half of the space round an edge, in its middle.
pub(crate) fn inner_edge(g: &GBrep, e: usize) -> Option<bool> {
    let ed = &g.edges[e];
    let (p, t) = ed.curve.as_ref()?.d1(0.5 * (ed.t0 + ed.t1));
    let us = edge_uses(g, e);
    let [a, b] = us[..] else { return None };
    let n = |f: usize| crate::gfillet_chain::out_n(g, f, p);
    let (na, nb) = (n(a.0)?, n(b.0)?);
    // The face lies to the left of its boundary seen from the surface's own normal.
    let s = if a.3 != g.faces[a.0].rev { 1.0 } else { -1.0 };
    Some(dot(cross(na, mul(unit(t), s)), nb) > 1e-9)
}

/// Whether the faces beside an edge go over into each other in its middle.
pub(crate) fn smooth_edge(g: &GBrep, e: usize) -> bool {
    let Some((p, _)) = mark(g, e) else { return false };
    let us = edge_uses(g, e);
    let [a, b] = us[..] else { return false };
    let n = |f: usize| crate::gfillet_chain::out_n(g, f, p);
    matches!((n(a.0), n(b.0)), (Some(x), Some(y)) if dot(x, y) > 1.0 - 1e-12)
}

/// Blends of concave edges: those of what lies outside of the solid, where they are convex.
fn blend_inner(g: &GBrep, edges: &[usize], size: f64, fillet: bool) -> R<GBrep> {
    crate::gfillet_cut::in_way(None);
    let _left = left();
    blend_turned(g, edges, size, fillet).or_else(|e| {
        let _part = others(&e);
        crate::gfillet_cut::over(g, edges, size, fillet, true, &|g, es| blend_turned(g, es, size, fillet)).ok_or(e)
    })
}

fn blend_turned(g: &GBrep, edges: &[usize], size: f64, fillet: bool) -> R<GBrep> {
    let turned = |mut g: GBrep| {
        g.faces.iter_mut().for_each(|f| f.rev = !f.rev);
        g
    };
    // What would go under a boss there hangs over a hole or over the border of the solid here.
    crate::gfillet_cut::keeping_bosses(|| blend_plain(&turned(g.clone()), edges, size, fillet)).map(turned)
}

/// The middle of an edge and its direction there, to find it again.
pub(crate) fn mark(g: &GBrep, e: usize) -> Option<(P3, P3)> {
    let ed = &g.edges[e];
    ed.curve.as_ref().map(|c| c.d1(0.5 * (ed.t0 + ed.t1))).map(|(p, t)| (p, unit(t)))
}

pub(crate) fn find_mark(g: &GBrep, (p, t): (P3, P3)) -> Option<usize> {
    let tol = sizes(g).1;
    (0..g.edges.len()).find(|&e| {
        let ed = &g.edges[e];
        ed.curve.as_ref().is_some_and(|c| {
            let (d, x) = crate::gbool::near_curve(c, ed.t0, ed.t1, p);
            d <= tol && len(cross(unit(c.d1(x).1), t)) < 1e-6
        })
    })
}

/// Blends convex edges. A run ends where the edge turns by more than 0.08 degrees; where no end can be made
/// there, because the faces beside it turn as little, it goes on over it (off: BZK_NO_BLEND_WIDE_TURNS).
pub(crate) fn blend_plain(g: &GBrep, edges: &[usize], size: f64, fillet: bool) -> R<GBrep> {
    let r = blend_ending(g, edges, size, fillet).and_then(|h| forward(g, h));
    if r.is_ok() || !wide_turns() {
        return r;
    }
    let (scale, tol) = sizes(g);
    let shape = crate::gfillet_chain::Shape { size, fillet, legs: None, taper: None };
    let w = crate::gfillet_chain::wide(|| crate::gextend::either_way(|| crate::gfillet_chain::blend(g, edges, &shape, scale, tol, true))).and_then(|h| forward(g, h));
    if let (Err(e), true) = (&w, debug()) {
        eprintln!("over slight turns: {e}");
    }
    w.or(r)
}

/// A blend as long as an edge that runs into it, or longer, leaves that edge running backwards.
fn forward(g: &GBrep, mut h: GBrep) -> R<GBrep> {
    // (A straight one of no length at all goes with what `gnarrow.rs` clears away.)
    let back = |g: &GBrep| g.edges.iter().any(|e| e.t0 >= e.t1 && match e.curve { None => false, Some(Curve::Line { .. }) => e.t0 - e.t1 > 1e-9, _ => true });
    if back(&h) && !back(g) && !crate::budget::env_on!("BZK_NO_BLEND_FORWARD") {
        return Err("blend: the blend uses up a side edge".into());
    }
    // Its border may just reach another boundary.
    crate::gbool::corners_where_touching(&mut h, sizes(g).0);
    Ok(h)
}

/// Those, and where something is in the way, round it (gfillet_cut.rs).
fn blend_outer(g: &GBrep, edges: &[usize], size: f64, fillet: bool) -> R<GBrep> {
    let outer = || {
        crate::gfillet_cut::in_way(None);
        let _left = left();
        blend_plain(g, edges, size, fillet).or_else(|e| {
            let _part = others(&e);
            crate::gfillet_cut::over(g, edges, size, fillet, false, &|g, es| blend_plain(g, es, size, fillet)).ok_or(e)
        })
    };
    if fillet || crate::budget::env_on!("BZK_NO_BOSS_IN_WAY") {
        return outer();
    }
    crate::gfillet_cut::keeping_bosses(outer).or_else(|e| if e.contains("a boss stands over the chamfer") { outer() } else { Err(e) })
}

fn wide_turns() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_WIDE_TURNS").is_none())
}

fn blend_ending(g: &GBrep, edges: &[usize], size: f64, fillet: bool) -> R<GBrep> {
    if let &[edge] = edges {
        if matches!(g.edges[edge].curve, Some(Curve::Circle { .. })) {
            // A plain hole or boss; else, or over an arc, as a run.
            let r = crate::grim::blend(g, edge, size, fillet);
            if r.is_ok() || !crate::gfillet_chain::rounds_on() {
                return r;
            }
        }
    }
    let (scale, tol) = sizes(g);
    // Runs that go on over tangent edges first (gfillet_chain.rs). Single edges with three edges at
    // each end, corners and mitres are built directly; other ends by the walk of the runs.
    let shape = crate::gfillet_chain::Shape { size, fillet, legs: None, taper: None };
    let chain = |continued| crate::gextend::either_way(|| crate::gfillet_chain::blend(g, edges, &shape, scale, tol, continued));
    if chain_first() {
        return chain(false);
    }
    if chain_on() {
        match chain(true) {
            Ok(r) => return Ok(r),
            Err(e) => {
                if debug() {
                    eprintln!("runs first: {e}");
                }
                // The direct construction ends at the picked edges: only where no run goes on.
                if e != crate::gfillet_chain::ENDS_HERE && whole_runs() {
                    return chain(false);
                }
            }
        }
    }
    match direct(g, edges, size, fillet, scale, tol) {
        Err(e) if chain_on() => chain(false).map_err(|c| if debug() { format!("{c} ({e})") } else { c }),
        r => r,
    }
}

fn debug() -> bool {
    std::env::var_os("BZK_DEBUG_BLEND").is_some()
}

/// A run that goes on is followed to its end or refused (off: BZK_NO_BLEND_WHOLE_RUNS).
fn whole_runs() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_WHOLE_RUNS").is_none())
}

/// The model's size and the tolerance that goes with it.
fn sizes(g: &GBrep) -> (f64, f64) {
    let (lo, hi) = crate::gprim::bbox(g);
    let scale = dist(lo, hi).max(1e-9);
    (scale, (1e-9 * scale).max(1e-7))
}

/// How far a chamfer goes on the second face.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Other {
    /// The distance from the edge.
    Leg(f64),
    /// The angle between the chamfer and the first face, in radians.
    Angle(f64),
}

/// Chamfers edges with two legs. Each edge comes with one of its two faces: there the chamfer starts at
/// distance `first` from the edge. Runs over tangent edges are followed as in `blend`, with the
/// first leg on the same side.
pub fn chamfer(g: &GBrep, edges: &[(usize, usize)], first: f64, other: Other) -> R<GBrep> {
    let _budget = crate::budget::guard();
    let second = match other {
        Other::Leg(l) if !(l > 0.0 && l.is_finite()) => return Err("blend: a chamfer's leg must be positive".into()),
        Other::Leg(l) => crate::gfillet_chain::Second::Leg(l),
        Other::Angle(a) => crate::gfillet_chain::Second::Angle(a),
    };
    if !(first > 0.0 && first.is_finite()) {
        return Err("blend: a chamfer's leg must be positive".into());
    }
    let (scale, tol) = sizes(g);
    let picks: Vec<usize> = edges.iter().map(|x| x.0).collect();
    let legs = crate::gfillet_chain::Legs { first, second, on: edges.to_vec() };
    let shape = crate::gfillet_chain::Shape { size: first, fillet: false, legs: Some(legs), taper: None };
    crate::gfillet_chain::blend(g, &picks, &shape, scale, tol, false).and_then(|r| settled(g, r)).or_else(|e| {
        let on: Vec<(usize, Option<usize>)> = edges.iter().map(|x| (x.0, Some(x.1))).collect();
        crate::gfillet_through::bevel(g, &on, first, Some(second)).unwrap_or(Err(e.clone())).and_then(|r| settled(g, r)).map_err(|_| e)
    })
}

/// Rounds edges with a radius that goes linearly from the first value at the edge's start vertex to the
/// second at its end vertex: straight ones and arcs of circles, convex or concave, that do not meet each
/// other. An edge that goes on as another piece of the same line or circle is blended with it, and
/// the two values hold at the ends of the whole.
pub fn blend_linear(g: &GBrep, edges: &[(usize, [f64; 2])]) -> R<GBrep> {
    let _budget = crate::budget::guard();
    linear(g, edges).and_then(|r| settled(g, r))
}

fn linear(g: &GBrep, edges: &[(usize, [f64; 2])]) -> R<GBrep> {
    if edges.is_empty() || edges.iter().any(|x| x.0 >= g.edges.len() || x.1.iter().any(|r| !(*r > 0.0 && r.is_finite()))) {
        return Err("blend: a radius must be positive".into());
    }
    let (scale, tol) = sizes(g);
    // Between flat faces the blend is a part of a cone.
    if edges.iter().all(|x| flat_in(g, x.0) && inner_edge(g, x.0) != Some(true)) {
        return crate::gfillet_chain::blend_linear(g, edges, scale, tol);
    }
    let mut verts: Vec<usize> = edges.iter().flat_map(|x| [g.edges[x.0].v0, g.edges[x.0].v1]).collect();
    verts.sort_unstable();
    if verts.windows(2).any(|w| w[0] == w[1]) {
        return Err("blend: edges with a changing radius share a vertex, or one is closed".into());
    }
    // One after the other; the edges keep their ends, or the radii there would no longer hold.
    let mut h = g.clone();
    for &(e, r) in edges {
        let ed = &g.edges[e];
        let gone = "blend: an edge is gone after the others";
        let i = find_mark(&h, mark(g, e).ok_or(gone)?).ok_or(gone)?;
        let [a, b] = [h.edges[i].v0, h.edges[i].v1].map(|v| h.verts[v].p);
        let [p, q] = [ed.v0, ed.v1].map(|v| g.verts[v].p);
        let r = if dist(a, p).max(dist(b, q)) <= 10.0 * tol {
            r
        } else if dist(a, q).max(dist(b, p)) <= 10.0 * tol {
            [r[1], r[0]]
        } else {
            return Err("blend: another blend shortens an edge with a changing radius".into());
        };
        let inner = inner_edge(&h, i) == Some(true);
        if inner {
            h.faces.iter_mut().for_each(|f| f.rev = !f.rev);
        }
        h = if flat_in(&h, i) {
            crate::gfillet_chain::blend_linear(&h, &[(i, r)], scale, tol)?
        } else {
            let shape = crate::gfillet_chain::Shape { size: r[0].max(r[1]), fillet: true, legs: None, taper: Some(r) };
            crate::gfillet_chain::blend(&h, &[i], &shape, scale, tol, false)?
        };
        if inner {
            h.faces.iter_mut().for_each(|f| f.rev = !f.rev);
        }
    }
    Ok(h)
}

/// The size of a blend along its run: a round's radius, a chamfer's distance from the edge.
#[derive(Clone, Debug, PartialEq)]
pub enum Size {
    Constant(f64),
    /// At places on the run, in any order, and evenly from one to the next.
    Linear(Vec<(P3, f64)>),
    /// The same without a kink at the places: from one to the next it rises or falls all the way, and it
    /// is level at the ends of the run and wherever it turns round.
    Smooth(Vec<(P3, f64)>),
}

/// The section of a blend. All rounds touch the faces where a ball of the size does, tangent to them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Section {
    /// The arc of the ball.
    Round,
    /// Goes over into the faces with their own curvature; in between it bends more than the ball.
    Curvature,
    /// A conic whose middle lies this part (between 0 and 1) of the way from the chord to where the faces'
    /// tangents meet: 0.5 is a parabola, less is flatter, more goes further into the corner. The
    /// ball's arc at a right angle is 0.414.
    Conic(f64),
    Chamfer,
}

/// The blend of one or more runs of edges that go on smoothly; an edge picked stands for its whole run.
/// With sizes at places the edges are of one run. Beyond the outermost places of an open run the
/// size stays; a closed run goes round from the last to the first.
#[derive(Clone, Debug, PartialEq)]
pub struct RunBlend {
    pub edges: Vec<usize>,
    pub size: Size,
    pub section: Section,
}

/// Rounds and chamfers with options: sizes that change along runs of lines, arcs, ellipses and splines, open
/// or closed, convex or concave, and sections other than the ball's. Several at once, if no two of
/// them meet in a corner. The size holds in the section through the ball's middle and its contacts.
pub fn blend_with(g: &GBrep, blends: &[RunBlend]) -> R<GBrep> {
    let _budget = crate::budget::guard();
    let good = |r: f64| r > 0.0 && r.is_finite();
    for b in blends {
        let at: &[(P3, f64)] = match &b.size {
            Size::Constant(r) => &[([0.0; 3], *r)],
            Size::Linear(l) | Size::Smooth(l) => l,
        };
        if b.edges.is_empty() || b.edges.iter().any(|&e| e >= g.edges.len()) {
            return Err("blend: no such edge".into());
        }
        if at.is_empty() || at.iter().any(|x| !good(x.1) || x.0.iter().any(|x| !x.is_finite())) {
            return Err("blend: a radius must be positive".into());
        }
        if matches!(b.section, Section::Conic(r) if !(0.05..=0.95).contains(&r)) {
            return Err("blend: rho must lie between 0.05 and 0.95".into());
        }
    }
    let (scale, tol) = sizes(g);
    let mut verts: Vec<usize> = Vec::new();
    for b in blends {
        let mut v: Vec<usize> = crate::gfillet_chain::onward(g, &b.edges).iter().flat_map(|&e| [g.edges[e].v0, g.edges[e].v1]).collect();
        v.sort_unstable();
        v.dedup();
        verts.extend(v);
    }
    verts.sort_unstable();
    if verts.windows(2).any(|w| w[0] == w[1]) {
        return Err("blend: different blends that meet in a corner".into());
    }
    let mut h = g.clone();
    for b in blends {
        let find = |&e: &usize| mark(g, e).and_then(|m| find_mark(&h, m)).ok_or("blend: an edge is gone after the others");
        let mut edges = b.edges.iter().map(find).collect::<Result<Vec<usize>, _>>()?;
        edges.sort_unstable();
        edges.dedup();
        h = one_blend(&h, &edges, &b.size, b.section, scale, tol)?;
    }
    Ok(h)
}

fn one_blend(g: &GBrep, edges: &[usize], size: &Size, section: Section, scale: f64, tol: f64) -> R<GBrep> {
    use crate::gfillet_chain::Style;
    let (fillet, style) = match section {
        Section::Round => (true, Style::Ball),
        Section::Curvature => (true, Style::Smooth),
        Section::Conic(rho) => (true, Style::Conic(rho)),
        Section::Chamfer => (false, Style::Ball),
    };
    let (at, smooth) = match size {
        Size::Constant(r) => (vec![([0.0; 3], *r)], false),
        Size::Linear(l) => (l.clone(), false),
        Size::Smooth(l) => (l.clone(), true),
    };
    if style == Style::Ball && at.iter().all(|x| x.1 == at[0].1) {
        failed::forget();
        return blend_any(g, edges, at[0].1, fillet).and_then(|r| settled(g, r));
    }
    let inner: Vec<bool> = edges.iter().map(|&e| inner_edge(g, e) == Some(true)).collect();
    if inner.iter().any(|&i| i != inner[0]) {
        return Err("blend: convex and concave edges in one blend of this kind".into());
    }
    let turned = |mut g: GBrep| {
        g.faces.iter_mut().for_each(|f| f.rev = !f.rev);
        g
    };
    let from = if inner[0] { turned(g.clone()) } else { g.clone() };
    let r = crate::gfillet_chain::blend_with(&from, edges, &at, smooth, fillet, style, scale, tol)?;
    forward(&from, r).and_then(|r| settled(g, r)).map(|r| if inner[0] { turned(r) } else { r })
}

/// A straight edge between two flat faces.
fn flat_in(g: &GBrep, e: usize) -> bool {
    let us = edge_uses(g, e);
    matches!(g.edges[e].curve, Some(Curve::Line { .. })) && us.len() == 2 && us.iter().all(|u| matches!(g.faces[u.0].surf, Surface::Plane(_)))
}

fn chain_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BLEND_CHAIN").is_none())
}

fn chain_first() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_BLEND_CHAIN").is_some())
}

fn direct(g: &GBrep, edges: &[usize], size: f64, fillet: bool, scale: f64, tol: f64) -> R<GBrep> {
    let mut blends: Vec<Blend> = Vec::new();
    let mut used_verts: Vec<usize> = Vec::new();
    for &e in edges {
        let ed = &g.edges[e];
        let Some(Curve::Line { d, .. }) = &ed.curve else { return Err("blend: only straight edges".into()) };
        let uses = edge_uses(g, e);
        if uses.len() != 2 || uses[0].0 == uses[1].0 {
            return Err("blend: the edge is not between two faces".into());
        }
        for v in [ed.v0, ed.v1] {
            if used_verts.contains(&v) && !corner_on() {
                return Err("blend: blended edges share a vertex".into());
            }
            used_verts.push(v);
        }
        let mut ff = [0; 2];
        let mut dd = [[0.0; 3]; 2];
        let mut nn = [[0.0; 3]; 2];
        for i in 0..2 {
            let (fi, _, _, fw) = uses[i];
            let (ax, n) = plane_of(&g.faces[fi]).ok_or("blend: a face at the edge is not planar")?;
            // The face lies to the left of the use's direction seen from the surface normal.
            let tu = if fw { *d } else { mul(*d, -1.0) };
            dd[i] = unit(cross(ax.z, tu));
            nn[i] = n;
            ff[i] = fi;
        }
        // Convex: each face runs to the inner side of the other.
        if dot(dd[0], nn[1]) >= -1e-9 || dot(dd[1], nn[0]) >= -1e-9 {
            if std::env::var("BZK_DEBUG_BLEND").is_ok() {
                eprintln!("edge {e} {:?}-{:?} d {:?} uses {:?} dd {:?} nn {:?} rev {} {}", g.verts[ed.v0].p, g.verts[ed.v1].p, d, uses, dd, nn, g.faces[uses[0].0].rev, g.faces[uses[1].0].rev);
            }
            return Err("blend: the edge is not convex".into());
        }
        let theta = dot(dd[0], dd[1]).clamp(-1.0, 1.0).acos();
        let t = if fillet { size / (0.5 * theta).tan() } else { size };
        blends.push(Blend { e, f: ff, d: dd, dir: *d, p: [g.verts[ed.v0].p, g.verts[ed.v1].p], t });
    }

    // Vertices shared by blended edges: allowed where exactly three blended straight edges
    // meet between three planes (a corner: the rolling ball touches all three planes; each blend
    // ends on a great circle of it and a sphere triangle closes the corner; for chamfers a flat
    // triangle). In each face the two tangent lines meet at the corner's point there.
    let mut out = g.clone();
    let mut corner_pt: Vec<(usize, usize, usize)> = Vec::new(); // (vertex, face, new vertex)
    let mut corner_centre: Vec<(usize, P3)> = Vec::new();
    let mut mitres: Vec<(usize, usize, usize, f64)> = Vec::new(); // (vertex, curve, sharp edge, its param)
    {
        let mut count: Vec<(usize, Vec<usize>)> = Vec::new();
        for (bi, b) in blends.iter().enumerate() {
            let ed = &g.edges[b.e];
            for v in [ed.v0, ed.v1] {
                match count.iter_mut().find(|x| x.0 == v) {
                    Some(x) => x.1.push(bi),
                    None => count.push((v, vec![bi])),
                }
            }
        }
        for (v, bs) in &count {
            if bs.len() == 1 {
                continue;
            }
            let at: Vec<usize> = (0..g.edges.len()).filter(|&x| g.edges[x].v0 == *v || g.edges[x].v1 == *v).collect();
            if bs.len() == 2 && at.len() == 3 && mitre_on() {
                // A mitre: two blends sharing a face T meet at a vertex whose third edge is
                // sharp. In T their tangent lines meet; in the other faces A and B their tangent
                // lines meet the third edge at one point Q; the blends meet each other along a
                // curve from T's point to Q (an ellipse for equal fillets, a line for chamfers).
                let (ba, bb) = (&blends[bs[0]], &blends[bs[1]]);
                let t = *ba.f.iter().find(|f| bb.f.contains(f)).ok_or("blend: two blends at a vertex share no face")?;
                let third = *at.iter().find(|&&x| x != ba.e && x != bb.e).unwrap();
                let ia = ba.f.iter().position(|&f| f == t).unwrap();
                let ib = bb.f.iter().position(|&f| f == t).unwrap();
                let (fa, fb) = (ba.f[1 - ia], bb.f[1 - ib]);
                let tf: Vec<usize> = edge_uses(g, third).iter().map(|u| u.0).collect();
                if fa == fb || !tf.contains(&fa) || !tf.contains(&fb) {
                    return Err("blend: blended edges share a vertex".into());
                }
                let ka = if g.edges[ba.e].v0 == *v { 0 } else { 1 };
                let kb = if g.edges[bb.e].v0 == *v { 0 } else { 1 };
                // T's point.
                let (p0, d0) = (add(ba.p[0], mul(ba.d[ia], ba.t)), ba.dir);
                let (p1, d1) = (add(bb.p[0], mul(bb.d[ib], bb.t)), bb.dir);
                let (s0, _) = line_line(p0, d0, p1, d1).ok_or("blend: parallel blends at a mitre")?;
                let ft = add(p0, mul(d0, s0));
                // Q on the third edge, from either blend.
                let sa = side_cut(g, third, *v, ba.p[ka], ba.d[1 - ia], ba.t, ba.dir)?;
                let sb = side_cut(g, third, *v, bb.p[kb], bb.d[1 - ib], bb.t, bb.dir)?;
                let te = &g.edges[third];
                let tc = te.curve.as_ref().unwrap();
                let (qa, qb) = (tc.at(sa), tc.at(sb));
                if dist(qa, qb) > 1e3 * tol || sa < te.t0.min(te.t1) || sa > te.t0.max(te.t1) {
                    return Err("blend: a mitre's blends do not meet the sharp edge together".into());
                }
                let q = qa;
                // The mitre curve.
                let curve = if fillet {
                    let (ca, da) = blend_axis(ba, size);
                    let (cb, db) = blend_axis(bb, size);
                    let (s, _) = line_line(ca, da, cb, db).ok_or("blend: parallel blend axes at a mitre")?;
                    let c = add(ca, mul(da, s));
                    // The plane through c, T's point and Q.
                    let m = unit(cross(sub(ft, c), sub(q, c)));
                    let md = dot(m, da);
                    if md.abs() < 1e-6 {
                        return Err("blend: a mitre plane along the blend".into());
                    }
                    let w = unit(cross(da, m));
                    let a = cross(w, da);
                    let major = mul(sub(a, mul(da, dot(m, a) / md)), size);
                    let x = unit(major);
                    let mut y = w;
                    let ang = |p: P3, y: P3| {
                        let r = sub(p, c);
                        dot(r, y).atan2(dot(r, x))
                    };
                    let (mut t0, mut t1) = (ang(ft, y), ang(q, y));
                    let span = |t0: f64, t1: f64| (t1 - t0).rem_euclid(std::f64::consts::TAU);
                    let el = |y: P3, t: f64| add(c, add(mul(x, len(major) * t.cos()), mul(y, size * t.sin())));
                    // The short arc nearer the old vertex.
                    let mid = |y: P3, t0: f64, t1: f64| el(y, t0 + 0.5 * span(t0, t1));
                    if dist(mid(y, t0, t1), g.verts[*v].p) > dist(mid(mul(y, -1.0), -t0, -t1), g.verts[*v].p) {
                        y = mul(y, -1.0);
                        t0 = -t0;
                        t1 = -t1;
                    }
                    let sp = span(t0, t1);
                    if !(sp > 1e-6 && sp < std::f64::consts::PI) {
                        return Err("blend: a mitre arc of unexpected span".into());
                    }
                    let t0 = t0.rem_euclid(std::f64::consts::TAU);
                    let cv = Curve::Ellipse { ax: Ax { o: c, z: cross(x, y), x, y }, a: len(major), b: size };
                    // The curve lies on both cylinders and meets both points.
                    let on_b = |p: P3| {
                        let r = sub(p, cb);
                        (len(sub(r, mul(db, dot(r, db)))) - size).abs()
                    };
                    let mut dev = dist(cv.at(t0), ft).max(dist(cv.at(t0 + sp), q));
                    for j in 0..=8 {
                        dev = dev.max(on_b(cv.at(t0 + sp * j as f64 / 8.0)));
                    }
                    if dev > 1e3 * tol {
                        return Err("blend: the mitre's blends do not meet in a plane".into());
                    }
                    (cv, t0, t0 + sp)
                } else {
                    (Curve::Line { p: ft, d: unit(sub(q, ft)) }, 0.0, dist(ft, q))
                };
                out.verts.push(GVert { p: ft, tol });
                let vf = out.verts.len() - 1;
                out.verts.push(GVert { p: q, tol });
                let vqq = out.verts.len() - 1;
                corner_pt.push((*v, t, vf));
                corner_pt.push((*v, fa, vqq));
                corner_pt.push((*v, fb, vqq));
                // Trim the sharp edge to Q.
                let oe = &mut out.edges[third];
                if oe.v0 == *v {
                    oe.v0 = vqq;
                    oe.t0 = sa;
                } else {
                    oe.v1 = vqq;
                    oe.t1 = sa;
                }
                out.edges.push(GEdge { curve: Some(curve.0), t0: curve.1, t1: curve.2, v0: vf, v1: vqq, tol, pcs: Vec::new().into() });
                mitres.push((*v, out.edges.len() - 1, third, sa));
                continue;
            }
            if bs.len() != 3 || at.len() != 3 {
                return Err("blend: blended edges share a vertex".into());
            }
            let mut faces: Vec<usize> = bs.iter().flat_map(|&bi| blends[bi].f).collect();
            faces.sort_unstable();
            faces.dedup();
            if faces.len() != 3 {
                return Err("blend: blended edges share a vertex".into());
            }
            // In each face: the two blends' tangent lines meet.
            let mut pts: Vec<(usize, P3)> = Vec::new();
            for &f in &faces {
                let two: Vec<(usize, usize)> = bs.iter().filter_map(|&bi| blends[bi].f.iter().position(|&x| x == f).map(|i| (bi, i))).collect();
                if two.len() != 2 {
                    return Err("blend: blended edges share a vertex".into());
                }
                let line = |(bi, i): (usize, usize)| -> (P3, P3) {
                    let b = &blends[bi];
                    (add(b.p[0], mul(b.d[i], b.t)), b.dir)
                };
                let ((p0, d0), (p1, d1)) = (line(two[0]), line(two[1]));
                let (s0, _) = line_line(p0, d0, p1, d1).ok_or("blend: parallel blends at a corner")?;
                pts.push((f, add(p0, mul(d0, s0))));
            }
            if fillet {
                // The ball's centre: each point moved by the radius against its face's outward
                // normal; the three must agree.
                let cs: Vec<P3> = pts.iter().map(|&(f, p)| sub(p, mul(plane_of(&g.faces[f]).unwrap().1, size))).collect();
                if dist(cs[0], cs[1]).max(dist(cs[0], cs[2])) > 1e3 * tol {
                    return Err("blend: the corner's ball does not touch all three faces".into());
                }
                corner_centre.push((*v, cs[0]));
            }
            for (f, p) in pts {
                out.verts.push(GVert { p, tol });
                corner_pt.push((*v, f, out.verts.len() - 1));
            }
        }
    }
    let is_corner = |v: usize| corner_pt.iter().any(|x| x.0 == v) && !mitres.iter().any(|x| x.0 == v);
    let mitre_of = |v: usize| mitres.iter().find(|x| x.0 == v).copied();
    let corner_of = |v: usize, f: usize| corner_pt.iter().find(|x| x.0 == v && x.1 == f).map(|x| x.2);
    // Corner arcs: (vertex, edge, blend face index in new_faces).
    let mut corner_arcs: Vec<(usize, usize, usize)> = Vec::new();
    let mut new_faces: Vec<(Surface, bool, Vec<Use>)> = Vec::new();
    // Parts of faces the blends remove: (face, convex polygon, edges that may touch it).
    let mut regions: Vec<(usize, Vec<P3>, Vec<usize>)> = Vec::new();
    for b in &blends {
        let ed = g.edges[b.e].clone();
        // The ends.
        let mut ends: Vec<End> = Vec::new();
        for (k, v) in [ed.v0, ed.v1].into_iter().enumerate() {
            if let Some((_, _, third, sq)) = mitre_of(v) {
                let q = [out.verts[corner_of(v, b.f[0]).unwrap()].p, out.verts[corner_of(v, b.f[1]).unwrap()].p];
                let on = |f: usize| edge_uses(g, third).iter().any(|u| u.0 == f);
                let side = [if on(b.f[0]) { (third, sq) } else { (usize::MAX, 0.0) }, if on(b.f[1]) { (third, sq) } else { (usize::MAX, 0.0) }];
                ends.push(End { g: MITRE, side, q });
                let _ = k;
                continue;
            }
            if is_corner(v) {
                let q = [out.verts[corner_of(v, b.f[0]).unwrap()].p, out.verts[corner_of(v, b.f[1]).unwrap()].p];
                ends.push(End { g: usize::MAX, side: [(usize::MAX, 0.0); 2], q });
                let _ = k;
                continue;
            }
            let at: Vec<usize> = (0..g.edges.len()).filter(|&x| g.edges[x].v0 == v || g.edges[x].v1 == v).collect();
            if at.len() != 3 {
                if std::env::var_os("BZK_DEBUG_BLEND").is_some() {
                    eprintln!("end vertex {v} at {:?}: blended edge {} faces {:?}", g.verts[v].p, b.e, b.f);
                    for &x in &at {
                        let e = &g.edges[x];
                        let dirn = e.curve.as_ref().map(|c| { let t = if e.v0 == v { e.t0 } else { e.t1 }; unit(c.d1(t).1) });
                        eprintln!("   edge {x} {:?} dir {dirn:?} faces {:?}", e.curve.as_ref().map(std::mem::discriminant), edge_uses(g, x).iter().map(|u| (u.0, std::mem::discriminant(&g.faces[u.0].surf))).collect::<Vec<_>>());
                    }
                }
                return Err("blend: an end of the edge does not join exactly three edges".into());
            }
            let mut side = [(usize::MAX, 0.0); 2];
            let mut q = [[0.0; 3]; 2];
            let mut gface: Option<usize> = None;
            for i in 0..2 {
                // The edge of face f[i] at v other than e.
                let a = *at
                    .iter()
                    .find(|&&x| x != b.e && edge_uses(g, x).iter().any(|u| u.0 == b.f[i]))
                    .ok_or("blend: no side edge at an end")?;
                let s = side_cut(g, a, v, b.p[k], b.d[i], b.t, b.dir)?;
                side[i] = (a, s);
                q[i] = g.edges[a].curve.as_ref().unwrap().at(s);
                // The end face: the side edge's other face.
                let gf = edge_uses(g, a).iter().map(|u| u.0).find(|&f| f != b.f[i]).ok_or("blend: side edge with one face")?;
                if gface.is_some_and(|x| x != gf) {
                    return Err("blend: the side edges' other faces differ".into());
                }
                gface = Some(gf);
            }
            let gf = gface.unwrap();
            // A reflex end (a side edge extended past the vertex) whose end face another blend
            // of this call trims: the gained corner and the other blend's strip are not
            // reconciled; refused.
            let ext = side.iter().any(|&(a, s)| {
                let ae = &g.edges[a];
                s < ae.t0.min(ae.t1) || s > ae.t0.max(ae.t1)
            });
            if ext && blends.iter().any(|o| o.f.contains(&gf)) {
                return Err("blend: a reflex blend end meets a face another blend trims".into());
            }
            if plane_of(&g.faces[gf]).is_none() && crate::gxsect::implicit(&g.faces[gf].surf, q[0]).is_none() {
                return Err("blend: an end face is not analytic".into());
            }
            if std::env::var("BZK_DEBUG_BLEND").is_ok() {
                eprintln!("blend e{} faces {:?} end {k} v{v} endface {gf} sides {:?} q {:?}", b.e, b.f, side, q);
            }
            ends.push(End { g: gf, side, q });
        }
        let pieces: Vec<[Vec<P3>; 2]> = (0..2)
            .map(|k| {
                let v = if k == 0 { ed.v0 } else { ed.v1 };
                if ends[k].g == usize::MAX || ends[k].g == MITRE {
                    let piece = |i: usize| if ends[k].side[i].0 == usize::MAX { vec![g.verts[v].p, ends[k].q[i]] } else { side_piece(g, ends[k].side[i], v) };
                    return [piece(0), piece(1)];
                }
                [side_piece(g, ends[k].side[0], v), side_piece(g, ends[k].side[1], v)]
            })
            .collect();
        for i in 0..2 {
            let mut poly = pieces[0][i].clone();
            poly.extend(pieces[1][i].iter().rev());
            let mut skip = vec![b.e, ends[0].side[i].0, ends[1].side[i].0];
            for v in [ed.v0, ed.v1] {
                if is_corner(v) || mitre_of(v).is_some() {
                    skip.extend(blends.iter().map(|o| o.e).filter(|&x| g.edges[x].v0 == v || g.edges[x].v1 == v));
                }
            }
            regions.push((b.f[i], poly, skip));
        }
        // New vertices: per end, the two trimmed points.
        let mut vq = [[0usize; 2]; 2];
        for (k, en) in ends.iter().enumerate() {
            let v = if k == 0 { ed.v0 } else { ed.v1 };
            for i in 0..2 {
                if en.g == usize::MAX || en.g == MITRE {
                    vq[k][i] = corner_of(v, b.f[i]).unwrap();
                    continue;
                }
                out.verts.push(GVert { p: en.q[i], tol });
                vq[k][i] = out.verts.len() - 1;
            }
        }
        // Trim the side edges to the new vertices.
        for (k, en) in ends.iter().enumerate() {
            let v = if k == 0 { ed.v0 } else { ed.v1 };
            if en.g == usize::MAX || en.g == MITRE {
                continue;
            }
            for i in 0..2 {
                let (a, s) = en.side[i];
                let ae = &mut out.edges[a];
                if ae.v0 == v {
                    ae.v0 = vq[k][i];
                    ae.t0 = s;
                } else {
                    ae.v1 = vq[k][i];
                    ae.t1 = s;
                }
            }
        }
        // Tangent lines: replace the edge in each face by its line, same direction.
        let mut lines = [0usize; 2];
        for i in 0..2 {
            let p0 = en_point(&ends, 0, i);
            let len = dist(p0, en_point(&ends, 1, i));
            // An imported edge can lie off its flat faces a little, and the line with it.
            let dev = plane_of(&g.faces[b.f[i]]).map_or(0.0, |(ax, _)| [0.0, len].map(|t| dot(sub(madd(p0, b.dir, t), ax.o), ax.z).abs()).into_iter().fold(0.0, f64::max));
            out.edges.push(GEdge { curve: Some(Curve::Line { p: p0, d: b.dir }), t0: 0.0, t1: len, v0: vq[0][i], v1: vq[1][i], tol: tol.max(1.5 * dev), pcs: Vec::new().into() });
            lines[i] = out.edges.len() - 1;
            let (fi, wi, pos, fw) = edge_uses(&out, b.e).into_iter().find(|u| u.0 == b.f[i]).ok_or("blend: edge lost")?;
            out.faces[fi].wires[wi][pos] = (lines[i], fw);
        }
        // Blend surface and the cuts in the end faces.
        let (surf, axis, rev) = if fillet {
            let bis = unit(add(b.d[0], b.d[1]));
            let half = 0.5 * dot(b.d[0], b.d[1]).clamp(-1.0, 1.0).acos();
            let r = size;
            let c = add(b.p[0], mul(bis, r / half.sin()));
            // x toward the first tangent line, so u runs from the first face to the second.
            let x = unit(sub(add(b.p[0], mul(b.d[0], b.t)), c));
            // y toward the second tangent line, so the blend spans u in (0, pi).
            let x1 = sub(add(b.p[0], mul(b.d[1], b.t)), c);
            let y = unit(sub(x1, mul(x, dot(x1, x))));
            let ax = Ax { o: c, z: cross(x, y), x, y };
            (Surface::Cyl(ax, r), Some(ax), false)
        } else {
            let q0 = add(b.p[0], mul(b.d[0], b.t));
            let q1 = add(b.p[0], mul(b.d[1], b.t));
            let x = unit(sub(q1, q0));
            let ax = Ax { o: q0, z: cross(x, b.dir), x, y: b.dir };
            // Outward: toward the old edge.
            let rev = dot(ax.z, sub(b.p[0], q0)) < 0.0;
            (Surface::Plane(ax), None, rev)
        };
        let mut cuts = [0usize; 2];
        for (k, en) in ends.iter().enumerate() {
            if en.g == MITRE {
                let v = if k == 0 { ed.v0 } else { ed.v1 };
                cuts[k] = mitre_of(v).unwrap().1;
                continue;
            }
            if en.g == usize::MAX {
                // The blend's end at a corner: on the ball's great circle normal to the edge
                // (a fillet), or the straight segment (a chamfer).
                let v = if k == 0 { ed.v0 } else { ed.v1 };
                let (q0, q1) = (en.q[0], en.q[1]);
                let (curve, t0, t1) = match corner_centre.iter().find(|x| x.0 == v) {
                    Some(&(_, c)) if fillet => {
                        let x = unit(sub(q0, c));
                        let y1 = sub(q1, c);
                        let y = unit(sub(y1, mul(x, dot(y1, x))));
                        let ang = dot(y1, y).atan2(dot(y1, x));
                        if !(ang > 0.0 && ang < std::f64::consts::PI) {
                            return Err("blend: a corner arc of unexpected direction".into());
                        }
                        (Curve::Circle { ax: Ax { o: c, z: cross(x, y), x, y }, r: size }, 0.0, ang)
                    }
                    _ => (Curve::Line { p: q0, d: unit(sub(q1, q0)) }, 0.0, dist(q0, q1)),
                };
                out.edges.push(GEdge { curve: Some(curve), t0, t1, v0: vq[k][0], v1: vq[k][1], tol, pcs: Vec::new().into() });
                cuts[k] = out.edges.len() - 1;
                corner_arcs.push((v, cuts[k], new_faces.len()));
                continue;
            }
            let gsurf = &g.faces[en.g].surf;
            let mut cut_pts: Vec<P3> = Vec::new();
            if let Some((gax, _)) = plane_of(&g.faces[en.g]) {
                let curve = match axis {
                    None => {
                        let d = sub(en.q[1], en.q[0]);
                        Curve::Line { p: en.q[0], d: unit(d) }
                    }
                    Some(ax) => cyl_plane(&ax, size, &gax, en.q[0], en.q[1])?,
                };
                let (t0, t1) = match &curve {
                    Curve::Line { .. } => (0.0, dist(en.q[0], en.q[1])),
                    c => {
                        let a0 = c.project(en.q[0], None);
                        let mut a1 = c.project(en.q[1], Some(a0));
                        // The short way round (the blend's section is less than a half turn).
                        while a1 - a0 > std::f64::consts::PI {
                            a1 -= std::f64::consts::TAU;
                        }
                        while a0 - a1 > std::f64::consts::PI {
                            a1 += std::f64::consts::TAU;
                        }
                        if a1 < a0 {
                            return Err("blend: unexpected arc direction".into());
                        }
                        (a0, a1)
                    }
                };
                let dev = dist(curve.at(t0), en.q[0]).max(dist(curve.at(t1), en.q[1]));
                out.edges.push(GEdge { curve: Some(curve), t0, t1, v0: vq[k][0], v1: vq[k][1], tol: tol.max(1.5 * dev), pcs: Vec::new().into() });
            } else {
                // A curved end face: the blend surface meets it along a curve traced ruling by
                // ruling of the blend surface, fitted to the fit tolerance.
                let (a0, ga) = (en.side[0].0, en.g);
                let h0 = g.edges[a0].pcs.iter().find(|x| x.0 == ga).map(|x| x.1.at(en.side[0].1)).unwrap_or_else(|| gsurf.invert(en.q[0], None));
                let ruling = |l: f64| -> (P3, P3) {
                    match &surf {
                        Surface::Cyl(ax, r) => {
                            let a1 = {
                                let q = sub(en.q[1], ax.o);
                                dot(q, ax.y).atan2(dot(q, ax.x))
                            };
                            let u = l * a1;
                            (add(ax.o, add(mul(ax.x, r * u.cos()), mul(ax.y, r * u.sin()))), ax.z)
                        }
                        _ => (add(en.q[0], mul(sub(en.q[1], en.q[0]), l)), b.dir),
                    }
                };
                let pt = |l: f64, w: f64| {
                    let (b, d) = ruling(l);
                    add(b, mul(d, w))
                };
                let at = |l: f64, q: P3| {
                    let (b, d) = ruling(l);
                    dot(sub(q, b), d)
                };
                let xe = cut_on(&surf, &pt, (at(0.0, en.q[0]), at(1.0, en.q[1])), gsurf, en.q[0], en.q[1], h0, scale)?;
                let n = 32;
                for j in 1..n {
                    cut_pts.push(xe.curve.at(xe.t1 * j as f64 / n as f64));
                }
                out.edges.push(GEdge { curve: Some(xe.curve), t0: 0.0, t1: xe.t1, v0: vq[k][0], v1: vq[k][1], tol: tol.max(1.5 * xe.dev), pcs: vec![(en.g, xe.pb, None)].into() });
            }
            {
                let mut poly = pieces[k][0].clone();
                poly.extend(cut_pts);
                poly.extend(pieces[k][1].iter().rev());
                poly.pop();
                regions.push((en.g, poly, vec![en.side[0].0, en.side[1].0]));
            }
            cuts[k] = out.edges.len() - 1;
            // In the end face: between the two side edges at the old vertex.
            let v = if k == 0 { ed.v0 } else { ed.v1 };
            let gfw = &mut out.faces[en.g].wires;
            let mut done = false;
            for w in gfw.iter_mut() {
                let n = w.len();
                for j in 0..n {
                    let (x, xf) = w[j];
                    let (y, _) = w[(j + 1) % n];
                    let xa = en.side.iter().any(|s| s.0 == x);
                    let ya = en.side.iter().any(|s| s.0 == y);
                    if xa && ya {
                        // x ends at the trimmed point on its face's tangent line.
                        let xe = &out.edges[x];
                        let xend = if xf { xe.v1 } else { xe.v0 };
                        let fw = xend == vq[k][0];
                        if !fw && xend != vq[k][1] {
                            return Err("blend: end face wire does not meet the trimmed points".into());
                        }
                        w.insert(j + 1, (cuts[k], fw));
                        done = true;
                        break;
                    }
                }
                if done {
                    break;
                }
            }
            if !done {
                return Err("blend: the side edges are not consecutive in the end face".into());
            }
            let _ = v;
        }
        // The blend face: each edge used opposite to its use in the neighbour face.
        let mut uses_e: Vec<(usize, bool)> = Vec::new();
        for i in 0..2 {
            let fi = b.f[i];
            let fw = out.faces[fi].wires.iter().flatten().find(|x| x.0 == lines[i]).unwrap().1;
            // Opposite to the neighbour's use as seen from the oriented faces.
            uses_e.push((lines[i], !(fw ^ out.faces[fi].rev) ^ rev));
        }
        for (k, en) in ends.iter().enumerate() {
            if en.g == usize::MAX || en.g == MITRE {
                // Around the blend face: line 0, the cut at one end, line 1, the cut at the other;
                // line 0 forward runs from end 0 to end 1, so the cut at end 1 runs from face 0's
                // point to face 1's and the one at end 0 back.
                let l0fw = uses_e[0].1;
                let from0 = if l0fw { k == 1 } else { k == 0 };
                uses_e.push((cuts[k], from0 == (out.edges[cuts[k]].v0 == vq[k][0])));
                continue;
            }
            let fw = out.faces[en.g].wires.iter().flatten().find(|x| x.0 == cuts[k]).unwrap().1;
            uses_e.push((cuts[k], !(fw ^ out.faces[en.g].rev) ^ rev));
        }
        let mut uses: Vec<Use> = Vec::new();
        for (e, fw) in uses_e {
            let re = &out.edges[e];
            let c = re.curve.as_ref().unwrap();
            // Edges that meet a little beside their faces' common line put the blend beside its lines.
            let mut off = 0.0f64;
            let pc = match &surf {
                Surface::Plane(_) => PCurve::Line { o: [0.0, 0.0], d: [0.0, 0.0] },
                s => {
                    let (pc, dev) = crate::geom::pcurve(c, re.t0, re.t1, s, 1e-9 * scale, None);
                    off = dev;
                    // The blend spans u in [0, pi]: keep its boundary there, off the seam's far side.
                    let mid = pc.at(0.5 * (re.t0 + re.t1))[0];
                    if mid > 1.5 * std::f64::consts::PI {
                        pc.shifted(-std::f64::consts::TAU, 0.0)
                    } else {
                        pc
                    }
                }
            };
            let uvp = |t: f64| match &surf {
                Surface::Plane(ax) => local2(ax, c.at(t)),
                _ => pc.at(t),
            };
            let (a0, a1) = (uvp(re.t0), uvp(re.t1));
            let (v0, v1, uv0, uv1) = if fw { (re.v0, re.v1, a0, a1) } else { (re.v1, re.v0, a1, a0) };
            if let Surface::Plane(ax) = &surf {
                let dev = [re.t0, re.t1].map(|t| dot(sub(c.at(t), ax.o), ax.z).abs()).into_iter().fold(0.0, f64::max);
                out.edges[e].tol = out.edges[e].tol.max(1.5 * dev);
            }
            if off > out.edges[e].tol {
                if off > 100.0 * tol {
                    return Err("blend: an edge lies beside its faces' common line".into());
                }
                out.edges[e].tol = 1.5 * off;
                for v in [v0, v1] {
                    out.verts[v].tol = out.verts[v].tol.max(1.5 * off);
                }
            }
            uses.push(Use { e, fw, pc, pc2: None, v0, v1, uv0, uv1 });
        }
        new_faces.push((surf, rev, uses));
    }
    check_regions(g, &regions, tol)?;
    let mut built: Vec<usize> = Vec::new();
    for (surf, rev, uses) in new_faces {
        let nf = crate::gbool::faces_from_uses(&mut out, &surf, rev, tol, &uses, scale)?;
        if nf.len() != 1 {
            return Err("blend: the blend face did not close".into());
        }
        let shell = out.shells.iter().position(|s| s.contains(&blends_face_hint(&out, &uses))).unwrap_or(0);
        out.shells[shell].push(nf[0]);
        built.push(nf[0]);
    }
    // Corner faces: the ball's triangle (fillets) or the flat triangle (chamfers), each arc used
    // opposite to its use in its blend face.
    let mut corners: Vec<usize> = corner_arcs.iter().map(|x| x.0).collect();
    corners.sort_unstable();
    corners.dedup();
    for v in corners {
        let arcs: Vec<(usize, usize)> = corner_arcs.iter().filter(|x| x.0 == v).map(|x| (x.1, built[x.2])).collect();
        if arcs.len() != 3 {
            return Err("blend: a corner without three arcs".into());
        }
        let pv = g.verts[v].p;
        let (surf, rev) = if fillet {
            let c = corner_centre.iter().find(|x| x.0 == v).unwrap().1;
            // The triangle around the direction to the old vertex: away from the seam and poles.
            let x = unit(sub(pv, c));
            let z = unit(cross(x, if x[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }));
            (Surface::Sphere(Ax { o: c, z, x, y: cross(z, x) }, size), false)
        } else {
            let pts: Vec<P3> = corner_pt.iter().filter(|x| x.0 == v).map(|x| out.verts[x.2].p).collect();
            let x = unit(sub(pts[1], pts[0]));
            let w = sub(pts[2], pts[0]);
            let y = unit(sub(w, mul(x, dot(w, x))));
            let ax = Ax { o: pts[0], z: cross(x, y), x, y };
            let rev = dot(ax.z, sub(pv, pts[0])) < 0.0;
            (Surface::Plane(ax), rev)
        };
        let mut uses: Vec<Use> = Vec::new();
        for (e, bf) in arcs {
            let ufw = out.faces[bf].wires.iter().flatten().find(|x| x.0 == e).ok_or("blend: a corner arc unused")?.1;
            let fw = !(ufw ^ out.faces[bf].rev) ^ rev;
            let re = &out.edges[e];
            let c = re.curve.as_ref().unwrap();
            let (pc, dev) = match &surf {
                Surface::Plane(_) => (PCurve::Line { o: [0.0, 0.0], d: [0.0, 0.0] }, 0.0),
                s => crate::geom::pcurve(c, re.t0, re.t1, s, 1e-9 * scale, Some([0.0, 0.0])),
            };
            let uvp = |t: f64| match &surf {
                Surface::Plane(ax) => local2(ax, c.at(t)),
                _ => pc.at(t),
            };
            let (a0, a1) = (uvp(re.t0), uvp(re.t1));
            let (v0, v1, uv0, uv1) = if fw { (re.v0, re.v1, a0, a1) } else { (re.v1, re.v0, a1, a0) };
            uses.push(Use { e, fw, pc, pc2: None, v0, v1, uv0, uv1 });
            if dev < 50.0 * tol {
                out.edges[e].tol = out.edges[e].tol.max(1.5 * dev);
            }
        }
        let nf = crate::gbool::faces_from_uses(&mut out, &surf, rev, tol, &uses, scale)?;
        if nf.len() != 1 {
            return Err("blend: a corner face did not close".into());
        }
        let shell = out.shells.iter().position(|s| s.contains(&blends_face_hint(&out, &uses))).unwrap_or(0);
        out.shells[shell].push(nf[0]);
    }
    // Remove the blended edges from use (they stay in the list, unused) and drop old vertices.
    compact(&mut out);
    out.fix_tolerances();
    Ok(out)
}

/// Parameter where side edge `a` (from its end at vertex v) meets the blend's tangent line: the
/// points x of the face with dot(x - p, d) = t, d the in-face direction away from the edge.
fn side_cut(g: &GBrep, a: usize, v: usize, p: P3, d: P3, t: f64, dir: P3) -> R<f64> {
    let ad = &g.edges[a];
    if ad.v0 == ad.v1 {
        return Err("blend: a side edge is closed".into());
    }
    let c = ad.curve.as_ref().ok_or("blend: a side edge has no curve")?;
    let (t0, t1) = (ad.t0.min(ad.t1), ad.t0.max(ad.t1));
    let far = if ad.v0 == v { ad.t1 } else { ad.t0 };
    let near = if ad.v0 == v { ad.t0 } else { ad.t1 };
    let s = match c {
        Curve::Line { p: ap, d: adir } => {
            let lp = add(p, mul(d, t));
            line_line(lp, dir, *ap, *adir).ok_or("blend: a side edge is parallel to the edge")?.1
        }
        _ => {
            // The first crossing from the vertex (where the offset is -t), bracketed on samples
            // and bisected to the end.
            let f = |x: f64| dot(sub(c.at(x), p), d) - t;
            let n = 256;
            let mut a = (near, f(near));
            let mut br = None;
            for k in 1..=n {
                let x = near + (far - near) * k as f64 / n as f64;
                let fx = f(x);
                if a.1 < 0.0 && fx >= 0.0 {
                    br = Some((a, (x, fx)));
                    break;
                }
                a = (x, fx);
            }
            let Some(((mut x0, _), (mut x1, _))) = br else {
                if std::env::var_os("BZK_DEBUG_BLEND").is_some() {
                    eprintln!("run past (curved): side edge near {near} far {far} t {t} f(far) {}", f(far));
                }
                return Err("blend: the blend runs past a side edge".into());
            };
            for _ in 0..200 {
                let m = 0.5 * (x0 + x1);
                if m == x0 || m == x1 {
                    break;
                }
                if f(m) < 0.0 {
                    x0 = m;
                } else {
                    x1 = m;
                }
            }
            0.5 * (x0 + x1)
        }
    };
    // A reflex corner of the blended face at the vertex: the straight side edge leaves the
    // vertex away from the blend, and the tangent line meets its extension behind the vertex.
    // The edge is then extended to there; the end face gains the corner between the old vertex,
    // the trimmed point on the other side and the blend's cut instead of losing it (the blend
    // runs into the end face's plane). Bounded: at most two blend widths past the vertex.
    if reflex_on() && matches!(c, Curve::Line { .. }) && (s - near) * (far - near) < 0.0 && (s - near).abs() > 1e-9 * (t1 - t0) && (s - near).abs() <= 2.0 * t.abs() + 1e-9 * (t1 - t0) {
        if std::env::var_os("BZK_DEBUG_BLEND").is_some() {
            eprintln!("reflex end: side edge {a} near {near} far {far} s {s} t {t} ratio {}", (s - near).abs() / t.abs());
        }
        return Ok(s);
    }
    if !(s > t0 && s < t1) || (s - far).abs() < 1e-6 * (t1 - t0) || (s - near).abs() < 1e-9 * (t1 - t0) {
        if std::env::var_os("BZK_DEBUG_BLEND").is_some() {
            eprintln!("run past: side edge {a} {:?} near {near} far {far} s {s} t {t} faces {:?}", std::mem::discriminant(c), edge_uses(g, a).iter().map(|u| (u.0, std::mem::discriminant(&g.faces[u.0].surf))).collect::<Vec<_>>());
        }
        return Err("blend: the blend runs past a side edge".into());
    }
    Ok(s)
}

const MITRE: usize = usize::MAX - 1;

/// A fillet's axis: a point and the direction of the edge.
fn blend_axis(b: &Blend, r: f64) -> (P3, P3) {
    let bis = unit(add(b.d[0], b.d[1]));
    let half = 0.5 * dot(b.d[0], b.d[1]).clamp(-1.0, 1.0).acos();
    (add(b.p[0], mul(bis, r / half.sin())), b.dir)
}

fn mitre_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_MITRE").is_none())
}

fn corner_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_CORNER").is_none())
}

fn reflex_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_REFLEX").is_some())
}

/// Points of the removed part of a side edge, from the vertex to the trimmed point.
fn side_piece(g: &GBrep, (a, s): (usize, f64), v: usize) -> Vec<P3> {
    let ad = &g.edges[a];
    let c = ad.curve.as_ref().unwrap();
    let near = if ad.v0 == v { ad.t0 } else { ad.t1 };
    let n = if matches!(c, Curve::Line { .. }) { 1 } else { 32 };
    let mut pts: Vec<P3> = (0..=n).map(|k| c.at(near + (s - near) * k as f64 / n as f64)).collect();
    pts[0] = g.verts[v].p;
    pts
}

/// The curve where the blend surface meets a curved end face between q0 and q1: points on the
/// blend's rulings (ruling(l), l in [0, 1], a point and a unit direction) solved onto the end
/// surface (a 1D solve each), joined by cubic Hermite pieces with exact tangents, halved until
/// the 3D curve and both parameter curves stay within the fit tolerance. h0: q0's parameters
/// on the end surface.
///
/// The rulings are given as pt(l, w): the point at length w along ruling l; (w0, w1) are the lengths
/// of q0 and q1.
#[allow(clippy::too_many_arguments)]
pub(crate) fn cut_on(blend: &Surface, pt: &dyn Fn(f64, f64) -> P3, w01: (f64, f64), gs: &Surface, q0: P3, q1: P3, h0: P2, scale: f64) -> R<crate::gbool::XEdge> {
    let xe = cut_free(blend, pt, w01, gs, q0, q1, h0, scale)?;
    // Pinned to a point off the face, the curve can double back there.
    if let Curve::Nurbs(n) = &xe.curve {
        let mut t: Vec<f64> = n.kn.k.iter().copied().filter(|t| *t > 0.0 && *t < xe.t1).collect();
        t.extend([0.0, xe.t1]);
        t.sort_by(f64::total_cmp);
        t.dedup();
        let p: Vec<P3> = t.windows(2).flat_map(|w| [0.0, 0.25, 0.5, 0.75].map(|x| w[0] + (w[1] - w[0]) * x)).chain([xe.t1]).map(|t| xe.curve.at(t)).collect();
        let (n, on) = (p.len(), unit(sub(q1, q0)));
        let turns = p.windows(3).any(|w| dot(sub(w[1], w[0]), sub(w[2], w[1])) < 0.0);
        // Behind its end it crosses the contact line; no further than the ends' vertices cover.
        let behind = p.iter().map(|&x| dot(sub(p[0], x), on).max(dot(sub(x, p[n - 1]), on))).fold(0.0, f64::max);
        if turns && behind > (10.0 * (1e-9 * scale).max(1e-7)).max(5.0 * xe.dev) {
            return Err("blend: an edge at an end lies off its face".into());
        }
    }
    Ok(xe)
}

#[allow(clippy::too_many_arguments)]
fn cut_free(blend: &Surface, pt: &dyn Fn(f64, f64) -> P3, w01: (f64, f64), gs: &Surface, q0: P3, q1: P3, h0: P2, scale: f64) -> R<crate::gbool::XEdge> {
    match cut_fast(blend, pt, w01, gs, q0, q1, h0, scale) {
        Ok(x) => Ok(x),
        Err(_) => cut_general(blend, pt, w01, gs, q0, q1, h0, scale),
    }
}

#[allow(clippy::too_many_arguments)]
fn cut_fast(blend: &Surface, pt: &dyn Fn(f64, f64) -> P3, (w0, w1): (f64, f64), gs: &Surface, q0: P3, q1: P3, h0: P2, scale: f64) -> R<crate::gbool::XEdge> {
    use crate::gbool::{duv, hermite2, hermite3};
    struct Smp {
        l: f64,
        w: f64,
        p: P3,
        ua: P2,
        ub: P2,
        d: P3,
    }
    let tol = 1e-7_f64.max(1e-10 * scale);
    let h = 1e-7 * scale.max(1e-3);
    let level = crate::gfillet_chain::Level::new(gs, dist(q0, q1));
    let solve = |l: f64, guess: f64| -> Option<(P3, f64)> {
        let f = |x: f64| level.at(pt(l, x));
        let mut x = guess;
        for _ in 0..50 {
            let fx = f(x);
            if !fx.is_finite() {
                return None;
            }
            if fx.abs() < 1e-13 * scale.max(1.0) {
                return if (x - guess).abs() < 0.5 * scale { Some((pt(l, x), x)) } else { None };
            }
            let df = (f(x + h) - f(x - h)) / (2.0 * h);
            if !(df.abs() > 1e-3) {
                // The ruling runs nearly along the end face.
                return None;
            }
            x -= fx / df;
        }
        None
    };
    // The tangent from the surfaces' normals; where they nearly touch (an end face tangent to a
    // blend's face along a side edge) the 1D solve degenerates too, and the caller falls back to
    // the general intersection fit.
    let smp = |l: f64, w: f64, p: P3, ha: P2, hb: P2, along: P3| -> Option<Smp> {
        let ua = blend.invert(p, Some(ha));
        let ub = gs.invert(p, Some(hb));
        let (na, nb) = (blend.normal(ua[0], ua[1]), gs.normal(ub[0], ub[1]));
        let t = cross(na, nb);
        let lt = len(t);
        if !(lt > 0.2 * len(na) * len(nb)) {
            return None;
        }
        let d = if dot(t, along) < 0.0 { mul(t, -1.0 / lt) } else { mul(t, 1.0 / lt) };
        Some(Smp { l, w, p, ua, ub, d })
    };
    let bad = || -> String { "blend: the blend surface does not cross the end face cleanly".into() };
    let n0 = 16;
    let mut pts: Vec<(f64, f64, P3)> = vec![(0.0, w0, q0)];
    for k in 1..n0 {
        let l = k as f64 / n0 as f64;
        let guess = pts.last().unwrap().1 + (w1 - w0) / n0 as f64;
        let (p, w) = solve(l, guess).ok_or_else(bad)?;
        pts.push((l, w, p));
    }
    pts.push((1.0, w1, q1));
    let mut xs: Vec<Smp> = Vec::new();
    let (mut ha, mut hb) = (blend.invert(q0, None), h0);
    for k in 0..pts.len() {
        let along = sub(pts[(k + 1).min(pts.len() - 1)].2, pts[k.saturating_sub(1)].2);
        let x = smp(pts[k].0, pts[k].1, pts[k].2, ha, hb, along).ok_or_else(bad)?;
        ha = x.ua;
        hb = x.ub;
        xs.push(x);
    }
    let mut dev: f64 = 0.0;
    let mut i = 0;
    while i + 1 < xs.len() {
        let (a, b) = (&xs[i], &xs[i + 1]);
        let hh = dist(a.p, b.p);
        let (da0, da1) = (duv(blend, a.ua, a.d), duv(blend, b.ua, b.d));
        let (db0, db1) = (duv(gs, a.ub, a.d), duv(gs, b.ub, b.d));
        let mut e: f64 = 0.0;
        for s in [0.25, 0.5, 0.75] {
            let c = hermite3(a.p, a.d, b.p, b.d, hh, s);
            let qa = hermite2(a.ua, da0, b.ua, da1, hh, s);
            let qb = hermite2(a.ub, db0, b.ub, db1, hh, s);
            e = e.max(dist(c, blend.at(qa[0], qa[1]))).max(dist(c, gs.at(qb[0], qb[1])));
        }
        if e > 0.5 * tol {
            if xs.len() > 4000 || b.l - a.l < 1e-9 {
                return Err("blend: the end face curve needs too many pieces".into());
            }
            let l = 0.5 * (a.l + b.l);
            let (p, w) = solve(l, 0.5 * (a.w + b.w)).ok_or_else(bad)?;
            let x = smp(l, w, p, a.ua, a.ub, sub(b.p, a.p)).ok_or_else(bad)?;
            xs.insert(i + 1, x);
            continue;
        }
        dev = dev.max(e);
        i += 1;
    }
    // Bezier poles of the pieces, then the C1 B-spline with double interior knots.
    let n = xs.len() - 1;
    let mut ts = vec![0.0];
    for k in 0..n {
        ts.push(ts[k] + dist(xs[k].p, xs[k + 1].p));
    }
    let mut bp: Vec<P3> = vec![xs[0].p];
    let mut pa: Vec<P2> = vec![xs[0].ua];
    let mut pb: Vec<P2> = vec![xs[0].ub];
    for k in 0..n {
        let hh = ts[k + 1] - ts[k];
        let (a, b) = (&xs[k], &xs[k + 1]);
        let (da0, da1) = (duv(blend, a.ua, a.d), duv(blend, b.ua, b.d));
        let (db0, db1) = (duv(gs, a.ub, a.d), duv(gs, b.ub, b.d));
        bp.push(add(a.p, mul(a.d, hh / 3.0)));
        bp.push(sub(b.p, mul(b.d, hh / 3.0)));
        pa.push([a.ua[0] + da0[0] * hh / 3.0, a.ua[1] + da0[1] * hh / 3.0]);
        pa.push([b.ua[0] - da1[0] * hh / 3.0, b.ua[1] - da1[1] * hh / 3.0]);
        pa.push(b.ua);
        pb.push([a.ub[0] + db0[0] * hh / 3.0, a.ub[1] + db0[1] * hh / 3.0]);
        pb.push([b.ub[0] - db1[0] * hh / 3.0, b.ub[1] - db1[1] * hh / 3.0]);
        pb.push(b.ub);
    }
    bp.push(xs[n].p);
    let mults: Vec<usize> = (0..=n).map(|i| if i == 0 || i == n { 4 } else { 2 }).collect();
    let curve = Curve::Nurbs(Shared::new(Nurbs::new(3, &bp, None, &ts, &mults)));
    Ok(crate::gbool::XEdge { curve, t1: ts[n], pa: PCurve::Spline { knots: ts.clone().into(), poles: pa.into() }, pb: PCurve::Spline { knots: ts.into(), poles: pb.into() }, dev })
}

/// The same curve through the general intersection fit (surface-surface projections), for
/// ends where the blend nearly touches the end face.
#[allow(clippy::too_many_arguments)]
fn cut_general(blend: &Surface, pt: &dyn Fn(f64, f64) -> P3, (w0, w1): (f64, f64), gs: &Surface, q0: P3, q1: P3, h0: P2, scale: f64) -> R<crate::gbool::XEdge> {
    use crate::gbool::XS;
    const BAD: &str = "blend: the blend surface does not cross the end face cleanly";
    let n = 16;
    let h = 1e-7 * scale.max(1e-3);
    // Two blends that meet at a slight turn cross each other at a slight angle, down to none at the side they
    // share, and still in one place (off: BZK_NO_BLEND_FLAT_CROSSING).
    let mut least = 1e-3;
    let level = crate::gfillet_chain::Level::new(gs, dist(q0, q1));
    let mut pts: Vec<P3> = vec![q0];
    let mut w = w0;
    let mut k = 1;
    while k < n {
        let l = k as f64 / n as f64;
        let mut x = if k == 1 { w0 + (w1 - w0) * l } else { w + (w1 - w0) / n as f64 };
        let f = |x: f64| level.at(pt(l, x));
        let mut ok = false;
        for _ in 0..50 {
            let fx = f(x);
            if !fx.is_finite() {
                break;
            }
            if fx.abs() < 1e-13 * scale.max(1.0) {
                ok = true;
                break;
            }
            let df = (f(x + h) - f(x - h)) / (2.0 * h);
            if !(df.abs() > least) {
                break;
            }
            x -= fx / df;
        }
        if !ok || (x - w).abs() > 0.5 * scale {
            if std::env::var_os("BZK_DEBUG_BLEND").is_some() {
                let on = |s: &Surface| format!("{s:?}").chars().take(150).collect::<String>();
                eprintln!("end cut at {l} of {q0:?} to {q1:?}, along {w0} to {w1}: x {x} off {:e} rate {:e}, {} with {}", f(x), (f(x + h) - f(x - h)) / (2.0 * h), on(blend), on(gs));
            }
            if least < 1e-3 {
                return Err(BAD.into());
            }
            if let Some(e) = along_wall(blend, pt, (w0, w1), gs, h0, scale) {
                return Ok(e);
            }
            if crate::budget::env_on!("BZK_NO_BLEND_FLAT_CROSSING") {
                return Err(BAD.into());
            }
            least = 1e-6;
            continue;
        }
        w = x;
        pts.push(pt(l, x));
        k += 1;
    }
    pts.push(q1);
    let mut xs: Vec<XS> = Vec::new();
    let (mut ha, mut hb) = (blend.invert(q0, None), h0);
    for k in 0..pts.len() {
        let p = pts[k];
        let ua = blend.invert(p, Some(ha));
        let ub = gs.invert(p, Some(hb));
        ha = ua;
        hb = ub;
        let along = sub(pts[(k + 1).min(pts.len() - 1)], pts[k.saturating_sub(1)]);
        let t = cross(blend.normal(ua[0], ua[1]), gs.normal(ub[0], ub[1]));
        let lt = len(t);
        let d = if lt < 1e-9 { touch_tangent(blend, ua, gs, ub, along).unwrap_or(unit(along)) } else if dot(t, along) < 0.0 { mul(t, -1.0 / lt) } else { mul(t, 1.0 / lt) };
        xs.push(XS { p, ua, ub, d });
    }
    let tol = 1e-7_f64.max(1e-10 * scale);
    crate::gbool::build_edge(blend, gs, xs, tol, scale).map_err(|e| format!("blend: {e}"))
}

/// The end of a blend that runs into its wall without a bend (an older round of the same size): between
/// the ends of both contact lines the two are one surface, and any line across serves. None
/// where they part by more than ten tolerances there; the edge's own tolerance covers the rest.
fn along_wall(blend: &Surface, pt: &dyn Fn(f64, f64) -> P3, (w0, w1): (f64, f64), gs: &Surface, h0: P2, scale: f64) -> Option<crate::gbool::XEdge> {
    if std::env::var_os("BZK_NO_BLEND_ALONG_WALL").is_some() {
        return None;
    }
    let tol = 1e-7_f64.max(1e-10 * scale);
    let at = |l: f64| pt(l, w0 + (w1 - w0) * l);
    let mut n = 16;
    while n <= 1024 {
        let (mut ha, mut hb) = (blend.invert(at(0.0), None), h0);
        let xs: Vec<crate::gbool::XS> = (0..=n)
            .map(|k| {
                let l = k as f64 / n as f64;
                let p = at(l);
                ha = blend.invert(p, Some(ha));
                hb = gs.invert(p, Some(hb));
                let e = 1e-5;
                crate::gbool::XS { p, ua: ha, ub: hb, d: unit(sub(at(l + e), at(l - e))) }
            })
            .collect();
        let off = xs.iter().map(|x| dist(gs.at(x.ub[0], x.ub[1]), x.p)).fold(0.0, f64::max);
        if off > 10.0 * tol {
            if debug() {
                eprintln!("end along the wall: {off:e} beside it");
            }
            return None;
        }
        let e = crate::gbool::edge_through(blend, gs, &xs, xs.len());
        // Cubic pieces fine enough that the distance between the surfaces is all that is left.
        if e.dev <= tol.max(1.01 * off) {
            return Some(e);
        }
        n *= 2;
    }
    None
}

/// The direction in which two surfaces that touch at a point go on meeting, nearest to `along`: there
/// their normal curvatures agree. None where they agree in no direction.
fn touch_tangent(a: &Surface, ua: P2, b: &Surface, ub: P2, along: P3) -> Option<P3> {
    if std::env::var_os("BZK_NO_TOUCH_TANGENT").is_some() {
        return None;
    }
    let n = unit(a.normal(ua[0], ua[1]));
    let e = unit(sub(along, mul(n, dot(along, n))));
    let f = cross(n, e);
    // The change of the normal along t, by differences: [t.e, t.f] parts for both surfaces.
    let bend = |s: &Surface, uv: P2, t: P3| -> Option<P3> {
        let (_, su, sv) = s.d1(uv[0], uv[1]);
        let (g11, g12, g22, r1, r2) = (dot(su, su), dot(su, sv), dot(sv, sv), dot(t, su), dot(t, sv));
        let det = g11 * g22 - g12 * g12;
        if !(det > 1e-24 * g11 * g22) {
            return None;
        }
        let d = [(r1 * g22 - r2 * g12) / det, (r2 * g11 - r1 * g12) / det];
        let h = 1e-4 / (d[0].abs().max(d[1].abs())).max(1e-300);
        let at = |x: f64| unit(s.normal(uv[0] + x * d[0], uv[1] + x * d[1]));
        let sg = if dot(unit(s.normal(uv[0], uv[1])), n) < 0.0 { -1.0 } else { 1.0 };
        Some(mul(sub(at(h), at(-h)), 0.5 * sg / h))
    };
    let (e1, e2) = (sub(bend(a, ua, e)?, bend(b, ub, e)?), sub(bend(a, ua, f)?, bend(b, ub, f)?));
    // q(x) = A + 2 B x + C x^2 for the direction e + x f.
    let (qa, qb, qc) = (dot(e1, e), 0.5 * (dot(e1, f) + dot(e2, e)), dot(e2, f));
    let size = qa.abs().max(qb.abs()).max(qc.abs());
    let disc = qb * qb - qa * qc;
    if !(size > 1e-9) || disc < 1e-8 * size * size {
        return None;
    }
    let r = disc.sqrt();
    let q = -(qb + r.copysign(qb));
    // The two roots q / C and A / q; the smaller one lies nearer to `along`.
    let x = [(q, qc), (qa, q)].into_iter().filter(|x| x.1.abs() > 1e-12 * size).map(|x| x.0 / x.1).min_by(|x, y| x.abs().total_cmp(&y.abs()))?;
    Some(unit(add(e, mul(f, x))))
}

fn en_point(ends: &[End], k: usize, i: usize) -> P3 {
    ends[k].q[i]
}

/// A face next to the blend (for the shell it joins): the face using the first edge.
fn blends_face_hint(g: &GBrep, uses: &[Use]) -> usize {
    let e = uses[0].e;
    g.faces.iter().position(|f| f.wires.iter().flatten().any(|x| x.0 == e)).unwrap_or(0)
}

/// The curve where the cylinder (axis frame ax, radius r) meets the plane through p0, p1 with
/// frame gax: a circle when the plane is normal to the axis, else an ellipse.
pub(crate) fn cyl_plane(ax: &Ax, r: f64, gax: &Ax, p0: P3, p1: P3) -> R<Curve> {
    let n = gax.z;
    let c = dot(ax.z, n);
    if c.abs() < 1e-9 {
        return Err("blend: an end face is parallel to the edge".into());
    }
    // Axis meets the plane at o.
    let s = dot(sub(gax.o, ax.o), n) / c;
    let o = add(ax.o, mul(ax.z, s));
    if (c.abs() - 1.0).abs() < 1e-12 {
        let x = unit(sub(p0, o));
        let z = if c > 0.0 { ax.z } else { mul(ax.z, -1.0) };
        // Orient so the arc from p0 to p1 runs forward the short way.
        let mut cax = Ax { o, z, x, y: cross(z, x) };
        if dot(sub(p1, o), cax.y) < 0.0 {
            cax.z = mul(cax.z, -1.0);
            cax.y = mul(cax.y, -1.0);
        }
        return Ok(Curve::Circle { ax: cax, r });
    }
    let m = unit(cross(ax.z, n));
    let big = unit(cross(n, m));
    let a = r / c.abs();
    // Right-handed (y = z x x), as the curve is written out with z and x only.
    let mut cax = Ax { o, z: n, x: big, y: cross(n, big) };
    // Forward from p0 to p1 the short way.
    let ang = |p: P3| {
        let q = sub(p, o);
        (dot(q, cax.y) / r).atan2(dot(q, cax.x) / a)
    };
    let d = (ang(p1) - ang(p0) + 3.0 * std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI;
    if d < 0.0 {
        cax.z = mul(cax.z, -1.0);
        cax.y = mul(cax.y, -1.0);
    }
    Ok(Curve::Ellipse { ax: cax, a, b: r })
}

/// The removed parts of faces must hold no other edge of the face and must not overlap. A part
/// is given by points around its boundary; curved faces are compared in their parameters,
/// scaled to lengths at the part's first point.
pub(crate) fn check_regions(g: &GBrep, regions: &[(usize, Vec<P3>, Vec<usize>)], tol: f64) -> R<()> {
    let margin = 10.0 * tol;
    // The face's 2D map near a point.
    let map = |f: usize, at: P3| -> Box<dyn Fn(P3) -> P2 + '_> {
        let face = &g.faces[f];
        if let Some((ax, _)) = plane_of(face) {
            return Box::new(move |p: P3| local2(&ax, p));
        }
        let sf = &face.surf;
        let h = sf.invert(at, None);
        let (_, du, dv) = sf.d1(h[0], h[1]);
        let (su, sv) = (len(du).max(1e-300), len(dv).max(1e-300));
        Box::new(move |p: P3| {
            let q = sf.invert(p, Some(h));
            [q[0] * su, q[1] * sv]
        })
    };
    // A part's boundary in that map, each point next to the one before: a part may go more than
    // half way round. Other points then may lie a period away (`turns`).
    let chain = |f: usize, poly: &[P3]| -> Vec<P2> {
        let sf = &g.faces[f].surf;
        if matches!(sf, Surface::Plane(_)) {
            let m = map(f, poly[0]);
            return poly.iter().map(|p| m(*p)).collect();
        }
        let mut h = sf.invert(poly[0], None);
        let (_, du, dv) = sf.d1(h[0], h[1]);
        let (su, sv) = (len(du).max(1e-300), len(dv).max(1e-300));
        poly.iter()
            .map(|p| {
                h = sf.invert(*p, Some(h));
                [h[0] * su, h[1] * sv]
            })
            .collect()
    };
    let turns = |f: usize, at: P3| -> Vec<P2> {
        let sf = &g.faces[f].surf;
        let h = sf.invert(at, None);
        let (_, du, dv) = sf.d1(h[0], h[1]);
        let steps = |p: Option<f64>, l: f64| p.map_or(vec![0.0], |p| vec![0.0, -p * l, p * l]);
        let (us, vs) = (steps(sf.uperiod(), len(du)), steps(sf.vperiod(), len(dv)));
        us.iter().flat_map(|&u| vs.iter().map(move |&v| [u, v])).collect()
    };
    let seg_d = |a: P2, b: P2, p: P2| -> f64 {
        let e = [b[0] - a[0], b[1] - a[1]];
        let l2 = e[0] * e[0] + e[1] * e[1];
        let t = if l2 > 0.0 { (((p[0] - a[0]) * e[0] + (p[1] - a[1]) * e[1]) / l2).clamp(0.0, 1.0) } else { 0.0 };
        (p[0] - a[0] - t * e[0]).hypot(p[1] - a[1] - t * e[1])
    };
    // Signed distance to the polygon's boundary, positive inside.
    let depth = |q: &[P2], p: P2| -> f64 {
        let mut d = f64::INFINITY;
        let mut inside = false;
        for k in 0..q.len() {
            let (a, b) = (q[k], q[(k + 1) % q.len()]);
            d = d.min(seg_d(a, b, p));
            if (a[1] > p[1]) != (b[1] > p[1]) {
                let x = a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
                if x > p[0] {
                    inside = !inside;
                }
            }
        }
        if inside { d } else { -d }
    };
    // Whether that depth is more than -margin, looking closely only at sides near the point.
    let reaches = |q: &[P2], p: P2| -> bool {
        let mut inside = false;
        for k in 0..q.len() {
            let (a, b) = (q[k], q[(k + 1) % q.len()]);
            let far = (0..2).any(|i| p[i] < a[i].min(b[i]) - margin || p[i] > a[i].max(b[i]) + margin);
            if !far && seg_d(a, b, p) < margin {
                return true;
            }
            if (a[1] > p[1]) != (b[1] > p[1]) && a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]) > p[0] {
                inside = !inside;
            }
        }
        inside
    };
    let orient = |a: P2, b: P2, c: P2| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    for (f, poly, skip) in regions {
        let m = map(*f, poly[0]);
        let q = chain(*f, poly);
        let ts = if matches!(g.faces[*f].surf, Surface::Plane(_)) { vec![[0.0; 2]] } else { turns(*f, poly[0]) };
        // Points outside the part's box widened by the margin are clear of it.
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for p in &q {
            for k in 0..2 {
                lo[k] = lo[k].min(p[k] - 2.0 * margin);
                hi[k] = hi[k].max(p[k] + 2.0 * margin);
            }
        }
        let near = |p: P2| p[0] >= lo[0] && p[0] <= hi[0] && p[1] >= lo[1] && p[1] <= hi[1];
        // On a flat face the part lies within the box of its boundary.
        let mut room = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in poly {
            for k in 0..3 {
                room.0[k] = room.0[k].min(p[k] - 4.0 * margin);
                room.1[k] = room.1[k].max(p[k] + 4.0 * margin);
            }
        }
        let flat = matches!(g.faces[*f].surf, Surface::Plane(_));
        for &(e, _) in g.faces[*f].wires.iter().flatten() {
            if skip.contains(&e) {
                continue;
            }
            let ed = &g.edges[e];
            let Some(c) = &ed.curve else { continue };
            if flat && crate::gxsect::box_of_edge(ed).is_some_and(|x| (0..3).any(|k| x.0[k] > room.1[k] + ed.tol || x.1[k] < room.0[k] - ed.tol)) {
                continue;
            }
            let n = if matches!(c, Curve::Line { .. }) { 16 } else { 256 };
            for k in 0..=n {
                let p0 = m(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / n as f64));
                for p in ts.iter().map(|t| [p0[0] + t[0], p0[1] + t[1]]).filter(|&p| near(p) && reaches(&q, p)) {
                    if std::env::var_os("BZK_DEBUG_BLEND").is_some() {
                        eprintln!("face {f}: edge {e} at {p:?} in the part {:?}, depth {:e}, skipped {skip:?}", &q[..q.len().min(12)], depth(&q, p));
                    }
                    crate::gfillet_cut::in_way(Some(c.at(0.5 * (ed.t0 + ed.t1))));
                    return Err("blend: the blend reaches another edge of a face".into());
                }
            }
        }
    }
    // Two removed parts of one face must not overlap.
    let shared = |i: usize| regions.iter().filter(|r| r.0 == regions[i].0).count() > 1;
    let chains: Vec<Vec<P2>> = (0..regions.len()).map(|i| if shared(i) { chain(regions[i].0, &regions[i].1) } else { Vec::new() }).collect();
    let span = |q: &[P2]| q.iter().fold(([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]), |m, p| ([m.0[0].min(p[0]), m.0[1].min(p[1])], [m.1[0].max(p[0]), m.1[1].max(p[1])]));
    // Deeper inside than the margin: `depth`, asked only of points in the other part's box.
    let deeper = |q: &[P2], bx: &(P2, P2), p: P2| (0..2).all(|k| p[k] > bx.0[k] + margin && p[k] < bx.1[k] - margin) && depth(q, p) > margin;
    for i in 0..regions.len() {
        for j in i + 1..regions.len() {
            if regions[i].0 != regions[j].0 {
                continue;
            }
            let (a, b0) = (&chains[i], &chains[j]);
            // The second in the first one's lengths, and there a period to either side as well.
            let ts = turns(regions[i].0, regions[i].1[0]);
            let l = |r: usize| {
                let sf = &g.faces[regions[r].0].surf;
                let h = sf.invert(regions[r].1[0], None);
                let (_, du, dv) = sf.d1(h[0], h[1]);
                [len(du).max(1e-300), len(dv).max(1e-300)]
            };
            let (la, lb) = (l(i), l(j));
            let ba = span(a);
            for t in ts {
            let b: Vec<P2> = b0.iter().map(|q| [q[0] * la[0] / lb[0] + t[0], q[1] * la[1] / lb[1] + t[1]]).collect();
            let bb = span(&b);
            // Side by side: neighbours share a line.
            if (0..2).any(|k| ba.0[k] > bb.1[k] - tol || bb.0[k] > ba.1[k] - tol) {
                continue;
            }
            let deep = a.iter().any(|&p| deeper(&b, &bb, p)) || b.iter().any(|&p| deeper(a, &ba, p));
            let away = |p: P2, q: P2, lo: P2, hi: P2| (0..2).any(|k| p[k].max(q[k]) < lo[k] || p[k].min(q[k]) > hi[k]);
            let bs: Vec<(P2, P2)> = (0..b.len()).map(|y| (b[y], b[(y + 1) % b.len()])).filter(|s| !away(s.0, s.1, ba.0, ba.1)).collect();
            let cross = (0..a.len()).any(|x| {
                let (a0, a1) = (a[x], a[(x + 1) % a.len()]);
                if away(a0, a1, bb.0, bb.1) {
                    return false;
                }
                let (lo, hi) = span(&[a0, a1]);
                bs.iter().any(|&(b0, b1)| {
                    // To either side by more than rounding: neighbours share a line.
                    let sides = |p: P2, q: P2, r: P2, s: P2| {
                        let e = tol * (q[0] - p[0]).hypot(q[1] - p[1]);
                        let (x, y) = (orient(p, q, r), orient(p, q, s));
                        x.min(y) < -e && x.max(y) > e
                    };
                    !away(b0, b1, lo, hi) && sides(a0, a1, b0, b1) && sides(b0, b1, a0, a1)
                })
            });
            if deep || cross {
                if std::env::var_os("BZK_DEBUG_BLEND").is_some() {
                    eprintln!("parts {i} and {j} of face {}: deep {deep} cross {cross}\n  {a:.3?}\n  {b:.3?}", regions[i].0);
                }
                return Err("blend: two blends overlap in a face".into());
            }
            }
        }
    }
    Ok(())
}

/// Drops vertices and edges no face uses, renumbering the rest.
pub(crate) fn compact(g: &mut GBrep) {
    let mut used_e = vec![false; g.edges.len()];
    for f in &g.faces {
        for &(e, _) in f.wires.iter().flatten() {
            used_e[e] = true;
        }
    }
    let mut emap = vec![usize::MAX; g.edges.len()];
    let mut edges = Vec::new();
    for (i, e) in g.edges.iter().enumerate() {
        if used_e[i] {
            emap[i] = edges.len();
            edges.push(e.clone());
        }
    }
    let mut used_v = vec![false; g.verts.len()];
    for e in &edges {
        used_v[e.v0] = true;
        used_v[e.v1] = true;
    }
    let mut vmap = vec![usize::MAX; g.verts.len()];
    let mut verts = Vec::new();
    for (i, v) in g.verts.iter().enumerate() {
        if used_v[i] {
            vmap[i] = verts.len();
            verts.push(v.clone());
        }
    }
    for e in &mut edges {
        e.v0 = vmap[e.v0];
        e.v1 = vmap[e.v1];
    }
    for f in &mut g.faces {
        for w in &mut f.wires {
            for u in w.iter_mut() {
                u.0 = emap[u.0];
            }
        }
    }
    g.edges = edges;
    g.verts = verts;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_change_far_from_the_blend_is_seen() {
        let g = crate::gprim::box_brep([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [40.0, 30.0, 20.0]);
        let at = |p: P3| (0..g.edges.len()).find(|&e| mark(&g, e).is_some_and(|m| dist(m.0, p) < 1e-9)).unwrap();
        let (a, b) = (at([0.0, 0.0, 10.0]), at([40.0, 30.0, 10.0]));
        let r = blend(&g, &[a, b], 1.0, true).unwrap();
        assert!(changed_far(&g, &r, &[a, b], 1.0).is_empty());
        assert_eq!(changed_far(&g, &r, &[a], 1.0), [b]);
    }
}
