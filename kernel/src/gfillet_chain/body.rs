//! What a run's blend takes away, piece by piece (for `gfillet_cut.rs`).

use super::*;
use crate::gcreate::Profile;
use crate::gfillet_cut::{Piece, Stop, corner};

/// A run as bodies: its pieces in order, how far they reach from the edge, the faces beside it and
/// the distance of a point from its edges.
pub(crate) struct Pieces {
    pub(crate) pieces: Vec<Piece>,
    pub(crate) closed: bool,
    pub(crate) reach: f64,
    pub(crate) edges: Vec<usize>,
    pub(crate) faces: Vec<usize>,
    pub(crate) off: Box<dyn Fn(P3) -> f64>,
    /// What stands in the way at the run's two ends.
    pub(crate) stops: [Vec<Stop>; 2],
}

/// The walls at an end of the run: faces that stand up from one beside its last edge.
fn walls(g: &GBrep, live: &[bool], run: &[Seg], s: &Seg, end: usize) -> R<Vec<Stop>> {
    let v = s.v[end];
    let mut at: Vec<usize> = Vec::new();
    for x in at_vertex(g, live, v) {
        if run.iter().any(|s| s.e == x) || crate::gfillet::inner_edge(g, x) != Some(true) {
            continue;
        }
        let us: Vec<usize> = uses_of(g, x).iter().map(|u| u.0).collect();
        let [a, b] = us[..] else { continue };
        for (f, w) in [(a, b), (b, a)] {
            // The underside of what overhangs the edge lies in the face beside it and stops nothing.
            let under = || matches!((&g.faces[w].surf, s.f.iter().filter(|x| **x != f).map(|&x| &g.faces[x].surf).next()), (Surface::Plane(a), Some(Surface::Plane(b))) if len(cross(a.z, b.z)) < 1e-9 && dot(sub(a.o, b.o), b.z).abs() < 1e-7);
            if s.f.contains(&f) && !s.f.contains(&w) && !at.contains(&w) && !(under() && !crate::budget::env_on!("BZK_NO_OVERHANG")) {
                at.push(w);
            }
        }
    }
    // Two parts of one flat wall are one.
    if let [a, b] = at[..] {
        if let (Surface::Plane(x), Surface::Plane(y)) = (&g.faces[a].surf, &g.faces[b].surf) {
            let p = g.verts[v].p;
            if let (Some(m), Some(n)) = (out_n(g, a, p), out_n(g, b, p)) {
                if dot(m, n) > 1.0 - 1e-12 && dot(sub(x.o, y.o), n).abs() < 1e-7 {
                    at.pop();
                }
            }
        }
    }
    if let [a, b] = at[..] {
        // What is behind both of them only is less than what is behind either.
        let x = at_vertex(g, live, v).into_iter().find(|&x| { let us = uses_of(g, x); us.iter().any(|u| u.0 == a) && us.iter().any(|u| u.0 == b) });
        if x.is_none_or(|x| crate::gfillet::inner_edge(g, x) != Some(true) && !smooth(g, x, v, 1e-6)) {
            return Err("two walls at an end".into());
        }
    }
    let p = g.verts[v].p;
    if dbg_on() {
        eprintln!("walls at the end {end} at {p:?}: {:?}, edges there {:?}", at.iter().map(|&w| kind_s(&g.faces[w].surf)).collect::<Vec<_>>(), at_vertex(g, live, v).iter().map(|&x| (x, uses_of(g, x).iter().map(|u| u.0).collect::<Vec<_>>(), crate::gfillet::inner_edge(g, x))).collect::<Vec<_>>());
    }
    at.iter()
        .map(|&w| match &g.faces[w].surf {
            Surface::Plane(_) => Ok(Stop::Flat { p, n: out_n(g, w, p).ok_or("no normal")? }),
            Surface::Cyl(ax, r) => Ok(Stop::Round { ax: *ax, r: *r, full: !g.faces[w].rev }),
            _ => Err("a wall of another kind at an end".to_string()),
        })
        .collect()
}

/// A straight edge along flat faces and cylinders: one section all along, whose contacts, middle
/// (of a round) and the middles of the sides on cylinders these are.
fn along_cylinders(g: &GBrep, s: &Seg, scale: f64) -> R<(P2, P2, Option<P2>, [Option<P2>; 2])> {
    let other = || "a piece without one section".to_string();
    let Path::Line { d, .. } = &s.path else { return Err(other()) };
    if !matches!(g.edges[s.e].curve, Some(Curve::Line { .. })) || s.taper.is_some() || s.fade.is_some() {
        return Err(other());
    }
    let mut round = [None; 2];
    for i in 0..2 {
        match &g.faces[s.f[i]].surf {
            Surface::Plane(a) if dot(a.z, *d).abs() < 1e-9 => {}
            Surface::Cyl(a, r) if len(cross(a.z, *d)) < 1e-9 => round[i] = Some((s.coords(a.o).1, *r)),
            _ => return Err(other()),
        }
    }
    let f = free::Free::new(g, s, scale)?;
    let (on, c) = f.middle();
    let (p, q, c) = (s.coords(on[0]).1, s.coords(on[1]).1, s.coords(c).1);
    let on = |i: usize, to: P2| round[i].map(|(o, r): (P2, f64)| m2(o, unit2(s2([0.5 * to[0], 0.5 * to[1]], o)), r));
    let mid = s.fillet.then(|| m2(c, unit2(s2([0.0; 2], c)), s.size));
    Ok((p, q, mid, [on(0, p), on(1, q)]))
}

/// The pieces of a run each of which has one section all along, and how far they reach from the edge.
fn sections(c: &Ctx, run: &[Seg], closed: bool) -> R<(Vec<Piece>, f64)> {
    let mut pieces = Vec::new();
    // The contacts and what the piece reaches.
    let mut ends: Vec<[[P3; 2]; 2]> = Vec::new();
    let mut reach = 0.0f64;
    for s in run.iter() {
        if s.sweep.is_some() || s.mitre != [false; 2] {
            return Err("a piece without one section".into());
        }
        let (a, b, mid, sides) = if s.bent { along_cylinders(&c.g, s, c.scale)? } else { (s.contact(0), s.contact(1), s.fillet.then(|| s.on_blend(0.5)), [None; 2]) };
        reach = reach.max(a[0].hypot(a[1])).max(b[0].hypot(b[1]));
        ends.push([0.0, s.len].map(|x| [a, b].map(|q| s.point(x, q))));
        pieces.push(match &s.path {
            Path::Line { p, d, x, y } => Piece::Bar { profile: Profile { o: *p, n: cross(*x, *y), x: *x, loops: vec![corner(a, mid, b, [0.0; 2], sides)] }, along: *d, length: s.len },
            Path::Arc { ax, r } => {
                let out = |q: P2| [if (r + q[0]).abs() < 1e-9 * r { 0.0 } else { r + q[0] }, q[1]];
                if [a, b].iter().any(|q| r + q[0] < -1e-9 * r) {
                    return Err("the ring reaches its axis".into());
                }
                Piece::Turn { profile: Profile { o: ax.o, n: cross(ax.x, ax.z), x: ax.x, loops: vec![corner(out(a), mid.map(out), out(b), [*r, 0.0], [None; 2])] }, ax: *ax, r: *r, angle: s.len / r }
            }
        });
    }
    for k in 0..if closed { run.len() } else { run.len() - 1 } {
        let (a, b) = (ends[k][1], ends[(k + 1) % run.len()][0]);
        if (0..2).any(|i| dist(a[i], b[i]) > 1e-6 * c.size) {
            return Err("two pieces with different sections".into());
        }
    }
    Ok((pieces, reach))
}

/// The run through the edge e, all straight edges and arcs between flat faces and coaxial round
/// ones. A concave edge (`inner`) is a convex one of what lies outside.
pub(crate) fn pieces(g: &GBrep, e: usize, inner: bool, size: f64, fillet: bool) -> R<Pieces> {
    let mut g = g.clone();
    if inner {
        g.faces.iter_mut().for_each(|f| f.rev = !f.rev);
    }
    let (lo, hi) = crate::gprim::bbox(&g);
    let scale = dist(lo, hi).max(1e-9);
    let c = Ctx { g, fillet, size, scale, tol: (1e-9 * scale).max(1e-7), made: Vec::new(), touched: Vec::new(), fresh: Vec::new(), corners: Vec::new(), legs: None, opened: Vec::new() };
    let (run, closed) = c.run(e, &[e])?;
    if dbg_on() {
        eprintln!("bodies of a run, closed {closed}, inner {inner}: {:?}", run.iter().map(|s| (s.e, if s.bent { "bent" } else if s.sweep.is_some() { "sweep" } else if matches!(s.path, Path::Arc { .. }) { "arc" } else { "line" }, s.mitre, s.len, s.t)).collect::<Vec<_>>());
    }
    let (pieces, reach) = match sections(&c, &run, closed) {
        Err(_) if run.iter().any(|s| s.bent || s.sweep.is_some()) && !crate::budget::env_on!("BZK_NO_CHANGING_BODY") => {
            let w = c.changing(&run, closed)?;
            let reach = w.reach();
            (vec![Piece::Changing(w)], reach)
        }
        r => r?,
    };
    let stops = if closed {
        Default::default()
    } else {
        let live = live_edges(&c.g);
        [walls(&c.g, &live, &run, &run[0], 0)?, walls(&c.g, &live, &run, &run[run.len() - 1], 1)?]
    };
    let mut faces: Vec<usize> = run.iter().flat_map(|s| s.f).collect();
    faces.sort_unstable();
    faces.dedup();
    let edges = run.iter().map(|s| s.e).collect();
    // The edges with a changing section, for the distance from them.
    type Along = (Curve, f64, f64, Vec<Box<free::Free>>);
    let along: Vec<Option<Along>> = run.iter().map(|s| {
        let ed = &c.g.edges[s.e];
        let [Piece::Changing(w)] = &pieces[..] else { return None };
        let f = w.free(s.e);
        if f.is_empty() { None } else { Some((ed.curve.clone()?, ed.t0, ed.t1, f)) }
    }).collect();
    let off = move |p: P3| {
        run.iter()
            .zip(&along)
            .map(|(s, along)| match along {
                Some((c, t0, t1, free)) => {
                    let near = [*t0, *t1].map(|t| dist(c.at(t), p)).into_iter().fold(f64::INFINITY, f64::min);
                    let t = c.project(p, None);
                    let t = if let Some(w) = c.period() { t + w * ((0.5 * (t0 + t1) - t) / w).round() } else { t };
                    let d = if t >= *t0 && t <= *t1 { dist(c.at(t), p).min(near) } else { near };
                    if free.iter().any(|f| f.holds(p)) { d } else { f64::INFINITY }
                }
                None => match s.coords(p) {
                (a, q) if a >= 0.0 && a <= s.len => q[0].hypot(q[1]),
                _ => dist(p, s.point(0.0, [0.0; 2])).min(dist(p, s.point(s.len, [0.0; 2]))),
                },
            })
            .fold(f64::INFINITY, f64::min)
    };
    Ok(Pieces { pieces, closed, reach, edges, faces, off: Box::new(off), stops })
}
