//! Blends that run over what lies beside their edge.
//!
//! The blends of `gfillet.rs` trim the two faces at an edge and need them clear of anything else as
//! far as the blend reaches. Drilled plates seldom are: a rounded border comes into a row of holes, a
//! countersink over the border. Two ways round, both exact:
//!
//! - **Fill and cut again.** A recess in the way is filled (its walls go, its rims go from the faces
//!   they lie in, turned round they are the plug), the edge blended, and the plug cut out again.
//! - **Cut with the blend's own body.** What the blend of a circular rim takes away is a ring, turned
//!   about the circle's axis; that of a run of straight edges and arcs a chain of bars and pieces of
//!   rings. It is cut from the solid like any tool; where the edge's faces end before the body
//!   does, there is nothing to take.
//!
//! In both the boolean meets faces on faces and surfaces tangent along an edge throughout, the
//! ordinary case of `gbool/overlay.rs`.

mod block;
mod floor;
mod narrow;
mod walls;
mod widen;

pub(crate) use floor::on_floor;
pub(crate) use widen::widened;

use crate::gbool::BoolOp;
use crate::gbrep::{GBrep, GFace};
use crate::gcreate::{Profile, Seg2};
use crate::gfillet_chain::failed::once;
use crate::geom::*;

type R<T> = Result<T, String>;

thread_local! {
    /// The edge (its middle) that the last blend found in its way.
    static IN_WAY: std::cell::Cell<Option<P3>> = const { std::cell::Cell::new(None) };
}

thread_local! {
    /// Whether a chamfer may go on under a boss and lay its underside bare.
    static UNDER: std::cell::Cell<bool> = const { std::cell::Cell::new(true) };
}

pub(crate) fn under_bosses() -> bool {
    UNDER.with(|x| x.get())
}

/// What f does with the bosses in a chamfer's way kept.
pub(crate) fn keeping_bosses<T>(f: impl FnOnce() -> T) -> T {
    let was = UNDER.with(|x| x.replace(false));
    let r = f();
    UNDER.with(|x| x.set(was));
    r
}

pub(crate) fn in_way(p: Option<P3>) {
    IN_WAY.with(|x| x.set(p));
    if p.is_some() {
        over_rim(p);
    }
}

thread_local! {
    /// A place on the border of a face that the last blend ran over.
    static OVER_RIM: std::cell::Cell<Option<P3>> = const { std::cell::Cell::new(None) };
}

/// What blends found in their way: see `in_way` and `over_rim`.
pub(crate) fn ways() -> [Option<P3>; 2] {
    [IN_WAY.with(|x| x.get()), OVER_RIM.with(|x| x.get())]
}

pub(crate) fn set_ways([a, b]: [Option<P3>; 2]) {
    IN_WAY.with(|x| x.set(a));
    OVER_RIM.with(|x| x.set(b));
}

pub(crate) fn over_rim(p: Option<P3>) {
    OVER_RIM.with(|x| x.set(p));
}

/// A blend that runs over the end of the solid, where this is flat: with the end moved outwards, and cut off
/// again where it was. `blend` is the direct way, and has said where it ran over a border.
pub(crate) fn past_end(g: &GBrep, edges: &[usize], size: f64, blend: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> Option<GBrep> {
    if crate::budget::env_on!("BZK_NO_BLEND_PAST_END") {
        return None;
    }
    let p = OVER_RIM.with(|x| x.take())?;
    let r = beyond(g, edges, size, p, blend);
    note(|| format!("past an end near {p:?}: {:?}", r.as_ref().map(|_| ())));
    r.ok()
}

fn beyond(g: &GBrep, edges: &[usize], size: f64, p: P3, blend: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> R<GBrep> {
    let (lo, hi) = crate::gprim::bbox(g);
    let tol = 1e-6 * dist(lo, hi).max(1.0);
    let near = |e: usize| g.edges[e].curve.as_ref().is_some_and(|c| crate::gbool::near_curve(c, g.edges[e].t0, g.edges[e].t1, p).0 < 1e-2 * size);
    // Nothing of the solid stands beyond it, so that all beyond it can go again.
    let last = |f: usize| {
        let Surface::Plane(a) = &g.faces[f].surf else { return None };
        let n = if g.faces[f].rev { mul(a.z, -1.0) } else { a.z };
        let within = g.edges.iter().filter(|e| !e.pcs.is_empty() || e.curve.is_some()).all(|e| {
            e.curve.as_ref().is_none_or(|c| (0..=16).all(|k| dot(sub(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 16.0), a.o), n) < tol))
        });
        within.then_some((f, a.o, n))
    };
    let (f, o, n) = (0..g.faces.len())
        .filter(|&f| g.faces[f].wires.iter().flatten().any(|u| near(u.0)) && !g.faces[f].wires.iter().flatten().any(|u| edges.contains(&u.0)))
        .find_map(last)
        .ok_or("no flat end there")?;
    let marks: Vec<_> = edges.iter().map(|&e| crate::gfillet::mark(g, e)).collect::<Option<_>>().ok_or("an edge without a middle")?;
    let mut e = String::from("no way");
    for by in [2.5, 10.0] {
        let h = crate::gedit::edit(g, &[f], crate::gedit::Edit::Offset(by * size))?;
        let es = marks.iter().map(|m| crate::gfillet::find_mark(&h, *m)).collect::<Option<Vec<_>>>().ok_or("an edge that moves with the end")?;
        over_rim(None);
        match blend(&h, &es) {
            Ok(r) => {
                let (r, _) = crate::gsplit::split_plane(&r, o, n)?;
                if r.solids.len() != g.solids.len() {
                    return Err("a piece comes off".into());
                }
                // The part with the rest of the solid, not what stood beyond.
                let deep = |g: &GBrep| g.verts.iter().map(|v| dot(sub(v.p, o), n)).fold(0.0, f64::min);
                if deep(&r) > 0.9 * deep(g) {
                    return Err("the wrong part".into());
                }
                return Ok(r);
            }
            Err(x) => e = x,
        }
        if OVER_RIM.with(|x| x.take()).is_none() {
            break;
        }
    }
    Err(e)
}

fn narrow_on() -> bool {
    !crate::budget::env_on!("BZK_NO_NARROW_FACE")
}

fn on() -> bool {
    !crate::budget::env_on!("BZK_NO_BLEND_CUT")
}

/// The edges of g (all convex, or all concave: `inner`) blended although something is in the way,
/// or None. `blend` is the direct way.
pub(crate) fn over(g: &GBrep, edges: &[usize], size: f64, fillet: bool, inner: bool, blend: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> Option<GBrep> {
    if !on() {
        return None;
    }
    once(0, g, edges, size, [fillet, inner, false], || by_body(g, edges, size, fillet, inner, blend)).map_err(|e| note(|| format!("from a block: {e}"))).ok()
}

fn by_body(g: &GBrep, edges: &[usize], size: f64, fillet: bool, inner: bool, blend: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> R<GBrep> {
    note(|| format!("try: {} faces, edges {edges:?}, way {:?}", g.faces.len(), ways()));
    // One body after the other is tried: a refusal must not take long.
    let _part = crate::budget::part(3000);
    let way = IN_WAY.with(|x| x.take());
    let r = way.ok_or_else(|| "nothing in the way".to_string()).and_then(|p| filled(g, edges, size, p, inner.then_some(size), blend)).or_else(|e| {
        note(|| format!("filling: {e}"));
        // More than two at a corner need a patch there.
        let ends = |v: usize| edges.iter().filter(|&&e| g.edges[e].v0 == v || g.edges[e].v1 == v).count();
        if edges.iter().any(|&e| ends(g.edges[e].v0) > 2 || ends(g.edges[e].v1) > 2) {
            return Err("a corner of three blends".into());
        }
        let bodies = edges.iter().try_fold(Vec::<Body>::new(), |mut all, &e| {
            if !all.iter().any(|b| b.holds(e)) {
                all.push(Body::new(g, e, size, fillet)?);
            }
            Ok::<_, String>(all)
        });
        if let Err(e) = &bodies {
            note(|| format!("together: {e}"));
        }
        // Bodies end straight. Where two along the same face meet at a corner they would have to go
        // round, a piece would be missing between them.
        let beside = |a: usize, b: usize| g.faces.iter().any(|f| [a, b].iter().all(|x| f.wires.iter().flatten().any(|u| u.0 == *x)));
        let apart = |a: usize, b: usize| a != b && !bodies.as_ref().is_ok_and(|all| all.iter().any(|x| x.holds(a) && x.holds(b)));
        let round = |v: usize| {
            let at: Vec<usize> = (0..g.edges.len()).filter(|&e| g.edges[e].curve.is_some() && (g.edges[e].v0 == v || g.edges[e].v1 == v)).collect();
            let mine: Vec<usize> = at.iter().copied().filter(|e| edges.contains(e)).collect();
            let [a, b] = mine[..] else { return false };
            apart(a, b) && beside(a, b) && at.iter().any(|e| !mine.contains(e) && !crate::gfillet::smooth_edge(g, *e) && crate::gfillet::inner_edge(g, *e) == Some(!inner))
        };
        if !crate::budget::env_on!("BZK_NO_ROUND_CORNER") && edges.iter().any(|&e| round(g.edges[e].v0) || round(g.edges[e].v1)) {
            return Err("two blends that go round a corner".into());
        }
        // All of them so, or those of which each stands alone and does not go the direct way.
        if let Ok(b) = bodies {
            return b.iter().try_fold(g.clone(), |h, b| b.apply(&h, g, inner)).or_else(|x| {
                // Fitted to a face narrower than the blend at the edge's middle, which is wider elsewhere.
                if !walls::on() || !b.iter().any(|b| matches!(b, Body::Ring(_, _, t, _) if t.2.fitted) || matches!(b, Body::Run { wide, .. } if wide.fitted)) {
                    return Err(x);
                }
                note(|| format!("fitted: {x}"));
                let plain = edges.iter().try_fold(Vec::<Body>::new(), |mut all, &e| {
                    if !all.iter().any(|b| b.holds(e)) {
                        all.push(Body::made(g, e, size, fillet, false)?);
                    }
                    Ok::<_, String>(all)
                });
                plain.and_then(|b| b.iter().try_fold(g.clone(), |h, b| b.apply(&h, g, inner))).map_err(|y| { note(|| format!("not fitted: {y}")); x })
            });
        }
        let mut h = g.clone();
        for m in edges.iter().filter_map(|&e| crate::gfillet::mark(g, e)) {
            // Gone with the run of another one.
            let Some(e) = crate::gfillet::find_mark(&h, m) else { continue };
            h = match blend(&h, &[e]) {
                Ok(x) => x,
                Err(_) => Body::new(&h, e, size, fillet)?.apply(&h, &h, inner)?,
            };
        }
        Ok(h)
    });
    r.or_else(|e| {
        note(|| format!("cutting: {e}"));
        let run = crate::gfillet_chain::onward(g, edges);
        let bodies = run.iter().try_fold(Vec::<Body>::new(), |mut all, &e| {
            if !all.iter().any(|b| b.holds(e)) {
                all.push(block::body(g, e, &run, size, fillet, inner)?);
            }
            Ok::<_, String>(all)
        })?;
        bodies.iter().try_fold(g.clone(), |h, b| b.apply(&h, g, inner))
    })
}

/// The blend of the run through each of the edges, as a body cut off (or put on) that goes on beyond the
/// run's ends as its last pieces do.
pub(crate) fn bodies(g: &GBrep, edges: &[usize], size: f64, inner: bool) -> R<GBrep> {
    let mut all: Vec<Body> = Vec::new();
    for &e in edges {
        if !all.iter().any(|b| b.holds(e)) {
            all.push(Body::new(g, e, size, true)?);
        }
    }
    // A wall that bends away slowly is left late.
    all.iter().try_fold(g.clone(), |h, b| b.apply_by(&h, g, inner, &[0.11, 0.83, 3.1, 7.3, 17.0]))
}

fn note(s: impl Fn() -> String) {
    if std::env::var_os("BZK_DEBUG_BLEND").is_some() {
        eprintln!("blend over: {}", s());
    }
}

/// With the recesses in the way filled, blended, and cut out again. A blend that fills a corner (of
/// this size: `up`) lies over their mouths: they go on through it.
fn filled(g: &GBrep, edges: &[usize], size: f64, first: P3, up: Option<f64>, blend: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> R<GBrep> {
    let marks: Vec<_> = edges.iter().filter_map(|&e| crate::gfillet::mark(g, e)).collect();
    let (mut h, mut plugs, mut at, mut shafts, mut bosses) = (g.clone(), Vec::new(), first, Vec::new(), Vec::new());
    let mut r = loop {
        if plugs.len() + bosses.len() == 32 {
            return Err("too much in the way".into());
        }
        let (rest, plug, walls, boss) = fill(&h, at)?;
        if boss {
            bosses.push((plug, walls));
        } else {
            if up.is_some() {
                for f in walls..plug.faces.len() {
                    shafts.push(upright(&plug, f, walls)?);
                }
            }
            plugs.push((plug, walls));
        }
        h = rest;
        let es = marks.iter().map(|m| crate::gfillet::find_mark(&h, *m).ok_or_else(|| "the edge itself is in the way".to_string())).collect::<R<Vec<_>>>()?;
        in_way(None);
        match blend(&h, &es) {
            Ok(x) => break x,
            Err(e) => at = IN_WAY.with(|x| x.take()).ok_or(e)?,
        }
    };
    note(|| format!("{} recesses filled, {} bosses taken off", plugs.len(), bosses.len()));
    // Where a blend goes under the foot of a boss, the boss's walls go on down to it.
    for (b, walls) in &bosses {
        let feet: Vec<usize> = (*walls..b.faces.len()).collect();
        let long = crate::gedit::edit(b, &feet, crate::gedit::Edit::Offset(2.2 * size))?;
        let within = crate::gbool::boolean(&long, g, BoolOp::Common)?;
        r = crate::gbool::boolean(&r, &within, BoolOp::Fuse)?;
        if r.solids.len() != g.solids.len() {
            return Err("a boss that comes off".into());
        }
    }
    for (p, walls) in &plugs {
        r = crate::gbool::boolean(&r, p, BoolOp::Cut).or_else(|e| {
            // Its mouth lies on the faces beside the blend: once more with the mouth raised, where nothing
            // stands over it.
            let lids: Vec<usize> = (*walls..p.faces.len()).collect();
            let up = crate::gedit::edit(p, &lids, crate::gedit::Edit::Offset(0.25 * size))?;
            if crate::budget::env_on!("BZK_NO_PLUG_RAISED") || !crate::gbool::boolean(g, &up, BoolOp::Common)?.solids.is_empty() {
                return Err(e);
            }
            crate::gbool::boolean(&r, &up, BoolOp::Cut)
        })?;
    }
    for (lid, n) in shafts {
        r = through(g, &r, &lid, n, up.unwrap_or(0.0))?;
    }
    Ok(r)
}

/// The mouth f of a recess (its first faces are its walls) as a solid of no height worth speaking of
/// yet: its outline alone, with the way up. Its walls must stand upright on it.
fn upright(plug: &GBrep, f: usize, walls: usize) -> R<(GBrep, P3)> {
    let Surface::Plane(_) = &plug.faces[f].surf else { return Err("a mouth that is not flat".into()) };
    let e0 = plug.faces[f].wires.iter().flatten().next().ok_or("no mouth")?.0;
    let at = |e: usize, x: f64| { let ed = &plug.edges[e]; ed.curve.as_ref().map(|c| c.at(ed.t0 + (ed.t1 - ed.t0) * x)) };
    let n = at(e0, 0.5).and_then(|p| crate::gfillet_chain::out_n(plug, f, p)).ok_or("no normal")?;
    for &(e, _) in plug.faces[f].wires.iter().flatten() {
        let w = (0..walls).find(|&w| plug.faces[w].wires.iter().flatten().any(|u| u.0 == e)).ok_or("a mouth without a wall")?;
        let up = (0..=8).all(|k| at(e, k as f64 / 8.0).and_then(|p| crate::gfillet_chain::out_n(plug, w, p)).is_some_and(|m| dot(m, n).abs() < 1e-9));
        if !up || !matches!(plug.faces[w].surf, Surface::Plane(_) | Surface::Cyl(..)) {
            return Err("a recess whose walls are not upright".into());
        }
    }
    Ok((crate::gcreate::extrude_face(plug, f, 1.0)?, n))
}

/// The recess with this mouth cut on through a blend over it.
fn through(g: &GBrep, r: &GBrep, lid: &GBrep, n: P3, size: f64) -> R<GBrep> {
    let foot = lid.verts.iter().map(|v| dot(v.p, n)).fold(f64::INFINITY, f64::min);
    for h in [1.001, 4.0] {
        let cap = (0..lid.faces.len())
            .find(|&f| matches!(&lid.faces[f].surf, Surface::Plane(a) if len(cross(a.z, n)) < 1e-9 && dot(a.o, n) > foot + 0.5))
            .ok_or("no lid")?;
        let mut shaft = crate::gedit::edit(lid, &[cap], crate::gedit::Edit::Offset(h * size - 1.0))?;
        for f in &mut shaft.faces {
            f.tag = if matches!(&f.surf, Surface::Plane(a) if len(cross(a.z, n)) < 1e-9 && dot(a.o, n) > foot + 0.5 * h * size) { CAPS[0] } else { 0 };
        }
        // Nothing else may stand over the mouth.
        if !crate::gbool::boolean(g, &shaft, BoolOp::Common)?.solids.is_empty() {
            return Err("something stands over a recess".into());
        }
        let x = crate::gbool::boolean(r, &shaft, BoolOp::Cut)?;
        if !x.faces.iter().any(|f| f.tag == CAPS[0]) {
            return Ok(x);
        }
    }
    Err("a blend too high over a recess".into())
}

/// The solid without the recess whose edge runs through p, and the recess as a solid with the number
/// of its walls: they are its first faces. So also for a boss, where the last one says so.
fn fill(g: &GBrep, p: P3) -> R<(GBrep, GBrep, usize, bool)> {
    let e = (0..g.edges.len())
        .filter_map(|e| g.edges[e].curve.as_ref().map(|c| (crate::gbool::near_curve(c, g.edges[e].t0, g.edges[e].t1, p).0, e)))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .ok_or("no edge")?
        .1;
    let mut at: Vec<Vec<usize>> = vec![Vec::new(); g.edges.len()];
    for (f, fc) in g.faces.iter().enumerate() {
        fc.wires.iter().flatten().for_each(|u| at[u.0].push(f));
    }
    // The wire of a face that the edge is in, not its outer one.
    let start = at[e].iter().find_map(|&f| {
        let w = g.faces[f].wires.iter().position(|w| w.iter().any(|u| u.0 == e))?;
        (inner(g, f, w) == Some(true)).then_some((f, w))
    });
    let start = start.ok_or("not a hole's rim")?;
    // From the rim over the walls; a further inner wire of a face is another mouth.
    let mut mouths = vec![start];
    let mut walls: Vec<usize> = Vec::new();
    let mut todo: Vec<(usize, usize)> = g.faces[start.0].wires[start.1].iter().map(|u| (u.0, start.0)).collect();
    while let Some((e, from)) = todo.pop() {
        for &f in at[e].iter().filter(|&&f| f != from) {
            if walls.contains(&f) || mouths.iter().any(|&(m, w)| m == f && g.faces[f].wires[w].iter().any(|u| u.0 == e)) {
                continue;
            }
            let w = g.faces[f].wires.iter().position(|w| w.iter().any(|u| u.0 == e)).unwrap();
            if g.faces[f].wires.len() > 1 && inner(g, f, w).ok_or("a rim that cannot be told")? {
                mouths.push((f, w));
                todo.extend(g.faces[f].wires[w].iter().map(|u| (u.0, f)));
            } else {
                walls.push(f);
                if walls.len() > 200 {
                    return Err("not a small recess".into());
                }
                todo.extend(g.faces[f].wires.iter().flatten().map(|u| (u.0, f)));
            }
        }
    }
    if mouths.iter().any(|m| walls.contains(&m.0)) {
        return Err("a recess round a face".into());
    }
    let mut rest = g.clone();
    let mut plug = GBrep { verts: g.verts.clone(), edges: g.edges.clone(), ..Default::default() };
    for &f in &walls {
        let mut w = g.faces[f].clone();
        w.rev = !w.rev;
        plug.faces.push(w);
    }
    for (k, &(f, w)) in mouths.iter().enumerate() {
        let fc = &g.faces[f];
        // Its boundary the other way round is that of a face like it.
        let lid: Vec<(usize, bool)> = fc.wires[w].iter().rev().map(|u| (u.0, !u.1)).collect();
        plug.faces.push(GFace { surf: fc.surf.clone(), rev: fc.rev, wires: vec![lid].into(), tol: fc.tol, tag: 0 });
        plug.edges.iter_mut().for_each(|ed| {
            if let Some(i) = ed.pcs.iter().position(|x| x.0 == f) {
                let mut pc = ed.pcs[i].clone();
                pc.0 = usize::MAX - k;
                ed.pcs.push(pc);
            }
        });
    }
    // Parameter curves belong to face numbers.
    let new = |f: usize| if f > usize::MAX - mouths.len() { Some(walls.len() + (usize::MAX - f)) } else { walls.iter().position(|&w| w == f) };
    for ed in &mut plug.edges {
        ed.pcs = ed.pcs.drain(..).filter_map(|mut x| new(x.0).map(|f| { x.0 = f; x })).collect();
    }
    crate::gfillet::compact(&mut plug);
    let size = { let (lo, hi) = crate::gprim::bbox(g); dist(lo, hi) };
    crate::gbool::assemble(&mut plug, 1e-3 * size)?;
    let v = crate::gmass::volume(&plug).unwrap_or(0.0);
    let boss = v < 0.0 && !crate::budget::env_on!("BZK_NO_BOSS_IN_WAY");
    if plug.solids.len() != 1 || !(v > 0.0 || boss) {
        return Err("something stands in the way".into());
    }
    if boss {
        plug.faces.iter_mut().for_each(|f| f.rev = !f.rev);
    }
    for &(f, w) in &mouths {
        rest.faces[f].wires[w].clear();
    }
    rest.faces.iter_mut().for_each(|f| f.wires.retain(|w| !w.is_empty()));
    let left: Vec<usize> = (0..g.faces.len()).filter(|f| !walls.contains(f)).collect();
    rest.faces = left.iter().map(|&f| rest.faces[f].clone()).collect();
    for ed in &mut rest.edges {
        ed.pcs = ed.pcs.drain(..).filter_map(|mut x| left.binary_search(&x.0).ok().map(|f| { x.0 = f; x })).collect();
    }
    crate::gfillet::compact(&mut rest);
    crate::gbool::assemble(&mut rest, 1e-3 * size)?;
    Ok((rest, plug, walls.len(), boss))
}

/// Whether wire w of face f bounds a hole in it. None where that is not plain.
fn inner(g: &GBrep, f: usize, w: usize) -> Option<bool> {
    let fc = &g.faces[f];
    if fc.wires.len() < 2 {
        return Some(false);
    }
    let Surface::Plane(ax) = &fc.surf else {
        // On a round wall: a wire that does not go round it and runs the other way.
        return round_inner(g, f, w);
    };
    let ps: Vec<P2> = points(g, &fc.wires[w]).into_iter().map(|p| crate::gbool::local2(ax, p)).collect();
    Some(area(&ps) < 0.0)
}

fn round_inner(g: &GBrep, f: usize, w: usize) -> Option<bool> {
    let fc = &g.faces[f];
    let mut uv = Vec::new();
    for &(e, fw) in &fc.wires[w] {
        let ed = &g.edges[e];
        let pc = ed.pcs.iter().find(|x| x.0 == f)?;
        let pc = if fw { &pc.1 } else { pc.2.as_ref().unwrap_or(&pc.1) };
        for k in 0..32 {
            let x = k as f64 / 32.0;
            let x = if fw { x } else { 1.0 - x };
            uv.push(pc.at(ed.t0 + (ed.t1 - ed.t0) * x));
        }
    }
    let gap = |a: P2, b: P2| (a[0] - b[0]).abs().max((a[1] - b[1]).abs());
    let far = uv.windows(2).map(|x| gap(x[0], x[1])).fold(0.0, f64::max);
    if gap(uv[0], *uv.last()?) > 1.5 * far + 1e-9 {
        return Some(false);
    }
    Some(area(&uv) < 0.0)
}

fn area(p: &[P2]) -> f64 {
    (0..p.len()).map(|i| (p[i], p[(i + 1) % p.len()])).map(|(a, b)| 0.5 * (a[0] * b[1] - a[1] * b[0])).sum()
}

fn points(g: &GBrep, w: &[(usize, bool)]) -> Vec<P3> {
    let mut out = Vec::new();
    for &(e, fw) in w {
        let ed = &g.edges[e];
        let Some(c) = &ed.curve else { continue };
        let n = if matches!(c, Curve::Line { .. }) { 1 } else { 32 };
        out.extend((0..n).map(|k| {
            let x = k as f64 / n as f64;
            c.at(ed.t0 + (ed.t1 - ed.t0) * if fw { x } else { 1.0 - x })
        }));
    }
    out
}

/// What a blend wider than a face beside its edge comes to (narrow.rs).
#[derive(Clone, Default)]
struct Wide {
    fitted: bool,
    /// The contacts that lie beyond the solid.
    out: [bool; 2],
    /// The far edges of the faces that it goes over.
    far: Vec<usize>,
    /// The size of a block's blend.
    size: f64,
}

/// The marks of a body's two ends among its faces.
const CAPS: [u32; 2] = [u32::MAX, u32::MAX - 1];
/// That of its faces along the solid's own.
const HOST: u32 = u32::MAX - 2;
/// The tag of the body's other faces.
const BODY: u32 = u32::MAX - 3;
/// That of its ends at walls beside the edge.
const WALL: u32 = u32::MAX - 4;

/// What the blend of an edge takes away (or, at a concave edge, puts on).
enum Body {
    /// Of a full circle.
    Ring(GBrep, Vec<usize>, Touch, walls::Walls),
    /// Of a full circle, reaching its axis (the round bottom of a hole, the round end of a pin):
    /// all of it up to the axis, and what is put back of that.
    Tip(GBrep, GBrep, Vec<usize>, Touch),
    /// Of edges round a flat face with upright walls, from a plain block (block.rs).
    Block(GBrep, Vec<usize>, Touch, walls::Walls),
    /// Of a run of edges that go on smoothly, straight ones and arcs, and the edges it goes over.
    Run { pieces: Vec<Piece>, closed: bool, reach: f64, edges: Vec<usize>, stops: [Vec<Stop>; 2], wide: Wide, walls: walls::Walls },
}

/// A wall at which a run ends, in place of its solid all of space behind its surface.
pub(crate) enum Stop {
    /// A point and the way out.
    Flat { p: P3, n: P3 },
    /// The solid lies within the cylinder, or round it.
    Round { ax: Ax, r: f64, full: bool },
}

impl Stop {
    /// How far a point is in front of the wall.
    fn before(&self, q: P3) -> f64 {
        match self {
            Stop::Flat { p, n } => dot(sub(q, *p), *n),
            Stop::Round { ax, r, full } => {
                let d = sub(q, ax.o);
                let h = len(sub(d, mul(ax.z, dot(d, ax.z)))) - r;
                if *full { h } else { -h }
            }
        }
    }
    /// The part of the body in front of it.
    fn trim(&self, b: &GBrep) -> R<GBrep> {
        let crate::gextent::Extent { lo, hi } = crate::gextent::bounds(b);
        let m = mul(add(lo, hi), 0.5);
        let l = 1.5 * dist(lo, hi);
        let (tool, op) = match self {
            Stop::Flat { p, n } => {
                let o = madd(m, *n, dot(sub(*p, m), *n));
                let x = Ax::new(o, *n, None).x;
                let q = [[-l, -l], [l, -l], [l, l], [-l, l]];
                let sides = (0..4).map(|k| Seg2::Line { a: q[k], b: q[(k + 1) % 4] }).collect();
                (crate::gcreate::extrude(&Profile { o, n: *n, x, loops: vec![sides] }, -l)?, BoolOp::Cut)
            }
            Stop::Round { ax, r, full } => {
                let o = madd(ax.o, ax.z, dot(sub(m, ax.o), ax.z) - l);
                let p = Profile { o, n: ax.z, x: ax.x, loops: vec![vec![Seg2::Circle { c: [0.0; 2], r: *r }]] };
                (crate::gcreate::extrude(&p, 2.0 * l)?, if *full { BoolOp::Cut } else { BoolOp::Common })
            }
        };
        let r = crate::gbool::boolean(b, &tool, op)?;
        if r.faces.is_empty() { Err("nothing of the blend is left at its end".into()) } else { Ok(r) }
    }
}

/// A section moved along a line or round an axis.
#[derive(Clone)]
pub(crate) enum Piece {
    Bar { profile: Profile, along: P3, length: f64 },
    /// The arc's radius, and the angle.
    Turn { profile: Profile, ax: Ax, r: f64, angle: f64 },
    /// A whole run whose section changes.
    Changing(crate::gfillet_chain::Changing),
}

/// Where a blend touches the two faces: the frame in which its section stands (turned about the
/// axis, or moved along the normal) and the two contacts there.
struct Touch(Vec<(Ax, bool, [P2; 2])>, Vec<[Curve; 2]>, Wide);

impl Touch {
    /// A blend that reaches one of its faces nowhere is none of that edge: the body would take away
    /// far more than the corner.
    fn check(&self, r: GBrep) -> R<GBrep> {
        for i in (0..2).filter(|&i| !self.2.out[i]) {
            let on = |p: P3| {
                self.0.iter().any(|(ax, turned, c)| {
                    let q = ax.local(p);
                    let q = if *turned { [q[0].hypot(q[1]), q[2]] } else { [q[0], q[1]] };
                    (q[0] - c[i][0]).hypot(q[1] - c[i][1]) < 1e-5
                }) || self.1.iter().any(|c| dist(c[i].at(c[i].project(p, None)), p) < 1e-5)
            };
            let point = self.0.iter().any(|(_, turned, c)| *turned && c[i][0] == 0.0);
            if !point && !r.edges.iter().any(|e| e.curve.as_ref().is_some_and(|c| [0.25, 0.5, 0.75].iter().all(|x| on(c.at(e.t0 + (e.t1 - e.t0) * x))))) {
                return Err("the blend does not touch both faces".into());
            }
        }
        Ok(r)
    }
}

impl Piece {
    fn touch(&self) -> Option<(Ax, bool, [P2; 2])> {
        let (Piece::Bar { profile, .. } | Piece::Turn { profile, .. }) = self else { return None };
        let (Seg2::Line { a, b } | Seg2::Arc { a, b, .. }) = profile.loops[0].first()? else { return None };
        Some(match self {
            Piece::Bar { .. } => (Ax { o: profile.o, z: profile.n, x: profile.x, y: cross(profile.n, profile.x) }, false, [*a, *b]),
            Piece::Turn { ax, .. } => (*ax, true, [*a, *b]),
            Piece::Changing(_) => return None,
        })
    }

    /// The body, going on beyond its two ends by the given lengths, its ends marked where they do.
    fn body(&self, on: [f64; 2]) -> R<GBrep> {
        // An end: the edge's point there and the way through.
        let (mut b, ends) = match self {
            Piece::Changing(c) => return c.body(on, CAPS),
            Piece::Bar { profile, along, length } => {
                let mut p = profile.clone();
                p.o = madd(p.o, *along, -on[0]);
                let d = length + on[0] + on[1];
                // The frame's normal is the edge's direction, or against it.
                let b = crate::gcreate::extrude(&p, d * dot(p.n, *along).signum())?;
                (b, [(p.o, *along), (madd(p.o, *along, d), *along)])
            }
            Piece::Turn { profile, ax, r, angle } => {
                let by = on.map(|x| x / r);
                let all = angle + by[0] + by[1];
                if all > std::f64::consts::TAU - 0.05 {
                    return Err("an arc goes on over its own start".into());
                }
                let turned = |v: P3, a: f64| {
                    let q = [dot(v, ax.x), dot(v, ax.y), dot(v, ax.z)];
                    let (s, c) = a.sin_cos();
                    add(add(mul(ax.x, q[0] * c - q[1] * s), mul(ax.y, q[0] * s + q[1] * c)), mul(ax.z, q[2]))
                };
                let mut p = profile.clone();
                (p.n, p.x) = (turned(p.n, -by[0]), turned(p.x, -by[0]));
                let b = crate::gcreate::revolve(&p, ax.o, ax.z, all, 0.0)?;
                (b, [(madd(ax.o, p.x, *r), p.n), (madd(ax.o, turned(p.x, all), *r), turned(p.n, all))])
            }
        };
        let GBrep { verts, edges, faces, .. } = &mut b;
        for f in faces {
            if let Surface::Plane(ax) = &f.surf {
                for (k, (p, d)) in ends.iter().enumerate() {
                    if len(cross(ax.z, *d)) < 1e-9 && f.wires.iter().flatten().any(|u| dist(verts[edges[u.0].v0].p, *p).min(dist(verts[edges[u.0].v1].p, *p)) < 1e-7) {
                        f.tag = CAPS[k];
                    }
                }
            }
        }
        Ok(b)
    }
}

impl Body {
    /// Fitted to the faces beside the edge that are narrower than the blend; where that has no
    /// answer (a face that becomes narrow only somewhere along the run), as wide as it is.
    fn new(g: &GBrep, e: usize, size: f64, fillet: bool) -> R<Body> {
        if !narrow_on() {
            return Body::made(g, e, size, fillet, false);
        }
        Body::made(g, e, size, fillet, true).or_else(|x| Body::made(g, e, size, fillet, false).map_err(|_| x))
    }

    fn made(g: &GBrep, e: usize, size: f64, fillet: bool, fit: bool) -> R<Body> {
        once(1, g, &[e], size, [fillet, fit, false], || Body::make(g, e, size, fillet, fit))
    }

    fn make(g: &GBrep, e: usize, size: f64, fillet: bool, fit: bool) -> R<Body> {
        let inner = crate::gfillet::inner_edge(g, e).ok_or("an edge of no kind")?;
        let ed = &g.edges[e];
        match ed.curve.as_ref().ok_or("a pole")? {
            Curve::Circle { ax, r } if (ed.t1 - ed.t0).abs() > std::f64::consts::TAU - 1e-9 => Body::ring(g, e, (ax, *r), inner, size, fillet, fit),
            _ => {
                let mut run = crate::gfillet_chain::pieces(g, e, inner, size, fillet)?;
                let mut wide = Wide::default();
                if fit && run.pieces.len() == run.edges.len() {
                    let fits = run.edges.iter().zip(&run.pieces).map(|(&e, p)| narrow::fitted(g, e, p, inner, size, fillet)).collect::<R<Vec<_>>>()?;
                    if fits.iter().any(Option::is_some) {
                        for (k, f) in fits.into_iter().enumerate() {
                            let f = f.ok_or("a face that becomes narrow along the run")?;
                            if k > 0 && f.wide.out != wide.out {
                                return Err("a face whose far edge changes along the run".into());
                            }
                            wide = Wide { fitted: true, out: f.wide.out, far: [&wide.far[..], &f.wide.far].concat(), size: 0.0 };
                            run.pieces[k] = f.piece;
                            run.faces.extend(f.faces.iter().filter(|x| !run.faces.contains(x)).copied().collect::<Vec<_>>());
                            run.reach = if k == 0 { f.reach } else { run.reach.max(f.reach) };
                        }
                    }
                }
                let far = 1.001 * run.reach.max(size);
                let mut walls = clear(g, &run.faces, &[&run.edges[..], &wide.far].concat(), inner, &|q| (run.off)(q) < far && run.stops.iter().flatten().all(|s| s.before(q) > 1e-6 * size))?;
                if let (true, Some(ring)) = (run.closed, whole_ring(&run.pieces, &run.edges, &wide)) {
                    return ring.and_then(|b| b.beside(&mut walls));
                }
                Ok(Body::Run { pieces: run.pieces, closed: run.closed, reach: run.reach, edges: run.edges, stops: run.stops, wide, walls })
            }
        }
    }

    fn ring(g: &GBrep, e: usize, (ax, r): (&Ax, f64), inner: bool, size: f64, fillet: bool, fit: bool) -> R<Body> {
        let ed = &g.edges[e];
        // The section's plane: through a point p of the edge, across it.
        let (p, t) = ed.curve.as_ref().unwrap().d1(ed.t0);
        let t = unit(t);
        let fs: Vec<usize> = (0..g.faces.len()).filter(|&f| g.faces[f].wires.iter().flatten().any(|u| u.0 == e)).collect();
        let &[a, b] = fs.as_slice() else { return Err("not between two faces".into()) };
        let straight = |f: usize| match &g.faces[f].surf {
            Surface::Plane(b) => len(cross(b.z, ax.z)) < 1e-9,
            Surface::Cyl(b, _) | Surface::Cone(b, ..) => {
                let d = sub(b.o, ax.o);
                len(cross(b.z, ax.z)) < 1e-9 && len(sub(d, mul(ax.z, dot(d, ax.z)))) < 1e-7
            }
            _ => false,
        };
        if !straight(a) || !straight(b) {
            return Err("a face whose outline is not straight".into());
        }
        let ns = [a, b].map(|f| crate::gfillet_chain::out_n(g, f, p));
        let [Some(na), Some(nb)] = ns else { return Err("no normal".into()) };
        // From the edge into each face: away from the side the other one faces, or, where the
        // edge is concave, towards it.
        let into = |n: P3, other: P3| {
            let d = unit(cross(t, n));
            if (dot(d, other) < 0.0) != inner { d } else { mul(d, -1.0) }
        };
        let (da, db) = (into(na, nb), into(nb, na));
        let c = dot(da, db);
        if c.abs() > 1.0 - 1e-6 {
            return Err("a smooth edge".into());
        }
        let half = 0.5 * c.acos();
        let l = if fillet { size / half.tan() } else { size };
        let (qa, qb) = (madd(p, da, l), madd(p, db, l));
        let out = unit(sub(p, ax.o));
        if [qa, qb].iter().any(|q| dot(sub(*q, ax.o), out) < -1e-9 * r) {
            return Err("the ring reaches its axis".into());
        }
        // The section's frame: the axis is y.
        let (o, x, y) = (ax.o, out, ax.z);
        // A contact on the axis itself (the round bottom of a hole) is there exactly.
        let flat = |q: P3| [dot(sub(q, o), x), dot(sub(q, o), y)].map(|c| if c.abs() < 1e-9 * r { 0.0 } else { c });
        let mid = fillet.then(|| flat(madd(p, unit(add(da, db)), size / half.sin() - size)));
        let mut profile = Profile { o, n: cross(x, y), x, loops: vec![corner(flat(qa), mid, flat(qb), flat(p), [None; 2])] };
        let (mut wide, mut faces, mut reach) = (Wide::default(), vec![a, b], l);
        if fit {
            let piece = Piece::Turn { profile: profile.clone(), ax: *ax, r, angle: std::f64::consts::TAU };
            if let Some(f) = narrow::fitted(g, e, &piece, inner, size, fillet)? {
                (wide, faces, reach) = (f.wide, f.faces, f.reach);
                if let Piece::Turn { profile: p, .. } = f.piece {
                    profile = p;
                }
            }
        }
        let far = 1.001 * reach.max(size);
        let h0 = dot(sub(p, ax.o), ax.z);
        let mut walls = clear(g, &faces, &[&[e][..], &wide.far].concat(), inner, &|q| {
            let d = sub(q, ax.o);
            let h = dot(d, ax.z);
            (h - h0).hypot(len(sub(d, mul(ax.z, h))) - r) < far
        })?;
        turned(&profile, ax, &[e], &wide)?.beside(&mut walls)
    }

    /// The same with the walls that stand in its way.
    fn beside(mut self, on: &mut walls::Walls) -> R<Body> {
        match &mut self {
            Body::Ring(.., w) | Body::Block(.., w) | Body::Run { walls: w, .. } => w.append(on),
            Body::Tip(..) if on.is_empty() => {}
            Body::Tip(..) => return Err(format!("something stands beside the edge: {}", on[0].0)),
        }
        Ok(self)
    }

    /// Whether this goes over the edge.
    fn holds(&self, e: usize) -> bool {
        matches!(self, Body::Run { edges, .. } | Body::Ring(_, edges, ..) | Body::Block(_, edges, ..) | Body::Tip(_, _, edges, _) if edges.contains(&e))
    }

    /// Cut from the solid, or joined to it; `of` is the solid it was made for, whose edges it names.
    fn apply(&self, g: &GBrep, of: &GBrep, inner: bool) -> R<GBrep> {
        self.apply_by(g, of, inner, &[0.11, 0.37, 0.83, 1.7, 3.1])
    }

    /// The same, trying these lengths beyond the ends of a run, in its reach.
    fn apply_by(&self, g: &GBrep, of: &GBrep, inner: bool, steps: &[f64]) -> R<GBrep> {
        let op = if inner { BoolOp::Fuse } else { BoolOp::Cut };
        let (pieces, closed, reach, stops) = match self {
            Body::Ring(b, es, t, on) | Body::Block(b, es, t, on) => {
                let mut b = hosted(b.clone(), of, &[&es[..], &t.2.far].concat());
                let along = matches!(self, Body::Block(..)).then_some(walls::Along { g: of, edges: es, size: t.2.size });
                if !on.is_empty() {
                    let (lo, hi) = crate::gprim::bbox(&b);
                    b = walls::keep(b, of, on, 0.1 * dist(lo, hi), along.as_ref())?;
                }
                if along.is_some_and(|x| x.off(&b)) {
                    return Err("a block's blend goes on past the run".into());
                }
                let r = if t.2.fitted || !on.is_empty() || matches!(self, Body::Block(..)) { crate::gbool::boolean_in_contact(g, &b, op) } else { crate::gbool::boolean(g, &b, op) };
                return t.check(covered(r?, inner || t.2.fitted)?);
            }
            Body::Tip(b, left, es, t) => {
                let r = crate::gbool::boolean(g, &hosted(b.clone(), of, es), op)?;
                return t.check(covered(crate::gbool::boolean(&r, left, if inner { BoolOp::Cut } else { BoolOp::Fuse })?, inner)?);
            }
            Body::Run { pieces, closed, reach, stops, .. } => (pieces, *closed, *reach, stops),
        };
        let Body::Run { edges, wide, walls, .. } = self else { unreachable!() };
        let hosts = [&edges[..], &wide.far].concat();
        // Beyond each end until the body has left the solid (or is all within it): then nothing
        // of its end is left in the result.
        let mut at = [0, 0];
        let n = pieces.len();
        loop {
            let on = |k: usize| [if k == 0 && !closed { steps[at[0]] * reach } else { 0.0 }, if k + 1 == n && !closed { steps[at[1]] * reach } else { 0.0 }];
            let mut bodies = pieces.iter().enumerate().map(|(k, p)| p.body(on(k))).collect::<R<Vec<_>>>()?;
            for (k, stops) in [0, n - 1].into_iter().zip(stops) {
                for s in stops {
                    bodies[k] = s.trim(&bodies[k])?;
                }
            }
            let changing = matches!(pieces[..], [Piece::Changing(_)]);
            let mut body = hosted(joined(bodies, closed && !changing)?, of, &hosts);
            if !walls.is_empty() {
                body = walls::keep(body, of, walls, reach, None)?;
            }
            let r = match if changing || wide.fitted || !walls.is_empty() { crate::gbool::boolean_in_contact(g, &body, op) } else {
                // (A round face beside the edge: the body lies on it.)
                let round = pieces.iter().any(|p| matches!(p, Piece::Turn { .. })) && !crate::budget::env_on!("BZK_NO_ROUND_FIRST");
                let first = if round { crate::gbool::boolean_in_contact(g, &body, op).ok() } else { None };
                first.map_or_else(|| crate::gbool::boolean(g, &body, op), Ok).or_else(|e| if crate::budget::env_on!("BZK_NO_BENT_CONTACT") { Err(e) } else { crate::gbool::boolean_in_contact(g, &body, op).map_err(|_| e) })
            } {
                Ok(r) => r,
                // An end that comes to lie close to an edge, say: once more with others.
                Err(e) if !closed && !crate::budget::env_on!("BZK_NO_NEXT_END") => {
                    if at.iter().any(|a| a + 1 >= steps.len()) {
                        return Err(e);
                    }
                    at = at.map(|a| a + 1);
                    continue;
                }
                Err(e) => return Err(e),
            };
            let left = CAPS.map(|c| r.faces.iter().any(|f| f.tag == c));
            if left == [false; 2] {
                let r = covered(r, inner || wide.fitted)?;
                let lines = pieces.iter().filter_map(|p| if let Piece::Changing(c) = p { Some(c.contacts()) } else { None }).collect::<R<Vec<_>>>()?.concat();
                return Touch(pieces.iter().filter_map(Piece::touch).collect(), lines, wide.clone()).check(r);
            }
            for k in 0..2 {
                at[k] += usize::from(left[k]);
                if at[k] == steps.len() {
                    return Err("an end within the solid".into());
                }
            }
        }
    }
}

/// The body with those of its faces marked that lie on the faces beside these edges of g.
fn hosted(mut b: GBrep, g: &GBrep, edges: &[usize]) -> GBrep {
    let on: Vec<&Surface> = g.faces.iter().filter(|f| f.wires.iter().flatten().any(|u| edges.contains(&u.0))).map(|f| &f.surf).collect();
    for k in 0..b.faces.len() {
        let ps: Vec<P3> = b.faces[k].wires.iter().flatten().filter_map(|&(e, _)| { let x = &b.edges[e]; x.curve.as_ref().map(|c| (c, x)) })
            .flat_map(|(c, x)| [0.0, 0.31, 0.77].map(|y| c.at(x.t0 + (x.t1 - x.t0) * y))).collect();
        let lies = |s: &Surface| ps.iter().all(|&p| crate::gshell::sdist(s, p).is_some_and(|d| d.abs() < 1e-6));
        if !CAPS.contains(&b.faces[k].tag) {
            b.faces[k].tag = if !ps.is_empty() && on.iter().any(|s| lies(s)) { HOST } else { BODY };
        }
    }
    b
}

/// A part of such a face in the result: what is put on goes farther than the face it stands on, and
/// sticks out as a collar. (What is cut away may go into the solid behind the end of a face.)
fn covered(mut r: GBrep, all: bool) -> R<GBrep> {
    if all && !crate::budget::env_on!("BZK_NO_COLLAR_CHECK") && r.faces.iter().any(|f| f.tag == HOST) {
        return Err("the blend leaves its face".into());
    }
    // An end of the body in a flat face of the solid is a part of that face.
    // Its end at a wall goes on from the wall.
    let ours = |f: usize| [HOST, BODY, WALL].contains(&r.faces[f].tag);
    let flat = |f: usize| matches!(r.faces[f].surf, Surface::Plane(_)) || r.faces[f].tag == WALL;
    if !crate::budget::env_on!("BZK_NO_JOIN_ENDS") && (0..r.faces.len()).any(|f| ours(f) && flat(f)) {
        let (mut h, was) = crate::gunify::unify_where(&r, &|a, b| (flat(a) && flat(b) || r.faces[a].tag == WALL || r.faces[b].tag == WALL) && ours(a) != ours(b));
        for (f, w) in h.faces.iter_mut().zip(&was) {
            f.tag = w.iter().map(|&k| r.faces[k].tag).find(|t| ![HOST, BODY, WALL].contains(t)).unwrap_or(0);
        }
        r = h;
    }
    r.faces.iter_mut().filter(|f| [HOST, BODY, WALL].contains(&f.tag)).for_each(|f| f.tag = 0);
    Ok(r)
}

/// A closed row of pieces that is one section turned all round one axis.
fn whole_ring(pieces: &[Piece], edges: &[usize], wide: &Wide) -> Option<R<Body>> {
    let Piece::Turn { profile, ax, r, .. } = &pieces[0] else { return None };
    let mut all = 0.0;
    for p in pieces {
        let Piece::Turn { ax: b, r: q, angle, .. } = p else { return None };
        if dist(ax.o, b.o) > 1e-7 || len(cross(ax.z, b.z)) > 1e-9 || dot(ax.z, b.z) < 0.0 || (r - q).abs() > 1e-7 {
            return None;
        }
        all += angle;
    }
    ((all - std::f64::consts::TAU).abs() < 1e-6).then(|| turned(profile, ax, edges, wide))
}

/// The body of a section turned all round the axis, the y of the section's frame.
fn turned(p: &Profile, ax: &Ax, edges: &[usize], wide: &Wide) -> R<Body> {
    let all = |sides: Vec<Seg2>| crate::gcreate::revolve(&Profile { loops: vec![sides], ..p.clone() }, ax.o, ax.z, std::f64::consts::TAU, 0.0);
    let touch = Touch(Piece::Turn { profile: p.clone(), ax: *ax, r: 0.0, angle: 0.0 }.touch().into_iter().collect(), Vec::new(), wide.clone());
    // The blend from a to b, then the sides by way of the edge.
    let ends = |s: &Seg2| match s { Seg2::Line { a, b } | Seg2::Arc { a, b, .. } => Some((*a, *b)), _ => None };
    let mut sides = p.loops[0].clone();
    let Some((a, b)) = ends(&sides[0]) else { return Err("no section".into()) };
    if a[0] != 0.0 && b[0] != 0.0 {
        return Ok(Body::Ring(all(sides)?, edges.to_vec(), touch, Vec::new()));
    }
    if a[0] != 0.0 {
        sides = vec![back(&sides[0]), back(&sides[2]), back(&sides[1])];
    }
    let Some((a, b)) = ends(&sides[0]) else { return Err("no section".into()) };
    if b[0] == 0.0 || (a[1] - b[1]).abs() < 1e-6 * b[0] {
        return Err("a blend that reaches the axis twice".into());
    }
    // Up to the axis at the height of the other contact.
    let c = [0.0, b[1]];
    let flat = |a: P2, b: P2| Seg2::Line { a, b };
    Ok(Body::Tip(all(vec![flat(a, c), flat(c, b), sides[1].clone(), sides[2].clone()])?, all(vec![sides[0].clone(), flat(b, c), flat(c, a)])?, edges.to_vec(), touch))
}

/// A side of a section the other way round.
fn back(s: &Seg2) -> Seg2 {
    match s {
        Seg2::Line { a, b } => Seg2::Line { a: *b, b: *a },
        Seg2::Arc { a, m, b } => Seg2::Arc { a: *b, m: *m, b: *a },
        s => s.clone(),
    }
}

/// Pieces in a row as one body: each ends with the face that the next one starts with. In a closed
/// row the last one does with the first.
fn joined(bodies: Vec<GBrep>, closed: bool) -> R<GBrep> {
    let n = bodies.len();
    if n == 1 {
        return if closed { Err("a closed run in one piece".into()) } else { Ok(bodies.into_iter().next().unwrap()) };
    }
    let mut g = crate::gprim::merge_all(&bodies);
    let first: Vec<usize> = bodies.iter().scan(0, |at, b| { let k = *at; *at += b.faces.len(); Some(k) }).collect();
    let cap = |k: usize, end: usize| {
        let mut fs = (0..bodies[k].faces.len()).filter(|&f| bodies[k].faces[f].tag == CAPS[end]);
        match (fs.next(), fs.next()) {
            (Some(f), None) => Ok(first[k] + f),
            _ => Err("a piece without an end".to_string()),
        }
    };
    let mut gone = Vec::new();
    for k in 0..if closed { n } else { n - 1 } {
        let (a, b) = (cap(k, 1)?, cap((k + 1) % n, 0)?);
        gone.extend([a, b]);
        let of = |g: &GBrep, f: usize| -> Vec<usize> { g.faces[f].wires.iter().flatten().map(|u| u.0).collect() };
        let (ea, eb) = (of(&g, a), of(&g, b));
        if ea.len() != eb.len() {
            return Err("pieces that do not fit".into());
        }
        for e in eb {
            let ed = g.edges[e].clone();
            let c = ed.curve.as_ref().ok_or("a pole")?;
            let m = c.at(0.5 * (ed.t0 + ed.t1));
            let same = |x: &usize| { let o = &g.edges[*x]; o.curve.as_ref().map_or(f64::INFINITY, |c| dist(c.at(0.5 * (o.t0 + o.t1)), m)) };
            let &x = ea.iter().min_by(|x, y| same(x).total_cmp(&same(y))).unwrap();
            if same(&x) > 1e-6 {
                return Err("pieces that do not fit".into());
            }
            let to = g.edges[x].clone();
            let forth = dist(g.verts[ed.v0].p, g.verts[to.v0].p) < dist(g.verts[ed.v0].p, g.verts[to.v1].p);
            // The parameter on e at the parameter t on x.
            let by = (ed.t1 - ed.t0) / (to.t1 - to.t0) * if forth { 1.0 } else { -1.0 };
            let from = if forth { ed.t0 } else { ed.t1 } - by * to.t0;
            let carried = |pc: &PCurve| match pc {
                PCurve::Line { o, d } => Ok(PCurve::Line { o: [o[0] + d[0] * from, o[1] + d[1] * from], d: [d[0] * by, d[1] * by] }),
                _ => Err("an end on a face of another kind".to_string()),
            };
            for (f, pc, twin) in &ed.pcs {
                if twin.is_some() {
                    return Err("a seam at an end".into());
                }
                let pc = carried(pc)?;
                g.edges[x].pcs.push((*f, pc, None));
            }
            let (v0, v1) = if forth { (to.v0, to.v1) } else { (to.v1, to.v0) };
            for o in &mut g.edges {
                for v in [&mut o.v0, &mut o.v1] {
                    *v = if *v == ed.v0 { v0 } else if *v == ed.v1 { v1 } else { *v };
                }
            }
            for u in g.faces.iter_mut().flat_map(|f| &mut f.wires).flatten().filter(|u| u.0 == e) {
                *u = (x, u.1 == forth);
            }
        }
    }
    let left: Vec<usize> = (0..g.faces.len()).filter(|f| !gone.contains(f)).collect();
    g.faces = left.iter().map(|&f| g.faces[f].clone()).collect();
    for ed in &mut g.edges {
        ed.pcs = ed.pcs.drain(..).filter_map(|mut x| left.binary_search(&x.0).ok().map(|f| { x.0 = f; x })).collect();
    }
    crate::gfillet::compact(&mut g);
    let size = { let (lo, hi) = crate::gprim::bbox(&g); dist(lo, hi) };
    crate::gbool::assemble(&mut g, 1e-3 * size)?;
    let v = measure(&g);
    if g.solids.len() != 1 || v.is_none_or(|v| v <= 0.0) {
        note(|| format!("{n} pieces: {} solids, volume {v:?}", g.solids.len()));
        return Err("pieces that do not close".into());
    }
    Ok(g)
}

/// The volume, or nearly.
fn measure(g: &GBrep) -> Option<f64> {
    crate::gmass::volume(g).or_else(|| { let (lo, hi) = crate::gprim::bbox(g); crate::gmass::volume_estimate(g, mul(add(lo, hi), 0.5)) })
}

/// The corner that a blend takes from the section, between the contacts a and b and the edge c;
/// `mid` is the middle of a round, `sides` those of the sides from the edge to a and to b that are
/// not straight.
pub(crate) fn corner(a: P2, mid: Option<P2>, b: P2, c: P2, sides: [Option<P2>; 2]) -> Vec<Seg2> {
    let seg = |a: P2, m: Option<P2>, b: P2| match m {
        Some(m) => Seg2::Arc { a, m, b },
        None => Seg2::Line { a, b },
    };
    vec![seg(a, mid, b), seg(b, sides[1], c), seg(c, sides[0], a)]
}

/// What stands on the faces as far as the body reaches (`near`) would lose its footing, unless they are walls
/// at which the body can end: these.
fn clear(g: &GBrep, faces: &[usize], edges: &[usize], inner: bool, near: &dyn Fn(P3) -> bool) -> R<walls::Walls> {
    let mut at = Vec::new();
    for &f in faces {
        for &(o, _) in g.faces[f].wires.iter().flatten().filter(|u| !edges.contains(&u.0)) {
            let od = &g.edges[o];
            let Some(c) = &od.curve else { continue };
            if (0..=64).any(|k| near(c.at(od.t0 + (od.t1 - od.t0) * k as f64 / 64.0))) && crate::gfillet::inner_edge(g, o) != Some(inner) && !(inner && crate::gfillet::smooth_edge(g, o)) {
                note(|| format!("edge {o} beside: {} from {:?} to {:?}, concave {:?}, at an end {}", crate::gfillet_chain::kind_c(c), c.at(od.t0), c.at(od.t1), crate::gfillet::inner_edge(g, o), edges.iter().any(|&e| [g.edges[e].v0, g.edges[e].v1].iter().any(|v| *v == od.v0 || *v == od.v1))));
                if let (false, Some(w)) = (inner, walls::wall(g, f, o)) {
                    at.push(w);
                    continue;
                }
                return Err(format!("something stands beside the edge: {o}"));
            }
        }
    }
    Ok(at)
}
