//! Shells whose opened faces are hard to come by, by way of a face that is easy to open. Where a round
//! runs along the opened face, its wall ends straight across, and the ways that build the walls from
//! the solid's own edges may not get past the round's corners there.
//!
//! The solid is hollowed through a flat face whose neighbours all stand square to it. What it was
//! hollowed by, closed again a wall's thickness below that face, is the space at the distance t or
//! more from every face. From there each opened face is opened: the space goes on straight out through
//! it. That is the shell where the kept faces beside it are square to it or go over into it smoothly.
use crate::gbool::{BoolOp, boolean};
use crate::gbrep::*;
use crate::geom::*;
use crate::gshell::{Kind, aligned, edge_faces, kind_of, n_out, wire_polys};
use crate::gshell_clear::{Meet, keeps_distance};
use std::cell::Cell;

type R<T> = Result<T, String>;

thread_local! {
    static INSIDE: Cell<bool> = const { Cell::new(false) };
}

/// How many faces are tried as the way in.
const WAYS: usize = 3;

/// A flat face's plane, outward normal and whether all beside it stands square to it (true) or some goes over
/// into it smoothly; None where it is not flat, or something leans or rises at its border.
fn upright(g: &GBrep, ef: &[Vec<(usize, bool)>], f: usize) -> Option<(P3, P3, bool)> {
    let Surface::Plane(ax) = &g.faces[f].surf else { return None };
    let n = n_out(&g.faces[f], ax.o, None);
    let mut square = true;
    for &(e, _) in g.faces[f].wires.iter().flatten() {
        let ed = &g.edges[e];
        let c = ed.curve.as_ref()?;
        match kind_of(g, ed, c, &ef[e]) {
            Kind::Tangent => square = false,
            Kind::Convex => {
                let k = ef[e].iter().find(|x| x.0 != f)?.0;
                for i in 0..4 {
                    let p = c.at(ed.t0 + (ed.t1 - ed.t0) * (0.13 + 0.25 * i as f64));
                    if dot(n_out(&g.faces[k], p, None), n).abs() > 1e-9 {
                        return None;
                    }
                }
            }
            _ => return None,
        }
    }
    Some((ax.o, n, square))
}

/// The shell by this way; None where the solid is not made for it.
pub(crate) fn shell(g: &GBrep, open: &[usize], t: f64, scale: f64) -> Option<R<GBrep>> {
    if INSIDE.with(Cell::get) || crate::budget::env_on!("BZK_NO_SHELL_MOUTH") {
        return None;
    }
    let ef = edge_faces(g);
    let through = open.iter().map(|&f| upright(g, &ef, f)).collect::<Option<Vec<_>>>()?;
    let mut ways: Vec<(f64, usize)> = (0..g.faces.len())
        .filter(|&f| !(open.len() == 1 && open[0] == f) && matches!(upright(g, &ef, f), Some((_, _, true))))
        .map(|f| (crate::gmass::face_props(g, f).map_or(0.0, |p| p.area), f))
        .collect();
    ways.sort_by(|a, b| b.0.total_cmp(&a.0));
    if ways.is_empty() {
        return None;
    }
    let debug = std::env::var_os("BZK_DEBUG_SHELL").is_some();
    // One way after others have failed: a refusal must not take long.
    let _part = crate::budget::part(2000);
    INSIDE.with(|x| x.set(true));
    let mut last = Err("shell: no way in".to_string());
    for &(_, m) in ways.iter().take(WAYS) {
        last = by(g, open, &through, m, t, scale);
        match &last {
            Ok(_) => break,
            Err(e) if debug => eprintln!("by way of face {m}: {e}"),
            Err(_) => {}
        }
    }
    INSIDE.with(|x| x.set(false));
    Some(last)
}

fn by(g: &GBrep, open: &[usize], through: &[(P3, P3, bool)], m: usize, t: f64, scale: f64) -> R<GBrep> {
    let near = 1e-7 * scale;
    let mut marked = g.clone();
    marked.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let mut room = room(&crate::gshell::shell(&marked, &[m], t)?, g, m, m as u32 + 1, scale)?;
    let Surface::Plane(ax) = &g.faces[m].surf else { return Err("shell: a way in that is not flat".into()) };
    let n = n_out(&g.faces[m], ax.o, None);
    let debug = std::env::var_os("BZK_DEBUG_SHELL").is_some();
    let say = |what: &str, x: &GBrep| {
        if debug {
            eprintln!("in the way of face {m}: {what}: {} faces, volume {:?}", x.faces.len(), crate::gmass::props(x).map(|p| p.volume));
        }
    };
    say("room", &room);
    // Closed again behind the way in, opened or not: what is opened is so in one way.
    room = crate::gsplit::split_plane(&room, madd(ax.o, n, -t), n)?.0;
    say("closed", &room);
    for &(o, n, _) in through {
        let ends: Vec<usize> = (0..room.faces.len())
            .filter(|&k| matches!(&room.faces[k].surf, Surface::Plane(a) if dot(sub(a.o, o), n) + t < near && dot(sub(a.o, o), n) + t > -near && dot(n_out(&room.faces[k], a.o, None), n) > 1.0 - 1e-9))
            .collect();
        if ends.is_empty() {
            return Err("shell: the hollow does not reach an opened face".into());
        }
        // (A little past the face, so that it is cut and not touched.)
        let shafts = ends.iter().map(|&k| crate::gcreate::extrude_face(&room, k, 1.25 * t)).collect::<Result<Vec<_>, _>>()?;
        for s in &shafts {
            room = boolean(&room, s, BoolOp::Fuse)?;
        }
        say("opened", &room);
    }
    let mut r = boolean(&marked, &room, BoolOp::Cut)?;
    // What is left of an opened face is the end of a wall and keeps its mark; nothing else has it.
    let at_end = |f: &GFace, k: usize| match (&f.surf, &g.faces[k].surf) {
        (Surface::Plane(a), Surface::Plane(b)) => len(cross(a.z, b.z)) < 1e-9 && dot(sub(a.o, b.o), b.z).abs() < 1e-7 * scale,
        _ => false,
    };
    r.faces.iter_mut().filter(|f| (f.tag as usize).checked_sub(1).is_some_and(|k| open.contains(&k) && !at_end(f, k))).for_each(|f| f.tag = 0);
    crate::gshell_check::sound(&r, g)?;
    if !clear(g, open, &r, t, scale) {
        return Err("shell: the hollow comes too near to a wall".into());
    }
    r.faces.iter_mut().for_each(|f| f.tag = (f.tag as usize).checked_sub(1).map_or(0, |k| g.faces[k].tag));
    Ok(r)
}

/// What the solid was hollowed by through the face m: the shell's inner faces, turned, with a lid where they end.
pub(crate) fn room(s: &GBrep, g: &GBrep, m: usize, mark: u32, scale: f64) -> R<GBrep> {
    let Surface::Plane(ax) = &g.faces[m].surf else { return Err("shell: a way in that is not flat".into()) };
    // (The rim may still bear the mark of the face it is left of.)
    let rim = |f: &GFace| (f.tag == 0 || f.tag == mark) && matches!(&f.surf, Surface::Plane(a) if len(cross(a.z, ax.z)) < 1e-9 && dot(sub(a.o, ax.o), ax.z).abs() < 1e-7 * scale);
    let ef = edge_faces(s);
    let mut h = s.clone();
    // The outer side is what hangs together with the kept faces, the rim left out. (Rounds may have been made anew
    // there, without a mark.)
    let mut outer: Vec<bool> = s.faces.iter().map(|f| f.tag > 0 && !rim(f)).collect();
    let mut todo: Vec<usize> = (0..s.faces.len()).filter(|&f| outer[f]).collect();
    while let Some(f) = todo.pop() {
        for k in s.faces[f].wires.iter().flatten().flat_map(|u| ef[u.0].iter().map(|x| x.0)) {
            if !outer[k] && !rim(&s.faces[k]) {
                outer[k] = true;
                todo.push(k);
            }
        }
    }
    let mut inner: Vec<usize> = (0..s.faces.len()).filter(|&f| !outer[f] && !rim(&s.faces[f])).collect();
    inner.iter().for_each(|&f| h.faces[f].rev = !h.faces[f].rev);
    let walls = inner.len();
    for f in s.faces.iter().filter(|f| rim(f)) {
        for w in f.wires.iter() {
            if !w.iter().all(|u| ef[u.0].iter().any(|x| inner[..walls].contains(&x.0))) {
                continue;
            }
            inner.push(h.faces.len());
            h.faces.push(GFace { wires: vec![w.iter().rev().map(|&(e, fw)| (e, !fw)).collect::<Vec<_>>()].into(), ..f.clone() });
        }
    }
    let mut r = crate::gbrep::part(&h, &inner);
    crate::gbool::assemble(&mut r, 1e-3 * scale)?;
    Ok(r)
}

/// Whether the walls are nowhere thinner than t. (Where an opened face goes over into a kept one the hollow comes
/// up to the outer side by design.)
fn clear(g: &GBrep, open: &[usize], r: &GBrep, t: f64, scale: f64) -> bool {
    let dev = t / 20.0;
    let on = |p: P3| open.iter().any(|&f| matches!(&g.faces[f].surf, Surface::Plane(a) if dot(sub(p, a.o), a.z).abs() < 1e-7 * scale));
    let polys = |g: &GBrep, f: &GFace| aligned(&f.surf, wire_polys(g, f, dev));
    let gp: Vec<_> = g.faces.iter().map(|f| polys(g, f)).collect();
    let base = g.faces.len();
    let mut ig = r.clone();
    let (mut faces, mut ip) = (vec![r.faces[0].clone(); base], vec![Vec::new(); base]);
    // The inner side but for the ends of walls: what runs along an opened face, or straight out to one.
    let mut at = Vec::new();
    let ef = edge_faces(g);
    let beside: Vec<(usize, P3)> = open
        .iter()
        .flat_map(|&f| g.faces[f].wires.iter().flatten().map(move |u| (f, u.0)))
        .filter(|&(_, e)| g.edges[e].curve.as_ref().is_some_and(|c| kind_of(g, &g.edges[e], c, &ef[e]) == Kind::Tangent))
        .filter_map(|(f, e)| match &g.faces[f].surf {
            Surface::Plane(a) => Some((e, a.z)),
            _ => None,
        })
        .collect();
    // Whether an edge of the opening runs within a wall's thickness of a round's end at the opened face.
    let rounded = |r: &GBrep, ed: &GEdge, t: f64| {
        let (Some(c), true) = (&ed.curve, on(r.verts[ed.v0].p) && on(r.verts[ed.v1].p)) else { return false };
        let p = c.at(0.5 * (ed.t0 + ed.t1));
        on(p) && beside.iter().any(|&(e, _)| {
            let x = &g.edges[e];
            x.curve.as_ref().is_some_and(|c| crate::gbool::near_curve(c, x.t0, x.t1, p).0 < t)
        })
    };
    for f in r.faces.iter().filter(|f| f.tag == 0) {
        let ends = f.wires.iter().flatten().any(|&(e, _)| {
            let ed = &r.edges[e];
            ed.curve.as_ref().is_some_and(|c| {
                let p = c.at(0.5 * (ed.t0 + ed.t1));
                on(p) && g.edges.iter().any(|x| x.curve.as_ref().is_some_and(|c| crate::gbool::near_curve(c, x.t0, x.t1, p).0 < 1e-7 * scale))
            })
        });
        // Straight out through an opened face beside a round: there the wall is as thick as it is at the round's end.
        let out = matches!(&f.surf, Surface::Plane(a) if beside.iter().any(|(_, n)| dot(a.z, *n).abs() < 1e-9));
        if ends || out && f.wires.iter().flatten().any(|&(e, _)| rounded(r, &r.edges[e], t)) {
            for &(e, _) in f.wires.iter().flatten() {
                let ed = &r.edges[e];
                let Some(c) = &ed.curve else { continue };
                let n = (len(c.d1(0.5 * (ed.t0 + ed.t1)).1) * (ed.t1 - ed.t0).abs() / t).ceil().clamp(1.0, 1e3) as usize;
                at.extend((0..=n).map(|k| c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / n as f64)).filter(|&p| on(p)));
            }
        }
        if ends {
            continue;
        }
        ip.push(polys(r, f));
        faces.push(f.clone());
    }
    ig.faces = faces;
    let margin = g.edges.iter().map(|e| e.tol).fold(1e-6 * scale, f64::max).max(1e-4 * t).min(0.1 * t);
    keeps_distance(g, &gp, &ig, &ip, open, base, t, margin, dev, &Meet { faces: 0..0, at: &at })
}
