//! Shells whose opened face lies at the foot of a wall: the floor of a pocket or a blind bore, the lower
//! level of a step. The wall stays and ends in the plane of the opened face, straight across.
//!
//! In that plane the solid is parted. Each part is hollowed for itself, open all over the plane, and the
//! two are joined again: moved walls that run through the plane meet there, those at the foot of which
//! the opened face lies end there. That holds where no kept face comes near the plane but by
//! running through it or standing on it; elsewhere this way says nothing.

use crate::gbool::{BoolOp, boolean};
use crate::gbrep::*;
use crate::geom::*;
use crate::gshell::{Kind, edge_faces, kind_of, n_out, shell};

type R<T> = Result<T, String>;

/// The shell, where one of the opened faces is flat and lies at the foot of a kept one; None where none
/// is, or a kept face is in the way.
pub(crate) fn shell_by_levels(g: &GBrep, open: &[usize], t: f64, scale: f64) -> Option<R<GBrep>> {
    if crate::budget::env_on!("BZK_NO_SHELL_LEVEL") {
        return None;
    }
    let ef = edge_faces(g);
    let near = 1e-7 * scale;
    // Faces that stand on f, across a concave edge.
    let foot = |f: usize| {
        g.faces[f].wires.iter().flatten().any(|&(e, _)| {
            let ed = &g.edges[e];
            ed.curve.as_ref().is_some_and(|c| ef[e].iter().any(|x| !open.contains(&x.0)) && kind_of(g, ed, c, &ef[e]) == Kind::Concave)
        })
    };
    let (f, ax) = open.iter().find_map(|&f| match &g.faces[f].surf {
        Surface::Plane(a) if foot(f) => Some((f, *a)),
        _ => None,
    })?;
    let n = n_out(&g.faces[f], ax.o, None);
    let high = |p: P3| dot(sub(p, ax.o), n);
    for (k, face) in g.faces.iter().enumerate().filter(|x| !open.contains(&x.0)) {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for u in face.wires.iter().flatten() {
            let ed = &g.edges[u.0];
            let Some(c) = &ed.curve else { continue };
            for i in 0..=32 {
                let p = c.at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / 32.0);
                let h = high(p);
                (lo, hi) = (lo.min(h), hi.max(h));
                // Next to the plane a face has to stand upright, more or less.
                if h.abs() < t && dot(n_out(face, p, None), n).abs() > 0.9 {
                    return None;
                }
            }
        }
        // (A bent face can come nearer in its middle than its edges do.)
        let bent = !matches!(face.surf, Surface::Plane(_));
        if lo > near && (lo < t - near || bent && lo < 4.0 * t - near) || hi < -near && (-hi < t - near || bent && -hi < 4.0 * t - near) || !(lo <= hi) {
            if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                eprintln!("by levels: face {k} is near the plane of face {f}, {lo} .. {hi}");
            }
            return None;
        }
    }
    let r = parted(g, open, f, &ax, n, t, scale);
    if let (Err(e), true) = (&r, std::env::var_os("BZK_DEBUG_SHELL").is_some()) {
        eprintln!("by levels: {e}");
    }
    Some(r)
}

fn parted(g: &GBrep, open: &[usize], f: usize, ax: &Ax, n: P3, t: f64, scale: f64) -> R<GBrep> {
    let (below, above, from) = crate::gsplit::split_with_origins(g, ax.o, n)?;
    let mut halves = Vec::new();
    let mut at = 0;
    for mut p in [below, above] {
        // Every face by the number it came from; what the plane cut counts as part of the opened face.
        for (k, x) in p.faces.iter_mut().enumerate() {
            x.tag = from.get(at + k).copied().flatten().unwrap_or(f) as u32 + 1;
        }
        at += p.faces.len();
        if p.solids.is_empty() {
            return Err("shell: nothing on one side of the opened face".into());
        }
        let top = |x: &GFace| x.tag as usize == f + 1;
        let (p, _) = crate::gunify::unify_where(&p, &|a, b| top(&p.faces[a]) && top(&p.faces[b]));
        let mut all = Vec::new();
        for s in 0..p.solids.len() {
            let (h, ..) = solids_from(&p, &[s]);
            let on: Vec<usize> = (0..h.faces.len()).filter(|&k| open.contains(&(h.faces[k].tag as usize - 1))).collect();
            all.push(match shell(&h, &on, t) {
                // Too thin to be hollow: it stays as it is.
                Err(e) if e.contains("nothing is left") => h,
                // What hangs on the other part only is loose here.
                Err(e) if e.contains("separate solids") => crate::gshell_hollow::in_parts(&h, &on, t, scale)?,
                r => r?,
            });
        }
        halves.push(crate::gprim::merge_all(&all));
    }
    if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
        eprintln!("by levels: parts {:?}", halves.iter().map(|h| (h.solids.len(), h.faces.len(), h.edges.len(), crate::gmass::props(h).map(|p| p.volume))).collect::<Vec<_>>());
    }
    let r = boolean(&halves[0], &halves[1], BoolOp::Fuse)?;
    if r.solids.len() != 1 {
        return Err("shell: the walls fall into separate solids".into());
    }
    let (mut r, _) = crate::gunify::unify_where(&r, &|a, b| r.faces[a].tag == r.faces[b].tag);
    r.faces.iter_mut().for_each(|x| x.tag = (x.tag as usize).checked_sub(1).map_or(0, |k| g.faces[k].tag));
    Ok(r)
}
