//! One face of a pocket, a slot, a groove or a blind hole taken away.
//!
//! The faces beside such a face do not close the gap it leaves. What is meant depends on where it
//! stands. Where nothing of the cavity faces it (the floor, the end of a slot that is open at the
//! other end) the cavity goes on through it until it has left the solid. Else (a wall with another
//! one across, the round wall of a hole) the whole cavity is filled.
use crate::gbool::{boolean, BoolOp};
use crate::{gbrep::*, geom::*};

type R<T> = Result<T, String>;

const NOT: &str = "face edit: no face of a cavity";

/// The faces reached from these over edges that the solid fills more than half round, or smoothly.
fn cavity(g: &GBrep, ef: &[Vec<(usize, bool)>], faces: &[usize]) -> Vec<usize> {
    let mut all = faces.to_vec();
    let mut k = 0;
    while k < all.len() {
        for &(e, _) in g.faces[all[k]].wires.iter().flatten() {
            if g.edges[e].curve.is_none() || !(crate::gfillet::inner_edge(g, e) == Some(true) || crate::gfillet::smooth_edge(g, e)) {
                continue;
            }
            for &(f, _) in &ef[e] {
                if !all.contains(&f) {
                    all.push(f);
                }
            }
        }
        k += 1;
    }
    all
}

/// Places on the edges of a face and the normals out of the solid there.
fn normals(g: &GBrep, f: usize) -> Vec<(P3, P3)> {
    let on = |e: usize| {
        let ed = &g.edges[e];
        ed.curve.as_ref().map(|c| [0.15, 0.5, 0.85].map(|x| c.at(ed.t0 + (ed.t1 - ed.t0) * x)))
    };
    g.faces[f].wires.iter().flatten().filter_map(|u| on(u.0)).flatten().filter_map(|p| Some((p, crate::gfillet_chain::out_n(g, f, p)?))).collect()
}

/// Whether these faces look at each other over what lies between them.
fn facing(a: &[(P3, P3)], b: &[(P3, P3)]) -> bool {
    a.iter().any(|&(p, m)| {
        b.iter().any(|&(q, n)| {
            let d = sub(q, p);
            let l = len(d);
            l > 0.0 && dot(m, n) < -0.1 && dot(m, d) > 0.1 * l && dot(n, d) < -0.1 * l
        })
    })
}

/// Whether the faces are one cavity and nothing else: each looks at another one or has such on
/// two sides. (Else they are a step, a foot of a wall, or the solid's whole outside.)
fn hollow(g: &GBrep, ef: &[Vec<(usize, bool)>], all: &[(usize, Vec<(P3, P3)>)]) -> bool {
    let looks: Vec<usize> = all.iter().filter(|a| all.iter().any(|b| facing(&a.1, &b.1))).map(|a| a.0).collect();
    all.iter().all(|&(f, _)| {
        looks.contains(&f) || {
            let mut beside: Vec<usize> = g.faces[f].wires.iter().flatten().filter(|u| crate::gfillet::inner_edge(g, u.0) == Some(true) || crate::gfillet::smooth_edge(g, u.0)).flat_map(|u| ef[u.0].iter().map(|x| x.0)).filter(|h| *h != f && looks.contains(h)).collect();
            beside.sort_unstable();
            beside.dedup();
            // The one round wall of a hole goes all the way round its floor.
            beside.len() > 1 || beside.iter().any(|&h| all.iter().any(|x| x.0 == h && facing(&x.1, &x.1)))
        }
    })
}

/// The solid without these faces of one cavity.
pub(crate) fn remove(g: &GBrep, faces: &[usize]) -> R<GBrep> {
    let ef = crate::gshell::edge_faces(g);
    let all = cavity(g, &ef, faces);
    if all.len() == faces.len() || all.len() == g.faces.len() {
        return Err(NOT.into());
    }
    let seen: Vec<_> = all.iter().map(|&f| (f, normals(g, f))).collect();
    if !hollow(g, &ef, &seen) {
        return Err(NOT.into());
    }
    let volume = |g: &GBrep| crate::gmass::volume(g).ok_or("face edit: a volume that cannot be told");
    let before = volume(g)?;
    if let &[f] = faces {
        if let Surface::Plane(ax) = &g.faces[f].surf {
            let n = if g.faces[f].rev { mul(ax.z, -1.0) } else { ax.z };
            let others: Vec<_> = seen.iter().filter(|x| x.0 != f).cloned().collect();
            if others.iter().all(|x| x.1.iter().all(|m| dot(m.1, n) > -1e-6)) {
                return on_through(g, &ef, f, n, &others, before);
            }
        }
    }
    let r = crate::gedit::remove_plain(g, &all)?;
    let shells = |g: &GBrep| g.solids.iter().map(|s| s.len()).sum::<usize>();
    if !(volume(&r)? > before) || shells(&r) > shells(g) || r.solids.len() != g.solids.len() {
        return Err(NOT.into());
    }
    Ok(r)
}

/// The cavity goes on through its flat end f, whose normal is n.
fn on_through(g: &GBrep, ef: &[Vec<(usize, bool)>], f: usize, n: P3, others: &[(usize, Vec<(P3, P3)>)], before: f64) -> R<GBrep> {
    let inner: Vec<usize> = g.faces[f].wires.iter().flatten().map(|u| u.0).filter(|&e| crate::gfillet::inner_edge(g, e) == Some(true)).collect();
    // Its walls go on as they are.
    let beside = |h: usize| inner.iter().any(|&e| ef[e].iter().any(|u| u.0 == h));
    if inner.is_empty() || others.iter().any(|x| beside(x.0) && x.1.iter().any(|m| dot(m.1, n).abs() > 1e-9)) {
        return Err("face edit: walls that do not go on straight".into());
    }
    let all = crate::gextent::bounds(g);
    let long = 1.1 * dist(all.lo, all.hi);
    let tool = crate::gcreate::extrude_face(g, f, -long)?;
    // It leaves the solid once and for all.
    let core = boolean(g, &tool, BoolOp::Common)?;
    if core.solids.len() != 1 {
        return Err("face edit: more than one thing behind the face".into());
    }
    let r = boolean(g, &tool, BoolOp::Cut)?;
    let v = |g: &GBrep| crate::gmass::volume(g).ok_or("face edit: a volume that cannot be told");
    if r.solids.len() != g.solids.len() || (before - v(&core)? - v(&r)?).abs() > 1e-7 * before {
        return Err(NOT.into());
    }
    Ok(r)
}
