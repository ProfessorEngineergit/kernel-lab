//! A closed single face can have only seams. Match the oriented arcs
//! before rebuilding the parameter square, including omitted pole edges.
use crate::{gbrep::GBrep, geom::*, gprim};

pub(super) fn rebuild(g: &GBrep) -> Option<GBrep> {
    let [face] = g.faces.as_slice() else {
        return None;
    };
    let [wire] = face.wires.as_slice() else {
        return None;
    };
    if face.rev || g.solids.len() != 1 || g.shells.len() != 1 {
        return None;
    }
    let full = match face.surf {
        Surface::Sphere(a, r) if r > 1e-7 => gprim::sphere_brep(a.o, a.z, a.x, r),
        Surface::Torus(a, b, r) if b > r + 1e-7 && r > 1e-7 => gprim::torus_brep(a, b, r),
        _ => return None,
    };
    let expected: Vec<_> = full.faces[0].wires[0]
        .iter()
        .copied()
        .filter(|u| full.edges[u.0].curve.is_some())
        .collect();
    if expected.len() != wire.len()
        || g.edges.len() * 2 != wire.len()
        || g.verts.len() != full.verts.len()
        || wire.iter().any(|&(e, fw)| !wire.contains(&(e, !fw)))
    {
        return None;
    }
    let sample = |body: &GBrep, (e, fw): (usize, bool), i: usize| -> Option<P3> {
        let edge = &body.edges[e];
        let Curve::Circle { .. } = edge.curve.as_ref()? else {
            return None;
        };
        let t = if fw { i } else { 4 - i } as f64 / 4.;
        let p = edge.curve.as_ref()?.at(edge.t0 + t * (edge.t1 - edge.t0));
        if (t == 0. && dist(p, body.verts[edge.v0].p) > 1e-7)
            || (t == 1. && dist(p, body.verts[edge.v1].p) > 1e-7)
        {
            return None;
        }
        Some(p)
    };
    for shift in 0..wire.len() {
        let mut matched = true;
        for (j, &u) in expected.iter().enumerate() {
            for i in 0..=4 {
                matched &= dist(
                    sample(&full, u, i)?,
                    sample(g, wire[(j + shift) % wire.len()], i)?,
                ) < 1e-7;
            }
        }
        if matched {
            return Some(full);
        }
    }
    None
}

/// Removing a seam must not hide an edge detached from its vertex.
pub(super) fn check_seam_ends(g: &GBrep) -> Result<(), String> {
    let [face] = g.faces.as_slice() else {
        return Ok(());
    };
    if !matches!(face.surf, Surface::Sphere(..) | Surface::Torus(..)) {
        return Ok(());
    }
    for wire in &face.wires {
        for &(id, fw) in wire {
            if !fw || !wire.contains(&(id, false)) {
                continue;
            }
            let e = &g.edges[id];
            if let Some(c) = &e.curve {
                for (v, t) in [(e.v0, e.t0), (e.v1, e.t1)] {
                    if dist(g.verts[v].p, c.at(t)) > 1e-6 {
                        return Err("STEP: detached seam endpoint".into());
                    }
                }
            }
        }
    }
    Ok(())
}
