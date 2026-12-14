//! Topology-preserving edits of simple convex polyhedra.
use crate::{gbrep::GBrep, geom::*};
const BAD: &str = "expected a convex solid with three planes at each corner";
const TOL: f64 = 1e-7;
pub enum Change {
    Offset(f64),
    Translate(P3),
    /// Point and outward unit normal for each selected face, in selection order.
    Planes(Vec<(P3, P3)>),
    /// Unit pull vector, height of the neutral plane, angle in radians.
    Draft(P3, f64, f64),
}

pub fn taper(g: &GBrep, pull: P3, angle: f64) -> Result<GBrep, String> {
    let mut sides = Vec::new();
    for (i, f) in g.faces.iter().enumerate() {
        let Surface::Plane(a) = &f.surf else {
            return Err(BAD.into());
        };
        if dot(a.z, pull).abs() < 1e-12 {
            sides.push(i)
        } else if len(cross(a.z, pull)) > 1e-12 {
            return Err(BAD.into());
        }
    }
    let base = g
        .verts
        .iter()
        .map(|v| dot(v.p, pull))
        .fold(f64::INFINITY, f64::min);
    edit(g, &sides, Change::Draft(pull, base, angle))
}

pub fn edit(g: &GBrep, selected: &[usize], change: Change) -> Result<GBrep, String> {
    if selected.is_empty()
        || selected.iter().any(|&i| i >= g.faces.len())
        || g.solids.len() != 1
        || g.shells.len() != 1
        || g.edges
            .iter()
            .any(|e| !matches!(e.curve, Some(Curve::Line { .. })))
    {
        return Err(BAD.into());
    }
    if let Change::Planes(ref targets) = change {
        if targets.len() != selected.len()
            || selected
                .iter()
                .enumerate()
                .any(|(i, f)| selected[..i].contains(f))
            || targets.iter().any(|(p, n)| {
                !p.iter().chain(n).all(|x| x.is_finite()) || (len(*n) - 1.).abs() > 1e-10
            })
        {
            return Err("invalid replacement planes".into());
        }
    }
    let mut out = g.clone();
    let mut at = vec![Vec::new(); g.verts.len()];
    let mut planes = Vec::new();
    for (i, f) in out.faces.iter_mut().enumerate() {
        let Surface::Plane(ax) = &mut f.surf else {
            return Err(BAD.into());
        };
        if f.wires.len() != 1 {
            return Err(BAD.into());
        }
        for &(e, fw) in &f.wires[0] {
            let edge = &g.edges[e];
            at[if fw { edge.v0 } else { edge.v1 }].push(i);
        }
        let mut n = if f.rev { mul(ax.z, -1.) } else { ax.z };
        let mut p = ax.o;
        if g.verts.iter().any(|v| dot(n, sub(v.p, p)) > TOL) {
            return Err(BAD.into());
        }
        if let Some(index) = selected.iter().position(|&id| id == i) {
            match change {
                Change::Planes(ref targets) => (p, n) = targets[index],
                Change::Translate(by) => p = add(p, by),
                Change::Offset(d) => p = madd(p, n, d),
                Change::Draft(z, h, a) => {
                    if (len(z) - 1.).abs() > 1e-12
                        || dot(n, z).abs() > 1e-12
                        || a.abs() >= std::f64::consts::FRAC_PI_2
                    {
                        return Err("invalid draft".into());
                    }
                    p = madd(p, z, h - dot(p, z));
                    n = unit(madd(n, z, a.tan()));
                }
            }
            *ax = Ax::new(p, if f.rev { mul(n, -1.) } else { n }, None);
        }
        planes.push((n, p));
    }
    for (v, ids) in out.verts.iter_mut().zip(at) {
        let &[i, j, k] = ids.as_slice() else {
            return Err(BAD.into());
        };
        let [(a, p), (b, q), (c, r)] = [planes[i], planes[j], planes[k]];
        let det = dot(a, cross(b, c));
        if det.abs() < 1e-10 {
            return Err(BAD.into());
        }
        let d = add(
            mul(cross(b, c), dot(a, sub(p, v.p))),
            add(
                mul(cross(c, a), dot(b, sub(q, v.p))),
                mul(cross(a, b), dot(c, sub(r, v.p))),
            ),
        );
        v.p = madd(v.p, d, 1. / det);
        if !v.p.iter().all(|x| x.is_finite()) {
            return Err(BAD.into());
        }
        for (id, &(n, o)) in planes.iter().enumerate() {
            let gap = dot(n, sub(v.p, o));
            if if ids.contains(&id) {
                gap.abs() > TOL
            } else {
                gap >= -TOL
            } {
                return Err("face would collapse or split".into());
            }
        }
    }
    for e in &mut out.edges {
        let (p, q) = (out.verts[e.v0].p, out.verts[e.v1].p);
        e.t0 = 0.;
        e.t1 = dist(q, p);
        if e.t1 <= TOL {
            return Err(BAD.into());
        }
        e.curve = Some(Curve::Line {
            p,
            d: unit(sub(q, p)),
        });
        e.pcs.clear();
    }
    Ok(out)
}
