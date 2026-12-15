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

/// Draft aligned convex right prisms with common end planes. The outer
/// walls lean inward for positive angles (radians), the openings outward.
/// Pull is a unit vector pointing away from the unchanged cap.
pub fn taper_frame(outer: &GBrep, holes: &[GBrep], pull: P3, angle: f64) -> Result<GBrep, String> {
    struct Draft {
        body: GBrep,
        caps: [usize; 2],
        heights: [f64; 2],
        walls: Vec<(P3, P3)>,
    }
    impl Draft {
        fn outside(&self, other: &Self) -> bool {
            self.walls
                .iter()
                .any(|&(o, n)| other.body.verts.iter().all(|v| dot(n, sub(v.p, o)) > TOL))
        }
    }
    let draft = |g: &GBrep, a| -> Result<Draft, String> {
        let body = taper(g, pull, a)?;
        let mut caps = [usize::MAX; 2];
        let mut heights = [0.; 2];
        let mut walls = Vec::new();
        for (i, face) in g.faces.iter().enumerate() {
            let Surface::Plane(ax) = face.surf else {
                return Err(BAD.into());
            };
            let sign = if face.rev { -1. } else { 1. };
            let alignment = sign * dot(ax.z, pull);
            if alignment.abs() < 1e-12 {
                let Surface::Plane(w) = body.faces[i].surf else {
                    return Err(BAD.into());
                };
                walls.push((w.o, mul(w.z, sign)));
            } else {
                let end = usize::from(alignment > 0.);
                if caps[end] != usize::MAX {
                    return Err(BAD.into());
                }
                caps[end] = i;
                heights[end] = dot(ax.o, pull);
            }
        }
        if caps.contains(&usize::MAX) || heights[1] - heights[0] <= TOL {
            return Err("expected two distinct prism caps".into());
        }
        Ok(Draft {
            body,
            caps,
            heights,
            walls,
        })
    };
    let mut frame = draft(outer, angle)?;
    let mut openings = Vec::new();
    for prism in holes {
        let hole = draft(prism, -angle)?;
        if (0..2).any(|i| (frame.heights[i] - hole.heights[i]).abs() > TOL) {
            return Err("opening must span the same end planes".into());
        }
        // Every point lies in the convex hull of the two rims. One
        // separating plane suffices to certify clearance over the pull.
        if !frame
            .walls
            .iter()
            .all(|&(o, n)| hole.body.verts.iter().all(|v| dot(n, sub(v.p, o)) < -TOL))
        {
            return Err("opening reaches a drafted wall".into());
        }
        if openings
            .iter()
            .any(|other| !hole.outside(other) && !other.outside(&hole))
        {
            return Err("cannot separate drafted openings".into());
        }
        openings.push(hole);
    }
    for hole in openings {
        let start = frame.body.faces.len();
        frame.body = crate::gprim::merge(&frame.body, &hole.body);
        // edit cleared the parameter curves. Removing the two redundant
        // cap faces therefore leaves no stale face references on edges.
        for i in 0..2 {
            let src = &frame.body.faces[start + hole.caps[i]];
            let mut wire = src.wires[0].clone();
            let dst = &mut frame.body.faces[frame.caps[i]];
            if dst.rev == hole.body.faces[hole.caps[i]].rev {
                wire.reverse();
                for (_, fw) in &mut wire {
                    *fw = !*fw;
                }
            }
            dst.wires.push(wire);
        }
        let mut caps = hole.caps;
        caps.sort_unstable();
        for id in caps.into_iter().rev() {
            frame.body.faces.remove(start + id);
        }
        for f in &mut frame.body.faces[start..] {
            f.rev = !f.rev;
        }
        frame.body.solids.truncate(1);
        frame.body.shells.truncate(1);
        frame.body.shells[0].extend(start..frame.body.faces.len());
    }
    Ok(frame.body)
}
