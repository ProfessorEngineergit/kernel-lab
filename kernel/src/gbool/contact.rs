//! Support planes for point and line contact with straight-sided bodies.
use super::{BoolOp, BooleanResult};
use crate::{gbrep::*, geom::*};

fn cylinder(g: &GBrep) -> Option<(Ax, f64, f64)> {
    let [wall, bottom, top] = g.faces.as_slice() else {
        return None;
    };
    let (Surface::Cyl(ax, r), Surface::Plane(lo), Surface::Plane(hi)) =
        (&wall.surf, &bottom.surf, &top.surf)
    else {
        return None;
    };
    if g.verts.len() != 2
        || g.edges.len() != 3
        || wall.rev
        || bottom.rev
        || top.rev
        || len(add(lo.z, ax.z)) > 1e-14
        || len(sub(hi.z, ax.z)) > 1e-14
    {
        return None;
    }
    let mut centers = [[0.; 3]; 2];
    for (i, e) in g.edges[..2].iter().enumerate() {
        let Some(Curve::Circle { ax: c, r: s }) = e.curve else {
            return None;
        };
        if s != *r
            || len(cross(c.z, ax.z)) > 1e-14
            || len(cross(sub(c.o, ax.o), ax.z)) > 1e-12
            || e.v0 != e.v1
            || (e.t1 - e.t0 - std::f64::consts::TAU).abs() > 1e-14
        {
            return None;
        }
        centers[i] = c.o;
    }
    if !matches!(g.edges[2].curve, Some(Curve::Line { .. }))
        || dot(sub(centers[0], lo.o), ax.z).abs() > 1e-12
        || dot(sub(centers[1], hi.o), ax.z).abs() > 1e-12
    {
        return None;
    }
    let h = dot(sub(centers[1], centers[0]), ax.z);
    (h > 0.).then_some((
        Ax {
            o: centers[0],
            ..*ax
        },
        *r,
        h,
    ))
}

pub(super) fn retry(a: &GBrep, b: &GBrep, ops: &[BoolOp]) -> Option<Vec<BooleanResult>> {
    let (p, g) = if a.faces.len() > b.faces.len() {
        (a, b)
    } else {
        (b, a)
    };
    if p.faces.len() < 4
        || !p.faces.iter().all(|f| matches!(f.surf, Surface::Plane(_)))
        || !p
            .edges
            .iter()
            .all(|e| matches!(e.curve, Some(Curve::Line { .. })))
        || g.solids.len() != 1
        || g.shells.len() != 1
    {
        return None;
    }
    let cyl = cylinder(g);
    let (c, r) = match (cyl, g.faces.as_slice()) {
        (Some((ax, r, _)), _) => (ax.o, r),
        (None, [f]) if !f.rev => match f.surf {
            Surface::Sphere(ax, r) => (ax.o, r),
            _ => return None,
        },
        _ => return None,
    };
    // All vertices must be in the exterior half-space. A cylindrical
    // generator can support the wall only in a radial direction.
    let supports = |v: P3| {
        let d = if let Some((ax, _, _)) = cyl {
            sub(v, mul(ax.z, dot(v, ax.z)))
        } else {
            v
        };
        if len(d) < 1e-12 {
            return false;
        }
        let n = unit(d);
        let reach = if let Some((ax, _, h)) = cyl {
            r + (h * dot(n, ax.z)).max(0.)
        } else {
            r
        };
        p.verts.iter().all(|q| dot(sub(q.p, c), n) >= reach)
    };
    if p.verts.iter().any(|q| supports(sub(q.p, c)))
        || p.faces
            .iter()
            .any(|f| matches!(f.surf,Surface::Plane(ax) if supports(ax.z)||supports(mul(ax.z,-1.))))
    {
        return Some(
            ops.iter()
                .map(|op| {
                    let left = (0..a.faces.len()).map(|i| (0, i));
                    match op {
                        BoolOp::Fuse => (
                            crate::gprim::merge(a, b),
                            left.chain((0..b.faces.len()).map(|i| (1, i))).collect(),
                        ),
                        BoolOp::Cut => (a.clone(), left.collect()),
                        BoolOp::Common => (GBrep::default(), Vec::new()),
                    }
                })
                .collect(),
        );
    }
    // A cylinder seam can end on a crossing. Move only the parameter
    // origin and retry the exact section with the same face indices.
    let (ax, r, h) = cyl?;
    // Only a cap resting on the other body. Moving a seam through a
    // penetrating cut can change the number of named cylindrical faces.
    if !p.verts.iter().all(|v| dot(sub(v.p, ax.o), ax.z) <= 0.)
        && !p.verts.iter().all(|v| dot(sub(v.p, ax.o), ax.z) >= h)
    {
        return None;
    }
    let moved = crate::gprim::cylinder_brep(ax.o, ax.z, add(mul(ax.x, 0.6), mul(ax.y, 0.8)), r, h);
    let (l, r) = if std::ptr::eq(g, b) {
        (p, &moved)
    } else {
        (&moved, p)
    };
    super::boolean_ops(l, r, ops, 1e-3, true, &mut None).ok()
}
