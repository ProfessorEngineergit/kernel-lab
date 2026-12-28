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
    super::boolean_ops(l, r, ops, 1e-3, true).ok()
}

fn conic(edge: &GEdge) -> Option<(Ax, f64, f64)> {
    match edge.curve {
        Some(Curve::Circle { ax, r }) => Some((ax, r, r)),
        Some(Curve::Ellipse { ax, a, b }) => Some((ax, a, b)),
        _ => None,
    }
}

// A spline with positive weights is contained in the convex hull of its
// Euclidean poles on the knot domain. Do not extrapolate this bound.
fn include_spline(n: &Nurbs, edge: &GEdge, tol: f64, lo: &mut P3, hi: &mut P3) -> Option<()> {
    let count = n.pw.len();
    let degree = n.kn.deg;
    if degree == 0
        || degree >= count
        || degree > 15
        || n.kn.k.len() != count + degree + 1
        || !n.kn.k.iter().all(|v| v.is_finite())
        || n.kn.k.windows(2).any(|p| p[0] > p[1])
    {
        return None;
    }
    let (a, b) = n.kn.domain();
    if a >= b || ![edge.t0, edge.t1].iter().all(|t| (a..=b).contains(t)) {
        return None;
    }
    for p in &n.pw {
        if !p[3].is_finite() || p[3] <= 0. {
            return None;
        }
        for k in 0..3 {
            let x = p[k] / p[3];
            if !x.is_finite() {
                return None;
            }
            lo[k] = lo[k].min(x - tol);
            hi[k] = hi[k].max(x + tol);
        }
    }
    Some(())
}

/// On planes, cylinders and linear extrusions a coordinate reaches its extrema on a boundary:
/// it is affine along a ruling, including constant coordinates. Enclose
/// conic trims by the complete ellipse, never just their seam vertices.
/// Expand each box by topology tolerances so near contact still goes through
/// the normal section and classification code.
fn component_boxes(g: &GBrep) -> Option<Vec<(P3, P3)>> {
    if g.solids.is_empty() || g.edges.iter().any(|e| e.curve.is_none()) {
        return None;
    }
    let mut boxes = Vec::with_capacity(g.solids.len());
    let mut seen = vec![false; g.faces.len()];
    let mut uses = vec![(usize::MAX, 0u8); g.edges.len()];
    for (part, solid) in g.solids.iter().enumerate() {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for &shell in solid {
            for &fi in g.shells.get(shell)? {
                let face = g.faces.get(fi)?;
                if seen[fi]
                    || !matches!(
                        face.surf,
                        Surface::Plane(_) | Surface::Cyl(..) | Surface::Extrusion(..)
                    )
                    || !face.tol.is_finite()
                {
                    return None;
                }
                seen[fi] = true;
                let short_line_wire = |wire: &Vec<(usize, bool)>| {
                    wire.len() < 3
                        && !wire.iter().any(|&(ei, _)| {
                            matches!(
                                g.edges.get(ei).and_then(|e| e.curve.as_ref()),
                                Some(
                                    Curve::Circle { .. } | Curve::Ellipse { .. } | Curve::Nurbs(_)
                                )
                            )
                        })
                };
                if face.wires.is_empty() || face.wires.iter().any(short_line_wire) {
                    return None;
                }
                for &(ei, forward) in face.wires.iter().flatten() {
                    let edge = g.edges.get(ei)?;
                    let (owner, used) = &mut uses[ei];
                    let direction = if forward != face.rev { 1 } else { 2 };
                    if (*owner != usize::MAX && *owner != part) || *used & direction != 0 {
                        return None;
                    }
                    *owner = part;
                    *used |= direction;
                    if let Some(Curve::Nurbs(n)) = &edge.curve {
                        include_spline(
                            n,
                            edge,
                            edge.tol.max(face.tol).max(1e-7),
                            &mut lo,
                            &mut hi,
                        )?;
                    } else if let Some((ax, a, b)) = conic(edge) {
                        if !a.is_finite() || !b.is_finite() || a <= 0. || b <= 0. {
                            return None;
                        }
                        for k in 0..3 {
                            let radius = (a * ax.x[k]).hypot(b * ax.y[k]);
                            let extent = radius + edge.tol.max(face.tol).max(1e-7);
                            if !extent.is_finite() || !ax.o[k].is_finite() {
                                return None;
                            }
                            lo[k] = lo[k].min(ax.o[k] - extent);
                            hi[k] = hi[k].max(ax.o[k] + extent);
                        }
                    }
                    for id in [edge.v0, edge.v1] {
                        let v = g.verts.get(id)?;
                        if !v.tol.is_finite()
                            || !edge.tol.is_finite()
                            || !v.p.iter().all(|x| x.is_finite())
                        {
                            return None;
                        }
                        let tol = v.tol.max(edge.tol).max(face.tol).max(1e-7);
                        for k in 0..3 {
                            lo[k] = lo[k].min(v.p[k] - tol);
                            hi[k] = hi[k].max(v.p[k] + tol);
                        }
                    }
                }
            }
        }
        if (0..3).any(|k| lo[k] >= hi[k]) {
            return None;
        }
        boxes.push((lo, hi));
    }
    (seen.into_iter().all(|v| v) && uses.iter().all(|&(_, mask)| mask == 3)).then_some(boxes)
}

/// The farthest a curve part reaches in a direction, or a little more.
fn reach(e: &GEdge, g: &GBrep, n: P3) -> f64 {
    let ends = dot(g.verts[e.v0].p, n).max(dot(g.verts[e.v1].p, n));
    let conic = |ax: &Ax, a: f64, b: f64| {
        let (x, y) = (a * dot(ax.x, n), b * dot(ax.y, n));
        // Its top, if it is on this part.
        let t = e.t0 + (y.atan2(x) - e.t0).rem_euclid(std::f64::consts::TAU);
        if t <= e.t1 { dot(ax.o, n) + x.hypot(y) } else { f64::NEG_INFINITY }
    };
    ends.max(match &e.curve {
        None | Some(Curve::Line { .. }) => f64::NEG_INFINITY,
        Some(Curve::Circle { ax, r }) => conic(ax, *r, *r),
        Some(Curve::Ellipse { ax, a, b }) => conic(ax, *a, *b),
        Some(Curve::Nurbs(c)) if c.pw.iter().all(|p| p[3] > 0.0) => c.pw.iter().map(|p| dot([p[0], p[1], p[2]], n) / p[3]).fold(f64::NEG_INFINITY, f64::max),
        _ => f64::INFINITY,
    })
}

/// Whether all of a solid is within `d` along n.
fn below(g: &GBrep, n: P3, d: f64) -> bool {
    g.verts.iter().all(|v| dot(v.p, n) <= d)
        && g.edges.iter().all(|e| reach(e, g, n) <= d)
        // Flat and ruled faces reach no farther than their boundary.
        && g.faces.iter().all(|f| match &f.surf {
            Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Extrusion(..) => true,
            Surface::Sphere(a, r) => dot(a.o, n) + r <= d,
            Surface::Torus(a, r, q) => dot(a.o, n) + r * len(cross(a.z, n)) + q <= d,
            Surface::Nurbs(s) => s.pw.iter().all(|p| p[3] > 0.0 && dot([p[0], p[1], p[2]], n) <= d * p[3]),
            _ => false,
        })
}

/// Whether the plane of a face of one of the solids has them on its two sides: they share no volume.
pub(super) fn sides_of_a_plane(a: &GBrep, b: &GBrep, eps: f64) -> bool {
    [(a, b), (b, a)].into_iter().any(|(a, b)| {
        a.faces.iter().any(|f| {
            let Surface::Plane(ax) = &f.surf else { return false };
            let n = if f.rev { mul(ax.z, -1.0) } else { ax.z };
            let d = dot(ax.o, n);
            below(b, mul(n, -1.0), eps - d) && below(a, n, d + eps)
        })
    })
}

#[test]
fn a_plane_between_solids() {
    use crate::gprim::{box_brep, cylinder_brep, sphere_brep};
    let (x, y, z) = ([1., 0., 0.], [0., 1., 0.], [0., 0., 1.]);
    let block = box_brep([0.; 3], [0.6, 0.8, 0.], [-0.8, 0.6, 0.], z, [2.; 3]);
    let ball = |t: f64| sphere_brep([1.2 + 0.6 * t, 1.6 + 0.8 * t, 1.], z, x, 1.);
    assert!(sides_of_a_plane(&block, &ball(1.), 1e-7));
    assert!(!sides_of_a_plane(&block, &ball(0.999), 1e-7));
    assert!(sides_of_a_plane(&cylinder_brep([0.; 3], x, y, 1., 3.), &box_brep([0., -1., -2.], x, y, z, [3., 3., 1.]), 1e-7));
}

pub(super) fn separate_fuse(a: &GBrep, b: &GBrep) -> Option<BooleanResult> {
    let left = component_boxes(a)?;
    let right = component_boxes(b)?;
    let (small, large) = if left.len() <= right.len() {
        (left, right)
    } else {
        (right, left)
    };
    let tree = crate::bvh::Bvh::new(&small, |_| true);
    let mut candidates = Vec::new();
    for (lo, hi) in large {
        candidates.clear();
        tree.query(lo, hi, &mut candidates);
        for &id in &candidates {
            let (min, max) = small[id as usize];
            if !(0..3).any(|k| hi[k] < min[k] || max[k] < lo[k]) {
                return None;
            }
        }
    }
    let origins = (0..a.faces.len())
        .map(|i| (0, i))
        .chain((0..b.faces.len()).map(|i| (1, i)))
        .collect();
    Some((crate::gprim::merge(a, b), origins))
}

#[test]
fn separate_fuse_requires_clearance_and_closed_planar_components() {
    use crate::gprim::{box_brep, cylinder_brep};
    let (x, y, z) = ([1., 0., 0.], [0., 1., 0.], [0., 0., 1.]);
    let block = |offset| box_brep([offset, 0., 0.], x, y, z, [1.; 3]);
    let a = block(0.);
    for offset in [0.5, 1., 1. + 1e-8] {
        assert!(separate_fuse(&a, &block(offset)).is_none());
    }
    let mut open = block(3.);
    open.faces[0].wires[0].pop();
    assert!(separate_fuse(&a, &open).is_none());
    let cylinder = cylinder_brep([4., 0., 0.], z, x, 4., 1.);
    assert!(separate_fuse(&a, &cylinder).is_none());
}

#[test]
fn tilted_ellipse_boxes_cover_extrema_between_seam_vertices() {
    use crate::gprim::cylinder_brep;
    let mut g = cylinder_brep([0.; 3], [0., 0., 1.], [0.6, 0.8, 0.], 5., 3.);
    for edge in &mut g.edges[..2] {
        let Some(Curve::Circle { ax, .. }) = edge.curve else {
            unreachable!()
        };
        edge.curve = Some(Curve::Ellipse { ax, a: 5., b: 2. });
    }
    let rim = g.edges[0].curve.clone().unwrap();
    g.faces[0].surf = Surface::Extrusion(Box::new(rim.clone()), [0., 0., 1.]);
    let (lo, hi) = component_boxes(&g).unwrap()[0];
    for i in 0..360 {
        let p = rim.at((i as f64).to_radians());
        assert!((0..3).all(|k| lo[k] <= p[k] && hi[k] >= p[k]));
    }
    let mut offset = [0.; 3];
    offset[1] = 8.;
    let other = cylinder_brep(offset, [0., 0., 1.], [1., 0., 0.], 4., 3.);
    assert!(separate_fuse(&g, &other).is_none());
}

#[test]
fn spline_bounds_use_euclidean_poles_and_reject_extrapolation() {
    let poles = [[0., 0., 0.], [1., 8., 0.], [2., 8., 0.], [3., 0., 0.]];
    let mut n = Nurbs::new(3, &poles, Some(&[1., 0.25, 0.5, 1.]), &[0., 1.], &[4, 4]);
    let mut e = GEdge {
        curve: None,
        t0: 0.,
        t1: 1.,
        v0: 0,
        v1: 1,
        tol: 1e-7,
        pcs: Vec::new().into(),
    };
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    include_spline(&n, &e, 1e-7, &mut lo, &mut hi).unwrap();
    assert!(hi[1] >= 8.);
    for i in 0..=100 {
        let p = n.d1(i as f64 / 100.).0;
        assert!((0..3).all(|k| lo[k] <= p[k] && p[k] <= hi[k]));
    }
    e.t0 = -0.1;
    assert!(include_spline(&n, &e, 1e-7, &mut lo, &mut hi).is_none());
    e.t0 = 0.;
    for w in [0., -1., f64::NAN] {
        n.pw[1][3] = w;
        assert!(include_spline(&n, &e, 1e-7, &mut lo, &mut hi).is_none());
    }
}
