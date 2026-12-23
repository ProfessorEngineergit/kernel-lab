use super::*;

/// A full conical wall between two circular disks, or a disk and a pole.
pub(super) fn ends(g: &GBrep, f: usize) -> Option<[(P3, f64); 2]> {
    let face = &g.faces[f];
    let Surface::Cone(ax, r, angle) = face.surf else {
        return None;
    };
    let [wire] = face.wires.as_slice() else {
        return None;
    };
    if wire.len() != 4 {
        return None;
    }
    let mut ends = Vec::new();
    for &(id, fw) in wire {
        let edge = &g.edges[id];
        let (p, radius) = match &edge.curve {
            Some(Curve::Line { .. }) if wire.contains(&(id, !fw)) => continue,
            Some(Curve::Circle { ax: a, r })
                if len(cross(a.z, ax.z)) < 1e-10 && (edge.t1 - edge.t0 - TAU).abs() < 1e-9 =>
            {
                (a.o, *r)
            }
            None if edge.v0 == edge.v1 => (g.verts[edge.v0].p, 0.),
            _ => return None,
        };
        let d = sub(p, ax.o);
        if len(cross(d, ax.z)) > 1e-8 || (r + dot(d, ax.z) * angle.tan() - radius).abs() > 1e-8 {
            return None;
        }
        ends.push((p, radius));
    }
    ends.try_into().ok()
}

pub(super) fn wall([(a, r), (b, s)]: [(P3, f64); 2]) -> Option<(f64, P3)> {
    let area = PI * (r + s) * dist(a, b).hypot(s - r);
    (area > 0.).then(|| (area, madd(a, sub(b, a), (r + 2. * s) / (3. * (r + s)))))
}

pub(super) fn mass(g: &GBrep) -> Option<(f64, f64, P3)> {
    if g.solids.len() != 1 || g.shells.len() != 1 {
        return None;
    }
    if g.faces.len() > 3 {
        return perforated(g);
    }
    if g.faces.len() < 2 {
        return None;
    }
    let i = g
        .faces
        .iter()
        .position(|f| matches!(f.surf, Surface::Cone(..)))?;
    if g.faces[i].rev {
        return None;
    }
    let ends = ends(g, i)?;
    let [(a, r), (b, s)] = ends;
    let mut disks = 0;
    for (j, face) in g.faces.iter().enumerate() {
        if j == i {
            continue;
        }
        let [w] = face.wires.as_slice() else {
            return None;
        };
        let &[(e, fw)] = w.as_slice() else {
            return None;
        };
        if !matches!(face.surf, Surface::Plane(_))
            || !matches!(g.edges[e].curve, Some(Curve::Circle { .. }))
            || !g.faces[i].wires[0].contains(&(e, fw == face.rev))
        {
            return None;
        }
        disks += 1;
    }
    if disks != usize::from(r > 0.) + usize::from(s > 0.) {
        return None;
    }
    let sum = r * r + r * s + s * s;
    let volume = PI * dist(a, b) * sum / 3.;
    let area = wall(ends)?.0 + PI * (r * r + s * s);
    let centre = madd(a, sub(b, a), (r * r + 2. * r * s + 3. * s * s) / (4. * sum));
    Some((volume, area, centre))
}

// A STEP seam can divide the same rim into several circular arcs.
fn rim(g: &GBrep, wire: &[(usize, bool)], plane: Ax) -> Option<(P3, f64)> {
    let mut span = 0.;
    let mut last = None;
    let mut first = None;
    let mut circle = None;
    for &(id, fw) in wire {
        let edge = &g.edges[id];
        let Some(Curve::Circle { ax, r }) = edge.curve else {
            return None;
        };
        let (start, end) = if fw {
            (edge.v0, edge.v1)
        } else {
            (edge.v1, edge.v0)
        };
        if last.is_some_and(|v| v != start)
            || len(cross(plane.z, ax.z)) > 1e-10
            || dot(sub(ax.o, plane.o), plane.z).abs() > 1e-8
        {
            return None;
        }
        first.get_or_insert(start);
        last = Some(end);
        let (p, radius) = *circle.get_or_insert((ax.o, r));
        if dist(p, ax.o) > 1e-8 || (r - radius).abs() > 1e-8 {
            return None;
        }
        let arc = (edge.t1 - edge.t0) * dot(plane.z, ax.z) * if fw { 1. } else { -1. };
        if arc * span < 0. {
            return None;
        }
        span += arc;
    }
    if first != last || (span.abs() - TAU).abs() > 1e-9 {
        return None;
    }
    circle
}

/// Parallel full frusta sharing two planar caps. Each bore subtracts
/// volume and disk area, but adds its lateral surface.
fn perforated(g: &GBrep) -> Option<(f64, f64, P3)> {
    let count = g
        .faces
        .iter()
        .filter(|f| matches!(f.surf, Surface::Cone(..)))
        .count();
    if count == 0
        && (!g.faces.iter().all(|f| matches!(f.surf, Surface::Plane(_)))
            || !g
                .edges
                .iter()
                .any(|e| matches!(e.curve, Some(Curve::Circle { .. }))))
    {
        return None;
    }
    let origin = g.verts.first()?.p;
    let (mut volume, mut area, mut moment) = (0., 0., [0.; 3]);
    // Interior cap partitions contribute neither a rim nor a wall.
    let mut wall_edge = vec![false; g.edges.len()];
    for f in &g.faces {
        if matches!(f.surf, Surface::Cone(..)) {
            for &(id, _) in f.wires.iter().flatten() {
                wall_edge[id] = true;
            }
        }
    }
    let mut caps = Vec::new();
    let mut polygon = false;
    for face in &g.faces {
        let Surface::Plane(ax) = face.surf else {
            continue;
        };
        let mut circles = Vec::new();
        // Integrate the polyhedron with its openings filled. Each planar
        // triangle contributes a signed tetrahedron about a nearby origin.
        for w in &face.wires {
            let first = &g.edges[w.first()?.0];
            if matches!(first.curve, Some(Curve::Circle { .. })) {
                if wall_edge[w[0].0] {
                    circles.push(w);
                } else {
                    // Ignore only a shared planar subdivision, never a free rim.
                    rim(g, w, ax)?;
                    let n = if face.rev { mul(ax.z, -1.) } else { ax.z };
                    if !g.faces.iter().any(|other| {
                        let Surface::Plane(plane) = other.surf else {
                            return false;
                        };
                        let m = if other.rev {
                            mul(plane.z, -1.)
                        } else {
                            plane.z
                        };
                        !std::ptr::eq(face, other)
                            && len(sub(n, m)) < 1e-10
                            && dot(n, sub(ax.o, plane.o)).abs() < 1e-8
                            && other.wires.iter().any(|adj| {
                                adj.len() == w.len()
                                    && w.iter().all(|&(e, fw)| {
                                        !wall_edge[e]
                                            && adj.contains(&(e, fw == (face.rev != other.rev)))
                                    })
                            })
                    }) {
                        return None;
                    }
                }
                continue;
            }
            polygon = true;
            let a = sub(ax.o, origin);
            let normal = if face.rev { mul(ax.z, -1.) } else { ax.z };
            for &(id, fw) in w {
                let edge = &g.edges[id];
                if !matches!(edge.curve, Some(Curve::Line { .. })) {
                    return None;
                }
                let b = sub(g.verts[edge.v0].p, origin);
                let c = sub(g.verts[edge.v1].p, origin);
                let da = dot(cross(sub(b, a), sub(c, a)), normal)
                    * if fw != face.rev { 0.5 } else { -0.5 };
                let dv = da * dot(a, normal) / 3.;
                area += da;
                volume += dv;
                moment = madd(moment, add(add(a, b), c), dv / 4.);
            }
        }
        if !circles.is_empty() {
            if circles.len() != count {
                return None;
            }
            caps.push((ax, circles));
        }
    }
    if count == 0 {
        return (polygon && volume > 1e-12 && area > 0. && area.is_finite() && volume.is_finite())
            .then(|| (volume, area, madd(origin, moment, 1. / volume)));
    }
    let [lower, upper] = caps.as_mut_slice() else {
        return None;
    };
    let axis = lower.0.z;
    let height = dot(sub(upper.0.o, lower.0.o), axis).abs();
    if height <= 1e-7 || len(cross(axis, upper.0.z)) > 1e-10 {
        return None;
    }
    let mut outer = usize::from(polygon);
    for face in &g.faces {
        if matches!(face.surf, Surface::Plane(_)) {
            continue;
        }
        let Surface::Cone(ax, radius, angle) = face.surf else {
            return None;
        };
        let [wire] = face.wires.as_slice() else {
            return None;
        };
        if len(cross(axis, ax.z)) > 1e-10 {
            return None;
        }
        let mut rims = [(ax.o, 0.); 2];
        let mut consumed = 0;
        for (cap, result) in [&mut *lower, &mut *upper].into_iter().zip(&mut rims) {
            let j = cap
                .1
                .iter()
                .position(|w| w.iter().all(|e| wire.iter().any(|u| u.0 == e.0)))?;
            let w = cap.1.swap_remove(j);
            consumed += w.len();
            let (p, r) = rim(g, w, cap.0)?;
            let delta = sub(p, ax.o);
            if len(cross(delta, ax.z)) > 1e-8
                || (radius + dot(delta, ax.z) * angle.tan() - r).abs() > 1e-8
            {
                return None;
            }
            *result = (p, r);
        }
        if wire.len() != consumed + 2
            || !wire.iter().any(|&(e, fw)| {
                fw && wire.contains(&(e, false))
                    && matches!(g.edges[e].curve, Some(Curve::Line { .. }))
            })
        {
            return None;
        }
        let [(a, r), (b, s)] = rims;
        let sign = if face.rev {
            -1.
        } else {
            outer += 1;
            1.
        };
        let sum = r * r + r * s + s * s;
        let dv = sign * PI * height * sum / 3.;
        let t = (r * r + 2. * r * s + 3. * s * s) / (4. * sum);
        volume += dv;
        area += wall(rims)?.0 + sign * PI * (r * r + s * s);
        moment = madd(moment, madd(sub(a, origin), sub(b, a), t), dv);
    }
    if outer != 1 || volume <= 1e-12 || !volume.is_finite() || !area.is_finite() {
        return None;
    }
    Some((volume, area, madd(origin, moment, 1. / volume)))
}

/// A plug and a bore with the same end centres have a linear radial gap.
/// One shared rim and positive clearance at the other end leave two solids.
pub(crate) fn rim_contact(a: &GBrep, b: &GBrep) -> Option<GBrep> {
    let (plug, body) = if a.faces.len() == 3 { (a, b) } else { (b, a) };
    if plug.faces.len() != 3 || body.faces.len() < 4 {
        return None;
    }
    let i = plug
        .faces
        .iter()
        .position(|f| matches!(f.surf, Surface::Cone(..)))?;
    let [(p, r), (q, s)] = ends(plug, i)?;
    if r <= 0. || s <= 0. {
        return None;
    }
    mass(plug)?;
    let (centre, radius) = body.faces.iter().enumerate().find_map(|(j, face)| {
        if !face.rev {
            return None;
        }
        let [mut first, mut last] = ends(body, j)?;
        if first.0 == q {
            std::mem::swap(&mut first, &mut last);
        }
        if first.0 != p || last.0 != q {
            return None;
        }
        if r == first.1 && last.1 - s > 1e-7 {
            Some((p, r))
        } else if s == last.1 && first.1 - r > 1e-7 {
            Some((q, s))
        } else {
            None
        }
    })?;
    mass(body)?;
    // Share topology only for identical parameterizations. Each solid keeps
    // its own shell, and each incident cone keeps its own parameter curve.
    let find = |g: &GBrep| {
        g.edges.iter().position(|e| {
            matches!(e.curve,
        Some(Curve::Circle {ax,r}) if ax.o == centre && r == radius && e.v0 == e.v1
        && e.t0 == 0. && e.t1 == TAU)
        })
    };
    let keep = find(a)?;
    let other = find(b)?;
    let (Some(Curve::Circle { ax: x, .. }), Some(Curve::Circle { ax: y, .. })) =
        (&a.edges[keep].curve, &b.edges[other].curve)
    else {
        return None;
    };
    if x.x != y.x || x.z != y.z {
        return None;
    }
    let drop = a.edges.len() + other;
    let mut g = bzk::gprim::merge(a, b);
    let from = g.edges[drop].v0;
    let to = g.edges[keep].v0;
    let pcs = std::mem::take(&mut g.edges[drop].pcs);
    g.edges[keep].pcs.extend(pcs);
    for edge in &mut g.edges {
        if edge.v0 == from {
            edge.v0 = to;
        }
        if edge.v1 == from {
            edge.v1 = to;
        }
    }
    for face in &mut g.faces {
        for u in face.wires.iter_mut().flatten() {
            if u.0 == drop {
                u.0 = keep;
            }
        }
    }
    let mut joined = crate::subset(&g, &(0..g.faces.len()).collect::<Vec<_>>());
    joined.shells = g.shells;
    joined.solids = g.solids;
    Some(joined)
}

/// The shared annulus also descends from the end of the plug.
pub(crate) struct Overlap {
    pub shape: GBrep,
    pub parents: Vec<Option<(usize, usize)>>,
    pub plug_end: usize,
    pub shared: usize,
}

/// A plug fills one tapered bore from the same base circle. Its radial
/// clearance from planes and parallel cones is affine along the pull.
pub(crate) fn overlap(body: &GBrep, plug: &GBrep) -> Option<Overlap> {
    if body.faces.len() < 4 || plug.faces.len() != 3 {
        return None;
    }
    let side = plug
        .faces
        .iter()
        .position(|f| !f.rev && matches!(f.surf, Surface::Cone(..)))?;
    let [(p, r), (q, s)] = ends(plug, side)?;
    if r <= 1e-7 || s <= 1e-7 {
        return None;
    }
    let (inner, v) = body.faces.iter().enumerate().find_map(|(i, f)| {
        if !f.rev {
            return None;
        }
        let [(a, u), (b, v)] = ends(body, i)?;
        (a == p && b == q && r == u && v > 1e-7 && s - v > 1e-7).then_some((i, v))
    })?;
    mass(body)?;
    mass(plug)?;
    // Require the same axis direction on all full rims. The cap loops
    // below rely on this convention, including a reverse extrusion.
    let z = unit(sub(q, p));
    let circle = |g: &GBrep, centre: P3, radius: f64| {
        g.edges.iter().position(|e| {
            matches!(e.curve,Some(Curve::Circle{ax,r}) if ax.o==centre && r==radius
            && len(sub(ax.z,z))<1e-12 && e.v0==e.v1 && e.t0==0. && e.t1==TAU)
        })
    };
    let cap = |g: &GBrep, edge: usize, up: bool| {
        g.faces.iter().position(|f|
        matches!(f.surf,Surface::Plane(ax) if !f.rev && dot(ax.z,z)*if up {1.} else {-1.} > 1.-1e-12)
         && f.wires.iter().any(|w|w.len()==1 && w[0].0==edge))
    };
    let base = circle(body, p, r)?;
    let small = circle(body, q, v)?;
    let top = circle(plug, q, s)?;
    let lo = cap(body, base, false)?;
    let hi = cap(body, small, true)?;
    let bottom = cap(plug, circle(plug, p, r)?, false)?;
    let end = cap(plug, top, true)?;
    let mut keep = Vec::new();
    for (i, face) in body.faces.iter().enumerate() {
        if [lo, hi, inner].contains(&i) {
            continue;
        }
        match face.surf {
            Surface::Plane(ax) => {
                let normal = if face.rev { mul(ax.z, -1.) } else { ax.z };
                let radial = len(cross(normal, z));
                if radial < 1e-10
                    || [(p, r), (q, s)]
                        .iter()
                        .any(|&(c, t)| dot(sub(ax.o, c), normal) - t * radial <= 1e-7)
                {
                    return None;
                }
            }
            Surface::Cone(..) => {
                let rims = ends(body, i)?;
                for ((c, t), (x, m)) in [(p, r), (q, s)].into_iter().zip(rims) {
                    if dot(sub(c, x), z).abs() > 1e-8 {
                        return None;
                    }
                    let d = dist(x, c);
                    let gap = if face.rev { d - t - m } else { m - d - t };
                    if gap <= 1e-7 {
                        return None;
                    }
                }
            }
            _ => return None,
        }
        keep.push(i);
    }
    keep.extend([lo, hi]);
    let offset = body.faces.len();
    let mut parents: Vec<_> = keep.iter().map(|&f| Some((0, f))).collect();
    parents.extend([Some((1, bottom)), Some((0, hi)), Some((1, end))]);
    let big = top + body.edges.len();
    let mut g = bzk::gprim::merge(body, plug);
    let mut ring = g.faces[hi].clone();
    ring.wires = vec![vec![(big, true)], vec![(small, false)]];
    let hole = g.faces[hi]
        .wires
        .iter_mut()
        .find(|w| w.as_slice() == [(small, false)])?;
    *hole = vec![(big, false)];
    g.faces[offset + bottom].wires = vec![vec![(base, false)]];
    g.faces[offset + end].wires = vec![vec![(small, true)]];
    keep.extend([offset + bottom, g.faces.len(), offset + end]);
    g.faces.push(ring);
    let shape = crate::subset(&g, &keep);
    Some(Overlap {
        shape,
        parents,
        plug_end: end,
        shared: keep.len() - 2,
    })
}
