mod cone;
pub(crate) use cone::{overlap, rim_contact};
mod integrals;
use crate::{push3, surface_kind};
use bzk::gbrep::*;
use bzk::geom::*;
use std::f64::consts::{PI, TAU};

pub struct Wall {
    pub(super) origin: P3,
    pub(super) axis: P3,
    radial: P3,
    pub(super) height: f64,
    pub(super) radius: f64,
    inward: bool,
}

impl Wall {
    pub fn write(&self, out: &mut Vec<f64>) {
        out.extend([self.radius, self.height, self.inward as u8 as f64]);
        for v in [self.origin, self.axis, self.radial] {
            push3(out, v);
        }
    }
}

/// Require two complete circular ends and one seam used twice.
pub fn wall(g: &GBrep, f: usize) -> Option<Wall> {
    let face = &g.faces[f];
    let Surface::Cyl(ax, r) = &face.surf else {
        return None;
    };
    if face.wires.len() != 1 || face.wires[0].len() != 4 {
        return None;
    }
    let mut heights = Vec::new();
    let mut lines = Vec::new();
    for &(id, _) in &face.wires[0] {
        let e = &g.edges[id];
        match e.curve.as_ref()? {
            Curve::Circle { ax: a, r: radius }
                if (e.t1 - e.t0 - TAU).abs() < 1e-8
                    && e.v0 == e.v1
                    && (r - radius).abs() < 1e-8
                    && len(cross(a.z, ax.z)) < 1e-10
                    && len(cross(sub(a.o, ax.o), ax.z)) < 1e-8 =>
            {
                heights.push(dot(sub(a.o, ax.o), ax.z))
            }
            Curve::Line { .. } => lines.push(id),
            _ => return None,
        }
    }
    if heights.len() != 2 || lines.len() != 2 || lines[0] != lines[1] {
        return None;
    }
    let height = (heights[0] - heights[1]).abs();
    if height <= 1e-7 {
        return None;
    }
    let origin = madd(ax.o, ax.z, heights[0].min(heights[1]));
    let delta = sub(g.verts[g.edges[lines[0]].v0].p, origin);
    let radial = unit(sub(mul(ax.z, dot(delta, ax.z)), delta));
    Some(Wall {
        origin,
        axis: ax.z,
        radial,
        height,
        radius: *r,
        inward: face.rev,
    })
}

/// The signed triangle under each chord plus the circular segment between
/// chord and arc. Reverse uses subtract holes, including whole circles.
fn planar(g: &GBrep, f: usize, a: &Ax) -> Option<(f64, P3)> {
    let mut area = 0.0;
    let mut moment = [0.0; 3];
    for &(id, fw) in g.faces[f].wires.iter().flatten() {
        let e = &g.edges[id];
        let sign = if fw { 1.0 } else { -1.0 };
        let curve = e.curve.as_ref()?;
        if matches!(curve, Curve::Ellipse { .. } | Curve::Nurbs(_)) {
            let (weight, first) = integrals::sector(curve, e.t0, e.t1, a)?;
            area += sign * weight;
            moment = madd(moment, first, sign);
            continue;
        }
        let (p, q) = (sub(g.verts[e.v0].p, a.o), sub(g.verts[e.v1].p, a.o));
        let tri = sign * dot(cross(p, q), a.z) * 0.5;
        area += tri;
        moment = madd(moment, add(p, q), tri / 3.0);
        match curve {
            Curve::Line { .. } => {}
            Curve::Circle { ax, r } => {
                let t = e.t1 - e.t0;
                let scale = sign * dot(ax.z, a.z) * r * r;
                let segment = scale * (t - t.sin()) / 2.0;
                area += segment;
                moment = madd(moment, sub(ax.o, a.o), segment);
                let m = sub(curve.at((e.t0 + e.t1) * 0.5), ax.o);
                moment = madd(moment, m, scale * 2.0 * (t / 2.0).sin().powi(3) / 3.0);
            }
            _ => return None,
        }
    }
    if area.abs() < 1e-14 {
        return None;
    }
    Some((area.abs(), madd(a.o, moment, 1.0 / area)))
}

/// A rectangular patch in cylinder coordinates has two matching arcs
/// and two rulings. Its centroid is on the angular bisector.
fn patch(g: &GBrep, f: usize, ax: &Ax, r: f64) -> Option<(f64, P3)> {
    let wires = &g.faces[f].wires;
    if wires.len() != 1 || wires[0].len() != 4 {
        return None;
    }
    let mut arcs = Vec::new();
    for &(id, _) in &wires[0] {
        let e = &g.edges[id];
        let curve = e.curve.as_ref()?;
        match curve {
            Curve::Line { d, .. } if len(cross(*d, ax.z)) < 1e-10 => {}
            Curve::Circle { ax: a, r: radius }
                if (r - radius).abs() < 1e-8
                    && len(cross(a.z, ax.z)) < 1e-10
                    && len(cross(sub(a.o, ax.o), ax.z)) < 1e-8 =>
            {
                arcs.push((
                    a.o,
                    sub(curve.at((e.t0 + e.t1) * 0.5), a.o),
                    (e.t1 - e.t0).abs(),
                ));
            }
            _ => return None,
        }
    }
    let &[(p, u, t), (q, v, w)] = arcs.as_slice() else {
        return None;
    };
    if !(t > 0.0 && t <= TAU) || (t - w).abs() > 1e-9 || dist(u, v) > 1e-7 {
        return None;
    }
    Some((
        r * t * dist(p, q),
        madd(mul(add(p, q), 0.5), u, 2.0 * (t / 2.0).sin() / t),
    ))
}

pub fn properties(g: &GBrep, f: usize) -> Option<(f64, P3)> {
    if let Some((_, area, c, _)) = round_solid(g) {
        return Some((area, c));
    }
    match &g.faces[f].surf {
        Surface::Plane(a) => planar(g, f, a),
        Surface::Cone(..) => cone::wall(cone::ends(g, f)?),
        Surface::Cyl(ax, r) => patch(g, f, ax, *r),
        Surface::Extrusion(c, d) => integrals::wall(g, f, c, *d),
        _ => None,
    }
}

/// For a straight sweep, project flux onto the sweep axis. Only the
/// perpendicular caps contribute. Integrate the axial first moment with
/// z²/2 and each transverse moment with z times the transverse coordinate.
pub fn sweep_mass(g: &GBrep) -> Option<(f64, f64, P3)> {
    if g.solids.len() > 1 && g.solids.iter().all(|shells| shells.len() == 1)
        && g.faces.iter().any(|f| matches!(f.surf, Surface::Cone(..))) {
        let (mut volume, mut area, mut moment) = (0., 0., [0.; 3]);
        for faces in crate::solid_faces(g) {
            let (v, a, centre) = cone::mass(&crate::subset(g, &faces))?;
            volume += v;
            area += a;
            moment = madd(moment, centre, v);
        }
        return (volume > 1e-12).then(|| (volume, area, mul(moment, 1. / volume)));
    }
    if let Some((volume, area, c, _)) = round_solid(g) {
        return Some((volume, area, c));
    }
    if let Some(mass) = cone::mass(g) {
        return Some(mass);
    }
    let dir = g.faces.iter().find_map(|f| match &f.surf {
        Surface::Cyl(ax, _) => Some(ax.z),
        Surface::Extrusion(_, d) => Some(unit(*d)),
        _ => None,
    })?;
    let origin = g.verts.first()?.p;
    let (mut area, mut volume, mut moment) = (0., 0., [0.; 3]);
    for (i, f) in g.faces.iter().enumerate() {
        let (a, p) = properties(g, i)?;
        area += a;
        match &f.surf {
            Surface::Plane(ax) if dot(ax.z, dir).abs() < 1e-12 => {}
            Surface::Plane(ax) if len(cross(ax.z, dir)) < 1e-12 => {
                let q = sub(p, origin);
                let h = dot(q, dir);
                let dv = h * a * dot(ax.z, dir) * if f.rev { -1. } else { 1. };
                volume += dv;
                moment = madd(moment, madd(q, dir, -0.5 * h), dv);
            }
            Surface::Cyl(ax, _) if len(cross(ax.z, dir)) < 1e-12 => {}
            Surface::Extrusion(_, d) if len(cross(unit(*d), dir)) < 1e-12 => {}
            _ => return None,
        }
    }
    if !(volume > 1e-12 && area.is_finite() && volume.is_finite()) {
        return None;
    }
    Some((volume, area, madd(origin, moment, 1. / volume)))
}

pub fn face(g: &GBrep, f: usize, out: &mut Vec<f64>) -> Result<(), String> {
    let face = &g.faces[f];
    let (normal, radius) = match &face.surf {
        Surface::Plane(a) => (mul(a.z, if face.rev { -1. } else { 1. }), 0.),
        Surface::Cyl(_, r) => ([0.; 3], *r),
        _ => ([0.; 3], 0.),
    };
    let (area, centre) = properties(g, f).ok_or("unsupported surface measurement")?;
    out.extend([0.0, surface_kind(&face.surf), area, radius]);
    push3(out, centre);
    push3(out, normal);
    Ok(())
}

pub fn edge(g: &GBrep, id: usize, out: &mut Vec<f64>) -> Result<(), String> {
    let e = &g.edges[id];
    let (kind, radius, centre) = match &e.curve {
        Some(Curve::Line { .. }) => (0.0, 0.0, [0.0; 3]),
        Some(Curve::Circle { ax, r }) => (1.0, *r, ax.o),
        _ => return Err("unsupported edge measurement".into()),
    };
    let length = (e.t1 - e.t0).abs() * if kind == 0.0 { 1.0 } else { radius };
    out.extend([1.0, kind, length, radius, (e.v0 == e.v1) as u8 as f64]);
    for p in [g.verts[e.v0].p, g.verts[e.v1].p, centre] {
        push3(out, p);
    }
    Ok(())
}

fn block(g: &GBrep) -> Option<(P3, P3)> {
    if g.verts.len() != 8
        || g.edges.len() != 12
        || g.faces.len() != 6
        || !g
            .edges
            .iter()
            .all(|e| matches!(e.curve, Some(Curve::Line { .. })))
    {
        return None;
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut sides = 0u8;
    for face in &g.faces {
        let Surface::Plane(a) = &face.surf else {
            return None;
        };
        let k = (0..3).find(|&k| {
            a.z[k].abs() > 1.0 - 1e-14 && (0..3).all(|j| j == k || a.z[j].abs() < 1e-14)
        })?;
        let upper = (a.z[k] > 0.0) != face.rev;
        if upper {
            hi[k] = a.o[k]
        } else {
            lo[k] = a.o[k]
        }
        sides |= 1 << (k * 2 + upper as usize);
    }
    (sides == 63 && (0..3).all(|k| hi[k] > lo[k])).then_some((lo, hi))
}

fn tube(g: &GBrep) -> Option<(Wall, f64)> {
    let mut walls = Vec::new();
    for (i, f) in g.faces.iter().enumerate() {
        if !matches!(f.surf, Surface::Plane(_)) {
            walls.push(wall(g, i)?);
        }
    }
    if g.faces.len() != walls.len() + 2 || !(1..=2).contains(&walls.len()) {
        return None;
    }
    walls.sort_by_key(|w| w.inward);
    let outer = walls.remove(0);
    if outer.inward {
        return None;
    }
    let mut bore = 0.0;
    if let Some(inner) = walls.first() {
        if !inner.inward
            || inner.radius >= outer.radius
            || dist(inner.origin, outer.origin) > 1e-9
            || dist(inner.axis, outer.axis) > 1e-12
            || (inner.height - outer.height).abs() > 1e-9
        {
            return None;
        }
        bore = inner.radius;
    }
    Some((outer, bore))
}

pub fn contact(a: &GBrep, b: &GBrep, tol: f64) -> Result<f64, String> {
    let bad = "cannot determine contact for these bodies";
    if [a, b]
        .iter()
        .any(|g| g.solids.len() != 1 || g.shells.len() != 1)
    {
        return Err(bad.into());
    }
    let (gap, volume) = if let (Some((p, q)), Some((r, s))) = (block(a), block(b)) {
        let d: P3 = std::array::from_fn(|k| q[k].min(s[k]) - p[k].max(r[k]));
        (
            len(d.map(|x| x.min(0.0))),
            d.iter().map(|x| x.max(0.0)).product(),
        )
    } else {
        let (x, ri) = tube(a).ok_or(bad)?;
        let (y, rj) = tube(b).ok_or(bad)?;
        let v = sub(y.origin, x.origin);
        if dist(x.axis, y.axis) > 1e-12 || len(cross(v, x.axis)) > 1e-9 {
            return Err(bad.into());
        }
        let z = dot(v, x.axis);
        let dz = x.height.min(z + y.height) - z.max(0.0);
        let (r, t) = (x.radius.min(y.radius), ri.max(rj));
        (
            (t - r).max(0.0).hypot((-dz).max(0.0)),
            PI * (r * r - t * t).max(0.0) * dz.max(0.0),
        )
    };
    Ok(if gap > tol {
        0.0
    } else if volume > tol {
        2.0
    } else {
        1.0
    })
}

fn bounds(g: &GBrep) -> Option<(P3, P3)> {
    if let Some(b) = block(g) {
        return Some(b);
    }
    let (w, _) = tube(g)?;
    let end = madd(w.origin, w.axis, w.height);
    let extent: P3 = w.axis.map(|v| w.radius * (1. - v * v).max(0.).sqrt());
    Some((
        std::array::from_fn(|k| w.origin[k].min(end[k]) - extent[k]),
        std::array::from_fn(|k| w.origin[k].max(end[k]) + extent[k]),
    ))
}

pub(super) fn nearby(i: &mut super::In, out: &mut Vec<f64>) -> Result<(), String> {
    let (g, serial) = super::body(i.num()?)?;
    let (near, target) = super::body(i.num()?)?;
    let (limit, tol) = (i.count()?, i.num()?);
    if serial == target && g.solids.len() == 1 {
        return Ok(());
    }
    let bad = "cannot bound this solid for contact";
    if g.solids.iter().any(|s| s.len() != 1) || near.shells.len() != 1 || near.solids.len() != 1 {
        return Err(bad.into());
    }
    let (lo, hi) = bounds(&near).ok_or(bad)?;
    let mut close = Vec::new();
    for faces in super::solid_faces(&g) {
        let part = super::subset(&g, &faces);
        let (p, q) = bounds(&part).ok_or(bad)?;
        if (0..3).all(|k| p[k] <= hi[k] + tol && q[k] >= lo[k] - tol) {
            if close.len() >= limit {
                out.push(-1.);
                return Ok(());
            }
            close.push((*faces.first().ok_or(bad)?, part));
        }
    }
    for (first, part) in close {
        let kind = contact(&part, &near, tol)?;
        if kind != 0. {
            out.extend([serial as f64 * super::SPAN + first as f64, kind]);
        }
    }
    Ok(())
}
/// A single closed face has only seams and poles. Reject free boundaries
/// so a trimmed patch never gets the mass of its supporting surface.
pub(super) fn round_solid(g: &GBrep) -> Option<(f64, f64, P3, P3)> {
    let [face] = g.faces.as_slice() else {
        return None;
    };
    if face.rev || g.solids.len() != 1 || g.shells.len() != 1 {
        return None;
    }
    let [w] = face.wires.as_slice() else {
        return None;
    };
    if w.len() != 4
        || w.iter()
            .any(|&(e, fw)| g.edges[e].curve.is_some() && !w.contains(&(e, !fw)))
    {
        return None;
    }
    match &face.surf {
        Surface::Sphere(a, r) if *r > 0. => {
            Some((4. * PI * r * r * r / 3., 4. * PI * r * r, a.o, [*r; 3]))
        }
        Surface::Torus(a, b, r) if b > r && *r > 0. => {
            let d = std::array::from_fn(|j| r + b * a.x[j].hypot(a.y[j]));
            Some((2. * PI * PI * b * r * r, 4. * PI * PI * b * r, a.o, d))
        }
        _ => None,
    }
}
