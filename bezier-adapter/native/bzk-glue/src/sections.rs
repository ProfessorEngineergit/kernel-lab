use super::*;
use extrude::Seg;

fn circle(i: &mut In) -> Result<(Ax, f64), String> {
    let (o, n, x, _, loops) = read_profile(i)?;
    let bad = "expected a single circular section";
    let [path] = loops.as_slice() else {
        return Err(bad.into());
    };
    let [Seg::Circle { c, r }] = path.as_slice() else {
        return Err(bad.into());
    };
    if !r.is_finite() || *r <= 1e-7 {
        return Err(bad.into());
    }
    let mut frame = transform::profile_frame(o, n, x)?;
    frame.o = madd(madd(o, frame.x, c[0]), frame.y, c[1]);
    Ok((frame, *r))
}

pub(super) fn taper(i: &mut In) -> Result<GBrep, String> {
    let (o, n, x, distance, loops) = read_profile(i)?;
    let angle = i.num()?.to_radians();
    let height = distance.abs();
    if !o.iter().all(|v| v.is_finite())
        || !height.is_finite() || height <= 1e-7 || !angle.is_finite()
        || angle.abs() >= std::f64::consts::FRAC_PI_2
    {
        return Err("invalid taper or height".into());
    }
    extrude::draft(transform::profile_frame(o, n, x)?, distance, angle, loops)
}

/// Two coaxial circles generate a frustum. The second parameter on
/// the cone is distance along the generator, not the axial height.
pub(super) fn loft(i: &mut In) -> Result<GBrep, String> {
    let (a, r) = circle(i)?;
    let (b, s) = circle(i)?;
    let d = sub(b.o, a.o);
    let h = len(d);
    if h <= 1e-7
        || len(cross(d, a.z)) > 1e-9
        || len(cross(d, b.z)) > 1e-9
        || len(sub(a.x, b.x)) > 1e-12
    {
        return Err("expected coaxial sections with matching seams".into());
    }
    let z = transform::axis(d)?;
    frustum(Ax::new(a.o, z, Some(a.x)), h, r, s)
}

pub(super) fn frustum(ax: Ax, h: f64, r: f64, s: f64) -> Result<GBrep, String> {
    let mut g = bzk::gprim::cylinder_brep(ax.o, ax.z, ax.x, r, h);
    if r == s {
        return Ok(g);
    }
    let top = madd(ax.o, ax.z, h);
    let slant = h.hypot(s - r);
    g.faces[0].surf = Surface::Cone(ax, r, (s - r).atan2(h));
    g.verts[1].p = madd(top, ax.x, s);
    if s == 0. {
        // Keep the parameter edge at the apex but no zero-area disk.
        g.edges[1].curve = None;
        g.faces.pop();
        g.shells[0].pop();
    } else {
        g.edges[1].curve = Some(Curve::Circle {
            ax: Ax { o: top, ..ax },
            r: s,
        });
    }
    g.edges[1].pcs[0].1 = PCurve::Line {
        o: [0., slant],
        d: [1., 0.],
    };
    let p = g.verts[0].p;
    g.edges[2].curve = Some(Curve::Line {
        p,
        d: unit(sub(g.verts[1].p, p)),
    });
    g.edges[2].t1 = slant;
    Ok(g)
}

pub(super) fn sweep(i: &mut In) -> Result<GBrep, String> {
    let (o, n, x, _, loops) = read_profile(i)?;
    let (base, axis, along, _, paths) = read_profile(i)?;
    let bad = "expected a straight spine normal to the section";
    let [path] = paths.as_slice() else {
        return Err(bad.into());
    };
    let Some(Seg::Line { a: first, .. }) = path.first() else {
        return Err(bad.into());
    };
    let frame = transform::profile_frame(base, axis, along)?;
    let offset = |uv: P2| add(mul(frame.x, uv[0]), mul(frame.y, uv[1]));
    let normal = transform::axis(n)?;
    let start = dot(add(sub(base, o), offset(*first)), normal);
    if loops.len() != 1 || !start.is_finite() || start.abs() > 1e-9 {
        return Err(bad.into());
    }

    // A straight chain has one signed extrusion height. Check every
    // joint against the original axis so small bends cannot accumulate.
    let mut previous = *first;
    let mut height = 0.;
    for segment in path {
        let Seg::Line { a, b } = segment else { return Err(bad.into()) };
        let gap = (a[0] - previous[0]).hypot(a[1] - previous[1]);
        let delta = offset([b[0] - first[0], b[1] - first[1]]);
        let next = dot(delta, normal);
        let step = next - height;
        if gap > 1e-9 || !next.is_finite() || len(cross(delta, normal)) > 1e-9
            || step.abs() <= 1e-9 || (height != 0. && step.signum() != height.signum())
        {
            return Err(bad.into());
        }
        height = next;
        previous = *b;
    }
    extrude::extrude(o, n, x, height, loops)
}

pub(super) fn outlines(g: &GBrep, out: &mut Vec<f64>) -> Result<(), String> {
    for face in &g.faces {
        let Surface::Plane(ax) = &face.surf else {
            continue;
        };
        let mut loops = Vec::new();
        for wire in &face.wires {
            let mut points = Vec::new();
            for &(edge, forward) in wire {
                let e = &g.edges[edge];
                let Some(curve) = &e.curve else {
                    return Err("missing outline curve".into());
                };
                let n = if matches!(curve, Curve::Line { .. }) {
                    1
                } else {
                    24
                };
                let (a, b) = if forward { (e.t0, e.t1) } else { (e.t1, e.t0) };
                for k in 0..n {
                    points.push(curve.at(a + (b - a) * k as f64 / n as f64))
                }
            }
            if points.len() < 3 {
                return Err("incomplete outline".into());
            }
            loops.push(points)
        }
        push3(out, ax.o);
        push3(out, if face.rev { mul(ax.z, -1.) } else { ax.z });
        out.push(loops.len() as f64);
        for points in loops {
            out.push(points.len() as f64);
            for p in points {
                push3(out, p)
            }
        }
    }
    Ok(())
}

pub(super) fn section(g: &GBrep, o: P3, n: P3, out: &mut Vec<f64>) -> Result<(), String> {
    let (below, _, parents) = bzk::gsplit::split_with_origins(g, o, transform::axis(n)?)?;
    // Each new cap appears on both sides. Take only the one below the plane.
    for (face, parent) in below.faces.iter().zip(parents) {
        if parent.is_some() {
            continue;
        }
        for &(id, _) in face.wires.iter().flatten() {
            let line = mesh::polyline(&below, id, 0.01, 0.1)?;
            if line.len() < 2 {
                return Err("missing section curve".into());
            }
            out.push((line.len() * 3) as f64);
            for p in line {
                push3(out, p)
            }
        }
    }
    if out.is_empty() {
        return Err("no transverse cut".into());
    }
    Ok(())
}

pub(super) fn band(g: &GBrep, f: usize, width: f64, d: f64) -> Result<GBrep, String> {
    let bad = "expected a flat rim with one circular opening";
    let face = &g.faces[f];
    let Surface::Plane(a) = face.surf else {
        return Err(bad.into());
    };
    let [outer, hole] = face.wires.as_slice() else {
        return Err(bad.into());
    };
    let &[(id, _)] = hole.as_slice() else {
        return Err(bad.into());
    };
    let e = &g.edges[id];
    let Some(Curve::Circle { ax, r }) = e.curve else {
        return Err(bad.into());
    };
    if e.v0 != e.v1
        || (e.t1 - e.t0 - std::f64::consts::TAU).abs() > 1e-10
        || !width.is_finite()
        || width <= 1e-7
        || !d.is_finite()
        || len(cross(ax.z, a.z)) > 1e-12
        || dot(sub(a.o, ax.o), a.z).abs() > 1e-7
    {
        return Err(bad.into());
    }
    for &(id, _) in outer {
        let edge = &g.edges[id];
        let free = match edge.curve {
            Some(Curve::Circle { ax: b, r: s }) => s - dist(b.o, ax.o),
            Some(Curve::Line { .. }) => {
                let p = g.verts[edge.v0].p;
                let delta = sub(g.verts[edge.v1].p, p);
                let t = (dot(sub(ax.o, p), delta) / dot(delta, delta)).clamp(0., 1.);
                dist(madd(p, delta, t), ax.o)
            }
            _ => return Err(bad.into()),
        };
        if !(r + width + edge.tol < free) {
            return Err("band would reach the outer wall".into());
        }
    }
    let loops = [r + width, r]
        .into_iter()
        .map(|r| vec![Seg::Circle { c: [0., 0.], r }])
        .collect();
    extrude::extrude(
        ax.o,
        if face.rev { mul(a.z, -1.) } else { a.z },
        ax.x,
        d,
        loops,
    )
}

/// On a convex polyhedron an entire edge is visible if either adjacent
/// face points towards the viewer. Reject bodies needing partial occlusion.
pub(super) fn project(g: &GBrep, view: P3, out: &mut Vec<f64>) -> Result<(), String> {
    let bad = "expected a single convex polyhedron";
    if g.solids.len() != 1
        || g.shells.len() != 1
        || g.edges
            .iter()
            .any(|e| !matches!(e.curve, Some(Curve::Line { .. })))
    {
        return Err(bad.into());
    }
    let mut front = Vec::new();
    for face in &g.faces {
        let Surface::Plane(a) = face.surf else {
            return Err(bad.into());
        };
        let n = if face.rev { mul(a.z, -1.) } else { a.z };
        if face.wires.len() != 1 || g.verts.iter().any(|v| dot(sub(v.p, a.o), n) > 1e-8) {
            return Err(bad.into());
        }
        front.push(dot(n, view) > 1e-12)
    }
    out.push(g.verts.len() as f64);
    for v in &g.verts {
        push3(out, v.p)
    }
    for (edge, faces) in g.edges.iter().zip(mesh::edge_faces(g)) {
        let &[a, b] = faces.as_slice() else {
            return Err(bad.into());
        };
        if a == b {
            return Err(bad.into());
        }
        let d = sub(g.verts[edge.v1].p, g.verts[edge.v0].p);
        if len(cross(d, view)) > 1e-10 {
            out.extend([
                edge.v0 as f64,
                edge.v1 as f64,
                (front[a] || front[b]) as u8 as f64,
            ])
        }
    }
    Ok(())
}

pub(super) fn horizontal(g: &GBrep, fraction: f64, out: &mut Vec<f64>) -> Result<(), String> {
    if !(fraction > 0. && fraction < 1.) {
        return Err("expected an interior fraction".into());
    }
    // Vertex heights bound a polyhedron and vertical cylindrical extrusions.
    for f in &g.faces {
        match f.surf {
            Surface::Plane(_) => {}
            Surface::Cyl(ax, _) if ax.z[0].hypot(ax.z[1]) < 1e-12 => {}
            _ => return Err("unknown height range".into()),
        }
    }
    for e in &g.edges {
        match e.curve {
            Some(Curve::Line { .. }) => {}
            Some(Curve::Circle { ax, .. }) if ax.z[0].hypot(ax.z[1]) < 1e-12 => {}
            _ => return Err("unknown edge height range".into()),
        }
    }
    let (lo, hi) = bzk::gprim::bbox(g);
    section(
        g,
        [0., 0., lo[2] + fraction * (hi[2] - lo[2])],
        [0., 0., 1.],
        out,
    )
}
