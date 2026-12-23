use super::*;
use bzk::gplane::{Change, edit};

pub fn run(op: u32, i: &mut In, out: &mut Vec<f64>) -> Result<(), String> {
    let target = i.num()?;
    let (g, serial) = body(target)?;
    let mut ids = Vec::new();
    for _ in 0..i.count()? {
        let Item::Face(_, s, f) = get(i.num()?)? else {
            return Err("expected a face".into());
        };
        let f = local_pick(target, serial, s, f, false)?;
        if ids.contains(&f) {
            return Err("expected distinct faces on this solid".into());
        }
        ids.push(f);
    }
    let change = match op {
        33 => Change::Offset(i.num()?),
        34 => Change::Translate(i.p3()?),
        35 => {
            let angle = i.num()?;
            let z = transform::axis(i.p3()?)?;
            let h = g
                .verts
                .iter()
                .map(|v| dot(v.p, z))
                .fold(f64::INFINITY, f64::min);
            Change::Draft(z, h, angle)
        }
        _ => return close_bore(&g, serial, &ids, out),
    };
    let result = edit(&g, &ids, change)?;
    if op == 35 {
        out.push(new_body(result).0)
    } else {
        with_history_in_order(out, &g, serial, result)
    }
    Ok(())
}

/// Removing the complete inner wall of a straight extrusion closes
/// exactly two inner loops. A pocket or a step needs different healing.
fn close_bore(g: &GBrep, serial: u64, ids: &[usize], out: &mut Vec<f64>) -> Result<(), String> {
    let bad = "expected one complete through hole";
    let &[f] = ids else { return Err(bad.into()) };
    if !g.faces[f].rev {
        return Err(bad.into());
    }
    let mut trimmed = g.clone();
    for (cap, j) in cap_wires(g, f)? {
        trimmed.faces[cap].wires.remove(j);
    }
    let keep: Vec<_> = (0..g.faces.len()).filter(|&j| j != f).collect();
    let result = subset(&trimmed, &keep);
    single_history(
        out,
        result,
        serial,
        g.faces.len(),
        keep.into_iter().map(Some).collect(),
    )
}

/// Only the two circular boundaries and their shared seam move. The
/// adjacent caps must remain planes with the same nested loops.
pub(super) fn resize(i: &mut In, out: &mut Vec<f64>) -> Result<(), String> {
    let target = i.num()?;
    let (g, serial) = body(target)?;
    let Item::Face(_, s, f) = get(i.num()?)? else {
        return Err("expected a face".into());
    };
    let r = i.num()?;
    let bad = "expected a complete cylindrical wall on a straight extrusion";
    let f = local_pick(target, serial, s, f, false)?;
    if !r.is_finite() || r <= 1e-7 {
        return Err(bad.into());
    }
    let Surface::Cyl(ax, old) = g.faces[f].surf else {
        return Err(bad.into());
    };
    let wire = &g.faces[f].wires[0];
    for (cap, j) in cap_wires(&g, f)? {
        let face = &g.faces[cap];
        for (k, w) in face.wires.iter().enumerate() {
            if k == j {
                continue;
            }
            for &(id, _) in w {
                let edge = &g.edges[id];
                let radial = |p: P3| {
                    let v = sub(p, ax.o);
                    madd(v, ax.z, -dot(v, ax.z))
                };
                let (lo, hi) = match edge.curve {
                    Some(Curve::Circle { ax: a, r: b }) => {
                        let d = len(radial(a.o));
                        ((d - b).abs(), d + b)
                    }
                    Some(Curve::Line { .. }) => {
                        let p = radial(g.verts[edge.v0].p);
                        let q = radial(g.verts[edge.v1].p);
                        let d = sub(q, p);
                        let t = (-dot(p, d) / dot(d, d)).clamp(0., 1.);
                        (len(madd(p, d, t)), len(p).max(len(q)))
                    }
                    _ => return Err(bad.into()),
                };
                let tol = edge.tol.max(1e-7);
                if !(old.max(r) + tol < lo || old.min(r) - tol > hi) {
                    return Err("another boundary reaches this radius".into());
                }
            }
        }
    }
    let mut result = (*g).clone();
    result.faces[f].surf = Surface::Cyl(ax, r);
    let seam = wire
        .iter()
        .find(|u| matches!(g.edges[u.0].curve, Some(Curve::Line { .. })))
        .ok_or(bad)?
        .0;
    let rise = &g.edges[seam];
    let delta = sub(g.verts[rise.v0].p, ax.o);
    let shift = mul(unit(madd(delta, ax.z, -dot(delta, ax.z))), r - old);
    for v in [rise.v0, rise.v1] {
        result.verts[v].p = add(g.verts[v].p, shift)
    }
    for &(e, _) in wire {
        let edge = &mut result.edges[e];
        edge.pcs.retain(|pc| pc.0 == f);
        edge.curve = Some(match g.edges[e].curve {
            Some(Curve::Circle { ax, .. }) => Curve::Circle { ax, r },
            Some(Curve::Line { p, d }) => Curve::Line {
                p: add(p, shift),
                d,
            },
            _ => return Err(bad.into()),
        });
    }
    result.fix_tolerances();
    if [rise.v0, rise.v1]
        .iter()
        .any(|&v| result.verts[v].tol > g.verts[v].tol.max(1e-6) * 2.)
    {
        return Err(bad.into());
    }
    with_history_in_order(out, &g, serial, result);
    Ok(())
}

/// Match both end circles to the cap loops they bound.
fn cap_wires(g: &GBrep, f: usize) -> Result<[(usize, usize); 2], String> {
    let bad = "expected two planar caps on a straight extrusion";
    if g.shells.len() != 1 || g.solids.len() != 1 || measure::wall(g, f).is_none() {
        return Err(bad.into());
    }
    let Surface::Cyl(ax, _) = g.faces[f].surf else {
        return Err(bad.into());
    };
    let wire = &g.faces[f].wires[0];
    let mut caps = Vec::new();
    for (i, face) in g.faces.iter().enumerate() {
        match &face.surf {
            Surface::Cyl(a, _) if len(cross(ax.z, a.z)) < 1e-12 => continue,
            Surface::Plane(a) if dot(ax.z, a.z).abs() < 1e-12 => continue,
            Surface::Plane(a) if len(cross(ax.z, a.z)) < 1e-12 => {}
            _ => return Err(bad.into()),
        }
        let j = face
            .wires
            .iter()
            .position(|w| w.len() == 1 && wire.iter().any(|u| u.0 == w[0].0))
            .ok_or(bad)?;
        if (j > 0) != g.faces[f].rev {
            return Err(bad.into());
        }
        caps.push((i, j));
    }
    caps.try_into().map_err(|_| bad.into())
}

/// Resolve picks by topology. Endpoints suffice for all extrema on straight edges.
pub fn picked_planes(i: &mut In, out: &mut Vec<f64>) -> Result<(), String> {
    let (g, serial) = body(i.num()?)?;
    let mut faces = vec![false; g.faces.len()];
    let mut edges = vec![false; g.edges.len()];
    let mut vertices = vec![false; g.verts.len()];
    for _ in 0..i.count()? {
        match get(i.num()?)? {
            Item::Face(_, s, f) if s == serial => faces[f] = true,
            Item::Edge(_, s, e) if s == serial => edges[e] = true,
            Item::Vertex(_, s, v) if s == serial => vertices[v] = true,
            _ => return Err("expected parts of this solid".into()),
        }
    }
    for (id, face) in g.faces.iter().enumerate() {
        let Surface::Plane(ax) = &face.surf else {
            return Err("expected planar walls".into());
        };
        let mut outline = Vec::new();
        let mut picked = Vec::new();
        for &(e, fw) in face.wires.iter().flatten() {
            let edge = &g.edges[e];
            let v = if fw { edge.v0 } else { edge.v1 };
            outline.push(g.verts[v].p);
            if edges[e] {
                picked.extend([g.verts[edge.v0].p, g.verts[edge.v1].p]);
            } else if vertices[v] {
                picked.push(g.verts[v].p);
            }
        }
        if !faces[id] && picked.is_empty() {
            continue;
        }
        if faces[id] {
            picked.clear();
        }
        out.push(id as f64);
        push3(out, if face.rev { mul(ax.z, -1.) } else { ax.z });
        for points in [outline, picked] {
            out.push(points.len() as f64);
            for p in points {
                push3(out, p);
            }
        }
    }
    Ok(())
}

pub fn move_planes(i: &mut In, out: &mut Vec<f64>) -> Result<(), String> {
    let (g, serial) = body(i.num()?)?;
    let mut ids = Vec::new();
    let mut planes = Vec::new();
    let count = i.count()?;
    if count == 0 {
        let result = twist(&g, i.count()?, [i.p3()?, i.p3()?], [i.p3()?, i.p3()?])?;
        with_history_in_order(out, &g, serial, result);
        return Ok(());
    }
    for _ in 0..count {
        ids.push(i.count()?);
        planes.push((i.p3()?, i.p3()?));
    }
    let result = edit(&g, &ids, Change::Planes(planes))?;
    with_history_in_order(out, &g, serial, result);
    Ok(())
}

/// Intersect the rotated line with the two end walls. The opposite edge
/// stays fixed, so the four resulting corners define a bilinear patch.
fn twist(g: &GBrep, id: usize, far: [P3; 2], line: [P3; 2]) -> Result<GBrep, String> {
    let bad = "expected a turn in the plane opposite a fixed edge";
    let face = g.faces.get(id).ok_or(bad)?;
    let Surface::Plane(ax) = &face.surf else {
        return Err(bad.into());
    };
    let [wire] = face.wires.as_slice() else {
        return Err(bad.into());
    };
    if wire.len() != 4 {
        return Err(bad.into());
    }
    let mut vs = Vec::new();
    for &(e, fw) in wire {
        let edge = &g.edges[e];
        vs.push(if fw { edge.v0 } else { edge.v1 });
    }
    let start = vs
        .iter()
        .position(|&v| far.iter().any(|&p| dist(p, g.verts[v].p) < 1e-8))
        .ok_or(bad)?;
    vs.rotate_left(start);
    if far.iter().any(|&p| dist(p, g.verts[vs[3]].p) < 1e-8) {
        vs.rotate_right(1)
    }
    let old = |j: usize| g.verts[vs[j]].p;
    if !far
        .iter()
        .all(|&p| dist(p, old(0)).min(dist(p, old(1))) < 1e-8)
    {
        return Err(bad.into());
    }
    let along = transform::axis(sub(far[1], far[0]))?;
    let turned = transform::axis(sub(line[1], line[0]))?;
    let normal = if face.rev { mul(ax.z, -1.) } else { ax.z };
    let up = cross(normal, along);
    if dot(along, turned) < 1e-6
        || dot(up, turned).abs() > 1e-9
        || [old(3), line[0], line[1]]
            .iter()
            .any(|&p| dot(up, sub(p, old(2))).abs() > 1e-7)
    {
        return Err(bad.into());
    }
    let target = unit(cross(turned, up));
    let mut result = edit(g, &[id], Change::Planes(vec![(line[0], target)]))?;
    for &v in &vs[..2] {
        result.verts[v].p = g.verts[v].p;
    }
    for &v in &vs[2..] {
        if len(cross(sub(result.verts[v].p, line[0]), turned)) > 1e-7 {
            return Err(bad.into());
        }
    }
    for &(e, _) in wire {
        let edge = &mut result.edges[e];
        let p = result.verts[edge.v0].p;
        let q = result.verts[edge.v1].p;
        edge.t1 = dist(q, p);
        let uv = |v| {
            vs.iter()
                .position(|&i| i == v)
                .map(|j| [[0., 0.], [1., 0.], [1., 1.], [0., 1.]][j])
                .ok_or(bad)
        };
        let o = uv(edge.v0)?;
        let end = uv(edge.v1)?;
        let d = [(end[0] - o[0]) / edge.t1, (end[1] - o[1]) / edge.t1];
        edge.pcs.push((id, PCurve::Line { o, d }, None));
        edge.curve = Some(Curve::Line {
            p,
            d: transform::axis(sub(q, p))?,
        });
    }
    let pt = |j: usize| result.verts[vs[j]].p;
    for j in 0..4 {
        if dot(
            normal,
            cross(sub(pt((j + 1) % 4), pt(j)), sub(pt((j + 3) % 4), pt(j))),
        ) <= 1e-10
        {
            return Err(bad.into());
        }
    }
    let pw = [0, 3, 1, 2]
        .into_iter()
        .map(|j| {
            let [x, y, z] = pt(j);
            [x, y, z, 1.]
        })
        .collect();
    let k = Knots::from_mults(1, &[0., 1.], &[2, 2]);
    result.faces[id].surf = Surface::Nurbs(Box::new(NurbsS::new(k.clone(), k, pw, false, 1e-8)));
    result.faces[id].rev = false;
    Ok(result)
}

/// On a convex polyhedron the line between the two setbacks sweeps
/// one cutting plane. Only the two picked endpoints may be outside it.
pub fn bevel(
    g: &GBrep,
    edges: &[usize],
    first: f64,
    second: f64,
) -> Result<(GBrep, Vec<Option<usize>>), String> {
    let bad = "expected a single straight convex edge and two positive setbacks";
    let &[id] = edges else { return Err(bad.into()) };
    if !(first > 1e-7 && second > 1e-7)
        || g.shells.len() != 1
        || g.solids.len() != 1
        || g.edges
            .iter()
            .any(|e| !matches!(e.curve, Some(Curve::Line { .. })))
    {
        return Err(bad.into());
    }
    let edge = &g.edges[id];
    let origin = g.verts[edge.v0].p;
    let along = transform::axis(sub(g.verts[edge.v1].p, origin))?;
    let mut inward = Vec::new();
    for face in &g.faces {
        let Surface::Plane(ax) = &face.surf else {
            return Err(bad.into());
        };
        let [wire] = face.wires.as_slice() else {
            return Err(bad.into());
        };
        let normal = if face.rev { mul(ax.z, -1.) } else { ax.z };
        if g.verts.iter().any(|v| dot(sub(v.p, ax.o), normal) > 1e-7) {
            return Err(bad.into());
        }
        for &(e, fw) in wire {
            if e == id {
                inward.push(cross(ax.z, if fw { along } else { mul(along, -1.) }))
            }
        }
    }
    let &[u, v] = inward.as_slice() else {
        return Err(bad.into());
    };
    let p = madd(origin, u, first);
    let q = madd(origin, v, second);
    let mut n = transform::axis(cross(along, sub(q, p)))?;
    if dot(n, sub(origin, p)) < 0. {
        n = mul(n, -1.)
    }
    for (j, vert) in g.verts.iter().enumerate() {
        let h = dot(n, sub(vert.p, p));
        if if j == edge.v0 || j == edge.v1 {
            h <= 1e-7
        } else {
            h >= -1e-7
        } {
            return Err("setbacks do not fit on this edge".into());
        }
    }
    let (a, b, mut parents) = bzk::gsplit::split_with_origins(g, p, n)?;
    if a.solids.len() != 1 || b.solids.len() != 1 || a.faces.len() != g.faces.len() + 1 {
        return Err(bad.into());
    }
    parents.truncate(a.faces.len());
    Ok((a, parents))
}
