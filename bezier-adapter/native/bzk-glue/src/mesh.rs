//! Display data from a general B-rep: triangles with a face index and normals each, and the edges
//! as polylines.

use bzk::gbrep::*;
use bzk::geom::*;
use std::collections::HashMap;
use std::f64::consts::TAU;

pub struct Display {
    pub pos: Vec<P3>,
    pub nrm: Vec<P3>,
    pub idx: Vec<u32>,
    pub face: Vec<u32>,
}

pub fn triangles(g: &GBrep, lin: f64, ang: f64) -> Result<Display, String> {
    let m = bzk::tess::tessellate_labeled(g, lin, ang, f64::INFINITY, None)?;
    display_buffers(g, m)
}

/// What can be drawn: a face that no triangulation is found for is left out, so that it does not
/// hide the others.
fn render(g: &GBrep, lin: f64, ang: f64) -> Result<Display, String> {
    let (m, left) = bzk::tess::tessellate_drawable(g, lin, ang)?;
    if !left.is_empty() {
        eprintln!("mesh: faces not drawn: {left:?}");
    }
    if left.len() == g.faces.len() && !left.is_empty() {
        return Err("tessellate: no face can be drawn".into());
    }
    display_buffers(g, m)
}

/// One part of an assembly. Where its mesh fails as a whole, its faces one by one.
fn render_part(g: &GBrep, lin: f64, ang: f64) -> Display {
    if let Ok(d) = render(g, lin, ang) {
        return d;
    }
    let mut all = Display { pos: vec![], nrm: vec![], idx: vec![], face: vec![] };
    for f in 0..g.faces.len() {
        match render(&part(g, &[f]), lin, ang) {
            Ok(d) => {
                let start = all.pos.len() as u32;
                all.idx.extend(d.idx.into_iter().map(|v| v + start));
                all.pos.extend(d.pos);
                all.nrm.extend(d.nrm);
                all.face.extend(d.face.iter().map(|_| f as u32));
            }
            Err(e) => eprintln!("mesh: a face is not drawn: {e}"),
        }
    }
    all
}

fn display_buffers(g: &GBrep, m: bzk::tess::Mesh) -> Result<Display, String> {
    let mut d = Display { pos: Vec::new(), nrm: Vec::new(), idx: Vec::new(), face: m.tri_face };
    // A vertex per mesh point and face, so each face keeps its own normal at a sharp edge.
    // Triangles arrive in face order. Only the most recent face for a
    // mesh point can reuse its normal.
    let mut seen = vec![(u32::MAX, 0); m.pos.len()];
    // How long the face's normals are: what is nothing to them is no normal.
    let mut long = (u32::MAX, 0.0);
    for (t, &fi) in d.face.iter().enumerate() {
        let face = &g.faces[fi as usize];
        let sign = if face.rev { -1.0 } else { 1.0 };
        let mut corner = [0u32; 3];
        for k in 0..3 {
            let v = m.idx[3 * t + k];
            let slot = &mut seen[v as usize];
            if slot.0 != fi {
                let uv = m.tri_uv[t][k];
                let n = face.surf.normal(uv[0], uv[1]);
                // At a pole the surface has none: there each triangle brings that of its middle.
                if long.0 != fi || len(n) < 1e-6 * long.1 {
                    let q = [0, 1].map(|i| m.tri_uv[t].iter().map(|p| p[i]).sum::<f64>() / 3.0);
                    let middle = face.surf.normal(q[0], q[1]);
                    long = (fi, len(middle));
                    if len(n) < 1e-6 * long.1 {
                        d.pos.push(m.pos[v as usize]);
                        d.nrm.push(mul(middle, sign));
                        corner[k] = (d.pos.len() - 1) as u32;
                        continue;
                    }
                }
                d.pos.push(m.pos[v as usize]);
                d.nrm.push(mul(n, sign));
                *slot = (fi, (d.pos.len() - 1) as u32);
            }
            corner[k] = slot.1;
        }
        // (The mesh is wound counter-clockwise seen from outside already.)
        d.idx.extend_from_slice(&corner);
    }
    Ok(d)
}

/// An edge worth drawing and picking: it has a curve and two different faces (not a seam).
pub fn sharp(g: &GBrep, around: &[Vec<usize>], e: usize) -> bool {
    g.edges[e].curve.is_some() && !(around[e].len() == 2 && around[e][0] == around[e][1])
}

pub fn polyline(g: &GBrep, e: usize, lin: f64, ang: f64) -> Result<Vec<P3>, String> {
    let edge = &g.edges[e];
    let Some(c) = edge.curve.as_ref() else { return Ok(Vec::new()) };
    let mut points = curve_points(edge, c, lin * bzk::tess::DISPLAY_FINER, ang * bzk::tess::DISPLAY_FINER)?;
    // It ends where the mesh does, in the corners.
    let n = points.len();
    if n > 1 {
        points[0] = g.verts[edge.v0].p;
        points[n - 1] = g.verts[edge.v1].p;
    }
    Ok(points)
}

fn curve_points(edge: &GEdge, c: &Curve, lin: f64, ang: f64) -> Result<Vec<P3>, String> {
    let span = edge.t1 - edge.t0;
    let steps = match c {
        Curve::Line { .. } => 1,
        Curve::Circle { r, .. } | Curve::Ellipse { a: r, .. } => {
            // The larger radius bounds sag over any interval. The half-angle
            // identity avoids subtracting nearly equal numbers on large rims.
            let radius = if let Curve::Ellipse { b, .. } = c { r.max(*b) } else { *r };
            let by_sag = 4.0 * (0.5 * lin / radius).min(1.0).sqrt().asin();
            let step = by_sag.min(ang).min(TAU / 4.0);
            let n = (span.abs() / step).ceil().max(2.) as usize;
            if n > 65_536 { return Err("outline exceeds sampling budget".into()); }
            n
        }
        Curve::Nurbs(n) if (1..=3).contains(&n.kn.deg) && !n.rational && !n.periodic => {
            // One curve it cannot follow must not take the outline of the whole body with it.
            if let Ok(points) = super::cubic_outline::sample(n, edge.t0, edge.t1, lin, ang) {
                return Ok(points);
            }
            512
        }
        Curve::Nurbs(_) => (64.0 * (span.abs() / TAU).max(1.0)).min(512.0) as usize,
    };
    let parameter = |i| edge.t0 + span * i as f64 / steps as f64;
    let Curve::Ellipse { a, b, .. } = c else {
        return Ok((0..=steps).map(|i| c.d1(parameter(i)).0).collect());
    };
    // Ellipse tangents can turn much faster than their parameter near the tips.
    let mut points = vec![c.at(edge.t0)];
    let mut pending = Vec::new();
    let mut left = edge.t0;
    for i in 1..=steps {
        pending.push(parameter(i));
        while let Some(right) = pending.pop() {
            let dot = a * a * left.sin() * right.sin() + b * b * left.cos() * right.cos();
            let turn = (a * b * (right - left).sin().abs()).atan2(dot);
            if points.len() + pending.len() > 65_536 {
                return Err("outline exceeds sampling budget".into());
            }
            if turn > ang {
                let mid = 0.5 * (left + right);
                if mid == left || mid == right { return Err("outline precision exhausted".into()); }
                pending.push(right);
                pending.push(mid);
            } else {
                points.push(c.at(right));
                left = right;
            }
        }
    }
    Ok(points)
}

// A complete assembly can be meshed in face order. Each display
// vertex belongs to one face, so the last index reached marks a solid's end.
fn solid_runs(d: &Display, groups: &[Vec<usize>]) -> Result<Vec<f64>, String> {
    let (mut end, mut tri, mut vertices) = (0, 0, 0);
    let mut runs = Vec::with_capacity(groups.len() * 2);
    for faces in groups {
        end += faces.len();
        while tri < d.face.len() && (d.face[tri] as usize) < end {
            for &v in &d.idx[3 * tri..3 * tri + 3] {
                vertices = vertices.max(v + 1);
            }
            tri += 1;
        }
        runs.extend([tri as f64, vertices as f64]);
    }
    if tri != d.face.len() {
        return Err("unassigned display triangles".into());
    }
    Ok(runs)
}

struct EdgeUse {
    edge: usize,
    first: usize,
    last: usize,
    count: usize,
}

// Match subset's first-use order without copying the surfaces or curves.
fn outline_edges(
    g: &GBrep,
    faces: &[usize],
    seen: &mut HashMap<usize, usize>,
    order: &mut Vec<EdgeUse>,
) {
    seen.clear();
    order.clear();
    for &fi in faces {
        for &(e, _) in g.faces[fi].wires.iter().flatten() {
            let at = *seen.entry(e).or_insert_with(|| {
                order.push(EdgeUse { edge: e, first: fi, last: fi, count: 0 });
                order.len() - 1
            });
            order[at].last = fi;
            order[at].count += 1;
        }
    }
}

// Bound temporary storage by the number of sampled edge segments. Curved
// batches are limited to complete cylinders with no extra trimming loops.
fn batchable(g: &GBrep, groups: &[Vec<usize>], lin: f64, ang: f64) -> bool {
    const LIMIT: usize = 65_536;
    if groups.len() < 2 || g.edges.len() > LIMIT
        || !groups.iter().flatten().copied().eq(0..g.faces.len())
    {
        return false;
    }
    if g.edges.iter().all(|e| matches!(e.curve, Some(Curve::Line { .. }))) {
        return g.faces.iter().all(|f| matches!(f.surf, Surface::Plane(_)));
    }
    if !(lin > 0. && ang > 0.) || !groups.iter().all(|faces| {
        faces.len() == 3 && faces.iter().all(|&fi| {
            let f = &g.faces[fi];
            let [wire] = f.wires.as_slice() else { return false };
            match f.surf {
                Surface::Plane(_) => wire.len() == 1,
                Surface::Cyl(..) => wire.len() == 4,
                _ => false,
            }
        })
    }) {
        return false;
    }
    let mut remaining = LIMIT;
    for e in &g.edges {
        let segments = match e.curve {
            Some(Curve::Line { .. }) => 1,
            Some(Curve::Circle { r, .. }) if r > 0. && e.v0 == e.v1
                && (e.t1 - e.t0 - TAU).abs() < 1e-12 => {
                let step = ang.min(2. * (1. - lin.min(r) / r).acos());
                ((e.t1 - e.t0) / step).ceil() as usize
            }
            _ => return false,
        };
        if segments > remaining { return false; }
        remaining -= segments;
    }
    true
}

/// A fixed sag drawn on something a hundred metres wide takes millions of triangles, and the time
/// runs out before there is a picture. From twenty metres on, where it is 0.2 mm, the sag grows with
/// the body; small holes in it stay round, as their angle decides there. Taken from the whole
/// body, so that the faces, the outlines and a close-up of one part agree.
fn coarse_enough(g: &GBrep) -> f64 {
    let mut b = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    // Corners and the middle of each edge (a ring has one corner) are near enough, and this runs
    // for every close-up of one part.
    let middles = g.edges.iter().filter_map(|e| e.curve.as_ref().map(|c| c.at((e.t0 + e.t1) / 2.)));
    for p in g.verts.iter().map(|v| v.p).chain(middles) {
        for k in 0..3 {
            b[0][k] = b[0][k].min(p[k]);
            b[1][k] = b[1][k].max(p[k]);
        }
    }
    let size = (0..3).map(|k| (b[1][k] - b[0][k]).max(0.)).fold(0., f64::hypot);
    if size > 2e4 { 1e-5 * size } else { 0. }
}

/// Keep face numbers in the parent mesh even for a single selected part.
pub(super) fn display(op: u32, i: &mut super::In, out: &mut Vec<f64>) -> Result<(), String> {
    let g = super::body(i.num()?)?;
    let (lin, ang) = (i.num()?, i.num()?);
    if !lin.is_finite() || lin <= 0. || !ang.is_finite() || ang <= 0. {
        return Err("invalid display deflection".into());
    }
    let lin = lin.max(coarse_enough(&g));
    let groups = if g.solids.len() <= 1 {
        vec![(0..g.faces.len()).collect()]
    } else {
        super::solid_faces(&g)
    };
    if groups.iter().map(Vec::len).sum::<usize>() != g.faces.len() {
        return Err("unassigned faces in assembly".into());
    }
    let mut pieces: Vec<usize> = if op < 37 {
        (0..groups.len()).collect()
    } else {
        let mut ids = Vec::new();
        for _ in 0..i.count()? {
            let raw = i.num()?;
            let n = raw as usize;
            if n as f64 != raw || n >= groups.len() || ids.contains(&n) {
                return Err("invalid solid selection".into());
            }
            ids.push(n);
        }
        ids
    };
    let triangles_only = matches!(op, 4 | 37);
    let mut runs = Vec::new();
    let mut all = Display {
        pos: vec![],
        nrm: vec![],
        idx: vec![],
        face: vec![],
    };
    let mut lines = Vec::new();
    let batch = op == 4 && batchable(&g, &groups, lin, ang);
    let mut seen = HashMap::new();
    let mut order = Vec::new();
    if batch {
        all = render(&g, lin, ang)?;
        runs = solid_runs(&all, &groups)?;
        pieces.clear();
    }
    for index in pieces {
        let faces = &groups[index];
        let part;
        let whole = groups.len() == 1;
        if !triangles_only && !whole {
            outline_edges(&g, faces, &mut seen, &mut order);
            for &EdgeUse { edge: e, first, last, count } in &order {
                if g.edges[e].curve.is_some() && !(count == 2 && first == last) {
                    lines.push(polyline(&g, e, lin, ang)?);
                }
            }
            runs.push(lines.len() as f64);
            continue;
        }
        let body = if whole {
            g.as_ref()
        } else {
            part = bzk::gbrep::part(&g, faces);
            &part
        };
        if triangles_only {
            let d = if whole { render(body, lin, ang)? } else { render_part(body, lin, ang) };
            if whole {
                all = d;
                continue;
            }
            let start = all.pos.len() as u32;
            all.idx.extend(d.idx.into_iter().map(|v| v + start));
            all.pos.extend(d.pos);
            all.nrm.extend(d.nrm);
            all.face
                .extend(d.face.into_iter().map(|f| faces[f as usize] as u32));
            runs.extend([all.face.len() as f64, all.pos.len() as f64]);
        } else {
            let around = super::sides(body);
            for e in 0..body.edges.len() {
                if sharp(body, &around, e) {
                    lines.push(polyline(body, e, lin, ang)?);
                }
            }
            runs.push(lines.len() as f64);
        }
    }
    if triangles_only {
        out.push(all.pos.len() as f64);
        for p in all.pos.into_iter().chain(all.nrm) {
            super::push3(out, p)
        }
        out.push(all.idx.len() as f64);
        out.extend(all.idx.into_iter().chain(all.face).map(f64::from));
    } else {
        out.push(lines.len() as f64);
        for l in lines {
            out.push(l.len() as f64);
            for p in l {
                super::push3(out, p)
            }
        }
    }
    if groups.len() > 1 {
        out.extend(runs)
    }
    Ok(())
}
