//! Display data from a general B-rep: triangles with a face index and normals each, and the edges
//! as polylines.

use crate::body::Body;
use bzk::gbrep::*;
use bzk::geom::*;
use bzk::gextent::Extent;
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
    // The mesh goes no finer than this.
    if ang < 1e-4 {
        return Err("outline exceeds sampling budget".into());
    }
    let edge = &g.edges[e];
    let mut points = bzk::tess::edge_points(edge, lin, ang);
    if points.len() > 65_536 {
        return Err("outline exceeds sampling budget".into());
    }
    // It ends where the mesh does, in the corners.
    let n = points.len();
    if n > 1 {
        points[0] = g.verts[edge.v0].p;
        points[n - 1] = g.verts[edge.v1].p;
    }
    Ok(points)
}

// A complete assembly can be meshed in face order. Each display
// vertex belongs to one face, so the last index reached marks a solid's end.
fn solid_runs(d: &Display, b: &Body) -> Result<Vec<f64>, String> {
    let (mut end, mut tri, mut vertices) = (0, 0, 0);
    let mut runs = Vec::with_capacity(b.parts.len() * 2);
    for p in &b.parts {
        end += p.faces.len();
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

/// The edges to draw, in the order the faces use them.
fn drawn_edges(g: &GBrep) -> Vec<usize> {
    // The first and the last face with each edge, and how many uses it has.
    let mut uses = vec![(0, 0, 0); g.edges.len()];
    let mut order = Vec::new();
    for (fi, f) in g.faces.iter().enumerate() {
        for &(e, _) in f.wires.iter().flatten() {
            if uses[e].2 == 0 {
                order.push(e);
                uses[e].0 = fi;
            }
            uses[e].1 = fi;
            uses[e].2 += 1;
        }
    }
    order.retain(|&e| g.edges[e].curve.is_some() && !(uses[e].2 == 2 && uses[e].0 == uses[e].1));
    order
}

// Bound temporary storage by the number of sampled edge segments. Curved
// batches are limited to complete cylinders with no extra trimming loops.
fn batchable(b: &Body, lin: f64, ang: f64) -> bool {
    const LIMIT: usize = 65_536;
    if b.parts.len() < 2 || b.parts.iter().map(|p| p.edges.len()).sum::<usize>() > LIMIT {
        return false;
    }
    if b.parts.iter().all(|g| g.edges.iter().all(|e| matches!(e.curve, Some(Curve::Line { .. })))) {
        return b.parts.iter().all(|g| g.faces.iter().all(|f| matches!(f.surf, Surface::Plane(_))));
    }
    if !(lin > 0. && ang > 0.) || !b.parts.iter().all(|g| {
        g.faces.len() == 3 && g.faces.iter().all(|f| {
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
    for e in b.parts.iter().flat_map(|g| &g.edges) {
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
fn coarse_enough(b: &Body) -> f64 {
    let all = b.parts.iter().fold(Extent::empty(), |mut all, p| {
        let one = p.corners();
        all.put(one.lo);
        all.put(one.hi);
        all
    });
    let size = (0..3).map(|k| (all.hi[k] - all.lo[k]).max(0.)).fold(0., f64::hypot);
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
    let mut pieces: Vec<usize> = if op < 37 {
        (0..g.parts.len()).collect()
    } else {
        let mut ids = Vec::new();
        for _ in 0..i.count()? {
            let raw = i.num()?;
            let n = raw as usize;
            if n as f64 != raw || n >= g.parts.len() || ids.contains(&n) {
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
    let alone = g.parts.len() == 1;
    if op == 4 && batchable(&g, lin, ang) {
        all = render(&g.whole(), lin, ang)?;
        runs = solid_runs(&all, &g)?;
        pieces.clear();
    }
    for index in pieces {
        let part = &g.parts[index];
        if triangles_only {
            if alone {
                all = render(part, lin, ang)?;
                continue;
            }
            let d = render_part(part, lin, ang);
            let start = all.pos.len() as u32;
            all.idx.extend(d.idx.into_iter().map(|v| v + start));
            all.pos.extend(d.pos);
            all.nrm.extend(d.nrm);
            all.face.extend(d.face.into_iter().map(|f| f + g.at(index) as u32));
            runs.extend([all.face.len() as f64, all.pos.len() as f64]);
        } else {
            let edges = if alone {
                let around = super::sides(part);
                (0..part.edges.len()).filter(|&e| sharp(part, &around, e)).collect()
            } else {
                drawn_edges(part)
            };
            for e in edges {
                lines.push(polyline(part, e, lin, ang)?);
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
    if !alone {
        out.extend(runs)
    }
    Ok(())
}
