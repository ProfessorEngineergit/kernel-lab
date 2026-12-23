//! What a shape measures, from its exact geometry.

use crate::store::*;
use bzk::gbrep::*;
use bzk::geom::*;
use bzk::gextent::{edge_length, Extent};
use bzk::gmass::{face_props, Props};
use std::f64::consts::TAU;
use std::rc::Rc;

pub fn push3(out: &mut Vec<f64>, p: P3) {
    out.extend_from_slice(&p);
}

pub fn surface_kind(s: &Surface) -> f64 {
    match s {
        Surface::Plane(_) => 0.0,
        Surface::Cyl(..) => 1.0,
        Surface::Cone(..) => 2.0,
        Surface::Sphere(..) => 3.0,
        Surface::Torus(..) => 4.0,
        Surface::Nurbs(_) => 5.0,
        Surface::Extrusion(..) => 6.0,
        Surface::Revolution(..) => 7.0,
    }
}

/// A face's area and volume below it, from its surface or else from a fine mesh.
pub fn of_face(g: &GBrep, f: usize) -> R<Props> {
    if let Some(p) = face_props(g, f) {
        return Ok(p);
    }
    let d = crate::mesh::triangles(&part(g, &[f]), 0.002, 0.05)?;
    let mut s = Props { area: 0.0, area_moment: [0.0; 3], volume: 0.0, volume_moment: [0.0; 3] };
    for t in d.idx.chunks(3) {
        let [a, b, c] = [0, 1, 2].map(|k| d.pos[t[k] as usize]);
        let sum = add(add(a, b), c);
        let area = 0.5 * len(cross(sub(b, a), sub(c, a)));
        let v = dot(a, cross(b, c)) / 6.0;
        s = s.plus(&Props { area, area_moment: mul(sum, area / 3.0), volume: v, volume_moment: mul(sum, v / 4.0) });
    }
    Ok(s)
}

pub fn of_all(g: &GBrep) -> R<Props> {
    if let Some(p) = bzk::gmass::props(g) {
        return Ok(p);
    }
    let mut it = (0..g.faces.len()).map(|f| of_face(g, f));
    let first = it.next().ok_or("an empty shape")??;
    it.try_fold(first, |s, p| Ok(s.plus(&p?)))
}

/// The outward normal of a flat face.
pub fn flat(g: &GBrep, f: usize) -> Option<P3> {
    let face = &g.faces[f];
    let Surface::Plane(a) = &face.surf else { return None };
    Some(if face.rev { mul(a.z, -1.0) } else { a.z })
}

/// A whole cylinder's wall between two ends square to it.
pub struct Wall {
    pub origin: P3,
    pub axis: P3,
    pub radial: P3,
    pub height: f64,
    pub radius: f64,
    pub inward: bool,
}

/// Where a face reaches along an axis.
pub fn reach(g: &GBrep, f: usize, o: P3, z: P3) -> (f64, f64) {
    let mut m = (f64::INFINITY, f64::NEG_INFINITY);
    for &(e, _) in g.faces[f].wires.iter().flatten() {
        let ed = &g.edges[e];
        for k in 0..=32 {
            let p = ed.curve.as_ref().map_or(g.verts[ed.v0].p, |c| c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0));
            let h = dot(sub(p, o), z);
            m = (m.0.min(h), m.1.max(h));
        }
    }
    m
}

pub fn wall(g: &GBrep, f: usize) -> Option<Wall> {
    let face = &g.faces[f];
    let Surface::Cyl(ax, r) = &face.surf else { return None };
    let (lo, hi) = reach(g, f, ax.o, ax.z);
    let height = hi - lo;
    let whole = TAU * r * height;
    if !(height > 1e-7) || (face_props(g, f)?.area - whole).abs() > 1e-6 * whole {
        return None;
    }
    let origin = madd(ax.o, ax.z, lo);
    // Straight across from the seam.
    let uses: Vec<usize> = face.wires.iter().flatten().map(|u| u.0).collect();
    let seam = uses.iter().find(|&&e| uses.iter().filter(|&&x| x == e).count() == 2);
    let radial = seam.map_or(ax.x, |&e| {
        let d = sub(origin, g.verts[g.edges[e].v0].p);
        unit(sub(d, mul(ax.z, dot(d, ax.z))))
    });
    Some(Wall { origin, axis: ax.z, radial, height, radius: *r, inward: face.rev })
}

impl Wall {
    pub fn write(&self, out: &mut Vec<f64>) {
        out.extend([self.radius, self.height, f64::from(self.inward)]);
        [self.origin, self.axis, self.radial].into_iter().for_each(|v| push3(out, v));
    }
}

pub fn measure(item: Item, out: &mut Vec<f64>) -> R<()> {
    let (g, f) = match item {
        Item::Edge(g, e) => return edge(&g, e, out),
        Item::Face(g, f) => (g, f),
        Item::Body(g) if g.faces.len() == 1 => (g, 0),
        _ => return Err("only a face or an edge can be measured".into()),
    };
    let p = of_face(&g, f)?;
    let s = &g.faces[f].surf;
    let radius = match s {
        Surface::Cyl(_, r) | Surface::Sphere(_, r) | Surface::Torus(_, _, r) => *r,
        _ => 0.0,
    };
    out.extend([0.0, surface_kind(s), p.area, radius]);
    push3(out, p.face_centre());
    push3(out, flat(&g, f).unwrap_or([0.0; 3]));
    Ok(())
}

fn edge(g: &GBrep, e: usize, out: &mut Vec<f64>) -> R<()> {
    let ed = &g.edges[e];
    let c = ed.curve.as_ref().ok_or("an edge without a length")?;
    let (kind, radius, centre) = match c {
        Curve::Line { .. } => (0.0, 0.0, [0.0; 3]),
        Curve::Circle { ax, r } => (1.0, *r, ax.o),
        Curve::Ellipse { .. } => (2.0, 0.0, [0.0; 3]),
        Curve::Nurbs(_) => (3.0, 0.0, [0.0; 3]),
    };
    let (a, b) = (c.at(ed.t0), c.at(ed.t1));
    out.extend([1.0, kind, edge_length(ed), radius, f64::from(dist(a, b) < 1e-7)]);
    [a, b, centre].into_iter().for_each(|p| push3(out, p));
    Ok(())
}

pub fn extent(item: &Item) -> Extent {
    let mut b = Extent::empty();
    match item {
        Item::Body(g) => return bzk::gextent::bounds(g),
        Item::Face(g, f) => b.face(g, *f),
        Item::Edge(g, e) => b.edge(g, *e),
        Item::Vertex(g, v) => b.put(g.verts[*v].p),
    }
    b
}

/// The solids of a body that meet another: the hash of each one's first face, and how they meet.
/// Only the number -1 when more than `limit` are near.
pub fn nearby(g: &Rc<GBrep>, near: &Rc<GBrep>, limit: usize, tol: f64, out: &mut Vec<f64>) -> R<()> {
    let b = bzk::gextent::bounds(near);
    let own: std::collections::HashSet<u32> = near.faces.iter().map(|f| f.tag).collect();
    let mut close = Vec::new();
    for s in 0..g.solids.len() {
        let one = solids(g, &[s]);
        let itself = one.faces.len() == near.faces.len() && one.faces.iter().all(|f| own.contains(&f.tag));
        if !itself && bzk::gextent::bounds(&one).gap(&b) <= tol {
            close.push(one);
        }
    }
    if close.len() > limit {
        out.push(-1.0);
        return Ok(());
    }
    for one in close {
        let how = bzk::gcontact::contact(&one, near, tol)?;
        if how != bzk::gcontact::Contact::Apart {
            out.extend([f64::from(one.faces[0].tag), how as u8 as f64]);
        }
    }
    Ok(())
}

/// How two bodies stand to each other: 0 apart, 1 touching, 2 overlapping.
pub fn contact(a: &GBrep, b: &GBrep, tol: f64) -> R<f64> {
    let each = |g: &GBrep| -> Vec<GBrep> { (0..g.solids.len()).map(|s| solids(g, &[s])).collect() };
    let (xs, ys) = (each(a), each(b));
    let mut most: f64 = 0.0;
    for x in &xs {
        for y in &ys {
            most = most.max(bzk::gcontact::contact(x, y, tol)? as u8 as f64);
            if most == 2.0 {
                return Ok(most);
            }
        }
    }
    Ok(most)
}

/// Two corners or middles of edges closer than this are the same one.
const SAME: f64 = 1e-6;

/// The one edge two faces held by different bodies have in common, by where it runs. It comes
/// on a copy of the first face alone, so that it is found again in any body with that face.
pub fn common_edge(a: &(Rc<GBrep>, usize), b: &(Rc<GBrep>, usize)) -> Option<Item> {
    let (a, b) = (part(&a.0, &[a.1]), part(&b.0, &[b.1]));
    let near = |p: P3, q: P3| dist(p, q) < SAME;
    let same = |x: &GEdge, y: &GEdge| {
        let ([p, q], [r, s]) = ([x.v0, x.v1].map(|v| a.verts[v].p), [y.v0, y.v1].map(|v| b.verts[v].p));
        x.curve.is_some() && y.curve.is_some() && near(middle(x, &a), middle(y, &b)) && (near(p, r) && near(q, s) || near(p, s) && near(q, r))
    };
    let shared: Vec<usize> = (0..a.edges.len()).filter(|&e| b.edges.iter().any(|y| same(&a.edges[e], y))).collect();
    if let [e] = shared[..] { Some(Item::Edge(Rc::new(a), e)) } else { None }
}

/// The same for the one corner faces have in common.
pub fn common_corner(faces: &[(Rc<GBrep>, usize)]) -> Option<Item> {
    let parts: Vec<GBrep> = faces.iter().map(|(g, f)| part(g, &[*f])).collect();
    let on = |p: P3, g: &GBrep| g.verts.iter().any(|v| dist(v.p, p) < SAME);
    let first = parts.first()?;
    let shared: Vec<usize> = (0..first.verts.len()).filter(|&v| parts.iter().all(|g| on(first.verts[v].p, g))).collect();
    if let [v] = shared[..] { Some(Item::Vertex(Rc::new(first.clone()), v)) } else { None }
}

/// How far from flat two faces may meet in a smooth edge (radians).
const SMOOTH: f64 = 1e-3;

/// Refuses edges none of which has a corner to round or bevel: the seam where a round runs into
/// a flat face looks like an edge, and no size would help.
pub fn cornered(ids: &[f64]) -> R<()> {
    let mut edges = 0;
    for &id in ids {
        let Item::Edge(g, e) = get(id)? else { return Ok(()) };
        let on: Vec<usize> = (0..g.faces.len()).filter(|&f| g.faces[f].wires.iter().flatten().any(|u| u.0 == e)).collect();
        let [a, b] = on[..] else { return Ok(()) };
        let ed = &g.edges[e];
        let Some(c) = &ed.curve else { return Ok(()) };
        for t in [0.2, 0.5, 0.8] {
            let p = c.at(ed.t0 + t * (ed.t1 - ed.t0));
            let [n, m] = [a, b].map(|f| {
                let face = &g.faces[f];
                let uv = face.surf.invert(p, None);
                mul(face.surf.normal(uv[0], uv[1]), if face.rev { -1.0 } else { 1.0 })
            });
            if !(len(cross(n, m)) < SMOOTH && dot(n, m) > 0.0) {
                return Ok(());
            }
        }
        edges += 1;
    }
    if edges > 0 { Err("smooth edge".into()) } else { Ok(()) }
}
