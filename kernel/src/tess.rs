//! Display meshing of a `GBrep`: edges are sampled once (shared by both faces, so the mesh is
//! watertight), each face is triangulated in its parameter space by a constrained Delaunay
//! triangulation (spade, MIT/Apache-2.0) in a locally isometric scaling, then refined where the
//! triangles leave the surface by more than the deflection.

use crate::gbrep::*;
use crate::geom::*;
use spade::handles::FixedVertexHandle;
use spade::{ConstrainedDelaunayTriangulation, HasPosition, Point2, Triangulation};

#[derive(Clone, Copy, Debug)]
struct TV {
    p: Point2<f64>,
    g: u32,
}
impl HasPosition for TV {
    type Scalar = f64;
    fn position(&self) -> Point2<f64> { self.p }
}
type Cdt = ConstrainedDelaunayTriangulation<TV>;

#[derive(Default)]
pub struct Mesh {
    pub pos: Vec<P3>,
    pub idx: Vec<u32>,
    /// With labels only: the face of each triangle, its corners' parameters on that face, and
    /// for each mesh segment on a B-rep edge (key: smaller index, larger index) the edge and the
    /// edge parameters at both ends (u32::MAX when two edges claim the segment).
    pub tri_face: Vec<u32>,
    pub tri_uv: Vec<[P2; 3]>,
    pub seg_edge: crate::fxhash::FxMap<(u32, u32), (u32, f64, f64)>,
}

fn arc_step(r: f64, defl: f64, ang: f64) -> f64 {
    if r <= defl {
        return ang;
    }
    let c = (1.0 - defl / r).clamp(-1.0, 1.0);
    (2.0 * c.acos()).min(ang).max(1e-4)
}

// Parameters along a curve such that chords stay within the deflection and turn by at most the
// angle.
thread_local! {
    /// Most starting samples of a B-spline edge (before the subdivision by deflection).
    static NURBS_START: std::cell::Cell<usize> = const { std::cell::Cell::new(64) };
}

/// Runs f with B-spline edges started from at most n samples (a coarse mesh whose deflection
/// alone matters, as for the signs of a boolean's shells).
pub fn with_nurbs_start<T>(n: usize, f: impl FnOnce() -> T) -> T {
    let old = NURBS_START.with(|c| c.replace(n));
    let r = f();
    NURBS_START.with(|c| c.set(old));
    r
}

fn sample(c: &Curve, t0: f64, t1: f64, defl: f64, ang: f64) -> Vec<f64> {
    let uniform = |n: usize| (0..=n).map(|i| t0 + (t1 - t0) * i as f64 / n as f64).collect::<Vec<_>>();
    let ts = match c {
        Curve::Line { .. } => return vec![t0, t1],
        Curve::Circle { r, .. } => return uniform(((t1 - t0) / arc_step(*r, defl, ang)).ceil().max(1.0) as usize),
        Curve::Ellipse { a, b, .. } => {
            // The ellipse chord is parallel to the tangent at its parameter
            // midpoint. The sag there is maximal. Start with short arcs so
            // the tangent turn cannot wrap, then check both limits below.
            let step = arc_step(a.min(*b), defl, ang.min(std::f64::consts::FRAC_PI_2));
            uniform(((t1 - t0) / step).ceil().max(1.0) as usize)
        }
        Curve::Nurbs(n) => {
            // Start with two samples per span, at most 64.
            let spans = n.pw.len().saturating_sub(n.kn.deg).max(1);
            uniform((2 * spans).min(NURBS_START.with(|c| c.get())))
        }
    };
    let mut out = vec![t0];
    let mut stack: Vec<(f64, f64, usize)> = Vec::new();
    for w in ts.windows(2).rev() {
        stack.push((w[0], w[1], 0));
    }
    while let Some((a, b, d)) = stack.pop() {
        let (pa, da) = c.d1(a);
        let (pb, db) = c.d1(b);
        let m = 0.5 * (a + b);
        let pm = c.at(m);
        let chord = sub(pb, pa);
        let cl = len(chord);
        let off = if cl > 0.0 { len(cross(sub(pm, pa), chord)) / cl } else { dist(pm, pa) };
        let turn = {
            let (la, lb) = (len(da), len(db));
            if la > 0.0 && lb > 0.0 { (dot(da, db) / (la * lb)).clamp(-1.0, 1.0).acos() } else { 0.0 }
        };
        if d < 14 && (off > defl || turn > ang) {
            stack.push((m, b, d + 1));
            stack.push((a, m, d + 1));
        } else {
            out.push(b);
        }
    }
    out
}

/// The points a mesh for display has along an edge, for its outline: a line through other points of
/// the curve dips under the triangles beside it and comes out broken where the edge is hollow, as at
/// the foot of a thread.
pub fn edge_points(e: &GEdge, defl: f64, ang: f64) -> Vec<P3> {
    let Some(c) = &e.curve else { return Vec::new() };
    sample(c, e.t0, e.t1, DISPLAY_FINER * defl, DISPLAY_FINER * ang).into_iter().map(|t| c.at(t)).collect()
}

/// Approximate scale of the parameters (lengths per unit u and v) over a face.
fn scales(s: &Surface, bb: [f64; 4]) -> (f64, f64) {
    let mut su: f64 = 0.0;
    let mut sv: f64 = 0.0;
    let mut n = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            let u = bb[0] + (bb[2] - bb[0]) * (0.25 + 0.25 * i as f64);
            let v = bb[1] + (bb[3] - bb[1]) * (0.25 + 0.25 * j as f64);
            let (_, a, b) = s.d1(u, v);
            su += len(a);
            sv += len(b);
            n += 1.0;
        }
    }
    ((su / n).max(1e-9), (sv / n).max(1e-9))
}

/// Grid steps in u and v for the initial interior points (from curvature of the iso-lines).
fn sort_adds() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_SORT_ADDS").is_none())
}

/// Index of (x, y) along a Hilbert curve over a 1024 x 1024 grid.
fn hilbert(mut x: u32, mut y: u32) -> u32 {
    let mut d = 0;
    let mut s = 512;
    while s > 0 {
        let rx = ((x & s) > 0) as u32;
        let ry = ((y & s) > 0) as u32;
        d += s * s * ((3 * rx) ^ ry);
        if ry == 0 {
            if rx == 1 {
                x = 1023 - x;
                y = 1023 - y;
            }
            std::mem::swap(&mut x, &mut y);
        }
        s /= 2;
    }
    d
}

fn nurbs_per_span() -> usize {
    static G: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var("BZK_NURBS_PER_SPAN").ok().and_then(|x| x.parse().ok()).unwrap_or(2))
}

fn direct_cells_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_DIRECT_CELLS").is_none())
}

fn edge_refine_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_EDGE_REFINE").is_none())
}

/// Parameter steps of a spline face from its curvature: along lines of the grid of samples, the
/// second derivative's part normal to the surface bounds the sag of a chord (half the deflection
/// for each direction), and the turn of the normal over a step stays below `ang`.
fn curved_steps(s: &Surface, bb: [f64; 4], defl: f64, ang: f64) -> (f64, f64) {
    let Surface::Nurbs(n) = s else { return steps(s, bb, defl, ang) };
    let w = [bb[2] - bb[0], bb[3] - bb[1]];
    let count = |k: &Knots, lo: f64, hi: f64| 2 * k.k.windows(2).filter(|x| x[0] < x[1] && x[1] > lo && x[0] < hi).count();
    let all = [count(&n.ku, bb[0], bb[2]), count(&n.kv, bb[1], bb[3])];
    let [nu, nv] = all.map(|n| n.clamp(3, 12));
    // Differences are taken within a span: over more of a long winding face than one turn of it
    // they said nothing of how it bends.
    let near = [0, 1].map(|d| 0.25 * w[d] / all[d].max(3) as f64);
    let mut best = [f64::INFINITY; 2];
    let mut twist: f64 = 0.0;
    for i in 0..nu {
        for j in 0..nv {
            let q = [bb[0] + w[0] * (i as f64 + 0.5) / nu as f64, bb[1] + w[1] * (j as f64 + 0.5) / nv as f64];
            let (_, su, sv) = s.d1(q[0], q[1]);
            let nn = cross(su, sv);
            let ln = len(nn);
            if !(ln > 1e-9 * len(su) * len(sv)) {
                continue;
            }
            let nn = mul(nn, 1.0 / ln);
            // The twist: over a cell a by b the surface leaves its chords by a b |s_uv . n| / 4 and
            // the normal turns by b |s_uv . n| / |s_u| along u's lines. Straight in both parameters
            // (a wall of lines between skew edges) a face has no other sag.
            let h = near[1];
            let (da, db) = (s.d1(q[0], q[1] - h), s.d1(q[0], q[1] + h));
            twist = twist.max(dot(sub(db.1, da.1), nn).abs() / (2.0 * h));
            for d in 0..2 {
                let h = near[d];
                let mut a = q;
                let mut b = q;
                a[d] -= h;
                b[d] += h;
                let (da, db) = (s.d1(a[0], a[1]), s.d1(b[0], b[1]));
                let (ta, tb, t) = if d == 0 { (da.1, db.1, su) } else { (da.2, db.2, sv) };
                let k = dot(sub(tb, ta), nn).abs() / (2.0 * h);
                if k > 0.0 {
                    best[d] = best[d].min((4.0 * defl / k).sqrt());
                    best[d] = best[d].min(ang * len(t) / k);
                }
            }
        }
    }
    let (a, b) = (best[0].min(w[0]), best[1].min(w[1]));
    let over = (twist * a * b / (2.0 * defl)).sqrt();
    if over > 1.0 { (a / over, b / over) } else { (best[0], best[1]) }
}

fn steps(s: &Surface, bb: [f64; 4], defl: f64, ang: f64) -> (f64, f64) {
    let big = f64::INFINITY;
    match s {
        Surface::Plane(_) => (big, big),
        Surface::Cyl(_, r) => (arc_step(*r, defl, ang), big),
        Surface::Cone(_, r, a) => {
            let rmax = (r + bb[1] * a.sin()).abs().max((r + bb[3] * a.sin()).abs());
            (arc_step(rmax, defl, ang), big)
        }
        Surface::Sphere(_, r) => (arc_step(*r, defl, ang), arc_step(*r, defl, ang)),
        Surface::Torus(_, rr, r) => (arc_step(rr + r, defl, ang), arc_step(*r, defl, ang)),
        Surface::Revolution(..) => (arc_step(scales(s, bb).0, defl, ang), (bb[3] - bb[1]) / 8.0),
        Surface::Extrusion(..) => ((bb[2] - bb[0]) / 8.0, big),
        Surface::Nurbs(n) => {
            let per = nurbs_per_span();
            let su = n.ku.n().saturating_sub(n.ku.deg).max(1) * per;
            let sv = n.kv.n().saturating_sub(n.kv.deg).max(1) * per;
            ((bb[2] - bb[0]) / su as f64, (bb[3] - bb[1]) / sv as f64)
        }
    }
}

/// A spline face bounded by a collapsed boundary line (a pole: a degenerate edge along a
/// boundary of the domain): the parameter free along the line and the number of samples across
/// it, one per `ang` of turning round the pole (the directions from the pole to points just
/// inside the line). None when the face has no such line or the switch BZK_NO_POLE_ROWS is set.
fn pole_rows(b: &GBrep, fi: usize, ang: f64) -> Option<(usize, usize)> {
    static OFF: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    if *OFF.get_or_init(|| std::env::var_os("BZK_NO_POLE_ROWS").is_some()) {
        return None;
    }
    let f = &b.faces[fi];
    let Surface::Nurbs(ns) = &f.surf else { return None };
    let dom = [ns.ku.domain(), ns.kv.domain()];
    let mut best: Option<(usize, usize)> = None;
    for &(ei, _) in f.wires.iter().flatten() {
        let e = &b.edges[ei];
        if e.curve.is_some() {
            continue;
        }
        let Some((_, PCurve::Line { o, d }, _)) = e.pcs.iter().find(|x| x.0 == fi) else { continue };
        let free = if d[1].abs() > d[0].abs() { 1 } else { 0 };
        let fixed = 1 - free;
        let (lo, hi) = dom[fixed];
        let span = hi - lo;
        if !(span > 0.0) {
            continue;
        }
        let x = o[fixed];
        let h = if (x - hi).abs() < (x - lo).abs() { -1e-3 * span } else { 1e-3 * span };
        let pole_pt = { let mut q = [0.0; 2]; q[fixed] = x; q[free] = o[free]; f.surf.at(q[0], q[1]) };
        let mut prev: Option<P3> = None;
        let mut turn = 0.0;
        for k in 0..=32 {
            let t = e.t0 + (e.t1 - e.t0) * k as f64 / 32.0;
            let mut q = [0.0; 2];
            q[fixed] = x + h;
            q[free] = o[free] + d[free] * t;
            let w = sub(f.surf.at(q[0], q[1]), pole_pt);
            let lw = dot(w, w).sqrt();
            if !(lw > 0.0) {
                continue;
            }
            let w = mul(w, 1.0 / lw);
            if let Some(p) = prev {
                turn += dot(p, w).clamp(-1.0, 1.0).acos();
            }
            prev = Some(w);
        }
        let n = ((turn / ang).ceil() as usize).clamp(2, 64);
        if crate::budget::env_on!("BZK_DEBUG_TESS") {
            eprintln!("pole rows: face {fi} edge {ei} free {free} turn {turn} n {n}");
        }
        if best.is_none_or(|(_, m)| n > m) {
            best = Some((free, n));
        }
    }
    best
}

fn seg_dist(p: P2, a: P2, b: P2) -> f64 {
    let ab = [b[0] - a[0], b[1] - a[1]];
    let l2 = ab[0] * ab[0] + ab[1] * ab[1];
    let t = if l2 > 0.0 { (((p[0] - a[0]) * ab[0] + (p[1] - a[1]) * ab[1]) / l2).clamp(0.0, 1.0) } else { 0.0 };
    let d = [a[0] + ab[0] * t - p[0], a[1] + ab[1] * t - p[1]];
    (d[0] * d[0] + d[1] * d[1]).sqrt()
}

/// Inner faces of the triangulation inside the constrained boundary (odd crossing depth).
fn row_buckets() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_ROW_BUCKETS").is_none())
}

// Off: either changes the triangulation (not only in ties, it seems) and so the mesh path's
// results; on 3815 cut-shifted that let a result through whose face BRepCheck finds
// self-intersecting at a corner (results.md, r39).
fn bulk_cdt() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_BULK").is_some())
}

fn frame() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_FRAME").is_some())
}

fn inside_faces(cdt: &Cdt) -> Vec<bool> {
    // Depth = fewest constraint edges crossed from outside; inside where odd. A 0-1 breadth-first
    // search (crossing a constraint costs 1, others 0) settles each face once.
    let n = cdt.num_all_faces();
    let mut depth: Vec<i32> = vec![-1; n];
    let mut done: Vec<bool> = vec![false; n];
    let mut queue: std::collections::VecDeque<usize> = std::collections::VecDeque::new();
    // Faces next to the outer face start at depth 0 or 1.
    for e in cdt.convex_hull() {
        let inner = e.rev().face();
        if let Some(f) = inner.as_inner() {
            let i = f.fix().index();
            let d = if e.is_constraint_edge() { 1 } else { 0 };
            if depth[i] < 0 || d < depth[i] {
                depth[i] = d;
                if d == 0 { queue.push_front(i) } else { queue.push_back(i) }
            }
        }
    }
    let mut by_index = vec![None; n];
    for f in cdt.inner_faces() {
        by_index[f.fix().index()] = Some(f);
    }
    while let Some(i) = queue.pop_front() {
        if done[i] {
            continue;
        }
        done[i] = true;
        let f = by_index[i].unwrap();
        for e in f.adjacent_edges() {
            if let Some(g) = e.rev().face().as_inner() {
                let j = g.fix().index();
                let w = if e.is_constraint_edge() { 1 } else { 0 };
                let d = depth[i] + w;
                if !done[j] && (depth[j] < 0 || d < depth[j]) {
                    depth[j] = d;
                    if w == 0 { queue.push_front(j) } else { queue.push_back(j) }
                }
            }
        }
    }
    depth.into_iter().map(|d| d >= 0 && d % 2 == 1).collect()
}

pub fn tessellate(b: &GBrep, defl: f64, ang: f64) -> Result<Mesh, String> {
    mesh(b, defl, ang, Output::Plain, f64::INFINITY, None)
}

/// As `tessellate`; where the boundary's sampling is too coarse for a narrow face, its edges are
/// sampled more densely, as for the mesh for display.
pub fn tessellate_dense(b: &GBrep, defl: f64, ang: f64) -> Result<Mesh, String> {
    tessellate(b, defl, ang).or_else(|e| if e.contains("crosses itself") && dense_on() { mesh_dense(b, defl, ang, Output::Plain, f64::INFINITY, None, true) } else { Err(e) })
}

fn dense_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_DENSE_TESS").is_none())
}

/// The mesh with face, parameter and edge labels, for booleans: on curved faces triangles are
/// also kept short (at most `maxlen`, and at most a few times the curvature step), so that the
/// mesh's crossings with another mesh follow the true intersection closely.
pub fn tessellate_labeled(b: &GBrep, defl: f64, ang: f64, maxlen: f64, region: Option<&[(P3, P3)]>) -> Result<Mesh, String> {
    let _budget = crate::budget::guard();
    mesh(b, defl, ang, Output::Labeled, maxlen, region)
}

#[derive(Clone, Copy, PartialEq)]
enum Output { Plain, Labeled, Display }

/// What a mesh for display is made with for the deflections asked for: half of each, the
/// density OCCT's mesher gives for the same request (measured on discs: a rim of 42 instead of
/// 21 pieces at 0.3 rad, sqrt 2 times the pieces where the sag decides).
pub const DISPLAY_FINER: f64 = 0.5;

/// Face and UV labels for rendering. Edge provenance and boolean refinement
/// are not needed by the renderer.
pub fn tessellate_display(b: &GBrep, defl: f64, ang: f64) -> Result<Mesh, String> {
    let (m, left) = tessellate_drawable(b, defl, ang)?;
    if left.is_empty() { Ok(m) } else { Err(CROSSES.into()) }
}

/// The same, without the faces that no triangulation was found for: their numbers.
pub fn tessellate_drawable(b: &GBrep, defl: f64, ang: f64) -> Result<(Mesh, Vec<usize>), String> {
    let _budget = crate::budget::guard();
    let (defl, ang) = (DISPLAY_FINER * defl, DISPLAY_FINER * ang);
    let mut mult = vec![1u32; b.edges.len()];
    let mut turned = vec![0u8; b.faces.len()];
    let mut asked = vec![false; b.faces.len()];
    loop {
        let mut bad = Vec::new();
        match mesh_once(b, defl, ang, Output::Display, f64::INFINITY, None, &mult, &turned, &mut bad) {
            // What helps a face is found on that face alone, and for all of them before the next
            // attempt: a part of hundreds of faces took seconds to begin again for each.
            Err(_) if !bad.is_empty() => {
                for f in bad {
                    turned[f] = if !std::mem::replace(&mut asked[f], true) {
                        let (k, how) = remedy(b, f, defl, ang).unwrap_or((1, LEFT_OUT));
                        b.faces[f].wires.iter().flatten().for_each(|&(ei, _)| mult[ei] = mult[ei].max(k));
                        how
                    } else if turned[f] == SPLIT { LEFT_OUT } else { SPLIT };
                }
            }
            Err(e) => return Err(e),
            Ok(m) => return Ok((m, (0..turned.len()).filter(|&f| turned[f] == LEFT_OUT).collect())),
        }
    }
}

const CROSSES: &str = "tessellate: boundary crosses itself in parameter space";

/// Points whose box holds what a curve does between samples: where an arc turns back along an axis, and
/// the poles that a piece of a spline depends on. Off: BZK_NO_BOX_BULGES.
fn bulges(c: &Curve, t0: f64, t1: f64, put: &mut dyn FnMut(P3)) {
    if crate::budget::env_on!("BZK_NO_BOX_BULGES") {
        return;
    }
    match c {
        Curve::Line { .. } => {}
        Curve::Circle { ax, .. } | Curve::Ellipse { ax, .. } => {
            let (a, b) = match c {
                Curve::Ellipse { a, b, .. } => (*a, *b),
                Curve::Circle { r, .. } => (*r, *r),
                _ => return,
            };
            for k in 0..3 {
                let t = (b * ax.y[k]).atan2(a * ax.x[k]);
                let mut t = t + ((t0 - t) / std::f64::consts::PI).ceil() * std::f64::consts::PI;
                while t < t1 {
                    put(c.at(t));
                    t += std::f64::consts::PI;
                }
            }
        }
        Curve::Nurbs(n) => {
            let d = n.kn.deg;
            for (i, q) in n.pw.iter().enumerate() {
                if q[3] > 0.0 && n.kn.k[i] < t1 && n.kn.k[i + d + 1] > t0 {
                    put([q[0] / q[3], q[1] / q[3], q[2] / q[3]]);
                }
            }
        }
    }
}

/// A box around a face: its edges with all they do between their ends, grown by how far the surface can bulge past them.
pub fn face_box(b: &GBrep, fi: usize) -> (P3, P3) {
    let f = &b.faces[fi];
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut put = |p: P3| {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    };
    for &(e, _) in f.wires.iter().flatten() {
        let ed = &b.edges[e];
        put(b.verts[ed.v0].p);
        put(b.verts[ed.v1].p);
        if let Some(c) = &ed.curve {
            for k in 0..=16 {
                put(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0));
            }
            bulges(c, ed.t0.min(ed.t1), ed.t0.max(ed.t1), &mut put);
        }
    }
    let grow = match &f.surf {
        Surface::Plane(_) => 0.0,
        Surface::Cyl(_, r) | Surface::Sphere(_, r) => *r,
        Surface::Torus(_, a, r) => a + r,
        _ => f64::INFINITY,
    };
    (lo.map(|x| x - grow), hi.map(|x| x + grow))
}

/// Longest triangle side on a cylinder or cone over its arc step. Both are ruled: a triangle
/// along the rulings is exact however long, so only the general cap (maxlen) limits it.
/// Measured (booleans, 12 holes, splits; 583 cases): 3 -> unlimited is 1.32x faster, 8 more
/// pass, 2 fewer, none wrong. BZK_CYL_ASPECT overrides it for experiments.
fn aniso_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_ANISO").is_none())
}

fn max_rows() -> f64 {
    static G: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var("BZK_MAX_ROWS").ok().and_then(|x| x.parse().ok()).unwrap_or(16.0))
}

fn taper_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_TAPER").is_none())
}

fn row_aspect() -> f64 {
    static G: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var("BZK_ROW_ASPECT").ok().and_then(|x| x.parse().ok()).unwrap_or(8.0))
}

fn cyl_aspect() -> f64 {
    static G: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var("BZK_CYL_ASPECT").ok().and_then(|x| x.parse().ok()).unwrap_or(f64::INFINITY))
}

/// Longest triangle side wanted on a face (curved faces: a few curvature steps).
fn face_cap(s: &Surface, defl: f64, ang: f64, maxlen: f64) -> f64 {
    let c = match s {
        Surface::Plane(_) => f64::INFINITY,
        Surface::Cyl(_, r) => cyl_aspect() * r * arc_step(*r, defl, ang),
        Surface::Cone(_, r, _) => cyl_aspect() * r.abs().max(defl) * arc_step(r.abs().max(defl), defl, ang),
        Surface::Sphere(_, r) => 3.0 * r * arc_step(*r, defl, ang),
        Surface::Torus(_, _, r) => 3.0 * r * arc_step(*r, defl, ang),
        _ => maxlen,
    };
    c.min(maxlen)
}

fn grid_shift() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NOGRIDSHIFT").is_none())
}

fn mesh(b: &GBrep, defl: f64, ang: f64, output: Output, maxlen: f64, region: Option<&[(P3, P3)]>) -> Result<Mesh, String> {
    mesh_dense(b, defl, ang, output, maxlen, region, output == Output::Labeled)
}

/// With `dense`, a boundary that crosses itself is sampled more densely.
fn mesh_dense(b: &GBrep, defl: f64, ang: f64, output: Output, maxlen: f64, region: Option<&[(P3, P3)]>, dense: bool) -> Result<Mesh, String> {
    // A face whose sampled boundary crosses itself in its parameter plane (a coarse sampling of
    // nearby edges): its edges are sampled 4 times as densely and the mesh is made again (at most
    // three times); other faces keep their sampling. Only for the labelled meshes of booleans: a
    // display mesh gained nothing, and the split's box mesh of model 2 then let through a result
    // that OCCT meshes non-manifold at the checker's deflection (results.md, r34).
    let mut mult = vec![1u32; b.edges.len()];
    let mut tries = 0;
    // Spikes of a face's boundary to turn the right way round.
    let mut spikes = vec![0u8; b.faces.len()];
    loop {
        let mut bad = Vec::new();
        match mesh_once(b, defl, ang, output, maxlen, region, &mult, &spikes, &mut bad) {
            Err(e) if dense && tries < 3 && !bad.is_empty() && edge_retry() => {
                for &(ei, _) in b.faces[bad[0]].wires.iter().flatten() {
                    mult[ei] *= 4;
                }
                tries += 1;
                if crate::budget::env_on!("BZK_DEBUG_TESS") {
                    eprintln!("tess retry {tries}: {e} (face {})", bad[0]);
                }
            }
            // Reached only when sampling the edges more densely did not help: their sampling is as before then.
            Err(_) if dense && output != Output::Labeled && bad.first().is_some_and(|&f| spikes[f] != SMOOTH) => {
                let f = bad[0];
                spikes[f] = if spikes[f] < 3 { spikes[f] + 1 } else { SMOOTH };
                b.faces[f].wires.iter().flatten().for_each(|&(ei, _)| mult[ei] = 1);
            }
            r => return r,
        }
    }
}

/// How much more densely the edges of a face have to be sampled for display, or how many of its spikes
/// turned, for its boundary not to cross itself; None if nothing helps.
fn remedy(b: &GBrep, f: usize, defl: f64, ang: f64) -> Option<(u32, u8)> {
    let face = crate::gbrep::part(b, &[f]);
    [(4, 0), (16, 0), (1, 1), (1, 2), (1, 3), (1, SMOOTH), (1, SPLIT)].into_iter().find(|&(m, s)| {
        mesh_once(&face, defl, ang, Output::Display, f64::INFINITY, None, &vec![m; face.edges.len()], &[s], &mut Vec::new()).is_ok()
    })
}

/// Instead of a number of spikes: the boundary is cut where it crosses itself.
const SPLIT: u8 = 254;
/// Not drawn at all.
const LEFT_OUT: u8 = 253;

/// Cuts the sides that cross or touch each other where they do. `put` makes the mesh point of a new
/// corner. Sides that then lie on each other in pairs enclose nothing and are left out. False if
/// there was nothing to cut.
fn split_crossings(verts: &mut Vec<TV>, sides: &mut Vec<[usize; 2]>, put: &mut dyn FnMut(Point2<f64>) -> u32) -> bool {
    let turn = |a: Point2<f64>, b: Point2<f64>, c: Point2<f64>| robust::orient2d(robust::Coord { x: a.x, y: a.y }, robust::Coord { x: b.x, y: b.y }, robust::Coord { x: c.x, y: c.y });
    let ends = |s: [usize; 2], verts: &[TV]| (verts[s[0]].p, verts[s[1]].p);
    // From left to right, each with those that begin before it ends.
    let mut order: Vec<usize> = (0..sides.len()).collect();
    let left = |s: usize| { let (a, b) = ends(sides[s], verts); a.x.min(b.x) };
    order.sort_by(|&i, &j| left(i).total_cmp(&left(j)));
    let mut place: crate::fxhash::FxMap<[u64; 2], usize> = verts.iter().enumerate().map(|(i, v)| ([v.p.x.to_bits(), v.p.y.to_bits()], i)).collect();
    let mut cuts: Vec<Vec<(f64, usize)>> = vec![Vec::new(); sides.len()];
    let mut any = false;
    for n in 0..order.len() {
        let i = order[n];
        let (a, b) = ends(sides[i], verts);
        for &j in &order[n + 1..] {
            let (c, d) = ends(sides[j], verts);
            if c.x.min(d.x) > a.x.max(b.x) {
                break;
            }
            if c.y.min(d.y) > a.y.max(b.y) || c.y.max(d.y) < a.y.min(b.y) || sides[i].iter().all(|v| sides[j].contains(v)) {
                continue;
            }
            let (sc, sd, sa, sb) = (turn(a, b, c), turn(a, b, d), turn(c, d, a), turn(c, d, b));
            // An end of one on the other, between that one's ends.
            for (s, v, on, (p, q)) in [(i, sides[j][0], sc, (a, b)), (i, sides[j][1], sd, (a, b)), (j, sides[i][0], sa, (c, d)), (j, sides[i][1], sb, (c, d))] {
                let r = verts[v].p;
                let t = if (q.x - p.x).abs() > (q.y - p.y).abs() { (r.x - p.x) / (q.x - p.x) } else { (r.y - p.y) / (q.y - p.y) };
                if on == 0.0 && t > 0.0 && t < 1.0 {
                    cuts[s].push((t, v));
                    any = true;
                }
            }
            if !(sc * sd < 0.0 && sa * sb < 0.0) {
                continue;
            }
            let (t, u) = (sa / (sa - sb), sc / (sc - sd));
            let p = Point2::new(a.x + t * (b.x - a.x), a.y + t * (b.y - a.y));
            let v = *place.entry([p.x.to_bits(), p.y.to_bits()]).or_insert_with(|| {
                verts.push(TV { p, g: put(p) });
                verts.len() - 1
            });
            cuts[i].push((t, v));
            cuts[j].push((u, v));
            any = true;
        }
    }
    let mut out = Vec::with_capacity(sides.len());
    for (s, mut c) in sides.iter().zip(cuts) {
        c.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut from = s[0];
        for v in c.into_iter().map(|x| x.1).chain([s[1]]) {
            if from != v {
                out.push([from, v]);
            }
            from = v;
        }
    }
    let ends = |s: &[usize; 2]| (s[0].min(s[1]), s[0].max(s[1]));
    let mut times: crate::fxhash::FxMap<(usize, usize), usize> = Default::default();
    out.iter().for_each(|s| *times.entry(ends(s)).or_default() += 1);
    out.retain(|s| std::mem::replace(times.get_mut(&ends(s)).unwrap(), 0) % 2 == 1);
    *sides = out;
    any
}

/// Instead of a number of spikes: the points crowded together are spread.
const SMOOTH: u8 = 255;

/// Spreads the points of a boundary that crowd within `reach` along the ways in and out of the place, in
/// order: a parameter curve that overshoots a corner by a rounding error and comes back crosses the
/// next edge there and itself. In the parameter plane only: the mesh keeps the points of the edges.
fn spread(poly: &mut [(P2, u32)], scale: [f64; 2], reach: f64) {
    let n = poly.len();
    let apart = |a: P2, b: P2| ((a[0] - b[0]) * scale[0]).hypot((a[1] - b[1]) * scale[1]);
    let near = |p: &[(P2, u32)], k: usize| p[k % n].0 != p[(k + 1) % n].0 && apart(p[k % n].0, p[(k + 1) % n].0) < reach;
    let Some(first) = (0..n).find(|&k| !near(poly, k)) else { return };
    let mut k = first + 1;
    while k < first + n {
        let mut end = k;
        while end < first + n && near(poly, end) && apart(poly[k % n].0, poly[(end + 1) % n].0) < reach {
            end += 1;
        }
        if end > k + 1 && end < first + n {
            // The one in the middle stays, the others lie evenly on the way to the neighbour on their side.
            let mid = (k + end) / 2;
            let c = poly[mid % n].0;
            for (from, side) in [(poly[(k - 1) % n].0, k..mid), (poly[(end + 1) % n].0, mid + 1..end + 1)] {
                let l = apart(from, c);
                let step = (reach / l).min(0.5) / side.len().max(1) as f64;
                for i in side {
                    let w = step * i.abs_diff(mid) as f64;
                    poly[i % n].0 = [c[0] + w * (from[0] - c[0]), c[1] + w * (from[1] - c[1])];
                }
            }
        }
        k = end + 1;
    }
}

/// Turns the first spike that lies inside out the right way round: where a boundary runs past a corner and
/// back beside itself, its two sides may cross in the parameter plane by less than the edges are exact, and no
/// triangulation has them both. The points of the spike are mirrored at its axis, in the parameter
/// plane only (the mesh keeps the points of the edges), if none moves by more than `tol` on the
/// surface. False if there is no such spike.
fn unfold(surf: &Surface, polys: &mut [Vec<(P2, u32)>], tol: f64) -> bool {
    let side = |a: P2, b: P2, c: P2| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    for p in polys.iter_mut() {
        let n = p.len();
        let at = |p: &[(P2, u32)], k: usize| p[k % n].0;
        for i in 0..n {
            // Short spikes only: the search stays linear in the boundary.
            for j in i + 2..i + 24.min(n - 1) {
                let (a, b, c, d) = (at(p, i), at(p, i + 1), at(p, j), at(p, j + 1));
                let (s, t) = (side(c, d, a), side(c, d, b));
                if !(s * t < 0.0 && side(a, b, c) * side(a, b, d) < 0.0) {
                    continue;
                }
                let w = s / (s - t);
                let x = [a[0] + w * (b[0] - a[0]), a[1] + w * (b[1] - a[1])];
                let far = |k: &usize| { let q = at(p, *k); (q[0] - x[0]).hypot(q[1] - x[1]) };
                let Some(tip) = (i + 1..=j).max_by(|k, l| far(k).total_cmp(&far(l))) else { continue };
                let q = at(p, tip);
                let (e, l2) = ([q[0] - x[0], q[1] - x[1]], (q[0] - x[0]).powi(2) + (q[1] - x[1]).powi(2));
                if l2 == 0.0 {
                    continue;
                }
                let mirrored: Vec<P2> = (i + 1..=j).map(|k| {
                    let r = at(p, k);
                    let o = [r[0] - x[0], r[1] - x[1]];
                    let f = 2.0 * (o[0] * e[0] + o[1] * e[1]) / l2;
                    [x[0] + f * e[0] - o[0], x[1] + f * e[1] - o[1]]
                }).collect();
                let near = |(k, m): (usize, &P2)| { let r = at(p, i + 1 + k); dist(surf.at(r[0], r[1]), surf.at(m[0], m[1])) <= tol };
                if !mirrored.iter().enumerate().all(near) {
                    continue;
                }
                for (k, m) in mirrored.into_iter().enumerate() {
                    p[(i + 1 + k) % n].0 = m;
                }
                return true;
            }
        }
    }
    false
}

/// For debugging: which chords of a face's boundary cross.
fn print_crossings(polys: &[Vec<(P2, u32)>], fi: usize) {
    let segs: Vec<(P2, P2)> = polys.iter().flat_map(|p| (0..p.len()).map(move |i| (p[i].0, p[(i + 1) % p.len()].0))).collect();
    let side = |a: P2, b: P2, c: P2| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    for i in 0..segs.len() {
        for j in 0..i {
            let ((a, b), (c, d)) = (segs[i], segs[j]);
            if side(a, b, c) * side(a, b, d) < 0.0 && side(c, d, a) * side(c, d, b) < 0.0 {
                eprintln!("face {fi} of {} chords: {i} {a:?} {b:?} crosses {j} {c:?} {d:?}", segs.len());
            }
        }
    }
}

/// A place where a boolean's mesh must be finer than its level: triangles and boundary
/// samples within r of c are cut to sides of at most h and to deflection d.
#[derive(Clone, Copy, Debug)]
pub struct Spot {
    pub c: P3,
    pub r: f64,
    pub h: f64,
    pub d: f64,
}

thread_local! {
    static SPOTS: std::cell::RefCell<Vec<Spot>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Runs f with the labelled meshes refined at the spots.
pub fn with_spots<T>(spots: &[Spot], f: impl FnOnce() -> T) -> T {
    let old = SPOTS.with(|c| c.replace(spots.to_vec()));
    let r = f();
    SPOTS.with(|c| *c.borrow_mut() = old);
    r
}

pub(crate) fn seg_point_dist(a: P3, b: P3, p: P3) -> f64 {
    let ab = sub(b, a);
    let l2 = dot(ab, ab);
    let t = if l2 > 0.0 { (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
    dist(add(a, mul(ab, t)), p)
}

// A straight chord in UV need not follow the intersection curve in space.
// Refining the incident triangles cannot move a constrained edge. Subdivide
// the shared samples first, measuring just the surface bending so a fixed
// mismatch between the edge and its parameter curve cannot force a retry.
fn trim_samples(ts: Vec<f64>, pc: &PCurve, surf: &Surface, defl: f64) -> Result<Vec<f64>, String> {
    let mut out = Vec::with_capacity(ts.len());
    out.push(ts[0]);
    let mut stack = Vec::new();
    for w in ts.windows(2) {
        stack.push((w[0], w[1], 0));
        while let Some((a, b, depth)) = stack.pop() {
            let (u, v) = (pc.at(a), pc.at(b));
            let p = surf.at((u[0] + v[0]) * 0.5, (u[1] + v[1]) * 0.5);
            if seg_point_dist(surf.at(u[0], u[1]), surf.at(v[0], v[1]), p) <= defl {
                out.push(b);
            } else {
                let t = (a + b) * 0.5;
                if depth == 8 || t == a || t == b {
                    return Err("tessellate: trim exceeds deflection".into());
                }
                stack.push((t, b, depth + 1));
                stack.push((a, t, depth + 1));
            }
        }
    }
    Ok(out)
}

fn edge_retry() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_EDGE_RETRY").is_none())
}

// A single full circular rim has no holes. Keep the same samples as the
// adjoining wall and check every sector before adding the centre.
fn display_disc(m: &mut Mesh, b: &GBrep, p: &[(P2, u32)], fi: usize) -> bool {
    let f = &b.faces[fi];
    let Surface::Plane(plane) = f.surf else { return false };
    let [wire] = f.wires.as_slice() else { return false };
    let [(ei, _)] = wire.as_slice() else { return false };
    let edge = &b.edges[*ei];
    let Some(Curve::Circle { ax, r }) = &edge.curve else { return false };
    if edge.v0 != edge.v1 || p.len() < 3 || !(*r > 0.)
        || (edge.t1 - edge.t0 - std::f64::consts::TAU).abs() > 1e-12
        || dot(ax.z, plane.z).abs() < 1. - 1e-12 {
        return false;
    }
    let q = sub(ax.o, plane.o);
    let uv = [dot(q, plane.x), dot(q, plane.y)];
    let pos = f.surf.at(uv[0], uv[1]);
    if dist(pos, ax.o) > 1e-10 * r { return false; }
    for i in 0..p.len() {
        let a = sub(m.pos[p[i].1 as usize], pos);
        let b = sub(m.pos[p[(i + 1) % p.len()].1 as usize], pos);
        if !(dot(cross(a, b), plane.z) > 0.) || (len(a) - r).abs() > 1e-10 * r
            || dot(a, plane.z).abs() > 1e-10 * r {
            return false;
        }
    }
    let centre = (uv, m.pos.len() as u32);
    m.pos.push(pos);
    for i in 0..p.len() {
        let mut t = [centre, p[i], p[(i + 1) % p.len()]];
        if f.rev { t.swap(1, 2); }
        m.idx.extend(t.map(|x| x.1));
        m.tri_uv.push(t.map(|x| x.0));
        m.tri_face.push(fi as u32);
    }
    true
}

// A rectangular cylinder in UV with the same regular samples on all
// four sides needs only the cells between them. The perimeter check
// excludes holes, partial rows and any unequal samples at a seam.
fn cylinder_grid(m: &mut Mesh, p: &[(P2, u32)], bb: [f64; 4], f: &GFace, fi: usize, defl: f64, ang: f64, cap: f64, display: bool) -> bool {
    let Surface::Cyl(_, r) = f.surf else { return false };
    let strip = display && cap == f64::INFINITY;
    if (!strip && !cap.is_finite()) || cap <= 0.0 || r <= 0.0 {
        return false;
    }
    let (width, height) = (bb[2] - bb[0], bb[3] - bb[1]);
    let du = arc_step(r, defl, ang).min(cap / r);
    let nx = (width / du).ceil() as usize;
    let ny = if strip { 1 } else { (height / cap).ceil() as usize };
    if !(2..=400).contains(&nx) || (!strip && (!(2..=400).contains(&ny) || nx * ny < 512))
        || p.len() != 2 * (nx + ny)
    {
        return false;
    }
    let (dx, dy) = (width / nx as f64, height / ny as f64);
    let coord = |i: usize, j: usize| [bb[0] + dx * i as f64, bb[1] + dy * j as f64];
    let close = |a: P2, b: P2| (a[0] - b[0]).abs() < 1e-8 * dx && (a[1] - b[1]).abs() < 1e-8 * dy;
    let Some(start) = p.iter().position(|v| close(v.0, coord(0,0))) else { return false };
    let edge = |k: usize| p[(k + start) % p.len()];
    for k in 0..p.len() {
        let (i, j) = if k < nx { (k, 0) }
            else if k < nx + ny { (nx, k - nx) }
            else if k < 2 * nx + ny { (2 * nx + ny - k, ny) }
            else { (0, p.len() - k) };
        if !close(edge(k).0, coord(i, j)) {
            return false;
        }
    }
    if strip {
        // Only a full turn with the same seam on both sides. A partial
        // trim may follow the rectangle in UV while its 3D edges depart.
        if (width - std::f64::consts::TAU).abs() > 1e-10
            || edge(0).1 != edge(nx).1 || edge(nx + 1).1 != edge(2 * nx + 1).1
            || p.iter().any(|&([u, v], id)| dist(f.surf.at(u, v), m.pos[id as usize]) > 1e-10 * r)
        {
            return false;
        }
    }
    let mut row = vec![([0., 0.], 0); nx + 1];
    for j in 0..=ny {
        let mut left = row[0];
        for i in 0..=nx {
            let v = if j == 0 { edge(i) }
                else if j == ny { edge(2 * nx + ny - i) }
                else if i == 0 { edge(p.len() - j) }
                else if i == nx { edge(nx + j) }
                else {
                    let uv = coord(i, j);
                    let g = m.pos.len() as u32;
                    m.pos.push(f.surf.at(uv[0], uv[1]));
                    (uv, g)
                };
            if i > 0 && j > 0 {
                for mut t in [[left, row[i], v], [left, v, row[i - 1]]] {
                    if f.rev { t.swap(1, 2); }
                    m.idx.extend(t.map(|x| x.1));
                    m.tri_uv.push(t.map(|x| x.0));
                    m.tri_face.push(fi as u32);
                }
            }
            left = row[i];
            row[i] = v;
        }
    }
    true
}

/// A face straight along v whose boundary is one lower and one upper line, each forward in u: their
/// points are joined in the order of u, without points of its own. A triangle's sides then span no
/// more of u than the boundary's steps, so they stay as close to the surface, and no side can cross
/// a line that lies below or above all of it.
/// A boolean's mesh takes such long triangles only on an elliptical wall, point over point.
fn ruled_strip(m: &mut Mesh, p: &[(P2, u32)], f: &GFace, fi: usize, defl: f64, ang: f64, output: Output) -> bool {
    let labels = output == Output::Labeled;
    if labels && !matches!(&f.surf, Surface::Extrusion(c, _) if matches!(**c, Curve::Ellipse { .. })) {
        return false;
    }
    let widest = match &f.surf {
        Surface::Cyl(_, r) => arc_step(*r, defl, ang),
        Surface::Cone(_, r, al) => arc_step(p.iter().map(|q| (r + q.0[1] * al.sin()).abs()).fold(0.0, f64::max), defl, ang),
        Surface::Extrusion(..) => f64::INFINITY,
        _ => return false,
    };
    let n = p.len();
    if n < 3 {
        return false;
    }
    let (lo, hi) = p.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), q| (a.min(q.0[0]), b.max(q.0[0])));
    let eps = 1e-9 * (hi - lo);
    let turn: f64 = (0..n).map(|k| (p[k].0, p[(k + 1) % n].0)).map(|(a, b)| a[0] * b[1] - a[1] * b[0]).sum();
    // Counterclockwise, from the lower of the points at the left end.
    let at = |k: usize| if turn > 0.0 { p[k % n] } else { p[n - 1 - k % n] };
    let left = |k: usize| at(k).0[0] <= lo + eps;
    let right = |k: usize| at(k).0[0] >= hi - eps;
    if (0..n).filter(|&k| left(k)).count() > 2 || (0..n).filter(|&k| right(k)).count() > 2 {
        return false;
    }
    let Some(start) = (0..n).find(|&k| left(k) && !left(k + 1)) else { return false };
    let q: Vec<(P2, u32)> = (start..=start + n).map(at).collect();
    let Some(r0) = (0..n).find(|&k| right(start + k)) else { return false };
    let r1 = if right(start + r0 + 1) { r0 + 1 } else { r0 };
    let below = &q[..=r0];
    let mut above: Vec<(P2, u32)> = q[r1..if left(start + n - 1) { n } else { n + 1 }].to_vec();
    above.reverse();
    let above = &above[..];
    // Lines that climb no more than a mitre does, or point over point: the points of a steeper one
    // are close together in u, and the triangles fanning out from them leave the surface beside it.
    let gentle = |line: &[(P2, u32)]| line.windows(2).all(|w| (w[1].0[1] - w[0].0[1]).abs() <= 0.72 * dist(m.pos[w[0].1 as usize], m.pos[w[1].1 as usize]));
    let paired = below.len() == above.len() && below.iter().zip(above).all(|(a, b)| (a.0[0] - b.0[0]).abs() <= eps);
    // Where the lines meet in a point the face runs out beside its neighbour, too close for long triangles.
    let pointed = below[0].1 == above[0].1 || below[below.len() - 1].1 == above[above.len() - 1].1;
    if !paired && (labels || pointed || !gentle(below) || !gentle(above)) {
        return false;
    }
    for line in [below, above] {
        for w in line.windows(2) {
            let du = w[1].0[0] - w[0].0[0];
            if !(du > 0.0 && du <= 1.01 * widest) {
                return false;
            }
            if matches!(f.surf, Surface::Extrusion(..)) {
                let mid = f.surf.at(0.5 * (w[0].0[0] + w[1].0[0]), 0.5 * (w[0].0[1] + w[1].0[1]));
                if seg_point_dist(m.pos[w[0].1 as usize], m.pos[w[1].1 as usize], mid) > defl {
                    return false;
                }
            }
        }
    }
    // The lower line is below the upper one at every point of either.
    let height = |line: &[(P2, u32)], u: f64| {
        let k = line.partition_point(|x| x.0[0] < u).clamp(1, line.len() - 1);
        let (a, b) = (line[k - 1].0, line[k].0);
        a[1] + (b[1] - a[1]) * ((u - a[0]) / (b[0] - a[0])).clamp(0.0, 1.0)
    };
    let inner = |x: &&(P2, u32)| x.0[0] > lo + eps && x.0[0] < hi - eps;
    if below.iter().filter(inner).any(|x| height(above, x.0[0]) <= x.0[1]) || above.iter().filter(inner).any(|x| height(below, x.0[0]) >= x.0[1])
        || below[0].0[1] > above[0].0[1] || below[below.len() - 1].0[1] > above[above.len() - 1].0[1]
    {
        return false;
    }
    let (mut i, mut j) = (0, 0);
    while i + 1 < below.len() || j + 1 < above.len() {
        let mut t = if j + 1 == above.len() || i + 1 < below.len() && below[i + 1].0[0] <= above[j + 1].0[0] {
            i += 1;
            [below[i - 1], below[i], above[j]]
        } else {
            j += 1;
            [below[i], above[j], above[j - 1]]
        };
        if t[0].1 == t[1].1 || t[1].1 == t[2].1 || t[2].1 == t[0].1 {
            continue;
        }
        if f.rev {
            t.swap(1, 2);
        }
        m.idx.extend(t.map(|v| v.1));
        if output != Output::Plain {
            m.tri_uv.push(t.map(|v| v.0));
        }
        m.tri_face.push(fi as u32);
    }
    true
}

#[allow(clippy::too_many_arguments)]
/// The time budget, looked at now and then while a triangulation grows.
fn in_time(n: usize) -> Result<(), String> {
    if n % 1024 == 0 { crate::budget::check("tessellate") } else { Ok(()) }
}

fn mesh_once(b: &GBrep, defl: f64, ang: f64, output: Output, maxlen: f64, region: Option<&[(P3, P3)]>, mult: &[u32], spikes: &[u8], bad: &mut Vec<usize>) -> Result<Mesh, String> {
    // A boolean's mesh: short triangles, refined at spots.
    let labels = output == Output::Labeled;
    // Corners' parameters wanted.
    let uvs = output != Output::Plain;
    let mut m = Mesh::default();
    m.pos.extend(b.verts.iter().map(|v| v.p));
    // Per face, the longest triangle side wanted (labelled meshes only); faces whose box misses
    // every region box (the other solid's faces) need no cap: no intersection runs on them.
    let fcap: Vec<f64> = b
        .faces
        .iter()
        .enumerate()
        .map(|(fi, f)| {
            if !labels {
                return f64::INFINITY;
            }
            if let Some(boxes) = region {
                let (lo, hi) = face_box(b, fi);
                if !boxes.iter().any(|(rl, rh)| (0..3).all(|k| hi[k] >= rl[k] && lo[k] <= rh[k])) {
                    return f64::INFINITY;
                }
            }
            face_cap(&f.surf, defl, ang, maxlen)
        })
        .collect();
    // Per edge, the shortest triangle side wanted on its faces (labelled meshes only).
    let mut ecap = vec![f64::INFINITY; b.edges.len()];
    if labels {
        for (fi, f) in b.faces.iter().enumerate() {
            let c = fcap[fi];
            for &(e, _) in f.wires.iter().flatten() {
                ecap[e] = ecap[e].min(c);
            }
        }
    }
    let spots: Vec<Spot> = if labels { SPOTS.with(|c| c.borrow().clone()) } else { Vec::new() };
    let pole: Vec<Option<(usize, usize)>> = (0..b.faces.len()).map(|fi| pole_rows(b, fi, ang)).collect();
    // Edge samples: parameters and mesh indices.
    let mut es: Vec<(Vec<f64>, Vec<u32>)> = Vec::with_capacity(b.edges.len());
    for (ei, e) in b.edges.iter().enumerate() {
        let ts = match &e.curve {
            Some(c) if ecap[ei].is_finite() => {
                // Subdivide each sampled interval to the faces' wanted length.
                let base = sample(c, e.t0, e.t1, defl, ang);
                let mut ts = vec![base[0]];
                for w in base.windows(2) {
                    let l = dist(c.at(w[0]), c.at(w[1]));
                    let n = (l / ecap[ei]).ceil().clamp(1.0, 1000.0) as usize;
                    for k in 1..=n {
                        ts.push(w[0] + (w[1] - w[0]) * k as f64 / n as f64);
                    }
                }
                ts
            }
            Some(c) => sample(c, e.t0, e.t1, defl, ang),
            // A spline surface's collapsed boundary line: samples at the face's grid rows across
            // it (pole_rows), so the rows fan out to the pole one by one.
            None if e.pcs.len() == 1 && pole[e.pcs[0].0].is_some() => {
                let n = pole[e.pcs[0].0].unwrap().1;
                (0..=n).map(|i| e.t0 + (e.t1 - e.t0) * i as f64 / n as f64).collect()
            }
            None => {
                let n = ((e.t1 - e.t0) / ang).ceil().max(1.0) as usize;
                (0..=n).map(|i| e.t0 + (e.t1 - e.t0) * i as f64 / n as f64).collect()
            }
        };
        let ts = if mult[ei] > 1 {
            let k = mult[ei] as usize;
            let mut out = vec![ts[0]];
            for w in ts.windows(2) {
                for j in 1..=k {
                    out.push(if j == k { w[1] } else { w[0] + (w[1] - w[0]) * j as f64 / k as f64 });
                }
            }
            out
        } else {
            ts
        };
        // Near a spot: intervals cut to its side length.
        let ts = match (&e.curve, labels && !spots.is_empty()) {
            (Some(c), true) => {
                let mut out = vec![ts[0]];
                for w in ts.windows(2) {
                    let (p0, p1) = (c.at(w[0]), c.at(w[1]));
                    let l = dist(p0, p1);
                    let mut h = f64::INFINITY;
                    for sp in &spots {
                        if seg_point_dist(p0, p1, sp.c) < sp.r + 0.5 * l {
                            h = h.min(sp.h);
                        }
                    }
                    let n = if h.is_finite() { (l / h).ceil().clamp(1.0, 4096.0) as usize } else { 1 };
                    for j in 1..=n {
                        out.push(if j == n { w[1] } else { w[0] + (w[1] - w[0]) * j as f64 / n as f64 });
                    }
                }
                out
            }
            _ => ts,
        };
        // A short meridian seam can otherwise collapse onto a cap chord.
        let mut ts = ts;
        if ts.len() == 2 && matches!(e.curve, Some(Curve::Circle { .. }))
            && e.pcs.iter().any(|(fi, _, pc)| pc.is_some() && matches!(b.faces[*fi].surf, Surface::Torus(..)))
        {
            ts.insert(1, (e.t0 + e.t1) * 0.5);
        }
        if matches!(e.curve, Some(Curve::Nurbs(_))) {
            for (fi, pc, _) in &e.pcs {
                let surf = &b.faces[*fi].surf;
                if matches!(surf, Surface::Torus(..)) {
                    ts = trim_samples(ts, pc, surf, defl)?;
                }
            }
        }
        let mut gi = Vec::with_capacity(ts.len());
        for (k, &t) in ts.iter().enumerate() {
            if k == 0 {
                gi.push(e.v0 as u32);
            } else if k == ts.len() - 1 {
                gi.push(e.v1 as u32);
            } else {
                match &e.curve {
                    Some(c) => {
                        m.pos.push(c.at(t));
                        gi.push((m.pos.len() - 1) as u32);
                    }
                    None => gi.push(e.v0 as u32),
                }
            }
        }
        if output == Output::Labeled {
            for k in 1..ts.len() {
                let (a, c) = (gi[k - 1], gi[k]);
                if a == c {
                    continue;
                }
                let key = if a < c { (a, c, ts[k - 1], ts[k]) } else { (c, a, ts[k], ts[k - 1]) };
                let ei = es.len() as u32;
                m.seg_edge
                    .entry((key.0, key.1))
                    .and_modify(|v| if v.0 != ei { v.0 = u32::MAX })
                    .or_insert((ei, key.2, key.3));
            }
        }
        es.push((ts, gi));
    }
    // Planes do not require parameter curves. Index their edges once.
    let mut plane_of = Vec::new();
    if b.faces.iter().any(|f| matches!(f.surf, Surface::Torus(..))) {
        plane_of.resize(b.edges.len(), None);
        for (fi, f) in b.faces.iter().enumerate() {
            if matches!(f.surf, Surface::Plane(_)) {
                for &(ei, _) in f.wires.iter().flatten() {
                    plane_of[ei] = Some(fi);
                }
            }
        }
    }
    let shared = m.pos.len();
    let dbg = crate::budget::env_on!("BZK_DEBUG_TESS");
    'faces: for (fi, f) in b.faces.iter().enumerate() {
        crate::budget::check("tessellate")?;
        if spikes[fi] == LEFT_OUT {
            continue;
        }
        let t_face = std::time::Instant::now();
        let n_before = m.pos.len();
        let surf = &f.surf;
        let plane = if let Surface::Plane(a) = surf { Some(*a) } else { None };
        // Boundary polygons in parameter space with mesh indices.
        let mut polys: Vec<Vec<(P2, u32)>> = Vec::with_capacity(f.wires.len());
        for w in &f.wires {
            let mut poly: Vec<(P2, u32)> = Vec::new();
            for &(e, fw) in w {
                let ed = &b.edges[e];
                let (ts, gi) = &es[e];
                let pc = match plane {
                    Some(_) => None,
                    None => {
                        let (_, p1, p2) = ed.pcs.iter().find(|x| x.0 == fi).ok_or("tessellate: missing parameter curve")?;
                        Some(if !fw && p2.is_some() { p2.as_ref().unwrap() } else { p1 })
                    }
                };
                let n = ts.len();
                for k in 0..n {
                    let j = if fw { k } else { n - 1 - k };
                    if k == 0 && !poly.is_empty() {
                        continue;
                    }
                    let uv = match (pc, plane) {
                        (Some(pc), _) => pc.at(ts[j]),
                        (None, Some(a)) => {
                            let q = sub(m.pos[gi[j] as usize], a.o);
                            [dot(q, a.x), dot(q, a.y)]
                        }
                        _ => unreachable!(),
                    };
                    poly.push((uv, gi[j]));
                }
            }
            // The last point closes onto the first.
            if poly.len() > 1 && poly.last().unwrap().1 == poly[0].1 {
                poly.pop();
            }
            if poly.len() >= 2 {
                polys.push(poly);
            }
        }
        if polys.is_empty() {
            continue;
        }
        if spikes[fi] == SMOOTH {
            let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
            for (p, _) in polys.iter().flatten() {
                (lo, hi) = ([lo[0].min(p[0]), lo[1].min(p[1])], [hi[0].max(p[0]), hi[1].max(p[1])]);
            }
            let (su, sv) = scales(surf, [lo[0], lo[1], hi[0], hi[1]]);
            polys.iter_mut().for_each(|p| spread(p, [su, sv], 1e-2 * defl));
        }
        for _ in 0..if spikes[fi] >= LEFT_OUT { 0 } else { spikes[fi] } {
            if !unfold(surf, &mut polys, defl) {
                bad.push(fi);
                if output == Output::Display { continue 'faces }
                return Err(CROSSES.into());
            }
        }
        if output == Output::Display && spots.is_empty() && polys.len() == 1
            && display_disc(&mut m, b, &polys[0], fi)
        {
            continue;
        }
        if polys.len() == 1 && maxlen.is_infinite() && region.is_none() && spots.is_empty()
            && ruled_strip(&mut m, &polys[0], f, fi, defl, ang, output)
        {
            continue;
        }
        let mut bb = [f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
        for p in polys.iter().flatten() {
            bb = [bb[0].min(p.0[0]), bb[1].min(p.0[1]), bb[2].max(p.0[0]), bb[3].max(p.0[1])];
        }
        if uvs && spots.is_empty() && polys.len() == 1
            && cylinder_grid(&mut m, &polys[0], bb, f, fi, defl, ang, fcap[fi], output == Output::Display)
        {
            continue;
        }
        let (su, sv) = if plane.is_some() { (1.0, 1.0) } else { scales(surf, bb) };
        // Display meshes of a cylinder or cone: a triangle's deflection depends on its span in u
        // alone (the surface is straight along v), so the triangulation works where a grid cell
        // (one arc step by one row, as made below) is square: v compressed by the rows' aspect.
        // (An affine map of the parameter plane: the boundary and its constraints are kept.)
        let sv = if !labels && aniso_on() {
            let (du, _) = steps(surf, bb, defl, ang);
            let rows = |rr: f64| (row_aspect() * rr * du).max((bb[3] - bb[1]) / max_rows());
            match surf {
                Surface::Cyl(_, r) if du.is_finite() => sv * (su * du / (sv * rows(*r))).min(1.0),
                // Not down to the apex: there the u lines converge, and long rows fold over each
                // other (ctc_01, a flat cone down to its apex). A band that only tapers is fine
                // where the arc step is small: every triangle then spans a small angle.
                Surface::Cone(_, r, al) if du.is_finite() => {
                    let (r0, r1) = (r + bb[1] * al.sin(), r + bb[3] * al.sin());
                    if r0 * r1 > 0.0 && r0.abs().min(r1.abs()) >= (if du <= 0.35 && taper_on() { 1e-3 } else { 0.5 }) * r0.abs().max(r1.abs()) {
                        sv * (su * du / (sv * rows(r0.abs().max(r1.abs())))).min(1.0)
                    } else {
                        sv
                    }
                }
                _ => sv,
            }
        } else {
            sv
        };
        // spade refuses coordinates below about 1e-43 in magnitude (other than zero).
        let flush = |x: f64| if x.abs() < 1e-30 { 0.0 } else { x };
        let sc = |p: P2| Point2::new(flush(p[0] * su), flush(p[1] * sv));
        // Boundary points on a circle are exactly cocircular, which sends the in-circle tests
        // to their slow exact path; a fixed shift of 1e-9 of the face's size per mesh vertex
        // (only in this face's parameter plane: the 3D points are unchanged) avoids that.
        let eps = 1e-9 * ((bb[2] - bb[0]) * su).abs().max(((bb[3] - bb[1]) * sv).abs());
        // The shift depends on the parameters only, so points that coincide there (a pole, a
        // seam's two copies of a vertex) still coincide.
        let scb = |p: P2, _g: u32| {
            let h = (p[0].to_bits() ^ p[1].to_bits().rotate_left(29)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
            let h = h ^ (h >> 31);
            let a = (h & 0xFFFF) as f64 / 65535.0 - 0.5;
            let b = ((h >> 16) & 0xFFFF) as f64 / 65535.0 - 0.5;
            Point2::new(flush(p[0] * su + a * eps), flush(p[1] * sv + b * eps))
        };
        let mut cdt;
        let mut handles: Vec<Vec<FixedVertexHandle>> = Vec::with_capacity(polys.len());
        // Point after point a long boundary takes with the square of its length: 1.4 s of 16,000
        // points along a spring, 0.03 s all at once.
        let long = (output == Output::Display || !crate::budget::env_on!("BZK_NO_LONG_BULK")) && polys.iter().map(Vec::len).sum::<usize>() > 2000;
        if long || bulk_cdt() || spikes[fi] == SPLIT {
            // All boundary points and segments at once (spade's bulk load: sorted insertion, no
            // walks along the hull); a point repeated in the parameter plane (a pole) is one
            // vertex, the last one's mesh point, as incremental insertion would keep.
            let mut verts: Vec<TV> = Vec::new();
            let mut at: crate::fxhash::FxMap<(u64, u64), usize> = Default::default();
            for poly in &polys {
                let mut hs = Vec::with_capacity(poly.len());
                for &(uv, g) in poly {
                    let p = scb(uv, g);
                    let key = (p.x.to_bits(), p.y.to_bits());
                    let i = match at.get(&key) {
                        Some(&i) => {
                            verts[i].g = g;
                            i
                        }
                        None => {
                            verts.push(TV { p, g });
                            at.insert(key, verts.len() - 1);
                            verts.len() - 1
                        }
                    };
                    hs.push(FixedVertexHandle::from_index(i));
                }
                handles.push(hs);
            }
            let mut edges: Vec<[usize; 2]> = Vec::new();
            for hs in &handles {
                for k in 0..hs.len() {
                    let (a, b2) = (hs[k].index(), hs[(k + 1) % hs.len()].index());
                    if a != b2 {
                        edges.push([a, b2]);
                    }
                }
            }
            let mut rounds = 0;
            // A piece may cross another by its rounding: a few rounds.
            while spikes[fi] == SPLIT && rounds < 4 && split_crossings(&mut verts, &mut edges, &mut |p| {
                m.pos.push(surf.at(p.x / su, p.y / sv));
                (m.pos.len() - 1) as u32
            }) {
                rounds += 1;
            }
            let nv = verts.len();
            let mut conflict = false;
            cdt = Cdt::try_bulk_load_cdt(verts, edges, |_| conflict = true).map_err(|e| format!("tessellate: {e:?}"))?;
            if conflict || cdt.num_vertices() != nv {
                bad.push(fi);
                if crate::budget::env_on!("BZK_DEBUG_TESS") {
                    print_crossings(&polys, fi);
                }
                if output == Output::Display { continue }
                return Err(CROSSES.into());
            }
        } else {
            cdt = Cdt::new();
            if frame() {
                // A frame round all points first: a boundary inserted point after point otherwise
                // grows the convex hull at nearly every point, each insertion walking the hull.
                // The frame lies outside every constraint loop, so the faces inside are the same.
                let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
                for poly in &polys {
                    for &(uv, _) in poly {
                        let q = [uv[0] * su, uv[1] * sv];
                        for k in 0..2 {
                            lo[k] = lo[k].min(q[k]);
                            hi[k] = hi[k].max(q[k]);
                        }
                    }
                }
                if lo[0].is_finite() && lo[1].is_finite() {
                    let w = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(1e-12);
                    let (x0, y0, x1, y1) = (lo[0] - w, lo[1] - w, hi[0] + w, hi[1] + w);
                    for (x, y) in [(x0, y0), (x1, y0), (x1, y1), (x0, y1)] {
                        cdt.insert(TV { p: Point2::new(flush(x), flush(y)), g: u32::MAX }).map_err(|e| format!("tessellate: {e:?}"))?;
                    }
                }
            }
            for poly in &polys {
                let mut hs = Vec::with_capacity(poly.len());
                for &(uv, g) in poly {
                    hs.push(cdt.insert(TV { p: scb(uv, g), g }).map_err(|e| format!("tessellate: {e:?}"))?);
                }
                handles.push(hs);
            }
            for hs in &handles {
                for k in 0..hs.len() {
                    let (a, b2) = (hs[k], hs[(k + 1) % hs.len()]);
                    if a != b2 && !cdt.can_add_constraint(a, b2) {
                        bad.push(fi);
                        if crate::budget::env_on!("BZK_DEBUG_TESS") {
                            print_crossings(&polys, fi);
                        }
                        if output == Output::Display { continue 'faces }
                        return Err(CROSSES.into());
                    }
                    if a != b2 {
                        cdt.add_constraint(a, b2);
                    }
                }
            }
        }
        // This attempt is lost already: only which other boundaries cross is of use.
        if !bad.is_empty() { continue }
        let uvpolys: Vec<Vec<P2>> = polys.iter().map(|p| p.iter().map(|x| x.0).collect()).collect();
        // Next to a pole line: no inner points nearer to the line (in the parameter across it)
        // than the nearest boundary point off it. Between the line and those boundary points the
        // face is a wedge round the pole; an inner point there joins the pole on both sides of
        // a row (the same triangle twice, a fold) whatever the triangulation.
        let pole_zone: Option<(usize, f64, f64)> = pole[fi].and_then(|(free, _)| {
            let fixed = 1 - free;
            let x = f.wires.iter().flatten().find_map(|&(ei, _)| {
                let e = &b.edges[ei];
                if e.curve.is_some() {
                    return None;
                }
                match e.pcs.iter().find(|q| q.0 == fi) {
                    Some((_, PCurve::Line { o, .. }, _)) => Some(o[fixed]),
                    _ => None,
                }
            })?;
            let span = bb[2 + fixed] - bb[fixed];
            let dmin = uvpolys.iter().flatten().map(|q| (q[fixed] - x).abs()).filter(|&d| d > 1e-9 * span).fold(f64::INFINITY, f64::min);
            dmin.is_finite().then_some((fixed, x, dmin))
        });
        let in_pole_zone = |uv: P2| pole_zone.is_some_and(|(fixed, x, d)| (uv[fixed] - x).abs() < d);
        let new_point = |m: &mut Mesh, uv: P2| -> u32 {
            m.pos.push(surf.at(uv[0], uv[1]));
            (m.pos.len() - 1) as u32
        };
        // Distance of c from the surface point at uv, along the normal there.
        let off = |uv: P2, c: P3, dl: f64| -> f64 {
            let sp = surf.at(uv[0], uv[1]);
            let d = dist(sp, c);
            if d <= dl {
                return d;
            }
            let (_, a, b) = surf.d1(uv[0], uv[1]);
            let n = cross(a, b);
            let l = len(n);
            if l > 1e-9 * len(a) * len(b) { dot(sub(c, sp), n).abs() / l } else { d }
        };
        let t_bnd = t_face.elapsed().as_secs_f64() * 1e3;
        let mut t_grid = 0.0;
        let mut t_ref = 0.0;
        if plane.is_none() {
            // Interior grid, kept off the boundary.
            let (mut du, mut dv) = if !labels && edge_refine_on() { curved_steps(surf, bb, defl, ang) } else { steps(surf, bb, defl, ang) };
            let step0 = (du, dv);
            if !labels {
                // Display meshes: rows along the rulings of a cylinder or cone too, a few arc
                // steps apart; without them the boundary fans to a single middle row and the
                // refinement below repairs it centroid by centroid (thousands of points).
                // At most 16 such rows: a thin long pin needs no more.
                let a = row_aspect();
                let floor = (bb[3] - bb[1]) / max_rows();
                match surf {
                    Surface::Cyl(_, r) => dv = dv.min((a * r * du).max(floor)),
                    Surface::Cone(_, r, al) => {
                        let rmax = (r + bb[1] * al.sin()).abs().max((r + bb[3] * al.sin()).abs());
                        dv = dv.min((a * rmax * du).max(floor));
                    }
                    _ => {}
                }
            }
            if labels {
                let cap = fcap[fi];
                du = du.min(cap / su);
                dv = dv.min(cap / sv);
            }
            // For display as many rows as it takes, up to a million points: the coil of a long
            // spring needs thousands, and what the grid leaves out is mended point by point below.
            let most = if labels { 400.0 } else { 20_000.0 };
            let rows = |w: f64, d: f64| if d.is_finite() { (w / d).ceil().clamp(1.0, most) } else { 1.0 };
            let (nu, nv) = (rows(bb[2] - bb[0], du), rows(bb[3] - bb[1], dv));
            let over = if labels { 1.0 } else { (nu * nv / 1e6).sqrt().max(1.0) };
            let (mut nu, mut nv) = ((nu / over).ceil() as usize, (nv / over).ceil() as usize);
            // Rows across a pole line at its samples (a multiple of them), so that every row
            // ends at the pole on its own: one row alone into the line gets the same triangle to
            // the pole on both of its sides (a fold).
            if let Some((free, n)) = pole[fi] {
                let k = if free == 1 { &mut nv } else { &mut nu };
                *k = (*k).div_ceil(n) * n;
            }
            if nu > 1 || nv > 1 {
                let (gu, gv) = ((bb[2] - bb[0]) / nu as f64, (bb[3] - bb[1]) / nv as f64);
                let us: Vec<f64> = if nu > 1 { (1..nu).map(|i| bb[0] + gu * i as f64).collect() } else { vec![0.5 * (bb[0] + bb[2])] };
                let vs: Vec<f64> = if nv > 1 { (1..nv).map(|j| bb[1] + gv * j as f64).collect() } else { vec![0.5 * (bb[1] + bb[3])] };
                let keep = 0.3 * (if nu > 1 { gu * su } else { f64::INFINITY }).min(if nv > 1 { gv * sv } else { f64::INFINITY });
                // Boundary segments in scaled coordinates, bucketed by v for the distance test.
                let segs: Vec<(P2, P2)> = uvpolys.iter().flat_map(|p| (0..p.len()).map(move |k| ([p[k][0] * su, p[k][1] * sv], [p[(k + 1) % p.len()][0] * su, p[(k + 1) % p.len()][1] * sv]))).collect();
                // Row by row (the same tests as point_in and a scan of all segments, without the
                // cost per point): the boundary's crossings of the row, and the segments near it.
                let mut grid_pts: Vec<(usize, usize)> = Vec::new();
                // Each segment listed at the rows it can matter to (spans the row, or comes
                // within keep of it): the same segments the scans below would find, by row.
                let seg_at: Vec<(u32, u32)> = uvpolys.iter().enumerate().flat_map(|(pi, p)| (0..p.len()).map(move |i| (pi as u32, i as u32))).collect();
                let rows_of: Vec<Vec<u32>> = if row_buckets() {
                    let mut rb: Vec<Vec<u32>> = vec![Vec::new(); vs.len()];
                    let nvs = vs.len();
                    for (k, (a, b)) in segs.iter().enumerate() {
                        let (y0, y1) = (a[1].min(b[1]) - keep, a[1].max(b[1]) + keep);
                        // Rows v = vs[i]; vs is increasing: those with y0 < v*sv < y1, found by
                        // binary search (a margin of one row each way, the tests below decide).
                        let i0 = vs.partition_point(|&v| v * sv <= y0).saturating_sub(1);
                        let i1 = (vs.partition_point(|&v| v * sv < y1) + 1).min(nvs);
                        for i in i0..i1 {
                            rb[i].push(k as u32);
                        }
                    }
                    rb
                } else {
                    Vec::new()
                };
                for (iv, &v) in vs.iter().enumerate() {
                    let mut xs: Vec<f64> = Vec::new();
                    let sv_ = v * sv;
                    let near: Vec<(P2, P2)> = if row_buckets() {
                        // Crossings from the unscaled polygons (the same arithmetic as the full
                        // scan: segment k joins poly[i] and poly[i + 1], which the scan takes
                        // as (a, b) = (poly[i + 1], poly[i])).
                        for &k in &rows_of[iv] {
                            let (pi, i) = seg_at[k as usize];
                            let poly = &uvpolys[pi as usize];
                            let n = poly.len();
                            let (a, b) = (poly[(i as usize + 1) % n], poly[i as usize]);
                            if (a[1] > v) != (b[1] > v) {
                                xs.push((b[0] - a[0]) * (v - a[1]) / (b[1] - a[1]) + a[0]);
                            }
                        }
                        rows_of[iv].iter().map(|&k| segs[k as usize]).filter(|(a, b)| a[1].min(b[1]) - keep < sv_ && a[1].max(b[1]) + keep > sv_).collect()
                    } else {
                        for poly in &uvpolys {
                            let n = poly.len();
                            let mut j = n - 1;
                            for i in 0..n {
                                let (a, b) = (poly[i], poly[j]);
                                if (a[1] > v) != (b[1] > v) {
                                    xs.push((b[0] - a[0]) * (v - a[1]) / (b[1] - a[1]) + a[0]);
                                }
                                j = i;
                            }
                        }
                        segs.iter().filter(|(a, b)| a[1].min(b[1]) - keep < sv_ && a[1].max(b[1]) + keep > sv_).copied().collect()
                    };
                    xs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                    for (iu, &u) in us.iter().enumerate() {
                        // Inside: an odd number of crossings right of u (strictly greater).
                        let k = xs.partition_point(|&x| x <= u);
                        if (xs.len() - k) % 2 == 0 {
                            continue;
                        }
                        let s = [u * su, sv_];
                        if near.iter().any(|&(a, b)| seg_dist(s, a, b) < keep) {
                            continue;
                        }
                        if in_pole_zone([u, v]) {
                            continue;
                        }
                        grid_pts.push((iu, iv));
                    }
                }
                if dbg {
                    eprintln!("  face {fi} grid: bb {bb:?} su {su:e} sv {sv:e} du {du:e} dv {dv:e} nu {nu} nv {nv} keep {keep:e}: {} points", grid_pts.len());
                }
                // Inserted in the same order as before (u-major): equal Delaunay ties resolve alike.
                grid_pts.sort_unstable();
                // For display, cells clear of the boundary need no triangulation: two triangles
                // each. The triangulation gets only the points round them, and their outline as
                // constraints, which makes the region a hole for it.
                if !labels && spots.is_empty() && pole[fi].is_none() && us.len() > 2 && vs.len() > 2 && direct_cells_on() {
                    let (mu, mv) = (us.len() - 1, vs.len() - 1);
                    let at = |i: usize, j: usize| i * vs.len() + j;
                    let mut has = vec![false; us.len() * vs.len()];
                    for &(i, j) in &grid_pts {
                        has[at(i, j)] = true;
                    }
                    let mut solid = vec![false; mu * mv];
                    for i in 0..mu {
                        for j in 0..mv {
                            solid[i * mv + j] = has[at(i, j)] && has[at(i + 1, j)] && has[at(i, j + 1)] && has[at(i + 1, j + 1)];
                        }
                    }
                    // Cells a boundary segment comes into (row by row, a hair wider).
                    for poly in &uvpolys {
                        for k in 0..poly.len() {
                            let (a, b) = (poly[k], poly[(k + 1) % poly.len()]);
                            let (a, b) = if a[1] <= b[1] { (a, b) } else { (b, a) };
                            let pad = 1e-6;
                            let j0 = ((a[1] - vs[0]) / gv - pad).floor().max(0.0) as usize;
                            let j1 = ((b[1] - vs[0]) / gv + pad).floor();
                            if j1 < 0.0 {
                                continue;
                            }
                            for j in j0..=(j1 as usize).min(mv - 1) {
                                let (lo, hi) = (vs[0] + gv * (j as f64 - pad), vs[0] + gv * (j as f64 + 1.0 + pad));
                                let dv = b[1] - a[1];
                                let (t0, t1) = if dv > 0.0 { (((lo - a[1]) / dv).clamp(0.0, 1.0), ((hi - a[1]) / dv).clamp(0.0, 1.0)) } else { (0.0, 1.0) };
                                let (x0, x1) = (a[0] + (b[0] - a[0]) * t0, a[0] + (b[0] - a[0]) * t1);
                                let i0 = ((x0.min(x1) - us[0]) / gu - pad).floor().max(0.0) as usize;
                                let i1 = ((x0.max(x1) - us[0]) / gu + pad).floor();
                                if i1 < 0.0 {
                                    continue;
                                }
                                for i in i0..=(i1 as usize).min(mu - 1) {
                                    solid[i * mv + j] = false;
                                }
                            }
                        }
                    }
                    if solid.iter().any(|&x| x) {
                        let mut id = vec![u32::MAX; has.len()];
                        for &(i, j) in &grid_pts {
                            id[at(i, j)] = new_point(&mut m, [us[i], vs[j]]);
                        }
                        // The curvature behind the steps is sampled: the middle of a cell decides.
                        for i in 0..mu {
                            for j in 0..mv {
                                if !solid[i * mv + j] {
                                    continue;
                                }
                                let pt = |i: usize, j: usize| m.pos[id[at(i, j)] as usize];
                                let c = [0.5 * (us[i] + us[i + 1]), 0.5 * (vs[j] + vs[j + 1])];
                                let (d0, d1) = (off(c, mul(add(pt(i, j), pt(i + 1, j + 1)), 0.5), defl), off(c, mul(add(pt(i + 1, j), pt(i, j + 1)), 0.5), defl));
                                if d0.min(d1) > defl {
                                    solid[i * mv + j] = false;
                                } else {
                                    let (a, b, c2, d) = (id[at(i, j)], id[at(i + 1, j)], id[at(i + 1, j + 1)], id[at(i, j + 1)]);
                                    let uv = [[us[i], vs[j]], [us[i + 1], vs[j]], [us[i + 1], vs[j + 1]], [us[i], vs[j + 1]]];
                                    let two = if d0 <= d1 { [[0, 1, 2], [0, 2, 3]] } else { [[0, 1, 3], [1, 2, 3]] };
                                    for mut t in two {
                                        if f.rev { t.swap(1, 2); }
                                        if uvs {
                                            m.tri_uv.push(t.map(|k| uv[k]));
                                        }
                                        m.idx.extend(t.map(|k| [a, b, c2, d][k]));
                                        m.tri_face.push(fi as u32);
                                    }
                                }
                            }
                        }
                        let is = |i: isize, j: isize| i >= 0 && j >= 0 && (i as usize) < mu && (j as usize) < mv && solid[i as usize * mv + j as usize];
                        let mut hd: crate::fxhash::FxMap<usize, FixedVertexHandle> = Default::default();
                        for &(i, j) in &grid_pts {
                            let (x, y) = (i as isize, j as isize);
                            if is(x, y) && is(x - 1, y) && is(x, y - 1) && is(x - 1, y - 1) {
                                continue;
                            }
                            in_time(cdt.num_vertices())?;
                            let g = id[at(i, j)];
                            let uv = [us[i], vs[j]];
                            let h = cdt.insert(TV { p: if grid_shift() { scb(uv, g) } else { sc(uv) }, g }).map_err(|e| format!("tessellate: {e:?}"))?;
                            hd.insert(at(i, j), h);
                        }
                        let mut wall = |a: usize, b: usize| -> Result<(), String> {
                            let (Some(&a), Some(&b)) = (hd.get(&a), hd.get(&b)) else { return Err("tessellate: grid outline".into()) };
                            if a == b || !cdt.can_add_constraint(a, b) {
                                return Err("tessellate: grid outline meets the boundary".into());
                            }
                            cdt.add_constraint(a, b);
                            Ok(())
                        };
                        for i in 0..=mu {
                            for j in 0..=mv {
                                let (x, y) = (i as isize, j as isize);
                                if j < mv && is(x, y) != is(x - 1, y) {
                                    wall(at(i, j), at(i, j + 1))?;
                                }
                                if i < mu && is(x, y) != is(x, y - 1) {
                                    wall(at(i, j), at(i + 1, j))?;
                                }
                            }
                        }
                        grid_pts.clear();
                    }
                }
                // A regular grid is cocircular in every cell: the same tiny shift as the boundary's.
                for uv in grid_pts.into_iter().map(|(iu, iv)| [us[iu], vs[iv]]) {
                    in_time(cdt.num_vertices())?;
                    let g = new_point(&mut m, uv);
                    cdt.insert(TV { p: if grid_shift() { scb(uv, g) } else { sc(uv) }, g }).map_err(|e| format!("tessellate: {e:?}"))?;
                }
            }
            t_grid = t_face.elapsed().as_secs_f64() * 1e3;
            // A diagonal between two samples on the same planar trim lies
            // in the cap. Split it on the torus before both faces use it.
            let mut caps: crate::fxhash::FxMap<usize, crate::fxhash::FxSet<u32>> = Default::default();
            if matches!(surf, Surface::Torus(..)) {
                for &(ei, _) in f.wires.iter().flatten() {
                    if let Some(fi) = plane_of[ei] {
                        caps.entry(fi).or_default().extend(es[ei].1.iter().copied());
                    }
                }
            }
            // Refinement: split triangles whose centre leaves the surface by more than the
            // deflection.
            let (mut t_in, mut t_chk, mut t_ins) = (0.0, 0.0, 0.0);
            // Points go only into inside triangles, and edge flips never cross a constraint, so
            // the faces outside the boundary stay the same faces: found once, by their vertices.
            // A triangle that passed the test passes it again: remembered the same way.
            let key = |f: [FixedVertexHandle; 3]| {
                let mut k = [f[0].index() as u64, f[1].index() as u64, f[2].index() as u64];
                k.sort_unstable();
                (k[0] << 42) | (k[1] << 21) | k[2]
            };
            // Round 0 tests every inside triangle; later rounds only those at the points the
            // round before inserted: an insertion (and each flip it makes) creates only triangles
            // at the new point, and the others were tested already.
            let mut fresh: Vec<FixedVertexHandle> = Vec::new();
            // For display: a chord's distance from the surface along the normal (the parameters of
            // its middle may lie beside it on the surface, which is no error), and the
            // worst edge is split. Centroids alone never shorten an edge, and a triangle whose
            // centre lies on the surface can still have an edge that does not.
            let by_edge = !labels && spots.is_empty() && edge_refine_on();
            // A chord short against the steps has its sag bounded by the curvature behind them: exactly on
            // the elementary surfaces, sampled on a spline (a wider margin there).
            let near = match surf {
                Surface::Nurbs(_) => 0.25,
                // Their steps are not derived from the curvature.
                Surface::Extrusion(..) | Surface::Revolution(..) => -1.0,
                _ => 1.0,
            };
            let short = |a: Point2<f64>, b: Point2<f64>| {
                let (x, y) = ((a.x - b.x) / su / step0.0, (a.y - b.y) / sv / step0.1);
                x * x + y * y <= near
            };
            let rounds = if by_edge { 24 } else { 10 };
            for _round in 0..rounds {
                let tq = std::time::Instant::now();
                let mut cand: Vec<spade::handles::FixedFaceHandle<spade::handles::InnerTag>> = Vec::new();
                if _round == 0 {
                    let inside = inside_faces(&cdt);
                    cand.extend(cdt.inner_faces().filter(|f| inside[f.fix().index()]).map(|f| f.fix()));
                } else {
                    let mut seen: crate::fxhash::FxSet<u64> = Default::default();
                    for &h in &fresh {
                        for e in cdt.vertex(h).out_edges() {
                            if let Some(f) = e.face().as_inner() {
                                if seen.insert(key(f.vertices().map(|v| v.fix()))) {
                                    cand.push(f.fix());
                                }
                            }
                        }
                    }
                }
                fresh.clear();
                t_in += tq.elapsed().as_secs_f64() * 1e3;
                let tq = std::time::Instant::now();
                let mut adds: Vec<P2> = Vec::new();
                let mut halved: crate::fxhash::FxSet<(usize, usize)> = Default::default();
                for &fx in &cand {
                    let fh = cdt.face(fx);
                    if !caps.is_empty() {
                        for edge in fh.adjacent_edges() {
                            let (a, b) = (edge.from(), edge.to());
                            let (i, j) = (a.data().g, b.data().g);
                            if i < j && !edge.is_constraint_edge()
                                && caps.values().any(|cap| cap.contains(&i) && cap.contains(&j))
                            {
                                let (u, v) = (a.position(), b.position());
                                adds.push([(u.x + v.x) * 0.5 / su, (u.y + v.y) * 0.5 / sv]);
                            }
                        }
                    }
                    let vs = fh.vertices();
                    let p: [P3; 3] = vs.map(|v| m.pos[v.data().g as usize]);
                    let c3 = mul(add(add(p[0], p[1]), p[2]), 1.0 / 3.0);
                    let cuv = {
                        let q = vs.iter().fold([0.0, 0.0], |a, v| [a[0] + v.position().x, a[1] + v.position().y]);
                        [q[0] / 3.0 / su, q[1] / 3.0 / sv]
                    };
                    if by_edge {
                        if in_pole_zone(cuv) {
                            continue;
                        }
                        let mut worst: Option<(f64, P2, (usize, usize))> = None;
                        let mut long = false;
                        for e in fh.adjacent_edges() {
                            let (a, b) = (e.from(), e.to());
                            if short(a.position(), b.position()) {
                                continue;
                            }
                            long = true;
                            if e.is_constraint_edge() {
                                continue;
                            }
                            let mid = [(a.position().x + b.position().x) * 0.5 / su, (a.position().y + b.position().y) * 0.5 / sv];
                            let c = mul(add(m.pos[a.data().g as usize], m.pos[b.data().g as usize]), 0.5);
                            let d = off(mid, c, defl);
                            if d > defl && worst.is_none_or(|w| d > w.0) {
                                let (i, j) = (a.fix().index(), b.fix().index());
                                worst = Some((d, mid, (i.min(j), i.max(j))));
                            }
                        }
                        if dbg && _round + 1 == rounds {
                            let q: Vec<_> = vs.iter().map(|v| [v.position().x / su, v.position().y / sv]).collect();
                            let l: Vec<_> = fh.adjacent_edges().iter().map(|e| (e.is_constraint_edge(), dist(m.pos[e.from().data().g as usize], m.pos[e.to().data().g as usize]), off([(e.from().position().x + e.to().position().x) * 0.5 / su, (e.from().position().y + e.to().position().y) * 0.5 / sv], mul(add(m.pos[e.from().data().g as usize], m.pos[e.to().data().g as usize]), 0.5), 0.0))).collect();
                            if worst.is_some() || off(cuv, c3, defl) > defl { eprintln!("    left {q:?} centre {:e} edges {l:?}", off(cuv, c3, defl)); }
                        }
                        if let Some((_, mid, k)) = worst {
                            if halved.insert(k) {
                                adds.push(mid);
                            }
                        } else if long && off(cuv, c3, defl) > defl {
                            adds.push(cuv);
                        }
                        continue;
                    }
                    let s3 = surf.at(cuv[0], cuv[1]);
                    // Near a spot: its deflection and side length.
                    let mut dl = defl;
                    if !spots.is_empty() {
                        let side = dist(p[0], p[1]).max(dist(p[1], p[2])).max(dist(p[2], p[0]));
                        for sp in &spots {
                            if dist(c3, sp.c) < sp.r + side {
                                dl = dl.min(sp.d);
                                if side > sp.h {
                                    dl = -1.0;
                                }
                            }
                        }
                    }
                    if dist(s3, c3) > dl && !in_pole_zone(cuv) {
                        if dbg && _round == 0 && adds.len() < 6 {
                            let uvs: Vec<[f64; 2]> = vs.iter().map(|v| [v.position().x / su, v.position().y / sv]).collect();
                            eprintln!("    bad tri {uvs:?} dev {:e}", dist(s3, c3));
                        }
                        // Not on a constraint edge: the centroid is strictly inside the triangle.
                        adds.push(cuv);
                    }
                }
                t_chk += tq.elapsed().as_secs_f64() * 1e3;
                if dbg {
                    eprintln!("  face {fi} refine round {_round}: {} adds", adds.len());
                }
                if adds.is_empty() {
                    break;
                }
                let tq = std::time::Instant::now();
                if sort_adds() {
                    // Nearby points one after another: each insertion's search starts at the last.
                    let (lo, w) = ([bb[0], bb[1]], [(bb[2] - bb[0]).max(1e-300), (bb[3] - bb[1]).max(1e-300)]);
                    let cell = |p: &P2| {
                        let x = (((p[0] - lo[0]) / w[0]).clamp(0.0, 1.0) * 1023.0) as u32;
                        let y = (((p[1] - lo[1]) / w[1]).clamp(0.0, 1.0) * 1023.0) as u32;
                        hilbert(x, y)
                    };
                    adds.sort_by_cached_key(cell);
                }
                for uv in adds {
                    in_time(cdt.num_vertices())?;
                    let g = new_point(&mut m, uv);
                    fresh.push(cdt.insert(TV { p: sc(uv), g }).map_err(|e| format!("tessellate: {e:?}"))?);
                }
                t_ins += tq.elapsed().as_secs_f64() * 1e3;
            }
            if dbg {
                eprintln!("  face {fi} refine: inside {t_in:.2} ms, check {t_chk:.2} ms, insert {t_ins:.2} ms");
            }
            t_ref = t_face.elapsed().as_secs_f64() * 1e3;
        }
        let inside = inside_faces(&cdt);
        for fh in cdt.inner_faces() {
            if !inside[fh.fix().index()] {
                continue;
            }
            let v = fh.vertices();
            let (a, b2, c) = (v[0].data().g, v[1].data().g, v[2].data().g);
            if a == b2 || b2 == c || a == c {
                continue;
            }
            // The perturbation used for triangulation is not a surface
            // coordinate. A plane has a unique projection at each corner.
            let uv = |k: usize| {
                if let Some(ax) = plane {
                    let p = sub(m.pos[v[k].data().g as usize], ax.o);
                    [dot(p, ax.x), dot(p, ax.y)]
                } else {
                    [v[k].position().x / su, v[k].position().y / sv]
                }
            };
            if f.rev {
                m.idx.extend_from_slice(&[a, c, b2]);
                if uvs {
                    m.tri_uv.push([uv(0), uv(2), uv(1)]);
                }
            } else {
                m.idx.extend_from_slice(&[a, b2, c]);
                if uvs {
                    m.tri_uv.push([uv(0), uv(1), uv(2)]);
                }
            }
            m.tri_face.push(fi as u32);
        }
        if dbg {
            eprintln!("tess face {fi} tris<{} {:?}: {} points, {} boundary points, {:.2} ms (boundary {t_bnd:.2}, grid {t_grid:.2}, refined {t_ref:.2})", m.idx.len() / 3, std::mem::discriminant(surf), m.pos.len() - n_before, polys.iter().map(|p| p.len()).sum::<usize>(), t_face.elapsed().as_secs_f64() * 1e3);
        }
    }
    if !bad.is_empty() {
        return Err(CROSSES.into());
    }
    if output != Output::Labeled {
        drop_opposite(&mut m, shared);
    }
    Ok(m)
}

/// Where two faces meet almost flat, both may cut the same ear off a curved edge: one triangle
/// twice, in opposite directions, on corners of edges only (those below `shared`). Such a pair
/// encloses nothing and leaves its sides with four triangles; without it the mesh stays closed.
fn drop_opposite(m: &mut Mesh, shared: usize) {
    if crate::budget::env_on!("BZK_NO_DROP_EARS") {
        return;
    }
    let n = m.idx.len() / 3;
    // Rotated to start at the smallest corner, the rest ordered; true where that turns it over.
    let mut ears: Vec<([u32; 3], bool, usize)> = Vec::new();
    for t in 0..n {
        let v = [m.idx[3 * t], m.idx[3 * t + 1], m.idx[3 * t + 2]];
        if v.iter().all(|&i| (i as usize) < shared) {
            let k = (0..3).min_by_key(|&k| v[k]).unwrap();
            let (a, b, c) = (v[k], v[(k + 1) % 3], v[(k + 2) % 3]);
            ears.push(([a, b.min(c), b.max(c)], b > c, t));
        }
    }
    ears.sort_unstable();
    let mut gone = vec![false; n];
    let mut any = 0;
    for w in ears.chunk_by(|x, y| x.0 == y.0) {
        if w.len() == 2 && w[0].1 != w[1].1 {
            gone[w[0].2] = true;
            gone[w[1].2] = true;
            any += 2;
        }
    }
    if any == 0 || any == n {
        return;
    }
    let mut keep = gone.iter().flat_map(|g| [!g; 3]);
    m.idx.retain(|_| keep.next().unwrap());
    let labelled = m.tri_uv.len() == n;
    let mut keep = gone.iter().map(|g| !g);
    m.tri_face.retain(|_| keep.next().unwrap());
    if labelled {
        let mut keep = gone.iter().map(|g| !g);
        m.tri_uv.retain(|_| keep.next().unwrap());
    }
}

#[cfg(test)]
mod ear_tests {
    use super::*;

    #[test]
    fn a_box_holds_arcs_and_splines_between_samples() {
        let ax = Ax::new([1.0, 2.0, 3.0], unit([0.3, -0.5, 0.8]), None);
        let k = crate::geom::Nurbs::new(3, &[[0.0, 0.0, 0.0], [9.0, 1.0, 0.0], [-9.0, 2.0, 5.0], [0.0, 3.0, 0.0]], None, &[0.0, 1.0], &[4, 4]);
        for (c, t0, t1) in [
            (Curve::Circle { ax, r: 5.0 }, -1.3, 5.0),
            (Curve::Circle { ax, r: 5.0 }, 0.2, 0.9),
            (Curve::Ellipse { ax, a: 7.0, b: 1.0 }, 4.0, 10.0),
            (Curve::Nurbs(Shared::new(k)), 0.1, 0.8),
        ] {
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            let mut put = |p: P3| (0..3).for_each(|i| (lo[i], hi[i]) = (lo[i].min(p[i]), hi[i].max(p[i])));
            put(c.at(t0));
            put(c.at(t1));
            bulges(&c, t0, t1, &mut put);
            for j in 0..=5000 {
                let p = c.at(t0 + (t1 - t0) * j as f64 / 5000.0);
                assert!((0..3).all(|i| p[i] > lo[i] - 1e-12 && p[i] < hi[i] + 1e-12), "{c:?} {j}");
            }
        }
    }

    #[test]
    fn opposite_ears_go_and_the_mesh_stays_closed() {
        // A tetrahedron whose edge 0-1 has a point 4 in the middle, and the ear 0 4 1 on both sides.
        let mut m = Mesh::default();
        m.pos = vec![[0.0; 3]; 5];
        m.idx = vec![0, 4, 1, 1, 4, 0, 0, 1, 2, 1, 0, 3, 0, 2, 3, 1, 3, 2];
        m.tri_face = vec![0, 1, 0, 1, 2, 3];
        drop_opposite(&mut m, 5);
        assert_eq!(m.idx, vec![0, 1, 2, 1, 0, 3, 0, 2, 3, 1, 3, 2]);
        assert_eq!(m.tri_face, vec![0, 1, 2, 3]);
    }
}

#[test]
fn a_spike_that_lies_inside_out_is_turned() {
    let plane = Surface::Plane(Ax { o: [0.0; 3], x: [1.0, 0.0, 0.0], y: [0.0, 1.0, 0.0], z: [0.0, 0.0, 1.0] });
    // A square whose bottom side runs past the corner (1, 0) to (2, 0) and comes back a hair on the wrong side.
    let ring = |w: f64| -> Vec<(P2, u32)> {
        [[0.0, 0.0], [0.9, 0.0], [2.0, w], [2.0, -w], [1.0, 0.001], [1.0, 1.0], [0.0, 1.0]].iter().enumerate().map(|(i, &p)| (p, i as u32)).collect()
    };
    let cross = |p: &[(P2, u32)]| {
        let side = |a: P2, b: P2, c: P2| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        let q = |k: usize| p[k % p.len()].0;
        (0..p.len()).any(|i| (0..i).any(|j| side(q(i), q(i + 1), q(j)) * side(q(i), q(i + 1), q(j + 1)) < 0.0 && side(q(j), q(j + 1), q(i)) * side(q(j), q(j + 1), q(i + 1)) < 0.0))
    };
    let mut p = vec![ring(1e-3)];
    assert!(cross(&p[0]));
    assert!(unfold(&plane, &mut p, 0.05));
    assert!(!cross(&p[0]));
    // Wider than the tolerance: left alone.
    let mut p = vec![ring(0.3)];
    let before: Vec<P2> = p[0].iter().map(|x| x.0).collect();
    assert!(!unfold(&plane, &mut p, 0.05));
    assert_eq!(before, p[0].iter().map(|x| x.0).collect::<Vec<_>>());
}
