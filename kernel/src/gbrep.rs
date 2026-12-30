//! General B-rep: faces on any `Surface`, edges on any `Curve`, parameter curves per face.
//! Written in OCCT's BREP text format so the shared checker reads it.

use crate::geom::*;
use std::fmt::Write;

#[derive(Clone, Debug)]
pub struct GVert {
    pub p: P3,
    pub tol: f64,
}

#[derive(Clone, Debug)]
pub struct GEdge {
    /// None for a degenerate edge (a pole or apex); it then has only parameter curves.
    pub curve: Option<Curve>,
    pub t0: f64,
    pub t1: f64,
    pub v0: usize,
    pub v1: usize,
    pub tol: f64,
    /// Per face: the parameter curve, and for a seam the second one (the first is for the
    /// forward use of the edge in the face's wire).
    pub pcs: Shared<Vec<(usize, PCurve, Option<PCurve>)>>,
}

#[derive(Clone, Debug)]
pub struct GFace {
    pub surf: Surface,
    /// Face normal opposite to the surface normal.
    pub rev: bool,
    /// Edge uses (edge, forward), oriented relative to the surface normal (outer boundary
    /// counter-clockwise in parameter space).
    pub wires: Shared<Vec<Vec<(usize, bool)>>>,
    pub tol: f64,
    /// Whatever the caller marked the face with before an operation; its pieces keep it, faces the
    /// operation makes have 0. Nothing in the kernel reads it.
    pub tag: u32,
}

#[derive(Clone, Debug, Default)]
pub struct GBrep {
    pub verts: Vec<GVert>,
    pub edges: Vec<GEdge>,
    pub faces: Vec<GFace>,
    pub shells: Vec<Vec<usize>>,
    /// Shell indices per solid.
    pub solids: Vec<Vec<usize>>,
}

impl GBrep {
    /// Whether every point, curve and surface is made of numbers. Comparisons with a value that is
    /// none are false, so a check for too much can let such a solid by.
    pub fn in_numbers(&self) -> bool {
        let p = |p: &P3| p.iter().all(|x| x.is_finite());
        let ax = |a: &Ax| p(&a.o) && p(&a.z) && p(&a.x) && p(&a.y);
        let poles = |w: &[[f64; 4]]| w.iter().all(|c| c.iter().all(|x| x.is_finite()));
        let knots = |k: &Knots| k.k.iter().all(|x| x.is_finite());
        let curve = |c: &Curve| match c {
            Curve::Line { p: o, d } => p(o) && p(d),
            Curve::Circle { ax: a, r } => ax(a) && r.is_finite(),
            Curve::Ellipse { ax: x, a, b } => ax(x) && a.is_finite() && b.is_finite(),
            Curve::Nurbs(n) => knots(&n.kn) && poles(&n.pw),
        };
        let surface = |s: &Surface| match s {
            Surface::Plane(a) => ax(a),
            Surface::Cyl(a, r) | Surface::Sphere(a, r) => ax(a) && r.is_finite(),
            Surface::Cone(a, r, s) | Surface::Torus(a, r, s) => ax(a) && r.is_finite() && s.is_finite(),
            Surface::Nurbs(n) => knots(&n.ku) && knots(&n.kv) && poles(&n.pw),
            Surface::Extrusion(c, d) => curve(c) && p(d),
            Surface::Revolution(c, o, a) => curve(c) && p(o) && p(a),
        };
        self.verts.iter().all(|v| p(&v.p))
            && self.edges.iter().all(|e| e.t0.is_finite() && e.t1.is_finite() && e.curve.as_ref().map_or(true, curve))
            && self.faces.iter().all(|f| surface(&f.surf))
    }

    /// Edge ends (edge, end, vertex, fan) that belong to a further fan of faces at their vertex,
    /// not to its first: parts of the solid that touch in that point. The corners of the faces'
    /// wires at a vertex link its edge ends into one cycle per fan. Vertices of degenerate edges
    /// are left out.
    pub(crate) fn second_fans(&self) -> Vec<(usize, usize, usize, usize)> {
        // Nodes: (edge, end) as 2 e + end.
        let mut parent: Vec<usize> = (0..2 * self.edges.len()).collect();
        fn find(p: &mut [usize], x: usize) -> usize {
            let mut r = x;
            while p[r] != r {
                r = p[r];
            }
            let mut y = x;
            while p[y] != r {
                let n = p[y];
                p[y] = r;
                y = n;
            }
            r
        }
        let mut skip = vec![false; self.verts.len()];
        for ed in &self.edges {
            if ed.curve.is_none() {
                skip[ed.v0] = true;
                skip[ed.v1] = true;
            }
        }
        // Corners of one face at the same vertex (boundaries that touch in it) stay together: the
        // face has to know that it is one place.
        let mut here: Vec<(usize, usize)> = Vec::new();
        for f in &self.faces {
            here.clear();
            for w in &f.wires {
                for (i, &(e0, f0)) in w.iter().enumerate() {
                    let (e1, f1) = w[(i + 1) % w.len()];
                    let (ra, rb) = (find(&mut parent, 2 * e0 + f0 as usize), find(&mut parent, 2 * e1 + !f1 as usize));
                    parent[ra] = rb;
                    here.push((if f0 { self.edges[e0].v1 } else { self.edges[e0].v0 }, rb));
                }
            }
            here.sort_unstable();
            for w in here.windows(2) {
                if w[0].0 == w[1].0 {
                    let (ra, rb) = (find(&mut parent, w[0].1), find(&mut parent, w[1].1));
                    parent[ra] = rb;
                }
            }
        }
        let mut fan = vec![usize::MAX; self.verts.len()];
        let mut out = Vec::new();
        for (e, ed) in self.edges.iter().enumerate() {
            for (end, v) in [(0, ed.v0), (1, ed.v1)] {
                if skip[v] {
                    continue;
                }
                let r = find(&mut parent, 2 * e + end);
                if fan[v] == usize::MAX {
                    fan[v] = r;
                } else if fan[v] != r {
                    out.push((e, end, v, r));
                }
            }
        }
        out
    }

    /// Gives each of these fans (second_fans) its own copy of the vertex.
    pub(crate) fn split_fans(&mut self, second: Vec<(usize, usize, usize, usize)>) {
        let mut copies: Vec<((usize, usize), usize)> = Vec::new();
        for (e, end, v, r) in second {
            let n = match copies.iter().find(|c| c.0 == (v, r)) {
                Some(c) => c.1,
                None => {
                    self.verts.push(self.verts[v].clone());
                    copies.push(((v, r), self.verts.len() - 1));
                    self.verts.len() - 1
                }
            };
            if end == 0 { self.edges[e].v0 = n } else { self.edges[e].v1 = n }
        }
    }

    /// Rings (circles and ellipses that start and end in one vertex) counted from their vertex. Where a ring touches another
    /// boundary of its face in that vertex, OCCT's check looks for the place at a parameter of the first turn.
    pub(crate) fn rings_from_zero(&mut self) {
        for ed in &mut self.edges {
            let by = ed.t0;
            if ed.v0 != ed.v1 || by.abs() < 1e-12 || ((ed.t1 - ed.t0).abs() - std::f64::consts::TAU).abs() > 1e-9 {
                continue;
            }
            let turned = |ax: &Ax| {
                let (s, c) = by.sin_cos();
                let x = add(mul(ax.x, c), mul(ax.y, s));
                Ax { o: ax.o, z: ax.z, x, y: sub(mul(ax.y, c), mul(ax.x, s)) }
            };
            // (An ellipse's axes stay where they are.)
            let Some(Curve::Circle { ax, r }) = &ed.curve else { continue };
            ed.curve = Some(Curve::Circle { ax: turned(ax), r: *r });
            for p in ed.pcs.iter_mut().flat_map(|p| [Some(&mut p.1), p.2.as_mut()]).flatten() {
                *p = p.from_parameter(by);
            }
            (ed.t0, ed.t1) = (0.0, ed.t1 - by);
        }
    }

    /// Vertex tolerances covering the edges' ends: their 3D curves and parameter curves.
    pub fn fix_tolerances(&mut self) {
        let mut vt: Vec<f64> = self.verts.iter().map(|v| v.tol).collect();
        for e in &self.edges {
            for (v, t) in [(e.v0, e.t0), (e.v1, e.t1)] {
                let p = self.verts[v].p;
                let mut m = e.tol;
                if let Some(c) = &e.curve {
                    m = m.max(dist(p, c.at(t)));
                }
                for (f, p1, p2) in &e.pcs {
                    let s = &self.faces[*f].surf;
                    for pc in std::iter::once(p1).chain(p2.iter()) {
                        let uv = pc.at(t);
                        m = m.max(dist(p, s.at(uv[0], uv[1])));
                    }
                }
                vt[v] = vt[v].max(1.01 * m);
            }
        }
        for (v, t) in self.verts.iter_mut().zip(vt) {
            v.tol = t;
        }
        if !crate::budget::env_on!("BZK_NO_CORNER_TOL") {
            self.cover_corner_crossings();
        }
    }

    /// Two edges that meet at a vertex can cross each other in the face's parameter space just
    /// beside it (an edge end that its vertex covers only within tolerance, at a grazing angle).
    /// The vertex then covers that crossing too, where it lies within ten times its tolerance
    /// of the vertex; a crossing farther away is left for the checks to find.
    fn cover_corner_crossings(&mut self) {
        const N: usize = 48;
        const B: usize = 6;
        let mut grow: Vec<f64> = self.verts.iter().map(|v| v.tol).collect();
        for (fi, f) in self.faces.iter().enumerate() {
            for w in &f.wires {
                let n = w.len();
                if n < 2 {
                    continue;
                }
                for i in 0..n {
                    let (ea, fa) = w[i];
                    let (eb, fb) = w[(i + 1) % n];
                    let (a, b) = (&self.edges[ea], &self.edges[eb]);
                    let v = if fa { a.v1 } else { a.v0 };
                    if v != if fb { b.v0 } else { b.v1 } {
                        continue;
                    }
                    let vp = self.verts[v].p;
                    let r = 10.0 * self.verts[v].tol;
                    // The use's parameter curve on this face (the second one for the reversed
                    // use of a seam).
                    let pc_of = |e: &GEdge, fwd: bool| -> Option<PCurve> {
                        let (_, p1, p2) = e.pcs.iter().find(|x| x.0 == fi)?;
                        Some(if fwd { p1.clone() } else { p2.clone().unwrap_or_else(|| p1.clone()) })
                    };
                    let (Some(pa), Some(pb)) = (pc_of(a, fa), pc_of(b, fb)) else { continue };
                    // Points of the use from the vertex inwards, as far as the ball of radius r
                    // reaches (parameter window from the speed at the vertex).
                    let poly = |e: &GEdge, pc: &PCurve, at_end: bool| -> Vec<P2> {
                        let (te, ti) = if at_end { (e.t1, e.t0) } else { (e.t0, e.t1) };
                        let span = ti - te;
                        let dt = 1e-6 * span;
                        let q0 = pc.at(te);
                        let q1 = pc.at(te + dt);
                        let sp = dist(f.surf.at(q0[0], q0[1]), f.surf.at(q1[0], q1[1])) / dt.abs().max(1e-300);
                        let h = if sp > 0.0 { (2.0 * r / sp).min(0.5 * span.abs()) } else { 0.5 * span.abs() };
                        let h = h.copysign(span);
                        (0..=N).map(|k| pc.at(te + h * k as f64 / N as f64)).collect()
                    };
                    // a ends at v when used forward; b starts at v when used forward.
                    let la = poly(a, &pa, fa);
                    let lb = poly(b, &pb, !fb);
                    let cross = |p: P2, q: P2, c: P2, d: P2| -> Option<P2> {
                        let (dx, dy, ex, ey) = (q[0] - p[0], q[1] - p[1], d[0] - c[0], d[1] - c[1]);
                        let den = dx * ey - dy * ex;
                        if den == 0.0 {
                            return None;
                        }
                        let t = ((c[0] - p[0]) * ey - (c[1] - p[1]) * ex) / den;
                        let u = ((c[0] - p[0]) * dy - (c[1] - p[1]) * dx) / den;
                        (t > 1e-9 && t < 1.0 && u > 1e-9 && u < 1.0).then(|| [p[0] + t * dx, p[1] + t * dy])
                    };
                    // Runs of B segments with their boxes: only runs whose boxes meet can cross.
                    let runs = |l: &[P2]| -> [[f64; 4]; N / B] {
                        std::array::from_fn(|r| l[r * B..=(r + 1) * B].iter().fold([f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY], |b, q| [b[0].min(q[0]), b[1].min(q[1]), b[2].max(q[0]), b[3].max(q[1])]))
                    };
                    let (ra, rb) = (runs(&la), runs(&lb));
                    for (x, ba) in ra.iter().enumerate() {
                        for (y, bb) in rb.iter().enumerate() {
                            if ba[0] > bb[2] || bb[0] > ba[2] || ba[1] > bb[3] || bb[1] > ba[3] {
                                continue;
                            }
                            for j in x * B..(x + 1) * B {
                                for k in y * B..(y + 1) * B {
                                    if let Some(m) = cross(la[j], la[j + 1], lb[k], lb[k + 1]) {
                                        let d = dist(vp, f.surf.at(m[0], m[1]));
                                        if d <= r {
                                            grow[v] = grow[v].max(1.01 * d);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        for (v, t) in self.verts.iter_mut().zip(grow) {
            v.tol = t;
        }
    }
    /// The B-rep under a rigid motion; parameter curves are unchanged.
    pub fn moved(&self, m: &Motion) -> GBrep {
        let mut g = self.clone();
        for v in &mut g.verts {
            v.p = (m.pt)(v.p);
        }
        for e in &mut g.edges {
            e.curve = e.curve.as_ref().map(|c| c.moved(m));
        }
        for f in &mut g.faces {
            f.surf = f.surf.moved(m);
        }
        g
    }
    /// The B-rep with some of its solids under a rigid motion, everything in the same order, and the
    /// faces that moved. None where another solid shares an edge or a corner with them.
    pub fn moved_solids(&self, which: &[usize], m: &Motion) -> Option<(GBrep, Vec<usize>)> {
        let faces: Vec<usize> = which.iter().flat_map(|&s| &self.solids[s]).flat_map(|&s| self.shells[s].iter().copied()).collect();
        let mut on = vec![false; self.faces.len()];
        faces.iter().for_each(|&f| on[f] = true);
        let (mut edges, mut verts) = (vec![false; self.edges.len()], vec![false; self.verts.len()]);
        for u in faces.iter().flat_map(|&f| self.faces[f].wires.iter().flatten()) {
            edges[u.0] = true;
            verts[self.edges[u.0].v0] = true;
            verts[self.edges[u.0].v1] = true;
        }
        let shared = |e: usize| edges[e] || verts[self.edges[e].v0] || verts[self.edges[e].v1];
        if self.faces.iter().enumerate().any(|(i, f)| !on[i] && f.wires.iter().flatten().any(|u| shared(u.0))) {
            return None;
        }
        let mut g = self.clone();
        for (v, _) in g.verts.iter_mut().zip(&verts).filter(|x| *x.1) {
            v.p = (m.pt)(v.p);
        }
        for (e, _) in g.edges.iter_mut().zip(&edges).filter(|x| *x.1) {
            e.curve = e.curve.as_ref().map(|c| c.moved(m));
        }
        for &f in &faces {
            g.faces[f].surf = g.faces[f].surf.moved(m);
        }
        Some((g, faces))
    }
}

/// The given faces as a shell and solid of their own, in that order, with what they use.
pub fn part(g: &GBrep, faces: &[usize]) -> GBrep {
    part_from(g, faces).0
}

/// New places by old ones: a table when much of a body is taken, a map when little is.
enum Places {
    Table(Vec<u32>),
    Map(crate::fxhash::FxMap<usize, usize>),
}

impl Places {
    fn new(all: usize, taken: usize) -> Self {
        if taken > all / 16 { Places::Table(vec![u32::MAX; all]) } else { Places::Map(Default::default()) }
    }
    fn get(&self, old: usize) -> Option<usize> {
        match self {
            Places::Table(t) => Some(t[old]).filter(|&x| x != u32::MAX).map(|x| x as usize),
            Places::Map(m) => m.get(&old).copied(),
        }
    }
    fn set(&mut self, old: usize, new: usize) {
        match self {
            Places::Table(t) => t[old] = new as u32,
            Places::Map(m) => { m.insert(old, new); }
        }
    }
}

/// The same, and for every edge the one it was.
pub fn part_from(g: &GBrep, faces: &[usize]) -> (GBrep, Vec<usize>) {
    let mut were = Vec::new();
    let mut out = GBrep::default();
    let mut place = Places::new(g.faces.len(), faces.len());
    faces.iter().enumerate().for_each(|(i, &f)| place.set(f, i));
    // A solid has more edges than faces, and fewer corners than edges.
    let mut edges = Places::new(g.edges.len(), 3 * faces.len());
    let mut verts = Places::new(g.verts.len(), 2 * faces.len());
    for &f in faces {
        let mut face = g.faces[f].clone();
        for u in face.wires.iter_mut().flatten() {
            let old = u.0;
            u.0 = edges.get(old).unwrap_or_else(|| {
                let o = &g.edges[old];
                let mut e = GEdge { curve: o.curve.clone(), pcs: Vec::new().into(), ..*o };
                for v in [&mut e.v0, &mut e.v1] {
                    *v = verts.get(*v).unwrap_or_else(|| {
                        out.verts.push(g.verts[*v].clone());
                        verts.set(*v, out.verts.len() - 1);
                        out.verts.len() - 1
                    });
                }
                e.pcs.reserve_exact(o.pcs.len());
                e.pcs.extend(o.pcs.iter().filter_map(|x| Some((place.get(x.0)?, x.1.clone(), x.2.clone()))));
                out.edges.push(e);
                were.push(old);
                edges.set(old, out.edges.len() - 1);
                out.edges.len() - 1
            });
        }
        out.faces.push(face);
    }
    out.shells.push((0..out.faces.len()).collect());
    out.solids.push(vec![0]);
    (out, were)
}

/// Some of the solids of a body, each with its hollows.
pub fn solids(g: &GBrep, which: &[usize]) -> GBrep {
    solids_from(g, which).0
}

/// The same, and for every face and every edge the one it was.
pub fn solids_from(g: &GBrep, which: &[usize]) -> (GBrep, Vec<usize>, Vec<usize>) {
    let shells: Vec<usize> = which.iter().flat_map(|&s| g.solids[s].iter().copied()).collect();
    let faces: Vec<usize> = shells.iter().flat_map(|&s| g.shells[s].iter().copied()).collect();
    let (mut out, edges) = part_from(g, &faces);
    let mut at = 0;
    out.shells = shells.iter().map(|&s| { let from = at; at += g.shells[s].len(); (from..at).collect() }).collect();
    let mut at = 0;
    out.solids = which.iter().map(|&s| { let from = at; at += g.solids[s].len(); (from..at).collect() }).collect();
    (out, faces, edges)
}

fn w_ax(s: &mut String, a: &Ax) {
    let _ = write!(s, "{:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e}", a.o[0], a.o[1], a.o[2], a.z[0], a.z[1], a.z[2], a.x[0], a.x[1], a.x[2], a.y[0], a.y[1], a.y[2]);
}

/// A closed cubic with clamped ends and double inner knots: OCCT's periodic form of it exists.
pub(crate) fn periodic_form(n: &Nurbs) -> bool {
    n.periodic && n.kn.deg == 3 && !n.rational && {
        let (_, ms) = n.kn.distinct();
        ms.len() >= 2 && ms[0] == 4 && ms[ms.len() - 1] == 4 && ms[1..ms.len() - 1].iter().all(|&m| m == 2) && {
            let (a, b) = n.kn.domain();
            let (d0, d1) = (n.d1(a).1, n.d1(b).1);
            dist(d0, d1) < 1e-6 * len(d0).max(1e-300)
        }
    }
}

pub fn write_curve(s: &mut String, c: &Curve) {
    match c {
        Curve::Line { p, d } => {
            let _ = writeln!(s, "1 {:e} {:e} {:e} {:e} {:e} {:e}", p[0], p[1], p[2], d[0], d[1], d[2]);
        }
        Curve::Circle { ax, r } => {
            s.push_str("2 ");
            w_ax(s, ax);
            let _ = writeln!(s, " {:e}", r);
        }
        Curve::Ellipse { ax, a, b } => {
            s.push_str("3 ");
            w_ax(s, ax);
            let _ = writeln!(s, " {:e} {:e}", a, b);
        }
        Curve::Nurbs(n) if periodic_form(n) => {
            // A closed C1 cubic (clamped ends, double inner knots) as OCCT's periodic form: every
            // knot double, the poles without the shared end point.
            let (ks, _) = n.kn.distinct();
            let np = n.pw.len() - 2;
            let _ = write!(s, "7 0 1 3 {} {}", np, ks.len());
            // The first span runs from the seam: its poles start with the last inner pole.
            for i in std::iter::once(np).chain(1..np) {
                let (p, _) = n.pole(i);
                let _ = write!(s, " {:e} {:e} {:e}", p[0], p[1], p[2]);
            }
            for k in &ks {
                let _ = write!(s, " {:e} 2", k);
            }
            s.push('\n');
        }
        Curve::Nurbs(n) => {
            let (ks, ms) = n.kn.distinct();
            let _ = write!(s, "7 {} 0 {} {} {}", n.rational as u8, n.kn.deg, n.pw.len(), ks.len());
            for i in 0..n.pw.len() {
                let (p, w) = n.pole(i);
                let _ = write!(s, " {:e} {:e} {:e}", p[0], p[1], p[2]);
                if n.rational {
                    let _ = write!(s, " {:e}", w);
                }
            }
            for (k, m) in ks.iter().zip(&ms) {
                let _ = write!(s, " {:e} {}", k, m);
            }
            s.push('\n');
        }
    }
}

fn write_surface(s: &mut String, f: &Surface) {
    match f {
        Surface::Plane(a) => {
            s.push_str("1 ");
            w_ax(s, a);
            s.push('\n');
        }
        Surface::Cyl(a, r) => {
            s.push_str("2 ");
            w_ax(s, a);
            let _ = writeln!(s, " {:e}", r);
        }
        Surface::Cone(a, r, ang) => {
            s.push_str("3 ");
            w_ax(s, a);
            let _ = writeln!(s, " {:e} {:e}", r, ang);
        }
        Surface::Sphere(a, r) => {
            s.push_str("4 ");
            w_ax(s, a);
            let _ = writeln!(s, " {:e}", r);
        }
        Surface::Torus(a, rr, r) => {
            s.push_str("5 ");
            w_ax(s, a);
            let _ = writeln!(s, " {:e} {:e}", rr, r);
        }
        Surface::Extrusion(c, d) => {
            let _ = writeln!(s, "6 {:e} {:e} {:e}", d[0], d[1], d[2]);
            write_curve(s, c);
        }
        Surface::Revolution(c, o, a) => {
            let _ = writeln!(s, "7 {:e} {:e} {:e} {:e} {:e} {:e}", o[0], o[1], o[2], a[0], a[1], a[2]);
            write_curve(s, c);
        }
        Surface::Nurbs(n) => {
            let (uk, um) = n.ku.distinct();
            let (vk, vm) = n.kv.distinct();
            let (nu, nv) = (n.ku.n(), n.kv.n());
            let r = n.rational as u8;
            let _ = write!(s, "9 {} {} 0 0 {} {} {} {} {} {}", r, r, n.ku.deg, n.kv.deg, nu, nv, uk.len(), vk.len());
            for q in &n.pw {
                let w = q[3];
                let _ = write!(s, " {:e} {:e} {:e}", q[0] / w, q[1] / w, q[2] / w);
                if n.rational {
                    let _ = write!(s, " {:e}", w);
                }
            }
            for (k, m) in uk.iter().zip(&um) {
                let _ = write!(s, " {:e} {}", k, m);
            }
            for (k, m) in vk.iter().zip(&vm) {
                let _ = write!(s, " {:e} {}", k, m);
            }
            s.push('\n');
        }
    }
}

/// The exact parameter curve of a 3D curve lying in a plane (an affine projection).
fn write_plane_pcurve(s: &mut String, c: &Curve, ax: &Ax) {
    let pt = |p: P3| -> [f64; 2] {
        let q = [p[0] - ax.o[0], p[1] - ax.o[1], p[2] - ax.o[2]];
        [q[0] * ax.x[0] + q[1] * ax.x[1] + q[2] * ax.x[2], q[0] * ax.y[0] + q[1] * ax.y[1] + q[2] * ax.y[2]]
    };
    let dir = |d: P3| -> [f64; 2] { [d[0] * ax.x[0] + d[1] * ax.x[1] + d[2] * ax.x[2], d[0] * ax.y[0] + d[1] * ax.y[1] + d[2] * ax.y[2]] };
    match c {
        Curve::Line { p, d } => {
            let (o, v) = (pt(*p), dir(*d));
            let _ = writeln!(s, "1 {:e} {:e} {:e} {:e}", o[0], o[1], v[0], v[1]);
        }
        Curve::Circle { ax: ca, r } => {
            let (o, x, y) = (pt(ca.o), dir(ca.x), dir(ca.y));
            let _ = writeln!(s, "2 {:e} {:e} {:e} {:e} {:e} {:e} {:e}", o[0], o[1], x[0], x[1], y[0], y[1], r);
        }
        Curve::Ellipse { ax: ca, a, b } => {
            let (o, x, y) = (pt(ca.o), dir(ca.x), dir(ca.y));
            let _ = writeln!(s, "3 {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e}", o[0], o[1], x[0], x[1], y[0], y[1], a, b);
        }
        Curve::Nurbs(n) => {
            let (ks, ms) = n.kn.distinct();
            let _ = write!(s, "7 {} 0 {} {} {}", n.rational as u8, n.kn.deg, n.pw.len(), ks.len());
            for i in 0..n.pw.len() {
                let (p, w) = n.pole(i);
                let q = pt(p);
                let _ = write!(s, " {:e} {:e}", q[0], q[1]);
                if n.rational {
                    let _ = write!(s, " {:e}", w);
                }
            }
            for (k, m) in ks.iter().zip(&ms) {
                let _ = write!(s, " {:e} {}", k, m);
            }
            s.push('\n');
        }
    }
}

fn write_pcurve(s: &mut String, p: &PCurve, t0: f64, t1: f64) {
    match p {
        PCurve::Line { o, d } => {
            let l = (d[0] * d[0] + d[1] * d[1]).sqrt();
            // OCCT keeps unit directions; scale the parameter through a B-spline otherwise.
            if (l - 1.0).abs() < 1e-14 {
                let _ = writeln!(s, "1 {:e} {:e} {:e} {:e}", o[0], o[1], d[0], d[1]);
            } else {
                // Degree-1 B-spline over the edge's range: exact for an affine map.
                let (a, b) = (t0, t1);
                let _ = writeln!(s, "7 0 0 1 2 2 {:e} {:e} {:e} {:e} {:e} 2 {:e} 2", o[0] + d[0] * a, o[1] + d[1] * a, o[0] + d[0] * b, o[1] + d[1] * b, a, b);
            }
        }
        PCurve::Trig { o, d, x, y } => {
            let (lx, ly) = ((x[0] * x[0] + x[1] * x[1]).sqrt(), (y[0] * y[0] + y[1] * y[1]).sqrt());
            let orth = (x[0] * y[0] + x[1] * y[1]).abs() <= 1e-14 * lx * ly;
            if d[0] == 0.0 && d[1] == 0.0 && orth && lx > 0.0 && ly > 0.0 && lx >= ly * (1.0 - 1e-14) {
                let (xd, yd) = ([x[0] / lx, x[1] / lx], [y[0] / ly, y[1] / ly]);
                if (lx - ly).abs() <= 1e-14 * lx {
                    let _ = writeln!(s, "2 {:e} {:e} {:e} {:e} {:e} {:e} {:e}", o[0], o[1], xd[0], xd[1], yd[0], yd[1], lx);
                } else {
                    let _ = writeln!(s, "3 {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e}", o[0], o[1], xd[0], xd[1], yd[0], yd[1], lx, ly);
                }
            } else {
                write_pcurve(s, &p.trig_spline(t0, t1), t0, t1);
            }
        }
        PCurve::Spline { .. } => {
            let (ks, ms, ps) = p.bspline().unwrap();
            let _ = write!(s, "7 0 0 3 {} {}", ps.len(), ks.len());
            for q in &ps {
                let _ = write!(s, " {:e} {:e}", q[0], q[1]);
            }
            for (k, m) in ks.iter().zip(&ms) {
                let _ = write!(s, " {:e} {}", k, m);
            }
            s.push('\n');
        }
    }
}

impl GBrep {
    /// Vertex tolerances that cover the stretch in which two edges of a face leave the vertex as
    /// good as in one line: up to there they are nearer to each other than either is known, and
    /// which one is left of the other cannot be told.
    fn corner_tolerances(&self) -> Vec<f64> {
        const APART: f64 = 2e-9;
        let mut tol: Vec<f64> = self.verts.iter().map(|v| v.tol).collect();
        for f in &self.faces {
            // The ends of the face's edges (true: the later one), by vertex: also those of
            // different boundaries that touch in one.
            let mut ends: Vec<(usize, usize, bool)> = f.wires.iter().flatten().flat_map(|&(e, _)| [(self.edges[e].v0, e, false), (self.edges[e].v1, e, true)]).collect();
            ends.sort_unstable();
            ends.dedup();
            for (i, &(v, e0, l0)) in ends.iter().enumerate() {
                for &(_, e1, l1) in ends[i + 1..].iter().take_while(|x| x.0 == v).filter(|x| x.1 != e0) {
                    let (a, b) = (&self.edges[e0], &self.edges[e1]);
                    let (Some(ca), Some(cb)) = (&a.curve, &b.curve) else { continue };
                    // Both from the vertex on.
                    let (ta, sa) = if l0 { (a.t1, a.t0 - a.t1) } else { (a.t0, a.t1 - a.t0) };
                    let (tb, sb) = if l1 { (b.t1, b.t0 - b.t1) } else { (b.t0, b.t1 - b.t0) };
                    let (da, db) = (mul(unit(ca.d1(ta).1), sa.signum()), mul(unit(cb.d1(tb).1), sb.signum()));
                    if dot(da, db) < 0.9999 {
                        continue;
                    }
                    let p = self.verts[v].p;
                    let (lo, hi) = (b.t0.min(b.t1), b.t0.max(b.t1));
                    // They may start a little apart.
                    let off = APART + a.tol.max(b.tol).min(1e-7) * 1e-2 + 2.0 * dist(ca.at(ta), cb.at(tb)).min(1e-7);
                    let mut far = 0.0;
                    let mut x = 1e-7;
                    while x < 0.5 {
                        let q = ca.at(ta + sa * x);
                        if crate::gbool::near_curve(cb, lo, hi, q).0 > off {
                            break;
                        }
                        far = dist(p, q);
                        x *= 1.25;
                    }
                    if crate::budget::env_on!("BZK_DEBUG_CORNERS") {
                        eprintln!("corner {p:?} edges {e0} {e1}: together up to {far:e} (share {x:e}), off {off:e}; {:?}", [1e-6, 1e-5, 1e-4, 1e-3, 1e-2].map(|x| crate::gbool::near_curve(cb, lo, hi, ca.at(ta + sa * x)).0));
                    }
                    // Two that never part lie on each other: parts of the solid touch there.
                    if x < 0.5 {
                        tol[v] = tol[v].max(1.5 * far);
                    }
                }
            }
        }
        tol
    }

    /// Cones given from a point beyond their apex (an offset can leave them so) given from one on
    /// the side of their faces: file formats know no negative radius. None: there are none.
    pub(crate) fn cones_forward(&self) -> Option<GBrep> {
        let back = |f: &GFace| matches!(f.surf, Surface::Cone(_, r, _) if r < 0.0);
        if !self.faces.iter().any(back) {
            return None;
        }
        let mut g = self.clone();
        for fi in 0..g.faces.len() {
            let Surface::Cone(ax, r, a) = g.faces[fi].surf else { continue };
            if r >= 0.0 {
                continue;
            }
            let by = -2.0 * r / a.sin();
            g.faces[fi].surf = Surface::Cone(Ax { o: madd(ax.o, ax.z, by * a.cos()), ..ax }, -r, a);
            for (_, p, twin) in g.edges.iter_mut().flat_map(|e| &mut e.pcs).filter(|x| x.0 == fi) {
                for p in std::iter::once(p).chain(twin.as_mut()) {
                    match p {
                        PCurve::Line { o, .. } | PCurve::Trig { o, .. } => o[1] -= by,
                        PCurve::Spline { poles, .. } => poles.iter_mut().for_each(|q| q[1] -= by),
                    }
                }
            }
        }
        Some(g)
    }

    pub fn to_occt(&self) -> String {
        if let Some(g) = self.cones_forward() {
            return g.to_occt();
        }
        let vtol = self.corner_tolerances();
        let nv = self.verts.len();
        let ne = self.edges.len();
        let nw: usize = self.faces.iter().map(|f| f.wires.len()).sum();
        let nf = self.faces.len();
        let nsh = self.shells.len();
        let nso = self.solids.len();
        let total = nv + ne + nw + nf + nsh + nso + 1;
        let vref = |i: usize| total - i;
        let eref = |i: usize| total - (nv + i);
        let wbase = nv + ne;
        let fbase = wbase + nw;
        let shbase = fbase + nf;
        let sobase = shbase + nsh;
        let mut c2d = String::new();
        let mut n2d = 0;
        let mut c3d = String::new();
        let mut n3d = 0;
        let mut et = String::new();
        // Plane faces carry no stored parameter curves: write the exact projections, as OCCT
        // itself keeps them (its tools then need not compute them).
        let mut on_planes: Vec<Vec<usize>> = vec![Vec::new(); ne];
        for (fi, f) in self.faces.iter().enumerate() {
            if let Surface::Plane(_) = f.surf {
                for w in &f.wires {
                    for &(e, _) in w {
                        if !on_planes[e].contains(&fi) {
                            on_planes[e].push(fi);
                        }
                    }
                }
            }
        }
        for (ei, e) in self.edges.iter().enumerate() {
            match &e.curve {
                Some(c) => {
                    write_curve(&mut c3d, c);
                    n3d += 1;
                    let _ = write!(et, "Ed\n {:e} 1 1 0\n1  {} 0 {:e} {:e}\n", e.tol, n3d, e.t0, e.t1);
                }
                None => {
                    let _ = write!(et, "Ed\n {:e} 1 1 1\n", e.tol);
                }
            }
            for (fi, p1, p2) in &e.pcs {
                write_pcurve(&mut c2d, p1, e.t0, e.t1);
                n2d += 1;
                let i1 = n2d;
                match p2 {
                    None => {
                        let _ = write!(et, "2  {} {} 0 {:e} {:e}\n", i1, fi + 1, e.t0, e.t1);
                    }
                    Some(p2) => {
                        write_pcurve(&mut c2d, p2, e.t0, e.t1);
                        n2d += 1;
                        let _ = write!(et, "3  {} {} CN {} 0 {:e} {:e}\n", i1, n2d, fi + 1, e.t0, e.t1);
                    }
                }
            }
            if let Some(c) = &e.curve {
                for &fi in &on_planes[ei] {
                    if e.pcs.iter().any(|x| x.0 == fi) {
                        continue;
                    }
                    if let Surface::Plane(ax) = &self.faces[fi].surf {
                        write_plane_pcurve(&mut c2d, c, ax);
                        n2d += 1;
                        let _ = write!(et, "2  {} {} 0 {:e} {:e}\n", n2d, fi + 1, e.t0, e.t1);
                    }
                }
            }
            let _ = write!(et, "0\n\n0101000\n+{} 0 -{} 0 *\n", vref(e.v0), vref(e.v1));
        }
        let mut s = String::with_capacity(c2d.len() + c3d.len() + et.len() + 64 * total);
        s.push_str("CASCADE Topology V1, (c) Matra-Datavision\nLocations 0\n");
        let _ = write!(s, "Curve2ds {}\n{}", n2d, c2d);
        let _ = write!(s, "Curves {}\n{}", n3d, c3d);
        s.push_str("Polygon3D 0\nPolygonOnTriangulations 0\n");
        let _ = writeln!(s, "Surfaces {}", nf);
        for f in &self.faces {
            write_surface(&mut s, &f.surf);
        }
        s.push_str("Triangulations 0\n\n");
        let _ = writeln!(s, "TShapes {}", total);
        for (v, tol) in self.verts.iter().zip(&vtol) {
            let _ = write!(s, "Ve\n{:e}\n{:e} {:e} {:e}\n0 0\n\n0101101\n*\n", tol, v.p[0], v.p[1], v.p[2]);
        }
        s.push_str(&et);
        let mut wi = 0;
        let mut wrefs: Vec<Vec<usize>> = Vec::with_capacity(nf);
        for f in &self.faces {
            let mut r = Vec::new();
            for w in &f.wires {
                s.push_str("Wi\n\n0101100\n");
                for &(e, fw) in w {
                    let _ = write!(s, "{}{} 0 ", if fw { '+' } else { '-' }, eref(e));
                }
                s.push_str("*\n");
                r.push(total - (wbase + wi));
                wi += 1;
            }
            wrefs.push(r);
        }
        for (fi, f) in self.faces.iter().enumerate() {
            let _ = write!(s, "Fa\n0  {:e} {} 0\n\n0111000\n", f.tol, fi + 1);
            for r in &wrefs[fi] {
                let _ = write!(s, "+{} 0 ", r);
            }
            s.push_str("*\n");
        }
        for sh in &self.shells {
            s.push_str("Sh\n\n0101100\n");
            for &fi in sh {
                let _ = write!(s, "{}{} 0 ", if self.faces[fi].rev { '-' } else { '+' }, total - (fbase + fi));
            }
            s.push_str("*\n");
        }
        for so in &self.solids {
            s.push_str("So\n\n1100000\n");
            for &si in so {
                let _ = write!(s, "+{} 0 ", total - (shbase + si));
            }
            s.push_str("*\n");
        }
        s.push_str("Co\n\n1100000\n");
        for i in 0..nso {
            let _ = write!(s, "+{} 0 ", total - (sobase + i));
        }
        s.push_str("*\n\n+1 0\n");
        s
    }
}
