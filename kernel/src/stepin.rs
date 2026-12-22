//! STEP (AP203/AP214/AP242 B-rep) import into a `GBrep`, lengths in millimetres.
//!
//! Faces on periodic surfaces get the seams OCCT's representation needs: a band bounded by two
//! loops that each go once around gets a seam edge joining them, a cap around a pole or apex a
//! seam and a degenerate edge. Parameter curves are exact lines where the edge is an iso-line in
//! its parameter, fitted cubic splines otherwise; edge tolerances cover the measured deviation.

mod instances;
mod rim;
mod spline;
mod units;
mod closed;
mod extend;
mod heal;
mod turns;
use crate::fxhash::FxMap;
use crate::gbrep::*;
use crate::geom::*;
use crate::step::{self, Ent, File, Val};
use std::f64::consts::{PI, TAU};

type R<T> = Result<T, String>;

struct Imp<'a> {
    f: &'a File,
    len: f64,
    ang: f64,
    b: GBrep,
    verts: FxMap<u32, usize>,
    /// EDGE_CURVE id -> (edge, same sense as the curve).
    edges: FxMap<u32, (usize, bool)>,
    /// Base parameter curves per (edge, face) and their deviation.
    pcs: FxMap<(usize, usize), (PCurve, f64)>,
    /// Known parameters of vertices on faces: hints that spare a global search.
    vuv: FxMap<(usize, usize), P2>,
    /// Largest distance allowed between an edge and its parameter curve.
    tol: f64,
    /// Edges were recomputed from the faces.
    healed: bool,
}

fn args<'a>(e: &'a Ent, n: &str) -> R<&'a [Val]> {
    e.part(n).ok_or_else(|| format!("STEP: {} is not {}", e.name(), n))
}

impl<'a> Imp<'a> {
    fn new(f: &'a File, len: f64, ang: f64, tol: f64) -> Self {
        Self {
            f, len, ang, tol, healed: false, b: GBrep::default(),
            verts: FxMap::default(), edges: FxMap::default(),
            pcs: FxMap::default(), vuv: FxMap::default(),
        }
    }
    fn ent(&self, r: &Val) -> R<&'a Ent> {
        let id = r.r().ok_or("STEP: reference expected")?;
        self.f.get(id).ok_or_else(|| format!("STEP: #{id} missing"))
    }
    fn num(v: &Val) -> R<f64> { v.num().ok_or_else(|| "STEP: number expected".to_string()) }
    // Only solid geometry passes through here. A missing component is
    // not a zero coordinate, even when the remaining shell still closes.
    fn triple(e: &Ent, kind: &str) -> R<P3> {
        let Some([x, y, z]) = args(e, kind)?.get(1).and_then(Val::list) else {
            return Err(format!("STEP: expected three components in {kind}"));
        };
        let p = [Self::num(x)?, Self::num(y)?, Self::num(z)?];
        if !p.iter().all(|v| v.is_finite()) {
            return Err(format!("STEP: nonfinite component in {kind}"));
        }
        Ok(p)
    }
    fn point(&self, r: &Val) -> R<P3> {
        let p = mul(Self::triple(self.ent(r)?, "CARTESIAN_POINT")?, self.len);
        if !p.iter().all(|v| v.is_finite()) {
            return Err("STEP: point outside numeric range".into());
        }
        Ok(p)
    }
    fn dir(&self, r: &Val) -> R<P3> {
        let d = Self::triple(self.ent(r)?, "DIRECTION")?;
        let length = len(d);
        if length == 0. || !length.is_finite() {
            return Err("STEP: invalid direction ratios".into());
        }
        Ok(mul(d, 1. / length))
    }
    fn vector_dir(&self, r: &Val) -> R<P3> {
        let v = args(self.ent(r)?, "VECTOR")?;
        let magnitude = v.get(2).and_then(Val::num).ok_or("STEP: missing vector magnitude")?;
        if !magnitude.is_finite() || magnitude <= 0. {
            return Err("STEP: invalid vector magnitude".into());
        }
        self.dir(&v[1])
    }
    fn radius(&self, v: &Val, apex: bool) -> R<f64> {
        let raw = Self::num(v)?;
        let r = raw * self.len;
        if r.is_finite() && (r > 0. || (apex && raw == 0.)) {
            Ok(r)
        } else {
            Err("STEP: invalid radius".into())
        }
    }
    fn axis_or_z(&self, v: &Val) -> R<P3> {
        if matches!(v, Val::Null) { Ok([0., 0., 1.]) } else { self.dir(v) }
    }
    fn ax2(&self, r: &Val) -> R<Ax> {
        let e = self.ent(r)?;
        let a = args(e, "AXIS2_PLACEMENT_3D")?.get(..4).ok_or("STEP: incomplete placement")?;
        let o = self.point(&a[1])?;
        let z = self.axis_or_z(&a[2])?;
        let x = if matches!(a[3], Val::Null) {
            None
        } else {
            let reference = self.dir(&a[3])?;
            if len(cross(reference, z)) <= 1e-12 {
                return Err("STEP: parallel placement axes".into());
            }
            Some(reference)
        };
        Ok(Ax::new(o, z, x))
    }
    fn nurbs_curve(&self, e: &Ent) -> R<Curve> {
        let (deg, poles, mults, knots) = if let Some(a) = e.part("B_SPLINE_CURVE_WITH_KNOTS").filter(|a| a.len() >= 9) {
            (&a[1], &a[2], &a[6], &a[7])
        } else {
            let b = args(e, "B_SPLINE_CURVE")?.get(..4).ok_or("STEP: incomplete spline curve")?;
            let k = args(e, "B_SPLINE_CURVE_WITH_KNOTS")?.get(..2).ok_or("STEP: incomplete curve knots")?;
            (&b[0], &b[1], &k[0], &k[1])
        };
        let points = poles.list().ok_or("STEP: poles")?;
        let axis = spline::Axis::read(deg, mults, knots, points.len())?;
        let w = match e.part("RATIONAL_B_SPLINE_CURVE") {
            Some([weights]) => Some(spline::weights(weights, points.len())?),
            Some(_) => return Err("STEP: missing curve weights".into()),
            None => None,
        };
        let poles = points.iter().map(|p| self.point(p)).collect::<R<Vec<_>>>()?;
        Ok(Curve::Nurbs(Box::new(Nurbs::new(axis.degree, &poles, w.as_deref(), &axis.knots, &axis.mults))))
    }
    fn curve(&self, r: &Val) -> R<Curve> {
        let (curve, forward) = self.oriented_curve(r)?;
        if !forward {
            return Err("STEP: reversed swept surface basis unsupported".into());
        }
        Ok(curve)
    }
    // EDGE_CURVE sense is relative to the outermost wrapper. Each
    // reversed trim flips its direction relative to the analytic basis.
    fn oriented_curve(&self, r: &Val) -> R<(Curve, bool)> {
        let mut e = self.ent(r)?;
        let mut forward = true;
        let mut seen = crate::fxhash::FxSet::default();
        loop {
            let a = e.args();
            match e.name() {
                "TRIMMED_CURVE" => {
                    let sense = a.get(4).and_then(Val::flag).ok_or("STEP: missing trim sense")?;
                    forward = forward == sense;
                }
                "INTERSECTION_CURVE" if a.get(3).and_then(Val::en) == Some("CURVE_3D") => {}
                "SURFACE_CURVE" | "SEAM_CURVE" => {}
                _ => return Ok((self.basis_curve(e)?, forward)),
            }
            let next = a.get(1).ok_or("STEP: missing curve basis")?;
            // The common case is a single wrapper. Allocate only for nested ones.
            let basis = self.ent(next)?;
            if matches!(basis.name(), "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" | "TRIMMED_CURVE")
                && !seen.insert(next.r().ok_or("STEP: curve basis reference")?) {
                return Err("STEP: cyclic curve wrappers".into());
            }
            e = basis;
        }
    }
    fn basis_curve(&self, e: &Ent) -> R<Curve> {
        let a = e.args();
        let required = match e.name() {
            "LINE" | "CIRCLE" => 3,
            "ELLIPSE" => 4,
            _ => 0,
        };
        if a.len() < required {
            return Err(format!("STEP: incomplete {}", e.name()));
        }
        Ok(match e.name() {
            "LINE" => {
                let p = self.point(&a[1])?;
                let d = self.vector_dir(&a[2])?;
                Curve::Line { p, d }
            }
            "CIRCLE" => Curve::Circle { ax: self.ax2(&a[1])?, r: self.radius(&a[2], false)? },
            "ELLIPSE" => {
                let ax = self.ax2(&a[1])?;
                let (s1, s2) = (self.radius(&a[2], false)?, self.radius(&a[3], false)?);
                if s1 >= s2 {
                    Curve::Ellipse { ax, a: s1, b: s2 }
                } else {
                    Curve::Ellipse { ax: Ax { o: ax.o, z: ax.z, x: ax.y, y: mul(ax.x, -1.0) }, a: s2, b: s1 }
                }
            }
            "B_SPLINE_CURVE_WITH_KNOTS" => self.nurbs_curve(e)?,
            _ if e.has("B_SPLINE_CURVE_WITH_KNOTS") => self.nurbs_curve(e)?,
            n => return Err(format!("STEP: curve {n} unsupported")),
        })
    }
    fn surface(&self, r: &Val) -> R<Surface> {
        let mut e = self.ent(r)?;
        let mut offsets = Vec::new();
        let mut seen = crate::fxhash::FxSet::default();
        while e.name() == "OFFSET_SURFACE" {
            let a = e.args().get(..4).ok_or("STEP: incomplete offset surface")?;
            let id = a[1].r().ok_or("STEP: offset basis reference")?;
            if !seen.insert(id) {
                return Err("STEP: cyclic offset surface".into());
            }
            offsets.push(Self::num(&a[2])? * self.len);
            e = self.ent(&a[1])?;
        }
        let mut base = self.surface_record(e)?;
        // Apply each displacement from the innermost surface outwards.
        for distance in offsets.into_iter().rev() {
            let d = if std::env::var_os("BZK_OFFSET_NEG").is_some() { -distance } else { distance };
            base = match base {
                Surface::Plane(ax) => Surface::Plane(Ax { o: add(ax.o, mul(ax.z, d)), ..ax }),
                Surface::Cyl(ax, r) if r + d > 0.0 => Surface::Cyl(ax, r + d),
                Surface::Sphere(ax, r) if r + d > 0.0 => Surface::Sphere(ax, r + d),
                Surface::Extrusion(c, v) => Surface::Extrusion(Box::new(offset_curve(&c, v, d)?), v),
                _ => return Err("STEP: offset of this surface unsupported".into()),
            };
        }
        Ok(base)
    }
    fn surface_record(&self, e: &Ent) -> R<Surface> {
        let a = e.args();
        let required = match e.name() {
            "PLANE" => 2,
            "CYLINDRICAL_SURFACE" | "SPHERICAL_SURFACE" | "SURFACE_OF_LINEAR_EXTRUSION" | "SURFACE_OF_REVOLUTION" => 3,
            "CONICAL_SURFACE" | "TOROIDAL_SURFACE" => 4,
            _ => 0,
        };
        if a.len() < required {
            return Err(format!("STEP: incomplete {}", e.name()));
        }
        Ok(match e.name() {
            "PLANE" => Surface::Plane(self.ax2(&a[1])?),
            "CYLINDRICAL_SURFACE" => Surface::Cyl(self.ax2(&a[1])?, self.radius(&a[2], false)?),
            "CONICAL_SURFACE" => {
                let ang = Self::num(&a[3])? * self.ang;
                if !(ang.abs() > 1e-12 && ang.abs() < PI / 2.0) {
                    return Err("STEP: bad cone angle".into());
                }
                Surface::Cone(self.ax2(&a[1])?, self.radius(&a[2], true)?, ang)
            }
            "SPHERICAL_SURFACE" => Surface::Sphere(self.ax2(&a[1])?, self.radius(&a[2], false)?),
            "TOROIDAL_SURFACE" => Surface::Torus(self.ax2(&a[1])?, self.radius(&a[2], false)?, self.radius(&a[3], false)?),
            "SURFACE_OF_LINEAR_EXTRUSION" => {
                let mut c = self.curve(&a[1])?;
                // A B-spline base the file marks closed, whose ends meet with one tangent (as bzk
                // writes the offset of a full circle or ellipse): periodic, as the surface is.
                if let (Curve::Nurbs(nb), true) = (&mut c, periodic_in()) {
                    let ce = self.ent(&a[1])?;
                    let closed = ce.part("B_SPLINE_CURVE_WITH_KNOTS").filter(|x| x.len() >= 9).map(|x| x[4].clone()).or_else(|| ce.part("B_SPLINE_CURVE").map(|b| b[3].clone()));
                    if closed.is_some_and(|v| matches!(&v, Val::Enum(x) if &**x == "T")) {
                        let (t0, t1) = nb.kn.domain();
                        let ((p0, d0), (p1, d1)) = (nb.d1(t0), nb.d1(t1));
                        let size = (0..8).map(|k| dist(nb.d1(t0).0, nb.d1(t0 + (t1 - t0) * k as f64 / 8.0).0)).fold(0.0, f64::max).max(1e-9);
                        if dist(p0, p1) < 1e-9 * size && dist(d0, d1) < 1e-7 * len(d0).max(1e-300) {
                            nb.periodic = true;
                        }
                    }
                }
                Surface::Extrusion(Box::new(c), self.vector_dir(&a[2])?)
            }
            "SURFACE_OF_REVOLUTION" => {
                let c = self.curve(&a[1])?;
                let ax = self.ent(&a[2])?;
                let aa = args(ax, "AXIS1_PLACEMENT")?.get(..3).ok_or("STEP: incomplete axis")?;
                let o = self.point(&aa[1])?;
                let d = self.axis_or_z(&aa[2])?;
                Surface::Revolution(Box::new(c), o, d)
            }
            _ if e.has("B_SPLINE_SURFACE_WITH_KNOTS") => self.nurbs_surface(e)?,
            n => return Err(format!("STEP: surface {n} unsupported")),
        })
    }
    fn nurbs_surface(&self, e: &Ent) -> R<Surface> {
        let (ud, vd, poles, um, vm, uk, vk) = if let Some(a) = e.part("B_SPLINE_SURFACE_WITH_KNOTS").filter(|a| a.len() >= 13) {
            (&a[1], &a[2], &a[3], &a[8], &a[9], &a[10], &a[11])
        } else {
            let b = args(e, "B_SPLINE_SURFACE")?.get(..3).ok_or("STEP: incomplete spline surface")?;
            let k = args(e, "B_SPLINE_SURFACE_WITH_KNOTS")?.get(..4).ok_or("STEP: incomplete surface knots")?;
            (&b[0], &b[1], &b[2], &k[0], &k[1], &k[2], &k[3])
        };
        let rows = poles.list().ok_or("STEP: poles")?;
        let nu = rows.len();
        let nv = rows.first().and_then(Val::list).ok_or("STEP: missing pole row")?.len();
        if !rows.iter().all(|row| row.list().is_some_and(|r| r.len() == nv)) {
            return Err("STEP: inconsistent B-spline surface".into());
        }
        let ku = spline::Axis::read(ud, um, uk, nu)?.expanded();
        let kv = spline::Axis::read(vd, vm, vk, nv)?.expanded();
        let wrows = match e.part("RATIONAL_B_SPLINE_SURFACE") {
            Some([w]) => Some(w.list().filter(|r| r.len() == nu).ok_or("STEP: invalid weight grid")?),
            Some(_) => return Err("STEP: missing surface weights".into()),
            None => None,
        };
        let mut pw = Vec::with_capacity(nu * nv);
        let mut rational = false;
        for (i, row) in rows.iter().enumerate() {
            let row = row.list().ok_or("STEP: pole row")?;
            let weights = wrows.map(|r| spline::weights(&r[i], nv)).transpose()?;
            for (j, p) in row.iter().enumerate() {
                let p = self.point(p)?;
                let w = weights.as_ref().map_or(1., |r| r[j]);
                if (w - 1.0).abs() > 1e-15 {
                    rational = true;
                }
                pw.push([p[0] * w, p[1] * w, p[2] * w, w]);
            }
        }
        Ok(Surface::Nurbs(Box::new(NurbsS::new(ku, kv, pw, rational, 1e-7))))
    }
    fn vertex(&mut self, r: &Val) -> R<usize> {
        let id = r.r().ok_or("STEP: vertex ref")?;
        if let Some(&v) = self.verts.get(&id) {
            return Ok(v);
        }
        let e = self.ent(r)?;
        let p = self.point(args(e, "VERTEX_POINT")?.get(1).ok_or("STEP: missing vertex point")?)?;
        self.b.verts.push(GVert { p, tol: 1e-7 });
        let v = self.b.verts.len() - 1;
        self.verts.insert(id, v);
        Ok(v)
    }
    /// Our edge for an EDGE_CURVE, and whether it runs from its first to its second vertex.
    fn edge(&mut self, r: &Val) -> R<(usize, bool)> {
        let id = r.r().ok_or("STEP: edge ref")?;
        if let Some(&x) = self.edges.get(&id) {
            return Ok(x);
        }
        let e = self.ent(r)?;
        let a = args(e, "EDGE_CURVE")?.get(..5).ok_or("STEP: incomplete edge curve")?;
        let va = self.vertex(&a[1])?;
        let vb = self.vertex(&a[2])?;
        let (mut c, forward) = self.oriented_curve(&a[3])?;
        let same = a[4].flag().ok_or("STEP: edge sense")? == forward;
        let (v0, v1) = if same { (va, vb) } else { (vb, va) };
        let (p0, p1) = (self.b.verts[v0].p, self.b.verts[v1].p);
        let closed = v0 == v1;
        let (t0, t1) = match &c {
            Curve::Line { p, d } => {
                let (t0, t1) = (dot(sub(p0, *p), *d), dot(sub(p1, *p), *d));
                if t1 < t0 {
                    // Run the line the other way.
                    c = Curve::Line { p: *p, d: mul(*d, -1.0) };
                    (-t0, -t1)
                } else {
                    (t0, t1)
                }
            }
            Curve::Circle { .. } | Curve::Ellipse { .. } => {
                let t0 = c.project(p0, None);
                let mut t1 = c.project(p1, Some(t0 + PI));
                if closed || t1 <= t0 + 1e-12 {
                    t1 = if closed { t0 + TAU } else { t1 + TAU };
                }
                while t1 > t0 + TAU + 1e-9 {
                    t1 -= TAU;
                }
                (t0, t1)
            }
            Curve::Nurbs(n) => {
                let (a0, b0) = n.kn.domain();
                let ring = dist(c.at(a0), c.at(b0)) < 1e-7_f64.max(1e-9 * len(sub(p1, p0)));
                if closed && (!ring || dist(c.at(a0), p0) < 1e-7 || !round_on()) {
                    (a0, b0)
                } else if closed {
                    // The vertex lies elsewhere on a closed curve than where its parameter starts.
                    let t0 = around(&c, p0);
                    if dist(c.at(t0), p0) < dist(c.at(a0), p0) { (t0, t0 + b0 - a0) } else { (a0, b0) }
                } else {
                    let find = |p: P3| if ring && round_on() { around(&c, p) } else { c.project(p, None) };
                    let (mut t0, mut t1) = (find(p0), find(p1));
                    if t1 <= t0 {
                        // On a closed curve a vertex at its start is also at its end.
                        let span = b0 - a0;
                        if ring && (b0 - t0).abs() < 1e-9 * span {
                            t0 = a0;
                        } else if ring && (t1 - a0).abs() < 1e-9 * span {
                            t1 = b0;
                        } else if ring && round_on() {
                            t1 += span;
                        }
                    }
                    if t1 <= t0 {
                        if std::env::var_os("BZK_DEBUG").is_some() {
                            eprintln!("B-spline edge #{id}: t0 {t0} t1 {t1} domain {a0} {b0} p0 {p0:?} p1 {p1:?} curve ends {:?} {:?}", c.at(a0), c.at(b0));
                        }
                        return Err("STEP: B-spline edge against its curve".into());
                    }
                    (t0, t1)
                }
            }
        };
        if let (Curve::Nurbs(n), true) = (&c, std::env::var_os("BZK_DEBUG").is_some()) {
            eprintln!("spline edge {} #{id} closed {closed} t {t0} {t1} domain {:?} vertices {v0} {v1} off {:e} {:e} gap {:e}", self.b.edges.len(), n.kn.domain(), dist(c.at(t0), p0), dist(c.at(t1), p1), dist(c.at(n.kn.domain().0), c.at(n.kn.domain().1)));
        }
        if let Curve::Nurbs(n) = &mut c {
            // Over the end of a closed curve: it goes round, as the edge does.
            if t1 > n.kn.domain().1 {
                n.periodic = true;
            }
        }
        let gap = dist(c.at(t0), p0).max(dist(c.at(t1), p1));
        self.b.edges.push(GEdge { curve: Some(c), t0, t1, v0, v1, tol: gap.max(1e-7), pcs: Vec::new() });
        let ei = self.b.edges.len() - 1;
        self.edges.insert(id, (ei, same));
        Ok((ei, same))
    }
    /// Edge uses of a face bound, oriented as STEP gives them (relative to the face normal).
    fn bound(&mut self, r: &Val) -> R<Result<Vec<(usize, bool)>, usize>> {
        let e = self.ent(r)?;
        let a = e.part("FACE_OUTER_BOUND").or_else(|| e.part("FACE_BOUND")).ok_or("STEP: face bound")?;
        let ori = a.get(2).and_then(Val::flag).ok_or("STEP: bound orientation")?;
        let l = self.ent(&a[1])?;
        if let Some(vl) = l.part("VERTEX_LOOP") {
            return Ok(Err(self.vertex(vl.get(1).ok_or("STEP: missing loop vertex")?)?));
        }
        let la = args(l, "EDGE_LOOP")?;
        let mut uses = Vec::new();
        let edges = la.get(1).and_then(Val::list).filter(|v| !v.is_empty()).ok_or("STEP: loop edges")?;
        for oe in edges {
            let o = self.ent(oe)?;
            let oa = args(o, "ORIENTED_EDGE")?.get(..5).ok_or("STEP: incomplete oriented edge")?;
            let (ei, same) = self.edge(&oa[3])?;
            let fl = oa[4].flag().ok_or("STEP: edge orientation")?;
            uses.push((ei, fl == same));
        }
        if !ori {
            uses.reverse();
            for u in uses.iter_mut() {
                u.1 = !u.1;
            }
        }
        Ok(Ok(uses))
    }
}

/// Start and end of an edge use in a face's parameter space (base parameter curve).
fn ends(pc: &PCurve, e: &GEdge, fw: bool) -> (P2, P2) {
    let (a, b) = (pc.at(e.t0), pc.at(e.t1));
    if fw { (a, b) } else { (b, a) }
}

/// The curve c moved by d along unit(c' x v) at every parameter (the section of an extrusion
/// along v offset by d): lines and circles in a plane across v exactly, others as a C1 cubic
/// B-spline on the same parameter within 1e-9 of the curve's size.
fn offset_curve(c: &Curve, v: P3, d: f64) -> R<Curve> {
    let n_at = |t: f64| -> P3 {
        let (_, dc) = c.d1(t);
        unit(cross(dc, v))
    };
    match c {
        Curve::Line { p, d: dl } => {
            let n = unit(cross(*dl, v));
            return Ok(Curve::Line { p: add(*p, mul(n, d)), d: *dl });
        }
        Curve::Circle { ax, r } if len(cross(ax.z, v)) < 1e-12 => {
            // In a plane across v: the normal is radial (outward when the circle turns about v).
            let s = dot(n_at(0.0), sub(c.at(0.0), ax.o)).signum();
            let r2 = r + s * d;
            if !(r2 > 0.0) {
                return Err("STEP: offset circle vanishes".into());
            }
            return Ok(Curve::Circle { ax: *ax, r: r2 });
        }
        _ => {}
    }
    let (t0, t1) = match c {
        Curve::Nurbs(nb) => nb.kn.domain(),
        Curve::Ellipse { .. } | Curve::Circle { .. } => (0.0, std::f64::consts::TAU),
        _ => return Err("STEP: offset of this curve unsupported".into()),
    };
    let f = |t: f64| add(c.at(t), mul(n_at(t), d));
    let df = |t: f64| {
        let h = 1e-6 * (t1 - t0);
        let (_, dc) = c.d1(t);
        let dn = mul(sub(n_at(t + h), n_at(t - h)), 1.0 / (2.0 * h));
        add(dc, mul(dn, d))
    };
    let size = {
        let ps: Vec<P3> = (0..=16).map(|k| f(t0 + (t1 - t0) * k as f64 / 16.0)).collect();
        let mut s: f64 = 0.0;
        for w in ps.windows(2) {
            s += dist(w[0], w[1]);
        }
        s.max(d.abs())
    };
    let tol = 1e-9 * size.max(1e-6);
    if std::env::var_os("BZK_DEBUG_OFFSET").is_some() {
        eprintln!("offset curve: t {t0}..{t1} d {d} size {size}");
        for k in 0..=8 {
            let t = t0 + (t1 - t0) * k as f64 / 8.0;
            eprintln!("  t {t}: c {:?} dc {:?} f {:?}", c.at(t), c.d1(t).1, f(t));
        }
    }
    // Hermite pieces, split until three interior points lie within tol.
    let herm = |a: f64, b: f64, s: f64| -> P3 {
        let h = b - a;
        let (p0, p1, d0, d1) = (f(a), f(b), df(a), df(b));
        let (s2, s3) = (s * s, s * s * s);
        let (h00, h10, h01, h11) = (2.0 * s3 - 3.0 * s2 + 1.0, s3 - 2.0 * s2 + s, -2.0 * s3 + 3.0 * s2, s3 - s2);
        add(add(mul(p0, h00), mul(d0, h10 * h)), add(mul(p1, h01), mul(d1, h11 * h)))
    };
    let mut ks: Vec<f64> = vec![t0, t1];
    if let Curve::Nurbs(nb) = c {
        let mut k: Vec<f64> = nb.kn.k.iter().copied().filter(|x| *x > t0 && *x < t1).collect();
        k.dedup();
        ks = std::iter::once(t0).chain(k).chain(std::iter::once(t1)).collect();
    }
    let mut out: Vec<f64> = vec![t0];
    for w in ks.windows(2) {
        let mut stack = vec![(w[0], w[1], 0u32)];
        let mut seg: Vec<f64> = Vec::new();
        while let Some((a, b, dp)) = stack.pop() {
            let bad = [0.25, 0.5, 0.75].iter().any(|&s| dist(herm(a, b, s), f(a + (b - a) * s)) > tol);
            if bad && dp < 24 {
                let m = 0.5 * (a + b);
                stack.push((m, b, dp + 1));
                stack.push((a, m, dp + 1));
            } else {
                if bad {
                    return Err("STEP: offset curve does not converge".into());
                }
                seg.push(b);
            }
        }
        out.extend(seg);
    }
    // C1 cubic with double interior knots: poles B0, then per piece B1, B2, then the end.
    let m = out.len() - 1;
    let mut poles: Vec<P3> = vec![f(out[0])];
    for k in 0..m {
        let (a, b) = (out[k], out[k + 1]);
        let h = b - a;
        poles.push(add(f(a), mul(df(a), h / 3.0)));
        poles.push(sub(f(b), mul(df(b), h / 3.0)));
    }
    poles.push(f(out[m]));
    let mut mults = vec![4usize];
    mults.extend(std::iter::repeat(2).take(m - 1));
    mults.push(4);
    let mut nb = Nurbs::new(3, &poles, None, &out, &mults);
    // A closed base curve (a full circle or ellipse) gives a closed offset: periodic like it.
    nb.periodic = c.period().is_some_and(|p| (p - (t1 - t0)).abs() < 1e-12 * p);
    Ok(Curve::Nurbs(Box::new(nb)))
}

/// Re-seaming a closed B-spline surface that a face spans across its end: exact, the surface only
/// starts elsewhere.
fn reseam_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_IMPORT_RESEAM").is_none())
}

fn ns_dom(ns: &crate::geom::NurbsS, d: usize) -> (f64, f64) {
    if d == 0 { ns.ku.domain() } else { ns.kv.domain() }
}

/// The parameter curve plus a linear correction: d0 at t0, d1 at t1 (exact for every form: a
/// line's and a trigonometric curve's affine part, a spline's Bezier poles).
fn add_linear(pc: &PCurve, t0: f64, t1: f64, d0: P2, d1: P2) -> PCurve {
    let k = [(d1[0] - d0[0]) / (t1 - t0), (d1[1] - d0[1]) / (t1 - t0)];
    let lin = |t: f64| [d0[0] + k[0] * (t - t0), d0[1] + k[1] * (t - t0)];
    match pc {
        PCurve::Line { o, d } => {
            let c = lin(0.0);
            PCurve::Line { o: [o[0] + c[0], o[1] + c[1]], d: [d[0] + k[0], d[1] + k[1]] }
        }
        PCurve::Trig { o, d, x, y } => {
            let c = lin(0.0);
            PCurve::Trig { o: [o[0] + c[0], o[1] + c[1]], d: [d[0] + k[0], d[1] + k[1]], x: *x, y: *y }
        }
        PCurve::Spline { knots, poles } => {
            let mut np = poles.clone();
            for (i, q) in np.iter_mut().enumerate() {
                // Pole i of piece i / 3 at the third i % 3 of its span (the last one at the end).
                let (kp, j) = if i == poles.len() - 1 { (knots.len() - 2, 3) } else { (i / 3, i % 3) };
                let t = knots[kp] + (knots[kp + 1] - knots[kp]) * j as f64 / 3.0;
                let c = lin(t);
                q[0] += c[0];
                q[1] += c[1];
            }
            PCurve::Spline { knots: knots.clone(), poles: np }
        }
    }
}

fn periodic_in() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_PERIODIC_IN").is_none())
}

/// The parameter nearest p on a closed B-spline curve. The search stops at the ends of the domain,
/// though the curve goes on at the other one.
fn around(c: &Curve, p: P3) -> f64 {
    let (a, b) = c.domain();
    let t = c.project(p, None);
    if t > a && t < b {
        return t;
    }
    let other = c.project(p, Some(if t <= a { b } else { a }));
    if dist(c.at(other), p) < dist(c.at(t), p) { other } else { t }
}

/// Edges over the end of a closed B-spline curve.
fn round_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_ROUND_EDGE").is_none())
}

fn snap_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_SNAP").is_some())
}

fn per_shift(x: f64, p: Option<f64>) -> f64 {
    match p {
        Some(p) => p * (x / p).round(),
        None => 0.0,
    }
}

/// An iso-parameter curve of a surface as a 3D curve parametrised like the surface: along v at
/// fixed u (dir 0) or along u at fixed v (dir 1).
fn iso(s: &Surface, dir: usize, c: f64) -> Option<Curve> {
    match (s, dir) {
        (Surface::Cyl(..) | Surface::Cone(..), 0) => {
            let (p, _, d) = s.d1(c, 0.0);
            Some(Curve::Line { p, d })
        }
        (Surface::Sphere(a, r), 0) => {
            let e = add(mul(a.x, c.cos()), mul(a.y, c.sin()));
            Some(Curve::Circle { ax: Ax { o: a.o, z: cross(e, a.z), x: e, y: a.z }, r: *r })
        }
        (Surface::Torus(a, rr, r), 0) => {
            let e = add(mul(a.x, c.cos()), mul(a.y, c.sin()));
            Some(Curve::Circle { ax: Ax { o: add(a.o, mul(e, *rr)), z: cross(e, a.z), x: e, y: a.z }, r: *r })
        }
        (Surface::Torus(a, rr, r), 1) => {
            let (sv, cv) = c.sin_cos();
            Some(Curve::Circle { ax: Ax { o: add(a.o, mul(a.z, r * sv)), z: a.z, x: a.x, y: a.y }, r: rr + r * cv })
        }
        (Surface::Cyl(a, r), 1) => Some(Curve::Circle { ax: Ax { o: add(a.o, mul(a.z, c)), ..*a }, r: *r }),
        (Surface::Revolution(bc, o, ax), 0) => {
            let o = *o;
            let ax = *ax;
            Some(bc.mapped(&|p| add(o, rotv(sub(p, o), ax, c)), &|v| rotv(v, ax, c)))
        }
        (Surface::Extrusion(bc, d), 0) => Some(Curve::Line { p: bc.at(c), d: *d }),
        (Surface::Nurbs(n), _) => {
            // The boundary row of poles at the domain's start; knots that go on beyond the domain
            // leave the surface's edge inside the net.
            let (ka, kb) = if dir == 0 { (&n.ku, &n.kv) } else { (&n.kv, &n.ku) };
            let (a, b) = ka.domain();
            if ((c - a) / (b - a) - ((c - a) / (b - a)).round()).abs() > 1e-9 {
                return None;
            }
            let nv = n.kv.n();
            let m = kb.n();
            let row = |i: usize| -> Vec<[f64; 4]> { (0..m).map(|j| if dir == 0 { n.pw[i * nv + j] } else { n.pw[j * nv + i] }).collect() };
            let q = if ka.k[1..=ka.deg].iter().all(|&x| x == a) { row(0) } else {
                extend::line_at(&ka.k, ka.deg, &(0..ka.n()).map(row).collect::<Vec<_>>(), a)?
            };
            let poles: Vec<P3> = q.iter().map(|x| [x[0] / x[3], x[1] / x[3], x[2] / x[3]]).collect();
            let w: Vec<f64> = q.iter().map(|x| x[3]).collect();
            let (ks, ms) = kb.distinct();
            Some(Curve::Nurbs(Box::new(Nurbs::new(kb.deg, &poles, if n.rational { Some(&w) } else { None }, &ks, &ms))))
        }
        _ => None,
    }
}

impl<'a> Imp<'a> {
    fn base_pc(&mut self, e: usize, f: usize) -> &(PCurve, f64) {
        if !self.pcs.contains_key(&(e, f)) {
            let ed = &self.b.edges[e];
            let s = &self.b.faces[f].surf;
            let hint = self.vuv.get(&(f, ed.v0)).copied();
            let tq = std::time::Instant::now();
            let mut r = match &ed.curve {
                Some(c) => rim::fit(c, ed.t0, ed.t1, s, self.tol, hint),
                None => unreachable!(),
            };
            if let (true, true, Some(c)) = (self.healed, r.1.is_finite(), &ed.curve) {
                r.1 = r.1.max(heal::between_knots(c, ed.t0, ed.t1, s, &r.0));
            }
            let us = tq.elapsed().as_secs_f64() * 1e6;
            if !r.1.is_finite() && std::env::var_os("BZK_DEBUG_PC").is_some() {
                if let Some(c) = &ed.curve {
                    for k in 0..=4 {
                        let t = ed.t0 + (ed.t1 - ed.t0) * k as f64 / 4.0;
                        let p = c.at(t);
                        let uv = s.invert(p, hint);
                        eprintln!("pc fail e{e} f{f}: t {t} p {p:?} uv {uv:?} back {:?} d {:e}", s.at(uv[0], uv[1]), dist(p, s.at(uv[0], uv[1])));
                    }
                }
            }
            if r.1.is_finite() {
                let (a, b) = (r.0.at(ed.t0), r.0.at(ed.t1));
                self.vuv.entry((f, ed.v0)).or_insert(a);
                self.vuv.entry((f, ed.v1)).or_insert(b);
            }
            if std::env::var("BZK_DEBUG").is_ok() {
                let kind = match &r.0 { PCurve::Line { .. } => "line".to_string(), PCurve::Trig { .. } => "trig".to_string(), PCurve::Spline { knots, .. } => format!("spline {}", knots.len()) };
                eprintln!("pcurve e{} f{} {:?} {} dev {:e} curve {:?} us {us:.1}", e, f, std::mem::discriminant(&self.b.faces[f].surf), kind, r.1, ed.curve.as_ref().map(std::mem::discriminant));
            }
            self.pcs.insert((e, f), r);
        }
        &self.pcs[&(e, f)]
    }
    /// Chains a wire's uses in parameter space: per use the shift of its base parameter curve,
    /// and the wire's net winding (in periods) in u and v.
    fn chain(&mut self, f: usize, w: &[(usize, bool)]) -> (Vec<P2>, [i64; 2], f64) {
        let (pu, pv) = (self.b.faces[f].surf.uperiod(), self.b.faces[f].surf.vperiod());
        let mut shifts = Vec::with_capacity(w.len());
        let mut prev_end: Option<P2> = None;
        let mut first: P2 = [0.0; 2];
        let mut gap: f64 = 0.0;
        for &(e, fw) in w {
            let pc = self.base_pc(e, f).0.clone();
            let (a, b) = ends(&pc, &self.b.edges[e], fw);
            let sh = match prev_end {
                None => {
                    first = a;
                    [0.0, 0.0]
                }
                Some(p) => [per_shift(p[0] - a[0], pu), per_shift(p[1] - a[1], pv)],
            };
            if let Some(p) = prev_end {
                let surf = &self.b.faces[f].surf;
                gap = gap.max(dist(surf.at(p[0], p[1]), surf.at(a[0] + sh[0], a[1] + sh[1])));
            }
            prev_end = Some([b[0] + sh[0], b[1] + sh[1]]);
            shifts.push(sh);
        }
        let end = prev_end.unwrap();
        let wu = pu.map_or(0, |p| ((end[0] - first[0]) / p).round() as i64);
        let wv = pv.map_or(0, |p| ((end[1] - first[1]) / p).round() as i64);
        let rest = [end[0] - wu as f64 * pu.unwrap_or(0.0), end[1] - wv as f64 * pv.unwrap_or(0.0)];
        let surf = &self.b.faces[f].surf;
        // Closing gap in space, and in parameters (an open parameter loop is not a valid wire).
        gap = gap.max(dist(surf.at(rest[0], rest[1]), surf.at(first[0], first[1])));
        if (rest[0] - first[0]).abs() > 1e-6 * (1.0 + first[0].abs()) && surf.uperiod().is_none() {
            gap = gap.max(1.0);
        }
        (shifts, [wu, wv], gap)
    }

    /// A wire whose parameter curves miss each other at their junctions by no more than the
    /// edges' own distance from the face (their fits' deviations): each junction's two ends
    /// moved to their midpoint, the curves corrected linearly along their length. False (and
    /// nothing changed) when a gap is larger or a seam is involved.
    fn snap_wire(&mut self, f: usize, w: &[(usize, bool)]) -> bool {
        let (sh, _, _) = self.chain(f, w);
        let n = w.len();
        let (pu, pv) = (self.b.faces[f].surf.uperiod(), self.b.faces[f].surf.vperiod());
        let surf = self.b.faces[f].surf.clone();
        let mut corr: Vec<[P2; 2]> = vec![[[0.0; 2]; 2]; n];
        let mut moved = vec![0.0f64; n];
        let mut any = false;
        for i in 0..n {
            let j = (i + 1) % n;
            let (ei, fwi) = w[i];
            let (ej, fwj) = w[j];
            let (pci, di) = self.base_pc(ei, f).clone();
            let (pcj, dj) = self.base_pc(ej, f).clone();
            let (_, bi) = ends(&pci, &self.b.edges[ei], fwi);
            let (aj, _) = ends(&pcj, &self.b.edges[ej], fwj);
            let p = [bi[0] + sh[i][0], bi[1] + sh[i][1]];
            let mut q = [aj[0] + sh[j][0], aj[1] + sh[j][1]];
            q = [q[0] + per_shift(p[0] - q[0], pu), q[1] + per_shift(p[1] - q[1], pv)];
            let g = dist(surf.at(p[0], p[1]), surf.at(q[0], q[1]));
            if g <= 1e-9 {
                continue;
            }
            // The gap within the curves' own distance from the face, and small against both
            // edges (their length from 9 samples): a fit gone astray is not snapped.
            let elen = |e: usize| -> f64 {
                let ed = &self.b.edges[e];
                let Some(c) = ed.curve.as_ref() else { return 0.0 };
                (0..8).map(|k| dist(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0), c.at(ed.t0 + (ed.t1 - ed.t0) * (k + 1) as f64 / 8.0))).sum()
            };
            let lmin = elen(ei).min(elen(ej));
            if !(g <= 2.0 * (di + dj)) || !di.is_finite() || !dj.is_finite() || !(g <= 1e-2 * lmin) || !(di.max(dj) <= 1e-2 * lmin) {
                return false;
            }
            if w.iter().filter(|x| x.0 == ei).count() > 1 || w.iter().filter(|x| x.0 == ej).count() > 1 {
                return false;
            }
            let m = [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])];
            corr[i][1] = [m[0] - p[0], m[1] - p[1]];
            corr[j][0] = [m[0] - q[0], m[1] - q[1]];
            let sm = surf.at(m[0], m[1]);
            moved[i] = moved[i].max(dist(sm, surf.at(p[0], p[1])));
            moved[j] = moved[j].max(dist(sm, surf.at(q[0], q[1])));
            any = true;
        }
        if !any {
            return false;
        }
        for i in 0..n {
            if corr[i] == [[0.0; 2]; 2] {
                continue;
            }
            let (e, fw) = w[i];
            let (t0, t1) = (self.b.edges[e].t0, self.b.edges[e].t1);
            let (c0, c1) = if fw { (corr[i][0], corr[i][1]) } else { (corr[i][1], corr[i][0]) };
            let (pc, dev) = self.base_pc(e, f).clone();
            let npc = add_linear(&pc, t0, t1, c0, c1);
            self.pcs.insert((e, f), (npc, dev + moved[i]));
        }
        true
    }

    /// Where two uses meet at a singular point of the surface (a pole or apex) with different u,
    /// inserts a degenerate edge between them, as OCCT's representation needs. The last such
    /// junction of a wire closes it without winding around; earlier ones take the short way.
    fn fix_singular(&mut self, f: usize, wires: &mut [Vec<(usize, bool)>]) {
        let pu = match self.b.faces[f].surf.uperiod() {
            Some(p) => p,
            None => return,
        };
        let single = wires.len() == 1;
        for w in wires.iter_mut() {
            let n = w.len();
            let se: Vec<(P2, P2)> = w.iter().map(|&(e, fw)| {
                let pc = self.base_pc(e, f).0.clone();
                ends(&pc, &self.b.edges[e], fw)
            }).collect();
            // Junction i is between use i-1 and use i.
            let singular = |me: &Self, i: usize| -> bool {
                let (_, p) = se[(i + n - 1) % n];
                let (a, _) = se[i];
                let g = a[0] - p[0];
                let g = g - pu * (g / pu).round();
                let (_, su, _) = me.b.faces[f].surf.d1(p[0], p[1]);
                g.abs() > 1e-9 && len(su) < 1e-7 && (a[1] - p[1]).abs() < 1e-7
            };
            let js: Vec<usize> = (0..n).filter(|&i| singular(self, i)).collect();
            if js.is_empty() {
                continue;
            }
            // Start right after the last singular junction.
            let r = *js.last().unwrap();
            let order: Vec<usize> = (0..n).map(|k| (r + k) % n).collect();
            // Plan: per use (in order), an optional degenerate edge before it (p, d); the
            // closing one after the last use. `adj` turns the first intermediate jump around.
            let plan = |adj: f64| -> (Vec<Option<(P2, f64)>>, (P2, f64)) {
                let mut pos: Option<P2> = None;
                let start = se[order[0]].0;
                let mut before = Vec::with_capacity(n);
                let mut first = true;
                for &i in &order {
                    let (a, b) = se[i];
                    let mut sh = 0.0;
                    let mut deg = None;
                    if let Some(p) = pos {
                        if js.contains(&i) {
                            let g = a[0] - p[0];
                            let mut d = g - pu * (g / pu).round();
                            if first {
                                d += adj;
                                first = false;
                            }
                            sh = (p[0] + d) - a[0];
                            deg = Some((p, d));
                        } else {
                            sh = pu * ((p[0] - a[0]) / pu).round();
                        }
                    }
                    before.push(deg);
                    pos = Some([b[0] + sh, b[1]]);
                }
                let p = pos.unwrap();
                (before, (p, start[0] - p[0]))
            };
            let build = |me: &mut Self, (before, close): (Vec<Option<(P2, f64)>>, (P2, f64))| -> Vec<(usize, bool)> {
                let mut out: Vec<(usize, bool)> = Vec::with_capacity(n + js.len());
                for (k, &i) in order.iter().enumerate() {
                    if let Some((p, d)) = before[k] {
                        me.degen(f, w[i], p, d, &mut out);
                    }
                    out.push(w[i]);
                }
                me.degen(f, w[order[0]], close.0, close.1, &mut out);
                out
            };
            let mut out = build(self, plan(0.0));
            if single && js.len() >= 2 && self.wire_area(f, &out) < 0.0 {
                // The other way round at the first pole.
                let (before, _) = plan(0.0);
                let d1 = before.iter().flatten().next().map(|x| x.1).unwrap_or(0.0);
                let alt = build(self, plan(-d1.signum() * pu));
                if self.wire_area(f, &alt) > 0.0 {
                    out = alt;
                }
            }
            *w = out;
        }
    }

    /// Signed area of a wire in parameter space (chained).
    fn wire_area(&mut self, f: usize, w: &[(usize, bool)]) -> f64 {
        let (sh, _, _) = self.chain(f, w);
        let mut pts: Vec<P2> = Vec::new();
        for (k, &(e, fw)) in w.iter().enumerate() {
            let pc = self.base_pc(e, f).0.clone();
            let ed = &self.b.edges[e];
            for i in 0..8 {
                let x = i as f64 / 8.0;
                let t = if fw { ed.t0 + (ed.t1 - ed.t0) * x } else { ed.t1 - (ed.t1 - ed.t0) * x };
                let p = pc.at(t);
                pts.push([p[0] + sh[k][0], p[1] + sh[k][1]]);
            }
        }
        let mut a = 0.0;
        for i in 0..pts.len() {
            let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
            a += p[0] * q[1] - q[0] * p[1];
        }
        0.5 * a
    }

    /// A degenerate edge at the start vertex of `next`, from parameter point p along u by d.
    /// On a bounded spline surface with a collapsed boundary line (a pole), consecutive uses
    /// meet at the same point but at different parameters along that line: a degenerate edge
    /// along the line joins them, as in OCCT's representation. The junction must lie on a
    /// boundary line of the domain, the whole segment between the two parameter points must map
    /// to the one point, and the partial along it must vanish.
    fn fix_spline_poles(&mut self, f: usize, wires: &mut [Vec<(usize, bool)>]) {
        let surf = self.b.faces[f].surf.clone();
        let Surface::Nurbs(ns) = &surf else { return };
        let ((ul, uh), (vl, vh)) = (ns.ku.domain(), ns.kv.domain());
        for w in wires.iter_mut() {
            let n = w.len();
            let se: Vec<(P2, P2)> = w
                .iter()
                .map(|&(e, fw)| {
                    let pc = self.base_pc(e, f).0.clone();
                    ends(&pc, &self.b.edges[e], fw)
                })
                .collect();
            let mut out = Vec::with_capacity(n + 2);
            for i in 0..n {
                let (_, p) = se[(i + n - 1) % n];
                let (a, _) = se[i];
                let (du, dv) = (a[0] - p[0], a[1] - p[1]);
                let (sp, su, sv) = surf.d1(p[0], p[1]);
                let scale = 1.0 + len(sp);
                let on = |x: f64, lo: f64, hi: f64| (x - lo).abs() <= 1e-9 * (hi - lo) || (x - hi).abs() <= 1e-9 * (hi - lo);
                let along_v = du.abs() <= 1e-9 * (uh - ul) && dv.abs() > 1e-9 * (vh - vl) && on(p[0], ul, uh);
                let along_u = dv.abs() <= 1e-9 * (vh - vl) && du.abs() > 1e-9 * (uh - ul) && on(p[1], vl, vh);
                let flat = (along_v && dot(sv, sv) <= 1e-12 * dot(su, su)) || (along_u && dot(su, su) <= 1e-12 * dot(sv, sv));
                let collapsed = flat
                    && (0..=8).all(|k| {
                        let t = k as f64 / 8.0;
                        dist(sp, surf.at(p[0] + t * du, p[1] + t * dv)) <= 1e-9 * scale
                    });
                if collapsed {
                    let (e, fw) = w[i];
                    let v = if fw { self.b.edges[e].v0 } else { self.b.edges[e].v1 };
                    let l = (du * du + dv * dv).sqrt();
                    self.b.edges.push(GEdge { curve: None, t0: 0.0, t1: l, v0: v, v1: v, tol: 1e-7, pcs: Vec::new() });
                    let de = self.b.edges.len() - 1;
                    self.pcs.insert((de, f), (PCurve::Line { o: p, d: [du / l, dv / l] }, 0.0));
                    out.push((de, true));
                }
                out.push(w[i]);
            }
            *w = out;
        }
    }

    /// The end of a closed spline surface that a single loop around it closes over: the domain's
    /// end on the face's side (left of the loop), if that line is one point.
    fn spline_pole(&self, ns: &NurbsS, dir: usize, sgn: i64, v: Option<usize>) -> Option<(f64, Option<usize>)> {
        if std::env::var_os("BZK_NO_CLOSED_POLE").is_some() {
            return None;
        }
        let (across, along) = if dir == 0 { (ns.kv.domain(), ns.ku.domain()) } else { (ns.ku.domain(), ns.kv.domain()) };
        let end = if (sgn > 0) == (dir == 0) { across.1 } else { across.0 };
        let at = |x: f64| if dir == 0 { ns.at(x, end) } else { ns.at(end, x) };
        let p = v.map_or(at(along.0), |v| self.b.verts[v].p);
        (0..=32).all(|k| dist(p, at(along.0 + (along.1 - along.0) * k as f64 / 32.0)) <= 1e-7).then_some((end, v))
    }

    fn degen(&mut self, f: usize, next: (usize, bool), p: P2, d: f64, out: &mut Vec<(usize, bool)>) {
        if d.abs() < 1e-12 {
            return;
        }
        let (e, fw) = next;
        let v = if fw { self.b.edges[e].v0 } else { self.b.edges[e].v1 };
        self.b.edges.push(GEdge { curve: None, t0: 0.0, t1: d.abs(), v0: v, v1: v, tol: 1e-7, pcs: Vec::new() });
        let de = self.b.edges.len() - 1;
        self.pcs.insert((de, f), (PCurve::Line { o: [p[0].min(p[0] + d), p[1]], d: [1.0, 0.0] }, 0.0));
        out.push((de, d > 0.0));
    }

    /// Splits edge e at curve parameter t: e keeps [t0, t], a new edge takes [t, t1]; every wire
    /// (all faces', and `local`) is updated. Returns the new edge.
    fn split_edge(&mut self, e: usize, t: f64, local: &mut Vec<Vec<(usize, bool)>>) -> usize {
        let ed = self.b.edges[e].clone();
        let p = ed.curve.as_ref().unwrap().at(t);
        self.b.verts.push(GVert { p, tol: 1e-7 });
        let vn = self.b.verts.len() - 1;
        self.b.edges.push(GEdge { curve: ed.curve.clone(), t0: t, t1: ed.t1, v0: vn, v1: ed.v1, tol: ed.tol, pcs: Vec::new() });
        let e2 = self.b.edges.len() - 1;
        let x = &mut self.b.edges[e];
        x.t1 = t;
        x.v1 = vn;
        let rep = |w: &mut Vec<(usize, bool)>| {
            let mut out = Vec::with_capacity(w.len() + 1);
            for &(y, fw) in w.iter() {
                if y == e {
                    if fw {
                        out.push((e, true));
                        out.push((e2, true));
                    } else {
                        out.push((e2, false));
                        out.push((e, false));
                    }
                } else {
                    out.push((y, fw));
                }
            }
            *w = out;
        };
        for f in self.b.faces.iter_mut() {
            for w in f.wires.iter_mut() {
                rep(w);
            }
        }
        for w in local.iter_mut() {
            rep(w);
        }
        self.pcs.retain(|q, _| q.0 != e);
        e2
    }

    /// The range a wire covers in parameter direction `dir`, chained, from n steps per edge.
    fn wire_range(&mut self, f: usize, w: &[(usize, bool)], dir: usize, n: usize) -> (f64, f64) {
        let (sh, _, _) = self.chain(f, w);
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for (k, &(e, _)) in w.iter().enumerate() {
            let pc = self.base_pc(e, f).0.clone();
            let ed = &self.b.edges[e];
            for i in 0..=n {
                let t = ed.t0 + (ed.t1 - ed.t0) * i as f64 / n as f64;
                let x = pc.at(t)[dir] + sh[k][dir];
                lo = lo.min(x);
                hi = hi.max(x);
            }
        }
        (lo, hi)
    }

    /// The place of edge e near t where its point on face f really has the parameter c. The fitted
    /// curve that gave t may lie along the edge by its tolerance; both parts are fitted again and
    /// would end that far beside the seam.
    fn exactly_at(&self, f: usize, e: usize, t: f64, dir: usize, c: f64, per: f64) -> f64 {
        let (Some((pc, _)), Some(curve)) = (self.pcs.get(&(e, f)), &self.b.edges[e].curve) else { return t };
        let surf = &self.b.faces[f].surf;
        let (t0, t1) = (self.b.edges[e].t0, self.b.edges[e].t1);
        let h = 1e-6 * (t1 - t0);
        let rate = (pc.at((t + h).min(t1))[dir] - pc.at((t - h).max(t0))[dir]) / ((t + h).min(t1) - (t - h).max(t0));
        let off = |t: f64| {
            let d = surf.invert(curve.at(t), Some(pc.at(t)))[dir] - c;
            d - per * (d / per).round()
        };
        let beside = |d: f64| {
            let (_, su, sv) = surf.d1(pc.at(t)[0], pc.at(t)[1]);
            d.abs() * len(if dir == 0 { su } else { sv })
        };
        let first = off(t);
        if !(beside(first) > 2e-8) || !(rate.abs() > 0.0) || std::env::var_os("BZK_NO_EXACT_SEAM").is_some() {
            return t;
        }
        let (mut best, mut x) = ((first.abs(), t), t);
        for _ in 0..5 {
            x -= off(x) / rate;
            if !(x > t0 && x < t1) {
                break;
            }
            let d = off(x).abs();
            if d < best.0 {
                best = (d, x);
            }
        }
        best.1
    }

    /// The index of the use of wire `wi` starting at parameter c (direction `dir`, modulo the
    /// period), creating a vertex there (moving a ring's only vertex, or splitting an edge).
    /// A loop that passes c several times (the end of a thread) is met where it lies furthest
    /// toward `side`, the face's side of it: a seam from anywhere else would cross the loop.
    fn vertex_at(&mut self, f: usize, wires: &mut Vec<Vec<(usize, bool)>>, wi: usize, dir: usize, c: f64, per: f64, side: f64) -> R<usize> {
        let red = |x: f64| x - per * (x / per).round();
        let w = wires[wi].clone();
        let mut ends_on = Vec::new();
        for k in 0..w.len() {
            let (e, fw) = w[k];
            let pc = self.base_pc(e, f).0.clone();
            let (st, _) = ends(&pc, &self.b.edges[e], fw);
            if red(st[dir] - c).abs() < 1e-9 {
                ends_on.push((side * st[1 - dir], k));
            }
        }
        if side == 0.0 || !turns::on() {
            if let Some(x) = ends_on.first() {
                return Ok(x.1);
            }
        }
        let mut hits: Vec<(f64, usize, f64)> = Vec::new();
        for k in 0..w.len() {
            let (e, _) = w[k];
            let ed = self.b.edges[e].clone();
            let pc = self.base_pc(e, f).0.clone();
            let g = |t: f64| red(pc.at(t)[dir] - c);
            // A helix passes c once a turn.
            let turns = (pc.at(ed.t1)[dir] - pc.at(ed.t0)[dir]).abs() / per;
            let n = if turns > 4.0 && turns < 1e4 { (16.0 * turns) as usize } else { 64 };
            for i in 0..n {
                let (ta, tb) = (ed.t0 + (ed.t1 - ed.t0) * i as f64 / n as f64, ed.t0 + (ed.t1 - ed.t0) * (i + 1) as f64 / n as f64);
                let (ga, gb) = (g(ta), g(tb));
                if ga * gb <= 0.0 && (ga - gb).abs() < per / 2.0 {
                    let (mut lo, mut hi) = (ta, tb);
                    for _ in 0..80 {
                        let m = 0.5 * (lo + hi);
                        if (g(lo) <= 0.0) == (g(m) <= 0.0) { lo = m } else { hi = m }
                    }
                    let t = 0.5 * (lo + hi);
                    // Where an interval starts on c the halving can run to its other end.
                    if g(t).abs() < 1e-7 * per || side == 0.0 || !turns::on() {
                        hits.push((side * pc.at(t)[1 - dir], k, t));
                    }
                }
            }
        }
        let far = |a: f64, b: f64| a > b + 1e-5 * (1.0 + b.abs());
        let first = hits.first().copied();
        let hit = if side == 0.0 || !turns::on() { first } else {
            hits.iter().copied().fold(first, |m, x| if m.is_some_and(|m| far(x.0, m.0)) { Some(x) } else { m })
        };
        let vertex = ends_on.iter().copied().fold(None, |m: Option<(f64, usize)>, x| if m.is_none_or(|m| far(x.0, m.0)) { Some(x) } else { m });
        if let Some(v) = vertex {
            if !hit.is_some_and(|h| far(h.0, v.0)) {
                return Ok(v.1);
            }
        }
        let (_, k, t) = hit.ok_or("seam: no crossing on the loop")?;
        let (e, _) = w[k];
        let ed = self.b.edges[e].clone();
        let t = self.exactly_at(f, e, t, dir, c, per);
        let ring = w.len() == 1 && ed.v0 == ed.v1 && ed.curve.as_ref().and_then(|c| c.period()).is_some();
        let shared = self.b.edges.iter().enumerate().any(|(i, x)| i != e && (x.v0 == ed.v0 || x.v1 == ed.v0));
        if ring && !shared {
            let pnew = ed.curve.as_ref().unwrap().at(t);
            let ee = &mut self.b.edges[e];
            ee.t1 = t + (ee.t1 - ee.t0);
            ee.t0 = t;
            self.b.verts[ed.v0].p = pnew;
            self.pcs.retain(|q, _| q.0 != e);
            return Ok(0);
        }
        self.split_edge(e, t, wires);
        let vn = self.b.edges[e].v1;
        let w = &wires[wi];
        (0..w.len())
            .find(|&j| {
                let (x, xf) = w[j];
                (if xf { self.b.edges[x].v0 } else { self.b.edges[x].v1 }) == vn
            })
            .ok_or_else(|| "seam: split lost".to_string())
    }

    /// Check the original loop before the new seam connects it to the
    /// other end. A point on that seam says nothing about either rim.
    fn detached_loop(&mut self, f: usize, wire: &[(usize, bool)]) -> bool {
        let tol = self.tol.max(1e-7);
        wire.iter().all(|&(e, _)| {
            self.base_pc(e, f);
            let (pc, dev) = &self.pcs[&(e, f)];
            if *dev <= tol {
                return false;
            }
            let edge = &self.b.edges[e];
            let Some(curve) = &edge.curve else { return false };
            let surf = &self.b.faces[f].surf;
            (0..=32).all(|k| {
                let t = edge.t0 + (edge.t1 - edge.t0) * (k as f64 / 32.0);
                let [u, v] = pc.at(t);
                dist(curve.at(t), surf.at(u, v)) > tol
            })
        })
    }

    /// Joins two loops winding once around the surface (in direction `dir`) with a seam, or
    /// closes one such loop at the singular point `pole` with a seam and a degenerate edge. The
    /// seam runs from the loop going around forwards toward the face (its left side), at a
    /// parameter no hole of the face covers.
    fn seam_face(&mut self, f: usize, wires: &mut Vec<Vec<(usize, bool)>>, wind: &[[i64; 2]], dir: usize, pole: Option<(f64, Option<usize>)>) -> R<()> {
        let surf = self.b.faces[f].surf.clone();
        let o = 1 - dir;
        let per = if dir == 0 { surf.uperiod() } else { surf.vperiod() }.ok_or("seam: not periodic")?;
        let per_o = if o == 0 { surf.uperiod() } else { surf.vperiod() };
        // Left of a forward traversal in u is +v; in v it is -u.
        let sigma = if dir == 0 { 1.0 } else { -1.0 };
        let fwd_loop = (0..wires.len()).find(|&i| wind[i][dir] > 0);
        let back_loop = (0..wires.len()).find(|&i| wind[i][dir] < 0);
        let band = fwd_loop.is_some() && back_loop.is_some();
        let ia = match (band, fwd_loop, back_loop) {
            (true, Some(a), _) => a,
            (false, Some(a), None) | (false, None, Some(a)) => a,
            _ => return Err("seam: loops".into()),
        };
        // Free seam parameter: off every hole's range.
        let holes: Vec<usize> = (0..wires.len()).filter(|&i| wind[i][dir] == 0).collect();
        let mut forbidden: Vec<(f64, f64)> = Vec::new();
        for &h in &holes {
            let w = wires[h].clone();
            forbidden.push(self.wire_range(f, &w, dir, 8));
        }
        let red = |x: f64| x - per * (x / per).round();
        let free = |c: f64| forbidden.iter().all(|&(lo, hi)| {
            let m = 0.5 * (lo + hi);
            let half = 0.5 * (hi - lo) + 1e-6 * per;
            red(c - m).abs() > half
        });
        // Blocked: vertices of the loops going around (except a ring's only vertex, which can
        // move) and hole ranges. The seam goes through the middle of the widest free gap, away
        // from vertices where an edge may leave tangentially along the seam.
        let mut blocked: Vec<(f64, f64)> = forbidden.iter().map(|&(lo, hi)| (lo, hi)).collect();
        let mut ring_u: Option<f64> = None;
        for wi in [Some(ia), if band { back_loop } else { None }].into_iter().flatten() {
            let w = wires[wi].clone();
            let ring = w.len() == 1 && {
                let ed = &self.b.edges[w[0].0];
                ed.v0 == ed.v1 && !self.b.edges.iter().enumerate().any(|(i, x)| i != w[0].0 && (x.v0 == ed.v0 || x.v1 == ed.v0))
            };
            for &(e, fw) in &w {
                let pc = self.base_pc(e, f).0.clone();
                let u = ends(&pc, &self.b.edges[e], fw).0[dir];
                if ring {
                    ring_u.get_or_insert(u);
                } else {
                    blocked.push((u, u));
                }
            }
        }
        // An old seam still references both end vertices until compaction.
        // Reuse aligned ends without moving either vertex or splitting a rim.
        if band && wires.len() == 2 && wires.iter().all(|w| {
            w.len() == 1 && {
                let ed = &self.b.edges[w[0].0];
                ed.v0 == ed.v1 && match (&surf, &ed.curve) {
                    (Surface::Cyl(..), Some(Curve::Circle { .. })) => true,
                    (Surface::Extrusion(c, _), Some(Curve::Ellipse { .. })) => matches!(**c, Curve::Ellipse { .. }),
                    _ => false,
                }
            }
        }) {
            let mut u = [0.0; 2];
            for (j, w) in wires.iter().enumerate() {
                let (e, fw) = w[0];
                let pc = self.base_pc(e, f).0.clone();
                u[j] = ends(&pc, &self.b.edges[e], fw).0[dir];
            }
            if red(u[0] - u[1]).abs() < 1e-10 {
                blocked.clear();
                ring_u = Some(u[ia]);
            }
        }
        // A closed B-spline surface is not periodic beyond its domain in OCCT: its seam is the
        // domain's end.
        let nurbs_end = match &surf {
            Surface::Nurbs(n) => Some(if dir == 0 { n.ku.domain().0 } else { n.kv.domain().0 }),
            _ => None,
        };
        let c_s = if let Some(c) = nurbs_end {
            if blocked.iter().any(|&(lo, hi)| {
                let m = 0.5 * (lo + hi);
                red(c - m).abs() < 0.5 * (hi - lo) + 1e-9 * per && hi > lo
            }) {
                return Err("seam: a hole crosses the end of a closed B-spline surface".into());
            }
            c
        } else if blocked.is_empty() {
            ring_u.unwrap_or(0.0)
        } else {
            let mut iv: Vec<(f64, f64)> = blocked.iter().map(|&(lo, hi)| (lo.rem_euclid(per), lo.rem_euclid(per) + (hi - lo))).collect();
            iv.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            let mut best = (f64::NEG_INFINITY, 0.0);
            let mut reach = iv[0].1;
            for k in 0..iv.len() {
                reach = reach.max(iv[k].1);
                let next = if k + 1 < iv.len() { iv[k + 1].0 } else { iv[0].0 + per };
                if next - reach > best.0 {
                    best = (next - reach, 0.5 * (reach + next));
                }
            }
            if best.0 <= 1e-9 * per {
                return Err("seam: no free position".into());
            }
            best.1
        };
        let _ = free;
        // The face lies to the left of the anchor loop's direction of travel.
        let sg = sigma * (wind[ia][dir] as f64).signum();
        let side = if per_o.is_some() { 0.0 } else { sg };
        let ka = self.vertex_at(f, wires, ia, dir, c_s, per, side)?;
        let mut wa = wires[ia].clone();
        wa.rotate_left(ka);
        let (e0, fw0) = wa[0];
        let va = if fw0 { self.b.edges[e0].v0 } else { self.b.edges[e0].v1 };
        let start_of = |me: &mut Self, uses: &[(usize, bool)]| -> P2 {
            let (e, fw) = uses[0];
            let pc = me.base_pc(e, f).0.clone();
            ends(&pc, &me.b.edges[e], fw).0
        };
        let sa = start_of(self, &wa);
        let c_s = sa[dir];
        let pa = sa[o];
        // Target on the other side: toward the face.
        let toward = |pb: f64| -> R<f64> {
            match per_o {
                Some(p) => {
                    let d = (sg * (pb - pa)).rem_euclid(p);
                    Ok(pa + sg * d)
                }
                None => {
                    if sg * (pb - pa) > 0.0 { Ok(pb) } else { Err("seam: face on the wrong side".to_string()) }
                }
            }
        };
        let new_seam = |me: &mut Self, from: (usize, f64), to: (usize, f64)| -> R<(usize, bool)> {
            let curve = iso(&surf, dir, c_s).ok_or("seam: no iso curve")?;
            let fwd = from.1 <= to.1;
            let ((v0, t0), (v1, t1)) = if fwd { (from, to) } else { (to, from) };
            let mut d = [0.0; 2];
            d[o] = 1.0;
            let mut org = [0.0; 2];
            org[dir] = c_s;
            let gap = dist(curve.at(t0), me.b.verts[v0].p).max(dist(curve.at(t1), me.b.verts[v1].p));
            me.b.edges.push(GEdge { curve: Some(curve), t0, t1, v0, v1, tol: gap.max(1e-7), pcs: Vec::new() });
            let ei = me.b.edges.len() - 1;
            me.pcs.insert((ei, f), (PCurve::Line { o: org, d }, 0.0));
            Ok((ei, fwd))
        };
        if band {
            let ib = back_loop.unwrap();
            let kb = self.vertex_at(f, wires, ib, dir, c_s, per, -side)?;
            // vertex_at may have split an edge of A as well (shared edge): refresh A.
            let mut wa2 = wires[ia].clone();
            let ka2 = (0..wa2.len()).find(|&j| {
                let (x, xf) = wa2[j];
                (if xf { self.b.edges[x].v0 } else { self.b.edges[x].v1 }) == va
            }).ok_or("seam: anchor lost")?;
            wa2.rotate_left(ka2);
            let mut wb = wires[ib].clone();
            wb.rotate_left(kb);
            let (eb, fwb) = wb[0];
            let vb = if fwb { self.b.edges[eb].v0 } else { self.b.edges[eb].v1 };
            let pb = toward(start_of(self, &wb)[o])?;
            let (s, fwd) = new_seam(self, (va, pa), (vb, pb))?;
            let mut w = wa2;
            w.push((s, fwd));
            w.extend(wb.iter().copied());
            w.push((s, !fwd));
            let (lo, hi) = (ia.min(ib), ia.max(ib));
            wires.remove(hi);
            wires.remove(lo);
            wires.insert(0, w);
            return Ok(());
        }
        // One loop around a singular point.
        let (pp, pv) = pole.ok_or("seam: one loop around, no pole")?;
        let pp = toward(pp)?;
        let vp = match pv {
            Some(v) => v,
            None => {
                let mut uv = [0.0; 2];
                uv[dir] = c_s;
                uv[o] = pp;
                self.b.verts.push(GVert { p: surf.at(uv[0], uv[1]), tol: 1e-7 });
                self.b.verts.len() - 1
            }
        };
        let (s, fwd) = new_seam(self, (va, pa), (vp, pp))?;
        // Degenerate edge along the pole line, one period long.
        let mut org = [0.0; 2];
        org[o] = pp;
        org[dir] = c_s;
        let mut d = [0.0; 2];
        d[dir] = 1.0;
        self.b.edges.push(GEdge { curve: None, t0: 0.0, t1: per, v0: vp, v1: vp, tol: 1e-7, pcs: Vec::new() });
        let de = self.b.edges.len() - 1;
        self.pcs.insert((de, f), (PCurve::Line { o: org, d }, 0.0));
        let mut w = wa.clone();
        w.push((s, fwd));
        w.push((de, wind[ia][dir] < 0));
        w.push((s, !fwd));
        wires.remove(ia);
        wires.insert(0, w);
        Ok(())
    }
}

pub fn import(src: &[u8]) -> R<GBrep> {
    read(src, None).map(fans_apart)
}

/// Parts of a solid that touch in a point get a vertex each there: every vertex is a manifold one
/// for the operations.
fn fans_apart(mut g: GBrep) -> GBrep {
    if std::env::var_os("BZK_NO_IMPORT_FANS").is_none() {
        let second = g.second_fans();
        g.split_fans(second);
    }
    g
}

/// Return the STEP solid entity number for each output solid.
/// Repeated occurrences share a source number, in placement order.
pub fn import_with_sources(src: &[u8]) -> R<(GBrep, Vec<u32>)> {
    let mut ids = Vec::new();
    let g = fans_apart(read(src, Some(&mut ids))?);
    Ok((g, ids))
}

fn shell_faces(im: &Imp<'_>, shell: &Val, reverse: bool) -> R<Vec<(u32, bool)>> {
    let sh = im.ent(shell)?;
    let fl = args(sh, "CLOSED_SHELL")?.get(1).and_then(Val::list)
        .filter(|v| !v.is_empty()).ok_or("STEP: shell faces")?;
    let mut faces = Vec::new();
    for fr in fl {
        let fe = im.ent(fr)?;
        if let Some(oa) = fe.part("ORIENTED_FACE") {
            let orientation = oa.get(3).and_then(Val::flag).ok_or("STEP: face orientation")?;
            faces.push((oa[2].r().ok_or("STEP: oriented face")?, orientation ^ reverse));
        } else {
            faces.push((fr.r().ok_or("STEP: face reference")?, !reverse));
        }
    }
    Ok(faces)
}

fn read(src: &[u8], mut sources: Option<&mut Vec<u32>>) -> R<GBrep> {
    let _budget = crate::budget::guard();
    let file = step::parse(src)?;
    let mut contexts = units::Contexts::default();
    let tol = std::env::var("BZK_PCTOL").ok().and_then(|s| s.parse().ok()).unwrap_or(1e-7);
    let mut im = Imp::new(&file, 1., 1., tol);
    let mut assembly = false;
    let mut groups = Vec::new();
    let mut shells_in: Vec<Vec<(u32, bool)>> = Vec::new();
    for (id, e) in file.numbered() {
        contexts.observe(&file, e)?;
        let shell = match e.name() {
            "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS" => e.args().get(1).ok_or("STEP: missing shell")?,
            "MAPPED_ITEM" | "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" | "NEXT_ASSEMBLY_USAGE_OCCURRENCE" => {
                assembly = true;
                continue;
            }
            _ if e.has("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") => {
                assembly = true;
                continue;
            }
            "FACETED_BREP" | "CSG_SOLID" | "EXTRUDED_AREA_SOLID" | "REVOLVED_AREA_SOLID" => {
                return Err(format!("STEP: solid {} unsupported", e.name()));
            }
            _ if e.has("SOLID_MODEL") || e.has("FACETED_BREP") || e.has("BREP_WITH_VOIDS") => {
                return Err("STEP: unsupported complex solid".into());
            }
            _ => continue,
        };
        let first = shells_in.len();
        shells_in.push(shell_faces(&im, shell, false)?);
        if e.name() == "BREP_WITH_VOIDS" {
            let holes = e.args().get(2).and_then(Val::list)
                .filter(|v| !v.is_empty()).ok_or("STEP: missing void shells")?;
            for hole in holes {
                let a = args(im.ent(hole)?, "ORIENTED_CLOSED_SHELL")?;
                if a.get(3).and_then(Val::flag) != Some(false) {
                    return Err("STEP: void shell must be reversed".into());
                }
                shells_in.push(shell_faces(&im, &a[2], true)?);
            }
        }
        groups.push(first..shells_in.len());
        if let Some(ids) = &mut sources {
            ids.push(id);
        }
    }
    if shells_in.is_empty() {
        return Err("STEP: no solid".into());
    }
    if assembly {
        // Assembly occurrences replace the list of prototype solids.
        if let Some(ids) = &mut sources {
            ids.clear();
        }
        return instances::place(&im, &shells_in, &groups, sources);
    }
    (im.len, im.ang) = contexts.resolve(&file, groups.len())?;
    read_groups(im, &shells_in, &groups)
}

fn read_groups(im: Imp<'_>, shells_in: &[Vec<(u32, bool)>], groups: &[std::ops::Range<usize>]) -> R<GBrep> {
    let mut body = read_shells(im, shells_in)?;
    if groups.len() != shells_in.len() {
        // Check the declared hosts independently using the kernel's shell classifier.
        if body.faces.iter().any(|f| f.wires.is_empty() || f.wires.iter().any(Vec::is_empty)) {
            return Err("STEP: empty boundary in solid with voids".into());
        }
        let expected: Vec<Vec<_>> = groups.iter().cloned().map(Iterator::collect).collect();
        let shells = std::mem::take(&mut body.shells);
        let (lo, hi) = crate::gprim::bbox(&body);
        let diagonal = dist(lo, hi);
        if !diagonal.is_finite() || diagonal <= 0. {
            return Err("STEP: invalid void shell extent".into());
        }
        crate::gbool::assemble(&mut body, 2e-3 * diagonal)?;
        for shell in &mut body.shells {
            shell.sort_unstable();
        }
        if body.shells != shells || body.solids != expected {
            return Err("STEP: inconsistent void shell membership".into());
        }
    }
    Ok(body)
}

/// The solids as the file has them; where that cannot be read, with its poor edges recomputed.
fn read_shells(im: Imp<'_>, shells_in: &[Vec<(u32, bool)>]) -> R<GBrep> {
    let again = Imp::new(im.f, im.len, im.ang, im.tol);
    let first = read_shells_once(im, shells_in, false);
    match first {
        Err(e) if heal::on() => read_shells_once(again, shells_in, true).map_err(|_| e),
        r => r,
    }
}

fn read_shells_once(mut im: Imp<'_>, shells_in: &[Vec<(u32, bool)>], heal: bool) -> R<GBrep> {
    let file = im.f;
    let mut all_faces: Vec<(usize, Vec<usize>)> = Vec::new();
    for sh in shells_in {
        let mut face_ids = Vec::new();
        for &(fid, ori) in sh {
            let fe = file.get(fid).ok_or("STEP: face missing")?;
            let a = fe.part("ADVANCED_FACE").or_else(|| fe.part("FACE_SURFACE")).ok_or_else(|| format!("STEP: face {} unsupported", fe.name()))?;
            let a = a.get(..4).ok_or("STEP: incomplete face")?;
            let surf = im.surface(&a[2])?;
            let same = a[3].flag().ok_or("STEP: face sense")?;
            // A spline that is a plane, a cylinder and so on in truth is taken as such.
            let (surf, same) = match crate::gcanon::elementary(&surf, 1e-8).filter(|_| std::env::var_os("BZK_NO_CANON").is_none()) {
                Some((c, opposite)) => (c, same ^ opposite),
                None => (surf, same),
            };
            let mut wires = Vec::new();
            let mut vloops = Vec::new();
            for b in a[1].list().ok_or("STEP: bounds")? {
                match im.bound(b)? {
                    Ok(w) => wires.push(w),
                    Err(v) => vloops.push(v),
                }
            }
            // Orientation relative to the surface normal.
            let rev = !same ^ !ori;
            if !same {
                for w in wires.iter_mut() {
                    w.reverse();
                    for u in w.iter_mut() {
                        u.1 = !u.1;
                    }
                }
            }
            im.b.faces.push(GFace { surf, rev, wires, tol: 1e-7 });
            let fi = im.b.faces.len() - 1;
            face_ids.push((fi, vloops));
        }
        let mut shell = Vec::new();
        for (fi, _) in &face_ids {
            shell.push(*fi);
        }
        im.b.shells.push(shell);
        let si = im.b.shells.len() - 1;
        im.b.solids.push(vec![si]);
        all_faces.extend(face_ids);
    }
    if all_faces.len() == 1 && all_faces[0].1.is_empty() {
        if let Some(full) = closed::rebuild(&im.b) {
            return Ok(full);
        }
        closed::check_seam_ends(&im.b)?;
    }
    if heal {
        im.heal()?;
    }
    // Edges through a pole or apex are split there: a parameter curve cannot cross it.
    for fi in 0..im.b.faces.len() {
        let poles: Vec<P3> = match &im.b.faces[fi].surf {
            Surface::Sphere(a, r) => vec![add(a.o, mul(a.z, *r)), sub(a.o, mul(a.z, *r))],
            Surface::Cone(_, r, ang) => {
                let v = -r / ang.sin();
                vec![im.b.faces[fi].surf.at(0.0, v)]
            }
            _ => continue,
        };
        let edges: Vec<usize> = im.b.faces[fi].wires.iter().flatten().map(|u| u.0).collect();
        for e in edges {
            for &p in &poles {
                let ed = im.b.edges[e].clone();
                let Some(c) = &ed.curve else { continue };
                // Nearest point of the edge to the pole, by sampling and refinement.
                let n = 32;
                let mut best = (f64::INFINITY, ed.t0);
                for i in 0..=n {
                    let t = ed.t0 + (ed.t1 - ed.t0) * i as f64 / n as f64;
                    let d = dist(c.at(t), p);
                    if d < best.0 {
                        best = (d, t);
                    }
                }
                let t = match c {
                    Curve::Line { .. } | Curve::Nurbs(_) => c.project(p, Some(best.1)),
                    _ => c.project(p, Some(best.1)),
                };
                let span = ed.t1 - ed.t0;
                if t > ed.t0 + 1e-6 * span && t < ed.t1 - 1e-6 * span && dist(c.at(t), p) < 1e-6 {
                    let mut none: Vec<Vec<(usize, bool)>> = Vec::new();
                    im.split_edge(e, t, &mut none);
                    break;
                }
            }
        }
    }
    for (fi, vloops) in all_faces {
        {
            let mut wires = std::mem::take(&mut im.b.faces[fi].wires);
            if wires.is_empty() {
                return Err("STEP: face without edge loops unsupported".into());
            }
            let periodic = im.b.faces[fi].surf.uperiod().is_some() || im.b.faces[fi].surf.vperiod().is_some();
            if periodic {
                wires = drop_seams(wires);
                if wires.is_empty() {
                    return Err("STEP: face bounded by its seam only".into());
                }
            }
            if matches!(im.b.faces[fi].surf, Surface::Sphere(..) | Surface::Cone(..) | Surface::Revolution(..)) {
                im.fix_singular(fi, &mut wires);
            }
            if !periodic && matches!(im.b.faces[fi].surf, Surface::Nurbs(_)) && std::env::var_os("BZK_NO_SPLINE_POLE").is_none() {
                im.fix_spline_poles(fi, &mut wires);
            }
            if periodic {
                let wind: Vec<[i64; 2]> = wires.iter().map(|w| im.chain(fi, w).1).collect();
                for dir in 0..2 {
                    let n = wind.iter().filter(|w| w[dir] != 0).count();
                    if n == 0 {
                        continue;
                    }
                    if wind.iter().any(|w| w[dir].abs() > 1 || (w[0] != 0 && w[1] != 0)) {
                        return Err("STEP: loop winds around twice".into());
                    }
                    let surf = &im.b.faces[fi].surf;
                    let pole = if n == 1 {
                        let sgn = wind.iter().find(|w| w[dir] != 0).unwrap()[dir];
                        match (surf, dir) {
                            (Surface::Sphere(..), 0) => Some((if sgn > 0 { PI / 2.0 } else { -PI / 2.0 }, vloops.first().copied())),
                            (Surface::Cone(_, r, a), 0) => Some((-r / a.sin(), vloops.first().copied())),
                            (Surface::Nurbs(ns), _) => im.spline_pole(ns, dir, sgn, vloops.first().copied()),
                            _ => None,
                        }
                    } else {
                        None
                    };
                    if n > 2 {
                        return Err("STEP: more than two loops around".into());
                    }
                    for (wire, winding) in wires.iter().zip(&wind) {
                        if winding[dir] != 0 && im.detached_loop(fi, wire) {
                            return Err("STEP: a winding boundary is detached from its surface".into());
                        }
                    }
                    im.seam_face(fi, &mut wires, &wind, dir, pole)?;
                    break;
                }
            }
            im.b.faces[fi].wires = wires;
        }
    }
    if turns::on() {
        for fi in 0..im.b.faces.len() {
            im.split_turns(fi)?;
        }
    }
    // Parameter curves: chain every wire, place holes inside the outer wire's range.
    let nf = im.b.faces.len();
    let mut uses: FxMap<(usize, usize), Vec<(bool, P2)>> = FxMap::default();
    for fi in 0..nf {
        if matches!(im.b.faces[fi].surf, Surface::Plane(_)) {
            continue;
        }
        let wires = im.b.faces[fi].wires.clone();
        let (pu, pv) = (im.b.faces[fi].surf.uperiod(), im.b.faces[fi].surf.vperiod());
        let mut chained = Vec::new();
        for w in &wires {
            let (mut sh, mut wind, mut gap) = im.chain(fi, w);
            if gap > 1e-4 && snap_on() && im.snap_wire(fi, w) {
                (sh, wind, gap) = im.chain(fi, w);
            }
            if wind != [0, 0] && !(w.iter().any(|u| w.iter().filter(|x| x.0 == u.0).count() == 2)) {
                return Err("STEP: wire still winds around".into());
            }
            if gap > 1e-4 {
                if std::env::var_os("BZK_DEBUG_CHAIN").is_some() {
                    eprintln!("face {fi} surf {:?}", im.b.faces[fi].surf);
                    if let Surface::Nurbs(ns) = &im.b.faces[fi].surf {
                        let ((u0, u1), (v0, v1)) = (ns.ku.domain(), ns.kv.domain());
                        let mut du: f64 = 0.0;
                        let mut dv: f64 = 0.0;
                        for k in 0..=8 {
                            let t = k as f64 / 8.0;
                            du = du.max(dist(ns.d1(u0, v0 + (v1 - v0) * t).0, ns.d1(u1, v0 + (v1 - v0) * t).0));
                            dv = dv.max(dist(ns.d1(u0 + (u1 - u0) * t, v0).0, ns.d1(u0 + (u1 - u0) * t, v1).0));
                        }
                        eprintln!("  closure gap in u {du:e}, in v {dv:e}");
                    }
                    for &(e, fw) in w {
                        let pc = im.base_pc(e, fi).0.clone();
                        let ed = &im.b.edges[e];
                        let (a, b) = ends(&pc, ed, fw);
                        eprintln!("  e{e} fw {fw} uv {a:?} -> {b:?} curve {:?} t {} {} p {:?} {:?}", ed.curve.as_ref().map(std::mem::discriminant), ed.t0, ed.t1, im.b.verts[ed.v0].p, im.b.verts[ed.v1].p);
                    }
                    // Between consecutive uses: the 3D spread of the surface along the uv gap.
                    let surf = im.b.faces[fi].surf.clone();
                    for j in 0..w.len() {
                        let (e0, f0) = w[j];
                        let (e1, f1) = w[(j + 1) % w.len()];
                        let b0 = ends(&im.base_pc(e0, fi).0.clone(), &im.b.edges[e0], f0).1;
                        let a1 = ends(&im.base_pc(e1, fi).0.clone(), &im.b.edges[e1], f1).0;
                        let p0 = surf.at(b0[0], b0[1]);
                        let spread = (0..=16).map(|k| { let t = k as f64 / 16.0; dist(p0, surf.at(b0[0] + (a1[0] - b0[0]) * t, b0[1] + (a1[1] - b0[1]) * t)) }).fold(0.0, f64::max);
                        let ed1 = &im.b.edges[e1];
                        let vstart = if f1 { ed1.v0 } else { ed1.v1 };
                        let inv = surf.invert(im.b.verts[vstart].p, None);
                        eprintln!("  join e{e0}->e{e1}: uv gap {:e}, 3D spread along it {spread:e}; S(end of e{e0}) to vertex {:e}, S(start of e{e1}) to vertex {:e}; vertex inverts to {inv:?} (back {:e})", ((a1[0] - b0[0]).powi(2) + (a1[1] - b0[1]).powi(2)).sqrt(), dist(p0, im.b.verts[vstart].p), dist(surf.at(a1[0], a1[1]), im.b.verts[vstart].p), dist(surf.at(inv[0], inv[1]), im.b.verts[vstart].p));
                    }
                }
                return Err(format!("STEP: wire not closed in parameter space ({gap:e})"));
            }
            // Bounding box in parameter space.
            let mut bb = [f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
            for (k, &(e, fw)) in w.iter().enumerate() {
                let pc = im.base_pc(e, fi).0.clone();
                let ed = &im.b.edges[e];
                for i in 0..=4 {
                    let t = ed.t0 + (ed.t1 - ed.t0) * i as f64 / 4.0;
                    let p = pc.at(t);
                    let q = [p[0] + sh[k][0], p[1] + sh[k][1]];
                    bb = [bb[0].min(q[0]), bb[1].min(q[1]), bb[2].max(q[0]), bb[3].max(q[1])];
                }
                let _ = fw;
            }
            // A face reaching round its periodic surface more than once (the flank of a thread
            // between helical edges) has no valid boundary in one period: refused.
            // (A crossing test of the unrolled boundary is not enough: 785 then imported valid
            // but 0.2 % off in volume.)
            for (d, per) in [(0usize, pu), (1, pv)] {
                if let Some(per) = per {
                    if bb[d + 2] - bb[d] > per * (1.0 + 1e-6) {
                        return Err("STEP: a face winds more than once round its surface".into());
                    }
                }
            }
            chained.push((sh, bb));
        }
        // Outer wire: the largest box.
        let outer = (0..chained.len()).max_by(|&a, &b| {
            let ar = |bb: [f64; 4]| (bb[2] - bb[0]) * (bb[3] - bb[1]);
            ar(chained[a].1).partial_cmp(&ar(chained[b].1)).unwrap()
        });
        let ob = chained[outer.unwrap()].1;
        if std::env::var("BZK_DEBUG2").is_ok() {
            eprintln!("face {} {:?} rev {}", fi, std::mem::discriminant(&im.b.faces[fi].surf), im.b.faces[fi].rev);
            for (k, w) in wires.iter().enumerate() {
                for (j, &(e, fw)) in w.iter().enumerate() {
                    let pc = im.base_pc(e, fi).0.clone();
                    let (a, b) = ends(&pc, &im.b.edges[e], fw);
                    let sh = chained[k].0[j];
                    let kind = match &im.b.edges[e].curve { None => "degen", Some(Curve::Line { .. }) => "line", Some(Curve::Circle { .. }) => "circle", Some(Curve::Ellipse { .. }) => "ellipse", Some(Curve::Nurbs(_)) => "nurbs" };
                    eprintln!("  w{} e{} {} fw {} v{} v{} ({:.4},{:.4}) -> ({:.4},{:.4})", k, e, kind, fw, im.b.edges[e].v0, im.b.edges[e].v1, a[0] + sh[0], a[1] + sh[1], b[0] + sh[0], b[1] + sh[1]);
                }
            }
        }
        for (k, w) in wires.iter().enumerate() {
            let (sh, bb) = &chained[k];
            let mid = [(bb[0] + bb[2]) / 2.0, (bb[1] + bb[3]) / 2.0];
            let omid = [(ob[0] + ob[2]) / 2.0, (ob[1] + ob[3]) / 2.0];
            let g = [per_shift(omid[0] - mid[0], pu), per_shift(omid[1] - mid[1], pv)];
            for (j, &(e, fw)) in w.iter().enumerate() {
                uses.entry((e, fi)).or_default().push((fw, [sh[j][0] + g[0], sh[j][1] + g[1]]));
            }
        }
    }
    let mut keys: Vec<(usize, usize)> = uses.keys().copied().collect();
    keys.sort_unstable();
    for (e, fi) in keys {
        let u = &uses[&(e, fi)];
        let (pc, dev) = im.base_pc(e, fi).clone();
        let first = u.iter().find(|x| x.0).copied().unwrap_or(u[0]);
        let p1 = pc.shifted(first.1[0], first.1[1]);
        let p2 = if u.len() >= 2 {
            let second = u.iter().find(|x| !x.0).copied().unwrap_or(u[1]);
            if second.1 == first.1 {
                None
            } else {
                Some(pc.shifted(second.1[0], second.1[1]))
            }
        } else {
            None
        };
        if !dev.is_finite() {
            return Err("STEP: an edge has no parameter curve on its face (through a pole?)".into());
        }
        if std::env::var_os("BZK_PRINT_DEV").is_some() {
            eprintln!("dev {dev:e} edge {e} face {fi}");
        }
        let ed = &mut im.b.edges[e];
        ed.tol = ed.tol.max(dev * 1.5);
        ed.pcs.push((fi, p1, p2));
    }
    // On a closed B-spline surface every parameter curve must lie in the surface's domain (it is
    // not periodic beyond it in OCCT): the face's curves move by whole periods into it.
    for fi in 0..im.b.faces.len() {
        let Surface::Nurbs(ns) = &im.b.faces[fi].surf else { continue };
        let mut doms = [ns.ku.domain(), ns.kv.domain()];
        let closed = [ns.uclosed, ns.vclosed];
        if !closed[0] && !closed[1] {
            continue;
        }
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        for ed in &im.b.edges {
            for (f, p1, p2) in &ed.pcs {
                if *f != fi {
                    continue;
                }
                for pc in std::iter::once(p1).chain(p2.iter()) {
                    for i in 0..=16 {
                        let q = pc.at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / 16.0);
                        for d in 0..2 {
                            lo[d] = lo[d].min(q[d]);
                            hi[d] = hi[d].max(q[d]);
                        }
                    }
                }
            }
        }
        let mut sh = [0.0; 2];
        for d in 0..2 {
            let (a, b) = doms[d];
            let per = b - a;
            let eps = 1e-9 * per.max(1e-300);
            if closed[d] {
                sh[d] = per * ((a - eps - lo[d]) / per).ceil();
            }
            let force = std::env::var_os("BZK_FORCE_RESEAM").is_some();
            if closed[d] && (force || lo[d] + sh[d] < a - eps || hi[d] + sh[d] > b + eps) && hi[d] - lo[d] < per * (1.0 - 1e-6) && reseam_on() {
                // The face spans the domain's end but not a whole period: the surface starts anew
                // in the middle of the face's free gap.
                let c0 = 0.5 * (hi[d] - per + lo[d]);
                let c = c0 - per * ((c0 - a) / per).floor();
                let ns = match &im.b.faces[fi].surf { Surface::Nurbs(ns) => ns, _ => unreachable!() };
                if let Some(nn) = ns.reseamed(d, c) {
                    let check = (0..=8).all(|i| {
                        (0..=8).all(|jj| {
                            let t = [a + per * i as f64 / 8.0, 0.0];
                            let (od, other) = (1 - d, ns_dom(ns, 1 - d));
                            let o = other.0 + (other.1 - other.0) * jj as f64 / 8.0;
                            let tt = t[0] + if t[0] < c { per } else { 0.0 };
                            let (p0, p1) = if d == 0 {
                                (ns.d1(t[0], o).0, nn.d1(tt, o).0)
                            } else {
                                (ns.d1(o, t[0]).0, nn.d1(o, tt).0)
                            };
                            let _ = od;
                            dist(p0, p1) <= 1e-9 * (1.0 + crate::geom::len(p0))
                        })
                    });
                    if check {
                        doms[d] = (c, c + per);
                        sh[d] = per * ((c - eps - lo[d]) / per).ceil();
                        im.b.faces[fi].surf = Surface::Nurbs(Box::new(nn));
                        if lo[d] + sh[d] >= c - eps && hi[d] + sh[d] <= c + per + eps {
                            continue;
                        }
                    }
                }
            }
            let (a, b) = doms[d];
            if lo[d] + sh[d] < a - eps || hi[d] + sh[d] > b + eps {
                if std::env::var_os("BZK_DEBUG_SEAM").is_some() {
                    eprintln!("seam face {fi} dir {d}: dom {a}..{b} closed {} lo {} hi {} sh {}", closed[d], lo[d], hi[d], sh[d]);
                }
                return Err("STEP: a face crosses the end of a closed B-spline surface".into());
            }
        }
        if sh != [0.0, 0.0] {
            for ed in &mut im.b.edges {
                for (f, p1, p2) in &mut ed.pcs {
                    if *f == fi {
                        *p1 = p1.shifted(sh[0], sh[1]);
                        if let Some(p) = p2.as_mut() {
                            *p = p.shifted(sh[0], sh[1]);
                        }
                    }
                }
            }
        }
    }
    // Edges on planes have no stored parameter curve (the projection is used): their
    // tolerance covers the distance to the plane.
    for fi in 0..im.b.faces.len() {
        let Surface::Plane(a) = im.b.faces[fi].surf else { continue };
        for w in im.b.faces[fi].wires.clone() {
            for (e, _) in w {
                let ed = &im.b.edges[e];
                let Some(c) = &ed.curve else { continue };
                let n = match c {
                    Curve::Line { .. } => 1,
                    Curve::Circle { .. } | Curve::Ellipse { .. } => 16,
                    Curve::Nurbs(n) => 4 * n.pw.len(),
                };
                let mut d: f64 = 0.0;
                for i in 0..=n {
                    let t = ed.t0 + (ed.t1 - ed.t0) * i as f64 / n as f64;
                    d = d.max(dot(sub(c.at(t), a.o), a.z).abs());
                }
                let ed = &mut im.b.edges[e];
                ed.tol = ed.tol.max(d * 1.5);
            }
        }
    }
    // Vertex tolerances cover their edges.
    for i in 0..im.b.edges.len() {
        let e = &im.b.edges[i];
        let (tol, v0, v1) = (e.tol, e.v0, e.v1);
        let (g0, g1) = match &e.curve {
            Some(c) => (dist(c.at(e.t0), im.b.verts[v0].p), dist(c.at(e.t1), im.b.verts[v1].p)),
            None => (0.0, 0.0),
        };
        let a = &mut im.b.verts[v0];
        a.tol = a.tol.max(tol).max(g0 * 1.01);
        let b = &mut im.b.verts[v1];
        b.tol = b.tol.max(tol).max(g1 * 1.01);
    }
    // Edges no face uses (a seam of the file replaced by one of ours) are dropped.
    let mut used = vec![false; im.b.edges.len()];
    for f in &im.b.faces {
        for &(e, _) in f.wires.iter().flatten() {
            used[e] = true;
        }
    }
    if used.iter().any(|u| !u) && std::env::var_os("BZK_NO_IMPORT_COMPACT").is_none() {
        crate::gfillet::compact(&mut im.b);
    }
    crate::gcheck::check_closure(&im.b, crate::gcheck::Closure::Import)?;
    Ok(im.b)
}

/// A seam the file already has (an edge used forwards and backwards in one loop of a face on a
/// periodic surface) is taken out: the loop splits into the loops on either side of it, and the
/// seam logic puts it back with the parameter curves of both sides.
fn drop_seams(wires: Vec<Vec<(usize, bool)>>) -> Vec<Vec<(usize, bool)>> {
    let mut out = Vec::new();
    let mut todo = wires;
    while let Some(w) = todo.pop() {
        let n = w.len();
        let mut pair = None;
        'find: for i in 0..n {
            for j in i + 1..n {
                if w[i].0 == w[j].0 && w[i].1 != w[j].1 {
                    pair = Some((i, j));
                    break 'find;
                }
            }
        }
        match pair {
            None => out.push(w),
            Some((i, j)) => {
                let inner: Vec<(usize, bool)> = w[i + 1..j].to_vec();
                let outer: Vec<(usize, bool)> = w[j + 1..].iter().chain(w[..i].iter()).copied().collect();
                for part in [inner, outer] {
                    if !part.is_empty() {
                        todo.push(part);
                    }
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod spline_tests;
