//! STEP (AP203/AP214/AP242 B-rep) import into a `GBrep`, lengths in millimetres.
//!
//! Faces on periodic surfaces get the seams OCCT's representation needs: a band bounded by two
//! loops that each go once around gets a seam edge joining them, a cap around a pole or apex a
//! seam and a degenerate edge. Parameter curves are exact lines where the edge is an iso-line in
//! its parameter, fitted cubic splines otherwise; edge tolerances cover the measured deviation.

mod instances;
mod shares;
pub use shares::{import_shared, read_share, split, Packet, Part};
mod rim;
mod spline;
mod units;
mod closed;
mod extend;
mod heal;
mod known;
pub(crate) use heal::{common_curve, settle, CORNER};
mod igesgeom;
mod igesin;
mod open;
mod sew;
#[path = "gsheet/step.rs"]
mod sheets;
pub use sheets::import_sheets;
pub use sew::sew_sheets;
mod offset;
mod turned;
mod turns;
mod cusps;
use crate::fxhash::FxMap;
use crate::gbrep::*;
use crate::geom::*;
use crate::step::{self, Ent, File, Val};
use std::f64::consts::{PI, TAU};
use std::rc::Rc;

type R<T> = Result<T, String>;

struct Imp<'a> {
    f: &'a File<'a>,
    len: f64,
    ang: f64,
    b: GBrep,
    verts: FxMap<u32, usize>,
    /// EDGE_CURVE id -> (edge, same sense as the curve).
    edges: FxMap<u32, (usize, bool)>,
    /// Base parameter curves per (edge, face) and their deviation.
    pcs: FxMap<(usize, usize), (PCurve, f64)>,
    /// What earlier readings of the same solid have worked out.
    known: Rc<known::Known>,
    /// Known parameters of vertices on faces: hints that spare a global search.
    vuv: FxMap<(usize, usize), P2>,
    /// Largest distance allowed between an edge and its parameter curve.
    tol: f64,
    /// Edges were recomputed from the faces.
    healed: bool,
    /// Read at last as a result of this kernel.
    own: bool,
    /// Read at last with the gaps it has: poor edges that cannot be recomputed stay as they are.
    gaps: bool,
    /// Edges that end beside each other on a face are joined there.
    joined: bool,
    /// Faces that reach round their surface further than once are cut open where they do.
    wide: bool,
    /// The file's own seam on the face at hand: across which parameter, and where.
    seam: Option<(usize, f64)>,
    /// Points the curve or surface being read must reach: an unbounded conic is cut to them.
    near: Vec<P3>,
    /// Reading the curve of an edge whose vertices lie apart, though its knots are one value.
    one_knot: bool,
    /// Edges of polygons, by their ends.
    sides: FxMap<(usize, usize), usize>,
    /// Vertices of polygons, by their place.
    corners: FxMap<[u64; 3], usize>,
}

use crate::convert::Spacing;

/// The spline entities by how they give their knots.
const SPLINE_CURVES: [(&str, Option<Spacing>); 4] = [
    ("B_SPLINE_CURVE_WITH_KNOTS", None),
    ("QUASI_UNIFORM_CURVE", Some(Spacing::Clamped)),
    ("UNIFORM_CURVE", Some(Spacing::Uniform)),
    ("BEZIER_CURVE", Some(Spacing::Bezier)),
];
const SPLINE_SURFACES: [(&str, Option<Spacing>); 4] = [
    ("B_SPLINE_SURFACE_WITH_KNOTS", None),
    ("QUASI_UNIFORM_SURFACE", Some(Spacing::Clamped)),
    ("UNIFORM_SURFACE", Some(Spacing::Uniform)),
    ("BEZIER_SURFACE", Some(Spacing::Bezier)),
];

fn args<'a>(e: &'a Ent, n: &str) -> R<&'a [Val]> {
    e.part(n).ok_or_else(|| format!("STEP: {} is not {}", e.name(), n))
}

impl<'a> Imp<'a> {
    fn new(f: &'a File<'a>, len: f64, ang: f64, tol: f64) -> Self {
        Self {
            f, len, ang, tol, healed: false, own: false, gaps: false, joined: false, wide: false, seam: None, b: GBrep::default(),
            verts: FxMap::default(), edges: FxMap::default(),
            pcs: FxMap::default(), vuv: FxMap::default(), known: Rc::default(),
            near: Vec::new(), one_knot: false, sides: FxMap::default(), corners: FxMap::default(),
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
        let own = SPLINE_CURVES.iter().find_map(|(n, k)| e.part(n).map(|a| (a, *k))).ok_or("STEP: spline curve without knots")?;
        let (all, kind) = own;
        // A record of its own carries everything, a complex one its parts.
        let (deg, poles, rest) = if all.len() >= 6 { (&all[1], &all[2], &all[6..]) } else {
            let b = args(e, "B_SPLINE_CURVE")?.get(..4).ok_or("STEP: incomplete spline curve")?;
            (&b[0], &b[1], all)
        };
        let points = poles.list().ok_or("STEP: poles")?;
        let axis = match kind {
            None => {
                let [mults, knots, ..] = rest else { return Err("STEP: incomplete curve knots".into()) };
                match spline::Axis::read(deg, mults, knots, points.len()) {
                    // Knots written as one value, under an edge between two places: a single Bezier
                    // piece has its shape all the same.
                    Err(x) if x == spline::NO_LENGTH && self.one_knot => {
                        let q = points.iter().map(|p| self.point(p)).collect::<R<Vec<_>>>()?;
                        let long: f64 = q.windows(2).map(|w| dist(w[0], w[1])).sum();
                        spline::Axis::bezier(deg, q.len(), long).ok_or(x)?
                    }
                    x => x?,
                }
            }
            Some(k) => spline::Axis::spaced(deg, k, points.len())?,
        };
        let w = match e.part("RATIONAL_B_SPLINE_CURVE") {
            Some([weights]) => Some(spline::weights(weights, points.len())?),
            Some(_) => return Err("STEP: missing curve weights".into()),
            None => None,
        };
        let poles = axis.kept(&points.iter().map(|p| self.point(p)).collect::<R<Vec<_>>>()?);
        let w = w.map(|w| axis.kept(&w));
        let mut n = Nurbs::new(axis.degree, &poles, w.as_deref(), &axis.knots, &axis.mults);
        if axis.runs_on() {
            let (kn, pw) = crate::convert::clamp(&n.kn, n.pw.iter().map(|q| vec![*q]).collect());
            n = Nurbs { kn, pw: pw.concat(), rational: n.rational, periodic: false, spans: SpanCache::default() };
        }
        Ok(Curve::Nurbs(Shared::new(n)))
    }
    fn curve(&self, r: &Val) -> R<Curve> {
        let (curve, forward) = self.oriented_curve(r)?;
        Ok(if forward { curve } else { crate::convert::reversed(&curve) })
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
            "POLYLINE" => {
                let points = a.get(1).and_then(Val::list).ok_or("STEP: polyline points")?;
                let points = points.iter().map(|p| self.point(p)).collect::<R<Vec<_>>>()?;
                crate::convert::polyline(&points).ok_or("STEP: polyline without length")?
            }
            "PARABOLA" if a.len() >= 3 => {
                let (ax, f) = (self.ax2(&a[1])?, self.radius(&a[2], false)?);
                let (t0, t1) = self.reach(&|p| crate::convert::parabola_at(&ax, f, p))?;
                crate::convert::parabola(&ax, f, t0, t1)
            }
            "HYPERBOLA" if a.len() >= 4 => {
                let (ax, sa, sb) = (self.ax2(&a[1])?, self.radius(&a[2], false)?, self.radius(&a[3], false)?);
                let (t0, t1) = self.reach(&|p| crate::convert::hyperbola_at(&ax, sb, p))?;
                crate::convert::hyperbola(&ax, sa, sb, t0, t1)
            }
            _ if SPLINE_CURVES.iter().any(|x| e.has(x.0)) => self.nurbs_curve(e)?,
            n => return Err(format!("STEP: curve {n} unsupported")),
        })
    }
    /// The stretch of an unbounded conic that the points at hand (an edge's ends, a face's
    /// corners) need, and as much again on both sides.
    fn reach(&self, at: &dyn Fn(P3) -> f64) -> R<(f64, f64)> {
        let ts: Vec<f64> = self.near.iter().map(|&p| at(p)).collect();
        let (lo, hi) = (ts.iter().copied().fold(f64::INFINITY, f64::min), ts.iter().copied().fold(f64::NEG_INFINITY, f64::max));
        if !(lo.is_finite() && hi.is_finite()) || !(hi > lo) {
            return Err("STEP: unbounded conic without ends".into());
        }
        Ok((lo - 0.25 * (hi - lo), hi + 0.25 * (hi - lo)))
    }
    /// The surface, and whether its normal is the file's.
    fn surface(&self, r: &Val) -> R<(Surface, bool)> {
        let mut e = self.ent(r)?;
        let mut same = true;
        let mut offsets = Vec::new();
        let mut seen = crate::fxhash::FxSet::default();
        while matches!(e.name(), "OFFSET_SURFACE" | "RECTANGULAR_TRIMMED_SURFACE") {
            let a = e.args().get(..4).ok_or("STEP: incomplete offset surface")?;
            let id = a[1].r().ok_or("STEP: offset basis reference")?;
            if !seen.insert(id) {
                return Err("STEP: cyclic offset surface".into());
            }
            if e.name() == "OFFSET_SURFACE" {
                offsets.push(Self::num(&a[2])? * self.len * if same { 1.0 } else { -1.0 });
            } else if let [_, _, _, _, _, _, u, v, ..] = e.args() {
                // The face's own edges bound it; a trim that runs one parameter back turns the
                // normal over.
                same ^= u.flag().ok_or("STEP: trimmed surface sense")? != v.flag().ok_or("STEP: trimmed surface sense")?;
            } else {
                return Err("STEP: incomplete trimmed surface".into());
            }
            e = self.ent(&a[1])?;
        }
        let mut base = self.surface_record(e)?;
        // Apply each displacement from the innermost surface outwards.
        for distance in offsets.into_iter().rev() {
            let d = if std::env::var_os("BZK_OFFSET_NEG").is_some() { -distance } else { distance };
            if let Surface::Nurbs(ns) = &base {
                if let Some(cut) = offset::between_creases(ns, d, &self.near) {
                    base = Surface::Nurbs(Shared::new(cut));
                }
            }
            base = offset::surface(base, d)?;
        }
        Ok((base, same))
    }
    fn surface_record(&self, e: &Ent) -> R<Surface> {
        let a = e.args();
        let required = match e.name() {
            "PLANE" => 2,
            "CYLINDRICAL_SURFACE" | "SPHERICAL_SURFACE" | "SURFACE_OF_LINEAR_EXTRUSION" | "SURFACE_OF_REVOLUTION" => 3,
            "CONICAL_SURFACE" | "TOROIDAL_SURFACE" | "DEGENERATE_TOROIDAL_SURFACE" => 4,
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
            "TOROIDAL_SURFACE" | "DEGENERATE_TOROIDAL_SURFACE" => {
                let (ax, rr, r) = (self.ax2(&a[1])?, self.radius(&a[2], false)?, self.radius(&a[3], false)?);
                torus(ax, rr, r)
            }
            "SURFACE_OF_LINEAR_EXTRUSION" => {
                let mut c = self.curve(&a[1])?;
                close_basis(&mut c);
                Surface::Extrusion(Box::new(c), self.vector_dir(&a[2])?)
            }
            "SURFACE_OF_REVOLUTION" => {
                let mut c = self.curve(&a[1])?;
                close_basis(&mut c);
                let ax = self.ent(&a[2])?;
                let aa = args(ax, "AXIS1_PLACEMENT")?.get(..3).ok_or("STEP: incomplete axis")?;
                let o = self.point(&aa[1])?;
                let d = self.axis_or_z(&aa[2])?;
                Surface::Revolution(Box::new(c), o, d)
            }
            _ if SPLINE_SURFACES.iter().any(|x| e.has(x.0)) => self.nurbs_surface(e)?,
            n => return Err(format!("STEP: surface {n} unsupported")),
        })
    }
    fn nurbs_surface(&self, e: &Ent) -> R<Surface> {
        let (all, kind) = SPLINE_SURFACES.iter().find_map(|(n, k)| e.part(n).map(|a| (a, *k))).ok_or("STEP: spline surface without knots")?;
        let (ud, vd, poles, rest) = if all.len() >= 8 { (&all[1], &all[2], &all[3], &all[8..]) } else {
            let b = args(e, "B_SPLINE_SURFACE")?.get(..3).ok_or("STEP: incomplete spline surface")?;
            (&b[0], &b[1], &b[2], all)
        };
        let rows = poles.list().ok_or("STEP: poles")?;
        let nu = rows.len();
        let nv = rows.first().and_then(Val::list).ok_or("STEP: missing pole row")?.len();
        if !rows.iter().all(|row| row.list().is_some_and(|r| r.len() == nv)) {
            return Err("STEP: inconsistent B-spline surface".into());
        }
        let (ku, kv) = match kind {
            None => {
                let [um, vm, uk, vk, ..] = rest else { return Err("STEP: incomplete surface knots".into()) };
                (spline::Axis::read(ud, um, uk, nu)?, spline::Axis::read(vd, vm, vk, nv)?)
            }
            Some(k) => (spline::Axis::spaced(ud, k, nu)?, spline::Axis::spaced(vd, k, nv)?),
        };
        let runs_on = [ku.runs_on(), kv.runs_on()];
        let (au, av) = (ku, kv);
        let (mut ku, mut kv) = (au.expanded(), av.expanded());
        let wrows = match e.part("RATIONAL_B_SPLINE_SURFACE") {
            Some([w]) => Some(w.list().filter(|r| r.len() == nu).ok_or("STEP: invalid weight grid")?),
            Some(_) => return Err("STEP: missing surface weights".into()),
            None => None,
        };
        let mut net = Vec::with_capacity(nu);
        let mut rational = false;
        for (i, row) in rows.iter().enumerate() {
            let row = row.list().ok_or("STEP: pole row")?;
            let weights = wrows.map(|r| spline::weights(&r[i], nv)).transpose()?;
            let mut pw = Vec::with_capacity(nv);
            for (j, p) in row.iter().enumerate() {
                let p = self.point(p)?;
                let w = weights.as_ref().map_or(1., |r| r[j]);
                if (w - 1.0).abs() > 1e-15 {
                    rational = true;
                }
                pw.push([p[0] * w, p[1] * w, p[2] * w, w]);
            }
            net.push(av.kept(&pw));
        }
        let mut pw = au.kept(&net).concat();
        let nv = kv.n();
        if runs_on[0] {
            let (k, rows) = crate::convert::clamp(&ku, pw.chunks(nv).map(<[_]>::to_vec).collect());
            (ku, pw) = (k, rows.concat());
        }
        if runs_on[1] {
            let nu = ku.n();
            let (k, cols) = crate::convert::clamp(&kv, (0..nv).map(|j| (0..nu).map(|i| pw[i * nv + j]).collect()).collect());
            kv = k;
            pw = (0..nu).flat_map(|i| cols.iter().map(move |c| c[i])).collect();
        }
        Ok(Surface::Nurbs(Shared::new(NurbsS::new(ku, kv, pw, rational, 1e-7))))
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
        self.near = vec![self.b.verts[va].p, self.b.verts[vb].p];
        let (c, forward) = match self.oriented_curve(&a[3]) {
            // An edge without length joins its two vertices and is left out of the loops.
            Err(x) if x == spline::NO_LENGTH && dist(self.near[0], self.near[1]) < 1e-3 => {
                self.join_vertices(va, vb);
                self.edges.insert(id, (usize::MAX, true));
                return Ok((usize::MAX, true));
            }
            Err(x) if x == spline::NO_LENGTH => {
                self.one_knot = true;
                let c = self.oriented_curve(&a[3]);
                self.one_knot = false;
                c?
            }
            // So does one shorter than a vertex is sure.
            Ok((c, _)) if dist(self.near[0], self.near[1]) <= 1e-7 && empty_on() && match &c {
                Curve::Line { .. } => true,
                Curve::Nurbs(n) => n.pw.iter().all(|q| dist([q[0] / q[3], q[1] / q[3], q[2] / q[3]], self.near[0]) <= 1e-7),
                _ => false,
            } => {
                self.join_vertices(va, vb);
                self.edges.insert(id, (usize::MAX, true));
                return Ok((usize::MAX, true));
            }
            x => x?,
        };
        let same = a[4].flag().ok_or("STEP: edge sense")? == forward;
        let (v0, v1) = if same { (va, vb) } else { (vb, va) };
        let ei = self.edge_between(c, v0, v1, id)?;
        self.edges.insert(id, (ei, same));
        Ok((ei, same))
    }
    fn join_vertices(&mut self, va: usize, vb: usize) {
        let gap = dist(self.b.verts[va].p, self.b.verts[vb].p);
        self.b.verts[va].tol = self.b.verts[va].tol.max(gap + self.b.verts[vb].tol);
        self.verts.values_mut().filter(|v| **v == vb).for_each(|v| *v = va);
        for ed in &mut self.b.edges {
            for v in [&mut ed.v0, &mut ed.v1] {
                if *v == vb {
                    *v = va;
                }
            }
        }
    }
    /// A new edge on the curve from vertex v0 to vertex v1, in the curve's direction.
    fn edge_between(&mut self, mut c: Curve, v0: usize, v1: usize, id: u32) -> R<usize> {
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
        let (mut t0, mut t1) = (t0, t1);
        if let Curve::Nurbs(n) = &mut c {
            // Over the end of a closed curve: it goes round, as the edge does. Only one form of
            // such a spline can be written; any other starts anew where the edge does.
            let (a, b) = n.kn.domain();
            if t1 > b {
                n.periodic = true;
                if !crate::gbrep::periodic_form(n) && open::on() {
                    let from = t0 - (b - a) * ((t0 - a) / (b - a)).floor();
                    if let Some(k) = open::curve_from(&c, from) {
                        c = k;
                        (t0, t1) = (from, (from + t1 - t0).min(from + b - a));
                    }
                }
            }
        }
        let gap = dist(c.at(t0), p0).max(dist(c.at(t1), p1));
        self.b.edges.push(GEdge { curve: Some(c), t0, t1, v0, v1, tol: gap.max(1e-7), pcs: Vec::new().into() });
        Ok(self.b.edges.len() - 1)
    }
    /// Straight edges around a polygon, shared with the other polygons that have the same corners.
    fn polygon(&mut self, points: &[Val]) -> R<Vec<(usize, bool)>> {
        let mut vs: Vec<usize> = Vec::with_capacity(points.len());
        for r in points {
            let p = self.point(r)?;
            // Zero has two signs.
            let v = *self.corners.entry(p.map(|x| (x + 0.0).to_bits())).or_insert_with(|| {
                self.b.verts.push(GVert { p, tol: 1e-7 });
                self.b.verts.len() - 1
            });
            if vs.last() != Some(&v) {
                vs.push(v);
            }
        }
        if vs.len() > 1 && vs.first() == vs.last() {
            vs.pop();
        }
        if vs.len() < 3 {
            return Err("STEP: polygon with less than three corners".into());
        }
        Ok((0..vs.len()).map(|i| {
            let (a, b) = (vs[i], vs[(i + 1) % vs.len()]);
            let e = *self.sides.entry((a.min(b), a.max(b))).or_insert_with(|| {
                let (v0, v1) = (a.min(b), a.max(b));
                let (p, q) = (self.b.verts[v0].p, self.b.verts[v1].p);
                self.b.edges.push(GEdge { curve: Some(Curve::Line { p, d: unit(sub(q, p)) }), t0: 0.0, t1: dist(p, q), v0, v1, tol: 1e-7, pcs: Vec::new().into() });
                self.b.edges.len() - 1
            });
            (e, a < b)
        }).collect())
    }
    /// The plane of a polygonal face given without one: across the area vector of its loops.
    fn polygon_plane(&self, wires: &[Vec<(usize, bool)>]) -> R<Surface> {
        let at = |&(e, fw): &(usize, bool)| self.b.verts[if fw { self.b.edges[e].v0 } else { self.b.edges[e].v1 }].p;
        let w = wires.iter().max_by_key(|w| w.len()).ok_or("STEP: bounds")?;
        let ps: Vec<P3> = w.iter().map(at).collect();
        let n = (0..ps.len()).fold([0.0; 3], |n, i| add(n, cross(sub(ps[i], ps[0]), sub(ps[(i + 1) % ps.len()], ps[0]))));
        if !(len(n) > 0.0) {
            return Err("STEP: polygon without area".into());
        }
        let c = mul(ps.iter().fold([0.0; 3], |a, &b| add(a, b)), 1.0 / ps.len() as f64);
        Ok(Surface::Plane(Ax::new(c, unit(n), None)))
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
        if let Some(p) = l.part("POLY_LOOP") {
            let mut uses = self.polygon(p.get(1).and_then(Val::list).ok_or("STEP: loop points")?)?;
            if !ori {
                uses.reverse();
                uses.iter_mut().for_each(|u| u.1 = !u.1);
            }
            return Ok(Ok(uses));
        }
        let la = args(l, "EDGE_LOOP")?;
        let mut uses = Vec::new();
        let edges = la.get(1).and_then(Val::list).filter(|v| !v.is_empty()).ok_or("STEP: loop edges")?;
        for oe in edges {
            // An oriented edge may point at another one, or a loop at an edge itself.
            let (mut id, mut fl) = (oe, true);
            let mut depth = 0;
            while let Some(oa) = self.ent(id)?.part("ORIENTED_EDGE") {
                let oa = oa.get(..5).ok_or("STEP: incomplete oriented edge")?;
                fl = fl == oa[4].flag().ok_or("STEP: edge orientation")?;
                id = &oa[3];
                depth += 1;
                if depth > 8 {
                    return Err("STEP: cyclic oriented edge".into());
                }
            }
            let (ei, same) = self.edge(id)?;
            if ei != usize::MAX {
                uses.push((ei, fl == same));
            }
        }
        if uses.is_empty() {
            return Err(spline::NO_LENGTH.into());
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

fn empty_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_EMPTY_LINES").is_none())
}

fn holes_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_POLE_HOLES").is_none())
}

fn torus(ax: Ax, rr: f64, r: f64) -> Surface {
    // (Equal radii: the tube only comes to the axis, no part of it lies beyond.)
    if rr >= r {
        return Surface::Torus(ax, rr, r);
    }
    // The tube reaches over the axis: turned from its circle, whose two parts on either side of
    // the axis are the apple and the lemon.
    let c = Curve::Circle { ax: Ax { o: madd(ax.o, ax.x, rr), z: mul(ax.y, -1.0), x: ax.x, y: ax.z }, r };
    Surface::Revolution(Box::new(c), ax.o, ax.z)
}

/// Start and end of an edge use in a face's parameter space (base parameter curve).
fn ends(pc: &PCurve, e: &GEdge, fw: bool) -> (P2, P2) {
    let (a, b) = (pc.at(e.t0), pc.at(e.t1));
    if fw { (a, b) } else { (b, a) }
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

/// The same correction, faded out smoothly over about `part` of the curve from each end (one piece of a
/// spline at least) instead of carried along all of it. None for a trigonometric curve.
fn add_faded(pc: &PCurve, t0: f64, t1: f64, d0: P2, d1: P2, part: f64) -> Option<PCurve> {
    let span = t1 - t0;
    let (knots, poles) = match pc {
        PCurve::Spline { knots, poles } => (knots.clone(), poles.clone()),
        PCurve::Line { .. } => {
            let w = part.max(0.01) * span;
            let knots = vec![t0, t0 + w, t1 - w, t1];
            let on = |i: usize| pc.at(knots[i / 3] + if i < 9 { (knots[i / 3 + 1] - knots[i / 3]) * (i % 3) as f64 / 3.0 } else { 0.0 });
            let poles = (0..10).map(on).collect();
            (knots.into(), poles)
        }
        PCurve::Trig { .. } => return None,
    };
    let (a, b) = (*knots.get(1)?, *knots.get(knots.len().checked_sub(2)?)?);
    let to = *knots.iter().find(|&&k| k >= (t0 + part * span).max(a))?;
    let from = *knots.iter().rev().find(|&&k| k <= (t1 - part * span).min(b))?;
    // How much of an end's correction there is at t, and how that changes.
    let fade = |t: f64, end: f64, off: f64| {
        let w = off - end;
        let x = (t - end) / w;
        if x < 1.0 { (1.0 - x * x * (3.0 - 2.0 * x), 6.0 * x * (x - 1.0) / w) } else { (0.0, 0.0) }
    };
    let mut poles = poles;
    let last = poles.len() - 1;
    for (i, q) in poles.iter_mut().enumerate() {
        let (k, j) = if i == last { (knots.len() - 2, 3) } else { (i / 3, i % 3) };
        let third = (knots[k + 1] - knots[k]) / 3.0;
        let (t, by) = [(knots[k], 0.0), (knots[k], third), (knots[k + 1], -third), (knots[k + 1], 0.0)][j];
        for (d, end, off) in [(d0, t0, to), (d1, t1, from)] {
            let (f, slope) = fade(t, end, off);
            let c = f + slope * by;
            *q = [q[0] + c * d[0], q[1] + c * d[1]];
        }
    }
    Some(PCurve::Spline { knots, poles })
}

/// An edge past the end of a closed spline (a cut may leave one there): the spline starts anew
/// where the edge does, or a turn later. The edge's parameters stay.
fn at_home(ed: &mut GEdge) {
    let Some(c @ Curve::Nurbs(_)) = &mut ed.curve else { return };
    let Curve::Nurbs(n) = &*c else { return };
    if !n.periodic || crate::gbrep::periodic_form(n) || !open::on() {
        return;
    }
    let (a, b) = n.kn.domain();
    let eps = 1e-10 * (b - a);
    if ed.t0 >= a - eps && ed.t1 <= b + eps {
        return;
    }
    let turns = ((ed.t0 + eps - a) / (b - a)).floor() * (b - a);
    let mut k = (**n).clone();
    k.kn.k.iter_mut().for_each(|x| *x += turns);
    k.spans = Default::default();
    let moved = Curve::Nurbs(Shared::new(k));
    *c = if ed.t1 <= b + turns + eps { moved } else {
        open::curve_from(&moved, ed.t0).unwrap_or(moved)
    };
}

/// The direction in which a surface is a closed spline, with that spline's domain.
fn closed_spline(s: &Surface) -> [Option<(f64, f64)>; 2] {
    let of = |c: &Curve| match c {
        // The cubic form OCCT takes as periodic reaches any parameter.
        Curve::Nurbs(n) if n.periodic && open::on() && !crate::gbrep::periodic_form(n) => Some(n.kn.domain()),
        _ => None,
    };
    match s {
        Surface::Nurbs(ns) => [ns.uclosed.then(|| ns.ku.domain()), ns.vclosed.then(|| ns.kv.domain())],
        Surface::Extrusion(c, _) => [of(c), None],
        Surface::Revolution(c, ..) => [None, of(c)],
        _ => [None, None],
    }
}

/// A spline swept or turned into a surface whose ends meet closes the surface: periodic like it.
fn close_basis(c: &mut Curve) {
    let Curve::Nurbs(nb) = c else { return };
    let (t0, t1) = nb.kn.domain();
    let ((p0, d0), (p1, d1)) = (nb.d1(t0), nb.d1(t1));
    let size = (0..8).map(|k| dist(p0, nb.d1(t0 + (t1 - t0) * k as f64 / 8.0).0)).fold(0.0, f64::max).max(1e-9);
    let smooth = dist(d0, d1) < 1e-7 * len(d0).max(1e-300);
    if (smooth && periodic_in() && dist(p0, p1) < 1e-9 * size) || (open::on() && dist(p0, p1) <= 1e-7_f64.min(1e-3 * size)) {
        nb.periodic = true;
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

fn held_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_HELD_SEAM").is_none())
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
        (Surface::Revolution(bc, o, ax), 1) => {
            let z = unit(*ax);
            let p = sub(bc.at(c), *o);
            let h = dot(p, z);
            let x = sub(p, mul(z, h));
            let r = len(x);
            (r > 1e-7).then(|| Curve::Circle { ax: Ax { o: add(*o, mul(z, h)), z, x: unit(x), y: cross(z, unit(x)) }, r })
        }
        (Surface::Extrusion(bc, d), 0) => Some(Curve::Line { p: bc.at(c), d: *d }),
        (Surface::Nurbs(n), _) => {
            // The boundary row of poles at the domain's start, or at its end where the surface does
            // not close; knots that go on beyond the domain leave the surface's edge inside the net.
            let (a, b) = if dir == 0 { &n.ku } else { &n.kv }.domain();
            if ((c - a) / (b - a) - ((c - a) / (b - a)).round()).abs() > 1e-9 {
                return None;
            }
            let closed = if dir == 0 { n.uclosed } else { n.vclosed };
            nurbs_line(n, dir, if !closed && c > 0.5 * (a + b) { b } else { a })
        }
        _ => None,
    }
}

/// The line of constant u (dir 0) or v (dir 1) at a of a spline surface, as a curve.
pub(crate) fn nurbs_line(n: &NurbsS, dir: usize, a: f64) -> Option<Curve> {
    let (ka, kb) = if dir == 0 { (&n.ku, &n.kv) } else { (&n.kv, &n.ku) };
    let nv = n.kv.n();
    let m = kb.n();
    let row = |i: usize| -> Vec<[f64; 4]> { (0..m).map(|j| if dir == 0 { n.pw[i * nv + j] } else { n.pw[j * nv + i] }).collect() };
    let q = if ka.k[1..=ka.deg].iter().all(|&x| x == a) { row(0) } else {
        extend::line_at(&ka.k, ka.deg, &(0..ka.n()).map(row).collect::<Vec<_>>(), a)?
    };
    let poles: Vec<P3> = q.iter().map(|x| [x[0] / x[3], x[1] / x[3], x[2] / x[3]]).collect();
    let w: Vec<f64> = q.iter().map(|x| x[3]).collect();
    let (ks, ms) = kb.distinct();
    Some(Curve::Nurbs(Shared::new(Nurbs::new(kb.deg, &poles, if n.rational { Some(&w) } else { None }, &ks, &ms))))
}

impl<'a> Imp<'a> {
    fn base_pc(&mut self, e: usize, f: usize) -> &(PCurve, f64) {
        if !self.pcs.contains_key(&(e, f)) {
            let ed = &self.b.edges[e];
            let s = &self.b.faces[f].surf;
            let hint = self.vuv.get(&(f, ed.v0)).copied();
            let tq = std::time::Instant::now();
            let Some(c) = &ed.curve else { unreachable!() };
            let (again, knots) = (self.healed || self.joined || self.gaps, self.healed || self.joined);
            let h = hint.unwrap_or([f64::NAN; 2]);
            let key = known::Key::new(u64::from(again) << 1 | u64::from(knots)).curve(c).surface(s).nums(&[ed.t0, ed.t1, self.tol, h[0], h[1]]);
            let r = self.known.get(key, || {
                let mut r = rim::fit(c, ed.t0, ed.t1, s, self.tol, hint);
                if again && !r.1.is_finite() && rim::loose_on() {
                    // An edge that sways about the end of its surface by the file's error has a projection
                    // full of corners: followed as closely as that allows, which its tolerance then says.
                    r = rim::loosely(c, ed.t0, ed.t1, s, self.tol, hint).unwrap_or(r);
                }
                if knots && r.1.is_finite() {
                    r.1 = r.1.max(heal::between_knots(c, ed.t0, ed.t1, s, &r.0));
                }
                if r.1 > 1e-10 && r.1.is_finite() && rim::dense_on() {
                    // Off its surface: by how much, a few samples do not tell.
                    r.1 = r.1.max(rim::densely(c, ed.t0, ed.t1, s, &r.0));
                }
                r
            });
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
        // (A profile that starts almost at rest, as an involute does, tells its first parameters apart by less
        // than a place can: there the way between them has no length.)
        let still = |a: P2, b: P2| {
            let ([lo, hi], _) = surf.domain();
            let p = surf.at(a[0], a[1]);
            (a[0] - b[0]).abs() < 1e-3 * (hi - lo) && (1..4).all(|k| dist(surf.at(a[0] + (b[0] - a[0]) * 0.25 * k as f64, a[1]), p) < 1e-9)
        };
        if (rest[0] - first[0]).abs() > 1e-6 * (1.0 + first[0].abs()) && surf.uperiod().is_none() && !still(first, rest) {
            gap = gap.max(1.0);
        }
        (shifts, [wu, wv], gap)
    }

    /// For debugging: the ends of a wire's uses in parameter space, and how they miss each other.
    fn tell_chain(&mut self, fi: usize, w: &[(usize, bool)]) {
        if std::env::var_os("BZK_DEBUG_CHAIN").is_none() {
            return;
        }
        eprintln!("face {fi} surf {:?}", self.b.faces[fi].surf);
        if let Surface::Nurbs(ns) = &self.b.faces[fi].surf {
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
            let pc = self.base_pc(e, fi).0.clone();
            let ed = &self.b.edges[e];
            let (a, b) = ends(&pc, ed, fw);
            eprintln!("  e{e} fw {fw} uv {a:?} -> {b:?} curve {:?} t {} {} p {:?} {:?}", ed.curve.as_ref().map(std::mem::discriminant), ed.t0, ed.t1, self.b.verts[ed.v0].p, self.b.verts[ed.v1].p);
        }
        // Between consecutive uses: the 3D spread of the surface along the uv gap.
        let surf = self.b.faces[fi].surf.clone();
        for j in 0..w.len() {
            let (e0, f0) = w[j];
            let (e1, f1) = w[(j + 1) % w.len()];
            let b0 = ends(&self.base_pc(e0, fi).0.clone(), &self.b.edges[e0], f0).1;
            let a1 = ends(&self.base_pc(e1, fi).0.clone(), &self.b.edges[e1], f1).0;
            let p0 = surf.at(b0[0], b0[1]);
            let spread = (0..=16).map(|k| { let t = k as f64 / 16.0; dist(p0, surf.at(b0[0] + (a1[0] - b0[0]) * t, b0[1] + (a1[1] - b0[1]) * t)) }).fold(0.0, f64::max);
            let ed1 = &self.b.edges[e1];
            let vstart = if f1 { ed1.v0 } else { ed1.v1 };
            let inv = surf.invert(self.b.verts[vstart].p, None);
            eprintln!("  join e{e0}->e{e1}: uv gap {:e}, 3D spread along it {spread:e}; S(end of e{e0}) to vertex {:e}, S(start of e{e1}) to vertex {:e}; vertex inverts to {inv:?} (back {:e})", ((a1[0] - b0[0]).powi(2) + (a1[1] - b0[1]).powi(2)).sqrt(), dist(p0, self.b.verts[vstart].p), dist(surf.at(a1[0], a1[1]), self.b.verts[vstart].p), dist(surf.at(inv[0], inv[1]), self.b.verts[vstart].p));
        }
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
            // A seam stays where it is; what misses it by rounding is not worth moving.
            let twice = |e: usize| w.iter().filter(|x| x.0 == e).count() > 1;
            if g <= 1e-6 && (twice(ei) || twice(ej)) {
                continue;
            }
            // The gap within the curves' own distance from the face, and small against both
            // edges (their length from 9 samples), in the joined reading each edge's distance against its own: a fit gone astray is not snapped.
            let elen = |e: usize| -> f64 {
                let ed = &self.b.edges[e];
                let Some(c) = ed.curve.as_ref() else { return 0.0 };
                (0..8).map(|k| dist(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0), c.at(ed.t0 + (ed.t1 - ed.t0) * (k + 1) as f64 / 8.0))).sum()
            };
            let (li, lj) = (elen(ei), elen(ej));
            let lmin = li.min(lj);
            // How far the two ends miss the vertex they share: the file's own error, which the
            // vertex's tolerance covers.
            let miss = |(e, fw): (usize, bool), end: bool| -> f64 {
                let ed = &self.b.edges[e];
                let (t, v) = if fw == end { (ed.t1, ed.v1) } else { (ed.t0, ed.v0) };
                ed.curve.as_ref().map_or(0.0, |c| dist(c.at(t), self.b.verts[v].p))
            };
            let (own, part) = if self.joined { (miss(w[i], true) + miss(w[j], false), 0.25) } else { (0.0, 1e-2) };
            let fits = if self.gaps {
                di.is_finite() && dj.is_finite() && g <= 0.5 * lmin
            } else {
                true
            };
            if !fits {
                return false;
            }
            if self.gaps {
                // What it costs is in the edge's tolerance, and judged there.
            } else if !(g <= 2.0 * (di + dj + own)) || !di.is_finite() || !dj.is_finite() || !(g <= part * lmin) || !(if self.joined { di <= part * li && dj <= part * lj } else { di.max(dj) <= part * lmin }) {
                if self.joined && std::env::var_os("BZK_DEBUG").is_some() {
                    eprintln!("not joined: face {f} e{ei} e{ej} gap {g:e} off {di:e} {dj:e} ends {own:e} shorter edge {lmin:e}");
                }
                return false;
            }
            if twice(ei) || twice(ej) {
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
        let mut snapped = Vec::new();
        for i in 0..n {
            if corr[i] == [[0.0; 2]; 2] {
                continue;
            }
            let (e, fw) = w[i];
            let (t0, t1) = (self.b.edges[e].t0, self.b.edges[e].t1);
            let (c0, c1) = if fw { (corr[i][0], corr[i][1]) } else { (corr[i][1], corr[i][0]) };
            let (pc, dev) = self.base_pc(e, f).clone();
            let mut npc = add_linear(&pc, t0, t1, c0, c1);
            let mut dev = dev + moved[i];
            if self.joined {
                // Where the surface runs unevenly a shift at the end is a large one elsewhere.
                let Some(c) = self.b.edges[e].curve.as_ref() else { return false };
                let own = dev - moved[i];
                dev = (0..=32).map(|k| {
                    let t = t0 + (t1 - t0) * k as f64 / 32.0;
                    let q = npc.at(t);
                    dist(c.at(t), surf.at(q[0], q[1]))
                }).fold(0.0, f64::max);
                let most = 4.0 * moved[i] + own.max(self.b.edges[e].tol);
                if !(dev <= most) && !crate::budget::env_on!("BZK_NO_FADED") {
                    // Then only near the ends.
                    for part in [0.25, 0.05, 0.0] {
                        let Some(near) = add_faded(&pc, t0, t1, c0, c1, part) else { break };
                        let off = rim::densely(c, t0, t1, &surf, &near);
                        if off < dev {
                            (npc, dev) = (near, off);
                        }
                    }
                }
                if !self.gaps && !(dev <= most) {
                    if std::env::var_os("BZK_DEBUG").is_some() {
                        eprintln!("not joined: face {f} e{e} moved {:e} is off {dev:e}", moved[i]);
                    }
                    return false;
                }
            }
            snapped.push(((e, f), (npc, dev)));
        }
        self.pcs.extend(snapped);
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
        // The loop that may enclose the face: the only one, or the one whose others are holes, which
        // neither wind nor run counterclockwise nor pass the pole themselves.
        let mut single = wires.len() == 1;
        let mut main = 0;
        if !single && holes_on() {
            let holes: Vec<bool> = wires.iter().map(|w| {
                let (_, wind, _) = self.chain(f, w);
                let off_pole = w.iter().all(|&(e, fw)| {
                    let pc = self.base_pc(e, f).0.clone();
                    let (a, _) = ends(&pc, &self.b.edges[e], fw);
                    len(self.b.faces[f].surf.d1(a[0], a[1]).1) > 1e-7
                });
                off_pole && wind == [0; 2] && self.wire_area(f, w) < 0.0
            }).collect();
            if holes.iter().filter(|h| !**h).count() == 1 {
                (single, main) = (true, holes.iter().position(|h| !h).unwrap_or(0));
            }
        }
        for (k, w) in wires.iter_mut().enumerate() {
            let single = single && k == main;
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
                // (On a horn torus the pole is at the end of a turn in v.)
                let h = a[1] - p[1];
                let h = h - per_shift(h, me.b.faces[f].surf.vperiod());
                g.abs() > 1e-9 && len(su) < 1e-7 && h.abs() < 1e-7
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
            if single && js.len() == 1 && open::on() && self.wire_area(f, &out) < 0.0 && !self.folded(f, &out) {
                // The face is the rest of the surface: from this pole the other way round, to the
                // pole at the other end.
                let (before, close) = plan(0.0);
                let up = se[order[0]].0[1] > se[order[n / 2]].0[1];
                if self.pole(f, 0, se[order[0]].0[1], !up, &[]).is_some() {
                    out = build(self, (before, (close.0, close.1 - close.1.signum() * pu)));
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
        // The sides that are one point: across which parameter, where, and the point.
        let sides: Vec<(usize, f64, P3)> = if std::env::var_os("BZK_NO_NEAR_POLE").is_some() { Vec::new() } else {
            [(0, ul), (0, uh), (1, vl), (1, vh)].into_iter().filter_map(|(d, c)| {
                let (a, b) = if d == 0 { (vl, vh) } else { (ul, uh) };
                let at = |k: usize| { let x = a + (b - a) * k as f64 / 8.0; if d == 0 { surf.at(c, x) } else { surf.at(x, c) } };
                let p = at(0);
                (1..=8).all(|k| dist(p, at(k)) <= 1e-6).then_some((d, c, p))
            }).collect()
        };
        for w in wires.iter_mut() {
            let n = w.len();
            // Curves that end beside such a point, by what they lie off the face, end on its side.
            for i in 0..n {
                let ((e0, f0), (e1, f1)) = (w[(i + n - 1) % n], w[i]);
                if sides.is_empty() || e0 == e1 {
                    continue;
                }
                let v = if f1 { self.b.edges[e1].v0 } else { self.b.edges[e1].v1 };
                let off = self.base_pc(e0, f).1.max(self.base_pc(e1, f).1);
                let reach = (2.0 * off).clamp(1e-6, 1e-3);
                let Some(&(d, c, _)) = sides.iter().find(|x| dist(x.2, self.b.verts[v].p) <= reach) else { continue };
                for (e, last) in [(e0, f0), (e1, !f1)] {
                    let (pc, dev) = self.base_pc(e, f).clone();
                    let (t0, t1) = (self.b.edges[e].t0, self.b.edges[e].t1);
                    let q = pc.at(if last { t1 } else { t0 });
                    let (_, su, sv) = surf.d1(q[0], q[1]);
                    let by = c - q[d];
                    let far = by.abs() * len(if d == 0 { su } else { sv });
                    if by == 0.0 || !dev.is_finite() || far > 4.0 * reach {
                        continue;
                    }
                    let mut to = [0.0; 2];
                    to[d] = by;
                    let npc = if last { add_linear(&pc, t0, t1, [0.0; 2], to) } else { add_linear(&pc, t0, t1, to, [0.0; 2]) };
                    self.pcs.insert((e, f), (npc, if far > 1e-9 { dev + far } else { dev }));
                }
            }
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
                        dist(sp, surf.at(p[0] + t * du, p[1] + t * dv)) <= if sides.is_empty() { 1e-9 * scale } else { 1e-6 }
                    });
                if collapsed {
                    let (e, fw) = w[i];
                    let v = if fw { self.b.edges[e].v0 } else { self.b.edges[e].v1 };
                    let l = (du * du + dv * dv).sqrt();
                    self.b.edges.push(GEdge { curve: None, t0: 0.0, t1: l, v0: v, v1: v, tol: 1e-7, pcs: Vec::new().into() });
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
        self.b.edges.push(GEdge { curve: None, t0: 0.0, t1: d.abs(), v0: v, v1: v, tol: 1e-7, pcs: Vec::new().into() });
        let de = self.b.edges.len() - 1;
        self.pcs.insert((de, f), (PCurve::Line { o: [p[0].min(p[0] + d), p[1]], d: [1.0, 0.0] }, 0.0));
        out.push((de, d > 0.0));
    }

    /// Splits edge e at curve parameter t: e keeps [t0, t], a new edge takes [t, t1]; every wire
    /// (all faces', and `local`) is updated. Returns the new edge.
    fn split_edge(&mut self, e: usize, t: f64, local: &mut Vec<Vec<(usize, bool)>>) -> usize {
        let ed = self.b.edges[e].clone();
        if std::env::var_os("BZK_DEBUG_SEAM").is_some() {
            eprintln!("split e{e} [{}, {}] at {t}, period {:?}, domain {:?}", ed.t0, ed.t1, ed.curve.as_ref().map(|c| c.period()), ed.curve.as_ref().map(|c| c.domain()));
        }
        // On the turn the edge runs on.
        let t = match ed.curve.as_ref().and_then(|c| c.period()) {
            Some(per) if t < ed.t0 || t > ed.t1 => {
                let x = t + per * ((ed.t0 - t) / per).ceil();
                if x > ed.t0 && x < ed.t1 { x } else { t }
            }
            _ => t,
        };
        // At a pole both parts stay in the one vertex, each on its stretch of the pole's line.
        let vn = match &ed.curve {
            Some(c) => {
                self.b.verts.push(GVert { p: c.at(t), tol: 1e-7 });
                self.b.verts.len() - 1
            }
            None => ed.v0,
        };
        self.b.edges.push(GEdge { curve: ed.curve.clone(), t0: t, t1: ed.t1, v0: vn, v1: ed.v1, tol: ed.tol, pcs: Vec::new().into() });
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
        if ed.curve.is_none() {
            let known: Vec<((usize, usize), (PCurve, f64))> = self.pcs.iter().filter(|x| x.0.0 == e).map(|(k, v)| ((e2, k.1), v.clone())).collect();
            self.pcs.extend(known);
        } else {
            self.pcs.retain(|q, _| q.0 != e);
        }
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
        // (Heights may be counted from a point far off: only their rounding grows with that.)
        let far = |a: f64, b: f64| a > b + 1e-5 + 1e-9 * b.abs();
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
        // At an end of the edge, by what a vertex is sure of: no piece is left between.
        if let (Some(cv), true) = (&ed.curve, empty_on()) {
            let fw = w[k].1;
            for (end, first) in [(ed.t0, true), (ed.t1, false)] {
                if (t - end).abs() < 1e-3 * (ed.t1 - ed.t0) && dist(cv.at(t), cv.at(end)) < 1e-7 {
                    return Ok(if first == fw { k } else { (k + 1) % w.len() });
                }
            }
        }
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
        let w = wires[wi].clone();
        let starts: Vec<usize> = (0..w.len()).filter(|&j| {
            let (x, xf) = w[j];
            (if xf { self.b.edges[x].v0 } else { self.b.edges[x].v1 }) == vn
        }).collect();
        let off = |me: &mut Self, j: usize| {
            let (x, xf) = w[j];
            let pc = me.base_pc(x, f).0.clone();
            red(ends(&pc, &me.b.edges[x], xf).0[dir] - c).abs()
        };
        match starts.as_slice() {
            [] => Err("seam: split lost".to_string()),
            [j] => Ok(*j),
            // At a pole several uses start in the vertex.
            _ => {
                let far: Vec<(f64, usize)> = starts.iter().map(|&j| (off(self, j), j)).collect();
                Ok(far.into_iter().min_by(|a, b| a.0.total_cmp(&b.0)).map_or(0, |x| x.1))
            }
        }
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

    /// Where the file cuts a face on a periodic surface open: its seam along a parameter line.
    fn own_seam(&mut self, f: usize, wires: &[Vec<(usize, bool)>]) -> Option<(usize, f64)> {
        let per = [self.b.faces[f].surf.uperiod(), self.b.faces[f].surf.vperiod()];
        let mut found = None;
        for w in wires {
            for &(e, fw) in w {
                if !fw || !w.contains(&(e, false)) || self.b.edges[e].curve.is_none() {
                    continue;
                }
                let pc = self.base_pc(e, f).0.clone();
                let (t0, t1) = (self.b.edges[e].t0, self.b.edges[e].t1);
                let q = [0.0, 0.5, 1.0].map(|x| pc.at(t0 + (t1 - t0) * x));
                let dir = (0..2).find(|&d| per[d].is_some_and(|p| q.iter().all(|a| (a[d] - q[1][d]).abs() < 1e-9 * p)))?;
                let off = |c: f64| { let x = c - q[1][dir]; (x - per_shift(x, per[dir])).abs() };
                if found.is_some_and(|(d, c)| d != dir || off(c) > 1e-9 * per[dir].unwrap_or(0.0)) {
                    return None;
                }
                found = Some((dir, q[1][dir]));
            }
        }
        found
    }

    /// Seams for the loops winding round the surface: a band's, or a cap's to its pole.
    fn seamed(&mut self, f: usize, wires: &mut Vec<Vec<(usize, bool)>>, vloops: &[usize]) -> R<()> {
        let wind: Vec<[i64; 2]> = wires.iter().map(|w| self.chain(f, w).1).collect();
        for dir in 0..2 {
            let n = wind.iter().filter(|w| w[dir] != 0).count();
            if n == 0 {
                continue;
            }
            if wind.iter().any(|w| w[dir].abs() > 1 || (w[0] != 0 && w[1] != 0)) {
                return Err("STEP: loop winds around twice".into());
            }
            if n > 2 {
                return Err("STEP: more than two loops around".into());
            }
            let pole = if n == 1 {
                let k = wind.iter().position(|w| w[dir] != 0).unwrap_or(0);
                let (e, fw) = wires[k][0];
                let pc = self.base_pc(e, f).0.clone();
                let from = ends(&pc, &self.b.edges[e], fw).0[1 - dir];
                self.pole(f, dir, from, (wind[k][dir] > 0) == (dir == 0), vloops)
            } else {
                None
            };
            return self.seam_face(f, wires, &wind, dir, pole);
        }
        Ok(())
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
        // A loop of one closed edge whose vertex other edges use: that vertex cannot move, and a
        // seam from anywhere else would cut the edge in two.
        let mut held: Vec<f64> = Vec::new();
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
                } else if w.len() == 1 && held_on() {
                    held.push(u);
                } else {
                    blocked.push((u, u));
                }
            }
        }
        // The seam from such a vertex, where no hole and no corner of the other loop is near.
        // First of all the file's own seam, where all loops round the surface have a vertex on it.
        let own = self.seam.filter(|s| s.0 == dir && held_on() && free(s.1)).map(|s| s.1).filter(|&c| {
            [Some(ia), if band { back_loop } else { None }].into_iter().flatten().all(|wi| {
                wires[wi].clone().into_iter().any(|(e, fw)| {
                    let pc = self.base_pc(e, f).0.clone();
                    red(ends(&pc, &self.b.edges[e], fw).0[dir] - c).abs() < 1e-9 * per
                })
            })
        });
        let at_held = own.or_else(|| held.iter().copied().find(|&u| {
            blocked.iter().all(|&(lo, hi)| red(u - 0.5 * (lo + hi)).abs() > 0.5 * (hi - lo) + 1e-3 * per)
                && held.iter().all(|&w| red(u - w).abs() < 1e-9 || red(u - w).abs() > 1e-3 * per)
        }));
        if at_held.is_none() {
            blocked.extend(held.iter().map(|&u| (u, u)));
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
        } else if let Some(u) = at_held {
            u
        } else if blocked.is_empty() {
            ring_u.unwrap_or(0.0)
        } else {
            let mut iv: Vec<(f64, f64)> = blocked.iter().map(|&(lo, hi)| (lo.rem_euclid(per), lo.rem_euclid(per) + (hi - lo))).collect();
            iv.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            let mut best = (f64::NEG_INFINITY, 0.0);
            // What the ranges that run over the end of the turn cover at its start.
            let mut reach = iv.iter().map(|x| x.1 - per).fold(iv[0].1, f64::max);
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
            me.b.edges.push(GEdge { curve: Some(curve), t0, t1, v0, v1, tol: gap.max(1e-7), pcs: Vec::new().into() });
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
        self.b.edges.push(GEdge { curve: None, t0: 0.0, t1: per, v0: vp, v1: vp, tol: 1e-7, pcs: Vec::new().into() });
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

/// IGES: B-rep solids, and loose surfaces sewn into solids; refused where they do not close.
pub fn import_iges(src: &[u8]) -> R<GBrep> {
    igesin::import(src).map(fans_apart)
}

/// Some writers put the origin of every cylinder and plane half a kilometre away along it. Parameters
/// there carry eleven digits before the solid's own begin, and what is left of a double is rounding of
/// 1e-10. The origin moves next to the face, by whole steps so that faces on one surface keep one origin.
fn origins_near(g: &mut GBrep) {
    const STEP: f64 = 1000.0;
    if std::env::var_os("BZK_NO_IMPORT_ORIGINS").is_some() {
        return;
    }
    let mut by = vec![[0.0; 2]; g.faces.len()];
    for f in 0..g.faces.len() {
        let Some(p) = g.faces[f].wires.iter().flatten().map(|u| g.verts[g.edges[u.0].v0].p).next() else { continue };
        let near = |x: f64| (x / STEP).round() * STEP;
        let (du, dv) = match &mut g.faces[f].surf {
            Surface::Cyl(a, _) => {
                let v = near(dot(sub(p, a.o), a.z));
                a.o = madd(a.o, a.z, v);
                (0.0, v)
            }
            Surface::Plane(a) => {
                let d = sub(p, a.o);
                let (u, v) = (near(dot(d, a.x)), near(dot(d, a.y)));
                a.o = madd(madd(a.o, a.x, u), a.y, v);
                (u, v)
            }
            Surface::Extrusion(c, d) => {
                let o = match &**c {
                    Curve::Nurbs(n) => [0, 1, 2].map(|k| n.pw[0][k] / n.pw[0][3]),
                    c => c.at(0.0),
                };
                let v = near(dot(sub(p, o), *d));
                if v != 0.0 {
                    let by = mul(*d, v);
                    **c = c.moved(&Motion { pt: &|p| add(p, by), dir: &|d| d });
                }
                (0.0, v)
            }
            _ => continue,
        };
        by[f] = [du, dv];
    }
    if by.iter().all(|x| *x == [0.0; 2]) {
        return;
    }
    for x in g.edges.iter_mut().flat_map(|e| &mut e.pcs) {
        let [u, v] = by[x.0];
        if [u, v] != [0.0; 2] {
            x.1 = x.1.shifted(-u, -v);
            x.2 = x.2.as_ref().map(|c| c.shifted(-u, -v));
        }
    }
}

/// Parts of a solid that touch in a point get a vertex each there: every vertex is a manifold one
/// for the operations.
fn fans_apart(mut g: GBrep) -> GBrep {
    origins_near(&mut g);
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

/// The flat faces of a file without solids: a body of single faces, to take their outlines from.
/// Refused where a face is curved.
pub fn import_loose(src: &[u8]) -> R<GBrep> {
    let _budget = crate::budget::guard();
    let file = step::parse(src)?;
    let mut contexts = units::Contexts::default();
    let mut im = Imp::new(&file, 1., 1., 1e-7);
    let mut shells = Vec::new();
    for (_, e) in file.numbered() {
        contexts.observe(&file, e)?;
        if e.name() != "SHELL_BASED_SURFACE_MODEL" {
            continue;
        }
        for sh in e.args().get(1).and_then(Val::list).ok_or("STEP: surface model without shells")? {
            shells.push(faces_of(&im, args_of(im.ent(sh)?)?, false)?);
        }
    }
    if shells.is_empty() {
        return Err("STEP: no solid".into());
    }
    (im.len, im.ang) = contexts.resolve(&file, 0)?;
    load_shells(&mut im, &shells)?;
    let mut g = im.b;
    if g.faces.iter().any(|f| !matches!(f.surf, Surface::Plane(_)) || f.wires.is_empty()) {
        return Err("STEP: loose curved faces are not read".into());
    }
    g.solids.clear();
    g.fix_tolerances();
    Ok(g)
}

/// The arguments of an open or closed shell.
fn args_of(e: &Ent) -> R<&[Val]> {
    args(e, "OPEN_SHELL").or_else(|_| args(e, "CLOSED_SHELL"))
}

fn shell_faces(im: &Imp<'_>, shell: &Val, reverse: bool) -> R<Vec<(u32, bool)>> {
    faces_of(im, args(im.ent(shell)?, "CLOSED_SHELL")?, reverse)
}

fn faces_of(im: &Imp<'_>, shell: &[Val], reverse: bool) -> R<Vec<(u32, bool)>> {
    let fl = shell.get(1).and_then(Val::list)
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

fn read(src: &[u8], sources: Option<&mut Vec<u32>>) -> R<GBrep> {
    let _budget = crate::budget::guard();
    let file = step::parse(src)?;
    read_file(&file, sources, &mut shares::Hand::Here)
}

/// The closed shells of a file's surface models, for a file without solids.
fn closed_shells(im: &Imp<'_>, file: &File) -> R<Vec<Vec<(u32, bool)>>> {
    let mut shells = Vec::new();
    for (_, e) in file.numbered() {
        if e.name() != "SHELL_BASED_SURFACE_MODEL" {
            continue;
        }
        for sh in e.args().get(1).and_then(Val::list).unwrap_or(&[]) {
            if let Some(a) = im.ent(sh)?.part("CLOSED_SHELL") {
                shells.push(faces_of(im, a, false)?);
            }
        }
    }
    Ok(shells)
}

/// Shells as solids, where every edge joins two faces; their material inside.
fn closed_solids(mut g: GBrep) -> R<GBrep> {
    let mut uses = vec![0u32; g.edges.len()];
    for &(e, _) in g.faces.iter().flat_map(|f| f.wires.iter().flatten()) {
        uses[e] += 1;
    }
    if g.edges.iter().zip(&uses).any(|(e, &n)| e.curve.is_some() && n != 2) {
        return Err("STEP: no solid".into());
    }
    for i in 0..g.shells.len() {
        let faces = g.shells[i].clone();
        let mut one = g.clone();
        one.shells = vec![faces.clone()];
        one.solids = vec![vec![0]];
        if crate::gmass::volume(&one).is_some_and(|v| v < 0.0) {
            for f in faces {
                g.faces[f].rev = !g.faces[f].rev;
            }
        }
    }
    Ok(g)
}

fn tolerance() -> f64 {
    std::env::var("BZK_PCTOL").ok().and_then(|s| s.parse().ok()).unwrap_or(1e-7)
}

/// The shells of a solid, the outer one first; none where the entity is no solid.
fn solid_shells(im: &Imp<'_>, e: &Ent) -> R<Option<Vec<Vec<(u32, bool)>>>> {
    let shell = match e.name() {
        "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS" | "FACETED_BREP" => e.args().get(1).ok_or("STEP: missing shell")?,
        _ => return Ok(None),
    };
    let mut shells = vec![shell_faces(im, shell, false)?];
    if e.name() == "BREP_WITH_VOIDS" {
        let holes = e.args().get(2).and_then(Val::list)
            .filter(|v| !v.is_empty()).ok_or("STEP: missing void shells")?;
        for hole in holes {
            let a = args(im.ent(hole)?, "ORIENTED_CLOSED_SHELL")?;
            let given = a.get(3).and_then(Val::flag).ok_or("STEP: void shell without a sense")?;
            shells.push(shell_faces(im, &a[2], !given)?);
        }
    }
    Ok(Some(shells))
}

fn read_file(file: &File, mut sources: Option<&mut Vec<u32>>, hand: &mut shares::Hand) -> R<GBrep> {
    let mut contexts = units::Contexts::default();
    let mut im = Imp::new(file, 1., 1., tolerance());
    let mut assembly = false;
    let mut groups = Vec::new();
    let mut shells_in: Vec<Vec<(u32, bool)>> = Vec::new();
    for (id, e) in file.numbered() {
        contexts.observe(file, e)?;
        let first = shells_in.len();
        if let Some(shells) = solid_shells(&im, e)? {
            shells_in.extend(shells);
            groups.push(first..shells_in.len());
            if let Some(ids) = &mut sources {
                ids.push(id);
            }
            continue;
        }
        match e.name() {
            "MAPPED_ITEM" | "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" | "NEXT_ASSEMBLY_USAGE_OCCURRENCE" => {
                assembly = true;
                continue;
            }
            _ if e.has("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") => {
                assembly = true;
                continue;
            }
            "CSG_SOLID" | "EXTRUDED_AREA_SOLID" | "REVOLVED_AREA_SOLID" => {
                return Err(format!("STEP: solid {} unsupported", e.name()));
            }
            _ if e.has("SOLID_MODEL") || e.has("FACETED_BREP") || e.has("BREP_WITH_VOIDS") => {
                return Err("STEP: unsupported complex solid".into());
            }
            _ => {}
        }
    }
    if hand.asks() && !(assembly && !shells_in.is_empty()) {
        return Ok(GBrep::default());
    }
    if shells_in.is_empty() {
        let shells = if assembly { Vec::new() } else { closed_shells(&im, file)? };
        if shells.is_empty() {
            return Err("STEP: no solid".into());
        }
        (im.len, im.ang) = contexts.resolve(file, 0)?;
        return closed_solids(read_shells(im, &shells)?).inspect(|g| {
            if let Some(ids) = &mut sources {
                ids.extend(g.solids.iter().map(|_| 0));
            }
        });
    }
    if assembly {
        // Assembly occurrences replace the list of prototype solids.
        if let Some(ids) = &mut sources {
            ids.clear();
        }
        return instances::place(&im, &shells_in, &groups, sources, hand);
    }
    (im.len, im.ang) = contexts.resolve(file, groups.len())?;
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
        // A coarse mesh can miss a small void, or its sign: then again with finer ones.
        let mut last = String::new();
        let mut turned = false;
        for fine in [2e-3, 1e-4, 1e-5] {
            let mut b = body.clone();
            let mut found = crate::gbool::assemble(&mut b, fine * diagonal);
            b.shells.iter_mut().for_each(|s| s.sort_unstable());
            // Some systems give the void's faces and its shell a sense that do not go together: as solids
            // of their own its faces look away from the void. What a void is, the file says by its place.
            if !turned && found.is_ok() && b.shells == shells {
                let away: Vec<usize> = groups.iter().flat_map(|g| g.clone().skip(1)).filter(|&i| b.solids.contains(&vec![i])).collect();
                if !away.is_empty() {
                    turned = true;
                    for &f in away.iter().flat_map(|&i| &shells[i]) {
                        body.faces[f].rev = !body.faces[f].rev;
                    }
                    b = body.clone();
                    found = crate::gbool::assemble(&mut b, fine * diagonal);
                    b.shells.iter_mut().for_each(|s| s.sort_unstable());
                }
            }
            if found.is_ok() && b.shells == shells && b.solids == expected {
                return Ok(b);
            }
            if std::env::var_os("BZK_DEBUG").is_some() {
                eprintln!("voids at {fine:e}: {found:?}, read {expected:?} of shells with {:?} faces, found {:?} with {:?}", shells.iter().map(Vec::len).collect::<Vec<_>>(), b.solids, b.shells.iter().map(Vec::len).collect::<Vec<_>>());
            }
            // Shells that touch each other in a point or a line cannot be told apart by it; the file does.
            if found.as_ref().is_err_and(|e| e.contains("shells of the result touch")) && std::env::var_os("BZK_NO_TOUCHING_VOIDS").is_none() {
                body.shells = shells;
                body.solids = expected;
                return Ok(body);
            }
            last = found.err().unwrap_or("STEP: inconsistent void shell membership".into());
            // A face that cannot be meshed says nothing about the voids: then by what each of them is alone.
            if last.starts_with("tessellate") {
                return voids_alone(body, shells, expected).ok_or(last);
            }
            if std::env::var_os("BZK_NO_FINE_VOIDS").is_some() {
                break;
            }
        }
        return Err(last);
    }
    Ok(body)
}

/// The body with the shells and solids the file names, where every void lies within its host's box and,
/// taken alone, is one: its faces look into it, or are turned to.
fn voids_alone(mut body: GBrep, shells: Vec<Vec<usize>>, solids: Vec<Vec<usize>>) -> Option<GBrep> {
    let alone = |body: &GBrep, i: usize| crate::gbrep::part(body, &shells[i]);
    for solid in &solids {
        let (lo, hi) = crate::gprim::bbox(&alone(&body, solid[0]));
        for &i in &solid[1..] {
            let void = alone(&body, i);
            let (a, b) = crate::gprim::bbox(&void);
            if (0..3).any(|k| a[k] < lo[k] || b[k] > hi[k]) {
                return None;
            }
            if crate::gmass::signed_estimate(&void, mul(add(a, b), 0.5))? > 0.0 {
                for &f in &shells[i] {
                    body.faces[f].rev = !body.faces[f].rev;
                }
            }
        }
    }
    (body.shells, body.solids) = (shells, solids);
    Some(body)
}

/// Faces in reading order, each with the vertices that bound it without an edge.
type Faces = Vec<(usize, Vec<usize>)>;

fn read_shells(im: Imp<'_>, shells_in: &[Vec<(u32, bool)>]) -> R<GBrep> {
    read_with(im, &|im| load_shells(im, shells_in))
}

/// The solids as the file has them; where that cannot be read, with its poor edges recomputed;
/// where the faces do not determine them, with edges that miss each other on a face joined there.
fn read_with(im: Imp<'_>, load: &dyn Fn(&mut Imp<'_>) -> R<Faces>) -> R<GBrep> {
    let (file, len, ang, tol, known) = (im.f, im.len, im.ang, im.tol, im.known.clone());
    let anew = || Imp { known: known.clone(), ..Imp::new(file, len, ang, tol) };
    let once = |mut im: Imp<'_>, heal: bool| {
        let (own, gaps, joined) = (im.own, im.gaps, im.joined);
        let from = std::time::Instant::now();
        let faces = load(&mut im)?;
        let done = finish(im, faces, heal);
        if std::env::var_os("BZK_DEBUG_PARTS").is_some() {
            eprintln!("  read in {:.0} ms, heal {heal} gaps {gaps} joined {joined}: {:?}", 1e3 * from.elapsed().as_secs_f64(), done.as_ref().err());
        }
        if !done.as_ref().is_err_and(|e| e == turns::TOO_LONG) || !turns::wide_on() {
            return done;
        }
        let mut im = anew();
        (im.own, im.gaps, im.joined, im.wide) = (own, gaps, joined, true);
        let faces = load(&mut im)?;
        finish(im, faces, heal)
    };
    let first = once(im, false);
    let Err(e) = first else { return first };
    if !heal::on() {
        return Err(e);
    }
    let healed = once(anew(), true);
    if let (Err(x), true) = (&healed, std::env::var_os("BZK_DEBUG_HEAL").is_some()) {
        eprintln!("heal: refused: {x}");
    }
    // A part of a solid is smaller than the solid whose gaps it shares: a result of this kernel is
    // not refused for them once it has been written.
    if healed.is_err() && file.own && e.contains("shell closure") && std::env::var_os("BZK_NO_OWN_FILE").is_none() {
        let mut im = anew();
        im.own = true;
        return once(im, false).map_err(|_| e);
    }
    // The file's faces miss each other by more than a closed solid may: read with its gaps, of the two
    // readings the one that is closed better. It is as good as the file; not opening it helps nobody.
    let poor = ["shell closure", "not closed in parameter space", "detached", "no parameter curve", "leaves its spline"];
    let gaps = || {
        let with = |heal: bool| {
            let mut im = anew();
            (im.gaps, im.joined) = (true, true);
            once(im, heal).inspect_err(|x| {
                if std::env::var_os("BZK_DEBUG_HEAL").is_some() {
                    eprintln!("with gaps: refused: {x}");
                }
            })
        };
        match (with(true), with(false)) {
            (Ok(a), Ok(b)) => Some(if crate::gcheck::open_by(&a) < crate::gcheck::open_by(&b) { a } else { b }),
            (Ok(a), _) | (_, Ok(a)) => Some(a),
            _ => None,
        }
    };
    let gaps = || if poor.iter().any(|p| e.contains(p)) && std::env::var_os("BZK_NO_GAPS").is_none() { gaps() } else { None };
    if healed.is_ok() || !e.contains("not closed in parameter space") || std::env::var_os("BZK_NO_JOIN").is_some() {
        return healed.or_else(|_| gaps().ok_or(e.clone()));
    }
    let mut im = anew();
    im.joined = true;
    once(im, false).or_else(|x| {
        if std::env::var_os("BZK_DEBUG").is_some() {
            eprintln!("joined: {x}");
        }
        gaps().ok_or(e.clone())
    })
}

fn load_shells(im: &mut Imp<'_>, shells_in: &[Vec<(u32, bool)>]) -> R<Faces> {
    let file = im.f;
    let mut all_faces: Faces = Vec::new();
    for sh in shells_in {
        let mut face_ids = Vec::new();
        for &(fid, ori) in sh {
            let fe = file.get(fid).ok_or("STEP: face missing")?;
            let flat = fe.part("FACE").filter(|_| !fe.has("FACE_SURFACE"));
            let a = fe.part("ADVANCED_FACE").or_else(|| fe.part("FACE_SURFACE")).or(flat).ok_or_else(|| format!("STEP: face {} unsupported", fe.name()))?;
            let a = a.get(..if flat.is_some() { 2 } else { 4 }).ok_or("STEP: incomplete face")?;
            let mut wires = Vec::new();
            let mut vloops = Vec::new();
            for b in a[1].list().ok_or("STEP: bounds")? {
                match im.bound(b)? {
                    Ok(w) => wires.push(w),
                    Err(v) => vloops.push(v),
                }
            }
            let (surf, same) = if flat.is_some() { (im.polygon_plane(&wires)?, true) } else {
                im.near.clear();
                for &(e, _) in wires.iter().flatten() {
                    let ed = &im.b.edges[e];
                    if let Some(c) = &ed.curve {
                        im.near.extend((0..=4).map(|i| c.at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / 4.0)));
                    }
                }
                let (surf, forward) = im.surface(&a[2])?;
                let same = a[3].flag().ok_or("STEP: face sense")? == forward;
                match im.turned_circle(&surf, &a[2], &a[1]) {
                    Some((ball, opposite)) => (ball, same ^ opposite),
                    None => (surf, same),
                }
            };
            // A spline that is a plane, a cylinder and so on in truth is taken as such.
            // Not one that winds round it more than once: as a spline it is one face.
            let once = |c: &Surface| std::env::var_os("BZK_NO_CANON").is_none() && !turns::more_than_one(&surf, c);
            let (surf, same) = match crate::gcanon::elementary(&surf, 1e-8).filter(|c| once(&c.0)) {
                Some((c, opposite)) => (c, same ^ opposite),
                None => (surf, same),
            };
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
            im.b.faces.push(GFace { surf, rev, wires: wires.into(), tol: 1e-7, tag: 0 });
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
    Ok(all_faces)
}

/// Faces with their edges in space: seams and poles, parameter curves, tolerances, and the check
/// that they close.
fn finish(mut im: Imp<'_>, all_faces: Faces, heal: bool) -> R<GBrep> {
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
        // Both parts of an edge that was split may still run through the other pole.
        let mut edges: Vec<usize> = im.b.faces[fi].wires.iter().flatten().map(|u| u.0).collect();
        let mut at = 0;
        while at < edges.len() {
            let e = edges[at];
            at += 1;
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
                let t = c.project(p, Some(best.1));
                let span = ed.t1 - ed.t0;
                if t > ed.t0 + 1e-6 * span && t < ed.t1 - 1e-6 * span && dist(c.at(t), p) < 1e-6 {
                    let e2 = im.split_edge(e, t, &mut Vec::new());
                    if std::env::var_os("BZK_NO_BOTH_POLES").is_none() {
                        edges.extend([e, e2]);
                    }
                    break;
                }
            }
        }
    }
    let mut turned = false;
    for (fi, vloops) in all_faces {
        {
            let mut wires = std::mem::take(&mut *im.b.faces[fi].wires);
            let periodic = im.b.faces[fi].surf.uperiod().is_some() || im.b.faces[fi].surf.vperiod().is_some();
            let given = !wires.is_empty();
            im.seam = None;
            if periodic {
                im.seam = im.own_seam(fi, &wires);
                wires = drop_seams(wires);
            }
            if wires.is_empty() {
                if !(periodic && open::on()) {
                    return Err(if given { "STEP: face bounded by its seam only" } else { "STEP: face without edge loops unsupported" }.into());
                }
                wires = vec![im.whole(fi, &vloops)?].into();
                im.b.faces[fi].wires = wires.into();
                continue;
            }
            if matches!(im.b.faces[fi].surf, Surface::Sphere(..) | Surface::Cone(..) | Surface::Revolution(..)) || horn(&im.b.faces[fi].surf) || closed_dome(&im.b.faces[fi].surf) {
                im.fix_singular(fi, &mut wires);
            } else if std::env::var_os("BZK_NO_SPLIT_TOUCH").is_none() {
                wires = wires.into_iter().flat_map(|w| im.split_touching(w)).collect();
            }
            if !periodic && matches!(im.b.faces[fi].surf, Surface::Nurbs(_)) && std::env::var_os("BZK_NO_SPLINE_POLE").is_none() {
                im.fix_spline_poles(fi, &mut wires);
            }
            if periodic {
                for wire in &wires {
                    if !im.gaps && im.chain(fi, wire).1 != [0, 0] && im.detached_loop(fi, wire) {
                        return Err("STEP: a winding boundary is detached from its surface".into());
                    }
                }
                if im.wide && im.wider(fi, &wires).is_some() {
                    // The loops turn back beyond any seam: cut wherever they cross it.
                    let regions = im.cut_open(fi, wires, &vloops)?;
                    im.take_regions(fi, regions)?;
                    continue;
                }
                let seamed = im.seamed(fi, &mut wires, &vloops);
                let rest = seamed.is_ok() && im.inside_out(fi, &wires) && !im.folded_any(fi, &wires);
                if open::on() && (seamed.is_err() || rest) {
                    match (im.cut_open(fi, wires.clone(), &vloops), seamed) {
                        (Ok(regions), _) => {
                            im.take_regions(fi, regions)?;
                            continue;
                        }
                        (Err(_), Err(e)) => return Err(e),
                        // An open surface has no rest: the sense is wrong, see below.
                        (Err(_), Ok(())) => {}
                    }
                } else {
                    seamed?;
                }
            }
            if open::on() {
                im.set_sense(fi, &mut wires);
                if std::env::var_os("BZK_NO_APART").is_none() {
                    im.drop_slits(fi, &mut wires);
                    turned |= im.turn_holes(fi, &mut wires);
                    if let Some(regions) = im.apart(fi, &wires) {
                        im.take_regions(fi, regions)?;
                        continue;
                    }
                }
            }
            im.b.faces[fi].wires = wires.into();
        }
    }
    if turned {
        // What stands on a hole that was turned is turned with it; most faces keep their side.
        for shell in im.b.shells.clone() {
            let before: Vec<bool> = shell.iter().map(|&f| im.b.faces[f].rev).collect();
            sew::orient(&mut im.b, &shell)?;
            let changed = shell.iter().zip(&before).filter(|(f, r)| im.b.faces[**f].rev != **r).count();
            if 2 * changed > shell.len() {
                for &f in &shell {
                    im.b.faces[f].rev = !im.b.faces[f].rev;
                }
            }
        }
    }
    if turns::on() {
        for fi in 0..im.b.faces.len() {
            if im.joined && im.b.faces[fi].wires.len() == 1 {
                let w = im.b.faces[fi].wires[0].clone();
                if im.chain(fi, &w).2 > 1e-4 {
                    im.snap_wire(fi, &w);
                }
            }
            im.split_turns(fi)?;
        }
    }
    im.b.edges.iter_mut().for_each(at_home);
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
            if gap > 1e-4 && (im.joined || snap_on()) && im.snap_wire(fi, w) {
                (sh, wind, gap) = im.chain(fi, w);
            }
            if wind != [0, 0] && !(w.iter().any(|u| w.iter().filter(|x| x.0 == u.0).count() == 2)) {
                return Err("STEP: wire still winds around".into());
            }
            if gap > 1e-4 {
                im.tell_chain(fi, w);
                return Err(format!("STEP: wire not closed in parameter space ({gap:e})"));
            }
            if gap > 1e-7 {
                for &(e, _) in w {
                    for v in [im.b.edges[e].v0, im.b.edges[e].v1] {
                        im.b.verts[v].tol = im.b.verts[v].tol.max(1.01 * gap);
                    }
                }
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
                        if std::env::var_os("BZK_DEBUG").is_some() {
                            eprintln!("winds: face {fi} {:?} box {bb:?} period {per} wires {} uses {}", std::mem::discriminant(&im.b.faces[fi].surf), im.b.faces[fi].wires.len(), w.len());
                        }
                        return Err(turns::TOO_LONG.into());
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
    // On a closed B-spline surface, or one swept or turned from a closed spline, every parameter
    // curve must lie in the surface's domain (it is not periodic beyond it in OCCT): the face's
    // curves move by whole periods into it.
    for fi in 0..im.b.faces.len() {
        im.into_domain(fi)?;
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
                // A short arc may lie in a plane that its circle crosses: the circle itself has no
                // place there, the arc has, as a spline.
                let aslant = match c {
                    Curve::Circle { ax, .. } | Curve::Ellipse { ax, .. } => crate::geom::len(cross(ax.z, a.z)) > 1e-3 && rim::dense_on(),
                    _ => false,
                };
                let arc = aslant.then(|| rim::arc_spline(c, ed.t0, ed.t1));
                let ed = &mut im.b.edges[e];
                ed.tol = ed.tol.max(d * 1.5);
                if let Some(c) = arc {
                    ed.curve = Some(c);
                }
            }
        }
    }
    if empty_on() && !im.own {
        im.drop_specks();
    }
    if cusps::on() && !im.own {
        im.zip_cusps();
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
    if im.gaps {
        // The edges' tolerances say where the faces miss each other.
        let (lo, hi) = crate::gprim::bbox(&im.b);
        let (open, wide) = (crate::gcheck::open_by(&im.b), im.b.edges.iter().map(|e| e.tol).fold(0.0, f64::max));
        if std::env::var_os("BZK_DEBUG_HEAL").is_some() {
            eprintln!("with gaps: open by {open:e} of the box, widest {wide:e} of {:e}", dist(lo, hi));
        }
        // On a part of a millimetre or two a gap that nobody could measure is a larger share.
        let size = dist(lo, hi);
        let fine = open <= 1e-2 && wide <= 2e-3 * size || open <= 3e-2 && wide <= (5e-3 * size).min(0.01);
        return if fine { Ok(im.b) } else { Err("STEP: the faces are too far apart".into()) };
    }
    let mode = if im.healed { crate::gcheck::Closure::Healed } else { crate::gcheck::Closure::Import };
    crate::gcheck::check_closure(&im.b, if im.own { crate::gcheck::Closure::Own } else { mode })?;
    Ok(im.b)
}

/// A torus that touches itself in the middle: a singular point like a pole.
/// A spline surface closed in u that runs together to a point at an end.
fn closed_dome(s: &Surface) -> bool {
    let Surface::Nurbs(n) = s else { return false };
    let ((a, b), (c, d)) = (n.ku.domain(), n.kv.domain());
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    n.uclosed && *ON.get_or_init(|| std::env::var_os("BZK_NO_DOME_POLE").is_none())
        && [c, d].iter().any(|&v| (1..8).all(|i| dist(s.at(a, v), s.at(a + (b - a) * i as f64 / 8.0, v)) < 1e-7))
}

fn horn(s: &Surface) -> bool {
    matches!(s, Surface::Torus(_, rr, r) if (rr - r).abs() < 1e-7)
}

impl Imp<'_> {
    /// Moves the parameter curves of a face on a closed spline into the spline's domain; where the
    /// face lies across its end, the spline starts anew in the middle of the face's free gap.
    fn into_domain(&mut self, fi: usize) -> R<()> {
        let closed = closed_spline(&self.b.faces[fi].surf);
        if closed == [None, None] {
            return Ok(());
        }
        let edges: crate::fxhash::FxSet<usize> = self.b.faces[fi].wires.iter().flatten().map(|u| u.0).collect();
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        let mut twice = false;
        for &e in &edges {
            let ed = &self.b.edges[e];
            for (_, p1, p2) in ed.pcs.iter().filter(|p| p.0 == fi) {
                twice |= p2.is_some();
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
            let Some((mut a, mut b)) = closed[d] else {
                // Across it, an edge that leaves the surface by more than rounding is a poor one.
                if let Surface::Nurbs(ns) = &self.b.faces[fi].surf {
                    let (a, b) = ns_dom(ns, d);
                    let eps = 1e-6 * (b - a);
                    if lo[d] < a - eps || hi[d] > b + eps {
                        return Err("STEP: an edge leaves its spline surface".into());
                    }
                }
                continue;
            };
            let per = b - a;
            let eps = 1e-9 * per.max(1e-300);
            // Right round the surface: once, give or take what the edges lie beside it.
            let eps = if (hi[d] - lo[d] - per).abs() <= 1e-6 * per { 1e-6 * per } else { eps };
            sh[d] = per * ((a - eps - lo[d]) / per).ceil();
            let out = |a: f64, b: f64, sh: f64| lo[d] + sh < a - eps || hi[d] + sh > b + eps;
            // (Right round it, the face is cut open where it lies.)
            let round = (hi[d] - lo[d] - per).abs() <= 1e-6 * per;
            if out(a, b, sh[d]) && (round || hi[d] - lo[d] < per * (1.0 - 1e-6)) && reseam_on() {
                let c0 = if round { lo[d] } else { 0.5 * (hi[d] - per + lo[d]) };
                let c = c0 - per * ((c0 - a) / per).floor();
                if let Some(s) = open::started_at(&self.b.faces[fi].surf, d, c) {
                    (a, b) = (c, c + per);
                    sh[d] = per * ((c - eps - lo[d]) / per).ceil();
                    self.b.faces[fi].surf = s;
                }
            }
            if out(a, b, sh[d]) {
                if std::env::var_os("BZK_DEBUG_SEAM").is_some() {
                    eprintln!("seam face {fi} dir {d}: dom {a}..{b} lo {} hi {} sh {}", lo[d], hi[d], sh[d]);
                }
                return Err("STEP: a face crosses the end of a closed B-spline surface".into());
            }
        }
        if sh != [0.0, 0.0] {
            for &e in &edges {
                for (_, p1, p2) in self.b.edges[e].pcs.iter_mut().filter(|p| p.0 == fi) {
                    *p1 = p1.shifted(sh[0], sh[1]);
                    if let Some(p) = p2.as_mut() {
                        *p = p.shifted(sh[0], sh[1]);
                    }
                }
            }
        }
        // A face within the spline's domain has no use for its going on beyond it.
        if let (false, Surface::Extrusion(c, _) | Surface::Revolution(c, ..)) = (twice, &mut self.b.faces[fi].surf) {
            if let Curve::Nurbs(n) = &mut **c {
                n.periodic = false;
            }
        }
        Ok(())
    }
}

impl Imp<'_> {
    /// A loop that passes through a vertex more than once, taken apart into loops that do not:
    /// one loop touching itself counts as crossing itself, two loops touching do not. Loops with
    /// a slit (an edge used both ways) stay as they are.
    fn split_touching(&self, w: Vec<(usize, bool)>) -> Vec<Vec<(usize, bool)>> {
        let start = |u: &(usize, bool)| {
            let e = &self.b.edges[u.0];
            if u.1 { e.v0 } else { e.v1 }
        };
        let mut seen = FxMap::default();
        let slit = w.iter().any(|u| seen.insert(u.0, ()).is_some());
        let mut at = FxMap::default();
        if slit || !w.iter().any(|u| at.insert(start(u), ()).is_some()) {
            return vec![w];
        }
        let (mut out, mut open): (Vec<Vec<(usize, bool)>>, Vec<(usize, bool)>) = (Vec::new(), Vec::new());
        for u in w {
            if let Some(k) = open.iter().position(|o| start(o) == start(&u)) {
                out.push(open.split_off(k));
            }
            open.push(u);
        }
        out.push(open);
        out
    }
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
