//! STEP (AP214) export of a `GBrep`, lengths in millimetres. Degenerate edges are left out of
//! the loops, as STEP has none; seams stay edges used twice by their face.

mod products;
pub use products::StepPart;
use crate::gbrep::*;
use crate::geom::*;
use std::fmt::Write;

struct W {
    s: String,
    n: usize,
}

/// A STEP real: digits, a decimal point, an optional exponent.
fn r(x: f64) -> String {
    let x = if x == 0.0 { 0.0 } else { x };
    let t = format!("{:e}", x);
    let (m, e) = t.split_once('e').unwrap();
    let m = if m.contains('.') { m.to_string() } else { format!("{m}.") };
    if e == "0" { m } else { format!("{m}E{e}") }
}

impl W {
    fn ent(&mut self, body: &str) -> usize {
        self.n += 1;
        let _ = writeln!(self.s, "#{}={};", self.n, body);
        self.n
    }
    fn pt(&mut self, p: P3) -> usize { self.ent(&format!("CARTESIAN_POINT('',({},{},{}))", r(p[0]), r(p[1]), r(p[2]))) }
    fn dir(&mut self, d: P3) -> usize { self.ent(&format!("DIRECTION('',({},{},{}))", r(d[0]), r(d[1]), r(d[2]))) }
    fn ax2(&mut self, a: &Ax) -> usize {
        let (o, z, x) = (self.pt(a.o), self.dir(a.z), self.dir(a.x));
        self.ent(&format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn list(v: &[usize]) -> String { v.iter().map(|i| format!("#{i}")).collect::<Vec<_>>().join(",") }
    fn reals(v: &[f64]) -> String { v.iter().map(|x| r(*x)).collect::<Vec<_>>().join(",") }
    fn ints(v: &[usize]) -> String { v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",") }
    fn curve(&mut self, c: &Curve) -> usize {
        match c {
            Curve::Line { p, d } => {
                let (p, d) = (self.pt(*p), self.dir(*d));
                let v = self.ent(&format!("VECTOR('',#{d},1.)"));
                self.ent(&format!("LINE('',#{p},#{v})"))
            }
            Curve::Circle { ax, r: rad } => {
                let a = self.ax2(ax);
                self.ent(&format!("CIRCLE('',#{a},{})", r(*rad)))
            }
            Curve::Ellipse { ax, a, b } => {
                let x = self.ax2(ax);
                self.ent(&format!("ELLIPSE('',#{x},{},{})", r(*a), r(*b)))
            }
            Curve::Nurbs(n) => {
                let ps: Vec<usize> = (0..n.pw.len()).map(|i| n.pole(i).0).collect::<Vec<_>>().into_iter().map(|p| self.pt(p)).collect();
                let (ks, ms) = n.kn.distinct();
                let (pl, kl, ml) = (Self::list(&ps), Self::reals(&ks), Self::ints(&ms));
                let deg = n.kn.deg;
                if n.rational {
                    let ws: Vec<f64> = (0..n.pw.len()).map(|i| n.pole(i).1).collect();
                    self.ent(&format!(
                        "(BOUNDED_CURVE()B_SPLINE_CURVE({deg},({pl}),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS(({ml}),({kl}),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))REPRESENTATION_ITEM(''))",
                        Self::reals(&ws)
                    ))
                } else {
                    let closed = if n.periodic { ".T." } else { ".F." };
                    self.ent(&format!("B_SPLINE_CURVE_WITH_KNOTS('',{deg},({pl}),.UNSPECIFIED.,{closed},.F.,({ml}),({kl}),.UNSPECIFIED.)"))
                }
            }
        }
    }
    fn surface(&mut self, f: &Surface) -> usize {
        match f {
            Surface::Plane(a) => {
                let x = self.ax2(a);
                self.ent(&format!("PLANE('',#{x})"))
            }
            Surface::Cyl(a, rad) => {
                let x = self.ax2(a);
                self.ent(&format!("CYLINDRICAL_SURFACE('',#{x},{})", r(*rad)))
            }
            Surface::Cone(a, rad, ang) => {
                // STEP needs a positive semi-angle. Reversing both parameters
                // preserves the surface normal and the 3D trimming curves.
                let x = if *ang < 0. {
                    self.ax2(&Ax::new(a.o, mul(a.z, -1.), Some(a.x)))
                } else {
                    self.ax2(a)
                };
                self.ent(&format!("CONICAL_SURFACE('',#{x},{},{})", r(*rad), r(ang.abs())))
            }
            Surface::Sphere(a, rad) => {
                let x = self.ax2(a);
                self.ent(&format!("SPHERICAL_SURFACE('',#{x},{})", r(*rad)))
            }
            Surface::Torus(a, rr, rad) => {
                let x = self.ax2(a);
                self.ent(&format!("TOROIDAL_SURFACE('',#{x},{},{})", r(*rr), r(*rad)))
            }
            Surface::Extrusion(c, d) => {
                let c = self.curve(c);
                let d = self.dir(*d);
                let v = self.ent(&format!("VECTOR('',#{d},1.)"));
                self.ent(&format!("SURFACE_OF_LINEAR_EXTRUSION('',#{c},#{v})"))
            }
            Surface::Revolution(c, o, a) => {
                let c = self.curve(c);
                let (o, a) = (self.pt(*o), self.dir(*a));
                let ax = self.ent(&format!("AXIS1_PLACEMENT('',#{o},#{a})"));
                self.ent(&format!("SURFACE_OF_REVOLUTION('',#{c},#{ax})"))
            }
            Surface::Nurbs(n) => {
                let (nu, nv) = (n.ku.n(), n.kv.n());
                let mut rows = Vec::with_capacity(nu);
                let mut wrows = Vec::with_capacity(nu);
                for i in 0..nu {
                    let mut row = Vec::with_capacity(nv);
                    let mut wr = Vec::with_capacity(nv);
                    for j in 0..nv {
                        let q = n.pw[i * nv + j];
                        row.push(self.pt([q[0] / q[3], q[1] / q[3], q[2] / q[3]]));
                        wr.push(q[3]);
                    }
                    rows.push(format!("({})", Self::list(&row)));
                    wrows.push(format!("({})", Self::reals(&wr)));
                }
                let (uk, um) = n.ku.distinct();
                let (vk, vm) = n.kv.distinct();
                let (ud, vd) = (n.ku.deg, n.kv.deg);
                let body = format!("{ud},{vd},({}),.UNSPECIFIED.,.F.,.F.,.F.", rows.join(","));
                let kn = format!("({}),({}),({}),({}),.UNSPECIFIED.", Self::ints(&um), Self::ints(&vm), Self::reals(&uk), Self::reals(&vk));
                if n.rational {
                    self.ent(&format!(
                        "(BOUNDED_SURFACE()B_SPLINE_SURFACE({body})B_SPLINE_SURFACE_WITH_KNOTS({kn})GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))REPRESENTATION_ITEM('')SURFACE())",
                        wrows.join(",")
                    ))
                } else {
                    self.ent(&format!("B_SPLINE_SURFACE_WITH_KNOTS('',{body},{kn})"))
                }
            }
        }
    }
}

pub fn export(b: &GBrep) -> String {
    write_file(b, &[])
}

/// Write a separate product for each solid, keeping the solid and face order.
pub fn export_parts(b: &GBrep, parts: &[StepPart]) -> Result<String, String> {
    if parts.len() != b.solids.len() {
        return Err("STEP: expected one product per solid".into());
    }
    Ok(write_file(b, parts))
}

fn write_file(b: &GBrep, parts: &[StepPart]) -> String {
    let forward = b.cones_forward();
    let b = forward.as_ref().unwrap_or(b);
    let mut w = W { s: String::with_capacity(256 * (b.edges.len() + b.faces.len() + b.verts.len()) + 4096), n: 0 };
    w.s.push_str(&format!("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('bzk'),'2;1');\nFILE_NAME('','',(''),(''),{});\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));\nENDSEC;\nDATA;\n", crate::step::SYSTEM));
    let ac = w.ent("APPLICATION_CONTEXT('core data for automotive mechanical design processes')");
    w.ent(&format!("APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#{ac})"));
    let pc = w.ent(&format!("PRODUCT_CONTEXT('',#{ac},'mechanical')"));
    let single = parts.is_empty().then(|| w.product(pc, ac, "part", "part"));
    let lu = w.ent("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    let au = w.ent("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
    let su = w.ent("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
    let unc = w.ent(&format!("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#{lu},'distance_accuracy_value','confusion accuracy')"));
    let ctx = w.ent(&format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{unc}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{lu},#{au},#{su}))REPRESENTATION_CONTEXT('',''))"
    ));
    let vs: Vec<usize> = b.verts.iter().map(|v| v.p).collect::<Vec<_>>().into_iter().map(|p| {
        let q = w.pt(p);
        w.ent(&format!("VERTEX_POINT('',#{q})"))
    }).collect();
    let mut es = vec![0usize; b.edges.len()];
    for (i, e) in b.edges.iter().enumerate() {
        if let Some(c) = &e.curve {
            let c = w.curve(c);
            es[i] = w.ent(&format!("EDGE_CURVE('',#{},#{},#{c},.T.)", vs[e.v0], vs[e.v1]));
        }
    }
    let mut solids = Vec::new();
    for so in &b.solids {
        let mut shells = Vec::new();
        for (index, &si) in so.iter().enumerate() {
            let mut fs = Vec::new();
            for &fi in &b.shells[si] {
                let f = &b.faces[fi];
                // STEP stores an outward closed shell, reversed by its void occurrence.
                let rev = f.rev ^ (index != 0);
                let surf = w.surface(&f.surf);
                let mut bounds = Vec::new();
                for wire in f.wires.iter() {
                    // Loops relative to the face normal.
                    let mut uses: Vec<(usize, bool)> = wire.iter().copied().filter(|u| b.edges[u.0].curve.is_some()).collect();
                    if rev {
                        uses.reverse();
                        for u in uses.iter_mut() {
                            u.1 = !u.1;
                        }
                    }
                    if uses.is_empty() {
                        continue;
                    }
                    let oes: Vec<usize> = uses.iter().map(|&(e, fw)| w.ent(&format!("ORIENTED_EDGE('',*,*,#{},{})", es[e], if fw { ".T." } else { ".F." }))).collect();
                    let l = w.ent(&format!("EDGE_LOOP('',({}))", W::list(&oes)));
                    bounds.push(w.ent(&format!("FACE_BOUND('',#{l},.T.)")));
                }
                fs.push(w.ent(&format!("ADVANCED_FACE('',({}),#{surf},{})", W::list(&bounds), if rev { ".F." } else { ".T." })));
            }
            shells.push(w.ent(&format!("CLOSED_SHELL('',({}))", W::list(&fs))));
        }
        if shells.len() == 1 {
            solids.push(w.ent(&format!("MANIFOLD_SOLID_BREP('',#{})", shells[0])));
        } else {
            let voids: Vec<_> = shells[1..].iter()
                .map(|si| w.ent(&format!("ORIENTED_CLOSED_SHELL('',*,#{si},.F.)")))
                .collect();
            solids.push(w.ent(&format!("BREP_WITH_VOIDS('',#{},({}))", shells[0], W::list(&voids))));
        }
    }
    let o = w.pt([0.0; 3]);
    let (z, x) = (w.dir([0.0, 0.0, 1.0]), w.dir([1.0, 0.0, 0.0]));
    let a = w.ent(&format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"));
    if let Some(pds) = single {
        solids.push(a);
        w.representation(pds, &solids, ctx);
    } else {
        let mut styles = Vec::new();
        for (i, (&solid, part)) in solids.iter().zip(parts).enumerate() {
            // The name is the product's number too, unless another product has it.
            let taken = part.name.is_empty() || parts[..i].iter().any(|p| p.name == part.name);
            let id = if taken { format!("part-{}", i + 1) } else { part.name.clone() };
            let pds = w.product(pc, ac, &id, &part.name);
            w.representation(pds, &[solid, a], ctx);
            if let Some(rgb) = part.colour {
                styles.push(w.style(solid, rgb));
            }
        }
        if !styles.is_empty() {
            w.ent(&format!("MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({}),#{ctx})", W::list(&styles)));
        }
    }
    w.s.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    w.s
}
