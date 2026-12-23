//! Other valid ways of writing the same geometry in STEP: entities and forms the corpus happens
//! not to hold, each on a small part with a known volume.

use bzk::{gbrep::GBrep, gmass::volume, stepin, stepout, tess::Mesh};
use std::f64::consts::{PI, TAU};

#[derive(Default)]
struct Step {
    text: String,
    n: usize,
}

type P = [f64; 3];

impl Step {
    fn put(&mut self, record: &str) -> usize {
        self.n += 1;
        self.text += &format!("#{}={record};\n", self.n);
        self.n
    }
    fn point(&mut self, p: P) -> usize { self.put(&format!("CARTESIAN_POINT('',({:?},{:?},{:?}))", p[0], p[1], p[2])) }
    fn dir(&mut self, p: P) -> usize { self.put(&format!("DIRECTION('',({:?},{:?},{:?}))", p[0], p[1], p[2])) }
    fn vector(&mut self, p: P) -> usize {
        let d = self.dir(p);
        self.put(&format!("VECTOR('',#{d},1.)"))
    }
    fn axes(&mut self, o: P, z: P, x: P) -> usize {
        let (o, z, x) = (self.point(o), self.dir(z), self.dir(x));
        self.put(&format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn plane(&mut self, o: P, z: P, x: P) -> usize {
        let a = self.axes(o, z, x);
        self.put(&format!("PLANE('',#{a})"))
    }
    fn circle(&mut self, o: P, z: P, x: P, r: f64) -> usize {
        let a = self.axes(o, z, x);
        self.put(&format!("CIRCLE('',#{a},{r:?})"))
    }
    fn vertex(&mut self, p: P) -> usize {
        let p = self.point(p);
        self.put(&format!("VERTEX_POINT('',#{p})"))
    }
    fn edge(&mut self, a: usize, b: usize, curve: usize) -> usize { self.put(&format!("EDGE_CURVE('',#{a},#{b},#{curve},.T.)")) }
    fn line(&mut self, a: (usize, P), b: (usize, P)) -> usize {
        let d = [0, 1, 2].map(|i| b.1[i] - a.1[i]);
        let l = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        let (o, v) = (self.point(a.1), self.vector(d.map(|x| x / l)));
        let c = self.put(&format!("LINE('',#{o},#{v})"));
        self.edge(a.0, b.0, c)
    }
    fn wire(&mut self, uses: &[(usize, bool)]) -> usize {
        let ids: Vec<String> = uses.iter().map(|&(e, fw)| format!("#{}", self.put(&format!("ORIENTED_EDGE('',*,*,#{e},.{}.)", if fw { 'T' } else { 'F' })))).collect();
        let l = self.put(&format!("EDGE_LOOP('',({}))", ids.join(",")));
        self.put(&format!("FACE_BOUND('',#{l},.T.)"))
    }
    fn face(&mut self, surface: usize, same: bool, bounds: &[usize]) -> usize {
        let b: Vec<String> = bounds.iter().map(|b| format!("#{b}")).collect();
        self.put(&format!("ADVANCED_FACE('',({}),#{surface},.{}.)", b.join(","), if same { 'T' } else { 'F' }))
    }
    fn solid(&mut self, faces: &[usize]) -> String {
        let f: Vec<String> = faces.iter().map(|b| format!("#{b}")).collect();
        let s = self.put(&format!("CLOSED_SHELL('',({}))", f.join(",")));
        self.put(&format!("MANIFOLD_SOLID_BREP('',#{s})"));
        self.file()
    }
    /// Lengths in millimetres, angles in radians.
    fn file(&self) -> String {
        let n = self.n;
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('DATA; in a header'),'2;1');\nENDSEC;\nDATA;\n{}#{}=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n#{}=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n#{}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#{},#{}))REPRESENTATION_CONTEXT('',''));\n#{}=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{n}),#{});\nENDSEC;\nEND-ISO-10303-21;\n",
            self.text, n + 1, n + 2, n + 3, n + 1, n + 2, n + 4, n + 3
        )
    }
}

/// The volume of a mesh, every edge of which two triangles share in opposite directions.
fn mesh_volume(m: &Mesh) -> f64 {
    let mut sides = std::collections::HashSet::new();
    let key = |i: u32| m.pos[i as usize].map(|x| ((x + 0.0) as f32).to_bits());
    let mut v = 0.;
    for t in m.idx.chunks(3) {
        for k in 0..3 {
            assert!(sides.insert((key(t[k]), key(t[(k + 1) % 3]))), "a mesh edge used twice");
        }
        let [a, b, c] = [0, 1, 2].map(|k| m.pos[t[k] as usize]);
        v += a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
    }
    assert!(sides.iter().all(|&(a, b)| sides.contains(&(b, a))), "open mesh");
    v / 6.
}

/// Imports, checks the volume, and the same again after a round trip.
fn check(src: &str, want: f64) -> GBrep {
    let g = stepin::import(src.as_bytes()).unwrap();
    near(&g, want);
    let m = bzk::tess::tessellate(&g, 0.01, 0.2).unwrap();
    let mv = mesh_volume(&m);
    assert!((mv - want).abs() < 0.02 * want, "mesh volume {mv}, not {want}");
    let again = stepin::import(stepout::export(&g).as_bytes()).unwrap();
    near(&again, want);
    g
}

/// The volume in closed form, or of a fine mesh where a face has none.
fn near(g: &GBrep, want: f64) {
    let (v, tol) = match volume(g) {
        Some(v) => (v, 1e-7),
        None => (mesh_volume(&bzk::tess::tessellate(g, 1e-4, 0.02).unwrap()), 2e-4),
    };
    assert!((v - want).abs() < tol * want, "volume {v}, not {want}");
}

const X: P = [1., 0., 0.];
const Z: P = [0., 0., 1.];
const DOWN: P = [0., 0., -1.];

/// The region between a curve from a to b (records made by `curve` at a height) and its chord,
/// extruded by h along z. The curve runs with the region on its left.
fn segment(a: [f64; 2], b: [f64; 2], h: f64, curve: &dyn Fn(&mut Step, f64) -> usize, wall: &dyn Fn(&mut Step, usize) -> usize) -> String {
    let mut s = Step::default();
    let at = |p: [f64; 2], z: f64| [p[0], p[1], z];
    let [a0, b0, a1, b1] = [at(a, 0.), at(b, 0.), at(a, h), at(b, h)].map(|p| (s.vertex(p), p));
    let (c0, c1) = (curve(&mut s, 0.), curve(&mut s, h));
    let (e0, e1) = (s.edge(a0.0, b0.0, c0), s.edge(a1.0, b1.0, c1));
    let (l0, l1, ua, ub) = (s.line(b0, a0), s.line(b1, a1), s.line(a0, a1), s.line(b0, b1));
    let chord = [a[0] - b[0], a[1] - b[1]];
    let (w0, w1) = (s.wire(&[(l0, false), (e0, false)]), s.wire(&[(e1, true), (l1, true)]));
    let (p0, p1) = (s.plane(a0.1, DOWN, X), s.plane(a1.1, Z, X));
    let (f0, f1) = (s.face(p0, true, &[w0]), s.face(p1, true, &[w1]));
    let ws = s.wire(&[(l0, true), (ua, true), (l1, false), (ub, false)]);
    let l = chord[0].hypot(chord[1]);
    let ps = s.plane(a0.1, [chord[1] / l, -chord[0] / l, 0.], Z);
    let fs = s.face(ps, true, &[ws]);
    let wc = s.wire(&[(e0, true), (ub, true), (e1, false), (ua, false)]);
    let base = curve(&mut s, 0.);
    let sc = wall(&mut s, base);
    let fc = s.face(sc, true, &[wc]);
    s.solid(&[f0, f1, fs, fc])
}

fn extrusion(s: &mut Step, base: usize) -> usize {
    let v = s.vector(Z);
    s.put(&format!("SURFACE_OF_LINEAR_EXTRUSION('',#{base},#{v})"))
}

#[test]
fn walls_on_a_parabola_and_a_hyperbola() {
    // x = y^2 / 4 f from y = -2 f to 4 f, the region towards +x.
    let f = 1.5;
    let curve = |s: &mut Step, z: f64| {
        let a = s.axes([0., 0., z], DOWN, X);
        s.put(&format!("PARABOLA('',#{a},{f:?})"))
    };
    let y = |t: f64| [f * t * t, -2. * f * t];
    let src = segment(y(-2.), y(1.), 3., &curve, &extrusion);
    // The area cut off a parabola by a chord: f^2 (t1 - t0)^3 / 3.
    check(&src, f * f * 27. / 3. * 3.);
    let (a, b) = (2.0, 1.0);
    let curve = |s: &mut Step, z: f64| {
        let ax = s.axes([0., 0., z], DOWN, X);
        s.put(&format!("HYPERBOLA('',#{ax},{a:?},{b:?})"))
    };
    let p = |t: f64| [a * t.cosh(), -b * t.sinh()];
    let src = segment(p(-1.), p(1.5), 3., &curve, &extrusion);
    // Triangle from the centre less the sector a b (t1 - t0) / 2.
    let area = 0.5 * a * b * (2.5f64.sinh() - 2.5);
    check(&src, area * 3.);
}

#[test]
fn splines_without_knots_and_swept_backwards() {
    // The parabola above as a Bezier curve, a uniform one, one with the knots said twice, and the
    // wall swept from a trimmed curve that runs the other way.
    let net = [[0., 0.], [2., -3.], [8., 0.]];
    let quad = |s: &mut Step, z: f64, form: &str| {
        let ids: Vec<String> = net.iter().map(|p| format!("#{}", s.point([p[0], p[1], z]))).collect();
        s.put(&form.replace("NET", &ids.join(",")))
    };
    // Between a quadratic and its chord lies a third of the triangle of its poles.
    let area = 2. / 3. * 0.5 * 8. * 3.;
    for form in [
        "B_SPLINE_CURVE_WITH_KNOTS('',2,(NET),.U.,.F.,.F.,(3,3),(0.,1.),.U.)",
        "BEZIER_CURVE('',2,(NET),.U.,.F.,.F.)",
        "QUASI_UNIFORM_CURVE('',2,(NET),.U.,.F.,.F.)",
        "(BEZIER_CURVE()BOUNDED_CURVE()B_SPLINE_CURVE(2,(NET),.U.,.F.,.F.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,1.,1.))REPRESENTATION_ITEM(''))",
        "B_SPLINE_CURVE_WITH_KNOTS('',2,(NET),.U.,.F.,.F.,(1,2,2,1),(0.,0.,1.,1.),.U.)",
    ] {
        let curve = |s: &mut Step, z: f64| quad(s, z, form);
        check(&segment(net[0], net[2], 2., &curve, &extrusion), area * 2.);
        // Backwards along the sweep: the normal turns over with it.
        let src = segment(net[0], net[2], 2., &curve, &|s, base| {
            let t = s.put(&format!("TRIMMED_CURVE('',#{base},(PARAMETER_VALUE(1.)),(PARAMETER_VALUE(0.)),.F.,.PARAMETER.)"));
            let v = s.vector(DOWN);
            s.put(&format!("SURFACE_OF_LINEAR_EXTRUSION('',#{t},#{v})"))
        });
        check(&src, area * 2.);
        // A window of the sweep read with one parameter reversed, and that turned over again.
        let src = segment(net[0], net[2], 2., &curve, &|s, base| {
            let w = extrusion(s, base);
            let r = s.put(&format!("RECTANGULAR_TRIMMED_SURFACE('',#{w},1.,0.,0.,2.,.F.,.T.)"));
            s.put(&format!("RECTANGULAR_TRIMMED_SURFACE('',#{r},0.,1.,2.,0.,.T.,.F.)"))
        });
        check(&src, area * 2.);
    }
    // Uniform knots leave the curve inside its net: from the middle of the first leg to that of
    // the last one.
    let curve = |s: &mut Step, z: f64| quad(s, z, "UNIFORM_CURVE('',2,(NET),.U.,.F.,.F.)");
    let ends = [[1., -1.5], [5., -1.5]];
    check(&segment(ends[0], ends[1], 2., &curve, &extrusion), 2. / 3. * 0.5 * 4. * 1.5 * 2.);
}

#[test]
fn several_data_sections() {
    let curve = |s: &mut Step, z: f64| {
        let c = s.point([0., 0., z]);
        let (z, x) = (s.dir(Z), s.dir(X));
        let a = s.put(&format!("AXIS2_PLACEMENT_3D('',#{c},#{z},#{x})"));
        s.put(&format!("CIRCLE('',#{a},1.)"))
    };
    let src = segment([-1., 0.], [1., 0.], 2., &curve, &extrusion);
    // Split after some entity, with a named section and a comment between.
    let at = src.find("#40=").unwrap();
    let src = format!("{}ENDSEC;\n/* DATA; */\nDATA('second',('CONFIG_CONTROL_DESIGN'));\n{}", &src[..at], &src[at..]);
    check(&src, PI);
}

#[test]
fn polygonal_faces() {
    let mut s = Step::default();
    let p = [[0., 0., 0.], [3., 0., 0.], [0., 4., 0.], [0., 0., 5.]].map(|p| s.point(p));
    // One corner is written twice, as separate points.
    let again = s.point([-0., 0., 5.]);
    let mut faces = Vec::new();
    for (i, l) in [[p[0], p[2], p[1]], [p[0], p[1], p[3]], [p[1], p[2], p[3]], [p[2], p[0], again]].iter().enumerate() {
        let poly = s.put(&format!("POLY_LOOP('',(#{},#{},#{}))", l[0], l[1], l[2]));
        let b = s.put(&format!("FACE_OUTER_BOUND('',#{poly},.T.)"));
        faces.push(if i == 0 {
            let pl = s.plane([0., 0., 0.], DOWN, X);
            s.put(&format!("FACE_SURFACE('',(#{b}),#{pl},.T.)"))
        } else {
            s.put(&format!("FACE('',(#{b}))"))
        });
    }
    let f: Vec<String> = faces.iter().map(|b| format!("#{b}")).collect();
    let shell = s.put(&format!("CLOSED_SHELL('',({}))", f.join(",")));
    s.put(&format!("FACETED_BREP('',#{shell})"));
    check(&s.file(), 10.);
}

#[test]
fn a_whole_sphere_and_torus_bounded_by_a_point() {
    for torus in [false, true] {
        let mut s = Step::default();
        let a = s.axes([1., 2., 3.], X, Z);
        let (at, surf, want) = if torus {
            ([1., 2., 9.], s.put(&format!("TOROIDAL_SURFACE('',#{a},5.,1.)")), 2. * PI * PI * 5.)
        } else {
            ([4., 2., 3.], s.put(&format!("SPHERICAL_SURFACE('',#{a},3.)")), 36. * PI)
        };
        let v = s.vertex(at);
        let l = s.put(&format!("VERTEX_LOOP('',#{v})"));
        let b = s.put(&format!("FACE_BOUND('',#{l},.T.)"));
        let f = s.face(surf, true, &[b]);
        check(&s.solid(&[f]), want);
    }
}

/// A ball of radius r with a bore of radius a along `bore`; the ball's axis is z.
fn bored(bore: P, across: P, r: f64, a: f64) -> String {
    let mut s = Step::default();
    let h = (r * r - a * a).sqrt();
    let at = |t: f64, x: f64| [0, 1, 2].map(|i| bore[i] * t + across[i] * x);
    let ends = [h, -h].map(|t| {
        let v = s.vertex(at(t, a));
        let c = s.circle(at(t, 0.), bore, across, a);
        s.edge(v, v, c)
    });
    let ax = s.axes([0.; 3], Z, X);
    let ball = s.put(&format!("SPHERICAL_SURFACE('',#{ax},{r:?})"));
    let ax = s.axes([0.; 3], bore, across);
    let tube = s.put(&format!("CYLINDRICAL_SURFACE('',#{ax},{a:?})"));
    let (b0, b1) = (s.wire(&[(ends[0], false)]), s.wire(&[(ends[1], true)]));
    let (t0, t1) = (s.wire(&[(ends[0], true)]), s.wire(&[(ends[1], false)]));
    let fb = s.face(ball, true, &[b0, b1]);
    let ft = s.face(tube, false, &[t0, t1]);
    s.solid(&[fb, ft])
}

#[test]
fn a_bored_ball_whatever_its_axis() {
    // What is left of a ball after a bore depends on the length of the bore only.
    let want = 4. / 3. * PI * (9f64 - 1.).powf(1.5);
    check(&bored(Z, X, 3., 1.), want);
    // Across the axis both poles lie in the face, and no loop winds round it.
    check(&bored(X, [0., 1., 0.], 3., 1.), want);
    let c = 0.6;
    check(&bored([0.8, 0., c], [0., 1., 0.], 3., 1.), want);
}

#[test]
fn a_torus_reaching_over_its_axis() {
    // The outer sheet of a tube of radius 2 whose centre runs at 1: an apple.
    let (rr, r) = (1.0f64, 2.0f64);
    let h = (r * r - rr * rr).sqrt();
    let mut s = Step::default();
    let a = s.axes([0.; 3], Z, X);
    let surf = s.put(&format!("DEGENERATE_TOROIDAL_SURFACE('',#{a},{rr:?},{r:?},.T.)"));
    // Cut in half by the plane z = 0, where the sheet is widest.
    let v = s.vertex([3., 0., 0.]);
    let c = s.circle([0.; 3], Z, X, 3.);
    let e = s.edge(v, v, c);
    let (up, low) = (s.wire(&[(e, true)]), s.wire(&[(e, false)]));
    let p = s.plane([0.; 3], DOWN, X);
    let faces = [s.face(surf, true, &[up]), s.face(p, true, &[low])];
    let src = s.solid(&faces);
    // Discs of radius rr + q below the dimple, rings between rr - q and rr + q above it.
    let q = |z: f64| (r * r - z * z).max(0.).sqrt();
    let prim = |z: f64| 0.5 * (z * q(z) + r * r * (z / r).min(1.).asin());
    let cube = |z: f64| r * r * z - z * z * z / 3.;
    let disc = PI * (rr * rr * h + 2. * rr * prim(h) + cube(h));
    let ring = 4. * PI * rr * (prim(r) - prim(h));
    check(&src, disc + ring);
}

/// A drop: a closed spline with a corner where its ends meet, extruded.
#[test]
fn a_closed_spline_with_a_corner_swept_round() {
    let net = [[0., 0.], [6., -4.], [6., 4.], [0., 0.]];
    for turned in [false, true] {
        let mut s = Step::default();
        let mut rims = Vec::new();
        for z in [0., 2.] {
            let ids: Vec<String> = net.iter().map(|p| format!("#{}", s.point([p[0], p[1], z]))).collect();
            let c = s.put(&format!("B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.U.,.T.,.F.,(4,4),(0.,1.),.U.)", ids.join(",")));
            let v = s.vertex([0., 0., z]);
            rims.push((s.edge(v, v, c), c, (v, [0., 0., z])));
        }
        let wall = extrusion(&mut s, rims[0].1);
        // With its seam written out, or as a band between two loops.
        let bounds = if turned {
            let seam = s.line(rims[0].2, rims[1].2);
            vec![s.wire(&[(rims[0].0, true), (seam, true), (rims[1].0, false), (seam, false)])]
        } else {
            vec![s.wire(&[(rims[0].0, true)]), s.wire(&[(rims[1].0, false)])]
        };
        let fw = s.face(wall, true, &bounds);
        let (w0, w1) = (s.wire(&[(rims[0].0, false)]), s.wire(&[(rims[1].0, true)]));
        let (p0, p1) = (s.plane([0.; 3], DOWN, X), s.plane([0., 0., 2.], Z, X));
        let faces = [s.face(p0, true, &[w0]), s.face(p1, true, &[w1]), fw];
        // Area of the loop: the integral of x dy, 3/20 of the sum of the poles' cross products.
        let cr = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
        let area = 0.5 * (cr(net[0], net[1]) * 0.6 + cr(net[0], net[2]) * 0.3 + cr(net[1], net[2]) * 0.3 + cr(net[0], net[3]) * 0.1 + cr(net[1], net[3]) * 0.3 + cr(net[2], net[3]) * 0.6);
        let src = s.solid(&faces);
        check(&src, area * 2.);
    }
}

/// A round boss whose circle touches the edge of the block's side in a vertex of its own.
#[test]
fn a_seam_keeps_to_the_only_vertex_of_a_rim() {
    let mut s = Step::default();
    let p: Vec<(usize, P)> = [[0., 0., 0.], [4., 0., 0.], [4., 0., 4.], [2., 0., 4.], [0., 0., 4.], [0., 3., 0.], [4., 3., 0.], [4., 3., 4.], [0., 3., 4.]]
        .into_iter().map(|p| (s.vertex(p), p)).collect();
    let pairs = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 6), (6, 7), (7, 8), (8, 5), (0, 5), (1, 6), (2, 7), (4, 8)];
    let e: Vec<usize> = pairs.iter().map(|&(a, b)| s.line(p[a], p[b])).collect();
    // The boss: radius 1 about (2, 3) in the front, reaching to y = -1.
    let far = s.vertex([3., -1., 3.]);
    let (c0, c1) = (s.circle([2., 0., 3.], [0., -1., 0.], X, 1.), s.circle([2., -1., 3.], [0., -1., 0.], X, 1.));
    let (r0, r1) = (s.edge(p[3].0, p[3].0, c0), s.edge(far, far, c1));
    let mut faces = Vec::new();
    // The front and the circle in it are one loop.
    let front = s.wire(&[(e[0], true), (e[1], true), (e[2], true), (r0, false), (e[3], true), (e[4], true)]);
    let y = [0., 1., 0.];
    let my = [0., -1., 0.];
    for (o, z, w) in [
        ([0.; 3], my, front),
        ([0., 3., 0.], y, s.wire(&[(e[5], false), (e[8], false), (e[7], false), (e[6], false)])),
        ([0.; 3], DOWN, s.wire(&[(e[0], false), (e[9], true), (e[5], true), (e[10], false)])),
        ([0., 0., 4.], Z, s.wire(&[(e[3], false), (e[2], false), (e[11], true), (e[7], true), (e[12], false)])),
        ([4., 0., 0.], X, s.wire(&[(e[1], false), (e[10], true), (e[6], true), (e[11], false)])),
        ([0.; 3], [-1., 0., 0.], s.wire(&[(e[4], false), (e[12], true), (e[8], true), (e[9], false)])),
        ([0., -1., 0.], my, s.wire(&[(r1, true)])),
    ] {
        let pl = s.plane(o, z, if z[0].abs() > 0.5 { y } else { X });
        faces.push(s.face(pl, true, &[w]));
    }
    let ax = s.axes([2., 0., 3.], my, X);
    let cyl = s.put(&format!("CYLINDRICAL_SURFACE('',#{ax},1.)"));
    let (b0, b1) = (s.wire(&[(r0, true)]), s.wire(&[(r1, false)]));
    faces.push(s.face(cyl, true, &[b0, b1]));
    let g = check(&s.solid(&faces), 48. + PI);
    let rims = g.edges.iter().filter(|e| matches!(e.curve, Some(bzk::geom::Curve::Circle { .. })));
    assert!(rims.into_iter().all(|e| (e.t1 - e.t0 - TAU).abs() < 1e-9), "a rim was cut");
}
