//! IGES files written by hand: loose trimmed surfaces in several forms and B-rep solids come in
//! as closed solids of the right volume; what does not close is refused.

use bzk::{gbrep::GBrep, gmass::volume, stepin};
use std::f64::consts::PI;

type P = [f64; 3];

struct Iges {
    dirs: String,
    params: String,
    lines: usize,
    n: usize,
    unit: &'static str,
}

impl Iges {
    fn new(unit: &'static str) -> Self { Iges { dirs: String::new(), params: String::new(), lines: 0, n: 0, unit } }

    /// Writes an entity; its number is that of its first directory line.
    fn put(&mut self, kind: u32, form: i32, part: bool, place: usize, args: &str) -> usize {
        let id = 2 * self.n + 1;
        self.n += 1;
        let text = format!("{kind},{args};");
        let first = self.lines + 1;
        // Broken only after a comma, as the format asks for numbers.
        let mut line = String::new();
        let mut rows = Vec::new();
        for item in text.split_inclusive(',') {
            if line.len() + item.len() > 64 {
                rows.push(std::mem::take(&mut line));
            }
            line += item;
        }
        rows.push(line);
        for r in &rows {
            self.lines += 1;
            self.params += &format!("{r:<64}{id:>8}P{:>7}\n", self.lines);
        }
        let status = if part { "00010000" } else { "00000000" };
        self.dirs += &format!("{kind:>8}{first:>8}{:>8}{:>8}{:>8}{:>8}{place:>8}{:>8}{status}D{id:>7}\n", 0, 0, 0, 0, 0);
        self.dirs += &format!("{kind:>8}{:>8}{:>8}{:>8}{form:>8}{:>24}{:>8}D{:>7}\n", 0, 0, rows.len(), "", 0, id + 1);
        id
    }

    fn text(&self) -> Vec<u8> {
        let global = format!("1H,,1H;,4Hpart,8Hpart.igs,3Hbzk,3H1.0,32,38,6,308,15,4Hpart,1.,{},1,0.1,15H20260101.000000,1.E-5,100.,,,11,0,,;", self.unit);
        let mut out = format!("{:<72}S      1\n", "made by hand");
        let g: Vec<char> = global.chars().collect();
        for (i, l) in g.chunks(72).enumerate() {
            out += &format!("{:<72}G{:>7}\n", l.iter().collect::<String>(), i + 1);
        }
        out += &self.dirs;
        out += &self.params;
        out += &format!("{:<72}T      1\n", "S      1");
        out.into_bytes()
    }

    fn line(&mut self, a: P, b: P) -> usize { self.put(110, 0, true, 0, &format!("{:?},{:?},{:?},{:?},{:?},{:?}", a[0], a[1], a[2], b[0], b[1], b[2])) }

    /// Closed polygon as a composite of lines.
    fn polygon(&mut self, ps: &[P]) -> usize {
        let ids: Vec<usize> = (0..ps.len()).map(|i| self.line(ps[i], ps[(i + 1) % ps.len()])).collect();
        self.chain(&ids)
    }

    fn chain(&mut self, ids: &[usize]) -> usize {
        let l: Vec<String> = ids.iter().map(usize::to_string).collect();
        self.put(102, 0, true, 0, &format!("{},{}", ids.len(), l.join(",")))
    }

    /// The circle about the z axis at a height, counter-clockwise, as one arc.
    fn circle(&mut self, r: f64, z: f64) -> usize { self.put(100, 0, true, 0, &format!("{z:?},0.,0.,{r:?},0.,{r:?},0.")) }

    /// A surface trimmed by curves in space; the first bounds it.
    fn trimmed(&mut self, surface: usize, loops: &[usize]) -> usize {
        let ids: Vec<String> = loops.iter().map(|c| self.put(142, 0, true, 0, &format!("1,{surface},0,{c},2")).to_string()).collect();
        self.put(144, 0, false, 0, &format!("{surface},1,{},{}", loops.len() - 1, ids.join(",")))
    }

    fn plane(&mut self, n: P, d: f64) -> usize { self.put(108, 0, true, 0, &format!("{:?},{:?},{:?},{d:?},0,0.,0.,0.,0.", n[0], n[1], n[2])) }

    /// The six sides of a block as trimmed planes, with loops running either way.
    fn block(&mut self, o: P, l: P) {
        for axis in 0..3 {
            for side in [0.0, 1.0] {
                let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
                let ps: Vec<P> = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]].iter().map(|q| {
                    let mut p = o;
                    p[axis] += side * l[axis];
                    p[u] += q[0] * l[u];
                    p[v] += q[1] * l[v];
                    p
                }).collect();
                let mut n = [0.; 3];
                n[axis] = 1.;
                let s = self.plane(n, o[axis] + side * l[axis]);
                let c = self.polygon(&ps);
                self.trimmed(s, &[c]);
            }
        }
    }
}

fn check(f: &Iges, want: f64, faces: usize, solids: usize) -> GBrep {
    let g = stepin::import_iges(&f.text()).unwrap();
    let v = volume(&g).unwrap();
    assert!((v - want).abs() < 1e-7 * want, "volume {v}, not {want}");
    assert_eq!((g.faces.len(), g.solids.len()), (faces, solids));
    // The same solid can leave and come back as STEP.
    let again = stepin::import(bzk::stepout::export(&g).as_bytes()).unwrap();
    assert!((volume(&again).unwrap() - want).abs() < 1e-7 * want);
    bzk::tess::tessellate(&g, 0.01, 0.2).unwrap();
    g
}

#[test]
fn a_block_in_inches_moved_and_mirrored() {
    for (m, inch) in [("0.,-1.,0.,5.,1.,0.,0.,6.,0.,0.,1.,7.", false), ("0.,-1.,0.,5.,1.,0.,0.,6.,0.,0.,-1.,7.", true)] {
        let mut f = Iges::new(if inch { "1,4HINCH" } else { "2,2HMM" });
        let place = f.put(124, 0, true, 0, m);
        let k = if inch { 25.4f64.powi(3) } else { 1.0 };
        // Placed surface by surface: the lines, the planes, as the format has it.
        let sides = [([0., 0., 1.], 0., [[0., 0., 0.], [2., 0., 0.], [2., 3., 0.], [0., 3., 0.]]), ([0., 0., 1.], 4., [[0., 0., 4.], [2., 0., 4.], [2., 3., 4.], [0., 3., 4.]]),
            ([0., 1., 0.], 0., [[0., 0., 0.], [2., 0., 0.], [2., 0., 4.], [0., 0., 4.]]), ([0., 1., 0.], 3., [[0., 3., 0.], [2., 3., 0.], [2., 3., 4.], [0., 3., 4.]]),
            ([1., 0., 0.], 0., [[0., 0., 0.], [0., 3., 0.], [0., 3., 4.], [0., 0., 4.]]), ([1., 0., 0.], 2., [[2., 0., 0.], [2., 3., 0.], [2., 3., 4.], [2., 0., 4.]])];
        for (n, d, ps) in sides {
            let s = f.put(108, 0, true, place, &format!("{:?},{:?},{:?},{d:?},0,0.,0.,0.,0.", n[0], n[1], n[2]));
            let ls: Vec<usize> = (0..4).map(|i| f.line(ps[i], ps[(i + 1) % 4])).collect();
            let c = f.put(102, 0, true, place, &format!("4,{},{},{},{}", ls[0], ls[1], ls[2], ls[3]));
            f.trimmed(s, &[c]);
        }
        check(&f, 24. * k, 6, 1);
    }
}

#[test]
fn a_block_with_a_cavity_and_one_beside() {
    let mut f = Iges::new("2,2HMM");
    f.block([1., 1., 1.], [1., 2., 1.]);
    f.block([0., 0., 0.], [4., 4., 3.]);
    f.block([10., 0., 0.], [1., 1., 1.]);
    let g = check(&f, 48. - 2. + 1., 18, 2);
    assert!(g.solids.iter().any(|s| s.len() == 2));
}

#[test]
fn what_stays_open_is_refused() {
    let mut f = Iges::new("2,2HMM");
    f.block([0.; 3], [1.; 3]);
    let s = f.plane([0., 0., 1.], 5.);
    let c = f.polygon(&[[0., 0., 5.], [1., 0., 5.], [0., 1., 5.]]);
    f.trimmed(s, &[c]);
    assert!(stepin::import_iges(&f.text()).unwrap_err().contains("do not close"));
}

/// A tube about z from trimmed surfaces: the walls made by `wall` at a radius.
fn tube(wall: &dyn Fn(&mut Iges, f64) -> usize) -> Iges {
    let mut f = Iges::new("2,2HMM");
    for z in [0., 5.] {
        let s = f.plane([0., 0., 1.], z);
        let (a, b) = (f.circle(2., z), f.circle(1., z));
        f.trimmed(s, &[a, b]);
    }
    for r in [1., 2.] {
        let s = wall(&mut f, r);
        // Round the bottom, up the seam, back round the top and down.
        let (a, b, up) = (f.circle(r, 0.), f.circle(r, 5.), f.line([r, 0., 0.], [r, 0., 5.]));
        let c = f.chain(&[a, up, b, up]);
        f.trimmed(s, &[c]);
    }
    f
}

#[test]
fn a_tube_of_turned_swept_ruled_and_plain_walls() {
    let want = 15. * PI;
    let g = check(&tube(&|f, r| {
        let (ax, g) = (f.line([0., 0., -1.], [0., 0., 1.]), f.line([r, 0., 0.], [r, 0., 5.]));
        f.put(120, 0, true, 0, &format!("{ax},{g},0.,{:?}", 2. * PI))
    }), want, 4, 1);
    // What is a cylinder in truth is one.
    assert!(g.faces.iter().all(|f| matches!(f.surf, bzk::geom::Surface::Plane(_) | bzk::geom::Surface::Cyl(..))));
    check(&tube(&|f, r| {
        let c = f.circle(r, 0.);
        f.put(122, 0, true, 0, &format!("{c},{r:?},0.,5."))
    }), want, 4, 1);
    check(&tube(&|f, r| {
        let (a, b) = (f.circle(r, 0.), f.circle(r, 5.));
        f.put(118, 0, true, 0, &format!("{a},{b},0,0"))
    }), want, 4, 1);
    check(&tube(&|f, r| {
        let (o, d) = (f.put(116, 0, true, 0, "0.,0.,1.,0"), f.put(123, 0, true, 0, "0.,0.,3."));
        f.put(192, 0, true, 0, &format!("{o},{d},{r:?}"))
    }), want, 4, 1);
}

#[test]
fn untrimmed_surfaces_and_boundaries_in_parameters() {
    // A cylinder's wall given only by its natural bounds, a floor by a curve in the parameters of
    // a bilinear spline surface, a lid by its curve in space.
    let mut f = Iges::new("2,2HMM");
    let c = f.circle(1., 0.);
    f.put(122, 0, false, 0, &format!("{c},1.,0.,2."));
    // z = 0 over [-2, 2]^2, the parameters from 0 to 1.
    let s = f.put(128, 0, true, 0, "1,1,1,1,0,0,1,0,0,0.,0.,1.,1.,0.,0.,1.,1.,1.,1.,1.,1.,-2.,-2.,0.,2.,-2.,0.,-2.,2.,0.,2.,2.,0.,0.,1.,0.,1.");
    let b = f.put(100, 0, true, 0, "0.,0.5,0.5,0.75,0.5,0.75,0.5");
    let on = f.put(142, 0, true, 0, &format!("1,{s},{b},0,1"));
    f.put(144, 0, false, 0, &format!("{s},1,0,{on}"));
    let p = f.plane([0., 0., 1.], 2.);
    let lid = f.circle(1., 2.);
    f.trimmed(p, &[lid]);
    check(&f, 2. * PI, 3, 1);
}

/// A tent whose roof runs along a parabola, as a parametric spline (112), as a conic (104) and as
/// a rational spline (126), with bounded surfaces (143).
#[test]
fn walls_along_splines_and_conics() {
    // y = 4 - x^2 for x from -2 to 2, extruded by 3 along z.
    for form in 0..3 {
        let mut f = Iges::new("2,2HMM");
        let curve = |f: &mut Iges, z: f64| match form {
            0 => {
                // Two pieces: x = -2 + s, x = s.
                let seg = |x0: f64| format!("{x0:?},1.,0.,0.,{:?},{:?},-1.,0.,{z:?},0.,0.,0.", 4. - x0 * x0, -2. * x0);
                f.put(112, 0, true, 0, &format!("3,1,3,2,0.,2.,4.,{},{},{}", seg(-2.), seg(0.), seg(2.)))
            }
            // x^2 + y - 4 = 0
            1 => f.put(104, 3, true, 0, &format!("1.,0.,0.,0.,1.,-4.,{z:?},-2.,0.,2.,0.")),
            _ => f.put(126, 0, true, 0, &format!("2,2,0,0,1,0,0.,0.,0.,1.,1.,1.,1.,1.,1.,-2.,0.,{z:?},0.,8.,{z:?},2.,0.,{z:?},0.,1.,0.,0.,1.")),
        };
        let bound = |f: &mut Iges, s: usize, cs: &[usize]| {
            // Senses are given; the first curve is run backwards with all others accordingly.
            let l: Vec<String> = cs.iter().map(|c| format!("{c},1,0")).collect();
            let b = f.put(141, 0, true, 0, &format!("0,2,{s},{},{}", cs.len(), l.join(",")));
            f.put(143, 0, false, 0, &format!("0,{s},1,{b}"));
        };
        for z in [0., 3.] {
            let s = f.plane([0., 0., 1.], z);
            let (c, l) = (curve(&mut f, z), f.line([2., 0., z], [-2., 0., z]));
            bound(&mut f, s, &[c, l]);
        }
        let s = f.plane([0., 1., 0.], 0.);
        let c = f.polygon(&[[-2., 0., 0.], [2., 0., 0.], [2., 0., 3.], [-2., 0., 3.]]);
        bound(&mut f, s, &[c]);
        let base = curve(&mut f, 0.);
        let s = f.put(122, 0, true, 0, &format!("{base},-2.,0.,3."));
        let (c0, c1) = (curve(&mut f, 0.), curve(&mut f, 3.));
        let (u0, u1) = (f.line([2., 0., 0.], [2., 0., 3.]), f.line([-2., 0., 0.], [-2., 0., 3.]));
        bound(&mut f, s, &[c0, u0, c1, u1]);
        check(&f, 32., if form == 0 { 4 } else { 4 }, 1);
    }
}

#[test]
fn a_solid_with_topology() {
    // A half ball of radius 3 on a plane: the ball's face has a pole vertex as a loop of its own.
    let mut f = Iges::new("2,2HMM");
    let vs = f.put(502, 1, true, 0, "2,3.,0.,0.,0.,0.,3.");
    let c = f.circle(3., 0.);
    let es = f.put(504, 1, true, 0, &format!("1,{c},{vs},1,{vs},1"));
    let o = f.put(116, 0, true, 0, "0.,0.,0.,0");
    let (up, down) = (f.put(123, 0, true, 0, "0.,0.,1."), f.put(123, 0, true, 0, "0.,0.,-1."));
    let ball = f.put(196, 0, true, 0, &format!("{o},3.,{up}"));
    let flat = f.put(190, 0, true, 0, &format!("{o},{down}"));
    let l0 = f.put(508, 1, true, 0, &format!("1,0,{es},1,1,0"));
    let l1 = f.put(508, 1, true, 0, &format!("1,0,{es},1,0,0"));
    let pole = f.put(508, 1, true, 0, &format!("1,1,{vs},2,1,0"));
    let (f0, f1) = (f.put(510, 1, true, 0, &format!("{ball},2,1,{l0},{pole}")), f.put(510, 1, true, 0, &format!("{flat},1,1,{l1}")));
    let shell = f.put(514, 1, true, 0, &format!("2,{f0},1,{f1},1"));
    f.put(186, 0, false, 0, &format!("{shell},1,0"));
    check(&f, 18. * PI, 2, 1);
}
