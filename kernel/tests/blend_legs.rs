//! Chamfers with two legs or a leg and an angle, and blends of whole circles, against closed forms.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    geom::{P3, dist},
    gfillet::{Other, blend, chamfer},
    gmass::volume,
    gprim::{box_brep, cylinder_brep, from_poly, sphere_brep},
    poly::{Face, Solid},
    tess::tessellate,
};
use std::f64::consts::PI;

const X: P3 = [1., 0., 0.];
const Y: P3 = [0., 1., 0.];
const Z: P3 = [0., 0., 1.];

fn block(o: P3, l: [f64; 3]) -> GBrep {
    box_brep(o, X, Y, Z, l)
}

fn edge_at(g: &GBrep, p: P3) -> usize {
    let d = |e: &bzk::gbrep::GEdge| {
        let c = e.curve.as_ref().unwrap();
        (0..=200).map(|k| dist(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 200.), p)).fold(f64::INFINITY, f64::min)
    };
    (0..g.edges.len()).filter(|&i| g.edges[i].curve.is_some()).min_by(|&a, &b| d(&g.edges[a]).total_cmp(&d(&g.edges[b]))).unwrap()
}

/// The face beside edge e that is flat with normal n.
fn flat(g: &GBrep, e: usize, n: P3) -> usize {
    (0..g.faces.len())
        .find(|&i| {
            g.faces[i].wires.iter().flatten().any(|u| u.0 == e)
                && matches!(&g.faces[i].surf, bzk::geom::Surface::Plane(a) if bzk::geom::dot(a.z, n) * if g.faces[i].rev { -1. } else { 1. } > 0.999)
        })
        .unwrap()
}

fn closed(g: &GBrep) {
    let m = tessellate(g, 0.01, 0.1).unwrap();
    let mut open = std::collections::HashMap::new();
    for t in m.idx.chunks_exact(3) {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            *open.entry((a.min(b), a.max(b))).or_insert(0) += if a < b { 1 } else { -1 };
        }
    }
    assert!(open.values().all(|&x| x == 0));
}

fn check(g: &GBrep, r: &GBrep, want: f64) {
    closed(r);
    let got = volume(g).unwrap() - volume(r).unwrap();
    assert!((got - want).abs() < 1e-6 * want.abs().max(1.), "{got} {want}");
}

/// Round a plate with rounded corners: the first leg on the top.
#[test]
fn a_chamfer_with_two_legs_goes_round() {
    let b = block([0.; 3], [40., 30., 10.]);
    let e: Vec<usize> = [[0., 0.], [0., 30.], [40., 0.], [40., 30.]].iter().map(|p| edge_at(&b, [p[0], p[1], 5.])).collect();
    let g = blend(&b, &e, 4., true).unwrap();
    let e = edge_at(&g, [20., 0., 10.]);
    let (top, front) = (flat(&g, e, Z), flat(&g, e, [0., -1., 0.]));
    for (a, b) in [(1., 2.), (0.3, 0.6), (3., 0.5), (2., 6.), (2.6, 5.2)] {
        // Outline drawn in by w: area, and the integral over the depth.
        let n = 2000;
        let area = |w: f64| (40. - 2. * w) * (30. - 2. * w) - (4. - PI) * (4. - w) * (4. - w);
        let want = |a: f64, b: f64| (0..n).map(|k| area(0.) - area(a * (1. - (k as f64 + 0.5) / n as f64))).sum::<f64>() * b / n as f64;
        check(&g, &chamfer(&g, &[(e, top)], a, Other::Leg(b)).unwrap(), want(a, b));
        check(&g, &chamfer(&g, &[(e, front)], b, Other::Leg(a)).unwrap(), want(a, b));
        check(&g, &chamfer(&g, &[(e, top)], a, Other::Angle(b.atan2(a))).unwrap(), want(a, b));
    }
    assert!(chamfer(&g, &[(e, top)], 1., Other::Leg(-1.)).is_err());
    assert!(chamfer(&g, &[(e, top)], 1., Other::Angle(PI / 2.)).is_err());
    let far = flat(&g, edge_at(&g, [20., 0., 0.]), [0., 0., -1.]);
    assert!(chamfer(&g, &[(e, far)], 1., Other::Leg(1.)).is_err());
}

/// A leg and an angle where the faces do not stand upright on one another, and a mitre and a corner
/// with legs of different lengths.
#[test]
fn legs_at_leaning_faces_and_corners() {
    // A bar whose side leans by m: the faces meet at an angle `open` in the solid.
    for m in [-0.6f64, 0.7] {
        let p = [[0., 0.], [20., 0.], [20., 10.], [10. * m, 10.]];
        let at = |q: [f64; 2], y: f64| [q[0], y, q[1]];
        let mut faces: Vec<Vec<P3>> = vec![p.iter().map(|&q| at(q, 0.)).collect(), p.iter().rev().map(|&q| at(q, 30.)).collect()];
        for k in 0..4 {
            let (a, b) = (p[k], p[(k + 1) % 4]);
            faces.push(vec![at(b, 0.), at(a, 0.), at(a, 30.), at(b, 30.)]);
        }
        let g = from_poly(&Solid { faces: faces.into_iter().map(|l| Face::from_loops(vec![l])).collect() });
        let e = edge_at(&g, [10. * m, 15., 10.]);
        let open = PI / 2. + m.atan();
        let turn = 0.6f64;
        let b = 2. * turn.sin() / (open + turn).sin();
        let r = chamfer(&g, &[(e, flat(&g, e, Z))], 2., Other::Angle(turn)).unwrap();
        check(&g, &r, 0.5 * 2. * b * open.sin() * 30.);
        assert!(chamfer(&g, &[(e, flat(&g, e, Z))], 2., Other::Angle(PI - open)).is_err());
    }
    let b = block([0.; 3], [20., 20., 20.]);
    let e = [[10., 0., 20.], [0., 10., 20.], [0., 0., 10.]].map(|p| edge_at(&b, p));
    // Mitre: legs 2 on the top, 3 down.
    let top = flat(&b, e[0], Z);
    let r = chamfer(&b, &[(e[0], top), (e[1], top)], 2., Other::Leg(3.)).unwrap();
    // Two wedges of area 3 less the pyramid they share: base 2 x 2, height 3.
    check(&b, &r, 2. * 3. * 20. - 2. * 2. * 3. / 3.);
}

/// Rims of holes and bosses: with a sphere on the body, two at once, two legs.
#[test]
fn whole_circles() {
    let g = boolean(&block([0.; 3], [40., 20., 10.]), &cylinder_brep([10., 10., -1.], Z, X, 4., 12.), BoolOp::Cut).unwrap();
    let g = boolean(&g, &cylinder_brep([28., 10., 5.], Z, X, 5., 11.), BoolOp::Fuse).unwrap();
    let g = boolean(&g, &sphere_brep([40., 9.7, 5.2], X, Y, 2.), BoolOp::Fuse).unwrap();
    let hole = [edge_at(&g, [14., 10., 10.]), edge_at(&g, [14., 10., 0.])];
    let boss = edge_at(&g, [33., 10., 16.]);
    // Pappus: the triangle's centroid, and the ball's section.
    let tri = |r: f64, side: f64, a: f64, b: f64| 2. * PI * (r + side * a / 3.) * 0.5 * a * b;
    for s in [0.3, 0.5, 1., 2., 2.6] {
        let r = blend(&g, &[hole[0], hole[1], boss], s, false).unwrap();
        check(&g, &r, 2. * tri(4., 1., s, s) + tri(5., -1., s, s));
        assert_eq!(r.faces.len(), g.faces.len() + 3);
        let r = blend(&g, &[hole[0]], s, true).unwrap();
        // Integral over the depth below the top.
        let n = 200000;
        let w = |d: f64| s - (s * s - (s - d) * (s - d)).sqrt();
        let want = (0..n).map(|k| { let x = s.sqrt() * (k as f64 + 0.5) / n as f64; let w = w(x * x); PI * ((4. + w) * (4. + w) - 16.) * 2. * x }).sum::<f64>() * s.sqrt() / n as f64;
        check(&g, &r, want);
    }
    let top = flat(&g, hole[0], Z);
    check(&g, &chamfer(&g, &[(hole[0], top)], 2., Other::Leg(3.)).unwrap(), tri(4., 1., 2., 3.));
    let top = flat(&g, boss, Z);
    check(&g, &chamfer(&g, &[(boss, top)], 2., Other::Leg(3.)).unwrap(), tri(5., -1., 2., 3.));
}

/// A wide chamfer that runs past an inner corner with a round relief: only three quarters of the relief are
/// there, the cut would have to go round those. Narrow it is exact; wide it is refused, or right.
#[test]
fn a_relief_at_the_end_of_a_wide_chamfer() {
    let p = [[0., -10.], [40., -10.], [40., 0.], [70., 0.], [70., 20.], [0., 20.]];
    let at = |q: [f64; 2], z: f64| [q[0], q[1], z];
    let mut faces: Vec<Vec<P3>> = vec![p.iter().rev().map(|&q| at(q, 0.)).collect(), p.iter().map(|&q| at(q, 18.)).collect()];
    for k in 0..6 {
        let (a, b) = (p[k], p[(k + 1) % 6]);
        faces.push(vec![at(a, 0.), at(b, 0.), at(b, 18.), at(a, 18.)]);
    }
    let g = from_poly(&Solid { faces: faces.into_iter().map(|l| Face::from_loops(vec![l])).collect() });
    let g = boolean(&g, &cylinder_brep([40., 0., -1.], Z, [0.5f64.sqrt(), -(0.5f64.sqrt()), 0.], 1.5, 20.), BoolOp::Cut).unwrap();
    let e = edge_at(&g, [20., -10., 0.]);
    let low = flat(&g, e, [0., 0., -1.]);
    check(&g, &chamfer(&g, &[(e, low)], 5., Other::Leg(4.)).unwrap(), 40. * 10.);
    for (a, b) in [(17., 5.), (17., 10.), (17., 17.), (14., 6.)] {
        if let Ok(r) = chamfer(&g, &[(e, low)], a, Other::Leg(b)) {
            closed(&r);
        }
    }
}
