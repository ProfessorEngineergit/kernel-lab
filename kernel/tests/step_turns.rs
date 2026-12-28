//! Faces that go round their surface more than once, and closed spline caps without a pole edge.
use bzk::{
    geom::Shared,
    gbrep::{GBrep, GEdge, GFace, GVert},
    geom::{add, cross, dist, dot, mul, Ax, Curve, Knots, Nurbs, NurbsS, Surface, P3},
    stepin, stepout,
    tess::tessellate,
};
use std::f64::consts::{PI, TAU};

const PER_TURN: usize = 96;
const PITCH: f64 = 2.0;
const H: f64 = 0.8;

/// The volume inside a triangle mesh of the body.
fn mesh_volume(g: &GBrep, deflection: f64) -> f64 {
    let m = tessellate(g, deflection, 0.05).unwrap();
    let p = |i: u32| m.pos[i as usize];
    m.idx.chunks_exact(3).map(|t| dot(p(t[0]), cross(p(t[1]), p(t[2])))).sum::<f64>() / 6.0
}

/// The helix of radius r starting at height z as a C1 cubic, knots at the angles.
fn helix(r: f64, z: f64, turns: f64) -> (Vec<P3>, Vec<f64>, Vec<usize>) {
    let n = (turns * PER_TURN as f64) as usize;
    let at = |i: usize| TAU * turns * i as f64 / n as f64;
    let p = |a: f64| [r * a.cos(), r * a.sin(), z + PITCH * a / TAU];
    let d = |a: f64| [-r * a.sin(), r * a.cos(), PITCH / TAU];
    let k = at(1) / 3.0;
    let mut poles = vec![p(0.0)];
    for i in 0..n {
        poles.push(add(p(at(i)), mul(d(at(i)), k)));
        poles.push(add(p(at(i + 1)), mul(d(at(i + 1)), -k)));
    }
    poles.push(p(at(n)));
    let mut m = vec![2; n + 1];
    (m[0], m[n]) = (4, 4);
    (poles, (0..=n).map(at).collect(), m)
}

/// A bar of rectangular section wound about the z axis: 0.8 high, between radii 3 and 4.
fn coil(turns: f64) -> GBrep {
    let (r, end) = ([3.0, 4.0], TAU * turns);
    let mut g = GBrep::default();
    // Vertices: end * 4 + ring * 2 + top.
    for a in [0.0, end] {
        for r in r {
            for z in [0.0, H] {
                g.verts.push(GVert { p: [r * a.cos(), r * a.sin(), z + PITCH * a / TAU], tol: 1e-7 });
            }
        }
    }
    let id = |e: usize, r: usize, t: usize| 4 * e + 2 * r + t;
    let line = |g: &mut GBrep, a: usize, b: usize| {
        let (p, q) = (g.verts[a].p, g.verts[b].p);
        let l = dist(p, q);
        let d = mul(add(q, mul(p, -1.0)), 1.0 / l);
        g.edges.push(GEdge { curve: Some(Curve::Line { p, d }), t0: 0.0, t1: l, v0: a, v1: b, tol: 1e-7, pcs: vec![].into() });
        g.edges.len() - 1
    };
    // Helices, from the start to the end, by ring and top.
    let mut hx = [[0; 2]; 2];
    let mut poles = [[vec![], vec![]], [vec![], vec![]]];
    for i in 0..2 {
        for t in 0..2 {
            let (p, k, m) = helix(r[i], H * t as f64, turns);
            g.edges.push(GEdge { curve: Some(Curve::Nurbs(Shared::new(Nurbs::new(3, &p, None, &k, &m)))), t0: 0.0, t1: end, v0: id(0, i, t), v1: id(1, i, t), tol: 1e-7, pcs: vec![].into() });
            hx[i][t] = g.edges.len() - 1;
            poles[i][t] = p;
        }
    }
    let (_, k, m) = helix(1.0, 0.0, turns);
    let z = [0., 0., 1.];
    let mut faces = Vec::new();
    // At both ends: rising lines on each ring, radial lines below and above.
    let up = [0, 1].map(|e| [0, 1].map(|i| line(&mut g, id(e, i, 0), id(e, i, 1))));
    let out = [0, 1].map(|e| [0, 1].map(|t| line(&mut g, id(e, 0, t), id(e, 1, t))));
    // The inner and the outer strip.
    for i in 0..2 {
        let w = vec![(hx[i][0], true), (up[1][i], true), (hx[i][1], false), (up[0][i], false)];
        faces.push((Surface::Cyl(Ax::new([0.; 3], z, Some([1., 0., 0.])), r[i]), i == 0, w));
    }
    // The helicoids, ruled between the rings: u from the inner to the outer ring, v the angle.
    for t in 0..2 {
        let pw = poles[0][t].iter().chain(&poles[1][t]).map(|p| [p[0], p[1], p[2], 1.0]).collect();
        let s = NurbsS::new(Knots::from_mults(1, &[0., 1.], &[2, 2]), Knots::from_mults(3, &k, &m), pw, false, 1e-7);
        let w = vec![(out[0][t], true), (hx[1][t], true), (out[1][t], false), (hx[0][t], false)];
        faces.push((Surface::Nurbs(Shared::new(s)), t == 0, w));
    }
    // The flat ends.
    for e in 0..2 {
        let a = end * e as f64;
        let n = if e == 0 { 1.0 } else { -1.0 };
        let w = vec![(out[e][0], true), (up[e][1], true), (out[e][1], false), (up[e][0], false)];
        let w = if e == 0 { w } else { w.into_iter().rev().map(|(e, f)| (e, !f)).collect() };
        faces.push((Surface::Plane(Ax::new(g.verts[id(e, 0, 0)].p, [n * a.sin(), -n * a.cos(), 0.0], None)), false, w));
    }
    for (surf, rev, w) in faces {
        g.faces.push(GFace { tag: 0, surf, rev, wires: vec![w].into(), tol: 1e-7 });
    }
    g.shells.push((0..6).collect());
    g.solids.push(vec![0]);
    g
}

#[test]
fn a_strip_of_several_turns_is_cut_along_rulings() {
    for turns in [0.75, 3.25, 7.5] {
        let r = stepin::import(stepout::export(&coil(turns)).as_bytes()).unwrap();
        // The two strips in pieces of less than a turn, two helicoids, two ends.
        let pieces = if turns < 1.0 { 1 } else { (turns / 0.9) as usize + 1 };
        assert_eq!(r.faces.len(), 2 * pieces + 4, "{turns} turns");
        let v = mesh_volume(&r, 2e-4);
        let exact = PI * turns * (16.0 - 9.0) * H;
        assert!((v - exact).abs() < 2e-4 * exact, "{turns} turns: volume {v}, not {exact}");
    }
}

#[test]
fn booleans_with_a_strip_of_several_turns() {
    use bzk::gbool::{boolean, BoolOp};
    // Coil and block share no contact: the block's near wall holds the axis, turned off the ends.
    let turns = 5.0;
    let g = stepin::import(stepout::export(&coil(turns)).as_bytes()).unwrap();
    let whole = PI * turns * (16.0 - 9.0) * H;
    for a in [0.4f64, 2.5] {
        let (x, y) = ([a.cos(), a.sin(), 0.0], [-a.sin(), a.cos(), 0.0]);
        let o = add(mul(x, -6.0), [0.0, 0.0, -1.0]);
        let block = bzk::gprim::box_brep(o, x, y, [0.0, 0.0, 1.0], [12.0, 6.0, PITCH * turns + 3.0]);
        for op in [BoolOp::Common, BoolOp::Cut] {
            let r = boolean(&g, &block, op).unwrap();
            let v = mesh_volume(&r, 2e-4);
            assert!((v - 0.5 * whole).abs() < 3e-4 * whole, "{a}: volume {v}, not {}", 0.5 * whole);
            // One bar per turn, one more where the coil's ends lie in this half.
            assert!(r.solids.len() == turns as usize || r.solids.len() == turns as usize + 1, "{} bars", r.solids.len());
        }
    }
}

/// A rational circle of radius r in nine homogeneous points.
fn ring(r: f64, z: f64) -> Vec<[f64; 4]> {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let at = [[1., 0.], [1., 1.], [0., 1.], [-1., 1.], [-1., 0.], [-1., -1.], [0., -1.], [1., -1.], [1., 0.]];
    let w = |i: usize| if i % 2 == 1 { s } else { 1.0 };
    at.iter().enumerate().map(|(i, p)| [r * p[0] * w(i), r * p[1] * w(i), z * w(i), w(i)]).collect()
}

fn round(low: Vec<[f64; 4]>, high: Vec<[f64; 4]>) -> Surface {
    let ku = Knots::from_mults(2, &[0., 1., 2., 3., 4.], &[3, 2, 2, 2, 3]);
    let pw = low.into_iter().zip(high).flat_map(|(a, b)| [a, b]).collect();
    Surface::Nurbs(Shared::new(NurbsS::new(ku, Knots::from_mults(1, &[0., 1.], &[2, 2]), pw, true, 1e-7)))
}

#[test]
fn a_face_over_the_seam_of_a_closed_spline_surface() {
    // Half a cylinder of radius 2 and height 5 on the side where its surface starts and ends.
    let mut g = GBrep::default();
    for z in [0., 5.] {
        for y in [-2., 2.] {
            g.verts.push(GVert { p: [0., y, z], tol: 1e-7 });
        }
    }
    let mut edge = |curve, t0, t1, v0, v1| g.edges.push(GEdge { curve: Some(curve), t0, t1, v0, v1, tol: 1e-7, pcs: vec![].into() });
    for (i, z) in [0., 5.].into_iter().enumerate() {
        let ax = Ax::new([0., 0., z], [0., 0., 1.], Some([1., 0., 0.]));
        edge(Curve::Circle { ax, r: 2. }, -PI / 2., PI / 2., 2 * i, 2 * i + 1);
        edge(Curve::Line { p: [0., -2., z], d: [0., 1., 0.] }, 0., 4., 2 * i, 2 * i + 1);
    }
    for (i, y) in [-2., 2.].into_iter().enumerate() {
        edge(Curve::Line { p: [0., y, 0.], d: [0., 0., 1.] }, 0., 5., i, i + 2);
    }
    let plane = |p, n| Surface::Plane(Ax::new(p, n, None));
    for (surf, w) in [
        (round(ring(2., 0.), ring(2., 5.)), vec![(0, true), (5, true), (2, false), (4, false)]),
        (plane([0.; 3], [-1., 0., 0.]), vec![(1, false), (4, true), (3, true), (5, false)]),
        (plane([0.; 3], [0., 0., -1.]), vec![(0, false), (1, true)]),
        (plane([0., 0., 5.], [0., 0., 1.]), vec![(2, true), (3, false)]),
    ] {
        g.faces.push(GFace { tag: 0, surf, rev: false, wires: vec![w].into(), tol: 1e-7 });
    }
    g.shells.push((0..4).collect());
    g.solids.push(vec![0]);
    let r = stepin::import(stepout::export(&g).as_bytes()).unwrap();
    let v = mesh_volume(&r, 2e-4);
    assert!((v - 10.0 * PI).abs() < 2e-4 * v, "volume {v}");
}

#[test]
fn a_closed_spline_cap_with_one_loop_closes_over_its_pole() {
    // A cone of radius 2 and height 3 as a rational surface closed in u, its last row one point.
    let apex = ring(0.0, 3.0);
    let cap = round(ring(2.0, 0.0), apex);
    let mut g = GBrep::default();
    g.verts.push(GVert { p: [2., 0., 0.], tol: 1e-7 });
    let ax = Ax::new([0.; 3], [0., 0., 1.], Some([1., 0., 0.]));
    g.edges.push(GEdge { curve: Some(Curve::Circle { ax, r: 2.0 }), t0: 0.0, t1: TAU, v0: 0, v1: 0, tol: 1e-7, pcs: vec![].into() });
    g.faces.push(GFace { tag: 0, surf: cap, rev: false, wires: vec![vec![(0, true)]].into(), tol: 1e-7 });
    g.faces.push(GFace { tag: 0, surf: Surface::Plane(Ax::new([0.; 3], [0., 0., -1.], None)), rev: false, wires: vec![vec![(0, false)]].into(), tol: 1e-7 });
    g.shells.push(vec![0, 1]);
    g.solids.push(vec![0]);
    let r = stepin::import(stepout::export(&g).as_bytes()).unwrap();
    let v = mesh_volume(&r, 2e-4);
    assert!((v - 4.0 * PI).abs() < 2e-4 * v, "volume {v}");
}
