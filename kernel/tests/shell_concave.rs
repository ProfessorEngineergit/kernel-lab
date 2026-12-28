//! Shells of parts whose concave edges meet, against volumes in closed form. The inner side is the
//! solid less everything nearer than t to its kept faces.

use bzk::{
    geom::Shared,
    gbool::{BoolOp, boolean},
    gbrep::{GBrep, GEdge, GFace, GVert},
    geom::{Ax, Curve, Nurbs, P3, PCurve, Surface, len, sub, unit},
    gfillet::blend,
    gmass::volume,
    gprim::{box_brep, cylinder_brep, from_poly, sphere_brep},
    gshell::shell,
    poly::{Face, Solid},
};
use std::f64::consts::PI;

const X: P3 = [1.0, 0.0, 0.0];
const Y: P3 = [0.0, 1.0, 0.0];
const Z: P3 = [0.0, 0.0, 1.0];

fn block(lo: P3, hi: P3) -> GBrep {
    box_brep(lo, X, Y, Z, [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]])
}

fn op(a: &GBrep, b: &GBrep, o: BoolOp) -> GBrep {
    boolean(a, b, o).unwrap()
}

/// The planar face with this height along an axis.
fn face_at(g: &GBrep, axis: usize, x: f64) -> usize {
    let at = |f: &bzk::gbrep::GFace| matches!(f.surf, Surface::Plane(a) if a.z[axis].abs() > 0.999 && (a.o[axis] - x).abs() < 1e-9);
    g.faces.iter().position(at).unwrap()
}

/// Shells with the bottom at height z open; checks the volume left and the number of faces.
fn check(g: &GBrep, z: f64, t: f64, inner: f64, faces: usize) {
    let v = volume(g).unwrap() - inner;
    let r = shell(g, &[face_at(g, 2, z)], t).unwrap();
    assert!((volume(&r).unwrap() - v).abs() < 1e-7 * v, "{} != {v}", volume(&r).unwrap());
    assert_eq!(r.faces.len(), faces);
}

#[test]
fn pipes_round_the_foot_of_a_boss_are_mitred() {
    let g = op(&block([-10., -10., 0.], [10., 10., 5.]), &block([-5., -5., 5.], [5., 5., 10.]), BoolOp::Fuse);
    // Round the foot, at depth w below the plate's top, the boss's section is 5 - sqrt(1 - w^2) half wide.
    let inner = 18. * 18. * 4. + 8. * 8. * 4. + (100. - 10. * PI + 8. / 3.);
    check(&g, 0., 1., inner, 2 * 11 - 1 + 4);
}

#[test]
fn a_leaning_wall_cuts_the_next_pipe_before_the_mitre() {
    for lean in [0.15f64, -0.15] {
        let boss = block([-5., -5., 5.], [8., 5., 10.]);
        // Cut away beyond the plane x = 5 - tan(lean) (z - 5).
        let (s, c) = lean.sin_cos();
        let knife = box_brep([5. + 20. * s, -10., 5. - 20. * c], [c, 0., s], Y, [-s, 0., c], [30., 20., 60.]);
        let g = op(&block([-10., -10., 0.], [10., 10., 5.]), &op(&boss, &knife, BoolOp::Cut), BoolOp::Fuse);
        // Half widths left at height z beside a wall leaning by a: the wall moved in by 1, below
        // its touching point the unit circle round its foot.
        let half = |z: f64, a: f64| {
            let u = z - 5.;
            let touch = -a.sin();
            if u > touch { 5. - 1. / a.cos() - u * a.tan() } else { 5. - (1. - u * u).max(0.).sqrt() }
        };
        let f = |z: f64| (half(z, 0.) + half(z, lean)) * 2. * half(z, 0.);
        // Simpson's rule in an angle from z = 4 (where the sections start with a vertical tangent).
        let mut column = 0.;
        let cuts = [4., 5. - lean.sin().max(0.), 5., 5. + (-lean.sin()).max(0.), 9.];
        for w in cuts.windows(2) {
            let n = 2000;
            let (a, b) = (w[0], w[1]);
            for k in 0..n {
                let g = |s: f64| {
                    let q = s * PI / 2.;
                    f(a + (b - a) * (1. - q.cos())) * (b - a) * q.sin() * PI / 2.
                };
                let (s0, s1) = (k as f64 / n as f64, (k + 1) as f64 / n as f64);
                column += (g(s0) + 4. * g(0.5 * (s0 + s1)) + g(s1)) / (6. * n as f64);
            }
        }
        check(&g, 0., 1., 18. * 18. * 4. + column, 2 * 11 - 1 + 4);
    }
}

#[test]
fn pipes_run_on_round_a_pocket_and_meet_in_balls_at_corners() {
    // Areas and perimeters of the pockets' outlines; depth 5 from the top, corners of the outline.
    let plate = block([-10., -10., 0.], [10., 10., 10.]);
    let square = block([-3., -3., 5.], [3., 3., 15.]);
    let upright: Vec<usize> = (0..square.edges.len()).filter(|&e| matches!(square.edges[e].curve, Some(Curve::Line { d, .. }) if d[2].abs() > 0.5)).collect();
    let rounded = blend(&square, &upright, 1., true).unwrap();
    let half = op(&cylinder_brep([0., 0., 5.], Z, [0., -1., 0.], 3., 10.), &block([-5., 0., 4.], [5., 5., 16.]), BoolOp::Common);
    for (tool, area, perimeter, corners) in [(rounded, 32. + PI, 16. + 2. * PI, 0), (half, 4.5 * PI, 6. + 3. * PI, 2), (square, 36., 24., 4)] {
        let g = op(&plate, &tool, BoolOp::Cut);
        let walls = g.faces.len() - 7;
        // The pocket grown by a disc of radius s: area + perimeter s + pi s^2.
        let grown = (area + perimeter + PI) * 4. + (area + perimeter * PI / 4. + PI * 2. / 3.);
        // Pipes at the foot of every wall and up every corner, a ball at each corner's foot.
        check(&g, 0., 1., 18. * 18. * 9. - grown, 2 * g.faces.len() - 1 + walls + 2 * corners);
    }
}

#[test]
fn walls_that_change_sides_at_a_vertex() {
    // x < 0 behind y = 0 and z < 0 before it: four edges at the origin, concave and convex in turn.
    let faces: [&[P3]; 10] = [
        &[[-10., 10., -10.], [0., 10., -10.], [0., 0., -10.], [10., 0., -10.], [10., -10., -10.], [-10., -10., -10.]],
        &[[-10., 0., 10.], [0., 0., 10.], [0., 10., 10.], [-10., 10., 10.]],
        &[[-10., -10., 0.], [10., -10., 0.], [10., 0., 0.], [0., 0., 0.], [-10., 0., 0.]],
        &[[-10., -10., -10.], [-10., -10., 0.], [-10., 0., 0.], [-10., 0., 10.], [-10., 10., 10.], [-10., 10., -10.]],
        &[[0., 0., -10.], [0., 10., -10.], [0., 10., 10.], [0., 0., 10.], [0., 0., 0.]],
        &[[-10., 0., 0.], [0., 0., 0.], [0., 0., 10.], [-10., 0., 10.]],
        &[[10., 0., -10.], [0., 0., -10.], [0., 0., 0.], [10., 0., 0.]],
        &[[10., -10., -10.], [10., 0., -10.], [10., 0., 0.], [10., -10., 0.]],
        &[[-10., -10., -10.], [10., -10., -10.], [10., -10., 0.], [-10., -10., 0.]],
        &[[0., 10., -10.], [-10., 10., -10.], [-10., 10., 10.], [0., 10., 10.]],
    ];
    let g = from_poly(&Solid { faces: faces.iter().map(|l| Face::from_loops(vec![l.to_vec()])).collect() });
    assert!((volume(&g).unwrap() - 4000.).abs() < 1e-9);
    let inner = 1216. + 1296. + 8. * (10. - PI / 4.) + 9. * (9. - PI / 4.);
    check(&g, -10., 1., inner, 2 * g.faces.len() - 1 + 2);
}

/// The integral over a..b, on points that crowd at both ends.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 100_000;
    let at = |k: usize| (k as f64 + 0.5) / n as f64;
    (0..n).map(at).map(|u| f(a + (b - a) * u * u * (3. - 2. * u)) * 6. * u * (1. - u)).sum::<f64>() * (b - a) / n as f64
}

#[test]
fn walls_that_pass_through_each_other_leave_the_hollow_between_them() {
    let holds = |g: &GBrep, open: usize, hollow: f64, what: &str| {
        let (v, want) = (volume(&shell(g, &[open], 1.).unwrap()).unwrap(), volume(g).unwrap() - hollow);
        assert!((v - want).abs() < 1e-8 * want, "{what}: {v} instead of {want}");
    };
    let round = |s: f64| (1. - s * s).max(0.).sqrt();
    // The floor under a blind hole is thinner than both walls; no two boundaries cross. The hole's
    // grown floor sinks into the wall opposite.
    let plate = block([-10., -10., 0.], [10., 10., 10.]);
    for floor in [2.5_f64, 1.5, 0.5] {
        let g = op(&plate, &cylinder_brep([0., 0., floor], Z, X, 3., 20.), BoolOp::Cut);
        let below = (floor - 1.).clamp(0., 1.);
        let bore = 16. * PI * (9. - floor.max(1.)) + PI * integral(0., below, |s| (3. + round(s)).powi(2));
        holds(&g, face_at(&g, 0, 10.), 19. * 18. * 8. - bore, &format!("floor {floor}"));
    }
    // Two square pockets with a rib between them: grown by r they share a strip and two half lenses.
    for rib in [2.5, 1.9, 1.0] {
        let g = op(&plate, &block([-6., -3., 5.], [-0.5 * rib, 3., 15.]), BoolOp::Cut);
        let g = op(&g, &block([0.5 * rib, -3., 5.], [6., 3., 15.]), BoolOp::Cut);
        let (h, l) = (0.5 * rib, 6. - 0.5 * rib);
        let area = |r: f64| {
            let one = 6. * l + 2. * r * (l + 6.) + PI * r * r;
            let e = (r * r - h * h).max(0.).sqrt();
            let both = if r > h { 12. * (r - h) + 2. * (r * r * (e / r).asin() - h * e) } else { 0. };
            2. * one - both
        };
        // So far below their floors the two grown pockets part.
        let part = round(h.min(1.));
        let under = integral(0., part, |s| area(round(s))) + integral(part, 1., |s| area(round(s)));
        holds(&g, face_at(&g, 2, 0.), 18. * 18. * 9. - 4. * area(1.) - under, &format!("rib {rib}"));
    }
    // A boss; where it is no wider than its walls the hollow only rises to a ridge under it.
    for width in [2.2_f64, 1.8] {
        let g = op(&plate, &block([-0.5 * width, -3., 10.], [0.5 * width, 3., 15.]), BoolOp::Fuse);
        let ridge = integral(0., (0.5 * width).min(1.), |s| (1. - round(s)) * (2. * width + 12. - 8. * s));
        let hollow = 18. * 18. * 9. + ridge + (width - 2.).max(0.) * 4. * 5.;
        holds(&g, face_at(&g, 2, 0.), hollow, &format!("boss {width}"));
    }
}

#[test]
fn a_bore_opening_into_a_wider_one_keeps_their_common_edge() {
    let g = op(&block([-10., -10., 0.], [10., 10., 20.]), &cylinder_brep([-20., 0., 10.], X, Z, 3., 40.), BoolOp::Cut);
    let g = op(&g, &cylinder_brep([1., 0., 10.], Z, [0., -1., 0.], 2., 20.), BoolOp::Cut);
    // Both bores of radius R and r in a box l long and h high above the wide one's axis.
    let bores = |big: f64, r: f64, l: f64, h: f64| {
        let n = 2000;
        let f = |a: f64| {
            let (y, w) = (r * a.sin(), r * a.cos());
            2. * w * (h - (big * big - y * y).sqrt()) * w
        };
        let step = PI / n as f64;
        let above: f64 = (0..n).map(|k| f(-PI / 2. + (k as f64 + 0.5) * step)).sum::<f64>() * step;
        PI * big * big * l + above
    };
    assert!((volume(&g).unwrap() - (8000. - bores(3., 2., 20., 10.))).abs() < 1e-3);
    // Open at the bottom; the walls leave z = 0 to 19, and the bores grow by the thickness.
    let inner = 18. * 18. * 19. - bores(4., 3., 18., 9.);
    let r = shell(&g, &[face_at(&g, 2, 0.)], 1.).unwrap();
    let left = volume(&r).unwrap();
    let v = 8000. - bores(3., 2., 20., 10.) - inner;
    assert!((left - v).abs() < 1e-6 * v, "{left} != {v}");
    assert_eq!(r.faces.len(), 2 * 8 - 1);
}

/// A cone on z = 0 of radius 6 and height 8.
fn cone() -> GBrep {
    let ax = Ax::new([0.; 3], Z, Some(X));
    // Semi-angle with tangent 3/4, narrowing upward: slant length 10.
    let ang = -(0.75f64).atan();
    let line = |o: [f64; 2], d: [f64; 2]| PCurve::Line { o, d };
    let edge = |curve, t1, v0, v1, pcs| GEdge { curve, t0: 0., t1, v0, v1, tol: 1e-7, pcs };
    let tau = 2. * PI;
    GBrep {
        verts: vec![GVert { p: [6., 0., 0.], tol: 1e-7 }, GVert { p: [0., 0., 8.], tol: 1e-7 }],
        edges: vec![
            edge(Some(Curve::Circle { ax, r: 6. }), tau, 0, 0, vec![(0, line([0., 0.], [1., 0.]), None)].into()),
            edge(Some(Curve::Line { p: [6., 0., 0.], d: [-0.6, 0., 0.8] }), 10., 0, 1, vec![(0, line([tau, 0.], [0., 1.]), Some(line([0., 0.], [0., 1.])))].into()),
            edge(None, tau, 1, 1, vec![(0, line([0., 10.], [1., 0.]), None)].into()),
        ],
        faces: vec![
            GFace { tag: 0, surf: Surface::Cone(ax, 6., ang), rev: false, wires: vec![vec![(0, true), (1, true), (2, false), (1, false)]].into(), tol: 1e-7 },
            GFace { tag: 0, surf: Surface::Plane(ax), rev: true, wires: vec![vec![(0, true)]].into(), tol: 1e-7 },
        ],
        shells: vec![vec![0, 1]],
        solids: vec![vec![0]],
    }
}

#[test]
fn poles_move_with_their_faces() {
    let g = cone();
    assert!((volume(&g).unwrap() - 96. * PI).abs() < 1e-9);
    // Moved in by 1 the cone is one of radius 6 - 1 / cos and the same slope.
    let r = 6. - 1.25;
    check(&g, 0., 1., PI * r * r * r / 0.75 / 3., 3);
    // A hollow of radius 4 in the top, its pole below, grows to radius 5 under a top 1 lower.
    let g = op(&block([-10., -10., 0.], [10., 10., 20.]), &sphere_brep([0., 0., 20.], Z, X, 4.), BoolOp::Cut);
    check(&g, 0., 1., 18. * 18. * 19. - (250. / 3. * PI - PI * (25. - 1. / 3.)), 2 * 7 - 1);
}

/// Over |x| < 5 and 0 < z < 6 the solid between y = 0 and y = 8 + a (x^3 / 3 - 25 x).
fn wavy(a: f64) -> GBrep {
    let y = |x: f64| 8. + a * (x * x * x / 3. - 25. * x);
    let dy = |x: f64| a * (x * x - 25.);
    // The cubic as one Bezier piece over x.
    let spline = |z: f64| {
        let poles = [[-5., y(-5.), z], [-5. / 3., y(-5.) + dy(-5.) * 10. / 3., z], [5. / 3., y(5.) - dy(5.) * 10. / 3., z], [5., y(5.), z]];
        Curve::Nurbs(Shared::new(Nurbs::new(3, &poles, None, &[0., 1.], &[4, 4])))
    };
    let p: Vec<P3> = [0., 6.].iter().flat_map(|&z| [[-5., 0., z], [5., 0., z], [5., y(5.), z], [-5., y(-5.), z]]).collect();
    let line = |i: usize, j: usize, pcs| {
        let w = sub(p[j], p[i]);
        GEdge { curve: Some(Curve::Line { p: p[i], d: unit(w) }), t0: 0., t1: len(w), v0: i, v1: j, tol: 1e-7, pcs }
    };
    let wave = |i: usize, z: f64| {
        let pc = PCurve::Line { o: [0., z], d: [1., 0.] };
        GEdge { curve: Some(spline(z)), t0: 0., t1: 1., v0: i + 3, v1: i + 2, tol: 1e-7, pcs: vec![(5, pc, None)].into() }
    };
    let up = |u: f64| vec![(5, PCurve::Line { o: [u, 0.], d: [0., 1.] }, None)];
    let mut edges = Vec::new();
    for (i, z) in [(0, 0.), (4, 6.)] {
        edges.extend([line(i, i + 1, vec![].into()), line(i + 1, i + 2, vec![].into()), wave(i, z), line(i, i + 3, vec![].into())]);
    }
    edges.extend([line(0, 4, vec![].into()), line(1, 5, vec![].into()), line(2, 6, up(1.).into()), line(3, 7, up(0.).into())]);
    let flat = |i: usize, n: P3, w: [(usize, bool); 4]| GFace { tag: 0, surf: Surface::Plane(Ax::new(p[i], n, None)), rev: false, wires: vec![w.to_vec()].into(), tol: 1e-7 };
    let faces = vec![
        flat(0, [0., 0., -1.], [(3, true), (2, true), (1, false), (0, false)]),
        flat(4, Z, [(4, true), (5, true), (6, false), (7, false)]),
        flat(0, [0., -1., 0.], [(0, true), (9, true), (4, false), (8, false)]),
        flat(1, X, [(1, true), (10, true), (5, false), (9, false)]),
        flat(0, [-1., 0., 0.], [(3, false), (8, true), (7, true), (11, false)]),
        GFace { tag: 0, surf: Surface::Extrusion(Box::new(spline(0.)), Z), rev: true, wires: vec![vec![(10, true), (6, false), (11, false), (2, true)]].into(), tol: 1e-7 },
    ];
    let verts = p.iter().map(|&p| GVert { p, tol: 1e-7 }).collect();
    GBrep { verts, edges, faces, shells: vec![(0..6).collect()], solids: vec![vec![0]] }
}

#[test]
fn a_spline_wall_moves_along_its_normals() {
    let a = 0.04;
    let g = wavy(a);
    assert!((volume(&g).unwrap() - 480.).abs() < 1e-8);
    // The moved wall: from (x, y) one step against the upward normal.
    let at = |x: f64| {
        let d = a * (x * x - 25.);
        let l = (1. + d * d).sqrt();
        [x + d / l, 8. + a * (x * x * x / 3. - 25. * x) - 1. / l]
    };
    let reach = |x0: f64| {
        let (mut lo, mut hi) = (-5., 5.);
        for _ in 0..80 {
            let m = 0.5 * (lo + hi);
            if at(m)[0] < x0 { lo = m } else { hi = m }
        }
        lo
    };
    let (x0, x1) = (reach(-4.), reach(4.));
    let n = 20000;
    let point = |k: usize| at(x0 + (x1 - x0) * k as f64 / n as f64);
    let area: f64 = (0..n).map(|k| (point(k + 1)[0] - point(k)[0]) * (0.5 * (point(k)[1] + point(k + 1)[1]) - 1.)).sum();
    check(&g, 0., 1., area * 5., 2 * 6 - 1);
    // Moved in by more than its smallest radius of curvature, the wall would fold.
    assert!(shell(&wavy(0.12), &[0], 1.9).is_err());
}

/// A bulb over the base line y = 0, 40 wide, 30 high in z; its one spline wall draws in to a neck
/// between base and head.
fn bulb() -> GBrep {
    let spline = |z: f64| {
        let poles = [[-20., 0.], [-20., 15.], [5., 30.], [-20., 50.], [0., 75.], [20., 50.], [-5., 30.], [20., 15.], [20., 0.]].map(|[x, y]| [x, y, z]);
        Curve::Nurbs(Shared::new(Nurbs::new(3, &poles, None, &[0., 1., 2., 3., 4., 5., 6.], &[4, 1, 1, 1, 1, 1, 4])))
    };
    let p: [P3; 4] = [[-20., 0., 0.], [20., 0., 0.], [-20., 0., 30.], [20., 0., 30.]];
    let line = |i: usize, j: usize, pcs| {
        let w = sub(p[j], p[i]);
        GEdge { curve: Some(Curve::Line { p: p[i], d: unit(w) }), t0: 0., t1: len(w), v0: i, v1: j, tol: 1e-7, pcs }
    };
    let wave = |i: usize, z: f64| {
        let pc = PCurve::Line { o: [0., z], d: [1., 0.] };
        GEdge { curve: Some(spline(z)), t0: 0., t1: 6., v0: i, v1: i + 1, tol: 1e-7, pcs: vec![(3, pc, None)].into() }
    };
    let up = |u: f64| vec![(3, PCurve::Line { o: [u, 0.], d: [0., 1.] }, None)];
    let edges = vec![line(0, 1, vec![].into()), wave(0, 0.), line(2, 3, vec![].into()), wave(2, 30.), line(0, 2, up(0.).into()), line(1, 3, up(6.).into())];
    let flat = |i: usize, n: P3, w: Vec<(usize, bool)>| GFace { tag: 0, surf: Surface::Plane(Ax::new(p[i], n, None)), rev: false, wires: vec![w].into(), tol: 1e-7 };
    let faces = vec![
        flat(0, [0., 0., -1.], vec![(1, true), (0, false)]),
        flat(2, Z, vec![(2, true), (3, false)]),
        flat(0, [0., -1., 0.], vec![(0, true), (5, true), (2, false), (4, false)]),
        GFace { tag: 0, surf: Surface::Extrusion(Box::new(spline(0.)), Z), rev: true, wires: vec![vec![(1, true), (5, true), (3, false), (4, false)]].into(), tol: 1e-7 },
    ];
    let verts = p.iter().map(|&p| GVert { p, tol: 1e-7 }).collect();
    GBrep { verts, edges, faces, shells: vec![(0..4).collect()], solids: vec![vec![0]] }
}

#[test]
fn a_spline_wall_that_meets_itself_in_a_neck_is_refused() {
    let g = bulb();
    let wall = g.edges[1].curve.as_ref().unwrap();
    // Half the neck: the wall's least |x| below its head (which is widest at the parameter 2).
    let neck = (0..=20000).map(|k| -wall.at(k as f64 * 1e-4)[0]).fold(f64::INFINITY, f64::min);
    let v = volume(&g).unwrap();
    let t = 0.98 * neck;
    // The section left: the moved wall's, above y = t, by the trapezoid rule.
    let n = 200000;
    let at = |k: usize| {
        let (p, d) = wall.d1(6. * k as f64 / n as f64);
        let l = len(d);
        [p[0] + t * d[1] / l, p[1] - t * d[0] / l]
    };
    let mut area = 0.;
    let mut p = at(0);
    for k in 1..=n {
        let q = at(k);
        let (lo, hi) = (p[1].min(q[1]).max(t), p[1].max(q[1]).max(t));
        if hi > lo {
            let x = p[0] + (0.5 * (lo + hi) - p[1]) * (q[0] - p[0]) / (q[1] - p[1]);
            area -= x * (hi - lo) * (q[1] - p[1]).signum();
        }
        p = q;
    }
    let open = volume(&shell(&g, &[0], t).unwrap()).unwrap();
    let want = v - area * (30. - t);
    assert!((open - want).abs() < 1e-7 * v, "{open} != {want}");
    for t in [1.001, 1.02, 1.1, 1.5] {
        let e = shell(&g, &[0], t * neck).err();
        assert!(e.is_some_and(|e| !e.contains("folds")), "{t}");
    }
}
