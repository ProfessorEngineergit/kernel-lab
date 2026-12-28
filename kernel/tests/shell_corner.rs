//! Pipes that end at curved walls, at more than two walls, on arcs, and where a wall goes on
//! tangentially, against volumes by quadrature; and shells that must be refused.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::{GBrep, GEdge, GFace, GVert},
    geom::{Ax, Curve, P3, PCurve, Surface, add, cross, len, sub, unit},
    gmass::volume,
    gprim::{box_brep, cylinder_brep, from_poly},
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

/// The planar face at this height along an axis.
fn face_at(g: &GBrep, axis: usize, x: f64) -> usize {
    g.faces.iter().position(|f| matches!(f.surf, Surface::Plane(a) if a.z[axis].abs() > 0.999 && (a.o[axis] - x).abs() < 1e-9)).unwrap()
}

/// Simpson's rule over an angle, for sections that start or end with a vertical tangent.
fn integral(f: &dyn Fn(f64) -> f64, cuts: &[f64]) -> f64 {
    let mut sum = 0.;
    for w in cuts.windows(2) {
        let n = 4000;
        let g = |s: f64| {
            let q = s * PI;
            f(w[0] + (w[1] - w[0]) * 0.5 * (1. - q.cos())) * (w[1] - w[0]) * 0.5 * q.sin() * PI
        };
        for k in 0..n {
            let (a, b) = (k as f64 / n as f64, (k + 1) as f64 / n as f64);
            sum += (g(a) + 4. * g(0.5 * (a + b)) + g(b)) / (6. * n as f64);
        }
    }
    sum
}

fn check(g: &GBrep, open: usize, inner: f64) {
    let v = volume(g).unwrap() - inner;
    let r = shell(g, &[open], 1.).unwrap();
    let left = volume(&r).unwrap();
    assert!((left - v).abs() < 1e-6 * v, "{left} != {v}");
}

#[test]
fn a_step_that_ends_in_a_round_wall() {
    // A step along x at y = 1, z = 0 on a cylinder of radius 8.
    let g = op(&cylinder_brep([0., 0., -6.], Z, X, 8., 12.), &block([-20., -20., 0.], [20., 1., 20.]), BoolOp::Cut);
    // Over y the inner side reaches up to this height, between walls of a cylinder of radius 7.
    let top = |y: f64| if y > 2. { 5. } else if y > 1. { -(1. - (y - 1.) * (y - 1.)).max(0.).sqrt() } else { -1. };
    let inner = integral(&|y| 2. * (49. - y * y).max(0.).sqrt() * (top(y) + 6.), &[-7., 1., 2. - 1e-12])
        + integral(&|y| 2. * (49. - y * y).max(0.).sqrt() * (top(y) + 6.), &[2. + 1e-12, 7.]);
    check(&g, face_at(&g, 2, -6.), inner);
}

#[test]
fn an_arc_that_ends_in_a_flat_wall() {
    // Half a round boss of radius 5 on a block, flush with its wall y = 0.
    let half = op(&cylinder_brep([0., 0., -1.], Z, [0., -1., 0.], 5., 7.), &block([-9., 0., 0.], [9., 9., 9.]), BoolOp::Common);
    let g = op(&block([-10., 0., -6.], [10., 10., 0.]), &half, BoolOp::Fuse);
    let seg = |r: f64| r * r * (1. / r).acos() - (r * r - 1.).max(0.).sqrt();
    let inner = 18. * 8. * 5. + integral(&|z| seg(5. - (1. - z * z).max(0.).sqrt()), &[-1., 0.]) + 5. * seg(4.);
    check(&g, face_at(&g, 2, -6.), inner);
}

#[test]
fn a_pipe_cut_by_two_walls_in_turn() {
    // A step along x whose upper part ends in a wall leaning back by k.
    for k in [0.5f64, 0.2] {
        let faces: [&[P3]; 9] = [
            &[[0., -10., -5.], [0., 10., -5.], [10., 10., -5.], [10., -10., -5.]],
            &[[0., -10., 0.], [10., -10., 0.], [10., 0., 0.], [0., 0., 0.]],
            &[[6. * k, 0., 6.], [10., 0., 6.], [10., 10., 6.], [6. * k, 10., 6.]],
            &[[0., -10., -5.], [0., -10., 0.], [0., 0., 0.], [0., 10., 0.], [0., 10., -5.]],
            &[[0., 0., 0.], [6. * k, 0., 6.], [6. * k, 10., 6.], [0., 10., 0.]],
            &[[0., 0., 0.], [10., 0., 0.], [10., 0., 6.], [6. * k, 0., 6.]],
            &[[10., -10., -5.], [10., 10., -5.], [10., 10., 6.], [10., 0., 6.], [10., 0., 0.], [10., -10., 0.]],
            &[[0., -10., -5.], [10., -10., -5.], [10., -10., 0.], [0., -10., 0.]],
            &[[0., 10., -5.], [0., 10., 0.], [6. * k, 10., 6.], [10., 10., 6.], [10., 10., -5.]],
        ];
        let g = from_poly(&Solid { faces: faces.iter().map(|l| Face::from_loops(vec![l.to_vec()])).collect() });
        assert!((volume(&g).unwrap() - (1000. + 60. * (10. - 3. * k))).abs() < 1e-9);
        let back = |z: f64| (k * z + (1. + k * k).sqrt()).max(1.);
        let kink = (1. - (1. + k * k).sqrt()) / k;
        let f = |z: f64| (9. - back(z)) * (9. - if z > 0. { 1. } else { (1. - z * z).max(0.).sqrt() });
        let inner = 8. * 18. * 4. + integral(&f, &[-1., kink, 0., 5.]);
        check(&g, face_at(&g, 2, -5.), inner);
    }
}

/// A floor with a wall at x < -4, rounded into each other with radius 4; behind y = 0 cut down to
/// the floor. The step at y = 0 starts from nothing where the round begins.
fn ramp_step() -> GBrep {
    let p: [P3; 16] = [
        [-10., -10., -5.], [10., -10., -5.], [10., 10., -5.], [-10., 10., -5.],
        [10., -10., 0.], [10., 10., 0.], [-10., 10., 0.], [-10., 0., 0.], [0., 0., 0.], [0., -10., 0.],
        [-4., -10., 4.], [-4., 0., 4.], [-4., -10., 8.], [-4., 0., 8.], [-10., -10., 8.], [-10., 0., 8.],
    ];
    // Loops counter-clockwise from outside; the round's about its axis' outward normal.
    let loops: [&[usize]; 10] = [
        &[0, 3, 2, 1],
        &[4, 5, 6, 7, 8, 9],
        &[0, 1, 4, 9, 10, 12, 14],
        &[2, 3, 6, 5],
        &[1, 2, 5, 4],
        &[0, 14, 15, 7, 6, 3],
        &[7, 15, 13, 11, 8],
        &[10, 11, 13, 12],
        &[12, 13, 15, 14],
        &[9, 10, 11, 8],
    ];
    let mut edges: Vec<GEdge> = Vec::new();
    let mut faces = Vec::new();
    let round = Ax { o: [0., 0., 4.], z: Y, x: [0., 0., -1.], y: [-1., 0., 0.] };
    for (fi, l) in loops.iter().enumerate() {
        let mut w = Vec::new();
        for k in 0..l.len() {
            let (i, j) = (l[k], l[(k + 1) % l.len()]);
            if let Some(e) = edges.iter().position(|e| (e.v0, e.v1) == (j, i)) {
                w.push((e, false));
                continue;
            }
            // Seen from inside the round runs along its neighbours' ways.
            if let Some(e) = edges.iter().position(|e| fi == 9 && (e.v0, e.v1) == (i, j)) {
                w.push((e, true));
                continue;
            }
            let arc = [(9, 10), (8, 11), (11, 8)].contains(&(i, j));
            let (c, t0, t1) = if arc {
                let ax = Ax { o: [0., p[i][1], 4.], ..round };
                if (i, j) == (11, 8) { (Curve::Circle { ax: Ax { z: [0., -1., 0.], x: ax.y, y: ax.x, ..ax }, r: 4. }, 0., PI / 2.) } else { (Curve::Circle { ax, r: 4. }, 0., PI / 2.) }
            } else {
                let d = sub(p[j], p[i]);
                (Curve::Line { p: p[i], d: unit(d) }, 0., len(d))
            };
            edges.push(GEdge { curve: Some(c), t0, t1, v0: i, v1: j, tol: 1e-7, pcs: vec![].into() });
            w.push((edges.len() - 1, true));
        }
        let (surf, rev) = if fi == 9 {
            for &(e, _) in &w {
                let ed = &mut edges[e];
                let uv = |v: usize| [if p[v][2] > 1. { PI / 2. } else { 0. }, p[v][1]];
                let (a, b) = (uv(ed.v0), uv(ed.v1));
                let d = [(b[0] - a[0]) / ed.t1, (b[1] - a[1]) / ed.t1];
                ed.pcs.push((fi, PCurve::Line { o: a, d }, None));
            }
            (Surface::Cyl(round, 4.), true)
        } else {
            let mut n = [0.; 3];
            for k in 1..l.len() - 1 {
                n = add(n, cross(sub(p[l[k]], p[l[0]]), sub(p[l[k + 1]], p[l[0]])));
            }
            (Surface::Plane(Ax::new(p[l[0]], unit(n), None)), false)
        };
        faces.push(GFace { tag: 0, surf, rev, wires: vec![w].into(), tol: 1e-7 });
    }
    let verts = p.iter().map(|&p| GVert { p, tol: 1e-7 }).collect();
    GBrep { verts, edges, faces, shells: vec![(0..10).collect()], solids: vec![vec![0]] }
}

#[test]
fn a_step_that_grows_out_of_a_ramp() {
    let g = ramp_step();
    assert!((volume(&g).unwrap() - (2000. + 10. * (6. * 8. + 16. - 4. * PI))).abs() < 1e-9);
    // The ramp's inner side: a circle of radius 5 about (0, 4) from the floor to the wall.
    let ramp = |x: f64| if x >= 0. { -1. } else if x > -5. { 4. - (25. - x * x).sqrt() } else { 7. };
    // Height left over (x, y): under the ramp, and round the step's foot for -1 < y < 0.
    let mut inner = 18. * 9. * 4.;
    inner += 8. * integral(&|x| ramp(x) + 5., &[-9., -5. - 1e-12]) + 8. * integral(&|x| ramp(x) + 5., &[-5. + 1e-12, 0., 9.]);
    inner += integral(
        &|y| {
            let lid = -(1. - y * y).max(0.).sqrt();
            let turn = -(25. - (4. - lid) * (4. - lid)).max(0.).sqrt();
            let n = 400;
            let under: f64 = (0..n)
                .map(|k| {
                    let (a, b) = (turn * k as f64 / n as f64, turn * (k + 1) as f64 / n as f64);
                    (ramp(a) + 4. * ramp(0.5 * (a + b)) + ramp(b)) * (a - b) / 6.
                })
                .sum();
            45. - 9. + under - turn * 5. + (9. + turn) * (lid + 5.)
        },
        &[-1., 0.],
    );
    check(&g, face_at(&g, 2, -5.), inner);
}

#[test]
fn walls_that_fall_apart_are_refused() {
    // Opened at the bottom, a blind hole from below stands inside the hollow without support.
    let g = op(&block([-10., -10., 0.], [10., 10., 20.]), &cylinder_brep([0., 0., -1.], Z, X, 3., 11.), BoolOp::Cut);
    let e = shell(&g, &[face_at(&g, 2, 0.)], 1.).unwrap_err();
    assert!(e.contains("separate solids"), "{e}");
    // From the side it is one piece.
    assert!(shell(&g, &[face_at(&g, 0, 10.)], 1.).is_ok());
}

#[test]
fn vertices_no_face_uses_do_not_matter() {
    let mut g = block([0., 0., 0.], [10., 10., 10.]);
    g.verts.insert(0, GVert { p: [50., 0., 0.], tol: 1e-7 });
    for e in &mut g.edges {
        e.v0 += 1;
        e.v1 += 1;
    }
    let r = shell(&g, &[face_at(&g, 2, 10.)], 1.).unwrap();
    assert!((volume(&r).unwrap() - (1000. - 64. * 9.)).abs() < 1e-9);
}
