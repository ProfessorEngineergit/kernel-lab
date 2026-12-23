//! Fillets and chamfers beyond a single edge between two planes: runs over tangent edges, ends across
//! several faces and into walls, rims in the way. Volumes against closed forms or quadrature.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    geom::{Ax, Curve, P3, Surface, add, cross, dist, dot, len, mul, sub, unit},
    gfillet::blend,
    gmass::volume,
    gplane::taper,
    gprim::{box_brep, cylinder_brep, from_poly},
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

/// The edge passing nearest p.
fn edge_at(g: &GBrep, p: P3) -> usize {
    let d = |e: &bzk::gbrep::GEdge| {
        let c = e.curve.as_ref().unwrap();
        (0..=200).map(|k| dist(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 200.), p)).fold(f64::INFINITY, f64::min)
    };
    (0..g.edges.len()).filter(|&i| g.edges[i].curve.is_some()).min_by(|&a, &b| d(&g.edges[a]).total_cmp(&d(&g.edges[b]))).unwrap()
}

/// Volume of a fine mesh that must be closed; for results with free-form faces.
fn mesh_volume(g: &GBrep, defl: f64) -> f64 {
    let m = tessellate(g, defl, 0.02).unwrap();
    let mut open = std::collections::HashMap::new();
    let mut v = 0.;
    for t in m.idx.chunks_exact(3) {
        let p = [0, 1, 2].map(|i| m.pos[t[i] as usize]);
        v += dot(p[0], cross(p[1], p[2])) / 6.;
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            *open.entry((a.min(b), a.max(b))).or_insert(0) += if a < b { 1 } else { -1 };
        }
    }
    assert!(open.values().all(|&x| x == 0));
    v
}

/// The section taken off a right-angled edge, and the distance of its centroid from either face.
fn corner(size: f64, round: bool) -> (f64, f64) {
    if round {
        ((1. - PI / 4.) * size * size, size * (10. - 3. * PI) / (12. - 3. * PI))
    } else {
        (0.5 * size * size, size / 3.)
    }
}

/// Integral over [a, b] (midpoint rule).
fn quad(a: f64, b: f64, n: usize, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / n as f64;
    (0..n).map(|k| f(a + h * (k as f64 + 0.5))).sum::<f64>() * h
}

/// A plate with rounded upright edges, blended all round its top: only the straight edges are
/// picked, the arcs between them follow.
#[test]
fn a_run_goes_round_the_arcs_between_its_edges() {
    let (a, b, h, big) = (40., 30., 10., 5.);
    let g = block([0.; 3], [a, b, h]);
    let up = [[0., 0.], [a, 0.], [0., b], [a, b]].map(|p| edge_at(&g, [p[0], p[1], 5.]));
    let g = blend(&g, &up, big, true).unwrap();
    let plate = volume(&g).unwrap();
    let top = [[a / 2., 0., h], [a / 2., b, h], [0., b / 2., h], [a, b / 2., h]].map(|p| edge_at(&g, p));
    for round in [true, false] {
        let r = blend(&g, &top, 1., round).unwrap();
        let (area, off) = corner(1., round);
        // Pappus: the four quarter arcs make one turn.
        let taken = area * (2. * (a + b - 4. * big) + 2. * PI * (big - off));
        assert!((volume(&r).unwrap() - (plate - taken)).abs() < 1e-6);
        assert_eq!(r.faces.len(), g.faces.len() + 8);
        mesh_volume(&r, 0.01);
    }
}

/// The front of the block runs on past the end of the blended edge: the blend stops at the wall,
/// and the wall's edge goes on down the front.
#[test]
fn a_blend_ends_at_a_wall_flush_with_one_side() {
    let g = boolean(&block([0.; 3], [20., 10., 10.]), &block([20., 0., 0.], [10., 10., 20.]), BoolOp::Fuse).unwrap();
    let e = edge_at(&g, [10., 0., 10.]);
    for round in [true, false] {
        let r = blend(&g, &[e], 2., round).unwrap();
        assert!((volume(&r).unwrap() - (4000. - 20. * corner(2., round).0)).abs() < 1e-6);
        mesh_volume(&r, 0.01);
    }
}

/// Two end faces meet in an edge that starts at the blended edge's end (four edges at the vertex).
#[test]
fn a_blend_ends_across_two_faces() {
    // The end x = 20 is cut back by x + k (y + z - 10) <= 20 above its diagonal.
    let k = 0.3;
    let v = [20., 0., 10.];
    let (o, b, c, d) = ([0.; 3], [20., 0., 0.], [20., 10., 0.], [0., 10., 0.]);
    let (e, w, h) = ([0., 0., 10.], [20. - 10. * k, 10., 10.], [0., 10., 10.]);
    let faces = [vec![o, d, c, b], vec![o, b, v, e], vec![o, e, h, d], vec![b, c, v], vec![v, c, w], vec![c, d, h, w], vec![e, v, w, h]];
    let g = from_poly(&Solid { faces: faces.into_iter().map(|l| Face::from_loops(vec![l])).collect() });
    let before = volume(&g).unwrap();
    let e = edge_at(&g, [10., 0., 10.]);
    let v = g.edges[e].v1;
    let v = if g.verts[v].p[0] > 1. { v } else { g.edges[e].v0 };
    assert_eq!(g.edges.iter().filter(|x| x.v0 == v || x.v1 == v).count(), 4);
    for (size, round) in [(2., true), (2., false), (0.5, true), (0.5, false)] {
        let r = blend(&g, &[e], size, round).unwrap();
        // In the section (depths y and 10 - z) the end lies at 20 - k (y - w) for y > w.
        let lean = size.powi(3) * if round { 1. / 6. - (2f64.sqrt() - 1.) / 3. } else { 1. / 12. };
        assert!((before - volume(&r).unwrap() - (20. * corner(size, round).0 - k * lean)).abs() < 1e-6);
        mesh_volume(&r, 0.01);
    }
}

/// A blend larger than the chamfer it runs into: the chamfer's short edge goes, the end is cut by both
/// faces.
#[test]
fn a_blend_uses_up_a_short_edge_at_its_end() {
    let c = 0.7;
    let g = block([0.; 3], [20., 10., 10.]);
    let g = blend(&g, &[edge_at(&g, [20., 5., 10.])], c, false).unwrap();
    let before = volume(&g).unwrap();
    let e = edge_at(&g, [10., 0., 10.]);
    for round in [true, false] {
        let r = blend(&g, &[e], 2., round).unwrap();
        // Width of the section at depth w below the top; the end lies at 20 - (c - w) down to c.
        let width = |w: f64| if round { 2. - (4. - (2. - w) * (2. - w)).sqrt() } else { 2. - w };
        // w = s^2 takes the root's steep start out of the quadrature.
        let short = quad(0., c.sqrt(), 20000, |s| (c - s * s) * width(s * s) * 2. * s);
        assert!((before - volume(&r).unwrap() - (20. * corner(2., round).0 - short)).abs() < 1e-6);
        mesh_volume(&r, 0.01);
    }
}

/// A hole so near the edge that the ball loses the top face over it and rolls on the hole's rim.
#[test]
fn a_ball_rolls_over_the_rim_of_a_hole() {
    let (r, rh, yc) = (2f64, 1.5f64, 2.8f64);
    let g = boolean(&block([0.; 3], [30., 20., 10.]), &cylinder_brep([14., yc, -1.], Z, X, rh, 12.), BoolOp::Cut).unwrap();
    let before = volume(&g).unwrap();
    let e = edge_at(&g, [3., 0., 10.]);
    let f = blend(&g, &[e], r, true).unwrap();
    // The hole meets the contact line where its rim is r away from the edge.
    let half = (rh * rh - (yc - r) * (yc - r)).sqrt();
    let section = |x: f64| {
        // Edge, rim point (w along the top), centre, contact (b down the side); less the ball's sector.
        let w = yc - (rh * rh - x * x).sqrt();
        let b = (r * r - (r - w) * (r - w)).sqrt();
        let (q, c, t) = ([w, 0.], [r, b], [0., b]);
        let area = 0.5 * ((q[0] * c[1] - c[0] * q[1]) + (c[0] * t[1] - t[0] * c[1]));
        let ang = ((c[0] - w) / r).acos();
        area - 0.5 * r * r * ang
    };
    let taken = corner(r, true).0 * (30. - 2. * half) + quad(-half, half, 2000, section);
    assert!((before - mesh_volume(&f, 1e-4) - taken).abs() < 2e-3 * taken);
    // A chamfer goes on to the hole's wall: less by the hole's part of the corner (blend_ends.rs).
    assert!(volume(&blend(&g, &[e], r, false).unwrap()).is_some());
    // A hole that all but reaches the edge itself: the round goes through it as if it was not there,
    // less by what the hole has of the corner.
    let yc = 1.52;
    let g = boolean(&block([0.; 3], [30., 20., 10.]), &cylinder_brep([14., yc, -1.], Z, X, rh, 12.), BoolOp::Cut).unwrap();
    let f = blend(&g, &[edge_at(&g, [3., 0., 10.])], r, true).unwrap();
    // Across the hole by the angle, its chord's ends being steep.
    let hole = quad(0., PI, 2000, |a| {
        let y: f64 = yc - rh * a.cos();
        let depth = if y < r { r - (r * r - (r - y) * (r - y)).sqrt() } else { 0. };
        2. * (rh * a.sin()).powi(2) * depth
    });
    let taken = corner(r, true).0 * 30. - hole;
    assert!((volume(&g).unwrap() - volume(&f).unwrap() - taken).abs() < 1e-5 * taken);
}

/// The volume a ball of radius r takes off the level edge at height z of a leaning cylinder's face, by
/// quadrature over its sections, and the ball's first and last centres. `side` is 1 outside, -1 in a
/// hole.
fn corner_taken(g: &GBrep, i: usize, side: f64, r: f64, z: f64) -> (f64, [P3; 2]) {
    let Surface::Cyl(ax, big) = &g.faces[i].surf else { unreachable!() };
    let big = *big;
    let up = if ax.z[2] > 0. { ax.z } else { mul(ax.z, -1.) };
    let x = unit(sub(Z, mul(up, up[2])));
    let x = if x[2] * side < 0. { mul(x, -1.) } else { x };
    let verts: Vec<P3> = g.faces[i].wires.iter().flatten().flat_map(|u| [g.edges[u.0].v0, g.edges[u.0].v1]).map(|v| g.verts[v].p).filter(|p| (p[2] - z).abs() < 1e-3).collect();
    // Angles from the face's middle.
    let mid = verts.iter().fold([0.; 3], |a, p| add(a, sub(*p, ax.o)));
    let mid = unit(sub(mid, mul(up, dot(mid, up))));
    assert!(dot(mid, x).abs() > 0.9);
    let fr = Ax { o: ax.o, z: up, x: mid, y: cross(up, mid) };
    let e = |t: f64| add(mul(fr.x, t.cos()), mul(fr.y, t.sin()));
    let ang: Vec<f64> = verts.iter().map(|p| { let q = sub(*p, ax.o); dot(q, fr.y).atan2(dot(q, fr.x)) }).collect();
    let (t0, t1) = ang.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |m, a| (m.0.min(*a), m.1.max(*a)));
    let off = big - side * r;
    let c = |t: f64| {
        let p = add(ax.o, mul(e(t), off));
        add(p, mul(up, (z - r - p[2]) / up[2]))
    };
    // Points c(t) + a z + b m(t), level m towards the wall, from the ball out to the cylinder.
    let m = |t: f64| mul(unit(sub(e(t), mul(Z, dot(Z, e(t))))), side);
    let flat = |p: P3| sub(p, mul(up, dot(p, up)));
    let taken = quad(t0, t1, 200, |t| {
        let h = 1e-5;
        let (dc, dm) = (mul(sub(c(t + h), c(t - h)), 0.5 / h), mul(sub(m(t + h), m(t - h)), 0.5 / h));
        let low = r * side * dot(Z, e(t));
        // Heights over the centre from the contact with the cylinder up to the top; the ball is
        // steep there: a = r - (r - low) s^2.
        quad(0., 1., 400, |s| {
            let a = r - (r - low) * s * s;
            let ball = (r * r - a * a).max(0.).sqrt();
            let (v, w) = (flat(add(mul(e(t), off), mul(Z, a))), flat(m(t)));
            let (p, q) = (dot(v, w) / dot(w, w), (dot(v, v) - big * big) / dot(w, w));
            let wall = -p + side * (p * p - q).sqrt();
            let jac = |b: f64| dot(cross(add(dc, mul(dm, b)), Z), m(t)).abs();
            (wall - ball) * jac(0.5 * (wall + ball)) * 2. * (r - low) * s
        })
    });
    (taken, [c(t0), c(t1)])
}

/// A drafted plate with rounded corners and a pocket of its shape: the corner edges are ellipses on
/// cylinders leaning with the sides, inwards and outwards.
#[test]
fn a_run_goes_round_leaning_corners() {
    let (big, r) = (3f64, 1f64);
    for draft in [10f64, -10.] {
        let g = taper(&block([0.; 3], [40., 30., 10.]), Z, draft.to_radians()).unwrap();
        let slanted: Vec<usize> = (0..g.edges.len()).filter(|&i| {
            let e = &g.edges[i];
            (g.verts[e.v0].p[2] - g.verts[e.v1].p[2]).abs() > 1.
        }).collect();
        assert_eq!(slanted.len(), 4);
        let plate = blend(&g, &slanted, big, true).unwrap();
        let pocket = boolean(&block([-20., -20., -10.], [80., 70., 15.]), &plate, BoolOp::Cut).unwrap();
        for (g, z, side) in [(plate, 10., 1.), (pocket, 5., -1.)] {
            let before = mesh_volume(&g, 1e-4);
            let top: Vec<usize> = (0..g.edges.len()).filter(|&i| {
                let e = &g.edges[i];
                matches!(e.curve, Some(Curve::Line { .. })) && [e.v0, e.v1].iter().all(|&v| (g.verts[v].p[2] - z).abs() < 1e-3 && g.verts[v].p[0] > -10. && g.verts[v].p[0] < 50.)
            }).collect();
            assert_eq!(top.len(), 4);
            let f = blend(&g, &top, r, true).unwrap();
            let mut taken = 0.;
            let mut ends: Vec<P3> = Vec::new();
            for i in (0..g.faces.len()).filter(|&i| matches!(g.faces[i].surf, Surface::Cyl(..))) {
                let (v, c) = corner_taken(&g, i, side, r, z);
                taken += v;
                ends.extend(c);
            }
            // The straight pieces run between neighbouring corners' ends, level and along x or y; the
            // outermost ones of a plate, the innermost of a pocket.
            let half = 0.5 * (90. + side * draft).to_radians();
            let area = r * r * (1. / half.tan() - (PI / 2. - half));
            let mut round = Vec::new();
            for i in 0..8 {
                for j in i + 1..8 {
                    let d = sub(ends[i], ends[j]);
                    if len(d) > 15. && d.iter().filter(|x| x.abs() < 1e-5).count() == 2 {
                        round.push(len(d));
                    }
                }
            }
            assert_eq!(round.len(), 8);
            round.sort_by(f64::total_cmp);
            taken += area * [0, 1, 4, 5].iter().map(|&k| round[k]).sum::<f64>();
            let got = before - mesh_volume(&f, 1e-4);
            assert!((got - taken).abs() < 2e-3 * taken, "draft {draft} side {side}: {got} {taken}");
            // The chamfer takes the chord instead: more than the ball.
            let c = blend(&g, &top, r, false).unwrap();
            let gone = before - mesh_volume(&c, 1e-4);
            assert!(gone > 1.5 * taken && gone < 0.5 * r * r * 170., "draft {draft} side {side}: {gone} {taken}");
        }
    }
}
