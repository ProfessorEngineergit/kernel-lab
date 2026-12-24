//! Fillets and chamfers where the solid beside them is not simple: ends whose faces first meet inside
//! the removed corner, curved walls, grooves along the edge, holes and bosses in the way. Volumes
//! against closed forms or quadrature.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude},
    geom::{P3, dist},
    gfillet::blend,
    gmass::volume,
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

fn edge_at(g: &GBrep, p: P3) -> usize {
    let d = |e: &bzk::gbrep::GEdge| {
        let c = e.curve.as_ref().unwrap();
        (0..=200).map(|k| dist(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 200.), p)).fold(f64::INFINITY, f64::min)
    };
    (0..g.edges.len()).filter(|&i| g.edges[i].curve.is_some()).min_by(|&a, &b| d(&g.edges[a]).total_cmp(&d(&g.edges[b]))).unwrap()
}

/// A mesh that is closed: the faces fit together.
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

/// The section's width at distance d from one face, and its area.
fn width(size: f64, round: bool, d: f64) -> f64 {
    if d >= size {
        0.
    } else if round {
        size - (size * size - (size - d) * (size - d)).sqrt()
    } else {
        size - d
    }
}

fn area(size: f64, round: bool) -> f64 {
    if round { (1. - PI / 4.) * size * size } else { 0.5 * size * size }
}

/// Integral over [a, b] (midpoint rule); squares take a root's steep start at a out of it.
fn quad(a: f64, b: f64, n: usize, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a).sqrt() / n as f64;
    (0..n).map(|k| { let s = h * (k as f64 + 0.5); f(a + s * s) * 2. * s }).sum::<f64>() * h
}

fn taken(g: &GBrep, e: &[usize], size: f64, round: bool) -> f64 {
    let r = blend(g, e, size, round).unwrap();
    closed(&r);
    volume(g).unwrap() - volume(&r).unwrap()
}

/// A post on the inner corner of an L-shaped floor: round the foot of its edge the floor's two flat
/// pieces and the L's two walls come between the post's sides. The floor closes under the blend.
#[test]
fn a_blend_ends_where_no_two_faces_beside_it_meet() {
    let l = [[0., 0.], [0., -10.], [10., -10.], [10., 10.], [-10., 10.], [-10., 0.]];
    let p = |[x, y]: [f64; 2], z: f64| [x, y, z];
    let mut faces: Vec<Vec<P3>> = vec![l.iter().rev().map(|&q| p(q, -5.)).collect()];
    faces.push([l[0], l[1], l[2], [10., 0.]].map(|q| p(q, 0.)).to_vec());
    faces.push([l[0], [0., 10.], l[4], l[5]].map(|q| p(q, 0.)).to_vec());
    for k in [0, 1, 4, 5] {
        let (a, b) = (l[k], l[(k + 1) % 6]);
        faces.push(vec![p(a, -5.), p(b, -5.), p(b, 0.), p(a, 0.)]);
    }
    faces.push(vec![[10., -10., -5.], [10., 10., -5.], [10., 10., 10.], [10., 0., 10.], [10., 0., 0.], [10., -10., 0.]]);
    faces.push(vec![[10., 10., -5.], [-10., 10., -5.], [-10., 10., 0.], [0., 10., 0.], [0., 10., 10.], [10., 10., 10.]]);
    faces.push(vec![[0.; 3], [10., 0., 0.], [10., 0., 10.], [0., 0., 10.]]);
    faces.push(vec![[0.; 3], [0., 0., 10.], [0., 10., 10.], [0., 10., 0.]]);
    faces.push(vec![[0., 0., 10.], [10., 0., 10.], [10., 10., 10.], [0., 10., 10.]]);
    let g = from_poly(&Solid { faces: faces.into_iter().map(|l| Face::from_loops(vec![l])).collect() });
    assert!((volume(&g).unwrap() - 2500.).abs() < 1e-9);
    let e = edge_at(&g, [0., 0., 5.]);
    let v = [g.edges[e].v0, g.edges[e].v1].into_iter().find(|&v| g.verts[v].p[2].abs() < 1e-9).unwrap();
    assert_eq!(g.edges.iter().filter(|x| x.v0 == v || x.v1 == v).count(), 6);
    for (size, round) in [(1., true), (1., false), (4., true), (4., false)] {
        assert!((taken(&g, &[e], size, round) - 10. * area(size, round)).abs() < 1e-6);
    }
}

/// The blend runs into a wall that is a cylinder, flush with the front: the wall's arc goes on down
/// the front to the blend's end.
#[test]
fn a_blend_runs_into_a_curved_wall() {
    let top = boolean(&block([17., 0., 10.], [13., 10., 10.]), &cylinder_brep([17., -1., 14.], Y, X, 5., 12.), BoolOp::Cut).unwrap();
    let g = boolean(&block([0.; 3], [30., 10., 10.]), &top, BoolOp::Fuse).unwrap();
    let e = edge_at(&g, [5., 0., 10.]);
    for (size, round) in [(0.5, true), (0.5, false), (0.9, true), (0.9, false)] {
        // At depth d below the top the wall stands at 17 + sqrt(25 - (4 + d)^2).
        let want = quad(0., size, 20000, |d| width(size, round, d) * (17. + (25. - (4. + d) * (4. + d)).sqrt()));
        assert!((taken(&g, &[e], size, round) - want).abs() < 1e-6);
    }
}

/// A slot along the last part of the edge, closer to it than the blend is wide: the blend opens
/// into the slot, along a line of the slot's wall.
#[test]
fn a_blend_opens_into_a_slot_beside_the_edge() {
    let g = boolean(&block([0.; 3], [20., 10., 10.]), &block([15., 0.5, 5.], [6., 3., 6.]), BoolOp::Cut).unwrap();
    let e = edge_at(&g, [10., 0., 10.]);
    for (size, round) in [(1., true), (1., false), (2., true), (0.4, false)] {
        let slot = if size > 0.5 { quad(0.5, size, 20000, |d| width(size, round, d)) } else { 0. };
        assert!((taken(&g, &[e], size, round) - (20. * area(size, round) - 5. * slot)).abs() < 1e-6);
    }
}

/// A chamfer over a hole is cut by the hole's wall, a chamfer beside a boss ends at its wall, which goes
/// on down to it; on both sides of a narrow bar, so that the second one finds the face's own boundary in its way.
#[test]
fn a_chamfer_crosses_holes_and_bosses() {
    let (c, w) = (1.5f64, 8f64);
    let bar = block([0.; 3], [30., w, 10.]);
    let g = boolean(&bar, &cylinder_brep([14., w / 2., -1.], Z, X, 3., 12.), BoolOp::Cut).unwrap();
    let e = [edge_at(&g, [3., 0., 10.]), edge_at(&g, [3., w, 10.])];
    // Over the hole, a strip at distance d from the edge has the hole's chord less.
    let chord = quad(1., c, 20000, |d| (c - d) * 2. * (9. - (4. - d) * (4. - d)).sqrt());
    for n in [1, 2] {
        assert!((taken(&g, &e[..n], c, false) - n as f64 * (30. * area(c, false) - chord)).abs() < 1e-6);
    }
    let g = boolean(&bar, &cylinder_brep([14., w / 2., 10.], Z, X, 3., 5.), BoolOp::Fuse).unwrap();
    let e = [edge_at(&g, [3., 0., 10.]), edge_at(&g, [3., w, 10.])];
    for n in [1, 2] {
        assert!((taken(&g, &e[..n], c, false) - n as f64 * (30. * area(c, false) - chord)).abs() < 1e-6);
    }
}

/// A ball that meets a boss's foot rolls along it: on both sides of the boss, and less is taken off
/// than along the clear edge.
#[test]
fn a_ball_rolls_along_the_foot_of_a_boss() {
    let (r, rb, w) = (1.5f64, 3f64, 8f64);
    let g = boolean(&block([0.; 3], [30., w, 10.]), &cylinder_brep([14., w / 2., 10.], Z, X, rb, 5.), BoolOp::Fuse).unwrap();
    let e = [edge_at(&g, [3., 0., 10.]), edge_at(&g, [3., w, 10.])];
    // As at a hole's rim: the ball through the foot's point at distance d and tangent to the front.
    let half = (rb * rb - (w / 2. - r) * (w / 2. - r)).sqrt();
    let section = |x: f64| {
        let d = w / 2. - (rb * rb - x * x).sqrt();
        let b = (r * r - (r - d) * (r - d)).sqrt();
        0.5 * (d * b + r * b) - 0.5 * r * r * ((r - d) / r).acos()
    };
    let one = area(r, true) * (30. - 2. * half) + 2. * (0..20000).map(|k| section(half * (k as f64 + 0.5) / 20000.)).sum::<f64>() * half / 20000.;
    for n in [1, 2] {
        let f = blend(&g, &e[..n], r, true).unwrap();
        closed(&f);
        // The rolled pieces are free-form: their volume from a fine mesh.
        let vol = |g: &GBrep| {
            let m = tessellate(g, 1e-4, 0.02).unwrap();
            m.idx.chunks_exact(3).map(|t| {
                let p = [0, 1, 2].map(|i| m.pos[t[i] as usize]);
                bzk::geom::dot(p[0], bzk::geom::cross(p[1], p[2])) / 6.
            }).sum::<f64>()
        };
        let want = n as f64 * one;
        let got = volume(&g).unwrap() - vol(&f);
        assert!((got - want).abs() < 3e-3 * want, "{got} {want}");
    }
}

/// A wall that hangs over the front as well: under it there is nothing the blend's lower line could
/// run into. Its cylinder goes on down to that line, meeting the front in an edge of its own.
#[test]
fn a_blend_ends_at_a_wall_that_hangs_over() {
    let g = boolean(&block([0.; 3], [20., 10., 10.]), &cylinder_brep([17., 3., 10.], Z, X, 5., 5.), BoolOp::Fuse).unwrap();
    let e = edge_at(&g, [5., 0., 10.]);
    for (size, round) in [(1., true), (1., false), (0.3, true), (0.3, false)] {
        let want = quad(0., size, 20000, |d| width(size, round, d) * (17. - (25. - (d - 3.) * (d - 3.)).sqrt()));
        let got = taken(&g, &[e], size, round);
        assert!((got - want).abs() < 1e-6, "{size} {round}: {got} {want}");
    }
}

/// The wall hangs over a slanted side, just above the front's own edge: the wall goes on down that edge
/// to the blend's end.
#[test]
fn a_blend_ends_at_a_wall_above_the_fronts_edge() {
    let p = [[0., 0.], [4., 0.], [6., 2.], [6., 4.], [0., 4.]];
    let foot = Profile { o: [0.; 3], n: Z, x: X, loops: vec![(0..5).map(|i| Seg2::Line { a: p[i], b: p[(i + 1) % 5] }).collect()] };
    let g = boolean(&extrude(&foot, 3.).unwrap(), &block([4., 0., 3.], [4., 4., 3.]), BoolOp::Fuse).unwrap();
    let e = edge_at(&g, [2., 0., 3.]);
    for (size, round) in [(1., true), (1., false), (0.3, true), (0.3, false)] {
        let got = taken(&g, &[e], size, round);
        assert!((got - 4. * area(size, round)).abs() < 1e-9, "{size} {round}: {got}");
    }
}
