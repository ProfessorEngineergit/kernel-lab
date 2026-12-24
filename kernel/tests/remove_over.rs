//! Faces removed where the gap's end lies on more than one other face.

use bzk::gbool::{BoolOp, boolean};
use bzk::gbrep::GBrep;
use bzk::geom::dist;
use bzk::gmass::{props, volume};
use bzk::gprim::{box_brep, cylinder_brep};

type P3 = [f64; 3];

const X: P3 = [1., 0., 0.];
const Y: P3 = [0., 1., 0.];
const Z: P3 = [0., 0., 1.];

fn vol(g: &GBrep) -> f64 {
    volume(g).or_else(|| props(g).map(|p| p.volume)).unwrap()
}

/// The edges whose middles are nearest the points.
fn edges(g: &GBrep, at: &[P3]) -> Vec<usize> {
    let mid = |e: usize| g.edges[e].curve.as_ref().map_or([1e9; 3], |c| c.at(0.5 * (g.edges[e].t0 + g.edges[e].t1)));
    at.iter().map(|p| (0..g.edges.len()).min_by(|&a, &b| dist(mid(a), *p).total_cmp(&dist(mid(b), *p))).unwrap()).collect()
}

fn cylinders(g: &GBrep) -> Vec<usize> {
    (0..g.faces.len()).filter(|&f| matches!(g.faces[f].surf, bzk::geom::Surface::Cyl(..))).collect()
}

/// A boss that stands half beside its base: the foot of its round lies on the base's top and on the boss's own
/// underside.
#[test]
fn a_round_over_the_base_s_border() {
    let base = box_brep([0.; 3], X, Y, Z, [40., 30., 10.]);
    let boss = box_brep([-1., 5., 10.], X, Y, Z, [10., 8., 6.]);
    let round = bzk::gfillet::blend(&boss, &edges(&boss, &[[-1., 5., 13.]]), 2., true).unwrap();
    let g = boolean(&base, &round, BoolOp::Fuse).unwrap();
    let h = bzk::gedit::remove(&g, &cylinders(&g)).unwrap();
    assert!((vol(&h) - (12000. + 480.)).abs() < 1e-8, "{}", vol(&h));
    assert_eq!(h.faces.len(), g.faces.len() - 1);
}

/// A rounded corner with a bevel round the top: without the round the bevel's cone goes on to both walls.
#[test]
fn a_round_under_a_bevel() {
    let (r, c) = (4., 1.5);
    let b = box_brep([0.; 3], X, Y, Z, [20., 20., 12.]);
    let b = bzk::gfillet::blend(&b, &edges(&b, &[[0., 0., 6.]]), r, true).unwrap();
    let g = bzk::gfillet::blend(&b, &edges(&b, &[[12., 0., 12.]]), c, false).unwrap();
    let h = bzk::gedit::remove(&g, &cylinders(&g)).unwrap();
    // What the round took away below the bevel comes back, but for what lies beyond the cone.
    let n = 400_000;
    let deep = r * (2f64.sqrt() - 1.);
    let beyond: f64 = (0..n)
        .map(|k| {
            let q = r + deep * (k as f64 + 0.5) / n as f64;
            // The square's corner outside the circle of radius q about its inner corner.
            let x = (q * q - r * r).sqrt();
            let half = (r / q).acos();
            let inside = r * x + 0.5 * q * q * (std::f64::consts::FRAC_PI_2 - 2. * half);
            (r * r - inside) * deep / n as f64
        })
        .sum();
    let want = vol(&g) + (12. - c) * r * r * (1. - std::f64::consts::FRAC_PI_4) - beyond;
    assert!((vol(&h) - want).abs() < 1e-7, "{} for {want}", vol(&h));
}

/// A groove right through: the flat face is one again.
#[test]
fn a_groove_through_a_flat_face() {
    let b = box_brep([0.; 3], X, Y, Z, [20., 10., 8.]);
    let g = boolean(&b, &cylinder_brep([9., -1., 8.], Y, X, 2., 12.), BoolOp::Cut).unwrap();
    let h = bzk::gedit::remove(&g, &cylinders(&g)).unwrap();
    assert!((vol(&h) - 1600.).abs() < 1e-9, "{}", vol(&h));
    assert_eq!(h.faces.len(), 6);
}
