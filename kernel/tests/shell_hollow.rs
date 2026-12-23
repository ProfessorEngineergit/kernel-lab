//! Shells whose wall is thicker than a feature, so that the hollow's walls meet otherwise than the
//! solid's faces do, against volumes in closed form. The hollow is what keeps t from the kept
//! faces; at a smooth edge to the opening the wall ends straight across it.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    geom::{P3, Surface, dist},
    gfillet::blend,
    gmass::volume,
    gprim::{box_brep, cylinder_brep},
    gshell::shell,
};
use std::f64::consts::PI;

const X: P3 = [1.0, 0.0, 0.0];
const Y: P3 = [0.0, 1.0, 0.0];
const Z: P3 = [0.0, 0.0, 1.0];

fn block(lo: P3, hi: P3) -> GBrep {
    box_brep(lo, X, Y, Z, [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]])
}

fn cut(a: &GBrep, b: &GBrep) -> GBrep {
    boolean(a, b, BoolOp::Cut).unwrap()
}

fn top(g: &GBrep, z: f64) -> usize {
    g.faces.iter().position(|f| matches!(f.surf, Surface::Plane(a) if a.z[2].abs() > 0.999 && (a.o[2] - z).abs() < 1e-9)).unwrap()
}

/// The shell open at the height z has lost `hollow` of the solid's volume.
fn check(g: &GBrep, z: f64, t: f64, hollow: f64) {
    let s = shell(g, &[top(g, z)], t).unwrap();
    let (v, want) = (volume(&s).unwrap(), volume(g).unwrap() - hollow);
    assert!((v - want).abs() < 1e-6 * want, "{v} instead of {want}");
    assert_eq!(s.solids.len(), 1);
}

/// A plate 20 x 10 x 6 with two bores of radius 1, 3 apart.
fn bored() -> GBrep {
    let bore = |x: f64| cylinder_brep([x, 5.0, -1.0], Z, X, 1.0, 8.0);
    cut(&cut(&block([0.0; 3], [20.0, 10.0, 6.0]), &bore(8.0)), &bore(11.0))
}

/// The two discs of radius 2 that the bores take from the hollow, less what they share.
fn discs() -> f64 {
    8.0 * PI - (8.0 * 0.75_f64.acos() - 1.5 * 7.0_f64.sqrt())
}

/// The edge along Y through the point.
fn edge(g: &GBrep, p: P3) -> usize {
    let mid = |e: &bzk::gbrep::GEdge| e.curve.as_ref().unwrap().at(0.5 * (e.t0 + e.t1));
    g.edges.iter().position(|e| dist(mid(e), p) < 1e-9).unwrap()
}

#[test]
fn walls_of_two_bores_grow_into_each_other() {
    check(&bored(), 6.0, 1.0, (18.0 * 8.0 - discs()) * 5.0);
}

#[test]
fn a_step_lower_than_the_wall_is_used_up() {
    let g = cut(&block([0.0; 3], [20.0, 10.0, 8.0]), &block([-1.0, -1.0, -1.0], [5.0, 11.0, 0.5]));
    // Beside the step the hollow's floor falls by half in an arc round the step's inner edge.
    let arc = PI / 6.0 - 3.0_f64.sqrt() / 8.0;
    check(&g, 8.0, 1.0, (18.0 * 7.0 - 4.0 * 0.5 - arc) * 8.0);
}

#[test]
fn a_neck_thinner_than_two_walls_parts_the_hollow() {
    let g = cut(&block([0.0; 3], [20.0, 10.0, 6.0]), &block([9.0, -1.0, -1.0], [11.0, 4.25, 7.0]));
    let g = cut(&g, &block([9.0, 5.75, -1.0], [11.0, 11.0, 7.0]));
    let u: f64 = 0.75;
    let tongue = 2.0 * (u - 0.5 * (u * (1.0 - u * u).sqrt() + u.asin()));
    check(&g, 6.0, 1.0, 2.0 * (7.0 * 8.0 + tongue) * 5.0);
}

#[test]
fn a_round_at_the_opening_ends_in_a_rib() {
    let g = bored();
    let g = blend(&g, &[edge(&g, [20.0, 5.0, 6.0])], 2.0, true).unwrap();
    let corner = 2.0 - PI / 4.0;
    check(&g, 6.0, 1.0, (18.0 * 8.0 - discs()) * 5.0 - corner * 8.0);
}

#[test]
fn no_room_for_a_hollow_is_refused() {
    let g = bored();
    let f = top(&g, 6.0);
    assert!(shell(&g, &[f], 6.5).is_err());
    assert!(shell(&g, &[f], 5.0).is_err());
}
