//! Flat faces moved so far that the solid's arrangement around them changes.

use bzk::gbrep::GBrep;
use bzk::gedit::{Edit, edit};
use bzk::geom::*;
use bzk::gmass::props;

/// A block with walls leaning in at 45 degrees towards its top at height h, and one of its upright
/// edges cut by the upright plane x + y = 9.
fn stump(h: f64) -> GBrep {
    let mut g = bzk::gprim::box_brep([-20.0, -20.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [40.0, 40.0, h]);
    for n in [[1.0, 0.0, 1.0], [-1.0, 0.0, 1.0], [0.0, 1.0, 1.0], [0.0, -1.0, 1.0]] {
        g = bzk::gsplit::split_plane(&g, mul(n, 7.5), unit(n)).unwrap().0;
    }
    bzk::gsplit::split_plane(&g, [4.5, 4.5, 0.0], unit([1.0, 1.0, 0.0])).unwrap().0
}

fn top(g: &GBrep, h: f64) -> usize {
    (0..g.faces.len()).find(|&f| matches!(&g.faces[f].surf, Surface::Plane(a) if a.z[2].abs() > 1.0 - 1e-9 && (a.o[2] - h).abs() < 1e-9)).unwrap()
}

/// From z = 10 to z = h the section is a square of side 2 (15 - z), without the corner beyond the plane.
fn above_ten(h: f64) -> f64 {
    let cube = |s: f64| s * s * s;
    let (a, b) = (10.0, 2.0 * (15.0 - h));
    let corner = |z: f64| cube((2.0 * (15.0 - z) - 9.0).max(0.0));
    (cube(a) - cube(b)) / 6.0 - (corner(10.0) - corner(h)) / 12.0
}

fn volume(g: &GBrep) -> f64 {
    assert_eq!(g.solids.len(), 1);
    props(g).unwrap().volume
}

#[test]
fn an_edge_of_the_face_goes() {
    let g = stump(10.0);
    // At a height of 10.5 the leaning walls meet before they reach the upright one.
    for d in [0.25, 1.0, 3.0] {
        let h = edit(&g, &[top(&g, 10.0)], Edit::Offset(d)).unwrap();
        let (is, want) = (volume(&h) - volume(&g), above_ten(10.0 + d));
        assert!((is - want).abs() < 1e-7 * want, "{d}: {is} for {want}");
        assert_eq!(h.faces[top(&h, 10.0 + d)].wires[0].len(), if d > 0.5 { 4 } else { 5 });
        assert_eq!(h.faces.len(), 7);
    }
}

#[test]
fn an_edge_of_the_face_comes() {
    let g = stump(13.0);
    let h = edit(&g, &[top(&g, 13.0)], Edit::Offset(-3.0)).unwrap();
    let want = volume(&stump(10.0));
    assert!((volume(&h) - want).abs() < 1e-7 * want);
    assert_eq!(h.faces[top(&h, 10.0)].wires[0].len(), 5);
}

#[test]
fn a_face_that_would_vanish_is_refused() {
    let g = stump(10.0);
    assert!(edit(&g, &[top(&g, 10.0)], Edit::Offset(6.0)).is_err());
}

/// A plate with a ring-shaped recess round a boss as high as the plate, and a bore through the boss.
fn recess(boss: f64) -> GBrep {
    use bzk::gbool::{BoolOp, boolean};
    let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let rod = |r: f64, lo: f64, hi: f64| bzk::gprim::cylinder_brep([0.0, 0.0, lo], z, x, r, hi - lo);
    let ring = boolean(&rod(7.0, 8.0, 10.0), &rod(4.0, 7.0, 11.0), BoolOp::Cut).unwrap();
    let plate = boolean(&rod(12.0, 0.0, 10.0), &ring, BoolOp::Cut).unwrap();
    let plate = if boss < 10.0 { boolean(&plate, &rod(4.0, boss, 11.0), BoolOp::Cut).unwrap() } else { plate };
    boolean(&plate, &rod(2.0, -1.0, 11.0), BoolOp::Cut).unwrap()
}

#[test]
fn a_recess_round_a_boss_is_filled_once() {
    let full = 10.0 * std::f64::consts::PI * (144.0 - 4.0);
    for boss in [10.0, 9.0] {
        let g = recess(boss);
        let wall = (0..g.faces.len()).find(|&f| matches!(g.faces[f].surf, Surface::Cyl(_, r) if (r - 7.0).abs() < 1e-9)).unwrap();
        match bzk::gedit::remove(&g, &[wall]) {
            // Without the wall only the filled recess is left; the bore goes on up through it or ends
            // where the boss did.
            Ok(h) => {
                let above = std::f64::consts::PI * 4.0 * (10.0 - boss);
                let v = volume(&h);
                assert!((v - full).abs() < 1e-7 * full || (v - full - above).abs() < 1e-7 * full, "{boss}: {v} for {full}");
            }
            Err(e) => assert!(boss < 10.0, "{e}"),
        }
    }
}
