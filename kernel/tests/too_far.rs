//! Sizes that do not fit are refused, not answered with some other solid.
use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gedit::{Edit, edit},
    geom::{P3, Surface, dist},
    gfillet::blend,
    gprim::{box_brep, cylinder_brep},
};

const X: P3 = [1., 0., 0.];
const Y: P3 = [0., 1., 0.];
const Z: P3 = [0., 0., 1.];

fn edge_at(g: &GBrep, p: P3) -> usize {
    let d = |e: &bzk::gbrep::GEdge| {
        let c = e.curve.as_ref().unwrap();
        (0..=64).map(|k| dist(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 64.), p)).fold(f64::INFINITY, f64::min)
    };
    (0..g.edges.len()).filter(|&i| g.edges[i].curve.is_some()).min_by(|&a, &b| d(&g.edges[a]).total_cmp(&d(&g.edges[b]))).unwrap()
}

#[test]
fn a_blend_larger_than_its_faces() {
    let b = box_brep([0.; 3], X, Y, Z, [20., 20., 15.]);
    let e = edge_at(&b, [10., 0., 15.]);
    for fillet in [true, false] {
        assert!(blend(&b, &[e], 14., fillet).is_ok());
        for r in [16., 25., 500.] {
            assert!(blend(&b, &[e], r, fillet).is_err(), "{r} {fillet}");
        }
    }
}

#[test]
fn a_blind_hole_wider_than_the_block() {
    let b = box_brep([-15., -15., 0.], X, Y, Z, [30., 30., 10.]);
    let h = boolean(&b, &cylinder_brep([0., 0., 4.], Z, X, 5., 12.), BoolOp::Cut).unwrap();
    let wall = h.faces.iter().position(|f| matches!(f.surf, Surface::Cyl(..))).unwrap();
    let to = |r: f64| edit(&h, &[wall], Edit::Offset(5. - r));
    assert!(to(7.).is_ok() && to(3.).is_ok());
    assert!(to(100.).is_err());
}
