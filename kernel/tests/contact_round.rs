//! A block's flat top goes over into a round; another block's side lies in the plane of that top and
//! ends just beyond the line where the round begins, a few hundredths beside it.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    geom::{P3, dist},
    gfillet::blend,
    gmass::volume,
    gprim::box_brep,
};

const R: f64 = 2.;

fn block(p: P3, l: P3) -> GBrep {
    box_brep(p, [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], l)
}

fn edge_at(g: &GBrep, p: P3) -> usize {
    let mid = |e: &bzk::gbrep::GEdge| e.curve.as_ref().unwrap().at(0.5 * (e.t0 + e.t1));
    (0..g.edges.len()).min_by(|&a, &b| dist(mid(&g.edges[a]), p).total_cmp(&dist(mid(&g.edges[b]), p))).unwrap()
}

#[test]
fn a_block_ends_just_beyond_a_tangent_line() {
    let g = block([0.; 3], [20., 14., 10.]);
    let g = blend(&g, &[edge_at(&g, [20., 7., 10.])], R, true).unwrap();
    let v = volume(&g).unwrap();
    for e in [0.3, 0.05, 0.0106] {
        let b = block([5., 3., 4.], [13. + e, 5., 6.]);
        // Of the second block, what stands out of the first: beside the round, up to the plane of the top.
        let f = |x: f64| 0.5 * (x * (R * R - x * x).sqrt() + R * R * (x / R).asin());
        let out = 5. * (R * e - f(e));
        let vb = volume(&b).unwrap();
        for (op, want) in [(BoolOp::Fuse, v + out), (BoolOp::Cut, v - vb + out), (BoolOp::Common, vb - out)] {
            let r = boolean(&g, &b, op).unwrap_or_else(|x| panic!("{op:?} {e}: {x}"));
            let got = volume(&r).unwrap();
            assert!((got - want).abs() < 1e-7, "{op:?} {e}: {got} {want}");
        }
    }
}
