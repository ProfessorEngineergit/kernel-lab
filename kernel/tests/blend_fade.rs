//! Rounds and the mitre they meet in: a blend along that mitre runs out in a point, and one of the
//! rounds can be taken away again.

use bzk::{
    gbrep::GBrep,
    geom::{P3, Surface, cross, dist, dot},
    gfillet::blend,
    gmass::volume,
    gprim::box_brep,
    tess::tessellate,
};
use std::f64::consts::PI;

const L: P3 = [20., 14., 10.];
const R: f64 = 2.;

fn edge_at(g: &GBrep, p: P3) -> usize {
    let d = |e: &bzk::gbrep::GEdge| {
        let c = e.curve.as_ref().unwrap();
        (0..=200).map(|k| dist(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 200.), p)).fold(f64::INFINITY, f64::min)
    };
    (0..g.edges.len()).filter(|&i| g.edges[i].curve.is_some()).min_by(|&a, &b| d(&g.edges[a]).total_cmp(&d(&g.edges[b]))).unwrap()
}

/// A block with two rounds at its foot that meet in a mitre at the origin.
fn mitred() -> GBrep {
    let g = box_brep([0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], L);
    blend(&g, &[edge_at(&g, [10., 0., 0.]), edge_at(&g, [0., 7., 0.])], R, true).unwrap()
}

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

/// The edge above the mitre goes on along it, between the two rounds, until these run into the floor:
/// there the blend ends in a point. Volumes by quadrature over what a ball inside the block cannot
/// reach. From 1.0 on the ball rolls beyond the mitre's centre of curvature.
#[test]
fn a_blend_runs_out_between_two_rounds() {
    let g = mitred();
    for (r, v) in [(0.5, 2771.083324), (1., 2769.586026), (1.5, 2767.083321), (1.9, 2764.353301)] {
        let b = blend(&g, &[edge_at(&g, [0., 0., 6.])], r, true).unwrap();
        closed(&b);
        // The blend is a spline face: its volume by a fine mesh.
        let m = tessellate(&b, 1e-5, 0.05).unwrap();
        let got: f64 = m.idx.chunks_exact(3).map(|t| dot(m.pos[t[0] as usize], cross(m.pos[t[1] as usize], m.pos[t[2] as usize])) / 6.).sum();
        assert!((got - v).abs() < 2e-3, "{r}: {got} {v}");
    }
    // The rounds are too tight for it.
    assert!(blend(&g, &[edge_at(&g, [0., 0., 6.])], 2.5, true).is_err());
}

/// Without one of the rounds its neighbour goes on to the wall.
#[test]
fn a_round_leaves_a_mitre() {
    let g = mitred();
    let f = (0..g.faces.len()).find(|&f| matches!(&g.faces[f].surf, Surface::Cyl(a, _) if a.z[0].abs() > 0.9)).unwrap();
    let b = bzk::gedit::remove(&g, &[f]).unwrap();
    closed(&b);
    let v = L[0] * L[1] * L[2] - (1. - PI / 4.) * R * R * L[1];
    assert!((volume(&b).unwrap() - v).abs() < 1e-8 * v, "{} {v}", volume(&b).unwrap());
}
