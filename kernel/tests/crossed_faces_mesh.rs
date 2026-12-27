//! What is drawn of a solid with faces whose boundary crosses itself.
use bzk::{
    geom::{Curve, cross, dist, len, mul, sub},
    gbrep::GBrep,
    gprim::box_brep,
    tess::tessellate_drawable,
};

/// A box with two of its upper corners exchanged: its top and one side are bow ties.
fn twisted() -> GBrep {
    let mut g = box_brep([0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [1.; 3]);
    let at = |g: &GBrep, p: [f64; 3]| g.verts.iter().position(|v| dist(v.p, p) < 1e-9).unwrap();
    let (a, b) = (at(&g, [0., 1., 1.]), at(&g, [1., 1., 1.]));
    (g.verts[a].p, g.verts[b].p) = (g.verts[b].p, g.verts[a].p);
    for e in &mut g.edges {
        let (p, q) = (g.verts[e.v0].p, g.verts[e.v1].p);
        let l = dist(p, q);
        (e.curve, e.t0, e.t1) = (Some(Curve::Line { p, d: mul(sub(q, p), 1. / l) }), 0., l);
    }
    g
}

#[test]
fn a_crossed_face_is_drawn_and_hides_no_other() {
    let g = twisted();
    let (m, left) = tessellate_drawable(&g, 0.1, 0.3).unwrap();
    assert!(left.is_empty(), "not drawn: {left:?}");
    let mut area = vec![0.; g.faces.len()];
    for (t, &f) in m.idx.chunks_exact(3).zip(&m.tri_face) {
        let [a, b, c] = [t[0], t[1], t[2]].map(|i| m.pos[i as usize]);
        area[f as usize] += len(cross(sub(b, a), sub(c, a))) / 2.;
    }
    assert!(area.iter().all(|&a| a > 0.4), "{area:?}");
    // Both halves of the bow tie at the top, a quarter each.
    assert_eq!(area.iter().filter(|&&a| (a - 0.5).abs() < 1e-6).count(), 2, "{area:?}");
}
