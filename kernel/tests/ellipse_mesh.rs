use bzk::{
    geom::{Curve, Surface, cross, dist, dot, len, sub, unit},
    gprim::cylinder_brep,
    tess::tessellate_labeled,
};

#[test]
fn eccentric_rims_meet_both_chord_and_tangent_limits() {
    let z = [0., 0., 1.];
    let mut body = cylinder_brep([0.; 3], z, [1., 0., 0.], 20., 3.);
    for edge in &mut body.edges {
        if let Some(Curve::Circle { ax, r }) = edge.curve {
            edge.curve = Some(Curve::Ellipse { ax, a: r, b: 2. });
        }
    }
    let base = body.edges[0].curve.clone().unwrap();
    body.faces[0].surf = Surface::Extrusion(Box::new(base), z);

    for deflection in [0.001, 0.1] {
        let angle = 0.2;
        let mesh = tessellate_labeled(&body, deflection, angle, f64::INFINITY, None).unwrap();
        let mut sag = 0_f64;
        let mut turn = 0_f64;
        let mut length = 0.;
        for (&(a, b), &(ei, t0, t1)) in &mesh.seg_edge {
            let Some(curve @ Curve::Ellipse { .. }) = &body.edges[ei as usize].curve else {
                continue;
            };
            let (a, b) = (mesh.pos[a as usize], mesh.pos[b as usize]);
            for i in 1..8 {
                let p = curve.at(t0 + (t1 - t0) * i as f64 / 8.);
                sag = sag.max(len(cross(sub(p, a), sub(b, a))) / dist(a, b));
            }
            let tangent = |t| unit(curve.d1(t).1);
            turn = turn.max(dot(tangent(t0), tangent(t1)).clamp(-1., 1.).acos());
            length += (t1 - t0).abs();
        }
        assert!((length - 2. * std::f64::consts::TAU).abs() < 1e-10);
        assert!(sag <= deflection, "sag {sag} exceeds {deflection}");
        assert!(turn <= angle, "turn {turn} exceeds {angle}");
    }
}
