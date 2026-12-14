use bzk::{geom::Curve, gprim::cylinder_brep, stepin, stepout};

#[test]
fn an_existing_cylinder_seam_keeps_both_rims_whole() {
    let cylinder = cylinder_brep([1., 2., 3.], [0., 1., 0.], [1., 0., 0.], 10., 10.);
    let read = stepin::import(stepout::export(&cylinder).as_bytes()).unwrap();
    let circles: Vec<_> = read
        .edges
        .iter()
        .filter(|e| matches!(e.curve, Some(Curve::Circle { .. })))
        .collect();
    assert_eq!(circles.len(), 2);
    for e in circles {
        assert_eq!(e.v0, e.v1);
        assert!((e.t1 - e.t0 - std::f64::consts::TAU).abs() < 1e-10);
    }
}

#[test]
fn an_existing_extrusion_seam_keeps_elliptical_rims_whole() {
    use bzk::geom::Surface;
    let axis = [0., 0., 1.];
    let mut g = cylinder_brep([0.; 3], axis, [1., 0., 0.], 5., 3.);
    for edge in &mut g.edges {
        if let Some(Curve::Circle { ax, r }) = edge.curve {
            edge.curve = Some(Curve::Ellipse { ax, a: r, b: 2. });
        }
    }
    let base = g.edges[0].curve.clone().unwrap();
    g.faces[0].surf = Surface::Extrusion(Box::new(base), axis);
    let read = stepin::import(stepout::export(&g).as_bytes()).unwrap();
    let rims: Vec<_> = read
        .edges
        .iter()
        .filter(|e| matches!(e.curve, Some(Curve::Ellipse { .. })))
        .collect();
    assert_eq!(rims.len(), 2);
    assert!(rims.iter().all(|e| e.v0 == e.v1));
}
