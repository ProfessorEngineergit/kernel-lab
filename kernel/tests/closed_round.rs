use bzk::{gmass, gprim, stepin, stepout};
#[test]
fn sphere_seam_round_trip() {
    let g = gprim::sphere_brep([1., 2., 3.], [0., 1., 0.], [1., 0., 0.], 4.);
    let recovered = stepin::import(stepout::export(&g).as_bytes()).unwrap();
    assert!((gmass::volume(&recovered).unwrap() - 256. * std::f64::consts::PI / 3.).abs() < 1e-6);
}
#[test]
fn torus_seams_round_trip() {
    let frame = bzk::geom::Ax::new([1., 2., 3.], [0., 1., 0.], Some([1., 0., 0.]));
    let mut g = gprim::torus_brep(frame, 8., 1.5);
    let recovered = stepin::import(stepout::export(&g).as_bytes()).unwrap();
    assert!((gmass::volume(&recovered).unwrap() - 36. * std::f64::consts::PI.powi(2)).abs() < 1e-6);
    g.edges[0].curve = Some(bzk::geom::Curve::Circle { ax: frame, r: 9. });
    assert!(stepin::import(stepout::export(&g).as_bytes()).is_err());
}
