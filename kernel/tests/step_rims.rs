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
