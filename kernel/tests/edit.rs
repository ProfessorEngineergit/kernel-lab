use bzk::{
    gmass::volume,
    gplane::{Change, edit},
    gprim::box_brep,
};
#[test]
fn edit_box() {
    let z = [0., 0., 1.];
    let g = box_brep([0.; 3], [1., 0., 0.], [0., 1., 0.], z, [20., 16., 10.]);
    let a = std::f64::consts::PI / 36.;
    let d = 20. * a.tan();
    let drafted = edit(&g, &[2, 3, 4, 5], Change::Draft(z, 0., a)).unwrap();
    assert!((volume(&drafted).unwrap() - 10. * (320. - 18. * d + d * d / 3.)).abs() < 1e-6);
    assert!(edit(&g, &[0, 1], Change::Offset(-6.)).is_err());
}

#[test]
fn tilt_at_edge() {
    let g = box_brep(
        [0.; 3],
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [20., 16., 10.],
    );
    let top = g.faces.iter().position(|f| matches!(&f.surf,bzk::geom::Surface::Plane(ax) if ax.o[2]==10. && ax.z[2].abs()==1.)).unwrap();
    let n = bzk::geom::unit([-0.2, 0., 1.]);
    let moved = edit(&g, &[top], Change::Planes(vec![([0., 0., 10.], n)])).unwrap();
    assert!((volume(&moved).unwrap() - 20. * 16. * 12.).abs() < 1e-6);
    assert!(edit(&g, &[top], Change::Planes(vec![])).is_err());
    assert!(edit(&g, &[top], Change::Planes(vec![([0.; 3], [0.; 3])])).is_err());
}

#[test]
fn frame_draft() {
    use bzk::gplane::taper_frame;
    let z = [0., 0., 1.];
    let prism =
        |x, y, w, h, depth| box_brep([x, y, 0.], [1., 0., 0.], [0., 1., 0.], z, [w, h, depth]);
    let outer = prism(0., 0., 12., 8., 5.);
    let hole = prism(3., 2., 6., 4., 5.);
    let angle = 5_f64.to_radians();
    for axis in [z, [0., 0., -1.]] {
        for a in [angle, -angle] {
            let frame = taper_frame(&outer, std::slice::from_ref(&hole), axis, a).unwrap();
            assert_eq!(frame.faces.len(), 10);
            assert_eq!(frame.shells, vec![(0..10).collect::<Vec<_>>()]);
            assert!((volume(&frame).unwrap() - 5. * (72. - 150. * a.tan())).abs() < 1e-8);
        }
    }
    let slot = |x| prism(x, 2., 3., 4., 5.);
    assert!(taper_frame(&outer, &[slot(2.), slot(7.)], z, angle).is_ok());
    assert!(taper_frame(&outer, &[slot(2.), slot(5.5)], z, angle).is_err());
    assert!(taper_frame(&outer, &[slot(0.5)], z, angle).is_err());
    assert!(taper_frame(&outer, &[prism(3., 2., 6., 4., 4.)], z, angle).is_err());
}
