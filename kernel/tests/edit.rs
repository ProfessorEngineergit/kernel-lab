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
