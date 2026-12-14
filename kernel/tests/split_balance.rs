use bzk::{
    gbool::{BoolOp, boolean},
    geom::Curve,
    gprim::cylinder_brep,
    gsplit::split_plane,
};

#[test]
fn a_small_gap_matters_when_the_wall_is_thin() {
    // At a half-height cut the bottom piece's reference point moves
    // by 2.5 mm. A circular gap of 0.00001 mm at radius 10 changes
    // the integral by roughly 2*pi*10*0.00001*2.5/3 cubic millimetres.
    // That is over 8 ppm of the thin tube, below 1 ppm of the thick one.
    let z = [0., 0., 1.];
    let x = [1., 0., 0.];
    for bore in [5.0, 9.9] {
        let outer = cylinder_brep([0.; 3], z, x, 10., 10.);
        let hole = cylinder_brep([0., 0., -1.], z, x, bore, 12.);
        let mut tube = boolean(&outer, &hole, BoolOp::Cut).unwrap();
        let cut = |g: &bzk::gbrep::GBrep| split_plane(g, [0., 0., 5.], z);
        assert!(cut(&tube).is_ok());
        let mut changed = false;
        for e in &mut tube.edges {
            if let Some(Curve::Circle { ax, r }) = &mut e.curve {
                if ax.o[2].abs() < 1e-9 && (*r - 10.).abs() < 1e-9 {
                    *r += 1e-5;
                    e.tol = 1.5e-5;
                    changed = true;
                }
            }
        }
        assert!(changed);
        tube.fix_tolerances();
        let error = cut(&tube).err();
        if bore > 9. {
            assert_eq!(
                error.as_deref(),
                Some("split: volume depends on the reference point")
            );
        } else {
            assert_eq!(error, None);
        }
    }
}
