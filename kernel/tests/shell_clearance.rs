use bzk::{
    gbool::{BoolOp, boolean},
    geom::Surface,
    gprim::cylinder_brep,
    gshell::shell,
};

#[test]
fn the_offset_bore_must_stay_inside_the_outer_wall() {
    let cylinder = |x, z, r, h| cylinder_brep([x, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r, h);
    for x in [0.0, 1.0] {
        let tube = boolean(
            &cylinder(0.0, 0.0, 6.0, 10.0),
            &cylinder(x, -1.0, 2.0, 12.0),
            BoolOp::Cut,
        )
        .unwrap();
        let top = tube
            .faces
            .iter()
            .position(|f| matches!(f.surf,Surface::Plane(a) if a.o[2]==10.0))
            .unwrap();
        let limit = (6.0 - 2.0 - x) / 2.0;
        assert!(shell(&tube, &[top], limit - 0.1).is_ok());
        assert!(shell(&tube, &[top], limit).is_err());
        assert!(shell(&tube, &[top], limit + 0.1).is_err());
    }
}
