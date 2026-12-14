use bzk::{
    geom::{Ax, Surface},
    gprim::box_brep,
    stepin, stepout,
};

#[test]
fn a_tilted_lid_cannot_be_healed_by_increasing_edge_tolerances() {
    for offset in [0.0, 10000.0] {
        let mut g = box_brep(
            [offset; 3],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [10.0; 3],
        );
        let read = |g: &bzk::gbrep::GBrep| stepin::import(stepout::export(g).as_bytes());
        assert!(read(&g).is_ok());
        // The edges still form a horizontal square. At its far side
        // the supporting plane misses that square by 0.01 mm.
        g.faces[1].surf = Surface::Plane(Ax::new(
            [offset, offset, offset + 10.0],
            [0.001, 0.0, 1.0],
            None,
        ));
        assert_eq!(
            read(&g).err().as_deref(),
            Some("STEP: shell closure exceeds tolerance")
        );
    }
}
