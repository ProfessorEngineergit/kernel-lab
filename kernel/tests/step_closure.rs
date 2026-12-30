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

#[test]
fn a_thin_slice_can_expose_a_gap_too_small_to_detect_on_the_whole_box() {
    let mut g = box_brep(
        [0.0; 3],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [10.0; 3],
    );
    let cut =
        |body: &bzk::gbrep::GBrep| bzk::gsplit::split_plane(body, [0.0, 0.0, 9.9], [0.0, 0.0, 1.0]);
    assert!(cut(&g).is_ok());
    g.faces[1].surf = Surface::Plane(Ax::new([0.0, 0.0, 10.0], [1e-6, 0.0, 1.0], None));
    let imported = stepin::import(stepout::export(&g).as_bytes()).unwrap();
    assert_eq!(
        cut(&imported).err().as_deref(),
        Some("split: shell closure exceeds tolerance")
    );
}

#[test]
fn a_detached_circular_boundary_is_no_closed_seam() {
    let mut g = bzk::gprim::cylinder_brep([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 10.0, 15.0);
    let read = |g: &bzk::gbrep::GBrep| stepin::import(stepout::export(g).as_bytes());
    assert!(read(&g).is_ok());
    // The gaps at opposite ends cancel in the shell's net vector area.
    let Surface::Cyl(_, radius) = &mut g.faces[0].surf else {
        unreachable!()
    };
    *radius += 0.001;
    // Read with its gap: the edges say how wide it is.
    let wide = read(&g).unwrap().edges.iter().map(|e| e.tol).fold(0.0, f64::max);
    assert!(wide >= 0.001, "{wide}");
    let Surface::Cyl(_, radius) = &mut g.faces[0].surf else {
        unreachable!()
    };
    *radius += 0.1;
    assert!(read(&g).is_err());
}

/// A block whose one side starts all but at rest, as an involute does on its base circle.
fn from_rest() -> bzk::gbrep::GBrep {
    use bzk::gcreate::{Profile, Seg2, extrude};
    let (a, b, c) = ([0.0, 0.0], [6.0, 2.0], [0.0, 8.0]);
    let l = vec![Seg2::Spline { poles: vec![a, [1e-7, 0.0], [4.0, 0.4], b] }, Seg2::Line { a: b, b: c }, Seg2::Line { a: c, b: a }];
    extrude(&Profile { o: [0.0; 3], n: [0.0, 0.0, 1.0], x: [1.0, 0.0, 0.0], loops: vec![l] }, 5.0).unwrap()
}

#[test]
fn a_side_that_starts_at_rest_is_read_back() {
    let g = from_rest();
    let r = stepin::import(stepout::export(&g).as_bytes()).unwrap();
    let v = |g| bzk::gmass::props(g).unwrap().volume;
    assert_eq!(r.faces.len(), g.faces.len());
    assert!((v(&r) / v(&g) - 1.0).abs() < 1e-9, "{} {}", v(&r), v(&g));
}
