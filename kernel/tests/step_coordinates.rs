use bzk::{gmass::volume, gprim::box_brep, stepin, stepout};

#[test]
fn missing_coordinates_must_not_move_a_box_wall_to_zero() {
    let g = box_brep(
        [1., 0., 0.],
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [4., 3., 4.],
    );
    let src = stepout::export(&g);
    let read = |s: &str| stepin::import(s.as_bytes());
    assert!((volume(&read(&src).unwrap()).unwrap() - 48.).abs() < 1e-8);
    for replacement in ["$,", "", "1.E999,", "1.,2.,"] {
        let bad = src.replace(
            "CARTESIAN_POINT('',(1.,",
            &format!("CARTESIAN_POINT('',({replacement}"),
        );
        assert_ne!(bad, src);
        if let Ok(body) = read(&bad) {
            panic!("accepted {replacement:?} with volume {:?}", volume(&body));
        }
    }
    for ratios in ["1.,0.", "1.,$,0.", "0.,0.,0.", "1.E999,0.,0."] {
        let bad = src.replace(
            "DIRECTION('',(1.,0.,0.))",
            &format!("DIRECTION('',({ratios}))"),
        );
        assert_ne!(bad, src);
        assert!(read(&bad).is_err());
    }
}

fn cylinder() -> String {
    stepout::export(&bzk::gprim::cylinder_brep(
        [0.; 3],
        [0., 0., 1.],
        [1., 0., 0.],
        5.,
        3.,
    ))
}

fn change_field(src: &str, kind: &str, index: usize, value: &str) -> String {
    let head = format!("={kind}(");
    let line = src.lines().find(|line| line.contains(&head)).unwrap();
    let (id, body) = line.split_once(&head).unwrap();
    let mut fields: Vec<_> = body.strip_suffix(");").unwrap().split(',').collect();
    fields[index] = value;
    src.replace(line, &format!("{id}{head}{});", fields.join(",")))
}

#[test]
fn explicit_bad_placement_directions_are_not_defaults() {
    let src = cylinder();
    let line = src
        .lines()
        .find(|s| s.contains("=AXIS2_PLACEMENT_3D("))
        .unwrap();
    let z = line.split(',').nth(2).unwrap();
    let read = |s: &str| stepin::import(s.as_bytes());
    let omitted = change_field(&src, "AXIS2_PLACEMENT_3D", 3, "$");
    assert!((volume(&read(&omitted).unwrap()).unwrap() - 75. * std::f64::consts::PI).abs() < 1e-7);
    for (field, bad) in [(3, z), (2, "*"), (3, ".F."), (2, "0.")] {
        assert!(
            read(&change_field(&src, "AXIS2_PLACEMENT_3D", field, bad)).is_err(),
            "{bad}"
        );
    }
}

#[test]
fn invalid_conic_lengths_are_refused_before_reconstruction() {
    let cylinder = cylinder();
    let sphere = stepout::export(&bzk::gprim::sphere_brep(
        [0.; 3],
        [0., 0., 1.],
        [1., 0., 0.],
        5.,
    ));
    let ax = bzk::geom::Ax::new([0.; 3], [0., 0., 1.], Some([1., 0., 0.]));
    let torus = stepout::export(&bzk::gprim::torus_brep(ax, 5., 2.));
    let ellipse = cylinder.replace("=CIRCLE(", "=ELLIPSE(");
    let ellipse = change_field(&ellipse, "ELLIPSE", 2, "5.,5.");
    for (src, kind, index) in [
        (&cylinder, "CIRCLE", 2),
        (&cylinder, "CYLINDRICAL_SURFACE", 2),
        (&sphere, "SPHERICAL_SURFACE", 2),
        (&torus, "TOROIDAL_SURFACE", 2),
        (&torus, "TOROIDAL_SURFACE", 3),
        (&ellipse, "ELLIPSE", 2),
        (&ellipse, "ELLIPSE", 3),
    ] {
        for bad in ["0.", "-1.", "1.E999"] {
            let file = change_field(src, kind, index, bad);
            let error = stepin::import(file.as_bytes()).err();
            assert_eq!(
                error.as_deref(),
                Some("STEP: invalid radius"),
                "{kind} {index} {bad}"
            );
        }
    }
}
