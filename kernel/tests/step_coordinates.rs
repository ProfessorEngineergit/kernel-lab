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
