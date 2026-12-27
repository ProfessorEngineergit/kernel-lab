use super::*;

const CURVE: &str = "(B_SPLINE_CURVE(1,(#1,#3),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS((2,2),(0.,1.),.UNSPECIFIED.)RATIONAL_B_SPLINE_CURVE((1.,2.)))";
const FACE: &str = "(B_SPLINE_SURFACE(1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.)B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)RATIONAL_B_SPLINE_SURFACE(((1.,1.),(2.,2.))))";

fn midpoint(entity: &str) -> R<P3> {
    let source = format!(
        "DATA;
        #1=CARTESIAN_POINT('',(0.,0.,0.));
        #2=CARTESIAN_POINT('',(0.,1.,0.));
        #3=CARTESIAN_POINT('',(1.,0.,0.));
        #4=CARTESIAN_POINT('',(1.,1.,0.));
        #5={entity};ENDSEC;"
    );
    let file = step::parse(source.as_bytes())?;
    let im = Imp::new(&file, 1., 1., 1e-7);
    let e = file.get(5).unwrap();
    if e.has("B_SPLINE_CURVE_WITH_KNOTS") {
        Ok(im.nurbs_curve(e)?.at(0.5))
    } else {
        Ok(im.nurbs_surface(e)?.at(0.5, 0.5))
    }
}

#[test]
fn keep_rational_weights_or_refuse() {
    assert!(dist(midpoint(CURVE).unwrap(), [2. / 3., 0., 0.]) < 1e-12);
    assert!(dist(midpoint(FACE).unwrap(), [2. / 3., 0.5, 0.]) < 1e-12);
    for weights in ["1.,$", "1.", "1.,2.,3.", "0.,2.", "-1.,1.", "1.,1.E999"] {
        assert!(
            midpoint(&CURVE.replace("(1.,2.)", &format!("({weights})"))).is_err(),
            "{weights}"
        );
    }
    for weights in [
        "(1.,1.),(2.,$)",
        "(1.,1.)",
        "(1.,1.),(2.)",
        "(1.,1.),(2.,0.)",
    ] {
        assert!(
            midpoint(&FACE.replace("(1.,1.),(2.,2.)", weights)).is_err(),
            "{weights}"
        );
    }
}

#[test]
fn validate_knots_before_expansion() {
    for entity in [CURVE, FACE] {
        for (old, new) in [
            ("(2,2)", "(2.5,2)"),
            ("(2,2)", "(0,4)"),
            ("(2,2)", "(1,2)"),
            ("(0.,1.)", "($,1.)"),
            ("(0.,1.)", "(1.,1.)"),
            ("(0.,1.)", "(0.,1.,2.)"),
            ("(0.,1.)", "(1.,0.)"),
            ("(0.,1.)", "(0.,1.E999)"),
            ("(2,2)", "(2)"),
        ] {
            assert!(midpoint(&entity.replace(old, new)).is_err(), "{new}");
        }
    }
}

#[test]
fn validate_each_axis_and_keep_simple_splines() {
    let curve = "B_SPLINE_CURVE_WITH_KNOTS('',1,(#1,#2,#4),.UNSPECIFIED.,.F.,.F.,(2,1,2),(0.,0.25,1.),.UNSPECIFIED.)";
    assert!(dist(midpoint(curve).unwrap(), [1. / 3., 1., 0.]) < 1e-12);
    assert!(midpoint(&curve.replace("(2,1,2)", "(2,1.E999,2)")).is_err());
    assert!(midpoint(&curve.replace("'',1,", "'',1.5,")).is_err());
    assert!(midpoint(&FACE.replace("1,1,((", "1,1.5,((")).is_err());
    assert!(midpoint(&FACE.replace("(2,2),(2,2)", "(2,2),(2,1)")).is_err());
    assert!(midpoint(&FACE.replace("(#3,#4)", "(#3)")).is_err());
}

/// An end's correction is there in full and with the curve's own direction, and gone in the middle.
#[test]
fn a_faded_correction_leaves_the_middle_alone() {
    let line = PCurve::Line { o: [1.0, 2.0], d: [3.0, -1.0] };
    let (t0, t1, d0, d1) = (0.5, 2.5, [0.0, 1e-3], [2e-3, 0.0]);
    for part in [0.02, 0.1, 0.25] {
        let c = add_faded(&line, t0, t1, d0, d1, part).unwrap();
        let off = |t: f64| { let (a, b) = (c.at(t), line.at(t)); [a[0] - b[0], a[1] - b[1]] };
        let near = |a: P2, b: P2| assert!((a[0] - b[0]).hypot(a[1] - b[1]) < 1e-12, "{part}: {a:?} {b:?}");
        near(off(t0), d0);
        near(off(t1), d1);
        near(off(1.5), [0.0; 2]);
        // Smooth where the correction ends and at the ends themselves, and never more than the correction.
        let far = (0..=400).map(|i| off(t0 + (t1 - t0) * i as f64 / 400.0)).fold(0.0, |m: f64, o| m.max(o[0].hypot(o[1])));
        assert!(far < 2e-3 + 1e-12, "{part}: {far}");
        near(off(t0 + 1e-9), d0);
    }
    assert!(add_faded(&PCurve::Trig { o: [0.0; 2], d: [0.0; 2], x: [1.0, 0.0], y: [0.0, 1.0] }, 0.0, 1.0, d0, d1, 0.1).is_none());
}
