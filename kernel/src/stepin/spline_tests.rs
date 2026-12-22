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
    let im = Imp {
        f: &file,
        len: 1.,
        ang: 1.,
        b: GBrep::default(),
        verts: FxMap::default(),
        edges: FxMap::default(),
        pcs: FxMap::default(),
        vuv: FxMap::default(),
        tol: 1e-7,
        healed: false,
    };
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
