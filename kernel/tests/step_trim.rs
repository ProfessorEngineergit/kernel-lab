use bzk::{gbrep::GVert, geom::Curve, gmass::volume, gprim::cylinder_brep, stepin, stepout};
use std::f64::consts::{FRAC_PI_2, PI};

fn split_rim() -> String {
    let mut g = cylinder_brep([0.; 3], [0., 0., 1.], [1., 0., 0.], 5., 3.);
    g.verts.push(GVert {
        p: [0., 5., 0.],
        tol: 1e-7,
    });
    let mut rest = g.edges[0].clone();
    rest.v0 = 2;
    rest.t0 = FRAC_PI_2;
    g.edges[0].v1 = 2;
    g.edges[0].t1 = FRAC_PI_2;
    g.edges.push(rest);
    g.faces[0].wires[0].insert(1, (3, true));
    g.faces[1].wires[0].insert(0, (3, false));
    stepout::export(&g)
}

fn wrapped(trim: &str, sense: &str) -> String {
    let file = split_rim();
    let edge = file
        .lines()
        .find(|line| line.contains("=EDGE_CURVE("))
        .unwrap();
    let (prefix, tail) = edge.rsplit_once(",#").unwrap();
    let circle = tail.split_once(',').unwrap().0;
    let replacement = format!(
        "#9000=TRIMMED_CURVE('',#{circle},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE({FRAC_PI_2})),{trim},.PARAMETER.);\n{prefix},#9000,{sense});"
    );
    file.replace(edge, &replacement)
}

fn check_quarter(src: &str) {
    let g = stepin::import(src.as_bytes()).unwrap();
    assert!(
        g.edges
            .iter()
            .any(|e| matches!(e.curve, Some(Curve::Circle { .. }))
                && (e.t1 - e.t0 - FRAC_PI_2).abs() < 1e-10)
    );
    assert!((volume(&g).unwrap() - 75. * PI).abs() < 1e-7);
}

#[test]
fn trim_and_edge_reversals_cancel_on_a_quarter_circle() {
    check_quarter(&split_rim());
    check_quarter(&wrapped(".T.", ".T."));
    let reversed = wrapped(".F.", ".F.");
    check_quarter(&reversed);
    let descending = reversed.replace(
        &format!("(PARAMETER_VALUE(0.)),(PARAMETER_VALUE({FRAC_PI_2}))"),
        &format!("(PARAMETER_VALUE({FRAC_PI_2})),(PARAMETER_VALUE(0.))"),
    );
    assert_ne!(descending, reversed);
    check_quarter(&descending);
}

#[test]
fn invalid_trim_sense_is_not_a_forward_trim() {
    assert!(stepin::import(wrapped("$", ".T.").as_bytes()).is_err());
}

#[test]
fn explicit_intersection_curve_keeps_the_trim_direction() {
    let src = wrapped(".F.", ".F.");
    let id = |kind: &str| {
        src.lines()
            .find(|line| line.contains(kind))
            .unwrap()
            .split_once('=')
            .unwrap()
            .0
    };
    let (wall, base) = (id("=CYLINDRICAL_SURFACE("), id("=PLANE("));
    let file = src.replace(
        ",#9000,.F.);",
        &format!(",#9001,.F.);\n#9001=INTERSECTION_CURVE('',#9000,({wall},{base}),.CURVE_3D.);"),
    );
    assert!(file.contains("INTERSECTION_CURVE"));
    check_quarter(&file);
    assert!(stepin::import(file.replace(".CURVE_3D.", ".PCURVE_S1.").as_bytes()).is_err());
}

#[test]
fn cyclic_or_incomplete_wrappers_are_refused() {
    let src = wrapped(".T.", ".T.");
    let trim = src.lines().find(|line| line.starts_with("#9000=")).unwrap();
    for bad in [
        "#9000=SURFACE_CURVE('',#9000,(),.CURVE_3D.);",
        "#9000=TRIMMED_CURVE('');",
        "#9000=SEAM_CURVE('',#9001,(),.CURVE_3D.);\n#9001=SURFACE_CURVE('',#9000,(),.CURVE_3D.);",
    ] {
        assert!(stepin::import(src.replace(trim, bad).as_bytes()).is_err());
    }
}
