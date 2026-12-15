use bzk::{
    gprim::{bbox, box_brep},
    stepin, stepout,
};

fn fixture() -> String {
    stepout::export(&box_brep(
        [0.; 3],
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [2., 3., 4.],
    ))
}

fn width(s: &str) -> f64 {
    let (a, b) = bbox(&stepin::import(s.as_bytes()).unwrap());
    b[0] - a[0]
}

#[test]
fn respect_si_prefixes_and_reject_unknown_scales() {
    let src = fixture();
    for (prefix, mm) in [
        (".HECTO.", 100000.),
        (".DECA.", 10000.),
        ("$", 1000.),
        (".CENTI.", 10.),
        (".MILLI.", 1.),
        (".MICRO.", 0.001),
    ] {
        assert!(
            (width(&src.replace(".MILLI.", prefix)) - 2. * mm).abs() < 1e-10,
            "{prefix}"
        );
    }
    for bad in [".UNKNOWN.", "1.", "*"] {
        assert!(stepin::import(src.replace(".MILLI.", bad).as_bytes()).is_err());
    }
}

#[test]
fn a_solid_uses_its_own_representation_context() {
    let src = fixture().replace(
        "DATA;",
        "DATA;
#0=(GLOBAL_UNIT_ASSIGNED_CONTEXT((#9000))REPRESENTATION_CONTEXT('',''));
#9000=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));",
    );
    assert_eq!(width(&src), 2.);
    let rep = src
        .lines()
        .find(|line| line.contains("=ADVANCED_BREP_SHAPE_REPRESENTATION"))
        .unwrap();
    let extra = format!(
        "#9001={}#0);",
        rep.split_once('=').unwrap().1.rsplit_once('#').unwrap().0
    );
    let conflicting = src.replace(rep, &format!("{rep}\n{extra}"));
    assert!(stepin::import(conflicting.as_bytes()).is_err());
}

#[test]
fn conversion_based_lengths_require_a_positive_length_factor() {
    let src = fixture()
        .replace(
            "SI_UNIT(.MILLI.,.METRE.)",
            "CONVERSION_BASED_UNIT('inch',#9000)",
        )
        .replace(
            "DATA;",
            "DATA;
#9000=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9001);
#9001=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));",
        );
    assert_eq!(width(&src), 50.8);
    for bad in ["0.", "-25.4", "1.E999"] {
        assert!(stepin::import(src.replace("25.4", bad).as_bytes()).is_err());
    }
    assert!(stepin::import(src.replace(".METRE.", ".RADIAN.").as_bytes()).is_err());
}
