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

fn conversion(measure: &str) -> String {
    fixture()
        .replace("SI_UNIT(.MILLI.,.METRE.)", "CONVERSION_BASED_UNIT('inch',#9000)")
        .replace("DATA;", &format!("DATA;\n#9000={measure};\n#9001=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));"))
}

#[test]
fn check_measure_entity_and_value_dimensions_independently() {
    for record in [
        "MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(25.4),#9001)",
        "PLANE_ANGLE_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9001)",
        "(MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9001)PLANE_ANGLE_MEASURE_WITH_UNIT())",
        "LENGTH_MEASURE_WITH_UNIT(MASS_MEASURE(25.4),#9001)",
        "MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4,1.),#9001)",
        "MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9001,1.)",
        "UNKNOWN_ENTITY(LENGTH_MEASURE(25.4),#9001)",
    ] {
        assert!(
            stepin::import(conversion(record).as_bytes()).is_err(),
            "{record}"
        );
    }
    for record in [
        "MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9001)",
        "LENGTH_MEASURE_WITH_UNIT(POSITIVE_LENGTH_MEASURE(25.4),#9001)",
        "(LENGTH_MEASURE_WITH_UNIT()MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9001))",
    ] {
        assert_eq!(width(&conversion(record)), 50.8);
    }
}

#[test]
fn angle_conversion_must_agree_with_the_declared_unit() {
    let src = fixture()
        .replace(
            "SI_UNIT($,.RADIAN.)",
            "CONVERSION_BASED_UNIT('degree',#9000)",
        )
        .replace(
            "DATA;",
            "DATA;
#9000=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),#9001);
#9001=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));",
        );
    assert_eq!(width(&src), 2.);
    assert!(
        stepin::import(
            src.replace("PLANE_ANGLE_MEASURE(", "LENGTH_MEASURE(")
                .as_bytes()
        )
        .is_err()
    );
}

#[test]
fn follow_acyclic_conversions_and_reject_cycles() {
    let mut records = String::new();
    for i in 0..6 {
        let id = 9100 + 2 * i;
        records.push_str(&format!("#{id}=(CONVERSION_BASED_UNIT('double',#{})LENGTH_UNIT()NAMED_UNIT(*));\n#{}=MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#{});\n",id+1,id+1,id+2));
    }
    records.push_str("#9112=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));");
    let src = conversion("MEASURE_WITH_UNIT(LENGTH_MEASURE(3.),#9100)")
        .replace("DATA;", &format!("DATA;\n{records}"));
    assert_eq!(width(&src), 2. * 3. * 64.);
    let cycle = src.replace("#9112);", "#9102);");
    assert!(stepin::import(cycle.as_bytes()).is_err());
}

#[test]
fn refuse_a_unit_with_two_scale_sources() {
    let src = conversion("MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9001)").replace(
        "CONVERSION_BASED_UNIT('inch',#9000)",
        "CONVERSION_BASED_UNIT('inch',#9000)SI_UNIT(.MILLI.,.METRE.)",
    );
    assert!(stepin::import(src.as_bytes()).is_err());
}
