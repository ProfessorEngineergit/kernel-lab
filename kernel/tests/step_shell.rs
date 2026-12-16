use bzk::{gmass::volume, gprim::box_brep, stepin, stepout};

fn block() -> String {
    stepout::export(&box_brep(
        [0.; 3],
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [2., 3., 5.],
    ))
}

fn replace_record(src: &str, kind: &str, args: &str) -> String {
    let head = format!("={kind}(");
    let offset = src.find(&head).unwrap() + head.len();
    let end = src[offset..].find(");").unwrap() + offset;
    format!("{}{args}{}", &src[..offset], &src[end..])
}

fn oriented(src: &str, flag: &str) -> String {
    let shell = "CLOSED_SHELL('',(";
    let first = src.split_once(shell).unwrap().1.split(',').next().unwrap();
    src.replacen(&format!("{shell}{first},"), &format!("{shell}#9001,"), 1)
        .replace(
            "DATA;",
            &format!("DATA;\n#9001=ORIENTED_FACE('',*,{first},{flag});"),
        )
}

#[test]
fn shell_orientation_is_required() {
    let src = block();
    let valid = oriented(&src, ".T.");
    let solid = stepin::import(valid.as_bytes()).unwrap();
    assert!((volume(&solid).unwrap() - 30.).abs() < 1e-8);
    for flag in ["$", ".U.", "*"] {
        assert!(stepin::import(oriented(&src, flag).as_bytes()).is_err());
    }
}

#[test]
fn bound_orientation_is_required() {
    let src = block();
    let start = src.find("=FACE_BOUND(").unwrap();
    let invalid = src[..start].to_owned() + &src[start..].replacen(",.T.);", ",$);", 1);
    assert!(stepin::import(invalid.as_bytes()).is_err());
}

#[test]
fn truncated_topology_returns_an_error() {
    let src = block();
    for kind in [
        "CLOSED_SHELL",
        "ADVANCED_FACE",
        "FACE_BOUND",
        "EDGE_LOOP",
        "ORIENTED_EDGE",
        "EDGE_CURVE",
        "VERTEX_POINT",
    ] {
        assert!(
            stepin::import(replace_record(&src, kind, "''").as_bytes()).is_err(),
            "{kind}"
        );
    }
    assert!(stepin::import(
        replace_record(&oriented(&src, ".T."), "ORIENTED_FACE", "''").as_bytes()
    )
    .is_err());
}

#[test]
fn empty_shell_cannot_add_a_phantom_solid() {
    let src = block().replace(
        "DATA;",
        "DATA;\n#9000=CLOSED_SHELL('',());\n#9001=MANIFOLD_SOLID_BREP('',#9000);",
    );
    assert!(stepin::import(src.as_bytes()).is_err());
}

#[test]
fn mixed_files_never_lose_an_unsupported_solid() {
    for entity in [
        "FACETED_BREP('',#9001)",
        "(BREP_WITH_VOIDS((#9002)) FACETED_BREP() MANIFOLD_SOLID_BREP(#9001) REPRESENTATION_ITEM('') SOLID_MODEL())",
        "CSG_SOLID('',#9001)",
        "EXTRUDED_AREA_SOLID('',#9001,#9002,3.)",
        "REVOLVED_AREA_SOLID('',#9001,#9002,1.)",
    ] {
        let file = block().replace("DATA;", &format!("DATA;\n#9000={entity};"));
        assert!(stepin::import_with_sources(file.as_bytes()).is_err(), "{entity}");
    }
}

#[test]
fn truncated_analytic_records_return_errors() {
    let src = block();
    for kind in ["AXIS2_PLACEMENT_3D", "PLANE", "LINE", "VECTOR"] {
        assert!(
            stepin::import(replace_record(&src, kind, "''").as_bytes()).is_err(),
            "{kind}"
        );
    }
    for kind in [
        "CYLINDRICAL_SURFACE",
        "SPHERICAL_SURFACE",
        "TOROIDAL_SURFACE",
        "CONICAL_SURFACE",
        "OFFSET_SURFACE",
        "SURFACE_OF_LINEAR_EXTRUSION",
        "SURFACE_OF_REVOLUTION",
    ] {
        let file = replace_record(&src, "PLANE", "''").replacen("=PLANE(", &format!("={kind}("), 1);
        assert!(stepin::import(file.as_bytes()).is_err(), "{kind}");
    }
    for kind in ["CIRCLE", "ELLIPSE"] {
        let file = replace_record(&src, "LINE", "''").replacen("=LINE(", &format!("={kind}("), 1);
        assert!(stepin::import(file.as_bytes()).is_err(), "{kind}");
    }
}

#[test]
fn zero_length_line_vector_is_not_a_unit_direction() {
    let src = block();
    let start = src.find("=VECTOR(").unwrap();
    let invalid = src[..start].to_owned() + &src[start..].replacen(",1.);", ",0.);", 1);
    assert_ne!(src, invalid);
    assert!(stepin::import(invalid.as_bytes()).is_err());
}

#[test]
fn nested_offset_surfaces_resolve_or_refuse_cycles() {
    let src = block();
    let line = src.lines().find(|line| line.contains("=PLANE(")).unwrap();
    let (id, plane) = line.split_once('=').unwrap();
    let nested = src.replace(line, &format!("{id}=OFFSET_SURFACE('',#9000,1.,.F.);\n#9000=OFFSET_SURFACE('',#9001,-1.,.F.);\n#9001={plane}"));
    let solid = stepin::import(nested.as_bytes()).unwrap();
    assert!((volume(&solid).unwrap() - 30.).abs() < 1e-8);
    let cycle = nested.replace("#9001,-1.", &format!("{id},-1."));
    assert!(stepin::import(cycle.as_bytes()).is_err());
}
