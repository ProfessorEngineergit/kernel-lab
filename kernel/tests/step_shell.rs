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
