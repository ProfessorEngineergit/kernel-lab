//! What other systems write and a strict reader stumbles over: solids given as closed surfaces,
//! voids that face the wrong way, edges without length, slits, and gaps between the faces.
use bzk::{
    gbrep::GBrep,
    geom::{Surface, P3},
    gmass::volume,
    gprim::{box_brep, cylinder_brep, merge},
    stepin, stepout,
};

fn block(o: f64, l: f64) -> GBrep {
    box_brep([o; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [l; 3])
}

fn read(src: &str) -> Result<f64, String> {
    stepin::import(src.as_bytes()).map(|g| volume(&g).unwrap())
}

fn is(src: &str, want: f64) {
    let got = read(src);
    assert!(got.as_ref().is_ok_and(|v| (v - want).abs() < 1e-9 * want), "{got:?} for {want}");
}

/// The id a record of the kind has, and the text of its arguments.
fn record<'a>(src: &'a str, kind: &str) -> (&'a str, &'a str) {
    let at = src.find(&format!("={kind}(")).unwrap_or_else(|| panic!("no {kind}"));
    let id = &src[src[..at].rfind('#').unwrap()..at];
    let args = &src[at + kind.len() + 2..];
    (id, &args[..args.find(");").unwrap()])
}

fn with(src: &str, records: &str) -> String {
    src.replacen("DATA;", &format!("DATA;\n{records}"), 1)
}

#[test]
fn a_closed_surface_is_a_solid() {
    let src = stepout::export(&block(0., 3.));
    let (_, args) = record(&src, "MANIFOLD_SOLID_BREP");
    let shell = args.rsplit(',').next().unwrap();
    let sheet = src
        .replace(&format!("MANIFOLD_SOLID_BREP({args})"), &format!("SHELL_BASED_SURFACE_MODEL('',({shell}))"))
        .replace("ADVANCED_BREP_SHAPE_REPRESENTATION", "MANIFOLD_SURFACE_SHAPE_REPRESENTATION");
    is(&sheet, 27.);
}

#[test]
fn an_open_surface_is_none() {
    let src = stepout::export(&block(0., 3.));
    let (_, args) = record(&src, "MANIFOLD_SOLID_BREP");
    let shell = args.rsplit(',').next().unwrap();
    let (_, faces) = record(&src, "CLOSED_SHELL");
    let first = faces.split('(').nth(1).unwrap().split(',').next().unwrap();
    let sheet = src
        .replace(&format!("MANIFOLD_SOLID_BREP({args})"), &format!("SHELL_BASED_SURFACE_MODEL('',({shell}))"))
        .replacen(&format!("({first},"), "(", 1);
    assert!(read(&sheet).is_err());
}

/// A block of 3 with a block of 1 inside it as its void, the void's shell given with the flag.
fn hollow(faces_in: bool, flag: &str) -> String {
    let mut inner = block(1., 1.);
    if faces_in {
        for f in &mut inner.faces {
            f.rev = !f.rev;
        }
    }
    let src = stepout::export(&merge(&block(0., 3.), &inner));
    let solids: Vec<&str> = src.match_indices("=MANIFOLD_SOLID_BREP(").map(|(i, _)| &src[src[..i].rfind('#').unwrap()..i]).collect();
    let shells: Vec<&str> = src.match_indices("=CLOSED_SHELL(").map(|(i, _)| &src[src[..i].rfind('#').unwrap()..i]).collect();
    assert_eq!((solids.len(), shells.len()), (2, 2));
    let line = |id: &str| { let i = src.find(&format!("\n{id}=")).unwrap() + 1; &src[i..i + src[i..].find('\n').unwrap()] };
    let (outer, void) = (line(solids[0]).to_owned(), line(solids[1]).to_owned());
    with(
        &src.replace(&outer, &format!("{}=BREP_WITH_VOIDS('',{},(#9001));", solids[0], shells[0])).replace(&void, ""),
        &format!("#9001=ORIENTED_CLOSED_SHELL('',*,{},{flag});\n", shells[1]),
    )
    .replace(&format!(",{}", solids[1]), "")
}

#[test]
fn a_void_is_hollow_whichever_way_it_faces() {
    is(&hollow(false, ".F."), 26.);
    is(&hollow(true, ".T."), 26.);
    is(&hollow(false, ".T."), 26.);
    is(&hollow(true, ".F."), 26.);
}

/// The line of the record with this id.
fn line(src: &str, id: &str) -> String {
    let i = src.find(&format!("\n{id}=")).unwrap() + 1;
    src[i..i + src[i..].find('\n').unwrap()].to_owned()
}

/// The vertex an oriented edge ends in, and its point.
fn end_of(src: &str, oriented: &str) -> (String, P3) {
    let used = line(src, oriented);
    let mut parts = used.trim_end_matches(");").rsplit(',');
    let (sense, e) = (parts.next().unwrap(), parts.next().unwrap());
    let v = line(src, e).split(',').nth(if sense == ".T." { 2 } else { 1 }).unwrap().to_owned();
    let point = line(src, line(src, &v).split(',').nth(1).unwrap().trim_end_matches(");"));
    let xyz: Vec<f64> = point.rsplit('(').next().unwrap().trim_end_matches("));").split(',').map(|x| x.parse().unwrap()).collect();
    (v, [xyz[0], xyz[1], xyz[2]])
}

/// The oriented edges of the first loop.
fn first_loop(src: &str) -> Vec<String> {
    let (_, l) = record(src, "EDGE_LOOP");
    l.split('(').nth(1).unwrap().trim_end_matches(')').split(',').map(str::to_owned).collect()
}

#[test]
fn an_edge_without_length_is_left_out() {
    let src = stepout::export(&block(0., 3.));
    let first = &first_loop(&src)[0];
    let (v, [x, y, z]) = end_of(&src, first);
    let added = format!(
        "#9001=CARTESIAN_POINT('',({x:?},{y:?},{z:?}));\n#9002=B_SPLINE_CURVE_WITH_KNOTS('',3,(#9001,#9001,#9001,#9001),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,0.),.UNSPECIFIED.);\n#9003=EDGE_CURVE('',{v},{v},#9002,.T.);\n#9004=ORIENTED_EDGE('',*,*,#9003,.T.);\n"
    );
    is(&with(&src.replacen(&format!("({first},"), &format!("({first},#9004,"), 1), &added), 27.);
}

#[test]
fn a_slit_in_a_plane_bounds_nothing() {
    let src = stepout::export(&block(0., 3.));
    let ids = first_loop(&src);
    let ((v, p), (_, far)) = (end_of(&src, &ids[0]), end_of(&src, &ids[2]));
    // From the first edge's end a third of the way across the face and back.
    let d: P3 = [0, 1, 2].map(|k| (far[k] - p[k]) / 3.0);
    let tip: P3 = [0, 1, 2].map(|k| p[k] + d[k]);
    let added = format!(
        "#9001=CARTESIAN_POINT('',({:?},{:?},{:?}));\n#9002=VERTEX_POINT('',#9001);\n#9003=DIRECTION('',({:?},{:?},{:?}));\n#9004=VECTOR('',#9003,1.);\n#9005=CARTESIAN_POINT('',({:?},{:?},{:?}));\n#9006=LINE('',#9005,#9004);\n#9007=EDGE_CURVE('',{v},#9002,#9006,.T.);\n#9008=ORIENTED_EDGE('',*,*,#9007,.T.);\n#9009=ORIENTED_EDGE('',*,*,#9007,.F.);\n",
        tip[0], tip[1], tip[2], d[0], d[1], d[2], p[0], p[1], p[2]
    );
    let first = &ids[0];
    is(&with(&src.replacen(&format!("({first},"), &format!("({first},#9008,#9009,"), 1), &added), 27.);
}

#[test]
fn small_gaps_stay_as_tolerances_and_large_ones_are_refused() {
    let read = |by: f64| {
        let mut g = cylinder_brep([0.; 3], [0., 0., 1.], [1., 0., 0.], 10., 15.);
        let Surface::Cyl(_, r) = &mut g.faces[0].surf else { unreachable!() };
        *r += by;
        stepin::import(stepout::export(&g).as_bytes())
    };
    let g = read(0.001).unwrap();
    let wide = g.edges.iter().map(|e| e.tol).fold(0.0, f64::max);
    assert!((0.001..0.003).contains(&wide), "{wide}");
    let v = volume(&g).unwrap() / (1500. * std::f64::consts::PI) - 1.;
    assert!((0.0..2.1e-4).contains(&v), "{v}");
    assert!(read(0.1).is_err());
}
