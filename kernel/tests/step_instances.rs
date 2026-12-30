use bzk::{
    gmass::volume,
    gprim::{bbox, box_brep},
    stepin, stepout,
};

fn assembly() -> String {
    located(stepout::export(&box_brep(
        [0.; 3],
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [2., 3., 4.],
    )))
}

fn located(source: String) -> String {
    placed(source, false)
}

fn placed(source: String, shifted: bool) -> String {
    let id = |name: &str| {
        source
            .lines()
            .find(|line| line.contains(name))
            .unwrap()
            .split_once('=')
            .unwrap()
            .0
    };
    let rep = id("=ADVANCED_BREP_SHAPE_REPRESENTATION");
    let origin = id("=SHAPE_DEFINITION_REPRESENTATION");
    let axis = source
        .lines()
        .rev()
        .find(|l| l.contains("=AXIS2_PLACEMENT_3D"))
        .unwrap()
        .split_once('=')
        .unwrap()
        .0;
    let custom = format!(
        "#930=CARTESIAN_POINT('',(1.,2.,3.));\n{axis}=AXIS2_PLACEMENT_3D('',#930,#906,#907);"
    );
    let axis_line = source
        .lines()
        .find(|line| line.starts_with(&format!("{axis}=")))
        .unwrap();
    let ctx = id("GLOBAL_UNIT_ASSIGNED_CONTEXT");
    let product = id("=PRODUCT_DEFINITION(");
    let pc = id("=PRODUCT_CONTEXT(");
    let pdc = id("=PRODUCT_DEFINITION_CONTEXT(");
    let mut extra = format!(
        "
#900=PRODUCT('pair','pair','',({pc}));
#901=PRODUCT_DEFINITION_FORMATION('','',#900);
#902=PRODUCT_DEFINITION('design','',#901,{pdc});
#903=PRODUCT_DEFINITION_SHAPE('','',#902);
#904=SHAPE_REPRESENTATION('',(#910,#920),{ctx});
#905=SHAPE_DEFINITION_REPRESENTATION(#903,#904);
#906=DIRECTION('',(0.,0.,1.));
#907=DIRECTION('',(0.,1.,0.));
#908=CARTESIAN_POINT('',(10.,0.,0.));
#909=CARTESIAN_POINT('',(20.,0.,0.));
#910=AXIS2_PLACEMENT_3D('',#908,#906,#907);
#920=AXIS2_PLACEMENT_3D('',#909,#906,#907);"
    );
    for i in [91, 92] {
        extra+=&format!("
#{i}1=ITEM_DEFINED_TRANSFORMATION('','',{axis},#{i}0);
#{i}2=(REPRESENTATION_RELATIONSHIP('','',{rep},#904)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{i}1)SHAPE_REPRESENTATION_RELATIONSHIP());
#{i}3=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{i}','','',#902,{product},$);
#{i}4=PRODUCT_DEFINITION_SHAPE('','',#{i}3);
#{i}5=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{i}2,#{i}4);");
    }
    let source = if shifted {
        source.replace(axis_line, &custom)
    } else {
        source.clone()
    };
    source.replace(
        &format!("{origin}=SHAPE_DEFINITION_REPRESENTATION"),
        &format!("{extra}\n{origin}=SHAPE_DEFINITION_REPRESENTATION"),
    )
}

#[test]
fn repeated_placements_replace_the_unlocated_prototype() {
    let src = assembly();
    let g = stepin::import(src.as_bytes()).unwrap();
    assert_eq!(g.solids.len(), 2);
    assert_eq!(bbox(&g), ([7., 0., 0.], [20., 2., 4.]));
    assert!((volume(&g).unwrap() - 48.).abs() < 1e-8);
    let back = stepin::import(stepout::export(&g).as_bytes()).unwrap();
    assert_eq!(bbox(&back), bbox(&g));
    assert_eq!(back.solids.len(), 2);
}

/// The two placements of every transformation in the other order, as HOOPS Exchange writes them.
fn swapped(src: &str) -> String {
    let turn = |line: &str| {
        let (head, rest) = line.split_once("ITEM_DEFINED_TRANSFORMATION('','',")?;
        let (from, to) = rest.strip_suffix(");")?.split_once(',')?;
        Some(format!("{head}ITEM_DEFINED_TRANSFORMATION('','',{to},{from});"))
    };
    src.lines().map(|l| turn(l).unwrap_or_else(|| l.into()) + "\n").collect()
}

#[test]
fn swapped_placements_put_the_parts_in_the_same_place() {
    // The part's own axis is off its origin and turned, so a motion the wrong way round shows.
    let src = placed(stepout::export(&box_brep([0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [2., 3., 4.])), true);
    let other = swapped(&src);
    assert_ne!(src, other);
    let (g, h) = (stepin::import(src.as_bytes()).unwrap(), stepin::import(other.as_bytes()).unwrap());
    assert_eq!(h.solids.len(), 2);
    assert_eq!(bbox(&h), bbox(&g));
    let nest = nested();
    let (g, h) = (stepin::import(nest.as_bytes()).unwrap(), stepin::import(swapped(&nest).as_bytes()).unwrap());
    assert_eq!((h.solids.len(), bbox(&h)), (g.solids.len(), bbox(&g)));
}

#[test]
fn unresolved_targets_must_not_return_an_unplaced_part() {
    for bad in ["#9999", "#906"] {
        let src = assembly().replace(",#910);", &format!(",{bad});"));
        assert!(stepin::import(src.as_bytes()).is_err(), "{bad}");
    }
}

#[test]
fn round_parts_keep_local_seams_at_both_locations() {
    let cylinder = bzk::gprim::cylinder_brep([0.; 3], [0., 0., 1.], [1., 0., 0.], 2., 4.);
    let src = located(stepout::export(&cylinder));
    let g = stepin::import(src.as_bytes()).unwrap();
    assert_eq!(g.solids.len(), 2);
    assert!((volume(&g).unwrap() - 32. * std::f64::consts::PI).abs() < 1e-7);
    for e in &g.edges {
        for (f, _, _) in &e.pcs {
            assert!(
                g.faces[*f]
                    .wires
                    .iter()
                    .flatten()
                    .any(|&(i, _)| std::ptr::eq(e, &g.edges[i]))
            );
        }
    }
}

#[test]
fn reject_orphan_transformations() {
    let src = assembly()
        .lines()
        .filter(|l| {
            !l.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE")
                && !l.contains("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
        })
        .collect::<Vec<_>>()
        .join("\n");
    assert!(stepin::import(src.as_bytes()).is_err());
}

#[test]
fn express_target_placement_in_the_source_frame() {
    // Change only the part representation's frame, leaving the box fixed.
    let rotated = placed(
        stepout::export(&box_brep(
            [0.; 3],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [2., 3., 4.],
        )),
        true,
    );
    let g = stepin::import(rotated.as_bytes()).unwrap();
    // In the rotated frame (x,y,z) becomes (y-2,1-x,z-3).
    assert_eq!(bbox(&g), ([-2., -19., -3.], [0., -6., 1.]));
}

fn nested() -> String {
    let source = assembly().replace("('',(#910,#920),#", "('',(#910,#920,#940),#");
    let extra = "
#940=AXIS2_PLACEMENT_3D('',#941,#906,#942);
#941=CARTESIAN_POINT('',(0.,0.,0.));
#942=DIRECTION('',(1.,0.,0.));
#950=PRODUCT('group','group','',(#3));
#951=PRODUCT_DEFINITION_FORMATION('','',#950);
#952=PRODUCT_DEFINITION('design','',#951,#6);
#953=PRODUCT_DEFINITION_SHAPE('','',#952);
#954=SHAPE_REPRESENTATION('',(#960,#970),#13);
#955=SHAPE_DEFINITION_REPRESENTATION(#953,#954);
#958=CARTESIAN_POINT('',(100.,0.,0.));
#959=CARTESIAN_POINT('',(200.,0.,0.));
#960=AXIS2_PLACEMENT_3D('',#958,#906,#907);
#970=AXIS2_PLACEMENT_3D('',#959,#906,#907);";
    let mut links = extra.to_string();
    for i in [96, 97] {
        links+=&format!("
#{i}1=ITEM_DEFINED_TRANSFORMATION('','',#940,#{i}0);
#{i}2=(REPRESENTATION_RELATIONSHIP('','',#904,#954)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{i}1)SHAPE_REPRESENTATION_RELATIONSHIP());
#{i}3=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{i}','','',#952,#902,$);
#{i}4=PRODUCT_DEFINITION_SHAPE('','',#{i}3);
#{i}5=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{i}2,#{i}4);");
    }
    source.replace("ENDSEC;\nEND-ISO", &format!("{links}\nENDSEC;\nEND-ISO"))
}

#[test]
fn compose_nested_rotations_for_each_occurrence() {
    let src = nested();
    let g = stepin::import(src.as_bytes()).unwrap();
    assert_eq!(g.solids.len(), 4);
    assert_eq!(bbox(&g), ([98., 7., 0.], [200., 20., 4.]));
    assert!((volume(&g).unwrap() - 96.).abs() < 1e-8);
}

#[test]
fn reject_cyclic_placements() {
    let cycle = nested()
        .replace("#904,#954)", "#904,#904)")
        .replace("#940,#960", "#940,#910")
        .replace("#940,#970", "#940,#920");
    assert!(stepin::import(cycle.as_bytes()).is_err());
    let reachable = nested()
        .replacen("#904,#954)", "#904,#904)", 1)
        .replace("#940,#960", "#940,#910");
    assert_eq!(
        stepin::import(reachable.as_bytes()).unwrap_err(),
        "STEP: cyclic assembly"
    );
}

fn mapped() -> String {
    let source = stepout::export(&box_brep(
        [0.; 3],
        [1., 0., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [2., 3., 4.],
    ));
    map_pair(source)
}

fn map_pair(source: String) -> String {
    let rep = source
        .lines()
        .find(|line| line.contains("=ADVANCED_BREP_SHAPE_REPRESENTATION"))
        .unwrap();
    let (definition, items) = rep.split_once('=').unwrap();
    let (items, context) = items.rsplit_once(",#").unwrap();
    let axis = items.rsplit_once(",#").unwrap().1.trim_end_matches(')');
    let link = source
        .lines()
        .find(|line| line.contains("=SHAPE_DEFINITION_REPRESENTATION"))
        .unwrap();
    let head = link.rsplit_once(',').unwrap().0;
    source.replace(
        link,
        &format!(
            "
#800=REPRESENTATION_MAP(#{axis},{definition});
#801=CARTESIAN_POINT('',(10.,0.,0.));
#802=CARTESIAN_POINT('',(20.,0.,0.));
#803=DIRECTION('',(0.,1.,0.));
#810=DIRECTION('',(0.,0.,1.));
#804=AXIS2_PLACEMENT_3D('',#801,#810,#803);
#805=AXIS2_PLACEMENT_3D('',#802,#810,#803);
#806=MAPPED_ITEM('',#800,#804);
#807=MAPPED_ITEM('',#800,#805);
#808=SHAPE_REPRESENTATION('',(#806,#807),#{context}
{head},#808);"
        ),
    )
}

#[test]
fn mapped_occurrences_use_the_shared_source_once_per_target() {
    let src = mapped();
    let g = stepin::import(src.as_bytes()).unwrap();
    assert_eq!(g.solids.len(), 2);
    assert_eq!(bbox(&g), ([7., 0., 0.], [20., 2., 4.]));
    assert!((volume(&g).unwrap() - 48.).abs() < 1e-8);
}

#[test]
fn refuse_incomplete_representation_maps() {
    for src in [
        mapped().replace("#800,#804", "#800,#899"),
        mapped().replace("#800,#805", "#800,#802"),
        mapped().replace("(#806,#807)", "(#806)"),
        mapped().replace("#810,#803", "#810,#810"),
    ] {
        assert!(stepin::import(src.as_bytes()).is_err());
    }
}

fn with_centimetres(src: &str) -> String {
    src.replace("DATA;", "DATA;
#820=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#821,#10,#11))REPRESENTATION_CONTEXT('',''));
#821=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.));")
}

#[test]
fn placement_distances_use_their_own_context() {
    for src in [assembly(), mapped(), nested()] {
        let mixed = with_centimetres(&src)
            .lines()
            .map(|line| {
                if line.contains("=SHAPE_REPRESENTATION(") {
                    line.replace(",#13);", ",#820);")
                } else {
                    line.to_owned()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        let g = stepin::import(mixed.as_bytes()).unwrap();
        if g.solids.len() == 2 {
            assert_eq!(bbox(&g), ([97., 0., 0.], [200., 2., 4.]));
        } else {
            assert_eq!(g.solids.len(), 4);
            assert_eq!(bbox(&g), ([998., 97., 0.], [2000., 200., 4.]));
        }
        assert!((volume(&g).unwrap() - 24. * g.solids.len() as f64).abs() < 1e-8);
    }
}

/// Two solids of the same faces, one in millimetres and one in centimetres.
fn two_parts() -> String {
    with_centimetres(&mapped())
        .replace(
            "#807=MAPPED_ITEM('',#800,#805);",
            "
#830=MANIFOLD_SOLID_BREP('',#162);
#831=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#830,#167),#820);
#832=REPRESENTATION_MAP(#167,#831);
#807=MAPPED_ITEM('',#832,#805);",
        )
        .replace("(20.,0.,0.)", "(200.,0.,0.)")
}

#[test]
fn distinct_parts_can_share_topology_in_different_units() {
    let src = two_parts();
    let g = stepin::import(src.as_bytes()).unwrap();
    assert_eq!(g.solids.len(), 2);
    assert_eq!(bbox(&g), ([7., 0., 0.], [200., 20., 40.]));
    assert!((volume(&g).unwrap() - 24024.).abs() < 1e-7);
    assert!(stepin::import(src.replace("(#830,#167)", "(#163,#167)").as_bytes()).is_err());
}

#[test]
fn nested_centimetre_parts_keep_both_millimetre_offsets() {
    let source = with_centimetres(&nested());
    let src = source
        .lines()
        .map(|line| {
            if line.contains("=ADVANCED_BREP_SHAPE_REPRESENTATION") {
                line.replace(",#13);", ",#820);")
            } else {
                line.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    let g = stepin::import(src.as_bytes()).unwrap();
    // Two quarter turns give a 20 by 30 by 40 mm box extending
    // backwards from each (parent x, child x, 0) occurrence.
    assert_eq!(bbox(&g), ([80., -20., 0.], [200., 20., 40.]));
    assert_eq!(g.solids.len(), 4);
    assert!((volume(&g).unwrap() - 96000.).abs() < 1e-7);
}

fn cartesian_map() -> String {
    let mut src = mapped().replace("DATA;", "DATA;\n#811=DIRECTION('',(-1.,0.,0.));");
    for id in [801, 802] {
        src = src.replace(
            &format!("AXIS2_PLACEMENT_3D('',#{id},#810,#803)"),
            &format!("CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','',#803,#811,#{id},1.,#810)"),
        );
    }
    src
}

#[test]
fn rigid_cartesian_maps_supply_the_complete_transform() {
    let src = cartesian_map();
    for data in [
        src.clone(),
        src.replace(",1.,#810)", ",$,#810)"),
        src.replace(
            "#167=AXIS2_PLACEMENT_3D('',#164,#165,#166)",
            "#167=AXIS2_PLACEMENT_3D('',#802,#810,#803)",
        ),
    ] {
        let g = stepin::import(data.as_bytes()).unwrap();
        assert_eq!(bbox(&g), ([7., 0., 0.], [20., 2., 4.]));
        assert_eq!(g.solids.len(), 2);
        assert!((volume(&g).unwrap() - 48.).abs() < 1e-8);
    }
    let translated = src
        .replace("#803,#811,", "$,$,")
        .replace(",1.,#810)", ",$,$)");
    assert_eq!(
        bbox(&stepin::import(translated.as_bytes()).unwrap()),
        ([10., 0., 0.], [22., 3., 4.])
    );
}

#[test]
fn never_approximate_a_non_rigid_operator_as_a_rotation() {
    let src = cartesian_map();
    for bad in [
        src.replace(",1.,#810)", ",2.,#810)"),
        src.replace("#803,#811,", "#803,#803,"),
        src.replace("(-1.,0.,0.)", "(1.,0.,0.)"),
        src.replace("#803,#811,", "#803,#899,"),
    ] {
        assert!(stepin::import(bad.as_bytes()).is_err());
    }
}

#[test]
fn recover_the_missing_axis_of_a_rigid_operator() {
    let src = cartesian_map();
    for (y, z) in [("#811", "$"), ("$", "#810"), ("#810", "$"), ("$", "#166")] {
        let data = src
            .replace("#803,#811,", &format!("#803,{y},"))
            .replace(",1.,#810)", &format!(",1.,{z})"));
        let g = stepin::import(data.as_bytes()).unwrap();
        let tilted = y == "#810" || z == "#166";
        let bounds = if tilted {
            ([10., 0., 0.], [24., 2., 3.])
        } else {
            ([7., 0., 0.], [20., 2., 4.])
        };
        assert_eq!(bbox(&g), bounds);
        assert!((volume(&g).unwrap() - 48.).abs() < 1e-8);
    }
    for (y, z) in [("#803", "$"), ("$", "#803"), ("$", "$")] {
        let data = src
            .replace("#803,#811,", &format!("#803,{y},"))
            .replace(",1.,#810)", &format!(",1.,{z})"));
        assert!(stepin::import(data.as_bytes()).is_err());
    }
}

#[test]
fn placement_defaults_preserve_translation_and_explicit_axes() {
    let source = mapped().replace(
        "DATA;",
        "DATA;
#812=DIRECTION('',(-1.,0.,0.));
#813=DIRECTION('',(0.,-1.,0.));
#814=DIRECTION('',(0.,0.,-1.));
#815=DIRECTION('',(0.,1.,1.));",
    );
    for (axes, bounds) in [
        ("$,$", ([10., 0., 0.], [22., 3., 4.])),
        ("$,#803", ([7., 0., 0.], [20., 2., 4.])),
        ("#810,$", ([10., 0., 0.], [22., 3., 4.])),
        ("#166,$", ([10., -3., 0.], [24., 0., 2.])),
        ("#803,$", ([10., 0., 0.], [23., 4., 2.])),
        ("#812,$", ([6., -3., -2.], [20., 0., 0.])),
        ("#813,$", ([10., -4., -2.], [23., 0., 0.])),
        ("#814,$", ([8., 0., -4.], [20., 3., 0.])),
    ] {
        let data = source.replace("#810,#803)", &format!("{axes})"));
        let g = stepin::import(data.as_bytes()).unwrap();
        assert_eq!(bbox(&g), bounds);
        assert_eq!(g.solids.len(), 2);
    }
    for axes in ["*,*", "1.,$", "$,#810", "#9999,$", "#815,$"] {
        let data = source.replace("#810,#803)", &format!("{axes})"));
        assert!(stepin::import(data.as_bytes()).is_err());
    }
}

#[test]
fn source_ids_follow_solid_order_and_repeat_for_instances() {
    for (src, ids) in [
        (mapped(), vec![163, 163]),
        (nested(), vec![163; 4]),
        (
            mapped().replace(
                "#807=MAPPED_ITEM('',#800,#805);",
                "#830=MANIFOLD_SOLID_BREP('',#162);
#831=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#830,#167),#13);
#832=REPRESENTATION_MAP(#167,#831);
#807=MAPPED_ITEM('',#832,#805);",
            ),
            vec![163, 830],
        ),
        (
            stepout::export(&box_brep(
                [0.; 3],
                [1., 0., 0.],
                [0., 1., 0.],
                [0., 0., 1.],
                [2., 3., 4.],
            ))
            .replace("#163=", "#90000000=MANIFOLD_SOLID_BREP('',#162);\n#163="),
            vec![163, 90000000],
        ),
    ] {
        let (g, sources) = stepin::import_with_sources(src.as_bytes()).unwrap();
        assert_eq!(sources.len(), g.solids.len());
        assert_eq!(sources, ids);
    }
}

#[test]
fn mapped_cavities_are_not_independent_parts() {
    let cube = |origin, size| {
        box_brep(origin, [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [size; 3])
    };
    let outer = cube([0.; 3], 6.);
    let mut inner = cube([1.; 3], 2.);
    for face in &mut inner.faces {
        face.rev = !face.rev;
    }
    let mut part = bzk::gprim::merge(&outer, &inner);
    part.solids = vec![vec![0, 1]];
    let src = map_pair(stepout::export(&part));
    let (body, ids) = stepin::import_with_sources(src.as_bytes()).unwrap();
    assert_eq!(ids.len(), 2);
    assert_eq!(ids[0], ids[1]);
    assert_eq!(body.solids, vec![vec![0, 1], vec![2, 3]]);
    assert!((volume(&body).unwrap() - 416.).abs() < 1e-8);
}

#[test]
fn explicit_products_can_coexist_with_placed_parts() {
    let block = |x| {
        box_brep(
            [x, 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [2., 3., 4.],
        )
    };
    let body = bzk::gprim::merge(&block(0.), &block(30.));
    let src =
        located(stepout::export_parts(&body, &[Default::default(), Default::default()]).unwrap());
    let (model, sources) = stepin::import_with_sources(src.as_bytes()).unwrap();
    assert_eq!(bbox(&model), ([7., 0., 0.], [32., 3., 4.]));
    // The free product's definition precedes #905 in numeric entity order.
    let solids: Vec<u32> = src
        .lines()
        .filter(|l| l.contains("=MANIFOLD_SOLID_BREP("))
        .map(|l| l[1..].split_once('=').unwrap().0.parse().unwrap())
        .collect();
    assert_eq!(sources, [solids[1], solids[0], solids[0]]);
    assert!((volume(&model).unwrap() - 72.).abs() < 1e-8);
    let duplicate = src.replace(
        &format!("(#{},#", solids[1]),
        &format!("(#{},#{},#", solids[1], solids[0]),
    );
    assert!(duplicate != src);
    assert_eq!(
        stepin::import(duplicate.as_bytes()).unwrap_err(),
        "STEP: ambiguous standalone solid"
    );
    let missing_root = src.replace("#905=SHAPE_DEFINITION_REPRESENTATION", "#905=UNKNOWN");
    assert_eq!(
        stepin::import(missing_root.as_bytes()).unwrap_err(),
        "STEP: ambiguous assembly roots"
    );
    let link = src
        .lines()
        .rev()
        .find(|line| line.contains("=SHAPE_DEFINITION_REPRESENTATION("))
        .unwrap();
    assert!(stepin::import(src.replace(link, "").as_bytes()).is_err());
    let orphan = src.replace(
        link,
        &link.replace(
            link.split_once('(').unwrap().1.split(',').next().unwrap(),
            "#9999",
        ),
    );
    assert!(stepin::import(orphan.as_bytes()).is_err());
}

/// Autodesk's form: the occurrences place a plain representation, which a relationship ties to the B-rep.
fn related() -> String {
    let src = assembly();
    let rep = src
        .lines()
        .find(|line| line.contains("=ADVANCED_BREP_SHAPE_REPRESENTATION"))
        .unwrap()
        .split_once('=')
        .unwrap()
        .0;
    let axis = src
        .lines()
        .find(|line| line.starts_with("#911="))
        .unwrap()
        .split(',')
        .nth(2)
        .unwrap();
    let ctx = src
        .lines()
        .find(|line| line.starts_with("#904="))
        .unwrap()
        .rsplit_once(',')
        .unwrap()
        .1;
    src.replace(
        &format!("REPRESENTATION_RELATIONSHIP('','',{rep},#904)"),
        "REPRESENTATION_RELATIONSHIP('','',#950,#904)",
    )
    .replace(
        "#904=SHAPE",
        &format!(
            "#950=SHAPE_REPRESENTATION('',({axis}),{ctx}
#951=SHAPE_REPRESENTATION_RELATIONSHIP('','',#950,{rep});
#904=SHAPE"
        ),
    )
}

#[test]
fn a_related_brep_stands_where_its_representation_is_placed() {
    let g = stepin::import(related().as_bytes()).unwrap();
    assert_eq!(g.solids.len(), 2);
    assert_eq!(bbox(&g), ([7., 0., 0.], [20., 2., 4.]));
}

#[test]
fn a_plain_representation_may_list_the_solids() {
    let src = assembly().replace("=ADVANCED_BREP_SHAPE_REPRESENTATION", "=SHAPE_REPRESENTATION");
    let g = stepin::import(src.as_bytes()).unwrap();
    assert_eq!((g.solids.len(), bbox(&g)), (2, ([7., 0., 0.], [20., 2., 4.])));
}

#[test]
fn a_part_without_a_body_or_with_a_sheet_leaves_the_others() {
    let src = assembly();
    let line = src.lines().find(|l| l.starts_with("#922=")).unwrap();
    let rep = line.split_once("('','',").unwrap().1.split_once(',').unwrap().0;
    let axis = src.lines().find(|l| l.starts_with("#921=")).unwrap().split(',').nth(2).unwrap();
    let ctx = src.lines().find(|l| l.starts_with("#904=")).unwrap().rsplit_once(',').unwrap().1;
    for (kind, items) in [("SHAPE", axis.to_string()), ("MANIFOLD_SURFACE_SHAPE", format!("{axis},#971"))] {
        let other = src
            .replace(line, &line.replace(&format!("{rep},"), "#970,"))
            .replace("#904=SHAPE", &format!("#970={kind}_REPRESENTATION('',({items}),{ctx}\n#971=SHELL_BASED_SURFACE_MODEL('',());\n#904=SHAPE"));
        let g = stepin::import(other.as_bytes()).unwrap();
        assert_eq!((g.solids.len(), bbox(&g)), (1, ([7., 0., 0.], [10., 2., 4.])), "{kind}");
    }
}

#[test]
fn a_mapped_item_in_a_drawing_view_places_nothing() {
    for view in [
        "#962=DRAUGHTING_MODEL('',(#961),$);",
        "#962=(CHARACTERIZED_OBJECT('','')CHARACTERIZED_REPRESENTATION()DRAUGHTING_MODEL()REPRESENTATION('',(#961),$));",
    ] {
        let map = "#960=REPRESENTATION_MAP(#910,#904);\n#961=MAPPED_ITEM('',#960,#910);";
        let g = stepin::import(related().replace("#904=SHAPE", &format!("{map}\n{view}\n#904=SHAPE")).as_bytes()).unwrap();
        assert_eq!((g.solids.len(), bbox(&g)), (2, ([7., 0., 0.], [20., 2., 4.])));
        assert!(stepin::import(related().replace("#904=SHAPE", &format!("{map}\n#904=SHAPE")).as_bytes()).is_err());
    }
}

#[test]
fn a_mapped_item_that_only_carries_a_style_places_nothing() {
    let src = related().replace(
        "#904=SHAPE",
        "#960=REPRESENTATION_MAP(#910,#904);
#961=MAPPED_ITEM('',#960,#910);
#962=STYLED_ITEM('',(),#961);
#904=SHAPE",
    );
    assert_eq!(stepin::import(src.as_bytes()).unwrap().solids.len(), 2);
    let loose = src.replace("#962=STYLED_ITEM('',(),#961);\n", "");
    assert!(stepin::import(loose.as_bytes()).is_err());
}

/// Every record once more, its ids `by` higher.
fn copied(src: &str, by: u32) -> String {
    let mut out = String::new();
    let mut rest = src;
    while let Some(i) = rest.find('#') {
        let digits = rest[i + 1..].find(|c: char| !c.is_ascii_digit()).unwrap_or(rest.len() - i - 1);
        out += &rest[..=i];
        out += &(rest[i + 1..i + 1 + digits].parse::<u32>().unwrap() + by).to_string();
        rest = &rest[i + 1 + digits..];
    }
    out + rest
}

#[test]
fn a_part_written_twice_is_the_same_part_unless_a_number_differs() {
    let source = mapped();
    let shape = |l: &&str| ["_SURFACE", "PLANE", "LINE", "CURVE", "EDGE", "LOOP", "BOUND", "ADVANCED_FACE", "CLOSED_SHELL", "SOLID_BREP", "VERTEX", "POINT", "DIRECTION", "VECTOR", "AXIS2"]
        .iter().any(|n| l.split_once('=').is_some_and(|(_, r)| r.contains(n) && !r.starts_with("PRODUCT")));
    let again = copied(&source.lines().filter(|l| l.starts_with('#')).filter(shape).collect::<Vec<_>>().join("\n"), 50_000);
    let solid = again.lines().find(|l| l.contains("=MANIFOLD_SOLID_BREP")).unwrap().split_once('=').unwrap().0.to_owned();
    let with = |again: &str| source.replace(
        "#807=MAPPED_ITEM('',#800,#805);",
        &format!("{again}\n#831=ADVANCED_BREP_SHAPE_REPRESENTATION('',({solid},#167),#820);\n#832=REPRESENTATION_MAP(#167,#831);\n#807=MAPPED_ITEM('',#832,#805);")
    );
    let with = |again: &str| with(again).replace("#820);", &format!("{});", source.lines().find(|l| l.contains("GLOBAL_UNIT_ASSIGNED_CONTEXT")).unwrap().split_once('=').unwrap().0));
    let (g, ids) = stepin::import_with_sources(with(&again).as_bytes()).unwrap();
    assert_eq!((g.solids.len(), ids.len()), (2, 2));
    assert_ne!(ids[0], ids[1]);
    assert!((volume(&g).unwrap() - 48.).abs() < 1e-9);
    // Taller: every point at 4 lies at 5.
    let taller = again.replace(",4.));", ",5.));");
    assert_ne!(taller, again);
    let g = stepin::import(with(&taller).as_bytes()).unwrap();
    assert!((volume(&g).unwrap() - 54.).abs() < 1e-9);
}

/// Read in packets by several workers, an assembly is what it is read in one go; what a packet does
/// not bring back is read as before.
#[test]
fn an_assembly_read_in_packets_is_the_same() {
    let one = located(stepout::export(&bzk::gprim::cylinder_brep([0.; 3], [0., 0., 1.], [1., 0., 0.], 2., 4.)));
    for src in [two_parts(), one] {
        let packets: Vec<Vec<u8>> = stepin::split(src.as_bytes(), 16).unwrap().iter().map(|p| p.of(src.as_bytes())).collect();
        let whole = stepin::import_with_sources(src.as_bytes()).unwrap();
        for lost in 0..=packets.len() {
            let read = packets.iter().enumerate().filter(|x| x.0 != lost).flat_map(|x| stepin::read_share(x.1).unwrap()).collect();
            let shared = stepin::import_shared(src.as_bytes(), read).unwrap();
            assert_eq!((shared.1, format!("{:?}", shared.0)), (whole.1.clone(), format!("{:?}", whole.0)));
        }
    }
    assert_eq!(stepin::split(two_parts().as_bytes(), 16).unwrap().len(), 2);
    let plain = stepout::export(&box_brep([0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [2., 3., 4.]));
    assert!(stepin::split(plain.as_bytes(), 16).unwrap().is_empty());
    assert!(stepin::read_share(b"PARTS 1\n9 0 0\nDATA;\nENDSEC;\n").is_err());
}
