use bzk::{
    gbool::{BoolOp, boolean_with_origins},
    gmass::volume,
    gprim::box_brep,
};

#[test]
fn shared_side_planes_preserve_cap_origins_on_each_axis() {
    let axes = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    for axis in 0..3 {
        for sign in [-1., 1.] {
            let block = |offset| {
                let mut origin = [0.; 3];
                origin[axis] = offset;
                box_brep(origin, axes[0], axes[1], axes[2], [15.; 3])
            };
            let a = block(0.);
            let b = block(sign * 10.);
            for (op, length) in [
                (BoolOp::Cut, 10.),
                (BoolOp::Common, 5.),
                (BoolOp::Fuse, 25.),
            ] {
                let (out, origins) = boolean_with_origins(&a, &b, op).unwrap();
                assert!((volume(&out).unwrap() - 225. * length).abs() < 1e-8);
                assert_eq!(origins.len(), 6);
                assert_eq!(origins.iter().filter(|o| o.0 == 1).count(), 1);
                for (i, (owner, index)) in origins.into_iter().enumerate() {
                    let input = if owner == 0 { &a } else { &b };
                    let bzk::geom::Surface::Plane(p) = input.faces[index].surf else {
                        panic!()
                    };
                    let bzk::geom::Surface::Plane(q) = out.faces[i].surf else {
                        panic!()
                    };
                    let direction = if op == BoolOp::Cut && owner == 1 {
                        -1.
                    } else {
                        1.
                    };
                    assert_eq!(bzk::geom::dot(p.z, q.z), direction);
                    assert_eq!(bzk::geom::dot(p.z, bzk::geom::sub(p.o, q.o)), 0.);
                }
            }
        }
    }
}

#[test]
fn paired_split_conserves_volume_in_both_orders() {
    let axes = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    let block = |x, length| box_brep([x, -4., 7.], axes[0], axes[1], axes[2], [length, 8., 6.]);
    let parent = block(-5., 12.);
    let tool = block(3., 15.);
    for (first, second, width) in [
        (BoolOp::Cut, BoolOp::Common, 8.),
        (BoolOp::Common, BoolOp::Cut, 4.),
    ] {
        let (a, b) = bzk::gbool::boolean_pair(&parent, &tool, [first, second]).unwrap();
        let va = volume(&a).unwrap();
        let vb = volume(&b).unwrap();
        assert!((va - width * 8. * 6.).abs() < 1e-8);
        assert!((va + vb - volume(&parent).unwrap()).abs() < 1e-8);
    }
}
