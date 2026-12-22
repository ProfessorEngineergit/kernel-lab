//! Solids that do not meet, where one of them has a cavity or several bodies.
use bzk::gbool::{boolean_with_origins, BoolOp};
use bzk::gbrep::GBrep;
use bzk::gmass::volume;
use bzk::gprim::{box_brep, merge};

fn cube(o: f64, l: f64) -> GBrep {
    box_brep([o; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [l; 3])
}

fn check(a: &GBrep, b: &GBrep, op: BoolOp, vol: f64, solids: usize, shells: usize) {
    let (g, from) = boolean_with_origins(a, b, op).unwrap_or_else(|e| panic!("{op:?}: {e}"));
    assert_eq!((g.solids.len(), g.shells.len()), (solids, shells), "{op:?}");
    assert_eq!(from.len(), g.faces.len());
    for (f, &(s, i)) in g.faces.iter().zip(&from) {
        assert_eq!(format!("{:?}", f.surf), format!("{:?}", [a, b][s].faces[i].surf));
    }
    let v = if g.faces.is_empty() { 0.0 } else { volume(&g).unwrap() };
    assert!((v - vol).abs() < 1e-9 * vol.max(1.0), "{op:?}: {v} instead of {vol}");
}

#[test]
fn bodies_in_a_cavity_and_in_the_wall() {
    // A 10 cube with a 4 cube cavity in its middle: volume 936.
    let hollow = boolean_with_origins(&cube(0., 10.), &cube(3., 4.), BoolOp::Cut).unwrap().0;
    assert_eq!((hollow.solids.len(), hollow.shells.len()), (1, 2));
    // In the cavity.
    let inner = cube(4., 2.);
    check(&hollow, &inner, BoolOp::Fuse, 944., 2, 3);
    check(&hollow, &inner, BoolOp::Cut, 936., 1, 2);
    check(&hollow, &inner, BoolOp::Common, 0., 0, 0);
    // In the wall.
    let wall = cube(1., 1.);
    check(&hollow, &wall, BoolOp::Fuse, 936., 1, 2);
    check(&hollow, &wall, BoolOp::Cut, 935., 1, 3);
    check(&hollow, &wall, BoolOp::Common, 1., 1, 1);
    // One in the wall, one in the cavity, one outside.
    let three = merge(&merge(&wall, &inner), &cube(20., 1.));
    check(&hollow, &three, BoolOp::Fuse, 945., 3, 4);
    check(&hollow, &three, BoolOp::Cut, 935., 1, 3);
    check(&hollow, &three, BoolOp::Common, 1., 1, 1);
    check(&three, &hollow, BoolOp::Cut, 9., 2, 2);
    // The cavity filled by a larger block round it, in the wall's middle: the hollow block in it.
    let round = cube(-5., 20.);
    check(&hollow, &round, BoolOp::Common, 936., 1, 2);
    check(&round, &hollow, BoolOp::Cut, 8000. - 936., 2, 3);
}
