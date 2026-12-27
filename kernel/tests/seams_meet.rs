//! A drill with its countersink: the seams of the bore and of the cone meet the circle between them
//! at the point where it starts, one a hair before it and one behind.
use bzk::gbool::{boolean, BoolOp};
use bzk::gcreate::{extrude, revolve, Profile, Seg2};
use std::f64::consts::{PI, TAU};

#[test]
fn seams_on_both_sides_of_a_circles_start_are_one_place() {
    // Turned about y as the pattern that drilled it was, with the rounding that left.
    let (axis, side) = ([-1.0, -6.123233995736764e-17, 1.0605752387249069e-16], [-6.123233995736764e-17, 1.0, 6.494150356796984e-33]);
    let (length, r, wide) = (158.2050146623782, 5.5, 11.21);
    let circle = Seg2::Circle { c: [0.0, 0.0], r };
    let bore = Profile { o: [20.009999999999998, 1.225259122546926e-15, -3.000000000000002], n: axis, x: side, loops: vec![vec![circle]] };
    let bore = extrude(&bore, length).unwrap();
    let (a, b, c) = ([0.0, -0.01], [11.209999999999999, -0.01], [0.0, 11.200000000000001]);
    let o = [19.999999999999996, 1.2246467991473525e-15, -3.000000000000002];
    let half = Profile { o, n: [1.0605752387249069e-16, 0.0, 1.0], x: side, loops: vec![vec![Seg2::Line { a, b }, Seg2::Line { a: b, b: c }, Seg2::Line { a: c, b: a }]] };
    let sink = revolve(&half, o, [1.0, 6.123233995736764e-17, -1.0605752387249069e-16], TAU, 0.0).unwrap();
    let both = boolean(&bore, &sink, BoolOp::Fuse).unwrap();
    // The cone down to the bore, and the bore from there on.
    let deep = wide - r;
    let volume = PI / 3.0 * deep * (wide * wide + wide * r + r * r) + PI * r * r * (length - deep);
    assert_eq!(both.solids.len(), 1);
    assert!((bzk::gmass::volume(&both).unwrap() - volume).abs() < 1e-9 * volume);
}
