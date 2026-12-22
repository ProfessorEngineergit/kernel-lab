//! Sections at small angles, near turning points and near contacts, checked by volume balance.
use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    geom::Ax,
    gmass::volume,
    gprim::{box_brep, cylinder_brep, torus_brep},
};
use std::f64::consts::PI;

const X: [f64; 3] = [1., 0., 0.];
const Y: [f64; 3] = [0., 1., 0.];
const Z: [f64; 3] = [0., 0., 1.];

fn vol(g: &GBrep) -> f64 {
    volume(g).unwrap()
}

/// Fuse + common = a + b and cut + common = a; the common volume.
fn balance(a: &GBrep, b: &GBrep, name: &str) -> f64 {
    let run = |op| vol(&boolean(a, b, op).unwrap_or_else(|e| panic!("{name}: {e:?}")));
    let (f, c, i) = (run(BoolOp::Fuse), run(BoolOp::Cut), run(BoolOp::Common));
    let (va, vb) = (vol(a), vol(b));
    assert!((f + i - va - vb).abs() < 1e-7 * (va + vb), "{name}: fuse {f} common {i} a {va} b {vb}");
    assert!((c + i - va).abs() < 1e-7 * va, "{name}: cut {c} common {i} a {va}");
    assert!(i > 0. && i < va.min(vb), "{name}: common {i}");
    i
}

/// Two equal cylinders whose axes lie 3 degrees apart: the section turns back close to the end
/// of one of them, where the discriminant along the rulings vanishes.
#[test]
fn equal_cylinders_at_a_small_angle() {
    let t = 3f64.to_radians();
    for (dx, dy) in [(0.9, 0.4), (2.5, 1.0), (4.0, 0.3)] {
        let a = cylinder_brep([0., 0., -27.5], Z, X, 3.5, 55.);
        let b = cylinder_brep([dx, dy, -30.], [t.sin(), 0., t.cos()], Y, 3.5, 61.);
        balance(&a, &b, &format!("offset {dx} {dy}"));
    }
}

/// A thin cylinder through the tube of a torus, narrower than the distance between two sampled
/// meridians: its two loops must not be missed.
#[test]
fn thin_hole_through_a_torus() {
    let (rr, r, q) = (50., 10., 0.3);
    let t = torus_brep(Ax { o: [0.; 3], z: Z, x: X, y: Y }, rr, r);
    for k in 0..5 {
        let u = 0.31 + 1.1 * k as f64;
        let c = cylinder_brep([rr * u.cos(), rr * u.sin(), -20.], Z, X, q, 40.);
        let i = balance(&t, &c, &format!("angle {u}"));
        let flat = 2. * r * PI * q * q;
        assert!((i - flat).abs() < 1e-3 * flat, "{i} against {flat}");
    }
}

/// A block standing on the plane of a torus's top circle, which it touches from above: they share
/// no volume and only a curve, so no solid may come out joined or lose anything.
#[test]
fn block_resting_on_a_torus() {
    let t = torus_brep(Ax { o: [0.; 3], z: Z, x: X, y: Y }, 20., 5.);
    let b = box_brep([-40., -40., 5.], X, Y, Z, [80., 80., 10.]);
    // A refusal is allowed (the fuse is not a manifold solid); a wrong volume is not.
    if let Ok(c) = boolean(&b, &t, BoolOp::Cut) {
        assert!((vol(&c) - 64_000.).abs() < 1e-7 * 64_000., "cut {}", vol(&c));
    }
    // The same block 2 lower goes through the tube.
    let b = box_brep([-40., -40., 3.], X, Y, Z, [80., 80., 10.]);
    let i = balance(&b, &t, "block through the tube");
    // The part of the tube above its height 3: a circular segment turned about the axis.
    let a = (3f64 / 5.).acos();
    let seg = 25. * (a - a.sin() * a.cos());
    assert!((i - 2. * PI * 20. * seg).abs() < 1e-7 * i, "{i}");
}
