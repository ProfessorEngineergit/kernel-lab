//! Lofts and sweeps from flat faces of a solid, sewn to it: the volumes add up, the faces are gone
//! and the solid is one.

use bzk::{
    gbrep::GBrep,
    gcreate::{LoftEnd, LoftOptions, LoftSection, Profile, Seg2, Seg3, SweepOptions, extrude, joined, loft_with, revolve, sweep_with, taper},
    geom::{P2, P3, Surface, dist, dot, mul, sub},
    gmass::props,
};
use std::f64::consts::{PI, TAU};

const X: P3 = [1.0, 0.0, 0.0];
const Y: P3 = [0.0, 1.0, 0.0];
const Z: P3 = [0.0, 0.0, 1.0];

fn poly(p: &[P2]) -> Vec<Seg2> { (0..p.len()).map(|i| Seg2::Line { a: p[i], b: p[(i + 1) % p.len()] }).collect() }
fn rect(a: f64, b: f64) -> Vec<Seg2> { poly(&[[-a, -b], [a, -b], [a, b], [-a, b]]) }
fn circle(r: f64) -> Vec<Seg2> { vec![Seg2::Circle { c: [0.0, 0.0], r }] }
fn flat(z: f64, loops: Vec<Vec<Seg2>>) -> Profile { Profile { o: [0.0, 0.0, z], n: Z, x: X, loops } }
fn volume(g: &GBrep) -> f64 { props(g).unwrap().volume }
fn near(a: f64, b: f64, rel: f64) { assert!((a - b).abs() <= rel * b.abs(), "{a} is not {b}: {:e}", (a - b) / b) }
/// The flat face with this outward normal whose first corner is nearest to a point.
fn face(g: &GBrep, n: P3, p: P3) -> usize {
    let far = |f: usize| { let e = &g.edges[g.faces[f].wires[0][0].0]; dist(g.verts[e.v0].p, p) };
    (0..g.faces.len())
        .filter(|&f| matches!(&g.faces[f].surf, Surface::Plane(a) if dot(mul(a.z, if g.faces[f].rev { -1.0 } else { 1.0 }), n) > 1.0 - 1e-9 && dot(sub(p, a.o), n).abs() < 1e-7))
        .min_by(|a, b| far(*a).total_cmp(&far(*b)))
        .unwrap()
}
/// Vertices - edges + faces - rims within faces, which is 2 less 2 per handle.
fn euler(g: &GBrep) -> i64 {
    let rims: usize = g.faces.iter().map(|f| f.wires.len() - 1).sum();
    g.verts.len() as i64 - g.edges.len() as i64 + g.faces.len() as i64 - rims as i64
}

#[test]
fn a_loft_on_a_face() {
    let turned = revolve(&Profile { o: [0.0; 3], n: [0.0, -1.0, 0.0], x: X, loops: vec![poly(&[[0.0, 0.0], [9.0, 0.0], [7.0, 5.0], [0.0, 5.0]])] }, [0.0; 3], Z, TAU, 0.0).unwrap();
    let blocks = [
        extrude(&flat(0.0, vec![rect(8.0, 5.0)]), 5.0).unwrap(),
        taper(&flat(0.0, vec![rect(8.0, 5.0)]), 5.0, 0.2).unwrap(),
        extrude(&flat(0.0, vec![rect(8.0, 5.0), circle(2.0)]), 5.0).unwrap(),
        extrude(&flat(0.0, vec![circle(6.0)]), 5.0).unwrap(),
        turned,
    ];
    for (k, block) in blocks.iter().enumerate() {
        let f = face(block, Z, [8.0, 5.0, 5.0]);
        for l in [rect(5.0, 5.0), circle(4.0)] {
            let up = flat(15.0, if k == 2 { vec![l, circle(1.0)] } else { vec![l] });
            for start in [LoftEnd::Free, LoftEnd::Square(1.0), LoftEnd::Tangent(1.0)] {
                let made = loft_with(&[LoftSection::Face(block, f), LoftSection::Profile(&up)], &LoftOptions { start, ..Default::default() }).unwrap();
                let one = joined(block, &[f], &made).unwrap();
                near(volume(&one), volume(block) + volume(&made), 1e-10);
                assert_eq!((one.solids.len(), one.shells.len(), euler(&one)), (1, 1, if k == 2 { 0 } else { 2 }));
            }
        }
    }
    // Walls that stay in one plane become one face.
    let made = loft_with(&[LoftSection::Face(&blocks[0], face(&blocks[0], Z, [8.0, 5.0, 5.0])), LoftSection::Profile(&flat(9.0, vec![rect(8.0, 5.0)]))], &LoftOptions { start: LoftEnd::Square(1.0), ..Default::default() }).unwrap();
    assert_eq!(joined(&blocks[0], &[face(&blocks[0], Z, [8.0, 5.0, 5.0])], &made).unwrap().faces.len(), 6);
}

#[test]
fn a_handle_between_two_faces() {
    let u = extrude(&flat(0.0, vec![poly(&[[-20.0, 0.0], [20.0, 0.0], [20.0, 20.0], [10.0, 20.0], [10.0, 8.0], [-10.0, 8.0], [-10.0, 20.0], [-20.0, 20.0]])]), 10.0).unwrap();
    let on = [face(&u, Y, [-20.0, 20.0, 0.0]), face(&u, Y, [20.0, 20.0, 0.0])];
    let arch = vec![Seg3::Arc { a: [-15.0, 20.0, 5.0], m: [0.0, 35.0, 5.0], b: [15.0, 20.0, 5.0] }];
    let ends = [LoftSection::Face(&u, on[0]), LoftSection::Face(&u, on[1])];
    let made = loft_with(&ends, &LoftOptions { centre: Some(arch.clone()), ..Default::default() }).unwrap();
    let one = joined(&u, &on, &made).unwrap();
    near(volume(&one), 5600.0 + 1500.0 * PI, 1e-10);
    assert_eq!((one.solids.len(), one.shells.len(), euler(&one)), (1, 1, 0));
    // The same outline carried along the arch.
    let own = Profile { o: [-15.0, 20.0, 5.0], n: Y, x: X, loops: vec![rect(5.0, 5.0)] };
    let one = joined(&u, &on, &sweep_with(&own, &arch, &SweepOptions::default()).unwrap()).unwrap();
    near(volume(&one), 5600.0 + 1500.0 * PI, 1e-12);
    // Without a line the outlines would shrink to nothing half way.
    let e = loft_with(&ends, &LoftOptions { start: LoftEnd::Square(1.0), end: LoftEnd::Square(1.0), ..Default::default() }).unwrap_err();
    assert!(e.contains("centre line"), "{e}");
}

#[test]
fn refused_with_a_reason() {
    let block = extrude(&flat(0.0, vec![rect(8.0, 5.0)]), 5.0).unwrap();
    let f = face(&block, Z, [8.0, 5.0, 5.0]);
    let no = |on: usize, made: &GBrep, why: &str| { let e = joined(&block, &[on], made).unwrap_err(); assert!(e.contains(why), "{e}") };
    let boss = extrude(&flat(5.0, vec![rect(8.0, 4.0)]), 5.0).unwrap();
    no(f, &boss, "not the face's");
    let inside = extrude(&flat(5.0, vec![rect(8.0, 5.0)]), -3.0).unwrap();
    no(f, &inside, "not the face's");
    // Round and back into the block.
    let own = Profile { o: [0.0, 0.0, 5.0], n: Z, x: X, loops: vec![rect(8.0, 5.0)] };
    let hook = sweep_with(&own, &[Seg3::Line { a: [0.0, 0.0, 5.0], b: [0.0, 0.0, 10.0] }, Seg3::Arc { a: [0.0, 0.0, 10.0], m: [12.0, 0.0, 22.0], b: [24.0, 0.0, 10.0] }, Seg3::Line { a: [24.0, 0.0, 10.0], b: [24.0, 0.0, 2.0] }, Seg3::Arc { a: [24.0, 0.0, 2.0], m: [15.0, 0.0, -7.0], b: [6.0, 0.0, 2.0] }], &SweepOptions::default()).unwrap();
    no(f, &hook, "crosses");
}

/// A plain fuse of what starts smoothly at a face, and of a handle that comes back to the solid.
#[test]
fn fused_where_the_walls_go_on() {
    let fused = |a: &GBrep, b: &GBrep| bzk::gbool::boolean_with_origins(a, b, bzk::gbool::BoolOp::Fuse).unwrap();
    let block = extrude(&flat(0.0, vec![rect(8.0, 5.0)]), 5.0).unwrap();
    for top in [rect(5.0, 5.0), rect(5.0, 3.0), circle(4.0)] {
        let secs = [LoftSection::Profile(&flat(5.0, vec![rect(8.0, 5.0)])), LoftSection::Profile(&flat(15.0, vec![top]))];
        let made = loft_with(&secs, &LoftOptions { start: LoftEnd::Square(1.0), ..Default::default() }).unwrap();
        for (a, b) in [(&block, &made), (&made, &block)] {
            let (one, from) = fused(a, b);
            near(volume(&one), 800.0 + volume(&made), 1e-10);
            assert_eq!((one.solids.len(), one.shells.len(), from.len()), (1, 1, one.faces.len()));
        }
    }
    let u = extrude(&flat(0.0, vec![poly(&[[-20.0, 0.0], [20.0, 0.0], [20.0, 20.0], [10.0, 20.0], [10.0, 8.0], [-10.0, 8.0], [-10.0, 20.0], [-20.0, 20.0]])]), 10.0).unwrap();
    let own = Profile { o: [-15.0, 20.0, 5.0], n: Y, x: X, loops: vec![rect(5.0, 5.0)] };
    let arch = vec![Seg3::Arc { a: [-15.0, 20.0, 5.0], m: [0.0, 35.0, 5.0], b: [15.0, 20.0, 5.0] }];
    let (one, from) = fused(&u, &sweep_with(&own, &arch, &SweepOptions::default()).unwrap());
    near(volume(&one), 5600.0 + 1500.0 * PI, 1e-10);
    assert_eq!((one.solids.len(), euler(&one), from.len()), (1, 0, one.faces.len()));
}
