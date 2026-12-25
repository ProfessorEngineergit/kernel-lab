//! Rounds between two faces that share no edge: over a step, a groove, a lip, a chamfer or an old round between
//! them, against the ordinary round of the part made without what lies between.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude, revolve},
    geom::{Curve, P2, P3, Surface, add, cross, dist, dot, mul},
    gfillet::{RunBlend, Section, Size, blend, blend_faces, blend_with},
    gmass::props,
    gprim::{box_brep, cylinder_brep},
    gshell::pick_faces,
    tess::tessellate,
};
use std::f64::consts::PI;

const X: P3 = [1., 0., 0.];
const Y: P3 = [0., 1., 0.];
const Z: P3 = [0., 0., 1.];

fn sound(g: &GBrep) -> f64 {
    let m = tessellate(g, 0.02, 0.05).unwrap();
    let mut open = std::collections::HashMap::new();
    let mut v = 0.;
    for t in m.idx.chunks_exact(3) {
        let p = [0, 1, 2].map(|i| m.pos[t[i] as usize]);
        v += dot(p[0], cross(p[1], p[2])) / 6.;
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            *open.entry((a.min(b), a.max(b))).or_insert(0) += if a < b { 1 } else { -1 };
        }
    }
    assert!(open.values().all(|&x| x == 0));
    assert_eq!(g.solids.len(), 1);
    let x = props(g).unwrap().volume;
    assert!((x - v).abs() < 2e-3 * x);
    x
}

fn outline(p: &[P2]) -> Vec<Seg2> {
    (0..p.len()).map(|k| Seg2::Line { a: p[k], b: p[(k + 1) % p.len()] }).collect()
}

/// A bar of this outline, 25 long along z.
fn bar(p: &[P2]) -> GBrep {
    extrude(&Profile { o: [0.; 3], n: Z, x: X, loops: vec![outline(p)] }, 25.).unwrap()
}

fn between(g: &GBrep, p: P3, q: P3, r: f64, s: Section) -> Result<GBrep, String> {
    let f = pick_faces(g, &[p, q]).unwrap();
    blend_faces(g, f[0], f[1], r, s)
}

const ROUND: f64 = 1. - PI / 4.;

/// The corner of a bar in all kinds of shapes: the ball comes to the same place.
#[test]
fn over_what_parts_two_faces_of_a_bar() {
    let shapes: [&[P2]; 5] = [
        // A step, a chamfer, a lip that stands out, a groove, several steps.
        &[[0., 0.], [30., 0.], [30., 18.], [28., 18.], [28., 20.], [0., 20.]],
        &[[0., 0.], [30., 0.], [30., 17.], [28., 20.], [0., 20.]],
        &[[0., 0.], [30., 0.], [30., 18.], [31., 18.], [31., 21.], [28., 21.], [28., 20.], [0., 20.]],
        &[[0., 0.], [30., 0.], [30., 16.], [29., 16.], [29., 17.], [30., 17.], [27., 20.], [0., 20.]],
        &[[0., 0.], [30., 0.], [30., 17.], [29., 17.], [29., 18.], [28., 18.], [28., 19.], [27., 19.], [27., 20.], [0., 20.]],
    ];
    for (k, p) in shapes.iter().enumerate() {
        let g = bar(p);
        for (s, off) in [(Section::Round, ROUND * 25.), (Section::Chamfer, 12.5)] {
            for swap in [false, true] {
                let (a, b) = ([30., 8., 12.], [12., 20., 12.]);
                let h = if swap { between(&g, b, a, 5., s) } else { between(&g, a, b, 5., s) }.unwrap_or_else(|e| panic!("shape {k}: {e}"));
                assert!((sound(&h) - (600. - off) * 25.).abs() < 1e-6, "shape {k}");
                assert_eq!(h.faces.len(), 7);
            }
        }
        let h = between(&g, [30., 8., 12.], [12., 20., 12.], 5., Section::Curvature).unwrap();
        assert!(sound(&h) > (600. - ROUND * 25.) * 25. - 10. && sound(&h) < 600. * 25.);
        // Too small to reach over it.
        let e = between(&g, [30., 8., 12.], [12., 20., 12.], 0.9, Section::Round).unwrap_err();
        assert!(e.starts_with("blend: "), "{e}");
    }
}

/// In the corner of an angle: a groove, a little step, a rib in the corner.
#[test]
fn over_what_lies_in_a_corner() {
    let shapes: [&[P2]; 3] = [
        &[[0., 0.], [30., 0.], [30., 30.], [20., 30.], [20., 11.], [19., 11.], [19., 10.], [0., 10.]],
        &[[0., 0.], [30., 0.], [30., 30.], [20., 30.], [20., 12.], [22., 12.], [22., 10.], [0., 10.]],
        &[[0., 0.], [30., 0.], [30., 30.], [20., 30.], [20., 10.], [19., 10.], [19., 8.], [17., 8.], [17., 10.], [0., 10.]],
    ];
    for (k, p) in shapes.iter().enumerate() {
        let g = bar(p);
        let h = between(&g, [20., 25., 12.], [5., 10., 12.], 5., Section::Round).unwrap_or_else(|e| panic!("shape {k}: {e}"));
        assert!((sound(&h) - (500. + ROUND * 25.) * 25.).abs() < 1e-6, "shape {k}");
        assert_eq!(h.faces.len(), 9);
    }
}

/// Closed runs: a boss on a plate with a collar or an undercut at its foot, the rim of a pin with a step.
#[test]
fn round_a_boss() {
    let turned = |p: &[P2]| revolve(&Profile { o: [0.; 3], n: [0., -1., 0.], x: X, loops: vec![outline(p)] }, [0.; 3], Z, 2. * PI, 0.).unwrap();
    // The outline with a foot at (10, 5) and a rim at (10, 20), and the plain part.
    let foot: [&[P2]; 3] = [&[[11., 5.], [11., 6.], [10., 6.]], &[[9., 5.], [9., 6.], [10., 6.]], &[[12., 5.], [10., 7.]]];
    let part = |f: &[P2], r: &[P2]| turned(&[&[[0., 0.], [30., 0.], [30., 5.]], f, r, &[[0., 20.]]].concat());
    let plain = part(&[[10., 5.]], &[[10., 20.]]);
    let edge = |g: &GBrep, p: P3| (0..g.edges.len()).find(|&e| { let ed = &g.edges[e]; ed.curve.as_ref().is_some_and(|c| dist(c.at(c.project(p, None)), p) < 1e-6 && dist(c.at(ed.t0 + 0.3), c.at(ed.t0)) > 1. && (c.at(ed.t0 + 0.3)[2] - p[2]).abs() < 1e-9) }).unwrap();
    let want = sound(&blend(&plain, &[edge(&plain, [0., 10., 5.])], 4., true).unwrap());
    for f in foot {
        let g = part(f, &[[10., 20.]]);
        let h = between(&g, [0., 20., 5.], [0., 10., 12.], 4., Section::Round).unwrap();
        assert!((sound(&h) - want).abs() < 1e-6 * want);
        assert!(h.faces.iter().any(|f| matches!(f.surf, Surface::Torus(_, r, q) if (r - 14.).abs() < 1e-9 && (q - 4.).abs() < 1e-9)));
        // Goes over into both with their curvature.
        assert!(sound(&between(&g, [0., 20., 5.], [0., 10., 12.], 4., Section::Curvature).unwrap()) < want);
    }
    let want = sound(&blend(&plain, &[edge(&plain, [0., 10., 20.])], 4., true).unwrap());
    let g = part(&[[10., 5.]], &[[10., 18.], [9., 18.], [9., 20.]]);
    let h = between(&g, [0., 10., 12.], [0., 3., 20.], 4., Section::Round).unwrap();
    assert!((sound(&h) - want).abs() < 1e-6 * want);
}

/// Freeform: a pin at a slant with a collar at its foot.
#[test]
fn at_the_foot_of_a_slanted_pin() {
    let a = box_brep([-30., -30., -8.], X, Y, Z, [60., 60., 8.]);
    let (d, x) = ([0.3f64.sin(), 0., 0.3f64.cos()], [0.3f64.cos(), 0., -0.3f64.sin()]);
    let b = cylinder_brep([-3. * d[0], 0., -3. * d[2]], d, x, 9., 33.);
    let plain = boolean(&a, &b, BoolOp::Fuse).unwrap();
    let e = (0..plain.edges.len()).find(|&e| matches!(plain.edges[e].curve, Some(Curve::Ellipse { .. }))).unwrap();
    let on = add([0., 9., 0.], mul(d, 15.));
    let collar = boolean(&plain, &cylinder_brep([0., 0., -3.], Z, X, 11., 4.), BoolOp::Fuse).unwrap();
    for (r, s) in [(4., Section::Round), (5., Section::Curvature), (5., Section::Conic(0.6))] {
        let want = sound(&blend_with(&plain, &[RunBlend { edges: vec![e], size: Size::Constant(r), section: s }]).unwrap());
        let h = between(&collar, [25., 0., 0.], on, r, s).unwrap();
        assert!((sound(&h) - want).abs() < 1e-4, "{} {want}", sound(&h));
        // From an old round or a chamfer there `gedit::remove` does not always come back; if it does, right.
        for fillet in [false, true] {
            match between(&blend(&plain, &[e], 1., fillet).unwrap(), [25., 0., 0.], on, r, s) {
                Ok(h) => assert!((sound(&h) - want).abs() < 1e-4, "{} {want}", sound(&h)),
                Err(e) => assert!(e.starts_with("blend: what lies between"), "{e}"),
            }
        }
    }
}

/// A notch in the middle of an edge, shallower than the ball's contacts.
#[test]
fn over_a_notch_in_an_edge() {
    let g = box_brep([0.; 3], X, Y, Z, [30., 20., 25.]);
    let n = box_brep([10., 19., 24.], X, Y, Z, [5., 3., 3.]);
    let g = boolean(&g, &n, BoolOp::Cut).unwrap();
    let h = between(&g, [3., 3., 25.], [3., 20., 3.], 4., Section::Round).unwrap();
    assert!((sound(&h) - (15000. - ROUND * 16. * 30.)).abs() < 1e-6);
    assert_eq!(h.faces.len(), 7);
    // This one goes past the contact in the top: there is nothing to touch there, so the edge is
    // rounded on either side of it and the notch stays.
    let n = box_brep([10., 15., 24.], X, Y, Z, [5., 7., 3.]);
    let g = boolean(&g, &n, BoolOp::Cut).unwrap();
    let h = between(&g, [3., 3., 25.], [3., 20., 3.], 4., Section::Round).unwrap();
    assert!((sound(&h) - (15000. - 25. - ROUND * 16. * 25.)).abs() < 1e-6, "{}", sound(&h));
}

#[test]
fn what_is_refused() {
    let g = box_brep([0.; 3], X, Y, Z, [30., 20., 25.]);
    let e = between(&g, [30., 8., 12.], [12., 20., 12.], 5., Section::Round).unwrap_err();
    assert!(e.contains("share an edge"), "{e}");
    let e = between(&g, [30., 8., 12.], [0., 8., 12.], 5., Section::Round).unwrap_err();
    assert!(e.starts_with("blend: "), "{e}");
    // A groove deeper than the ball reaches: some of it would stay.
    let g = bar(&[[0., 0.], [30., 0.], [30., 18.], [15., 18.], [15., 20.], [0., 20.]]);
    let e = between(&g, [30., 8., 12.], [5., 20., 12.], 5., Section::Round).unwrap_err();
    assert!(e.starts_with("blend: "), "{e}");
    assert!(blend_faces(&g, 0, 99, 1., Section::Round).is_err());
}
