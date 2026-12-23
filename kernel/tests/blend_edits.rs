//! Face edits at corners of more than three faces and at hollows, against closed-form volumes.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gedit::{Edit, edit, remove},
    geom::{P3, Surface},
    gmass::volume,
    gprim::{box_brep, cylinder_brep},
    tess::tessellate,
};

const X: P3 = [1., 0., 0.];
const Y: P3 = [0., 1., 0.];
const Z: P3 = [0., 0., 1.];

fn closed(g: &GBrep) {
    let m = tessellate(g, 0.01, 0.1).unwrap();
    let mut open = std::collections::HashMap::new();
    for t in m.idx.chunks_exact(3) {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            *open.entry((a.min(b), a.max(b))).or_insert(0) += if a < b { 1 } else { -1 };
        }
    }
    assert!(open.values().all(|&x| x == 0));
}

/// The flat face with outward normal n at the height h along it.
fn flat(g: &GBrep, n: P3, h: f64) -> usize {
    let d = |a: P3, b: P3| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let at = |f: &bzk::gbrep::GFace| match &f.surf {
        Surface::Plane(a) => (d(a.z, n) * if f.rev { -1. } else { 1. } - 1.).abs() < 1e-9 && (d(a.o, n) - h).abs() < 1e-9,
        _ => false,
    };
    g.faces.iter().position(at).unwrap()
}

/// A bore that was the only way to a hollow: the hollow stays, with a shell of its own.
#[test]
fn a_hollow_loses_its_bore() {
    let b = box_brep([0.; 3], X, Y, Z, [20.; 3]);
    let g = boolean(&b, &box_brep([7.; 3], X, Y, Z, [6.; 3]), BoolOp::Cut).unwrap();
    let g = boolean(&g, &cylinder_brep([10., 10., 10.], Z, X, 2., 15.), BoolOp::Cut).unwrap();
    let bore: Vec<usize> = (0..g.faces.len()).filter(|&f| matches!(g.faces[f].surf, Surface::Cyl(..))).collect();
    let h = remove(&g, &bore).unwrap();
    closed(&h);
    assert_eq!((h.solids.len(), h.shells.len()), (1, 2));
    assert!((volume(&h).unwrap() - (8000. - 216.)).abs() < 1e-8);
}

/// A rib's slanted underside ends in the edge of the face that moves out: it goes on into the added slab,
/// and the rib's sides go on there as the walls of the notch.
#[test]
fn a_rib_goes_on_under_a_moved_face() {
    use bzk::poly::{Face, Solid};
    let rib = |x: f64| [[x, 0., 0.], [x, 0., 8.], [x, -8., 8.]];
    let (a, b) = (rib(-3.), rib(2.));
    let mut faces = vec![vec![a[0], a[1], a[2]], vec![b[0], b[2], b[1]]];
    faces.extend((0..3).map(|k| vec![a[(k + 1) % 3], a[k], b[k], b[(k + 1) % 3]]));
    let mut rib = bzk::gprim::from_poly(&Solid { faces: faces.into_iter().map(|l| Face::from_loops(vec![l])).collect() });
    if volume(&rib).unwrap() < 0. {
        rib.faces.iter_mut().for_each(|f| f.rev = !f.rev);
    }
    let g = boolean(&box_brep([-10., 0., 0.], X, Y, Z, [20., 20., 10.]), &rib, BoolOp::Fuse).unwrap();
    let v = volume(&g).unwrap();
    assert!((v - (4000. + 160.)).abs() < 1e-8);
    for d in [0.5, 1.5] {
        let h = edit(&g, &[flat(&g, [0., 0., -1.], 0.)], Edit::Offset(d)).unwrap();
        closed(&h);
        assert!((volume(&h).unwrap() - v - (400. * d - 5. * 0.5 * d * d)).abs() < 1e-8);
    }
}
