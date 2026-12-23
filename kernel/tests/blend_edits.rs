//! Face edits at corners of more than three faces and at hollows, against closed-form volumes.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gedit::{Edit, edit, remove},
    gfillet::blend,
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

/// Edges of the solid whose middle lies where `at` says.
fn edges_at(g: &GBrep, at: &dyn Fn(P3) -> bool) -> Vec<usize> {
    let mid = |e: &bzk::gbrep::GEdge| e.curve.as_ref().map(|c| c.at(0.5 * (e.t0 + e.t1)));
    (0..g.edges.len()).filter(|&e| mid(&g.edges[e]).is_some_and(at)).collect()
}

fn not_flat(g: &GBrep) -> Vec<usize> {
    (0..g.faces.len()).filter(|&f| !matches!(g.faces[f].surf, Surface::Plane(_))).collect()
}

/// A plate with round corners and a round all along its top.
fn rounded_plate(top: f64) -> GBrep {
    let g = box_brep([0.; 3], X, Y, Z, [40., 30., 10.]);
    let upright = edges_at(&g, &|p| p[2] == 5.);
    let g = blend(&g, &upright, 6., true).unwrap();
    blend(&g, &edges_at(&g, &|p| p[2] == 10. && p[1] == 0.), top, true).unwrap()
}

const CORNERS: f64 = (4. - std::f64::consts::PI) * 36.;

/// The round along the whole top goes: every piece of it leaves the edge below.
#[test]
fn a_ring_of_rounds_goes() {
    let g = rounded_plate(1.);
    let ring: Vec<usize> = not_flat(&g).into_iter().filter(|&f| !matches!(g.faces[f].surf, Surface::Cyl(ref a, r) if r == 6. && a.z[2].abs() > 0.9)).collect();
    assert_eq!(ring.len(), 8);
    let h = remove(&g, &ring).unwrap();
    closed(&h);
    assert_eq!(h.faces.len(), 10);
    assert!((volume(&h).unwrap() - 10. * (1200. - CORNERS)).abs() < 1e-7);
}

/// All rounds of a block, with the balls at its corners.
#[test]
fn a_block_loses_all_its_rounds() {
    let g = box_brep([0.; 3], X, Y, Z, [20., 16., 10.]);
    let g = blend(&g, &(0..12).collect::<Vec<_>>(), 2., true).unwrap();
    assert_eq!(g.faces.len(), 26);
    let h = remove(&g, &not_flat(&g)).unwrap();
    closed(&h);
    assert_eq!((h.faces.len(), h.edges.len(), h.verts.len()), (6, 12, 8));
    assert!((volume(&h).unwrap() - 3200.).abs() < 1e-8);
}

/// A push that uses up the round beside the moved face leaves a sharp edge there.
#[test]
fn a_move_uses_up_the_rounds() {
    let g = rounded_plate(1.);
    let side = flat(&g, [0., -1., 0.], 0.);
    let h = edit(&g, &[side], Edit::Offset(-2.)).unwrap();
    closed(&h);
    // The bottom has a sharp edge and stays.
    let bottom = flat(&h, [0., 0., -1.], 0.);
    assert_eq!(h.faces[bottom].wires.len(), 1);
    let corners = (4. - std::f64::consts::PI) * 16.;
    assert!((volume(&h).unwrap() - 8. * (36. * 26. - corners)).abs() < 1e-7);
}

/// A round that ended against a wall left its edge there in two pieces: it goes all the same.
#[test]
fn a_round_against_a_wall_goes() {
    let g = boolean(&box_brep([0.; 3], X, Y, Z, [6., 20., 5.]), &box_brep([6., 0., 0.], X, Y, Z, [24., 6., 5.]), BoolOp::Fuse).unwrap();
    let was = volume(&g).unwrap();
    let g = blend(&g, &edges_at(&g, &|p| p[2] == 5. && p[1] == 6.), 1., true).unwrap();
    let h = remove(&g, &not_flat(&g)).unwrap();
    closed(&h);
    assert!((volume(&h).unwrap() - was).abs() < 1e-8);
}

/// The edges whose middles are nearest to the points.
fn nearest(g: &GBrep, at: &[P3]) -> Vec<usize> {
    let far = |e: usize, p: P3| g.edges[e].curve.as_ref().map_or(f64::INFINITY, |c| {
        let q = c.at(0.5 * (g.edges[e].t0 + g.edges[e].t1));
        (0..3).map(|k| (q[k] - p[k]).powi(2)).sum::<f64>()
    });
    at.iter().map(|&p| (0..g.edges.len()).min_by(|&a, &b| far(a, p).total_cmp(&far(b, p))).unwrap()).collect()
}

/// A bore through the strip that a round or chamfer takes: before it or after it, the same solid.
fn bored_first_or_last(g: &GBrep, bore: &GBrep, whole: P3, left: P3, size: f64) {
    for fillet in [true, false] {
        let last = boolean(&blend(g, &nearest(g, &[whole]), size, fillet).unwrap(), bore, BoolOp::Cut).unwrap();
        let first = boolean(g, bore, BoolOp::Cut).unwrap();
        let first = blend(&first, &nearest(&first, &[left]), size, fillet).unwrap();
        closed(&first);
        let (a, b) = (volume(&first).unwrap(), volume(&last).unwrap());
        assert!((a - b).abs() < 1e-6 * b, "{a} {b}, round {fillet}");
    }
}

#[test]
fn a_bore_in_a_rim_of_lines_and_arcs() {
    use bzk::gcreate::{Profile, Seg2, extrude};
    let rim = vec![
        Seg2::Line { a: [-8., -10.], b: [8., -10.] },
        Seg2::Arc { a: [8., -10.], m: [18., 0.], b: [8., 10.] },
        Seg2::Line { a: [8., 10.], b: [-8., 10.] },
        Seg2::Arc { a: [-8., 10.], m: [-18., 0.], b: [-8., -10.] },
    ];
    let g = extrude(&Profile { o: [0.; 3], n: Z, x: X, loops: vec![rim] }, 8.).unwrap();
    bored_first_or_last(&g, &cylinder_brep([0., -7., -1.], Z, X, 0.8, 10.), [0., -10., 8.], [0., -10., 8.], 4.);
}

#[test]
fn a_bore_beside_an_edge_between_a_flat_and_a_round_face() {
    let g = boolean(&cylinder_brep([0.; 3], Z, X, 5., 20.), &box_brep([-6., 0., -1.], X, Y, Z, [12., 6., 22.]), BoolOp::Cut).unwrap();
    bored_first_or_last(&g, &cylinder_brep([4., 1., 10.], [0., -1., 0.], X, 0.3, 10.), [5., 0., 10.], [5., 0., 10.], 1.);
}

#[test]
fn a_bore_beside_an_edge_that_ends_at_a_wall() {
    let g = boolean(&box_brep([0.; 3], X, Y, Z, [20., 10., 5.]), &box_brep([12., 0., 5.], X, Y, Z, [8., 10., 10.]), BoolOp::Fuse).unwrap();
    bored_first_or_last(&g, &cylinder_brep([6., 1.5, -1.], Z, X, 0.3, 8.), [6., 0., 5.], [6., 0., 5.], 2.);
}
