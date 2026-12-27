//! Moving some solids of a body where they are: what `GBrep::moved_solids` may and may not touch.

use bzk::{
    gbrep::{GBrep, solids},
    geom::{Motion, P3},
    gmass::volume,
    gprim::{bbox, box_brep, cylinder_brep, merge_all},
};

fn boxed(x: f64) -> GBrep {
    box_brep([x, 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [2., 3., 4.])
}

/// A box, a cylinder and a box, apart from each other.
fn three() -> GBrep {
    let round = cylinder_brep([20., 0., 0.], [0., 0., 1.], [1., 0., 0.], 2., 4.);
    merge_all([&boxed(0.), &round, &boxed(40.)])
}

fn near(a: (P3, P3), b: (P3, P3)) {
    for (x, y) in a.0.iter().chain(&a.1).zip(b.0.iter().chain(&b.1)) {
        assert!((x - y).abs() < 1e-9, "{a:?} {b:?}");
    }
}

fn check(which: &[usize], m: &Motion) {
    let g = three();
    let (r, faces) = g.moved_solids(which, m).unwrap();
    assert_eq!(r.solids, g.solids);
    assert_eq!(r.shells, g.shells);
    assert!((volume(&r).unwrap() - volume(&g).unwrap()).abs() < 1e-8);
    for s in 0..g.solids.len() {
        let was = solids(&g, &[s]);
        let want = if which.contains(&s) { was.moved(m) } else { was };
        let got = solids(&r, &[s]);
        near(bbox(&got), bbox(&want));
        assert!((volume(&got).unwrap() - volume(&want).unwrap()).abs() < 1e-8);
        for &f in g.solids[s].iter().flat_map(|&sh| &g.shells[sh]) {
            assert_eq!(faces.contains(&f), which.contains(&s));
        }
    }
}

#[test]
fn only_the_chosen_solids_move_and_everything_keeps_its_place_in_the_order() {
    let shift = |p: P3| [p[0] + 5., p[1] - 7., p[2] + 1.];
    let same = |d: P3| d;
    let quarter = |p: P3| [-p[1], p[0], p[2]];
    for which in [&[0][..], &[1], &[0, 2], &[0, 1, 2]] {
        check(which, &Motion { pt: &shift, dir: &same });
        check(which, &Motion { pt: &quarter, dir: &quarter });
    }
}

#[test]
fn there_and_back_is_the_body_it_was() {
    let (there, back) = (|p: P3| [p[0] + 5., p[1], p[2]], |p: P3| [p[0] - 5., p[1], p[2]]);
    let same = |d: P3| d;
    let g = three();
    let (r, _) = g.moved_solids(&[1], &Motion { pt: &there, dir: &same }).unwrap();
    let (r, _) = r.moved_solids(&[1], &Motion { pt: &back, dir: &same }).unwrap();
    near(bbox(&solids(&r, &[1])), bbox(&solids(&g, &[1])));
}

#[test]
fn a_solid_that_shares_a_corner_with_another_does_not_move_alone() {
    let shift = |p: P3| [p[0] + 5., p[1], p[2]];
    let same = |d: P3| d;
    let m = Motion { pt: &shift, dir: &same };
    let mut g = merge_all([&boxed(0.), &boxed(2.)]);
    let edges = g.edges.len();
    assert!(g.moved_solids(&[0], &m).is_some());
    g.edges[edges / 2].v0 = g.edges[0].v0;
    assert!(g.moved_solids(&[0], &m).is_none());
    assert!(g.moved_solids(&[1], &m).is_none());
    assert!(g.moved_solids(&[0, 1], &m).is_some());
}
