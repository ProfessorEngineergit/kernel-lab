//! Blends and moves that reach just as far as another edge of the face they end in.
use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gedit::{Edit, edit},
    gfillet::blend,
    gmass::volume,
    gprim::{box_brep, cylinder_brep},
};
use std::f64::consts::PI;

/// A block 40 long and 10 high with a bore of radius 3 through it, the middle of which is 3.5 from the front.
fn block(wide: f64) -> GBrep {
    let bore = cylinder_brep([20., 3.5, -5.], [0., 0., 1.], [1., 0., 0.], 3., 20.);
    boolean(&box_brep([0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [40., wide, 10.]), &bore, BoolOp::Cut).unwrap()
}

/// The rim of the bore on top.
fn rim(g: &GBrep) -> Vec<usize> {
    let on = |p: [f64; 3]| ((p[0] - 20.).hypot(p[1] - 3.5) - 3.).abs() < 1e-9 && (p[2] - 10.).abs() < 1e-9;
    (0..g.edges.len()).filter(|&e| { let e = &g.edges[e]; e.curve.as_ref().is_some_and(|c| [0., 0.3, 0.7].iter().all(|x| on(c.at(e.t0 + x * (e.t1 - e.t0))))) }).collect()
}

/// How many corners the top's boundaries come through more than once, and how many faces lie there.
fn top(g: &GBrep) -> (usize, usize) {
    let tops: Vec<_> = g.faces.iter().filter(|f| f.wires.iter().flatten().all(|u| (g.verts[g.edges[u.0].v0].p[2] - 10.).abs() < 1e-9)).collect();
    let mut vs: Vec<usize> = tops.iter().flat_map(|f| f.wires.iter().flatten()).map(|&(e, fw)| if fw { g.edges[e].v0 } else { g.edges[e].v1 }).collect();
    let all = vs.len();
    vs.sort_unstable();
    vs.dedup();
    (all - vs.len(), tops.len())
}

fn near(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-9 * b.abs(), "{a} {b}");
}

#[test]
fn a_blend_that_just_reaches_the_edge_shares_a_corner_with_it() {
    for (wide, touches, tops) in [(20., 1, 1), (7., 2, 2)] {
        let g = block(wide);
        let bored = 400. * wide - 90. * PI;
        let h = blend(&g, &rim(&g), 0.5, false).unwrap();
        // The ring a chamfer takes: a triangle whose middle runs round 3 + 1/6 from the axis.
        near(volume(&h).unwrap(), bored - 2. * PI * (3. + 0.5 / 3.) * 0.125);
        assert_eq!(top(&h), (touches, tops));
        let h = blend(&g, &rim(&g), 0.5, true).unwrap();
        // Of a round: a square less a quarter of a circle.
        let (sq, qu) = (0.25, PI / 16.);
        let m = sq * 3.25 - qu * (3.5 - 4. * 0.5 / (3. * PI));
        near(volume(&h).unwrap(), bored - 2. * PI * m);
        assert_eq!(top(&h), (touches, tops));
        // A hair less leaves the corner to itself.
        assert_eq!(top(&blend(&g, &rim(&g), 0.499, false).unwrap()), (0, 1));
    }
}

#[test]
fn a_bore_moved_up_to_a_wall_is_refused() {
    let g = block(20.);
    let wall = (0..g.faces.len()).find(|&f| matches!(g.faces[f].surf, bzk::geom::Surface::Cyl(..))).unwrap();
    assert!(edit(&g, &[wall], Edit::Offset(-0.5)).is_err());
    assert!(edit(&g, &[wall], Edit::Offset(-0.499)).is_ok());
}
