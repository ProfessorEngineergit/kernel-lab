//! Faces moved and tilted that go over into rounds: the rounds follow with their radius.
use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gedit::{Edit, edit, remove},
    gfillet::blend,
    gmass::volume,
    gprim::box_brep,
    geom::{Ax, Surface},
};
use std::f64::consts::PI;

const Z: [f64; 3] = [0., 0., 1.];

fn block(size: [f64; 3]) -> GBrep {
    box_brep([0.; 3], [1., 0., 0.], [0., 1., 0.], Z, size)
}

/// The edges whose middle lies at height z.
fn at_height(g: &GBrep, z: f64) -> Vec<usize> {
    (0..g.edges.len())
        .filter(|&e| {
            let ed = &g.edges[e];
            (ed.curve.as_ref().unwrap().at(0.5 * (ed.t0 + ed.t1))[2] - z).abs() < 1e-9
        })
        .collect()
}

fn flat_at(g: &GBrep, z: f64) -> usize {
    g.faces
        .iter()
        .position(|f| matches!(&f.surf, Surface::Plane(ax) if (ax.o[2] - z).abs() < 1e-9 && ax.z[2].abs() > 0.999))
        .unwrap()
}

/// The flat face put a distance d up, turned by the angle a about the y axis through its frame's origin.
fn moved(g: &GBrep, f: usize, d: f64, a: f64) -> Edit {
    let (s, c) = a.sin_cos();
    let ax = Ax { o: [0., 0., 20. + d], z: [s, 0., c], x: [c, 0., -s], y: [0., 1., 0.] };
    let ax = if g.faces[f].rev { Ax { z: ax.z.map(|x| -x), x: ax.x.map(|x| -x), ..ax } } else { ax };
    Edit::Onto(vec![(Surface::Plane(ax), None)])
}

/// Pulling up the top of a rounded block gives the higher block, rounded.
#[test]
fn push_the_top_of_a_rounded_block() {
    let made = |h: f64| {
        let g = block([40., 30., h]);
        let top = at_height(&g, h);
        assert_eq!(top.len(), 4);
        blend(&g, &top, 3., true).unwrap()
    };
    let g = made(20.);
    for d in [5., -4.] {
        let top = flat_at(&g, 20.);
        let h = edit(&g, &[top], moved(&g, top, d, 0.)).unwrap();
        let want = volume(&made(20. + d)).unwrap();
        assert!((volume(&h).unwrap() - want).abs() < 1e-7 * want, "{d}");
        assert_eq!(h.faces.len(), g.faces.len());
    }
}

/// One rounded edge: pushed, the same section over the length; tilted, the round's section by the angle there is then.
#[test]
fn one_round() {
    let (a, r) = (0.05f64, 3.);
    let g = block([40., 30., 20.]);
    let e = at_height(&g, 20.).into_iter().find(|&e| g.edges[e].curve.as_ref().unwrap().at(g.edges[e].t0)[0].abs() < 1e-9 && g.edges[e].curve.as_ref().unwrap().at(g.edges[e].t1)[0].abs() < 1e-9).unwrap();
    let g = blend(&g, &[e], r, true).unwrap();
    let top = flat_at(&g, 20.);
    let cut = |angle: f64| r * r * (1. / (angle / 2.).tan() - (PI - angle) / 2.);
    let up = volume(&edit(&g, &[top], moved(&g, top, 5., 0.)).unwrap()).unwrap();
    assert!((up - (40. * 25. - cut(PI / 2.)) * 30.).abs() < 1e-6);
    // About the line x = 0 at the top: the corner at the round stays, its angle changes.
    let tilted = volume(&edit(&g, &[top], moved(&g, top, 0., a)).unwrap()).unwrap();
    let wedge = 0.5 * 40. * 40. * a.tan();
    let want = [PI / 2. - a, PI / 2. + a].map(|x| (800. + if x < PI / 2. { -wedge } else { wedge } - cut(x)) * 30.);
    assert!(want.iter().any(|w| (tilted - w).abs() < 1e-6), "{tilted} {want:?}");
}

/// Two blocks one on the other, the upper one overhanging, with a round that ends above the lower one's edge:
/// without the round the ledge ends at the corner, and no boundary runs out and back over one line.
#[test]
fn a_round_removed_above_the_corner_of_another_block() {
    let at = |o: [f64; 3], size: [f64; 3]| box_brep(o, [1., 0., 0.], [0., 1., 0.], Z, size);
    let upper = at([-30., -10., 11.5], [20., 20., 10.]);
    let e = at_height(&upper, 16.5)
        .into_iter()
        .find(|&e| {
            let ed = &upper.edges[e];
            let p = ed.curve.as_ref().unwrap().at(ed.t0);
            (p[0] + 10.).abs() < 1e-9 && (p[1] + 10.).abs() < 1e-9
        })
        .unwrap();
    let g = boolean(&at([-15., -10., 0.], [18., 20., 11.5]), &blend(&upper, &[e], 5., true).unwrap(), BoolOp::Fuse).unwrap();
    let f = g.faces.iter().position(|f| matches!(f.surf, Surface::Cyl(..))).unwrap();
    let h = remove(&g, &[f]).unwrap();
    assert!((volume(&h).unwrap() - 8140.).abs() < 1e-8);
    assert!(h.faces.iter().all(|f| matches!(f.surf, Surface::Plane(_))));
    for w in h.faces.iter().flat_map(|f| &f.wires) {
        for (i, &(a, fa)) in w.iter().enumerate() {
            let (b, fb) = w[(i + 1) % w.len()];
            let way = |e: usize, fw: bool| {
                let ed = &h.edges[e];
                let (p, q) = (h.verts[ed.v0].p, h.verts[ed.v1].p);
                let l = bzk::geom::dist(p, q);
                [0, 1, 2].map(|k| (q[k] - p[k]) / if fw { l } else { -l })
            };
            let (x, y) = (way(a, fa), way(b, fb));
            assert!(x[0] * y[0] + x[1] * y[1] + x[2] * y[2] > -0.999, "a boundary turns back");
        }
    }
}

/// A pocket with rounded corners in a leaning top: its walls pushed out keep the corners on the top.
#[test]
fn a_rounded_pocket_in_a_leaning_top() {
    use bzk::{gcreate::{Profile, Seg2, extrude}, gsplit::split_plane};
    let made = |w: f64| {
        // w wider all round than 8 by 6 with corners of radius 1.
        let (x, y, r) = (3.0, 2.0, 1.0 + w);
        let q = r * 0.5f64.sqrt();
        let arc = |a: [f64; 2], m: [f64; 2], b: [f64; 2]| Seg2::Arc { a, m, b };
        let line = |a: [f64; 2], b: [f64; 2]| Seg2::Line { a, b };
        let l = vec![
            line([-x, -y - r], [x, -y - r]), arc([x, -y - r], [x + q, -y - q], [x + r, -y]),
            line([x + r, -y], [x + r, y]), arc([x + r, y], [x + q, y + q], [x, y + r]),
            line([x, y + r], [-x, y + r]), arc([-x, y + r], [-x - q, y + q], [-x - r, y]),
            line([-x - r, y], [-x - r, -y]), arc([-x - r, -y], [-x - q, -y - q], [-x, -y - r]),
        ];
        let tool = extrude(&Profile { o: [15., 14., 12.], n: Z, x: [1., 0., 0.], loops: vec![l] }, 20.).unwrap();
        let g = boolean(&block([30., 30., 20.]), &tool, BoolOp::Cut).unwrap();
        let (a, b) = split_plane(&g, [15., 15., 16.], [0.1, 0.03, 1.]).unwrap();
        if volume(&a).unwrap() > volume(&b).unwrap() { a } else { b }
    };
    let g = made(0.);
    let walls: Vec<usize> = (0..g.faces.len())
        .filter(|&f| match &g.faces[f].surf {
            Surface::Cyl(..) => true,
            Surface::Plane(a) => a.z[2].abs() < 1e-9 && g.faces[f].wires[0].iter().all(|&(e, _)| {
                let p = g.verts[g.edges[e].v0].p;
                p[0] > 1. && p[0] < 29. && p[1] > 1. && p[1] < 29.
            }),
            _ => false,
        })
        .collect();
    assert_eq!(walls.len(), 8);
    for w in [2., -0.5] {
        let h = edit(&g, &walls, Edit::Offset(-w)).unwrap();
        let want = volume(&made(w)).unwrap();
        assert!((volume(&h).unwrap() - want).abs() < 1e-9 * want, "{w}");
        assert_eq!(h.faces.len(), g.faces.len());
    }
}
