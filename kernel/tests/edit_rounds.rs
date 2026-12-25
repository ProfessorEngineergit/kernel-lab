//! Faces moved and tilted that go over into rounds: the rounds follow with their radius.
use bzk::{
    gbrep::GBrep,
    gedit::{Edit, edit},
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
