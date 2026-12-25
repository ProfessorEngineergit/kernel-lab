//! Fillets and chamfers larger than the rounded corners they go over, where the walls lean or the ball's
//! centre runs behind the corner's axis.
use bzk::{
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude, taper},
    gfillet::blend,
    gmass::props,
};

fn vol(g: &GBrep) -> f64 {
    props(g).unwrap().volume
}

/// The edge nearest to p.
fn edge(g: &GBrep, p: [f64; 3]) -> usize {
    let d = |e: usize| {
        let ed = &g.edges[e];
        ed.curve.as_ref().map_or(f64::INFINITY, |c| {
            (0..=64).map(|k| bzk::geom::dist(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 64.), p)).fold(f64::INFINITY, f64::min)
        })
    };
    (0..g.edges.len()).min_by(|&a, &b| d(a).total_cmp(&d(b))).unwrap()
}

/// A block of 40 by 30, 20 high, its walls leaning in by the angle, the upright edges rounded with r.
fn block(lean: f64, r: f64) -> GBrep {
    let p = [[0., 0.], [40., 0.], [40., 30.], [0., 30.]];
    let l = (0..4).map(|k| Seg2::Line { a: p[k], b: p[(k + 1) % 4] }).collect();
    let p = Profile { o: [0.; 3], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![l] };
    let g = if lean == 0. { extrude(&p, 20.) } else { taper(&p, 20., lean) }.unwrap();
    let m = 10. * lean.tan();
    let e = [[m, m], [40. - m, m], [40. - m, 30. - m], [m, 30. - m]].map(|q| edge(&g, [q[0], q[1], 10.]));
    blend(&g, &e, r, true).unwrap()
}

/// Its top edge blended all round.
fn topped(lean: f64, r: f64, size: f64, fillet: bool) -> GBrep {
    let g = block(lean, r);
    let e = edge(&g, [20., 20. * lean.tan(), 20.]);
    let h = blend(&g, &[e], size, fillet).unwrap();
    assert!(bzk::gcheck::pcurves_off(&h, 1e-7).is_empty());
    assert_eq!((h.solids.len(), h.shells.len(), h.faces.len()), (1, 1, 18));
    assert!(vol(&h) < vol(&g));
    h
}

#[test]
fn as_upright_ones_but_for_the_lean() {
    // The way from upright to leaning is smooth: what leaning in and out by the same little angle takes is,
    // but for the angle's square, twice what an upright one does.
    for (r, size) in [(1., 3.), (2., 2.5), (3., 8.)] {
        for fillet in [true, false] {
            let up = vol(&topped(0., r, size, fillet));
            let off = |a: f64| 0.5 * (vol(&topped(a, r, size, fillet)) + vol(&topped(-a, r, size, fillet))) - up;
            let (a, b) = (off(0.01), off(0.02));
            assert!(a.abs() < 1e-3 * up && (b / a - 4.).abs() < 0.05, "{r} {size} {fillet}: {up} {a} {b}");
        }
    }
}

#[test]
fn goes_on_as_a_solid() {
    for (lean, r, size, fillet) in [(0.05, 1., 3., true), (0.17, 2., 2.5, true), (-0.17, 3., 8., true), (0.14, 1., 3., false), (0.14, 3., 6., false)] {
        let h = topped(lean, r, size, fillet);
        let back = bzk::stepin::import(bzk::stepout::export(&h).as_bytes()).unwrap();
        assert!((vol(&back) - vol(&h)).abs() < 1e-7 * vol(&h), "{lean} {r} {size}");
    }
}

#[test]
fn behind_the_axis() {
    // A chamfer round a rounded corner leaves a cone there; the round of its lower edge with a larger ball
    // has its centre behind the axis. Volumes as OCCT 7.6.3 has them.
    for (size, want) in [(2.5, 23762.98816), (3., 23755.00075), (4., 23734.73459)] {
        let g = block(0., 2.);
        let g = blend(&g, &[edge(&g, [20., 0., 20.])], 1.5, false).unwrap();
        let h = blend(&g, &[edge(&g, [20., 0., 18.5])], size, true).unwrap();
        assert!((vol(&h) - want).abs() < 1e-4, "{size}: {} for {want}", vol(&h));
    }
}
