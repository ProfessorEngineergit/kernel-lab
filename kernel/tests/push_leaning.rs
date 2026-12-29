//! The faces of a block that leans, pushed in and pulled out, straight.
use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude_face, taper},
    gfillet::blend,
    gmass::props,
};

fn vol(g: &GBrep) -> f64 {
    props(g).unwrap().volume
}

fn block(lean: f64, r: f64) -> GBrep {
    let p = [[-30., -20.], [30., -20.], [30., 20.], [-30., 20.]];
    let l = (0..4).map(|k| Seg2::Line { a: p[k], b: p[(k + 1) % 4] }).collect();
    let g = taper(&Profile { o: [0.; 3], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![l] }, 20., lean).unwrap();
    if r == 0. {
        return g;
    }
    let m = |x: f64, y: f64| [x.signum() * (x.abs() - 10. * lean.tan()), y.signum() * (y.abs() - 10. * lean.tan()), 10.];
    let e: Vec<usize> = p
        .iter()
        .map(|q| {
            let q = m(q[0], q[1]);
            let d = |e: usize| g.edges[e].curve.as_ref().map_or(1e9, |c| bzk::geom::dist(c.at(0.5 * (g.edges[e].t0 + g.edges[e].t1)), q));
            (0..g.edges.len()).min_by(|&a, &b| d(a).total_cmp(&d(b))).unwrap()
        })
        .collect();
    blend(&g, &e, r, true).unwrap()
}

#[test]
fn every_flat_face() {
    for lean in [0., -0.05, -0.2, 0.05235987755982989, 0.5f64.to_radians(), 1f64.to_radians(), 2f64.to_radians(), 7f64.to_radians(), 0.2, 29f64.to_radians()] {
        for r in [0., 1., 6.] {
            let g = block(lean, r);
            for f in 0..g.faces.len() {
                let bzk::geom::Surface::Plane(a) = &g.faces[f].surf else { continue };
                // Wider below the face: all of what it sweeps is in the block.
                let whole = a.z[2].abs() < 0.9 || (a.o[2] > 1.) == (lean >= 0.);
                for d in [2., -2.] {
                    let tool = extrude_face(&g, f, d).unwrap();
                    let s = boolean(&g, &tool, if d > 0. { BoolOp::Fuse } else { BoolOp::Cut }).unwrap();
                    assert_eq!(s.solids.len(), 1);
                    let (more, swept) = (vol(&s) - vol(&g), vol(&tool));
                    let what = format!("lean {lean} round {r} face {f} by {d}: {more} of {swept}");
                    if d > 0. || (whole && a.z[2].abs() > 0.9) {
                        assert!((more.abs() - swept).abs() < 1e-7 * swept, "{what}");
                    }
                    assert!(more * d.signum() > 0.6 * swept, "{what}");
                }
            }
        }
    }
}

/// A bevel round a plate with small round corners, pushed on one side only: its neighbours, cones that end in a
/// point, cannot go on, and a step stands beside it.
#[test]
fn a_bevel_between_cones() {
    let g = block(0., 2.);
    let top: Vec<usize> = (0..g.edges.len()).filter(|&e| g.edges[e].curve.as_ref().is_some_and(|c| (0..=4).all(|k| (c.at(g.edges[e].t0 + 0.25 * k as f64 * (g.edges[e].t1 - g.edges[e].t0))[2] - 20.).abs() < 1e-9))).collect();
    let g = blend(&g, &top, 2., false).unwrap();
    let side = |g: &GBrep| (0..g.faces.len()).filter(|&f| matches!(&g.faces[f].surf, bzk::geom::Surface::Plane(a) if a.z[1].abs() > 0.5 && a.z[2].abs() > 0.5)).collect::<Vec<_>>();
    let fs = side(&g);
    assert_eq!(fs.len(), 2);
    for f in fs {
        for d in [0.1, 0.3] {
            let h = bzk::gedit::pull(&g, &[f], d).unwrap();
            assert_eq!(h.solids.len(), 1);
            assert!(bzk::gcheck::pcurves_off(&h, 1e-7).is_empty());
            bzk::tess::tessellate(&h, 0.02, 0.2).unwrap();
            // A strip of the bevel's width along the straight part of the wall, a little wider at the faces that go on.
            let (by, want) = (vol(&h) - vol(&g), 8f64.sqrt() * 56. * d);
            assert!(by > 0.8 * want && by < 1.3 * want, "{d}: {by} for {want}");
        }
    }
}
