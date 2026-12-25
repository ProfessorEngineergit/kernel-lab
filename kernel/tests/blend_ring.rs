//! A blend all round a face with rounded corners, with something in a side wall within its reach: what the
//! blend takes away is that of the plain block, so blending first and cutting then comes to the same solid
//! (but at a bore the ball may ride on the rim, which leaves a little more there).
use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude},
    gfillet::blend,
    gmass::props,
};

fn vol(g: &GBrep) -> f64 {
    props(g).unwrap().volume
}

fn edge(g: &GBrep, p: [f64; 3]) -> usize {
    let d = |e: usize| {
        let ed = &g.edges[e];
        ed.curve.as_ref().map_or(f64::INFINITY, |c| {
            (0..=64).map(|k| bzk::geom::dist(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 64.), p)).fold(f64::INFINITY, f64::min)
        })
    };
    (0..g.edges.len()).min_by(|&a, &b| d(a).total_cmp(&d(b))).unwrap()
}

fn cuboid(a: [f64; 3], b: [f64; 3]) -> GBrep {
    let p = [[0., 0.], [b[0] - a[0], 0.], [b[0] - a[0], b[1] - a[1]], [0., b[1] - a[1]]];
    let l = (0..4).map(|k| Seg2::Line { a: p[k], b: p[(k + 1) % 4] }).collect();
    extrude(&Profile { o: a, n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![l] }, b[2] - a[2]).unwrap()
}

/// 40 by 30 by 20, the upright edges rounded with r.
fn block(r: f64) -> GBrep {
    let g = cuboid([0.; 3], [40., 30., 20.]);
    let e = [[0., 0.], [40., 0.], [40., 30.], [0., 30.]].map(|q| edge(&g, [q[0], q[1], 10.]));
    blend(&g, &e, r, true).unwrap()
}

/// A bore from the front with its top 3.5 below the face, and a slot 1 or 2.5 above that.
fn tools() -> Vec<GBrep> {
    let bore = |x: f64| {
        let c = vec![Seg2::Circle { c: [0.; 2], r: 4. }];
        extrude(&Profile { o: [x, -2., 12.5], n: [0., 1., 0.], x: [1., 0., 0.], loops: vec![c] }, 10.).unwrap()
    };
    vec![bore(20.), bore(34.), cuboid([16., -2., 9.5], [24., 5., 16.5]), cuboid([30., -2., 9.5], [38., 5., 16.5]), cuboid([16., -2., 9.5], [24., 5., 22.])]
}

fn both_ways(r: f64, size: f64, fillet: bool) {
    let g = block(r);
    let top = |g: &GBrep| blend(g, &[edge(g, [10., 0., 20.])], size, fillet);
    let plain = top(&g).unwrap();
    for (k, t) in tools().iter().enumerate() {
        let h = top(&boolean(&g, t, BoolOp::Cut).unwrap()).unwrap_or_else(|e| panic!("{r} {size} {fillet} {k}: {e}"));
        let want = vol(&boolean(&plain, t, BoolOp::Cut).unwrap());
        let more = if k < 2 && fillet { 1.25 } else { 0. };
        assert!(vol(&h) > want * (1. - 1e-7) && vol(&h) < want * (1. + 1e-7) + more, "{r} {size} {fillet} {k}: {} for {want}", vol(&h));
        assert!(bzk::gcheck::pcurves_off(&h, 1e-6).is_empty());
        assert_eq!((h.solids.len(), h.shells.len()), (1, 1));
    }
}

#[test]
fn past_corners_smaller_than_the_blend() {
    both_ways(2., 4.5, true);
    both_ways(2., 4.5, false);
}

#[test]
fn past_corners_larger_than_the_blend() {
    // With 4.5 in 5 the corner's tube reaches over its own axis.
    both_ways(5., 4.5, true);
    both_ways(5., 4.5, false);
    both_ways(5., 3., true);
}
