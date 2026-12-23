//! Blends that go on over splines and ellipses, over slight turns, and that end where the end's wall runs
//! on into the blended face: against the volume the section takes along the edge.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude},
    geom::{P2, P3, cross, dist, dot},
    gfillet::blend,
    gmass::volume,
    gprim::box_brep,
    tess::tessellate,
};
use std::f64::consts::PI;

fn outline(segs: Vec<Seg2>, z: f64) -> Profile {
    Profile { o: [0., 0., z], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![segs] }
}

fn edge_at(g: &GBrep, p: P3) -> usize {
    (0..g.edges.len())
        .find(|&e| {
            let ed = &g.edges[e];
            ed.curve.as_ref().is_some_and(|c| dist(c.at(0.5 * (ed.t0 + ed.t1)), p) < 1e-6)
        })
        .unwrap()
}

fn closed(g: &GBrep) {
    let m = tessellate(g, 0.01, 0.2).unwrap();
    let mut open = std::collections::HashMap::new();
    for t in m.idx.chunks_exact(3) {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            *open.entry((a.min(b), a.max(b))).or_insert(0) += if a < b { 1 } else { -1 };
        }
    }
    assert!(open.values().all(|&x| x == 0));
}

/// The volume by a fine mesh: spline faces have no closed form.
fn meshed(g: &GBrep) -> f64 {
    let m = tessellate(g, 1e-4, 0.02).unwrap();
    m.idx.chunks_exact(3).map(|t| {
        let p = [0, 1, 2].map(|i| m.pos[t[i] as usize]);
        dot(p[0], cross(p[1], p[2])) / 6.
    }).sum::<f64>()
}

fn check(g: &GBrep, e: usize, size: f64, round: bool, want: f64, tol: f64) {
    let r = blend(g, &[e], size, round).unwrap();
    closed(&r);
    // Taken from the same way of measuring on both sides.
    let got = match (volume(g), volume(&r)) {
        (Some(a), Some(b)) => a - b,
        _ => meshed(g) - meshed(&r),
    };
    assert!((got - want).abs() < tol * want, "{size} {round}: {got} {want}");
}

/// Area of the section taken off a square edge, and the distance of its centroid from either face.
fn section(size: f64, round: bool) -> (f64, f64) {
    if round { ((1. - PI / 4.) * size * size, size * (10. - 3. * PI) / (12. - 3. * PI)) } else { (0.5 * size * size, size / 3.) }
}

/// Two sides joined by half an ellipse and by a spline, smoothly; and its length.
fn oval() -> (Vec<Seg2>, f64) {
    let q: [P2; 4] = [[0., 12.], [-7., 12.], [-7., 0.], [0., 0.]];
    let segs = vec![
        Seg2::Line { a: [0., 0.], b: [20., 0.] },
        Seg2::Ellipse { c: [20., 6.], major: [0., 6.], minor: 4., arc: Some((PI, PI)) },
        Seg2::Line { a: [20., 12.], b: [0., 12.] },
        Seg2::Spline { poles: q.to_vec() },
    ];
    let n = 100_000;
    let mut l = 40.;
    for k in 0..n {
        let t = (k as f64 + 0.5) / n as f64;
        let a = PI * t;
        l += (4. * a.cos()).hypot(6. * a.sin()) * PI / n as f64;
        let d = |i: usize| 3. * ((1. - t).powi(2) * (q[1][i] - q[0][i]) + 2. * t * (1. - t) * (q[2][i] - q[1][i]) + t * t * (q[3][i] - q[2][i]));
        l += d(0).hypot(d(1)) / n as f64;
    }
    (segs, l)
}

/// The section goes once round, its centroid inside the outline by c: by Pappus a (l - 2 pi c); round a
/// hole a (l + 2 pi c).
#[test]
fn a_run_goes_on_over_an_ellipse_and_a_spline() {
    let (segs, l) = oval();
    let g = extrude(&outline(segs.clone(), 0.), 5.).unwrap();
    let e = edge_at(&g, [10., 0., 5.]);
    let b = box_brep([-10., -5., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [40., 25., 5.]);
    let h = boolean(&b, &extrude(&outline(segs, -1.), 7.).unwrap(), BoolOp::Cut).unwrap();
    let f = edge_at(&h, [10., 0., 5.]);
    for (size, round) in [(1., true), (1., false), (2., true)] {
        let (a, c) = section(size, round);
        check(&g, e, size, round, a * (l - 2. * PI * c), 1e-3);
        check(&h, f, size, round, a * (l + 2. * PI * c), 1e-3);
    }
}

/// A side that bends inwards by a hair: the blend follows it and is mitred there.
#[test]
fn a_run_goes_on_over_a_slight_turn() {
    for turn in [1e-4f64, 1e-3] {
        let p: [P2; 5] = [[0., 0.], [10., 0.], [20., 10. * turn.tan()], [20., 8.], [0., 8.]];
        let g = extrude(&outline((0..5).map(|i| Seg2::Line { a: p[i], b: p[(i + 1) % 5] }).collect(), 0.), 5.).unwrap();
        let e = edge_at(&g, [5., 0., 5.]);
        for (size, round) in [(1f64, true), (1., false)] {
            // At depth d the strip is w wide, up to the walls x = 0 and x = 20.
            let n = 100_000;
            let want: f64 = (0..n)
                .map(|k| {
                    let s = size.sqrt() * (k as f64 + 0.5) / n as f64;
                    let d = s * s;
                    let w = if round { size - (size * size - (size - d).powi(2)).max(0.).sqrt() } else { size - d };
                    let x = w * (0.5 * turn).tan();
                    (10. * w + 10. * w / turn.cos() + (w / turn.cos() - w) * x - 0.5 * turn.tan() * x * x) * 2. * s
                })
                .sum::<f64>()
                * size.sqrt()
                / n as f64;
            check(&g, e, size, round, want, 1e-6);
        }
    }
}
