//! Edges rounded one after the other give the solid that they give at once.
use bzk::{
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude},
    gfillet::blend,
    gmass::{props, volume},
};

/// An upright prism over a regular polygon and the points of its upper rim's corners.
fn prism(n: usize, r: f64, h: f64) -> (GBrep, Vec<[f64; 3]>) {
    let at = |k: usize| { let a = std::f64::consts::TAU * (k % n) as f64 / n as f64; [r * a.cos(), r * a.sin()] };
    let loops = vec![(0..n).map(|k| Seg2::Line { a: at(k), b: at(k + 1) }).collect()];
    let p = Profile { o: [0.; 3], n: [0., 0., 1.], x: [1., 0., 0.], loops };
    (extrude(&p, h).unwrap(), (0..n).map(|k| [at(k)[0], at(k)[1], h]).collect())
}

fn round(g: &GBrep, at: &[[f64; 3]], r: f64) -> GBrep {
    let near = |p: [f64; 3]| {
        let d = |e: usize| {
            let ed = &g.edges[e];
            ed.curve.as_ref().map_or(f64::INFINITY, |c| {
                (0..=32).map(|k| bzk::geom::dist(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.), p)).fold(f64::INFINITY, f64::min)
            })
        };
        (0..g.edges.len()).min_by(|&a, &b| d(a).total_cmp(&d(b))).unwrap()
    };
    blend(g, &at.iter().map(|&p| near(p)).collect::<Vec<_>>(), r, true).unwrap()
}

fn vol(g: &GBrep) -> f64 {
    volume(g).or_else(|| props(g).map(|p| p.volume)).unwrap()
}

#[test]
fn an_upright_edge_between_rounds_of_the_same_radius() {
    for n in [4, 6, 8] {
        let (g, p) = prism(n, 15., 8.);
        let mid = |a: [f64; 3], b: [f64; 3]| [0, 1, 2].map(|i| 0.5 * (a[i] + b[i]));
        let (one, two, up) = (mid(p[0], p[1]), mid(p[n - 1], p[0]), [p[0][0], p[0][1], 4.]);
        let want = vol(&round(&g, &[one, two, up], 2.));
        // Both sides of the corner are round already: the blend runs out on the upper face.
        let both = round(&round(&g, &[one, two], 2.), &[up], 2.);
        // Only one is: the blend goes on along the other edge of the upper face.
        let single = round(&round(&g, &[one], 2.), &[up], 2.);
        for (k, h) in [both, single].iter().enumerate() {
            assert!((vol(h) - want).abs() < 1e-9 * want, "{n} sides, way {k}: {} for {want}", vol(h));
            assert!(bzk::gcheck::pcurves_off(h, 1e-7).is_empty(), "{n} sides, way {k}");
            assert_eq!((h.solids.len(), h.shells.len()), (1, 1));
        }
    }
}
