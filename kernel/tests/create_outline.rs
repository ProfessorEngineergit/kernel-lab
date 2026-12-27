//! Which outlines are taken as they are: corners where a curve sets off across its way.

use bzk::{
    gcreate::{Profile, Seg2, extrude},
    geom::P2,
    gmass::volume,
};

fn flat(outline: Vec<Seg2>) -> Profile { Profile { o: [0.0; 3], n: [0.0, 0.0, 1.0], x: [1.0, 0.0, 0.0], loops: vec![outline] } }
fn line(a: P2, b: P2) -> Seg2 { Seg2::Line { a, b } }

/// A foot that runs in along x and goes on as a curve whose second pole lies off its way by d, as at
/// the foot of an involute; closed above.
fn foot(size: f64, d: P2) -> Profile {
    let p = |x: f64, y: f64| [x * size, y * size];
    let a = p(10.0, 0.0);
    flat(vec![
        line(p(0.0, 0.0), a),
        Seg2::Spline { poles: vec![a, [a[0] + d[0], a[1] + d[1]], p(12.0, 0.1), p(20.0, 2.0)] },
        line(p(20.0, 2.0), p(20.0, 10.0)),
        line(p(20.0, 10.0), p(0.0, 10.0)),
        line(p(0.0, 10.0), p(0.0, 0.0)),
    ])
}

#[test]
fn a_curve_that_sets_off_across_its_way_is_no_crossing() {
    for size in [0.1, 1.0, 5.0, 100.0] {
        let whole = volume(&extrude(&foot(size, [0.0; 2]), 1.0).unwrap()).unwrap();
        for d in [1e-12, 1e-10, 1e-9, 1e-8, 5e-8, 1e-7, 3e-7, 1e-6, 1e-5, 1e-4] {
            for d in [[0.0, d], [0.0, -d], [d, d], [-d, 0.0], [-d, d]] {
                let g = extrude(&foot(size, d), 1.0).unwrap_or_else(|e| panic!("size {size}, off by {d:?}: {e}"));
                let v = volume(&g).unwrap();
                assert!((v - whole).abs() < 1e-3 * whole.max(size), "size {size}, off by {d:?}: {v} for {whole}");
            }
        }
    }
}

#[test]
fn a_curve_that_comes_back_to_its_neighbour_is_one() {
    // Over the line it follows, 0.001 to 4 behind the corner.
    for back in [0.001, 0.01, 0.1, 1.0, 4.0] {
        let poles = vec![[10.0, 0.0], [10.0 + back, back], [10.0 - 2.0 * back, back], [10.0 - 2.0 * back, -back]];
        let g = flat(vec![
            line([0.0, 0.0], [10.0, 0.0]),
            Seg2::Spline { poles },
            line([10.0 - 2.0 * back, -back], [30.0, -5.0]),
            line([30.0, -5.0], [30.0, 10.0]),
            line([30.0, 10.0], [0.0, 10.0]),
            line([0.0, 10.0], [0.0, 0.0]),
        ]);
        assert!(extrude(&g, 1.0).is_err(), "{back}");
    }
}

#[test]
fn a_curve_that_runs_through_its_first_corner_again_is_a_crossing() {
    // Away from (10, 0), round above it and back down through it.
    let g = flat(vec![
        line([0.0, 0.0], [10.0, 0.0]),
        Seg2::Spline { poles: vec![[10.0, 0.0], [20.0, 10.0], [0.0, 10.0], [10.0, 0.0]] },
        line([10.0, 0.0], [10.0, -10.0]),
        line([10.0, -10.0], [0.0, -10.0]),
        line([0.0, -10.0], [0.0, 0.0]),
    ]);
    assert!(extrude(&g, 1.0).is_err());
}
