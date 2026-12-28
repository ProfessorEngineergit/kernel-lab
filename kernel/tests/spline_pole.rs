use bzk::geom::{dist, pcurve, Curve, Knots, Nurbs, NurbsS, Shared, Surface};

// A quadratic-by-linear patch whose last row of poles collapses to one point: the boundary
// line u = 1 is a pole, the parameter v free along it. Its v = 0 boundary curve, as a separate
// edge, ends at the pole.
fn patch() -> (Surface, Curve) {
    let rows = [
        [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0]],
        [[10.0, 0.0, 6.0], [0.0, 10.0, 6.0]],
        [[0.0, 0.0, 10.0], [0.0, 0.0, 10.0]],
    ];
    let pw = rows.iter().flat_map(|r| r.iter().map(|p| [p[0], p[1], p[2], 1.0])).collect();
    let s = Surface::Nurbs(Shared::new(NurbsS::new(
        Knots::from_mults(2, &[0.0, 1.0], &[3, 3]),
        Knots::from_mults(1, &[0.0, 1.0], &[2, 2]),
        pw,
        false,
        1e-7,
    )));
    let edge: Vec<[f64; 3]> = rows.iter().map(|r| r[0]).collect();
    let c = Curve::Nurbs(Shared::new(Nurbs::new(2, &edge, None, &[0.0, 1.0], &[3, 3])));
    (s, c)
}

#[test]
fn an_edge_ending_at_a_spline_pole_keeps_its_boundary_parameter() {
    let (s, c) = patch();
    // From either end; a hint elsewhere on the collapsed line must not pull the end along it.
    for hint in [None, Some([1.0, 0.7])] {
        let (pc, dev) = pcurve(&c, 0.0, 1.0, &s, 1e-7, hint);
        assert!(dev.is_finite() && dev < 1e-9, "deviation {dev}");
        let end = pc.at(1.0);
        assert!((end[0] - 1.0).abs() < 1e-9 && end[1].abs() < 1e-6, "end {end:?}");
        for k in 0..=64 {
            let t = k as f64 / 64.0;
            let q = pc.at(t);
            assert!(q[1].abs() < 1e-6, "v {} at {t}", q[1]);
            assert!(dist(s.at(q[0], q[1]), c.at(t)) < 1e-7);
        }
    }
}

#[test]
fn a_changed_copy_leaves_the_one_it_came_from_and_forgets_what_was_worked_out() {
    let poles = [[0., 0., 0.], [1., 2., 0.], [2., -2., 0.], [3., 0., 0.]];
    let mut a = Shared::new(Nurbs::new(3, &poles, None, &[0., 1.], &[4, 4]));
    let b = a.clone();
    let before = a.d1(0.3).0;
    a.pw.iter_mut().for_each(|p| p[2] += 5.0);
    assert_eq!(b.d1(0.3).0, before);
    assert!((a.d1(0.3).0[2] - 5.0).abs() < 1e-12);
    // The only holder now: evaluated once more, then changed in its place.
    drop(b);
    a.pw.iter_mut().for_each(|p| p[2] += 1.0);
    assert!((a.d1(0.3).0[2] - 6.0).abs() < 1e-12);
}
