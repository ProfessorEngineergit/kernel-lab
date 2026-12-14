use crate::geom::*;

pub(super) fn fit(
    c: &Curve,
    t0: f64,
    t1: f64,
    s: &Surface,
    tol: f64,
    hint: Option<P2>,
) -> (PCurve, f64) {
    let projected = pcurve(c, t0, t1, s, tol, hint);
    if projected.1 <= tol
        || !projected.1.is_finite()
        || !matches!(projected.0, PCurve::Spline { .. })
    {
        return projected;
    }
    natural(c, t0, t1, s, tol, &projected.0).unwrap_or(projected)
}

/// A separately fitted STEP rim may have more spans than its supporting
/// surface. If the edge interpolates the natural boundary at every surface
/// knot, projecting the intervening points can introduce a ripple.
fn natural(
    c: &Curve,
    t0: f64,
    t1: f64,
    s: &Surface,
    tol: f64,
    pc: &PCurve,
) -> Option<(PCurve, f64)> {
    let (Curve::Nurbs(edge), Surface::Nurbs(face)) = (c, s) else {
        return None;
    };
    if edge.rational || face.rational || edge.periodic || edge.kn.deg > 3 || !(t1 > t0) {
        return None;
    }
    let dir = match (face.uclosed, face.vclosed) {
        (true, false) => 0,
        (false, true) => 1,
        _ => return None,
    };
    let other = 1 - dir;
    let ks = [&face.ku, &face.kv];
    if ks[dir].deg > 3 {
        return None;
    }
    let (lo, hi) = ks[other].domain();
    let (a, b) = (pc.at(t0), pc.at(t1));
    let end = [lo, hi].into_iter().find(|&v| {
        [a, b]
            .iter()
            .all(|q| (q[other] - v).abs() <= 1e-10 * (hi - lo))
    })?;
    let (u0, u1) = (a[dir], b[dir]);
    let (l, r) = ks[dir].domain();
    let eps = (r - l) * 1e-10;
    if u0.min(u1) < l - eps || u0.max(u1) > r + eps || (u1 - u0).abs() <= eps {
        return None;
    }
    let mut origin = [end; 2];
    let mut d = [0.; 2];
    d[dir] = (u1 - u0) / (t1 - t0);
    origin[dir] = u0 - d[dir] * t0;
    let line = PCurve::Line { o: origin, d };
    let delta = |t: f64| {
        let [u, v] = line.at(t);
        sub(c.at(t), s.at(u, v))
    };
    let mut surface: Vec<_> = ks[dir]
        .distinct()
        .0
        .into_iter()
        .filter(|&u| u >= u0.min(u1) - eps && u <= u0.max(u1) + eps)
        .collect();
    if surface.len() < 4
        || (surface[0] - u0.min(u1)).abs() > eps
        || (surface.last()? - u0.max(u1)).abs() > eps
    {
        return None;
    }
    let knots: Vec<_> = edge
        .kn
        .distinct()
        .0
        .into_iter()
        .filter(|&t| t >= t0 && t <= t1)
        .collect();
    if knots.len() <= surface.len() || *knots.first()? != t0 || *knots.last()? != t1 {
        return None;
    }
    let mut bound = 0f64;
    let mut start = 0;
    if u1 < u0 {
        surface.reverse();
    }
    for u in surface {
        let j = start
            + knots[start..]
                .iter()
                .position(|&t| (line.at(t)[dir] - u).abs() <= eps)?;
        if len(delta(knots[j])) > tol {
            return None;
        }
        if j > start {
            let chord = dist(c.at(knots[start]), c.at(knots[j]));
            for pair in knots[start..=j].windows(2) {
                // Shorter intervals tighten the convex hull without changing
                // the maximum allowed error of 0.01% of the surface chord.
                let h = (pair[1] - pair[0]) / 4.;
                let err = (0..4)
                    .map(|i| {
                        let t = pair[0] + h * i as f64;
                        cubic_bound(&delta, t, t + h)
                    })
                    .fold(0., f64::max);
                if !(err <= 1e-4 * chord) {
                    return None;
                }
                bound = bound.max(err);
            }
        }
        start = j;
    }
    (start == knots.len() - 1).then_some((line, bound))
}

/// The difference of two non-rational cubics is cubic. Its Bernstein
/// control vectors enclose the entire span, including the extrema.
fn cubic_bound(f: &impl Fn(f64) -> P3, a: f64, b: f64) -> f64 {
    let h = (b - a) / 3.;
    let (p, q, r, s) = (f(a), f(a + h), f(b - h), f(b));
    let inner = |a, b, c, d| {
        mul(
            add(sub(mul(b, 18.), mul(c, 9.)), sub(mul(d, 2.), mul(a, 5.))),
            1. / 6.,
        )
    };
    len(p)
        .max(len(s))
        .max(len(inner(p, q, r, s)))
        .max(len(inner(s, r, q, p)))
}

#[cfg(test)]
mod tests {
    use super::*;

    // A closed ruled surface with four quadratic spans. The edge covers
    // three of them and has an extra knot halfway through each span.
    fn example(offset: f64, miss_knot: bool) -> (Surface, Curve) {
        let ring = [
            [10., 0.],
            [10., 10.],
            [0., 10.],
            [-10., 10.],
            [-10., 0.],
            [-10., -10.],
            [0., -10.],
            [10., -10.],
            [10., 0.],
        ];
        let poles = ring
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0., 1.], [x, y, 10., 1.]])
            .collect();
        let s = Surface::Nurbs(Box::new(NurbsS::new(
            Knots::from_mults(2, &[0., 1., 2., 3., 4.], &[3, 2, 2, 2, 3]),
            Knots::from_mults(1, &[0., 1.], &[2, 2]),
            poles,
            false,
            1e-7,
        )));
        let mut points = vec![s.at(0., 1.)];
        for i in 0..6 {
            let u = i as f64 / 2.;
            let (p, du, _) = s.d1(u, 1.);
            let mut mid = madd(p, du, 0.25);
            mid[0] += offset;
            points.push(mid);
            points.push(s.at(u + 0.5, 1.));
        }
        if miss_knot {
            points[4][1] += offset;
        }
        let c = Curve::Nurbs(Box::new(Nurbs::new(
            2,
            &points,
            None,
            &[0., 1., 2., 3., 4., 5., 6.],
            &[3, 2, 2, 2, 2, 2, 3],
        )));
        (s, c)
    }

    #[test]
    fn refined_rim_preserves_the_natural_parameter_boundary() {
        let (s, c) = example(2e-5, false);
        let (pc, dev) = fit(&c, 0., 6., &s, 1e-7, None);
        for i in 0..=96 {
            let t = i as f64 / 16.;
            let [u, v] = pc.at(t);
            assert!(
                (u - t / 2.).abs() < 1e-10 && (v - 1.).abs() < 1e-10,
                "{u} {v} at {t}"
            );
            assert!(dist(c.at(t), s.at(u, v)) <= dev + 1e-10);
        }
    }

    #[test]
    fn large_intermediate_errors_keep_the_fitted_trim() {
        let (s, c) = example(0.01, false);
        let (pc, _) = fit(&c, 0., 6., &s, 1e-7, None);
        assert!(matches!(pc, PCurve::Spline { .. }));
    }

    #[test]
    fn a_missed_surface_knot_prevents_replacing_the_projection() {
        let (s, c) = example(2e-5, true);
        let (pc, _) = fit(&c, 0., 6., &s, 1e-7, None);
        assert!(matches!(pc, PCurve::Spline { .. }));
    }
}
