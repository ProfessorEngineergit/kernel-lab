use bzk::geom::*;

const LIMIT: usize = 65_536;

/// Split at every internal knot, including corners with distinct one-sided derivatives.
pub fn sample(n: &Nurbs, from: f64, to: f64, lin: f64, ang: f64) -> Result<Vec<P3>, String> {
    let (lo, hi) = (from.min(to), from.max(to));
    let mut points = vec![n.d1(lo).0];
    let mut pending = Vec::new();
    let mut start = lo;
    for end in
        n.kn.k
            .iter()
            .copied()
            .filter(|&t| t > lo && t < hi)
            .chain([hi])
    {
        if end == start {
            continue;
        }
        if points.len() > LIMIT {
            return Err("spline outline exceeds sampling budget".into());
        }
        let a = *points.last().ok_or("missing spline start")?;
        let d = n.d1(end).0;
        // A cubic is determined by its endpoints and its value and derivative
        // at the midpoint. The interior derivative belongs to this span alone.
        let mid = start + 0.5 * (end - start);
        if !(start < mid && mid < end) {
            return Err("spline span precision exhausted".into());
        }
        let (p, tangent) = n.d1(mid);
        let chord = sub(d, a);
        let sum = mul(sub(mul(sub(p, a), 8.), chord), 1. / 3.);
        let diff = sub(mul(tangent, (end - start) * (4. / 3.)), chord);
        let b = madd(a, sub(sum, diff), 0.5);
        let c = madd(a, add(sum, diff), 0.5);
        pending.push(([a, b, c, d], 0));
        subdivide(&mut points, &mut pending, lin, ang)?;
        start = end;
    }
    if from > to {
        points.reverse();
    }
    Ok(points)
}

fn subdivide(
    points: &mut Vec<P3>,
    pending: &mut Vec<([P3; 4], usize)>,
    lin: f64,
    ang: f64,
) -> Result<(), String> {
    let cosine = ang.min(std::f64::consts::FRAC_PI_2).cos();
    while let Some(([a, b, c, d], depth)) = pending.pop() {
        let legs = [sub(b, a), sub(c, b), sub(d, c)];
        // Linear interpolation error is at most max |p''| / 8.
        let error = 0.75 * len(sub(legs[1], legs[0])).max(len(sub(legs[2], legs[1])));
        // The derivative is a positive combination of control polygon legs.
        // Limiting all pairs also catches an inflection with parallel end tangents.
        let aligned = |u, v| dot(u, v) >= cosine * len(u) * len(v);
        // Too short to see is short enough, whichever way it turns.
        let size: f64 = legs.iter().map(|&leg| len(leg)).sum();
        if size <= 1e-3 * lin {
            points.push(d);
            continue;
        }
        if error <= lin
            && aligned(legs[0], legs[1])
            && aligned(legs[1], legs[2])
            && aligned(legs[0], legs[2])
        {
            points.push(d);
            continue;
        }
        if depth >= 32 || points.len() + pending.len() >= LIMIT {
            return Err("cubic outline exceeds sampling budget".into());
        }
        let mid = |p, q| mul(add(p, q), 0.5);
        let (ab, bc, cd) = (mid(a, b), mid(b, c), mid(c, d));
        let (left, right) = (mid(ab, bc), mid(bc, cd));
        let centre = mid(left, right);
        pending.push(([centre, right, cd, d], depth + 1));
        pending.push(([a, ab, left, centre], depth + 1));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_sides_of_a_corner_keep_their_own_tangent() {
        let n = Nurbs::new(
            3,
            &[
                [0., 0., 0.],
                [1., 0., 0.],
                [2., 0., 0.],
                [3., 0., 0.],
                [3., 1., 0.],
                [3., 2., 0.],
                [3., 3., 0.],
            ],
            None,
            &[0., 0.37, 1.],
            &[4, 3, 4],
        );
        for (start, end) in [(0.1, 0.9), (0.9, 0.1), (0., 1.)] {
            let line = sample(&n, start, end, 0.001, 0.01).unwrap();
            assert!(line.iter().any(|&p| dist(p, [3., 0., 0.]) < 1e-10));
            assert_eq!(line.len(), 3);
            assert!(dist(line[0], n.d1(start).0) < 1e-10);
            assert!(dist(line[2], n.d1(end).0) < 1e-10);
        }
    }

    #[test]
    fn a_piece_as_short_as_the_last_digit_ends_there() {
        // Halved, it rounds to itself, and its legs point where the rounding left them.
        let a = [135.5, 103.5, 69.5];
        let last = 1.4210854715202004e-14;
        let c = [a[0], a[1], a[2] - last];
        let piece = [a, a, c, [c[0], c[1] + last, c[2]]];
        let mut points = vec![a];
        subdivide(&mut points, &mut vec![(piece, 0)], 0.1, 0.2).unwrap();
        assert_eq!(points.len(), 2);
    }

    #[test]
    fn trimmed_spans_follow_the_curve_at_different_scales() {
        for degree in 1..=3 {
            for scale in [0.1, 1., 100.] {
                let poles: Vec<_> = (0..degree + 3)
                    .map(|i| {
                        let t = i as f64;
                        mul([t, (t * 1.3).sin(), (t * 2.4).cos()], scale)
                    })
                    .collect();
                let n = Nurbs::new(
                    degree,
                    &poles,
                    None,
                    &[0., 0.13, 0.84, 1.],
                    &[degree + 1, 1, 1, degree + 1],
                );
                let tol = scale * 0.001;
                let path = sample(&n, 0.03, 0.96, tol, 0.1).unwrap();
                for knot in [0.13, 0.84] {
                    assert!(path.iter().any(|&p| dist(p, n.d1(knot).0) < 1e-10));
                }
                for i in 0..=512 {
                    let q = n.d1(0.03 + 0.93 * i as f64 / 512.).0;
                    assert!(path.windows(2).any(|s| {
                        let d = sub(s[1], s[0]);
                        let t = (dot(sub(q, s[0]), d) / dot(d, d)).clamp(0., 1.);
                        dist(q, madd(s[0], d, t)) <= tol
                    }));
                }
            }
        }
    }
}
