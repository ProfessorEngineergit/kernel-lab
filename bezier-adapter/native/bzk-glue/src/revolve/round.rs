use super::*;

/// A full turn of a disk clear of the axis, or a half disk closed by
/// its diameter on the axis. Positions are relative to the axis origin.
pub(super) fn turn(
    wire: &[Seg],
    at: impl Fn(P2) -> P3,
    o: P3,
    axis: P3,
    radial: P3,
) -> Result<GBrep, String> {
    let bad = "expected a disk off the axis or a semicircle on the axis";
    let side = |p: P3| dot(p, radial);
    if let [Seg::Circle { c, r }] = wire {
        let p = at(*c);
        let h = side(p);
        if !(*r > 1e-7 && h.abs() > *r + 1e-7 && h.is_finite()) {
            return Err(bad.into());
        }
        let ax = Ax::new(
            madd(o, axis, dot(p, axis)),
            axis,
            Some(mul(radial, h.signum())),
        );
        return Ok(bzk::gprim::torus_brep(ax, h.abs(), *r));
    }
    let ([Seg::Arc { c, r, a, b, ccw }, Seg::Line { a: start, b: end }]
    | [Seg::Line { a: start, b: end }, Seg::Arc { c, r, a, b, ccw }]) = wire
    else {
        return Err(bad.into());
    };
    let (p, q, centre) = (at(*a), at(*b), at(*c));
    if !(*r > 1e-7
        && side(p).abs() < 1e-9
        && side(q).abs() < 1e-9
        && side(centre).abs() < 1e-9
        && dist(q, at(*start)) < 1e-9
        && dist(p, at(*end)) < 1e-9
        && (dist(p, q) - 2. * r).abs() < 1e-9)
    {
        return Err(bad.into());
    }
    let sign = if *ccw { 1. } else { -1. };
    let mid = at([c[0] - sign * (a[1] - c[1]), c[1] + sign * (a[0] - c[0])]);
    Ok(bzk::gprim::sphere_brep(
        add(o, centre),
        axis,
        mul(radial, side(mid).signum()),
        *r,
    ))
}

/// Find the side on the axis. The other vertices must be directly
/// across from its endpoints and on the same side of the axis.
pub(super) fn axial(edges: &[(P2, P2)], o: P3, z: P3, x: P3) -> Option<(Ax, f64, f64, f64)> {
    let n = edges.len();
    let on = |r: f64| r.abs() < 1e-9;
    for (i, &(p, q)) in edges.iter().enumerate() {
        let next = edges[(i + 1) % n].0;
        if !on(q[0] - next[0]) || !on(q[1] - next[1]) || (p[0] - q[0]).hypot(p[1] - q[1]) < 1e-7 {
            return None;
        }
    }
    let i = edges.iter().position(|(a, b)| on(a[0]) && on(b[0]))?;
    let (a, b) = edges[i];
    let h = (b[1] - a[1]).abs();
    if h <= 1e-7 {
        return None;
    }
    let mut radii = [0., 0.];
    for j in 2..n {
        let p = edges[(i + j) % n].0;
        let end = if on(p[1] - a[1]) {
            0
        } else if on(p[1] - b[1]) {
            1
        } else {
            return None;
        };
        if radii[end] != 0. || p[0].abs() <= 1e-7 || (n == 4 && end != 3 - j) {
            return None;
        }
        radii[end] = p[0];
    }
    if radii[0] * radii[1] < 0. || radii[0] == radii[1] {
        return None;
    }
    let k = usize::from(radii[0] == 0.);
    let start = [a, b][k][1];
    let end = [a, b][1 - k][1];
    let frame = Ax::new(
        madd(o, z, start),
        mul(z, (end - start).signum()),
        Some(mul(x, radii[k].signum())),
    );
    Some((frame, h, radii[k].abs(), radii[1 - k].abs()))
}
