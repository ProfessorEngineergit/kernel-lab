//! Area and first moments from profile curves and rectangular sweep walls.
use bzk::gbrep::*;
use bzk::geom::*;

type Integral = (f64, P3);

fn plus(a: Integral, b: Integral) -> Integral {
    (a.0 + b.0, add(a.1, b.1))
}

// Five Gauss points integrate polynomials through degree nine, including
// the signed first moments of a cubic profile.
fn gauss(f: &impl Fn(f64) -> Integral, a: f64, b: f64) -> Integral {
    let h = (b - a) / 2.;
    let mid = a + h;
    let mut total = (0., [0.; 3]);
    for (x, w) in [
        (0., 0.5688888888888889),
        (-0.5384693101056831, 0.47862867049936647),
        (0.5384693101056831, 0.47862867049936647),
        (-0.906179845938664, 0.23692688505618908),
        (0.906179845938664, 0.23692688505618908),
    ] {
        let (weight, point) = f(mid + x * h);
        let dm = weight * w * h;
        total.0 += dm;
        total.1 = madd(total.1, point, dm);
    }
    total
}

fn adaptive(
    f: &impl Fn(f64) -> Integral,
    a: f64,
    b: f64,
    whole: Integral,
    depth: u8,
) -> Option<Integral> {
    let mid = (a + b) * 0.5;
    let left = gauss(f, a, mid);
    let right = gauss(f, mid, b);
    let sum = plus(left, right);
    if (whole.0 - sum.0).abs() <= 1e-11 * (1. + sum.0.abs())
        && dist(whole.1, sum.1) <= 1e-11 * (1. + len(sum.1))
    {
        return Some(sum);
    }
    if depth == 0 {
        return None;
    }
    Some(plus(
        adaptive(f, a, mid, left, depth - 1)?,
        adaptive(f, mid, b, right, depth - 1)?,
    ))
}

fn integrate(
    curve: &Curve,
    a: f64,
    b: f64,
    polynomial: bool,
    f: impl Fn(f64) -> Integral,
) -> Option<Integral> {
    if !(a < b) {
        return None;
    }
    let mut knots = vec![a];
    match curve {
        Curve::Nurbs(n) if !n.rational && !n.periodic && n.kn.deg <= 3 => {
            let (lo, hi) = n.kn.domain();
            if a < lo || b > hi {
                return None;
            }
            knots.extend(n.kn.distinct().0.into_iter().filter(|&t| a < t && t < b));
        }
        Curve::Ellipse { .. } if b - a <= std::f64::consts::TAU + 1e-10 => {}
        _ => return None,
    }
    knots.push(b);
    let mut total = (0., [0.; 3]);
    for w in knots.windows(2) {
        let coarse = gauss(&f, w[0], w[1]);
        let part = if polynomial && matches!(curve, Curve::Nurbs(_)) {
            coarse
        } else {
            adaptive(&f, w[0], w[1], coarse, 12)?
        };
        total = plus(total, part);
    }
    Some(total)
}

/// Each infinitesimal triangle from the plane origin to the curve
/// contributes signed area (p x dp)/2 and has centroid 2p/3.
pub(super) fn sector(c: &Curve, a: f64, b: f64, plane: &Ax) -> Option<Integral> {
    integrate(c, a, b, true, |t| {
        let (p, dp) = c.d1(t);
        let q = sub(p, plane.o);
        (dot(cross(q, dp), plane.z) * 0.5, mul(q, 2. / 3.))
    })
}

/// The surface Jacobian |C'(u) x D| is independent of v. Integrate
/// along the central ruling height, including oblique extrusion.
pub(super) fn wall(g: &GBrep, fi: usize, c: &Curve, dir: P3) -> Option<Integral> {
    let wires = &g.faces[fi].wires;
    if wires.len() != 1 || wires[0].len() != 4 {
        return None;
    }
    let mut corners = [[0.; 2]; 4];
    let mut ends = corners;
    for (j, &(id, fw)) in wires[0].iter().enumerate() {
        let e = &g.edges[id];
        let (_, pc, second) = e.pcs.iter().find(|x| x.0 == fi)?;
        let pc = if fw {
            pc
        } else {
            second.as_ref().unwrap_or(pc)
        };
        let PCurve::Line { d, .. } = pc else {
            return None;
        };
        if (d[0] == 0.) == (d[1] == 0.) {
            return None;
        }
        corners[j] = pc.at(if fw { e.t0 } else { e.t1 });
        ends[j] = pc.at(if fw { e.t1 } else { e.t0 });
    }
    for j in 0..4 {
        let next = corners[(j + 1) % 4];
        if (0..2).any(|k| (ends[j][k] - next[k]).abs() > 1e-10) {
            return None;
        }
        if (corners[j][0] == ends[j][0]) == (next[0] == ends[(j + 1) % 4][0]) {
            return None;
        }
    }
    let [a, b] = corners[0];
    let [x, y] = corners[2];
    let height = (b - y).abs();
    let origin = c.at(a);
    let (area, moment) = integrate(c, a.min(x), a.max(x), false, |t| {
        let (p, dp) = c.d1(t);
        (height * len(cross(dp, dir)), sub(p, origin))
    })?;
    if !(area > 0.) {
        return None;
    }
    Some((
        area,
        madd(madd(origin, dir, (b + y) * 0.5), moment, 1. / area),
    ))
}
