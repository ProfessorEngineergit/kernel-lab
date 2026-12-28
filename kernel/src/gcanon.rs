//! Recognises spline, swept and turned surfaces that are planes, cylinders, cones, spheres or
//! tori in truth. Many systems write every surface as a B-spline; as what they are they run
//! through the closed forms.

use crate::geom::*;
use std::f64::consts::TAU;

/// The elementary surface that s is within `tol` everywhere, and whether its normal is opposite
/// to that of s.
pub fn elementary(s: &Surface, tol: f64) -> Option<(Surface, bool)> {
    let (us, vs) = grid(s)?;
    // A few places fit it, all of them check it: a free-form surface is out after the few.
    let few = |x: &[f64]| -> Vec<f64> { let n = x.len() - 1; (0..=n.min(5)).map(|i| x[i * n / n.min(5)]).collect() };
    let (ps, ns) = sample(s, &few(&us), &few(&vs))?;
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in &ps {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let size = dist(lo, hi);
    if ns.len() < 4 || !(size > 1e3 * tol) {
        return None;
    }
    let c = plane(&ns, size).or_else(|| cylinder(&ns, size)).or_else(|| cone(&ns, size)).or_else(|| sphere(&ns, size)).or_else(|| torus(&ns, size))?;
    if ps.iter().any(|&p| !(distance(&c, p) <= tol)) {
        return None;
    }
    // One side throughout: a fold would turn the normal over.
    let mut side = 0.0;
    for &u in &us {
        let (ps, ns) = sample(s, &[u], &vs)?;
        if ps.iter().any(|&p| !(distance(&c, p) <= tol)) {
            return None;
        }
        for (p, n) in ns {
            let uv = c.invert(p, None);
            let m = c.normal(uv[0], uv[1]);
            if !(len(m) > 0.0) {
                continue;
            }
            let d = dot(unit(m), n);
            if d.abs() < 0.99 || d * side < 0.0 {
                return None;
            }
            side = d;
        }
    }
    (side != 0.0).then_some((c, side < 0.0))
}

/// Points on the grid, and those with a normal (a pole has none).
fn sample(s: &Surface, us: &[f64], vs: &[f64]) -> Option<(Vec<P3>, Vec<Pn>)> {
    let mut ps = Vec::with_capacity(us.len() * vs.len());
    let mut ns = Vec::with_capacity(us.len() * vs.len());
    for &u in us {
        for &v in vs {
            let (p, a, b) = s.d1(u, v);
            if !p.iter().all(|x| x.is_finite()) {
                return None;
            }
            ps.push(p);
            let n = cross(a, b);
            if len(n) > 1e-9 * len(a).max(len(b)).powi(2) {
                ns.push((p, unit(n)));
            }
        }
    }
    Some((ps, ns))
}

/// Parameters at which a surface of the given kind is fixed: composed with the implicit equation
/// of a quadric (a torus) a rational piece of degree d is a polynomial of degree 2 d (4 d), so
/// that many places and one more per piece settle it for the exact surface; the tolerance covers
/// what is between them.
fn grid(s: &Surface) -> Option<(Vec<f64>, Vec<f64>)> {
    let knots = |k: &Knots| -> Option<Vec<f64>> {
        let (a, b) = k.domain();
        let mut br: Vec<f64> = k.k.iter().copied().filter(|x| *x >= a && *x <= b).collect();
        br.dedup();
        if br.len() < 2 || br.len() > 200 {
            return None;
        }
        let n = 4 * k.deg.max(1);
        let mut out = vec![a];
        for w in br.windows(2) {
            out.extend((1..=n).map(|i| w[0] + (w[1] - w[0]) * i as f64 / n as f64));
        }
        Some(out)
    };
    let even = |a: f64, b: f64, n: usize| (0..=n).map(|i| a + (b - a) * i as f64 / n as f64).collect::<Vec<f64>>();
    let curve = |c: &Curve| match c {
        Curve::Line { .. } => Some(vec![0.0, 0.5, 1.0]),
        Curve::Circle { .. } | Curve::Ellipse { .. } => Some(even(0.0, TAU, 16)),
        Curve::Nurbs(n) => knots(&n.kn),
    };
    match s {
        Surface::Nurbs(n) => Some((knots(&n.ku)?, knots(&n.kv)?)),
        Surface::Extrusion(c, _) => Some((curve(c)?, vec![0.0, 1.0])),
        Surface::Revolution(c, ..) => Some((even(0.0, TAU, 16), curve(c)?)),
        _ => None,
    }
}

/// Distance of a point from an elementary surface.
fn distance(s: &Surface, p: P3) -> f64 {
    let polar = |a: &Ax| {
        let d = sub(p, a.o);
        let h = dot(d, a.z);
        (len(sub(d, mul(a.z, h))), h)
    };
    match s {
        Surface::Plane(a) => dot(sub(p, a.o), a.z).abs(),
        Surface::Cyl(a, r) => (polar(a).0 - r).abs(),
        Surface::Cone(a, r, w) => {
            let (q, h) = polar(a);
            ((q - r) * w.cos() - h * w.sin()).abs()
        }
        Surface::Sphere(a, r) => (dist(p, a.o) - r).abs(),
        Surface::Torus(a, rr, r) => {
            let (q, h) = polar(a);
            ((q - rr).hypot(h) - r).abs()
        }
        _ => f64::INFINITY,
    }
}

fn frame(o: P3, z: P3, to: P3) -> Ax {
    let z = unit(z);
    let d = sub(to, o);
    let mut x = sub(d, mul(z, dot(d, z)));
    if !(len(x) > 0.0) {
        x = if z[0].abs() < 0.8 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        x = sub(x, mul(z, dot(x, z)));
    }
    let x = unit(x);
    Ax { o, z, x, y: cross(z, x) }
}

type Pn = (P3, P3);

fn plane(ns: &[Pn], _: f64) -> Option<Surface> {
    let n = ns[0].1;
    if ns.iter().any(|x| len(cross(x.1, n)) > 1e-6) {
        return None;
    }
    // The normal of the points' widest triangle: better than one point's derivatives.
    let o = ns[0].0;
    let a = ns.iter().map(|x| sub(x.0, o)).max_by(|a, b| len(*a).total_cmp(&len(*b)))?;
    let b = ns.iter().map(|x| sub(x.0, o)).max_by(|x, y| len(cross(a, *x)).total_cmp(&len(cross(a, *y))))?;
    let m = cross(a, b);
    if !(len(m) > 0.0) {
        return None;
    }
    let m = unit(m);
    Some(Surface::Plane(frame(o, if dot(m, n) < 0.0 { mul(m, -1.0) } else { m }, add(o, a))))
}

/// The direction all normals make one angle with (its cosine second), from their differences.
fn axis(ns: &[Pn]) -> Option<(P3, f64)> {
    let n0 = ns[0].1;
    let a = ns.iter().map(|x| sub(x.1, n0)).max_by(|a, b| len(*a).total_cmp(&len(*b)))?;
    let b = ns.iter().map(|x| sub(x.1, n0)).max_by(|x, y| len(cross(a, *x)).total_cmp(&len(cross(a, *y))))?;
    let c = cross(a, b);
    if len(c) < 1e-6 {
        // All normals on a great circle's short arc or fewer than three: across their plane.
        let z = cross(n0, a);
        return (len(z) > 1e-6).then(|| (unit(z), 0.0));
    }
    let z = unit(c);
    Some((z, ns.iter().map(|x| dot(x.1, z)).sum::<f64>() / ns.len() as f64))
}

/// Centre and radius of the circle through points in the plane (x, y), least squares.
fn circle(q: &[P2]) -> Option<(P2, f64)> {
    let m = q.len() as f64;
    let c = q.iter().fold([0.0; 2], |a, p| [a[0] + p[0] / m, a[1] + p[1] / m]);
    let (mut xx, mut xy, mut yy, mut xz, mut yz) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let zm = q.iter().map(|p| (p[0] - c[0]).powi(2) + (p[1] - c[1]).powi(2)).sum::<f64>() / m;
    for p in q {
        let (x, y) = (p[0] - c[0], p[1] - c[1]);
        let z = x * x + y * y - zm;
        xx += x * x;
        xy += x * y;
        yy += y * y;
        xz += x * z;
        yz += y * z;
    }
    let det = xx * yy - xy * xy;
    if !(det > 1e-12 * (xx + yy).powi(2)) {
        return None;
    }
    let (a, b) = (0.5 * (xz * yy - yz * xy) / det, 0.5 * (yz * xx - xz * xy) / det);
    Some(([c[0] + a, c[1] + b], (zm + a * a + b * b).sqrt()))
}

fn cylinder(ns: &[Pn], size: f64) -> Option<Surface> {
    let (z, c) = axis(ns)?;
    if c.abs() > 1e-6 || ns.iter().any(|x| dot(x.1, z).abs() > 1e-6) {
        return None;
    }
    let f = frame(ns[0].0, z, add(ns[0].0, ns[0].1));
    let (q, r) = circle(&ns.iter().map(|x| { let d = sub(x.0, f.o); [dot(d, f.x), dot(d, f.y)] }).collect::<Vec<_>>())?;
    if !(r < 1e4 * size) {
        return None;
    }
    let o = add(f.o, add(mul(f.x, q[0]), mul(f.y, q[1])));
    Some(Surface::Cyl(frame(o, z, ns[0].0), r))
}

fn cone(ns: &[Pn], size: f64) -> Option<Surface> {
    let (z, c) = axis(ns)?;
    if c.abs() < 1e-5 || c.abs() > 1.0 - 1e-9 || ns.iter().any(|x| (dot(x.1, z) - c).abs() > 1e-6) {
        return None;
    }
    // The apex lies in every tangent plane: least squares.
    let o = ns[0].0;
    let (mut m, mut b) = ([[0.0; 3]; 3], [0.0; 3]);
    for (p, n) in ns {
        let d = dot(sub(*p, o), *n);
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += n[i] * n[j];
            }
            b[i] += n[i] * d;
        }
    }
    let apex = add(o, solve3(&m, b)?);
    if !(dist(apex, o) < 1e4 * size) {
        return None;
    }
    // Along the axis away from the apex, into the nappe the points are on.
    let h = ns.iter().map(|x| dot(sub(x.0, apex), z)).fold(0.0, |a: f64, b| if b.abs() > a.abs() { b } else { a });
    let z = if h < 0.0 { mul(z, -1.0) } else { z };
    let w = c.abs().asin();
    let base = add(apex, mul(z, h.abs()));
    let far = ns.iter().map(|x| x.0).max_by(|p, q| dist(*p, apex).total_cmp(&dist(*q, apex)))?;
    Some(Surface::Cone(frame(base, z, far), h.abs() * w.tan(), w))
}

fn sphere(ns: &[Pn], size: f64) -> Option<Surface> {
    // Centre: on every normal line. |p - c|^2 = r^2 is linear in c and r^2 - |c|^2.
    let o = ns[0].0;
    let m0 = ns.len() as f64;
    let c = ns.iter().fold([0.0; 3], |a, x| add(a, mul(sub(x.0, o), 1.0 / m0)));
    let zm = ns.iter().map(|x| { let d = sub(sub(x.0, o), c); dot(d, d) }).sum::<f64>() / m0;
    let (mut m, mut b) = ([[0.0; 3]; 3], [0.0; 3]);
    for x in ns {
        let d = sub(sub(x.0, o), c);
        let z = 0.5 * (dot(d, d) - zm);
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += d[i] * d[j];
            }
            b[i] += d[i] * z;
        }
    }
    let q = solve3(&m, b)?;
    let r = (zm + dot(q, q)).sqrt();
    let centre = add(o, add(c, q));
    if !(r < 1e4 * size) || ns.iter().any(|x| len(cross(x.1, sub(x.0, centre))) > 1e-6 * r) {
        return None;
    }
    let to = add(centre, [1.0, 0.0, 0.0]);
    Some(Surface::Sphere(frame(centre, [0.0, 0.0, 1.0], to), r))
}

/// Every normal line of a torus meets its axis; where two normals n1, n2 at p1, p2 and the axis
/// (o, z) are lines, dot(n x (p - o), z) = 0: linear in the axis' six coordinates.
fn torus(ns: &[Pn], size: f64) -> Option<Surface> {
    let c = ns.iter().fold([0.0; 3], |a, x| add(a, mul(x.0, 1.0 / ns.len() as f64)));
    let mut m = [[0.0f64; 6]; 6];
    for (p, n) in ns {
        let q = mul(sub(*p, c), 1.0 / size);
        let k = cross(q, *n);
        let row = [k[0], k[1], k[2], n[0], n[1], n[2]];
        for i in 0..6 {
            for j in 0..6 {
                m[i][j] += row[i] * row[j] / ns.len() as f64;
            }
        }
    }
    // The null direction (z, z's moment), by inverse iteration.
    let mut x = [0.31, 0.57, 0.23, 0.41, 0.19, 0.53];
    for i in 0..6 {
        m[i][i] += 1e-15;
    }
    for _ in 0..6 {
        x = solve6(m, x)?;
        let l = x.iter().map(|a| a * a).sum::<f64>().sqrt();
        x.iter_mut().for_each(|a| *a /= l);
    }
    let (z, w) = ([x[0], x[1], x[2]], [x[3], x[4], x[5]]);
    if len(z) < 1e-3 || dot(z, w).abs() > 1e-6 * len(z) {
        return None;
    }
    let l = len(z);
    let (z, w) = (mul(z, 1.0 / l), mul(w, 1.0 / l));
    let foot = add(c, mul(cross(z, w), size));
    let f = frame(foot, z, ns[0].0);
    let q: Vec<P2> = ns.iter().map(|x| { let d = sub(x.0, foot); let h = dot(d, z); [len(sub(d, mul(z, h))), h] }).collect();
    let (k, r) = circle(&q)?;
    // Only ring tori: the others cross themselves.
    if !(k[0] > r * (1.0 + 1e-6)) || !(k[0] < 1e4 * size) {
        return None;
    }
    Some(Surface::Torus(Ax { o: add(foot, mul(z, k[1])), ..f }, k[0], r))
}

fn solve3(m: &[[f64; 3]; 3], b: P3) -> Option<P3> {
    let c = [cross(m[1], m[2]), cross(m[2], m[0]), cross(m[0], m[1])];
    let det = dot(m[0], c[0]);
    let s = m.iter().map(|r| len(*r)).fold(0.0, f64::max);
    if !(det.abs() > 1e-14 * s * s * s) {
        return None;
    }
    Some(mul(add(add(mul(c[0], b[0]), mul(c[1], b[1])), mul(c[2], b[2])), 1.0 / det))
}

fn solve6(mut m: [[f64; 6]; 6], mut b: [f64; 6]) -> Option<[f64; 6]> {
    for i in 0..6 {
        let p = (i..6).max_by(|&a, &c| m[a][i].abs().total_cmp(&m[c][i].abs()))?;
        if m[p][i] == 0.0 {
            return None;
        }
        m.swap(i, p);
        b.swap(i, p);
        for r in i + 1..6 {
            let f = m[r][i] / m[i][i];
            for c in i..6 {
                m[r][c] -= f * m[i][c];
            }
            b[r] -= f * b[i];
        }
    }
    for i in (0..6).rev() {
        for c in i + 1..6 {
            b[i] -= m[i][c] * b[c];
        }
        b[i] /= m[i][i];
    }
    Some(b)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spline(f: impl Fn(f64, f64) -> [f64; 4], ku: Vec<f64>, du: usize, nu: usize) -> Surface {
        let mut pw = Vec::new();
        for i in 0..nu {
            for j in 0..2 {
                let q = f(i as f64, j as f64);
                pw.push([q[0] * q[3], q[1] * q[3], q[2] * q[3], q[3]]);
            }
        }
        Surface::Nurbs(Shared::new(NurbsS::new(Knots { k: ku, deg: du }, Knots { k: vec![0., 0., 1., 1.], deg: 1 }, pw, true, 1e-7)))
    }

    fn turned(profile: Curve) -> Surface {
        Surface::Revolution(Box::new(profile), [1., 2., 3.], [0., 0., 1.])
    }

    #[test]
    fn disguised_surfaces_are_recognised() {
        // A quarter of a cylinder (cone) of radius 5 as a rational quadratic by a linear spline.
        let h = 0.5f64.sqrt();
        let quarter = |r1: f64| spline(move |i, j| {
            let r = if j == 0.0 { 5.0 } else { r1 };
            [[r, 0., 7. * j, 1.], [r, r, 7. * j, h], [0., r, 7. * j, 1.]][i as usize]
        }, vec![0., 0., 0., 1., 1., 1.], 2, 3);
        assert!(matches!(elementary(&quarter(5.), 1e-9), Some((Surface::Cyl(_, r), _)) if (r - 5.).abs() < 1e-9));
        let Some((Surface::Cone(_, _, w), _)) = elementary(&quarter(3.), 1e-9) else { panic!() };
        assert!((w - (2f64 / 7.).atan()).abs() < 1e-9);
        let flat = spline(|i, j| [i * 3. + j, j * 4., 2. * i, 1.], vec![0., 0., 1., 1.], 1, 2);
        assert!(matches!(elementary(&flat, 1e-9), Some((Surface::Plane(_), false))));
        // A bilinear patch that is not flat, and one off a plane by more than the tolerance.
        let bent = spline(|i, j| [i, j, 1e-6 * i * j, 1.], vec![0., 0., 1., 1.], 1, 2);
        assert!(elementary(&bent, 1e-8).is_none());
        // Turned: a circle off the axis, one about a point of it, a slanted line.
        let ax = |o: P3| Ax { o, z: [0., -1., 0.], x: [1., 0., 0.], y: [0., 0., 1.] };
        assert!(matches!(elementary(&turned(Curve::Circle { ax: ax([9., 2., 3.]), r: 2. }), 1e-9), Some((Surface::Torus(_, a, b), _)) if (a - 8.).abs() < 1e-8 && (b - 2.).abs() < 1e-8));
        assert!(matches!(elementary(&turned(Curve::Line { p: [4., 2., 3.], d: [0., 0., 1.] }), 1e-9), Some((Surface::Cyl(..), _))));
    }

    #[test]
    fn the_normal_side_is_kept() {
        for flip in [false, true] {
            let s = spline(|i, j| { let i = if flip { 1. - i } else { i }; [i * 3., j * 4., 0., 1.] }, vec![0., 0., 1., 1.], 1, 2);
            let (c, opposite) = elementary(&s, 1e-9).unwrap();
            let (a, b) = (s.normal(0.5, 0.5), c.normal(0., 0.));
            assert_eq!(dot(a, b) < 0.0, opposite);
        }
    }
}
