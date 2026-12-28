//! Curves of the exchange formats that the kernel keeps as splines: polylines, conic arcs without
//! a closed form of their own, splines given without knots or on knots that run on past the ends.
//! All exact up to rounding.

use crate::geom::*;

/// The same curve run through backwards: the point at t of c lies at -t (a spline's at a + b - t).
pub(crate) fn reversed(c: &Curve) -> Curve {
    let back = |ax: &Ax| Ax { z: mul(ax.z, -1.0), y: mul(ax.y, -1.0), ..*ax };
    match c {
        Curve::Line { p, d } => Curve::Line { p: *p, d: mul(*d, -1.0) },
        Curve::Circle { ax, r } => Curve::Circle { ax: back(ax), r: *r },
        Curve::Ellipse { ax, a, b } => Curve::Ellipse { ax: back(ax), a: *a, b: *b },
        Curve::Nurbs(n) => {
            let s = n.kn.k[0] + n.kn.k[n.kn.k.len() - 1];
            let k = n.kn.k.iter().rev().map(|x| s - x).collect();
            Curve::Nurbs(Shared::new(Nurbs { kn: Knots { deg: n.kn.deg, k }, pw: n.pw.iter().rev().copied().collect(), rational: n.rational, periodic: n.periodic, spans: SpanCache::default() }))
        }
    }
}

fn spline(deg: usize, knots: &[f64], mults: &[usize], poles: &[P3], w: Option<&[f64]>) -> Curve {
    Curve::Nurbs(Shared::new(Nurbs::new(deg, poles, w, knots, mults)))
}

/// Straight pieces through the points, by length; None for fewer than two different points.
pub(crate) fn polyline(points: &[P3]) -> Option<Curve> {
    let mut ps: Vec<P3> = Vec::with_capacity(points.len());
    for &p in points {
        if ps.last().is_none_or(|&q| dist(p, q) > 1e-9) {
            ps.push(p);
        }
    }
    if ps.len() < 2 {
        return None;
    }
    if ps.len() == 2 {
        return Some(Curve::Line { p: ps[0], d: unit(sub(ps[1], ps[0])) });
    }
    let mut ks = vec![0.0];
    for w in ps.windows(2) {
        ks.push(ks[ks.len() - 1] + dist(w[0], w[1]));
    }
    let mut ms = vec![1; ks.len()];
    let n = ms.len() - 1;
    (ms[0], ms[n]) = (2, 2);
    Some(spline(1, &ks, &ms, &ps, None))
}

/// The arc of the parabola o + f (t^2 x + 2 t y) between two parameters.
pub(crate) fn parabola(ax: &Ax, f: f64, t0: f64, t1: f64) -> Curve {
    let at = |x: f64, y: f64| add(ax.o, add(mul(ax.x, f * x), mul(ax.y, 2.0 * f * y)));
    // The polar form of t^2 at (t0, t1) is their product.
    spline(2, &[t0, t1], &[3, 3], &[at(t0 * t0, t0), at(t0 * t1, 0.5 * (t0 + t1)), at(t1 * t1, t1)], None)
}

/// The arc of the hyperbola o + a cosh t x + b sinh t y between two parameters: a rational
/// quadratic, its middle pole where the end tangents meet. Its own parameter is not t.
pub(crate) fn hyperbola(ax: &Ax, a: f64, b: f64, t0: f64, t1: f64) -> Curve {
    let at = |x: f64, y: f64| add(ax.o, add(mul(ax.x, a * x), mul(ax.y, b * y)));
    let (m, h) = (0.5 * (t0 + t1), 0.5 * (t1 - t0));
    let w = h.cosh();
    let poles = [at(t0.cosh(), t0.sinh()), at(m.cosh() / w, m.sinh() / w), at(t1.cosh(), t1.sinh())];
    spline(2, &[t0, t1], &[3, 3], &poles, Some(&[1.0, w, 1.0]))
}

/// The parameters of a point on a conic arc's own frame.
pub(crate) fn parabola_at(ax: &Ax, f: f64, p: P3) -> f64 {
    dot(sub(p, ax.o), ax.y) / (2.0 * f)
}
pub(crate) fn hyperbola_at(ax: &Ax, b: f64, p: P3) -> f64 {
    (dot(sub(p, ax.o), ax.y) / b).asinh()
}

/// How the knots of a spline without given knots lie.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Spacing {
    /// Single evenly spaced knots, the curve inside its net.
    Uniform,
    /// The same with the ends clamped.
    Clamped,
    /// One polynomial piece after the other.
    Bezier,
}

/// Knots and multiplicities of a spline of the degree with n poles.
pub(crate) fn spaced(kind: Spacing, deg: usize, n: usize) -> Option<(Vec<f64>, Vec<usize>)> {
    if deg == 0 || n <= deg {
        return None;
    }
    let ends = |m: usize, inner: usize| {
        let ks = (0..=m).map(|i| i as f64).collect::<Vec<_>>();
        let ms = (0..=m).map(|i| if i == 0 || i == m { deg + 1 } else { inner }).collect::<Vec<_>>();
        (ks, ms)
    };
    match kind {
        Spacing::Uniform => Some(((0..n + deg + 1).map(|i| i as f64 - deg as f64).collect(), vec![1; n + deg + 1])),
        Spacing::Clamped => Some(ends(n - deg, 1)),
        Spacing::Bezier => (n % deg == 1 % deg).then(|| ends((n - 1) / deg, deg)),
    }
}

/// Knots that run on past the ends of the domain: the ends inserted until they are clamped, what
/// lies beyond dropped. `lines` are the poles, whole rows of them for a surface.
pub(crate) fn clamp(k: &Knots, lines: Vec<Vec<[f64; 4]>>) -> (Knots, Vec<Vec<[f64; 4]>>) {
    let p = k.deg;
    let (a, b) = k.domain();
    let (mut ks, mut q) = (k.k.clone(), lines);
    if ks[0] == a && ks[ks.len() - 1] == b {
        return (k.clone(), q);
    }
    for c in [a, b] {
        while ks.iter().filter(|&&x| x == c).count() < p {
            let Some(s) = (0..ks.len() - 1).rev().find(|&i| ks[i] <= c && c < ks[i + 1]) else { break };
            let mut next = Vec::with_capacity(q.len() + 1);
            for i in 0..=q.len() {
                if i + p <= s {
                    next.push(q[i].clone());
                } else if i > s || ks[i] == c {
                    // From the knot itself on, the poles stay as they are.
                    next.push(q[i - 1].clone());
                } else {
                    let x = (c - ks[i]) / (ks[i + p] - ks[i]);
                    next.push(q[i - 1].iter().zip(&q[i]).map(|(u, v)| [0, 1, 2, 3].map(|m| (1.0 - x) * u[m] + x * v[m])).collect());
                }
            }
            ks.insert(s + 1, c);
            q = next;
        }
    }
    // The pole at an end belongs to the last knot before p equal ones.
    let first = ks.iter().position(|&x| x == a).unwrap_or(0);
    let last = ks.iter().rposition(|&x| x == b).unwrap_or(ks.len() - 1);
    let from = if ks.iter().filter(|&&x| x == a).count() > p { first } else { first - 1 };
    let to = if ks.iter().filter(|&&x| x == b).count() > p { last - p - 1 } else { last - p };
    let mut kk = vec![a; p + 1];
    kk.extend(ks.iter().filter(|&&x| x > a && x < b));
    kk.extend(std::iter::repeat_n(b, p + 1));
    if to < from || to >= q.len() || to - from + p + 2 != kk.len() {
        return (Knots { deg: p, k: ks }, q);
    }
    (Knots { deg: p, k: kk }, q[from..=to].to_vec())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(a: P3, b: P3) -> bool { dist(a, b) < 1e-12 * (1.0 + len(a)) }

    #[test]
    fn conic_arcs_lie_on_their_conics() {
        let ax = Ax::new([1.0, 2.0, 3.0], [0.0, 1.0, 1.0], None);
        let (p, h) = (parabola(&ax, 0.7, -1.0, 2.0), hyperbola(&ax, 1.5, 0.8, -0.5, 1.7));
        for i in 0..=10 {
            let t = -1.0 + 0.3 * i as f64;
            assert!(near(p.at(t), add(ax.o, add(mul(ax.x, 0.7 * t * t), mul(ax.y, 1.4 * t)))));
            assert!((parabola_at(&ax, 0.7, p.at(t)) - t).abs() < 1e-12);
            let q = ax.local(h.at(-0.5 + 0.22 * i as f64));
            assert!((q[0] * q[0] / 2.25 - q[1] * q[1] / 0.64 - 1.0).abs() < 1e-12 && q[0] > 0.0);
        }
    }

    #[test]
    fn clamping_an_end_that_has_some_of_its_knots() {
        // The end knots are there twice of three times, with others beyond.
        let poles: Vec<P3> = (0..7).map(|i| [i as f64, (i * i % 5) as f64, 0.0]).collect();
        let c = Nurbs::new(3, &poles, None, &[-1.0, 0.0, 1.0, 2.0, 3.0, 4.0], &[2, 2, 2, 1, 2, 2]);
        let (k, q) = clamp(&c.kn, c.pw.iter().map(|x| vec![*x]).collect());
        assert_eq!((k.domain(), k.n()), (c.kn.domain(), q.len()));
        let d = Nurbs { kn: k, pw: q.concat(), rational: false, periodic: false, spans: SpanCache::default() };
        let (a, b) = c.kn.domain();
        for i in 0..=40 {
            let t = a + (b - a) * i as f64 / 40.0;
            assert!(near(c.d1(t).0, d.d1(t).0));
        }
    }

    #[test]
    fn clamping_keeps_the_curve() {
        let poles: Vec<P3> = (0..7).map(|i| [i as f64, (i * i % 5) as f64, (i % 3) as f64]).collect();
        for deg in 1..=4 {
            let (ks, ms) = spaced(Spacing::Uniform, deg, 7).unwrap();
            let c = Nurbs::new(deg, &poles, None, &ks, &ms);
            let (k, q) = clamp(&c.kn, c.pw.iter().map(|x| vec![*x]).collect());
            assert_eq!(k.domain(), c.kn.domain());
            assert!(k.k[0] == k.domain().0 && k.n() == q.len());
            let d = Nurbs { kn: k, pw: q.concat(), rational: false, periodic: false, spans: SpanCache::default() };
            let (a, b) = c.kn.domain();
            for i in 0..=40 {
                let t = a + (b - a) * i as f64 / 40.0;
                assert!(near(c.d1(t).0, d.d1(t).0), "{deg} {t}");
            }
        }
        assert!(spaced(Spacing::Bezier, 3, 7).unwrap().1 == [4, 3, 4]);
        assert!(spaced(Spacing::Bezier, 3, 6).is_none());
    }

    #[test]
    fn a_reversed_curve_runs_back() {
        let ax = Ax::new([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], None);
        let c = Curve::Ellipse { ax, a: 3.0, b: 1.0 };
        assert!(near(reversed(&c).at(0.4), c.at(-0.4)));
        let p = parabola(&ax, 1.0, 0.0, 2.0);
        assert!(near(reversed(&p).at(0.5), p.at(1.5)));
    }
}
