//! Splines for walls no elementary surface describes. A piece of an outline is a polynomial of
//! degree 1 (line), 3 (cubic) or 7 (circle and ellipse arcs: Hermite pieces that meet the arc's
//! point and three derivatives at their ends, in its own angle). A motion is a track: a moving
//! origin and frame G, X, Y, Z in pieces of the same kind. A point with the coordinates (a, b, c)
//! moves on G + a X + b Y + c Z, so a wall is a tensor product, its boundary curves are exactly the
//! ways of its corners, and its error is the track's times the reach.

use super::seg::{conic_parts, poles, Piece, R};
use crate::geom::*;

/// How far a fitted spline may lie from the true curve.
pub(crate) const FIT: f64 = 1e-8;

fn binom(n: usize, k: usize) -> f64 { (0..k).fold(1.0, |b, i| b * (n - i) as f64 / (i + 1) as f64) }

/// Bezier poles of degree 7 over a span of length h from the Taylor coefficients at its ends.
pub(crate) fn hermite(a: &[P3; 4], b: &[P3; 4], h: f64) -> Vec<P3> {
    let mut p = vec![[0.0; 3]; 8];
    for i in 0..4 {
        for k in 0..=i {
            let w = binom(i, k) / binom(7, k);
            p[i] = madd(p[i], a[k], w * h.powi(k as i32));
            p[7 - i] = madd(p[7 - i], b[k], w * (-h).powi(k as i32));
        }
    }
    p
}

pub(crate) fn bezier(p: &[P3], x: f64) -> P3 {
    let mut q = p.to_vec();
    for m in (1..q.len()).rev() {
        for i in 0..m {
            q[i] = add(mul(q[i], 1.0 - x), mul(q[i + 1], x));
        }
    }
    q[0]
}

/// Taylor coefficients up to order 4 of a curve at t.
pub(crate) fn taylor(c: &Curve, t: f64) -> [P3; 5] {
    let mut out = [[0.0; 3]; 5];
    if let Some((o, a, b)) = conic_parts(c) {
        let (s, k) = t.sin_cos();
        let ds = [(k, s), (-s, k), (-k, -s), (s, -k), (k, s)];
        let mut f = 1.0;
        for (i, (x, y)) in ds.iter().enumerate() {
            f *= (i.max(1)) as f64;
            out[i] = mul(add(mul(a, *x), mul(b, *y)), 1.0 / f);
        }
        out[0] = add(out[0], o);
    } else if let Some(p) = poles(c) {
        // Degree 3 or less, over [0, 1].
        let n = p.len() - 1;
        let mut q = vec![p];
        for _ in 0..n {
            let l = q.last().unwrap();
            let d: Vec<P3> = l.windows(2).map(|w| sub(w[1], w[0])).collect();
            q.push(d);
        }
        for (k, d) in q.iter().enumerate().take(5) {
            out[k] = mul(bezier(d, t), binom(n, k));
        }
    } else if let Curve::Line { p, d } = c {
        out[0] = madd(*p, *d, t);
        out[1] = *d;
    }
    out
}

/// Spans of degree 7 that keep an arc of the given radius and turn within FIT of the arc.
fn arc_spans(r: f64, turn: f64) -> usize {
    // Two-point Hermite interpolation of degree 7: (h/2)^8 / 8! times the eighth derivative.
    let h = 2.0 * (40_320.0 * 0.5 * FIT / r.max(1e-3)).powf(0.125);
    ((turn / h).ceil() as usize).max(1)
}

/// Spans and degree a piece's own spline has.
pub(crate) fn needs(p: &Piece) -> (usize, usize) {
    match &p.c {
        Curve::Line { .. } => (1, 1),
        Curve::Circle { r, .. } => (arc_spans(*r, p.t1 - p.t0), 7),
        Curve::Ellipse { a, .. } => (arc_spans(*a, p.t1 - p.t0), 7),
        Curve::Nurbs(n) => (1, n.kn.deg),
    }
}

/// A piece in n equal spans of its parameter, as Bezier poles of the given degree.
pub(crate) fn spans(p: &Piece, n: usize, deg: usize) -> Vec<Vec<P3>> {
    let h = (p.t1 - p.t0) / n as f64;
    let at = |k: usize| if k == n { p.t1 } else { p.t0 + h * k as f64 };
    (0..n)
        .map(|k| {
            let (a, b) = (at(k), at(k + 1));
            let q = match &p.c {
                Curve::Line { .. } => vec![p.c.at(a), p.c.at(b)],
                Curve::Nurbs(_) => {
                    let q = poles(&p.c).unwrap();
                    let d = q.len() - 1;
                    // Blossom values at a^(d-i) b^i.
                    (0..=d).map(|i| blossom(&q, &|m| if m < i { b } else { a })).collect()
                }
                _ => {
                    let (x, y) = (taylor(&p.c, a), taylor(&p.c, b));
                    hermite(&[x[0], x[1], x[2], x[3]], &[y[0], y[1], y[2], y[3]], h)
                }
            };
            raised(q, deg)
        })
        .collect()
}

/// The polar form of a Bezier polynomial at the arguments x(0), x(1), ...
fn blossom(p: &[P3], x: &dyn Fn(usize) -> f64) -> P3 {
    let mut q = p.to_vec();
    for m in (1..q.len()).rev() {
        let t = x(m - 1);
        for i in 0..m {
            q[i] = add(mul(q[i], 1.0 - t), mul(q[i + 1], t));
        }
    }
    q[0]
}

fn raised(mut p: Vec<P3>, deg: usize) -> Vec<P3> {
    while p.len() <= deg {
        let n = p.len() as f64;
        let mut q = vec![p[0]];
        q.extend((1..p.len()).map(|i| add(mul(p[i - 1], i as f64 / n), mul(p[i], 1.0 - i as f64 / n))));
        q.push(p[p.len() - 1]);
        p = q;
    }
    p
}

/// Knots over the breaks `br` with inner multiplicity `mult`.
pub(crate) fn knots(br: &[f64], deg: usize, mult: usize) -> Knots {
    let m: Vec<usize> = (0..br.len()).map(|i| if i == 0 || i + 1 == br.len() { deg + 1 } else { mult }).collect();
    Knots::from_mults(deg, br, &m)
}

/// Poles over those knots of a polynomial given span by span in Bezier form, whose continuity at
/// the inner breaks is deg - mult at least.
pub(crate) fn knit(br: &[f64], spans: &[Vec<P3>], kn: &Knots) -> Vec<P3> {
    let p = kn.deg;
    (0..kn.n())
        .map(|i| {
            // The span in the middle of the function's support.
            let (lo, hi) = (kn.k[i], kn.k[i + p + 1]);
            let m = 0.5 * (lo + hi);
            let s = br.windows(2).position(|w| m < w[1]).unwrap_or(br.len() - 2);
            let (a, b) = (br[s], br[s + 1]);
            blossom(&spans[s], &|j| (kn.k[i + 1 + j] - a) / (b - a))
        })
        .collect()
}

pub(crate) fn spline(kn: Knots, p: Vec<P3>) -> Curve {
    let pw = p.iter().map(|p| [p[0], p[1], p[2], 1.0]).collect();
    Curve::Nurbs(Shared::new(Nurbs { kn, pw, rational: false, periodic: false, spans: SpanCache::default() }))
}

pub(crate) fn surface(ku: Knots, kv: Knots, rows: Vec<Vec<P3>>) -> Surface {
    let pw = rows.iter().flatten().map(|p| [p[0], p[1], p[2], 1.0]).collect();
    Surface::Nurbs(Shared::new(NurbsS::new(ku, kv, pw, false, 1e-9)))
}

/// A motion in spans of degree 7: poles of the origin and of the frame's directions.
#[derive(Clone, Debug)]
pub(crate) struct Track {
    pub br: Vec<f64>,
    /// Per span: G, X, Y, Z.
    pub f: Vec<[Vec<P3>; 4]>,
}

impl Track {
    /// The motion along a planar curve (normal n of its plane): the origin on the curve, X its
    /// direction, Y = n x X, Z = n. `reach` is how far from the origin the outline goes.
    pub fn along(c: &Curve, t0: f64, t1: f64, n: P3, reach: f64) -> R<Track> {
        let dir = |t: f64| -> R<([P3; 5], [P3; 4])> {
            let g = taylor(c, t);
            let v: [P3; 4] = [0, 1, 2, 3].map(|k| mul(g[k + 1], (k + 1) as f64));
            let mut nn = [0.0; 4];
            for k in 0..4 {
                for i in 0..=k {
                    nn[k] += dot(v[i], v[k - i]);
                }
            }
            if !(nn[0] > 1e-12) {
                return Err("the path stops and turns in a point".into());
            }
            // The power series of (v . v)^(-1/2).
            let mut q = [nn[0].powf(-0.5), 0.0, 0.0, 0.0];
            for k in 1..4 {
                q[k] = (1..=k).map(|i| (-0.5 * i as f64 - (k - i) as f64) * nn[i] * q[k - i]).sum::<f64>() / (k as f64 * nn[0]);
            }
            let x = [0, 1, 2, 3].map(|k| (0..=k).fold([0.0; 3], |s, i| madd(s, v[i], q[k - i])));
            Ok((g, x))
        };
        let mut out = Track { br: vec![t0], f: Vec::new() };
        let start = if conic_parts(c).is_some() { ((t1 - t0) / 0.8).ceil().max(1.0) as usize } else { 2 };
        let mut todo: Vec<(f64, f64)> = (0..start).rev().map(|k| (t0 + (t1 - t0) * k as f64 / start as f64, if k + 1 == start { t1 } else { t0 + (t1 - t0) * (k + 1) as f64 / start as f64 })).collect();
        while let Some((a, b)) = todo.pop() {
            let h = b - a;
            let ((g0, x0), (g1, x1)) = (dir(a)?, dir(b)?);
            let g = hermite(&[g0[0], g0[1], g0[2], g0[3]], &[g1[0], g1[1], g1[2], g1[3]], h);
            let x = hermite(&x0, &x1, h);
            let mut off: f64 = 0.0;
            for k in 1..12 {
                let s = k as f64 / 12.0;
                // The curve's own polynomial, also beyond its ends.
                let [p, d, ..] = taylor(c, a + h * s);
                off = off.max(dist(bezier(&g, s), p) + reach * dist(bezier(&x, s), unit(d)));
            }
            if off > 0.5 * FIT {
                if out.f.len() + todo.len() > 400 || h < 1e-6 * (t1 - t0) {
                    return Err("the path bends too sharply".into());
                }
                let m = 0.5 * (a + b);
                todo.push((m, b));
                todo.push((a, m));
                continue;
            }
            let y = x.iter().map(|x| cross(n, *x)).collect();
            out.f.push([g, x, y, vec![n; 8]]);
            out.br.push(b);
        }
        Ok(out)
    }
    /// A screw: the turn by `ang` about the axis (o, z) from the direction e, rising by `rise`
    /// per radian.
    pub fn screw(o: P3, z: P3, e: P3, ang: f64, rise: f64, reach: f64) -> R<Track> {
        let n = arc_spans(reach, ang);
        if n > 20_000 {
            return Err("a screw of too many turns".into());
        }
        let y = cross(z, e);
        let round = |a: P3, b: P3| Piece { c: Curve::Circle { ax: Ax { o: [0.0; 3], z, x: a, y: b }, r: 1.0 }, t0: 0.0, t1: ang };
        let (xs, ys) = (spans(&round(e, y), n, 7), spans(&round(y, mul(e, -1.0)), n, 7));
        let h = ang / n as f64;
        let f = xs.into_iter().zip(ys).enumerate();
        let f = f.map(|(k, (x, y))| [(0..8).map(|i| madd(o, z, rise * h * (k as f64 + i as f64 / 7.0))).collect(), x, y, vec![z; 8]]).collect();
        Ok(Track { br: (0..=n).map(|k| if k == n { ang } else { h * k as f64 }).collect(), f })
    }
    fn poles_of(&self, q: P3, k: usize) -> Vec<P3> {
        let [g, x, y, z] = &self.f[k];
        (0..8).map(|j| madd(madd(madd(g[j], x[j], q[0]), y[j], q[1]), z[j], q[2])).collect()
    }
    pub fn knots(&self) -> Knots { knots(&self.br, 7, 4) }
    pub fn range(&self) -> (f64, f64) { (self.br[0], self.br[self.br.len() - 1]) }
    /// The way of the point with coordinates q in the frame.
    pub fn way(&self, q: P3) -> Piece {
        let kn = self.knots();
        let s: Vec<Vec<P3>> = (0..self.f.len()).map(|k| self.poles_of(q, k)).collect();
        let (t0, t1) = self.range();
        Piece { c: spline(kn.clone(), knit(&self.br, &s, &kn)), t0, t1 }
    }
    /// The wall of a piece given in the frame's coordinates: u its own parameter, v the track's.
    pub fn wall(&self, p: &Piece) -> Surface {
        let (n, deg) = needs(p);
        let us = spans(p, n, deg);
        let ub: Vec<f64> = (0..=n).map(|k| if k == n { p.t1 } else { p.t0 + (p.t1 - p.t0) * k as f64 / n as f64 }).collect();
        let ku = knots(&ub, deg, if deg == 7 { 4 } else { 1 });
        let kv = self.knots();
        let rows = knit(&ub, &us, &ku).into_iter().map(|q| {
            let s: Vec<Vec<P3>> = (0..self.f.len()).map(|k| self.poles_of(q, k)).collect();
            knit(&self.br, &s, &kv)
        });
        surface(ku.clone(), kv.clone(), rows.collect())
    }
}
