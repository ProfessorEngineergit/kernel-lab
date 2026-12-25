//! How the outlines of a loft are mixed on the way from one to the next: the weights of the
//! outlines (and of given directions at the two ends) at every height.

use super::fit::basis;
use super::loft::{polynomial, solve};
use super::seg::R;
use super::track::{knit, knots};
use crate::geom::*;

/// Up to this many outlines, one polynomial runs through them.
const ONE: usize = 9;

pub(crate) struct Blend {
    pub kv: Knots,
    /// Per pole along the way: the weights of the n values, then of the derivatives at the start
    /// and at the end.
    pub w: Vec<Vec<f64>>,
    /// Heights where the pieces of a spline meet.
    pub inner: Vec<f64>,
}

impl Blend {
    /// Through values at the heights v; `clamp`: the derivative there is given. A closed one has
    /// one height more than values, where it is back at the first. `one`: a single polynomial
    /// where the outlines are few.
    pub fn new(v: &[f64], clamp: [bool; 2], closed: bool, one: bool) -> R<Blend> {
        let n = if closed { v.len() - 1 } else { v.len() };
        let pick = |k: usize| -> Vec<f64> { (0..n + 2).map(|i| if i == k { 1.0 } else { 0.0 }).collect() };
        let free = !clamp[0] && !clamp[1] && !closed;
        if n == 2 && free {
            return Ok(Blend { kv: knots(&[v[0], v[1]], 1, 1), w: vec![pick(0), pick(1)], inner: Vec::new() });
        }
        if free && (n == 3 || (one && n <= ONE)) {
            let mut w: Vec<Vec<f64>> = polynomial(v).into_iter().map(|mut r| { r.extend([0.0, 0.0]); r }).collect();
            (w[0], w[n - 1]) = (pick(0), pick(n - 1));
            return Ok(Blend { kv: knots(&[v[0], v[n - 1]], n - 1, 1), w, inner: Vec::new() });
        }
        let m = slopes(v, n, clamp, closed);
        let kv = knots(v, 3, 1);
        // The Bezier poles of each span, then the spline's, one input at a time.
        let mut w = vec![vec![0.0; n + 2]; kv.n()];
        for i in 0..n + 2 {
            let one = |x: f64| [x, 0.0, 0.0];
            let at = |k: usize| if k % n == i && i < n && (closed || k < n) { 1.0 } else { 0.0 };
            let spans: Vec<Vec<P3>> = (0..v.len() - 1)
                .map(|k| {
                    let h = (v[k + 1] - v[k]) / 3.0;
                    let (p, q) = (at(k), at(k + 1));
                    vec![one(p), one(p + h * m[k % n][i]), one(q - h * m[(k + 1) % n][i]), one(q)]
                })
                .collect();
            for (l, p) in knit(v, &spans, &kv).iter().enumerate() {
                w[l][i] = p[0];
            }
        }
        let last = w.len() - 1;
        (w[0], w[last]) = (pick(0), pick(if closed { 0 } else { n - 1 }));
        Ok(Blend { kv, w, inner: v[1..v.len() - 1].to_vec() })
    }

    /// The weights at the height t.
    pub fn at(&self, t: f64) -> Vec<f64> {
        let (i, b) = basis(&self.kv, t);
        let mut out = vec![0.0; self.w[0].len()];
        for (k, x) in b.iter().enumerate() {
            for (o, w) in out.iter_mut().zip(&self.w[i + k]) {
                *o += x * w;
            }
        }
        out
    }
}

/// The slopes at the values of the twice differentiable cubic spline through them, as weights of
/// the values and the two given derivatives. An end that is not given goes on in the polynomial
/// next to it.
fn slopes(v: &[f64], n: usize, clamp: [bool; 2], closed: bool) -> Vec<Vec<f64>> {
    let h: Vec<f64> = v.windows(2).map(|w| w[1] - w[0]).collect();
    let mut a = vec![vec![0.0; n]; n];
    let mut b = vec![vec![0.0; n + 2]; n];
    let inner = if closed { 0..n } else { 1..n - 1 };
    for i in inner {
        let (l, r) = ((i + n - 1) % n, (i + 1) % n);
        let (hl, hr) = (h[(i + h.len() - 1) % h.len()], h[i]);
        a[i][l] += 1.0 / hl;
        a[i][i] += 2.0 / hl + 2.0 / hr;
        a[i][r] += 1.0 / hr;
        let (p, q) = (3.0 / (hl * hl), 3.0 / (hr * hr));
        b[i][l] -= p;
        b[i][i] += p - q;
        b[i][r] += q;
    }
    if closed {
        return solve(a, b);
    }
    for (row, i, e) in [(0, 1, 0), (n - 1, n.max(2) - 2, 1)] {
        if clamp[e] {
            a[row][row] = 1.0;
            b[row][n + e] = 1.0;
        } else if n == 2 {
            // One given derivative: a parabola, the mean of whose slopes is the chord's.
            (a[row][0], a[row][1]) = (1.0, 1.0);
            (b[row][0], b[row][1]) = (-2.0 / h[0], 2.0 / h[0]);
        } else {
            let (p, q) = (h[i - 1], h[i]);
            (a[row][i - 1], a[row][i], a[row][i + 1]) = (1.0 / (p * p), 1.0 / (p * p) - 1.0 / (q * q), -1.0 / (q * q));
            let (p3, q3) = (2.0 / (p * p * p), 2.0 / (q * q * q));
            (b[row][i - 1], b[row][i], b[row][i + 1]) = (-p3, p3 + q3, -q3);
        }
    }
    solve(a, b)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The derivative of the mix by central differences.
    fn slope(b: &Blend, y: &[f64], t: f64) -> f64 {
        let f = |t: f64| b.at(t).iter().zip(y).map(|(a, b)| a * b).sum::<f64>();
        (f(t + 1e-5) - f(t - 1e-5)) / 2e-5
    }

    #[test]
    fn values_and_given_slopes() {
        let v = [0.0, 1.0, 2.5, 3.0, 5.0];
        let y = [1.0, 2.0, -1.0, 0.0, 4.0, 3.0, -2.0];
        for clamp in [[true, true], [true, false], [false, true], [false, false]] {
            for n in 2..=5 {
                let b = Blend::new(&v[..n], clamp, false, false).unwrap();
                let mut d = y[..n].to_vec();
                d.extend([3.0, -2.0]);
                for k in 0..n {
                    assert!((b.at(v[k]).iter().zip(&d).map(|(a, b)| a * b).sum::<f64>() - y[k]).abs() < 1e-12);
                }
                if clamp[0] { assert!((slope(&b, &d, 2e-5) - 3.0).abs() < 1e-2) }
                if clamp[1] { assert!((slope(&b, &d, v[n - 1] - 2e-5) + 2.0).abs() < 1e-2) }
                for &t in &b.inner {
                    assert!((slope(&b, &d, t - 2e-5) - slope(&b, &d, t + 2e-5)).abs() < 1e-2);
                }
            }
        }
        let b = Blend::new(&v, [false; 2], true, false).unwrap();
        let d = [1.0, 2.0, -1.0, 0.0, 0.0, 0.0];
        assert!((slope(&b, &d, 2e-5) - slope(&b, &d, 5.0 - 2e-5)).abs() < 1e-2);
    }
}
