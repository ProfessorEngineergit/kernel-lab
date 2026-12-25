//! Splines through a motion given place by place: many points at once, which share their knots.

use super::seg::R;
use crate::geom::*;

const DEG: usize = 7;

/// The values at t of the functions that do not vanish there, and the first one's number.
pub(crate) fn basis(kn: &Knots, t: f64) -> (usize, Vec<f64>) {
    let p = kn.deg;
    let n = kn.n();
    // The span that holds t, the last one at the end.
    let s = kn.k.partition_point(|x| *x <= t).clamp(p + 1, n) - 1;
    let s = (p..=s).rev().find(|&s| kn.k[s + 1] > kn.k[s]).unwrap_or(p);
    let mut b = vec![0.0; p + 1];
    b[0] = 1.0;
    for d in 1..=p {
        let mut keep = 0.0;
        for r in 0..d {
            let (lo, hi) = (kn.k[s + 1 + r - d], kn.k[s + 1 + r]);
            let x = b[r] / (hi - lo);
            b[r] = keep + (hi - t) * x;
            keep = (t - lo) * x;
        }
        b[d] = keep;
    }
    (s - p, b)
}

pub(crate) fn value(kn: &Knots, p: &[P3], t: f64) -> P3 {
    let (i, b) = basis(kn, t);
    b.iter().enumerate().fold([0.0; 3], |s, (k, w)| madd(s, p[i + k], *w))
}

/// The spline over the knots with the given values at the means of each function's inner knots:
/// `at(t)` gives a value per curve. Poles per curve.
pub(crate) fn through(kn: &Knots, at: &mut dyn FnMut(f64) -> R<Vec<P3>>) -> R<Vec<Vec<P3>>> {
    let (p, n) = (kn.deg, kn.n());
    let ts: Vec<f64> = (0..n).map(|i| if i == 0 { kn.k[0] } else if i + 1 == n { kn.k[n] } else { kn.k[i + 1..=i + p].iter().sum::<f64>() / p as f64 }).collect();
    let mut b: Vec<Vec<P3>> = ts.iter().map(|&t| at(t)).collect::<R<_>>()?;
    let ends = (b[0].clone(), b[n - 1].clone());
    // Banded, and positive in all its minors: elimination without exchange is stable.
    let w = 2 * p + 1;
    let mut a = vec![vec![0.0; w]; n];
    for (i, &t) in ts.iter().enumerate() {
        let (f, v) = basis(kn, t);
        for (k, x) in v.iter().enumerate() {
            let c = f + k + p;
            if c >= i && c - i < w {
                a[i][c - i] = *x;
            }
        }
    }
    let m = b[0].len();
    for c in 0..n {
        if !(a[c][p].abs() > 1e-14) {
            return Err("the motion cannot be followed by a spline".into());
        }
        for r in c + 1..(c + p + 1).min(n) {
            let f = a[r][c + p - r] / a[c][p];
            if f == 0.0 {
                continue;
            }
            for k in c..(c + p + 1).min(n) {
                a[r][k + p - r] -= f * a[c][k + p - c];
            }
            for j in 0..m {
                b[r][j] = madd(b[r][j], b[c][j], -f);
            }
        }
    }
    let mut out = vec![vec![[0.0; 3]; n]; m];
    for c in (0..n).rev() {
        for j in 0..m {
            let mut s = b[c][j];
            for k in c + 1..(c + p + 1).min(n) {
                s = madd(s, out[j][k], -a[c][k + p - c]);
            }
            out[j][c] = mul(s, 1.0 / a[c][p]);
        }
    }
    // The ends to the last bit.
    for j in 0..m {
        (out[j][0], out[j][n - 1]) = (ends.0[j], ends.1[j]);
    }
    Ok(out)
}

/// A place where the motion is less smooth than elsewhere: how often it can be differentiated.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Joint {
    pub t: f64,
    pub smooth: usize,
}

/// Curves of degree 7 through a motion over [a, b], within `tol` of it: knots where the motion
/// says so, and as many more as it takes. Poles per curve.
pub(crate) fn fit(a: f64, b: f64, joints: &[Joint], tol: f64, at: &mut dyn FnMut(f64) -> R<Vec<P3>>) -> R<(Knots, Vec<Vec<P3>>)> {
    let e = 1e-9 * (b - a);
    let mut br: Vec<(f64, usize)> = vec![(a, DEG + 1)];
    let mut js: Vec<&Joint> = joints.iter().filter(|j| j.t > a + e && j.t < b - e).collect();
    js.sort_by(|x, y| x.t.total_cmp(&y.t));
    for j in js {
        let m = DEG - j.smooth.min(DEG - 1);
        let l = br.last_mut().unwrap();
        if j.t - l.0 > e { br.push((j.t, m)) } else { l.1 = l.1.max(m) }
    }
    br.push((b, DEG + 1));
    // The places the fit is held against, inside each span.
    const M: usize = 9;
    loop {
        let (t, m): (Vec<f64>, Vec<usize>) = br.iter().copied().unzip();
        let kn = Knots::from_mults(DEG, &t, &m);
        let p = through(&kn, at)?;
        let mut next = vec![br[0]];
        for w in br.windows(2) {
            let (x, h) = (w[0].0, w[1].0 - w[0].0);
            let mut off: f64 = 0.0;
            for k in 0..M {
                let t = x + h * (k as f64 + 0.5) / M as f64;
                let want = at(t)?;
                let (i, v) = basis(&kn, t);
                for (q, w) in p.iter().zip(&want) {
                    off = off.max(dist(*w, v.iter().enumerate().fold([0.0; 3], |s, (k, f)| madd(s, q[i + k], *f))));
                }
            }
            if !(off <= tol) {
                if !(h > 1e-5 * (b - a)) {
                    return Err("the motion bends too sharply for a spline".into());
                }
                next.push((x + 0.5 * h, 1));
            }
            next.push(w[1]);
        }
        if next.len() == br.len() {
            return Ok((kn, p));
        }
        if next.len() > 400 {
            return Err("the motion bends too sharply for a spline".into());
        }
        br = next;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn follows_a_helix_and_a_kink() {
        let f = |t: f64| [t.cos(), t.sin(), 0.3 * t + (t - 2.0).max(0.0).powi(2)];
        let j = [Joint { t: 2.0, smooth: 1 }];
        let (kn, p) = fit(0.0, 9.0, &j, 1e-9, &mut |t| Ok(vec![f(t), [t, 0.0, 0.0]])).unwrap();
        for k in 0..=1000 {
            let t = 9.0 * k as f64 / 1000.0;
            assert!(dist(value(&kn, &p[0], t), f(t)) < 2e-9);
            assert!((value(&kn, &p[1], t)[0] - t).abs() < 1e-12);
        }
        // A spline of this degree with spans h is off from a circle by (h / pi)^8 at best; halving
        // spans costs at most twice the spans that would do.
        let least = 9.0 / (std::f64::consts::PI * 1e-9f64.powf(1.0 / 8.0));
        assert!((kn.distinct().0.len() as f64) < 2.0 * least, "{:?}", kn.distinct());
        assert_eq!(value(&kn, &p[0], 0.0), f(0.0));
    }
}
