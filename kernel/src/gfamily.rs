//! Section of a torus face with a plane, cylinder, cone, sphere or torus, by the torus's family of
//! meridian circles (DESIGN.md, "Exact section by curve families").
//!
//! On the meridian at angle u the torus point is P(u, v) = o + (R + r cos v) e(u) + r sin v z.
//! Put into the other surface's polynomial equation (degree 1, 2 or 4 in the point), that gives a
//! trigonometric polynomial h_u(v) of the same degree, exact from 16 samples. Its real roots are
//! the section's points on that meridian. They are found by turning h_u into an ordinary
//! polynomial in t = tan((v - v0) / 2), with v0 + pi where |h_u| is largest (so no root sits at
//! t = infinity), whose real roots are isolated between those of its derivatives.
//!
//! Roots keep their cyclic order while u changes, until two meet where a meridian touches the
//! other surface (a turning point): there the root count changes by two and the two branches
//! join. Turning points are found by bisection on the root count. A critical value of h_u near
//! zero where the count does not change (a meridian nearly touching the other surface, or a
//! small loop between samples) is looked at closely and refused if it cannot be separated.

use crate::geom::*;
use crate::gxsect::{dbg, implicit, on_nappe, Comp};
use std::f64::consts::{PI, TAU};

/// The polynomial equation of b at p (zero on b; a cone's holds on both nappes).
fn poly_eq(b: &Surface, p: P3) -> Option<f64> {
    Some(match b {
        Surface::Plane(a) => dot(sub(p, a.o), a.z),
        Surface::Cyl(a, r) => {
            let q = sub(p, a.o);
            let h = dot(q, a.z);
            dot(q, q) - h * h - r * r
        }
        Surface::Cone(a, r, al) => {
            let q = sub(p, a.o);
            let h = dot(q, a.z);
            let k = r + h * al.tan();
            dot(q, q) - h * h - k * k
        }
        Surface::Sphere(a, r) => {
            let q = sub(p, a.o);
            dot(q, q) - r * r
        }
        Surface::Torus(a, rr, r) => {
            let q = sub(p, a.o);
            let h = dot(q, a.z);
            let qq = dot(q, q);
            let s = qq + rr * rr - r * r;
            s * s - 4.0 * rr * rr * (qq - h * h)
        }
        _ => return None,
    })
}

/// h(v) = c[0] + sum over k of c[2k-1] cos kv + c[2k] sin kv, k = 1..=4.
#[derive(Clone, Copy)]
struct Trig([f64; 9]);

/// cos kv and sin kv for k = 0..=4 at v = 2 pi i / 16.
fn table() -> &'static [[(f64, f64); 16]; 5] {
    static T: std::sync::OnceLock<[[(f64, f64); 16]; 5]> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let mut t = [[(0.0, 0.0); 16]; 5];
        for (k, row) in t.iter_mut().enumerate() {
            for (i, x) in row.iter_mut().enumerate() {
                let (sn, cs) = (TAU * (k * i) as f64 / 16.0).sin_cos();
                *x = (cs, sn);
            }
        }
        t
    })
}

/// (cos kv, sin kv) for k = 1..=4 from one sine and cosine.
fn harmonics(v: f64) -> [(f64, f64); 4] {
    let (s1, c1) = v.sin_cos();
    let mut h = [(c1, s1); 4];
    for k in 1..4 {
        let (c, s) = h[k - 1];
        h[k] = (c * c1 - s * s1, s * c1 + c * s1);
    }
    h
}

impl Trig {
    fn eval(&self, v: f64) -> f64 {
        self.with(&harmonics(v))
    }
    /// The value where the harmonics are `h`.
    fn with(&self, h: &[(f64, f64); 4]) -> f64 {
        let c = &self.0;
        let mut s = c[0];
        for k in 1..=4 {
            s += c[2 * k - 1] * h[k - 1].0 + c[2 * k] * h[k - 1].1;
        }
        s
    }
    /// Values at v = 2 pi i / 16.
    fn samples(&self) -> [f64; 16] {
        let t = table();
        let c = &self.0;
        let mut out = [c[0]; 16];
        for (i, o) in out.iter_mut().enumerate() {
            for k in 1..=4 {
                *o += c[2 * k - 1] * t[k][i].0 + c[2 * k] * t[k][i].1;
            }
        }
        out
    }
    fn deriv(&self) -> Trig {
        let c = &self.0;
        let mut d = [0.0; 9];
        for k in 1..=4 {
            let kf = k as f64;
            d[2 * k - 1] = kf * c[2 * k];
            d[2 * k] = -kf * c[2 * k - 1];
        }
        Trig(d)
    }
    /// h(v0 + w) as a trigonometric polynomial in w.
    fn shifted(&self, v0: f64) -> Trig {
        let c = &self.0;
        let mut d = [0.0; 9];
        d[0] = c[0];
        let hv = harmonics(v0);
        for k in 1..=4 {
            let (cs, sn) = hv[k - 1];
            let (a, b) = (c[2 * k - 1], c[2 * k]);
            d[2 * k - 1] = a * cs + b * sn;
            d[2 * k] = -a * sn + b * cs;
        }
        Trig(d)
    }
    fn degree(&self) -> usize {
        let c = &self.0;
        let m = c.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        for k in (1..=4).rev() {
            if c[2 * k - 1].abs().max(c[2 * k].abs()) > 1e-14 * m {
                return k;
            }
        }
        0
    }
    /// The real roots in [0, 2 pi), sorted; None where h vanishes identically. `vals`: h at
    /// v = 2 pi i / 16.
    fn roots(&self, scale: f64, vals: &[f64; 16]) -> Option<Vec<f64>> {
        let d = self.degree();
        if d == 0 {
            return if self.0[0].abs() <= 1e-14 * scale { None } else { Some(Vec::new()) };
        }
        // v0 + pi where |h| is largest among the samples.
        let mut best = (0.0, -1.0);
        for (i, x) in vals.iter().enumerate() {
            if x.abs() > best.1 {
                best = (TAU * i as f64 / 16.0, x.abs());
            }
        }
        let v0 = best.0 - PI;
        let s = self.shifted(v0);
        let p = to_poly(&s, d);
        let mut out: Vec<f64> = real_roots(&p[..=2 * d])
            .into_iter()
            .map(|t| (v0 + 2.0 * t.atan()).rem_euclid(TAU))
            .collect();
        out.sort_by(|a, b| a.partial_cmp(b).unwrap());
        Some(out)
    }
}

/// The polynomials (1 + t^2)^d (k = 0) and the real and imaginary parts of
/// (1 + i t)^(2k) (1 + t^2)^(d - k) (k = 1..=d), for d = 1..=4: [d][k] = (re, im), ascending.
fn basis() -> &'static [[([f64; 9], [f64; 9]); 5]; 5] {
    static B: std::sync::OnceLock<[[([f64; 9], [f64; 9]); 5]; 5]> = std::sync::OnceLock::new();
    B.get_or_init(|| {
        type C = (f64, f64);
        let mulc = |a: &[C], b: &[C]| -> Vec<C> {
            let mut r = vec![(0.0, 0.0); a.len() + b.len() - 1];
            for (i, x) in a.iter().enumerate() {
                for (j, y) in b.iter().enumerate() {
                    r[i + j].0 += x.0 * y.0 - x.1 * y.1;
                    r[i + j].1 += x.0 * y.1 + x.1 * y.0;
                }
            }
            r
        };
        let pow = |base: &[C], e: usize| -> Vec<C> {
            let mut r: Vec<C> = vec![(1.0, 0.0)];
            for _ in 0..e {
                r = mulc(&r, base);
            }
            r
        };
        let one_it: [C; 2] = [(1.0, 0.0), (0.0, 1.0)];
        let one_tt: [C; 3] = [(1.0, 0.0), (0.0, 0.0), (1.0, 0.0)];
        let mut out = [[([0.0; 9], [0.0; 9]); 5]; 5];
        for d in 1..=4 {
            for k in 0..=d {
                let q = mulc(&pow(&one_it, 2 * k), &pow(&one_tt, d - k));
                for (i, x) in q.iter().enumerate() {
                    out[d][k].0[i] = x.0;
                    out[d][k].1[i] = x.1;
                }
            }
        }
        out
    })
}

/// (1 + t^2)^d h(2 atan t) as a polynomial in t (coefficients by ascending power), from
/// cos kw + i sin kw = (1 + i t)^(2k) / (1 + t^2)^k.
fn to_poly(h: &Trig, d: usize) -> [f64; 9] {
    let b = &basis()[d];
    let c = &h.0;
    let mut out = [0.0; 9];
    for i in 0..=2 * d {
        // Re[(a - i b) z] = a Re z + b Im z
        let mut x = c[0] * b[0].0[i];
        for k in 1..=d {
            x += c[2 * k - 1] * b[k].0[i] + c[2 * k] * b[k].1[i];
        }
        out[i] = x;
    }
    out
}

fn peval(p: &[f64], t: f64) -> f64 {
    p.iter().rev().fold(0.0, |s, &c| s * t + c)
}

/// Real roots of a polynomial (ascending coefficients, at most degree 8), sorted: each lies
/// alone in an interval between consecutive roots of the derivative, where the polynomial is
/// monotone; found there by safeguarded Newton steps.
fn real_roots(p: &[f64]) -> Vec<f64> {
    let mut out = [0.0; 8];
    let n = roots_into(p, &mut out, 4e-16);
    out[..n].to_vec()
}

fn roots_into(p: &[f64], out: &mut [f64; 8], tol: f64) -> usize {
    let mut n = p.len() - 1;
    let m = p.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    while n > 0 && p[n].abs() <= 1e-15 * m {
        n -= 1;
    }
    let p = &p[..=n];
    if n == 0 {
        return 0;
    }
    if n == 1 {
        out[0] = -p[0] / p[1];
        return 1;
    }
    let mut dp = [0.0; 8];
    for i in 1..=n {
        dp[i - 1] = i as f64 * p[i];
    }
    let dp = &dp[..n];
    let bound = 1.0 + p[..n].iter().fold(0.0f64, |m, x| m.max((x / p[n]).abs()));
    let mut cr = [0.0; 8];
    // The derivative's roots only bracket: a coarser tolerance.
    let nc = roots_into(dp, &mut cr, 1e-11);
    let mut xs = [0.0; 10];
    let mut nx = 0;
    xs[nx] = -bound;
    nx += 1;
    for &c in &cr[..nc] {
        if c > -bound && c < bound {
            xs[nx] = c;
            nx += 1;
        }
    }
    xs[nx] = bound;
    nx += 1;
    let mut k = 0;
    for w in xs[..nx].windows(2) {
        let (mut a, mut b) = (w[0], w[1]);
        let (fa, fb) = (peval(p, a), peval(p, b));
        if fa == 0.0 {
            if k == 0 || out[k - 1] != a {
                out[k] = a;
                k += 1;
            }
            continue;
        }
        if (fa > 0.0) == (fb > 0.0) {
            continue;
        }
        let sa = fa > 0.0;
        // Start from the secant point; Newton inside the bracket, else bisection.
        let mut x = a + (b - a) * fa / (fa - fb);
        if !(x > a && x < b) {
            x = 0.5 * (a + b);
        }
        for _ in 0..100 {
            let f = peval(p, x);
            if f == 0.0 {
                break;
            }
            if (f > 0.0) == sa { a = x } else { b = x }
            let d = peval(dp, x);
            let mut nx = if d != 0.0 { x - f / d } else { f64::NAN };
            if !(nx > a && nx < b) {
                nx = 0.5 * (a + b);
            }
            let done = (nx - x).abs() <= tol * (1.0 + x.abs()) || b - a <= tol * (1.0 + a.abs());
            x = nx;
            if done {
                break;
            }
        }
        out[k] = x;
        k += 1;
    }
    k
}

fn cdist(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(TAU);
    d.min(TAU - d)
}

/// The roots on one meridian and how close it comes to touching.
#[derive(Clone)]
struct At {
    u: f64,
    vs: Vec<f64>,
    /// Smallest |critical value| of h_u over the largest |h_u|.
    q: f64,
}

struct Track {
    pts: Vec<(f64, f64)>,
    /// What each end (0: first point, 1: last) joins: another track's end.
    link: [Option<(usize, usize)>; 2],
}

struct Fam<'a> {
    ta: &'a Surface,
    rb: &'a Surface,
    ax: Ax,
    rr: f64,
    r: f64,
    hmax: f64,
    tracks: Vec<Track>,
    /// Track of each root of the last meridian, in its sorted order.
    active: Vec<usize>,
    evals: usize,
}

impl<'a> Fam<'a> {
    fn point(&self, u: f64, v: f64) -> P3 {
        let (s, c) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        let e = add(mul(self.ax.x, c), mul(self.ax.y, s));
        add(add(self.ax.o, mul(e, self.rr + self.r * cv)), mul(self.ax.z, self.r * sv))
    }

    fn trig(&self, u: f64) -> Option<(Trig, f64, [f64; 16])> {
        let t = table();
        let (s, c) = u.sin_cos();
        let e = add(mul(self.ax.x, c), mul(self.ax.y, s));
        let mut k9 = [0.0; 9];
        let mut hs = 0.0f64;
        let mut gs = [0.0; 16];
        for i in 0..16 {
            let (cv, sv) = t[1][i];
            let p = add(add(self.ax.o, mul(e, self.rr + self.r * cv)), mul(self.ax.z, self.r * sv));
            let g = poly_eq(self.rb, p)?;
            gs[i] = g;
            hs = hs.max(g.abs());
            k9[0] += g / 16.0;
            for k in 1..=4 {
                k9[2 * k - 1] += g * t[k][i].0 / 8.0;
                k9[2 * k] += g * t[k][i].1 / 8.0;
            }
        }
        Some((Trig(k9), hs, gs))
    }

    fn at(&mut self, u: f64) -> Option<At> {
        self.at_q(u, false)
    }

    /// How far from u, either way, no meridian can touch the other surface (h = dh/dv = 0). At
    /// distance d, at the same v, |h| is at least |h(u)| - |h_u(u)| d - muu d^2/2, and |h_v| at
    /// least |h_v(u)| - |h_uv(u)| d - muuv d^2/2: one of them stays above zero up to the larger of
    /// the two roots. The least such d over v, from below: cells of v halved until Taylor bounds
    /// are within a fifth of the least value met. 0 within `least`.
    fn clear_of_turns(&self, u: f64, rt: &Rates, least: f64) -> Option<f64> {
        let (h, g) = rt.meridian(u);
        let (hv, gv) = (h.deriv(), g.deriv());
        let hvv = hv.deriv();
        // Bounds along v on the second and third derivative of h and on the second of h_u.
        let (mut m2, mut m3, mut n2) = (0.0, 0.0, 0.0);
        for k in 1..=4 {
            let (a, b, kf) = (h.0[2 * k - 1].hypot(h.0[2 * k]), g.0[2 * k - 1].hypot(g.0[2 * k]), k as f64);
            m2 += kf * kf * a;
            m3 += kf * kf * kf * a;
            n2 += kf * kf * b;
        }
        // The least d > 0 with a - b d - m d^2/2 = 0.
        let root = |a: f64, b: f64, m: f64| if a <= 0.0 { 0.0 } else { 2.0 * a / (b + (b * b + 2.0 * m * a).sqrt()).max(1e-300) };
        // The value at the centre of a cell of half width w, and a bound over the cell.
        let bounds = |x: [f64; 5], w: f64| -> (f64, f64) {
            let [a, b, c, e, f] = x.map(f64::abs);
            let at = root(a - rt.eps, e, rt.muu).max(root(b, f, rt.muuv));
            let lo = root(a - rt.eps - b * w - 0.5 * m2 * w * w, e + f * w + 0.5 * n2 * w * w, rt.muu)
                .max(root(b - c * w - 0.5 * m3 * w * w, f + n2 * w, rt.muuv));
            (at, lo)
        };
        let s = [h.samples(), hv.samples(), hvv.samples(), g.samples(), gv.samples()];
        let mut up = f64::INFINITY;
        let mut cells: Vec<(f64, f64, f64)> = Vec::with_capacity(32);
        for i in 0..16 {
            let w = PI / 16.0;
            let (x, lo) = bounds([s[0][i], s[1][i], s[2][i], s[3][i], s[4][i]], w);
            up = up.min(x);
            cells.push((TAU * i as f64 / 16.0, w, lo));
        }
        // The least bound of the cells already settled.
        let mut low = f64::INFINITY;
        while let Some((v, w, lo)) = cells.pop() {
            if up <= least {
                return Some(0.0);
            }
            if lo >= 0.8 * up {
                low = low.min(lo);
                continue;
            }
            let w = 0.5 * w;
            for v in [v - w, v + w] {
                let q = harmonics(v);
                let (x, lo) = bounds([h.with(&q), hv.with(&q), hvv.with(&q), g.with(&q), gv.with(&q)], w);
                up = up.min(x);
                cells.push((v, w, lo));
            }
        }
        Some(low)
    }

    /// The roots on the meridian at u; with `want_q`, also how near it comes to touching.
    fn at_q(&mut self, u: f64, want_q: bool) -> Option<At> {
        self.evals += 1;
        if self.evals > 200_000 {
            return dbg("a meridian family too long to sample");
        }
        let (h, hs, gs) = self.trig(u)?;
        let Some(mut vs) = h.roots(hs, &gs) else { return dbg("a meridian on the other surface") };
        // Polish each root on the surface's own equation (direct evaluation).
        let dh = h.deriv();
        for v in vs.iter_mut() {
            for _ in 0..2 {
                let g = poly_eq(self.rb, self.point(u, *v))?;
                let d = dh.eval(*v);
                if d == 0.0 {
                    break;
                }
                let step = g / d;
                if step.abs() < 1e-6 {
                    *v = (*v - step).rem_euclid(TAU);
                }
            }
        }
        vs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let q = if want_q {
            let crit = dh.roots(hs, &dh.samples()).unwrap_or_default();
            crit.iter().map(|&v| h.eval(v).abs()).fold(f64::INFINITY, f64::min) / hs.max(1e-300)
        } else {
            f64::NAN
        };
        Some(At { u, vs, q })
    }

    /// Rotation s matching a.vs[j] to b.vs[(j + s) % m], and its largest angular move.
    fn rotation(a: &[f64], b: &[f64]) -> (usize, f64) {
        let m = a.len();
        let mut best = (0, f64::INFINITY);
        for s in 0..m {
            let d = (0..m).map(|j| cdist(a[j], b[(j + s) % m])).fold(0.0, f64::max);
            if d < best.1 {
                best = (s, d);
            }
        }
        best
    }

    /// The rotations s (a[j] to b[(j + s) % m]) that keep the cyclic order when each root
    /// moves the short way round, with their total moves, least first.
    fn orderly(a: &[f64], b: &[f64]) -> Vec<(f64, usize)> {
        let m = a.len();
        let mut out = Vec::new();
        for s in 0..m {
            let d: Vec<f64> = (0..m).map(|j| (b[(j + s) % m] - a[j] + PI).rem_euclid(TAU) - PI).collect();
            let ok = m == 1
                || (0..m).all(|j| {
                    let k = (j + 1) % m;
                    let g = (a[k] - a[j]).rem_euclid(TAU) + d[k] - d[j];
                    g > 0.0 && g < TAU
                });
            if ok {
                out.push((d.iter().map(|x| x.abs()).sum::<f64>(), s));
            }
        }
        out.sort_by(|x, y| x.partial_cmp(y).unwrap());
        out
    }

    fn min_gap(vs: &[f64]) -> f64 {
        let m = vs.len();
        if m < 2 {
            return TAU;
        }
        (0..m).map(|j| cdist(vs[j], vs[(j + 1) % m])).fold(f64::INFINITY, f64::min)
    }

    fn step(&mut self, a: &At, b: &At, depth: u32) -> Option<()> {
        let (ma, mb) = (a.vs.len(), b.vs.len());
        if ma == mb {
            if ma == 0 {
                return Some(());
            }
            // Roots keep their cyclic order: a rotation pairing a's roots with b's is possible
            // only if moving each the short way keeps every gap between neighbours open.
            // Of those, the least move, unless another comes close.
            let valid = Self::orderly(&a.vs, &b.vs);
            let ambiguous = valid.is_empty() || (valid.len() > 1 && valid[1].0 < 2.0 * valid[0].0);
            let s = valid.first().map_or(0, |x| x.1);
            let far = (0..ma).any(|j| dist(self.point(a.u, a.vs[j]), self.point(b.u, b.vs[(j + s) % ma])) > self.hmax);
            if (ambiguous || far) && depth < 48 && b.u - a.u > 1e-13 * (1.0 + a.u.abs()) {
                let mid = self.at(0.5 * (a.u + b.u))?;
                self.step(a, &mid, depth + 1)?;
                return self.step(&mid, b, depth + 1);
            }
            if ambiguous {
                if std::env::var_os("BZK_DEBUG").is_some() {
                    eprintln!("family: u {}..{} a {:?} (q {:e}) b {:?} (q {:e}) valid {valid:?}", a.u, b.u, a.vs, a.q, b.vs, b.q);
                }
                return dbg("meridian roots too close to follow");
            }
            let mut next = vec![0; ma];
            for j in 0..ma {
                let t = self.active[j];
                let k = (j + s) % ma;
                self.tracks[t].pts.push((b.u, b.vs[k]));
                next[k] = t;
            }
            self.active = next;
            return Some(());
        }
        // The count changes: the first change from a's count, by bisection.
        let (mut x0, mut x1) = (a.u, b.u);
        let mut a0 = a.clone();
        let mut a1 = b.clone();
        while x1 - x0 > 1e-14 * (1.0 + x0.abs()) {
            let m = 0.5 * (x0 + x1);
            if m <= x0 || m >= x1 {
                break;
            }
            let am = self.at(m)?;
            if am.vs.len() == ma {
                x0 = m;
                a0 = am;
            } else {
                x1 = m;
                a1 = am;
            }
        }
        self.step(a, &a0, depth + 1)?;
        self.turn(&a0, &a1)?;
        self.step(&a1, b, depth + 1)
    }

    /// Pairs of roots meet (or appear) between a0 and a1, a hair apart in u: one pair, or
    /// several at once where torus and surface share a plane of symmetry.
    fn turn(&mut self, a0: &At, a1: &At) -> Option<()> {
        let (m0, m1) = (a0.vs.len(), a1.vs.len());
        if m0.abs_diff(m1) % 2 != 0 || m0 == m1 || (m0.abs_diff(m1) > 2 && !many_turns_on()) {
            return dbg("a meridian count changing by more than two");
        }
        let (more, fewer, merging) = if m0 > m1 { (a0, a1, true) } else { (a1, a0, false) };
        let m = more.vs.len();
        let np = (m - fewer.vs.len()) / 2;
        // The pairs that meet: the closest neighbours, well apart from every other gap.
        let mut gaps: Vec<(f64, usize)> = (0..m).map(|j| (cdist(more.vs[j], more.vs[(j + 1) % m]), j)).collect();
        gaps.sort_by(|a, b| a.partial_cmp(b).unwrap());
        if gaps[np - 1].0 > 1e-3 || (m > 2 && gaps[np].0 < 100.0 * gaps[np - 1].0) {
            if std::env::var_os("BZK_DEBUG").is_some() {
                eprintln!("family turn: u {} {:?} -> u {} {:?}", a0.u, a0.vs, a1.u, a1.vs);
            }
            return dbg("a turning point between close branches");
        }
        let pairs: Vec<(usize, usize)> = gaps[..np].iter().map(|g| (g.1, (g.1 + 1) % m)).collect();
        let mut paired = vec![false; m];
        for &(j, k) in &pairs {
            if paired[j] || paired[k] {
                return dbg("more than two branches meeting at a turning point");
            }
            paired[j] = true;
            paired[k] = true;
        }
        let rest: Vec<usize> = (0..m).filter(|&i| !paired[i]).collect();
        let rv: Vec<f64> = rest.iter().map(|&i| more.vs[i]).collect();
        let (s, mv) = if rv.is_empty() { (0, 0.0) } else { Self::rotation(&rv, &fewer.vs) };
        if mv > 1e-4 {
            return dbg("branches move across a turning point");
        }
        let um = 0.5 * (a0.u + a1.u);
        // Midway the short way round (with two roots both ways are neighbours).
        let mid = |j: usize, k: usize| {
            let d = (more.vs[k] - more.vs[j] + PI).rem_euclid(TAU) - PI;
            (more.vs[j] + 0.5 * d).rem_euclid(TAU)
        };
        let nf = fewer.vs.len();
        if merging {
            // Active tracks are in a0's order (= more).
            for &(j, k) in &pairs {
                let vm = mid(j, k);
                let (tj, tk) = (self.active[j], self.active[k]);
                self.tracks[tj].pts.push((um, vm));
                self.tracks[tk].pts.push((um, vm));
                self.tracks[tj].link[1] = Some((tk, 1));
                self.tracks[tk].link[1] = Some((tj, 1));
            }
            let mut next = vec![0; nf];
            for (i, &r) in rest.iter().enumerate() {
                let t = self.active[r];
                let q = (i + s) % nf;
                self.tracks[t].pts.push((a1.u, fewer.vs[q]));
                next[q] = t;
            }
            self.active = next;
        } else {
            // Active tracks are in a0's order (= fewer); each new pair starts at the turn.
            let mut next = vec![usize::MAX; m];
            for (i, &r) in rest.iter().enumerate() {
                let q = (i + s) % nf;
                let t = self.active[q];
                self.tracks[t].pts.push((a1.u, more.vs[r]));
                next[r] = t;
            }
            for &(j, k) in &pairs {
                let vm = mid(j, k);
                let tj = self.tracks.len();
                let tk = tj + 1;
                self.tracks.push(Track { pts: vec![(um, vm), (a1.u, more.vs[j])], link: [Some((tk, 0)), None] });
                self.tracks.push(Track { pts: vec![(um, vm), (a1.u, more.vs[k])], link: [Some((tj, 0)), None] });
                next[j] = tj;
                next[k] = tk;
            }
            self.active = next;
        }
        Some(())
    }
}

fn turn_cover_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_TURN_COVER").is_none())
}

fn many_turns_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_MANY_TURNS").is_none())
}

fn clear_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_TORUS_CLEAR").is_none())
}

/// Bounds over the whole torus on |h_u|, |h_v|, |h_uu| and |h_uuv| of h(u, v) = poly_eq(rb, P(u, v)),
/// the rounding error of h, and its coefficients: h = sum over j, k = -4..=4 of c e^(i(ju + kv)),
/// kept as c[k][j + 4] for k >= 0 (the others are their conjugates).
#[derive(Clone)]
struct Rates {
    lu: f64,
    lv: f64,
    muu: f64,
    muuv: f64,
    eps: f64,
    c: [[(f64, f64); 9]; 5],
}

impl Rates {
    /// h(u, .) and h_u(u, .).
    fn meridian(&self, u: f64) -> (Trig, Trig) {
        let e = harmonics(u);
        let (mut h, mut g) = ([0.0; 9], [0.0; 9]);
        for k in 0..5 {
            let (mut re, mut im, mut dre, mut dim) = (self.c[k][4].0, self.c[k][4].1, 0.0, 0.0);
            for j in 1..=4 {
                let ((cs, sn), jf) = (e[j - 1], j as f64);
                // c_j e^(iju) and c_-j e^(-iju); their u derivatives are ij and -ij times them.
                let (p, q) = (self.c[k][4 + j], self.c[k][4 - j]);
                let (pr, pi) = (p.0 * cs - p.1 * sn, p.0 * sn + p.1 * cs);
                let (qr, qi) = (q.0 * cs + q.1 * sn, q.1 * cs - q.0 * sn);
                re += pr + qr;
                im += pi + qi;
                dre += jf * (qi - pi);
                dim += jf * (pr - qr);
            }
            if k == 0 {
                h[0] = re;
                g[0] = dre;
            } else {
                h[2 * k - 1] = 2.0 * re;
                h[2 * k] = -2.0 * im;
                g[2 * k - 1] = 2.0 * dre;
                g[2 * k] = -2.0 * dim;
            }
        }
        (Trig(h), Trig(g))
    }
}

/// h is a trigonometric polynomial of degree at most 4 in u and in v, exact from 16 x 16 samples;
/// its coefficients bound its derivatives.
fn torus_rates(ax: &Ax, rr: f64, r: f64, rb: &Surface) -> Option<Rates> {
    // cos and sin of 2 pi m / 16.
    let tw: [(f64, f64); 16] = std::array::from_fn(|m| {
        let a = TAU * m as f64 / 16.0;
        (a.cos(), a.sin())
    });
    let pt = |e: P3, cv: f64, sv: f64| -> P3 { add(add(ax.o, mul(e, rr + r * cv)), mul(ax.z, r * sv)) };
    let eu = |c: f64, s: f64| add(mul(ax.x, c), mul(ax.y, s));
    // Complex coefficients c[j][k], j, k = -4..=4 (index +4), by a 16 x 16 DFT.
    let n = 16usize;
    let mut g = [[0.0f64; 16]; 16];
    for a in 0..n {
        let e = eu(tw[a].0, tw[a].1);
        for b in 0..n {
            match poly_eq(rb, pt(e, tw[b].0, tw[b].1)) {
                Some(x) => g[a][b] = x,
                None => return None,
            }
        }
    }
    // e^{-i k x_m} with k = kk (signed), x_m = 2 pi m / 16: index (-k m) mod 16.
    let w = |k: i64, m: usize| -> (f64, f64) { tw[(-k * m as i64).rem_euclid(16) as usize] };
    // Along v first: row[a][k] = sum_b g[a][b] e^{-i k v_b} / n.
    let mut row = [[(0.0f64, 0.0f64); 9]; 16];
    for a in 0..n {
        for k in 0..9 {
            let kk = k as i64 - 4;
            let (mut re, mut im) = (0.0, 0.0);
            for b in 0..n {
                let (c, s) = w(kk, b);
                re += g[a][b] * c;
                im += g[a][b] * s;
            }
            row[a][k] = (re / n as f64, im / n as f64);
        }
    }
    let (mut lu, mut lv, mut muu, mut muuv, mut cmax) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut co = [[(0.0f64, 0.0f64); 9]; 5];
    for j in 0..9 {
        let jj = j as i64 - 4;
        for k in 0..9 {
            let kk = k as f64 - 4.0;
            let (mut re, mut im) = (0.0, 0.0);
            for a in 0..n {
                let (c, s) = w(jj, a);
                re += row[a][k].0 * c - row[a][k].1 * s;
                im += row[a][k].0 * s + row[a][k].1 * c;
            }
            let m = (re / n as f64).hypot(im / n as f64);
            lu += (jj as f64).abs() * m;
            lv += kk.abs() * m;
            muu += (jj * jj) as f64 * m;
            muuv += (jj * jj) as f64 * kk.abs() * m;
            if k >= 4 {
                co[k - 4][j] = (re / n as f64, im / n as f64);
            }
            cmax = cmax.max(m);
        }
    }
    // Rounding of the samples and of the coefficients: a margin.
    let gmax = g.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
    let eps = 1e-9 * gmax.max(cmax);
    Some(Rates { lu, lv, muu, muuv, eps, c: co })
}

/// True when rb's polynomial equation keeps one sign over the torus's parameter box
/// [u0, u1] x [v0, v1]: then the face does not meet rb. h(u, v) = poly_eq(rb, P(u, v)) is a
/// trigonometric polynomial of degree at most 4 in u and in v, exact from 16 x 16 samples; its
/// coefficients bound |dh/du| and |dh/dv|, and a grid whose every value exceeds what h can change
/// within its cell (same sign everywhere) holds no zero. Grids of 8 to 128 cells a side; false
/// as soon as two values differ in sign or the finest grid does not settle it.
fn torus_clear(ax: &Ax, rr: f64, r: f64, rb: &Surface, rates: &Rates, u0: f64, u1: f64, v0: f64, v1: f64) -> bool {
    let pt = |e: P3, cv: f64, sv: f64| -> P3 { add(add(ax.o, mul(e, rr + r * cv)), mul(ax.z, r * sv)) };
    let eu = |c: f64, s: f64| add(mul(ax.x, c), mul(ax.y, s));
    let Rates { lu, lv, eps, .. } = *rates;
    let mut m = 8usize;
    let mut es: Vec<P3> = Vec::new();
    let mut vs: Vec<(f64, f64)> = Vec::new();
    while m <= 128 {
        let (du, dv) = ((u1 - u0) / m as f64, (v1 - v0) / m as f64);
        let bound = 0.5 * (lu * du.abs() + lv * dv.abs()) + eps;
        es.clear();
        vs.clear();
        for i in 0..m {
            let (s, c) = (u0 + (i as f64 + 0.5) * du).sin_cos();
            es.push(eu(c, s));
            let (s, c) = (v0 + (i as f64 + 0.5) * dv).sin_cos();
            vs.push((c, s));
        }
        let mut sign = 0i8;
        let mut settled = true;
        'grid: for e in &es {
            for &(cv, sv) in &vs {
                let Some(h) = poly_eq(rb, pt(*e, cv, sv)) else { return false };
                let sg = if h > 0.0 { 1 } else { -1 };
                if sign == 0 {
                    sign = sg;
                } else if sg != sign {
                    return false;
                }
                if h.abs() <= bound {
                    settled = false;
                    if m < 128 {
                        break 'grid;
                    }
                }
            }
        }
        if settled {
            return true;
        }
        m *= 2;
    }
    false
}

/// The section of torus face ta (parameter box bx = [u0, v0, u1, v1], u possibly a whole turn)
/// with rb, as sampled branches with parameters on ta (on rb: zero, filled by the caller).
pub(crate) fn torus_ssi(ta: &Surface, rb: &Surface, bx: [f64; 4], tau: f64, scale: f64) -> Option<Vec<Comp>> {
    let Surface::Torus(ax, rr, r) = ta else { return None };
    if *rr <= *r + 1e3 * tau {
        return dbg("a torus that is not a ring");
    }
    let full = bx[2] - bx[0] >= TAU - 1e-9;
    let (u0, u1) = if full { (bx[0], bx[0] + TAU) } else { (bx[0], bx[2]) };
    let (w0, w1) = (bx[1], bx[3]);
    let vfull = w1 - w0 >= TAU - 1e-9;
    let rates = torus_rates(ax, *rr, *r, rb);
    if let (true, Some(rt)) = (clear_on(), &rates) {
        if torus_clear(ax, *rr, *r, rb, rt, u0, u1, w0, if vfull { w0 + TAU } else { w1 }) {
            return Some(Vec::new());
        }
    }
    let mut f = Fam { ta, rb, ax: *ax, rr: *rr, r: *r, hmax: 0.01 * scale, tracks: Vec::new(), active: Vec::new(), evals: 0 };
    let n = 128;
    let mut grid: Vec<At> = Vec::with_capacity(n + 1);
    for i in 0..=n {
        grid.push(f.at_q(u0 + (u1 - u0) * i as f64 / n as f64, true)?);
    }
    // A meridian touching the other surface at a sample: refused (a tangent contact along a
    // curve, as where a fillet meets a face, shows here on every meridian).
    if grid.iter().any(|a| a.q < 1e-9) {
        return dbg("a meridian touches the other surface");
    }
    // Every interval short enough to hold no turning point its ends do not show: halved until the
    // clear distances of its two ends cover it, down to 1/1024 of a step (around a real turn).
    if let (true, Some(rt)) = (turn_cover_on(), &rates) {
        let mut fine: Vec<At> = Vec::with_capacity(grid.len() + 64);
        let mut todo: Vec<(At, f64, u32)> = Vec::new();
        // Smaller distances do not matter: below the last halving's length.
        let least = (u1 - u0) / 128.0 / 8192.0;
        for (i, g) in grid.into_iter().enumerate() {
            let c = f.clear_of_turns(g.u, rt, least)?;
            if i == 0 {
                fine.push(g);
                todo.push((fine[0].clone(), c, 0));
                continue;
            }
            // `todo` holds the last settled meridian; refine towards g with a stack.
            let (mut a, mut ca) = { let (a, ca, _) = todo.pop().unwrap(); (a, ca) };
            let mut stack = vec![(g, c, 0u32)];
            while let Some((b, cb, d)) = stack.pop() {
                if ca + cb >= b.u - a.u || d >= 10 {
                    fine.push(b.clone());
                    a = b;
                    ca = cb;
                    continue;
                }
                let m = f.at_q(0.5 * (a.u + b.u), true)?;
                let cm = f.clear_of_turns(m.u, rt, least)?;
                stack.push((b, cb, d + 1));
                stack.push((m, cm, d + 1));
            }
            todo.push((a, ca, 0));
        }
        grid = fine;
        if std::env::var_os("BZK_DEBUG").is_some() {
            eprintln!("torus cover: {} meridians", grid.len());
        }
        if grid.iter().any(|a| a.q < 1e-9 && a.vs.is_empty()) {
            return dbg("a meridian touches the other surface");
        }
    }
    let n = grid.len() - 1;
    let e_grid = f.evals;
    // Small local minima of the touching measure where the count stays: refined; a hidden pair
    // of turning points becomes a sample, a near touch is refused.
    let mut extra: Vec<At> = Vec::new();
    for i in 1..n {
        let (p, c, x) = (&grid[i - 1], &grid[i], &grid[i + 1]);
        if c.q <= p.q && c.q <= x.q && c.q < 1e-3 && p.vs.len() == c.vs.len() && x.vs.len() == c.vs.len() {
            let g = 0.5 * (5f64.sqrt() - 1.0);
            let (mut x0, mut x1) = (p.u, x.u);
            let mut xa = x1 - g * (x1 - x0);
            let mut xb = x0 + g * (x1 - x0);
            let (mut fa, mut fb) = (f.at_q(xa, true)?, f.at_q(xb, true)?);
            for _ in 0..80 {
                if fa.vs.len() != c.vs.len() || fb.vs.len() != c.vs.len() {
                    break;
                }
                if fa.q <= fb.q {
                    x1 = xb;
                    xb = xa;
                    fb = fa;
                    xa = x1 - g * (x1 - x0);
                    fa = f.at_q(xa, true)?;
                } else {
                    x0 = xa;
                    xa = xb;
                    fa = fb;
                    xb = x0 + g * (x1 - x0);
                    fb = f.at_q(xb, true)?;
                }
                if x1 - x0 < 1e-14 * (1.0 + x0.abs()) {
                    break;
                }
            }
            let best = if fa.vs.len() != c.vs.len() { fa } else if fb.vs.len() != c.vs.len() { fb } else if fa.q <= fb.q { fa } else { fb };
            if best.vs.len() != c.vs.len() {
                extra.push(best);
            } else if best.q < 1e-9 {
                return dbg("a meridian nearly touches the other surface");
            }
        }
    }
    if !extra.is_empty() {
        grid.extend(extra);
        grid.sort_by(|a, b| a.u.partial_cmp(&b.u).unwrap());
    }
    let e_min = f.evals;
    // Follow the roots along u.
    for (j, &v) in grid[0].vs.iter().enumerate() {
        f.tracks.push(Track { pts: vec![(grid[0].u, v)], link: [None, None] });
        f.active.push(j);
    }
    let start: Vec<usize> = f.active.clone();
    for i in 0..grid.len() - 1 {
        let (a, b) = (grid[i].clone(), grid[i + 1].clone());
        f.step(&a, &b, 0)?;
    }
    if full {
        // The last meridian is the first: join the tracks there.
        let (a, b) = (&grid[grid.len() - 1], &grid[0]);
        if a.vs.len() != b.vs.len() {
            return dbg("a meridian family not closing over a turn");
        }
        let m = a.vs.len();
        if m > 0 {
            let (s, mv) = Fam::rotation(&a.vs, &b.vs);
            if mv > 1e-6 {
                return dbg("a meridian family not closing over a turn");
            }
            let end = f.active.clone();
            for j in 0..m {
                let (te, ts) = (end[j], start[(j + s) % m]);
                f.tracks[te].link[1] = Some((ts, 0));
                f.tracks[ts].link[0] = Some((te, 1));
            }
        }
    }
    let e_step = f.evals;
    // Chains of tracks through their links; u and v kept continuous.
    let nt = f.tracks.len();
    let mut seen = vec![false; nt];
    let mut chains: Vec<(Vec<(f64, f64)>, bool)> = Vec::new();
    let unwrap = |prev: (f64, f64), x: (f64, f64)| -> (f64, f64) {
        let ku = if full { ((prev.0 - x.0) / TAU).round() * TAU } else { 0.0 };
        let kv = ((prev.1 - x.1) / TAU).round() * TAU;
        (x.0 + ku, x.1 + kv)
    };
    for t0 in 0..nt {
        if seen[t0] {
            continue;
        }
        // Walk back to an open end (or round a loop).
        let (mut t, mut e) = (t0, 0usize);
        let mut closed = false;
        let mut guard = 0;
        while let Some((nt2, ne)) = f.tracks[t].link[e] {
            guard += 1;
            if guard > 4 * nt + 4 {
                return dbg("a meridian family with a broken chain");
            }
            // Enter nt2 at ne; continue back out of its other end.
            t = nt2;
            e = 1 - ne;
            if t == t0 && e == 0 {
                closed = true;
                break;
            }
        }
        // Now walk forward from track t, entering at end e (its "start" end for the walk).
        let (st, se) = (t, e);
        let mut pts: Vec<(f64, f64)> = Vec::new();
        let (mut t, mut e) = (st, se);
        loop {
            if seen[t] {
                return dbg("a meridian family with a broken chain");
            }
            seen[t] = true;
            let tp = &f.tracks[t].pts;
            let it: Box<dyn Iterator<Item = &(f64, f64)>> = if e == 0 { Box::new(tp.iter()) } else { Box::new(tp.iter().rev()) };
            for &x in it {
                let x = match pts.last() {
                    Some(&p) => unwrap(p, x),
                    None => x,
                };
                if let Some(&p) = pts.last() {
                    if (p.0 - x.0).abs() < 1e-12 && (p.1 - x.1).abs() < 1e-12 {
                        continue;
                    }
                }
                pts.push(x);
            }
            let out_end = 1 - e;
            match f.tracks[t].link[out_end] {
                Some((n2, ne)) => {
                    if n2 == st && ne == se {
                        break;
                    }
                    t = n2;
                    e = ne;
                }
                None => break,
            }
        }
        if closed && pts.len() > 2 {
            // The last point repeats the first (up to whole turns).
            let (a, b) = (pts[0], *pts.last().unwrap());
            if (a.0 - b.0).rem_euclid(TAU).min(TAU - (a.0 - b.0).rem_euclid(TAU)) < 1e-12 && cdist(a.1, b.1) < 1e-12 {
                pts.pop();
            }
        }
        chains.push((pts, closed));
    }
    // Keep the samples inside the face's v range (and on the cone's nappe); split where a branch
    // leaves it, the exit found by bisection back on the branch.
    let pad = 1e-6 * (w1 - w0).abs().max(1.0);
    let inv = |v: f64| -> bool { vfull || (v - (w0 - pad)).rem_euclid(TAU) <= (w1 - w0) + 2.0 * pad };
    let ok = |f: &Fam, x: &(f64, f64)| inv(x.1) && on_nappe(rb, f.point(x.0, x.1), tau);
    let snap = |f: &mut Fam, u: f64, v: f64| -> Option<(f64, f64)> {
        let a = f.at(u)?;
        let w = a.vs.iter().copied().min_by(|x, y| cdist(*x, v).partial_cmp(&cdist(*y, v)).unwrap())?;
        Some((u, v + (w - v + PI).rem_euclid(TAU) - PI))
    };
    let mut out: Vec<Comp> = Vec::new();
    let mk = |f: &Fam, run: &[(f64, f64)], closed: bool| -> Comp {
        // v into the face's range from the first sample on.
        let k = if vfull { 0.0 } else { ((w0 - pad) - run[0].1).div_euclid(TAU) * TAU + TAU };
        let k = if !vfull && run[0].1 + k - TAU >= w0 - pad { k - TAU } else { k };
        Comp { pts: run.iter().map(|&(u, v)| (f.point(u, v), [u, v + k], [0.0, 0.0])).collect(), closed }
    };
    for (c, closed) in chains {
        if c.is_empty() {
            continue;
        }
        if c.iter().all(|x| ok(&f, x)) {
            out.push(mk(&f, &c, closed && c.len() > 2));
            continue;
        }
        let mut c = c;
        let mut close_to: Option<(f64, f64)> = None;
        if closed {
            let k = c.iter().position(|x| !ok(&f, x)).unwrap();
            let n = c.len();
            let du = c[n - 1].0 - c[0].0;
            let dv = c[n - 1].1 - c[0].1;
            // The samples moved to the end keep u and v continuous (a loop may wind a turn).
            let (su, sv) = (if du.abs() > PI { du.signum() * TAU } else { 0.0 }, if dv.abs() > PI { dv.signum() * TAU } else { 0.0 });
            c.rotate_left(k);
            for x in c[n - k..].iter_mut() {
                x.0 += su;
                x.1 += sv;
            }
            let first = c[0];
            close_to = Some((first.0 + su, first.1 + sv));
        }
        let mut run: Vec<(f64, f64)> = Vec::new();
        let mut last: Option<(f64, f64)> = None;
        for x in c.into_iter().chain(close_to).chain(std::iter::once((f64::NAN, f64::NAN))) {
            let fin = x.0.is_finite();
            if fin && ok(&f, &x) {
                if run.is_empty() {
                    if let Some(o) = last {
                        let (mut i0, mut o0) = (x, o);
                        for _ in 0..24 {
                            let m = snap(&mut f, 0.5 * (i0.0 + o0.0), 0.5 * (i0.1 + o0.1))?;
                            if ok(&f, &m) { i0 = m } else { o0 = m }
                        }
                        run.push(i0);
                    }
                }
                run.push(x);
            } else if !run.is_empty() {
                if fin {
                    let (mut i0, mut o0) = (*run.last().unwrap(), x);
                    for _ in 0..24 {
                        let m = snap(&mut f, 0.5 * (i0.0 + o0.0), 0.5 * (i0.1 + o0.1))?;
                        if ok(&f, &m) { i0 = m } else { o0 = m }
                    }
                    run.push(i0);
                }
                out.push(mk(&f, &run, false));
                run.clear();
            }
            if fin {
                last = Some(x);
            }
        }
    }
    // Every sample on both surfaces; parameters on rb, continuous along each branch.
    for c in &mut out {
        let mut hint: Option<P2> = None;
        for x in &mut c.pts {
            if implicit(rb, x.0)?.abs() > 1e4 * tau || implicit(ta, x.0)?.abs() > 1e4 * tau {
                if std::env::var_os("BZK_DEBUG").is_some() { eprintln!("off: {:?} rb {} ta {}", x.1, implicit(rb, x.0)?, implicit(ta, x.0)?); }
                return dbg("a meridian sample off the surfaces");
            }
            x.2 = rb.invert(x.0, hint);
            hint = Some(x.2);
        }
    }
    if std::env::var_os("BZK_DEBUG_FAM").is_some() {
        eprintln!("family evals: grid {e_grid} minima {} steps {} exits {} tracks {}", e_min - e_grid, e_step - e_min, f.evals - e_step, f.tracks.len());
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roots_of_products() {
        // (t + 2)(t - 1)(t - 3) = t^3 - 2t^2 - 5t + 6
        let r = real_roots(&[6.0, -5.0, -2.0, 1.0]);
        assert_eq!(r.len(), 3);
        assert!((r[0] + 2.0).abs() < 1e-12 && (r[1] - 1.0).abs() < 1e-12 && (r[2] - 3.0).abs() < 1e-12);
        // times (t^2 + 1): no new real roots.
        let r = real_roots(&[6.0, -5.0, 4.0, -4.0, -2.0, 1.0]);
        assert_eq!(r.len(), 3, "{r:?}");
    }

    #[test]
    fn trig_roots() {
        // h(v) = cos 2v: roots pi/4 + k pi/2.
        let mut c = [0.0; 9];
        c[3] = 1.0;
        let r = Trig(c).roots(1.0, &Trig(c).samples()).unwrap();
        assert_eq!(r.len(), 4);
        for (k, v) in r.iter().enumerate() {
            assert!((v - (PI / 4.0 + k as f64 * PI / 2.0)).abs() < 1e-12, "{r:?}");
        }
    }

    #[test]
    fn torus_plane_through_centre() {
        // Torus R 3, r 1 about z; plane x = 0.5 (parallel to the axis): two closed loops? no,
        // one figure per side: |x| < R - r gives two loops (spiric section, Cassini-like).
        let ta = Surface::Torus(Ax { o: [0.0; 3], x: [1.0, 0.0, 0.0], y: [0.0, 1.0, 0.0], z: [0.0, 0.0, 1.0] }, 3.0, 1.0);
        let pl = Surface::Plane(Ax { o: [0.5, 0.0, 0.0], x: [0.0, 1.0, 0.0], y: [0.0, 0.0, 1.0], z: [1.0, 0.0, 0.0] });
        let cs = torus_ssi(&ta, &pl, [0.0, 0.0, TAU, TAU], 1e-9, 8.0).unwrap();
        assert_eq!(cs.len(), 2, "{}", cs.len());
        for c in &cs {
            assert!(c.closed);
            for x in &c.pts {
                assert!((x.0[0] - 0.5).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn torus_cylinder_skew() {
        // Torus R 3, r 1 about z; cylinder radius 0.5 along x through (0, 3, 0): two loops
        // through the tube at y = 3 ... the cylinder pierces the tube twice? It runs along x at
        // y = 3, z = 0 (the tube's core circle touches y = 3 at x = 0): one closed curve per
        // side where the cylinder enters and leaves the tube.
        let ta = Surface::Torus(Ax { o: [0.0; 3], x: [1.0, 0.0, 0.0], y: [0.0, 1.0, 0.0], z: [0.0, 0.0, 1.0] }, 3.0, 1.0);
        let cy = Surface::Cyl(Ax { o: [0.0, 3.0, 0.0], x: [0.0, 1.0, 0.0], y: [0.0, 0.0, 1.0], z: [1.0, 0.0, 0.0] }, 0.5);
        let cs = torus_ssi(&ta, &cy, [0.0, 0.0, TAU, TAU], 1e-9, 8.0).unwrap();
        assert!(!cs.is_empty());
        for c in &cs {
            assert!(c.closed);
            for x in &c.pts {
                assert!(implicit(&cy, x.0).unwrap().abs() < 1e-8);
            }
        }
    }

    /// Every sign change of b's equation on a fine grid over the torus lies near a branch.
    fn covers(ta: &Surface, rb: &Surface) -> usize {
        let cs = torus_ssi(ta, rb, [0.0, 0.0, TAU, TAU], 1e-9, 8.0).expect("refused");
        let pts: Vec<P3> = cs.iter().flat_map(|c| c.pts.iter().map(|x| x.0)).collect();
        let n = 300;
        let at = |i: usize, j: usize| ta.at(TAU * i as f64 / n as f64, TAU * j as f64 / n as f64);
        let mut worst = 0.0f64;
        for i in 0..n {
            for j in 0..n {
                for (a, b) in [(at(i, j), at(i + 1, j)), (at(i, j), at(i, j + 1))] {
                    let (fa, fb) = (implicit(rb, a).unwrap(), implicit(rb, b).unwrap());
                    if (fa > 0.0) != (fb > 0.0) && on_nappe(rb, a, 1e-9) && on_nappe(rb, b, 1e-9) {
                        let p = add(a, mul(sub(b, a), fa / (fa - fb)));
                        let d = pts.iter().map(|q| dist(*q, p)).fold(f64::INFINITY, f64::min);
                        worst = worst.max(d);
                    }
                }
            }
        }
        assert!(worst < 0.15, "a crossing {worst} from every branch");
        for c in &cs {
            for x in &c.pts {
                assert!(implicit(rb, x.0).unwrap().abs() < 1e-8 && implicit(ta, x.0).unwrap().abs() < 1e-8);
            }
        }
        cs.len()
    }

    fn ax(o: P3, z: P3) -> Ax {
        let z = unit(z);
        let x = if z[0].abs() < 0.9 { unit(cross([1.0, 0.0, 0.0], z)) } else { unit(cross([0.0, 1.0, 0.0], z)) };
        Ax { o, x, y: cross(z, x), z }
    }

    #[test]
    fn meridian_from_coefficients() {
        let ta = Surface::Torus(ax([1.0, 2.0, 3.0], [0.0, 0.6, 0.8]), 5.0, 1.0);
        let rb = Surface::Torus(ax([4.0, 3.0, 2.0], [0.8, 0.0, 0.6]), 3.0, 1.5);
        let Surface::Torus(a, rr, r) = &ta else { unreachable!() };
        let rt = torus_rates(a, *rr, *r, &rb).unwrap();
        let f = |u: f64, v: f64| poly_eq(&rb, ta.at(u, v)).unwrap();
        for i in 0..40 {
            let (u, v) = (0.7 * i as f64, 1.3 * i as f64);
            let (h, g) = rt.meridian(u);
            assert!((h.eval(v) - f(u, v)).abs() < rt.eps, "{} {}", h.eval(v), f(u, v));
            let d = (f(u + 1e-5, v) - f(u - 1e-5, v)) / 2e-5;
            assert!((g.eval(v) - d).abs() < 1e-6 * rt.lu, "{} {}", g.eval(v), d);
        }
    }

    #[test]
    fn torus_pairs_cover_the_grid() {
        let t = Surface::Torus(ax([0.0; 3], [0.0, 0.0, 1.0]), 3.0, 1.0);
        // Linked tori, skew tori, a torus through another's hole.
        assert!(covers(&t, &Surface::Torus(ax([3.0, 0.0, 0.0], [0.0, 1.0, 0.0]), 1.5, 0.8)) > 0);
        assert!(covers(&t, &Surface::Torus(ax([1.0, 0.5, 0.3], [0.3, 0.2, 1.0]), 2.5, 0.8)) > 0);
        assert!(covers(&t, &Surface::Torus(ax([0.0, 0.0, 0.5], [0.0, 0.0, 1.0]), 3.2, 0.9)) > 0);
        // Oblique plane, skew cone, off-centre sphere, skew cylinder through the tube.
        assert!(covers(&t, &Surface::Plane(ax([0.2, 0.1, 0.3], [0.3, 0.1, 1.0]))) > 0);
        assert!(covers(&t, &Surface::Cone(ax([3.0, 0.0, -2.0], [0.2, 0.1, 1.0]), 0.3, 0.4)) > 0);
        assert!(covers(&t, &Surface::Sphere(ax([2.5, 1.0, 0.5], [0.0, 0.0, 1.0]), 1.2)) > 0);
        assert!(covers(&t, &Surface::Cyl(ax([0.0, 3.0, 0.2], [1.0, 0.1, 0.05]), 0.6)) > 0);
        assert!(covers(&t, &Surface::Cyl(ax([0.5, 0.0, 0.0], [0.0, 0.0, 1.0]), 2.0)) > 0);
    }
}
