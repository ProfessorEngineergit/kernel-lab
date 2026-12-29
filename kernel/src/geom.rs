//! General curves and surfaces (the geometry of imported models), with the parametrisations of
//! OCCT's elementary types so they can be written to BREP unchanged; NURBS evaluation; point
//! inversion; parameter curves of edges on faces.

use std::f64::consts::{PI, TAU};

pub type P3 = [f64; 3];
pub type P2 = [f64; 2];

#[inline] pub fn add(a: P3, b: P3) -> P3 { [a[0] + b[0], a[1] + b[1], a[2] + b[2]] }
#[inline] pub fn sub(a: P3, b: P3) -> P3 { [a[0] - b[0], a[1] - b[1], a[2] - b[2]] }
#[inline] pub fn mul(a: P3, s: f64) -> P3 { [a[0] * s, a[1] * s, a[2] * s] }
#[inline] pub fn dot(a: P3, b: P3) -> f64 { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] }
#[inline] pub fn cross(a: P3, b: P3) -> P3 { [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]] }
#[inline] pub fn len(a: P3) -> f64 { dot(a, a).sqrt() }
#[inline] pub fn dist(a: P3, b: P3) -> f64 { len(sub(a, b)) }
#[inline] pub fn unit(a: P3) -> P3 { mul(a, 1.0 / len(a)) }
#[inline] pub fn madd(a: P3, b: P3, s: f64) -> P3 { [a[0] + b[0] * s, a[1] + b[1] * s, a[2] + b[2] * s] }

/// Right-handed frame.
#[derive(Clone, Copy, Debug)]
pub struct Ax {
    pub o: P3,
    pub z: P3,
    pub x: P3,
    pub y: P3,
}

/// A rigid motion: points and directions (rotation then translation).
pub struct Motion<'a> {
    pub pt: &'a dyn Fn(P3) -> P3,
    pub dir: &'a dyn Fn(P3) -> P3,
}

fn moved_pw(pw: &[[f64; 4]], m: &Motion) -> Vec<[f64; 4]> {
    pw.iter()
        .map(|q| {
            let p = (m.pt)([q[0] / q[3], q[1] / q[3], q[2] / q[3]]);
            [p[0] * q[3], p[1] * q[3], p[2] * q[3], q[3]]
        })
        .collect()
}

impl Ax {
    pub fn moved(&self, m: &Motion) -> Ax {
        Ax { o: (m.pt)(self.o), z: (m.dir)(self.z), x: (m.dir)(self.x), y: (m.dir)(self.y) }
    }
    pub fn new(o: P3, z: P3, xref: Option<P3>) -> Ax {
        let z = unit(z);
        let xr = xref.filter(|x| len(cross(*x, z)) > 1e-12).unwrap_or_else(|| if z[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] });
        let x = unit(sub(xr, mul(z, dot(xr, z))));
        Ax { o, z, x, y: cross(z, x) }
    }
    pub fn local(&self, p: P3) -> P3 {
        let q = sub(p, self.o);
        [dot(q, self.x), dot(q, self.y), dot(q, self.z)]
    }
}

/// Rotation of w about unit axis a by angle t.
pub fn rotv(w: P3, a: P3, t: f64) -> P3 {
    let (s, c) = t.sin_cos();
    add(add(mul(w, c), mul(cross(a, w), s)), mul(a, dot(a, w) * (1.0 - c)))
}

/// NURBS curve or surface data in one parameter direction.
#[derive(Clone, Debug)]
pub struct Knots {
    pub deg: usize,
    /// Full (expanded) knot vector.
    pub k: Vec<f64>,
}

impl Knots {
    pub fn from_mults(deg: usize, knots: &[f64], mults: &[usize]) -> Knots {
        let mut k = Vec::new();
        for (x, &m) in knots.iter().zip(mults) {
            for _ in 0..m {
                k.push(*x);
            }
        }
        Knots { deg, k }
    }
    /// Number of poles.
    pub fn n(&self) -> usize { self.k.len() - self.deg - 1 }
    pub fn domain(&self) -> (f64, f64) { (self.k[self.deg], self.k[self.n()]) }
    pub fn distinct(&self) -> (Vec<f64>, Vec<usize>) {
        let mut ks: Vec<f64> = Vec::new();
        let mut ms: Vec<usize> = Vec::new();
        for &x in &self.k {
            if ks.last() == Some(&x) {
                *ms.last_mut().unwrap() += 1;
            } else {
                ks.push(x);
                ms.push(1);
            }
        }
        (ks, ms)
    }
    /// span(t), trying the span last found first (a hint shared through `last`; 0 is none).
    fn span_near(&self, t: f64, last: &std::sync::atomic::AtomicUsize) -> usize {
        let h = last.load(std::sync::atomic::Ordering::Relaxed);
        let p = self.deg;
        let n = self.n() - 1;
        // Only an inner span, holding t strictly as span() would choose it.
        if h >= p && h <= n && self.k[h] <= t && t < self.k[h + 1] && t > self.k[p] && t < self.k[n + 1] {
            return h;
        }
        let s = self.span(t);
        last.store(s, std::sync::atomic::Ordering::Relaxed);
        s
    }
    fn span(&self, t: f64) -> usize {
        let p = self.deg;
        let n = self.n() - 1;
        if t >= self.k[n + 1] {
            let mut s = n;
            while s > p && self.k[s] >= self.k[n + 1] {
                s -= 1;
            }
            return s;
        }
        if t <= self.k[p] {
            let mut s = p;
            while self.k[s + 1] <= self.k[p] {
                s += 1;
            }
            return s;
        }
        // Largest s with k[s] <= t < k[s+1].
        let (mut lo, mut hi) = (p, n + 1);
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            if t < self.k[mid] { hi = mid } else { lo = mid }
        }
        lo
    }
    /// Basis functions and first derivatives at t: (span, values, derivatives), each deg+1 long.
    fn basis(&self, t: f64, out: &mut [f64; 16], dout: &mut [f64; 16]) -> usize {
        let p = self.deg;
        let s = self.span(t);
        if p == 0 || p > 15 {
            return self.basis_slow(t, s, out, dout);
        }
        // The 2p knots around the span: kk[m] = k[s + 1 - p + m], m in 0..2p.
        let mut kk = [0.0f64; 32];
        kk[..2 * p].copy_from_slice(&self.k[s + 1 - p..s + 1 + p]);
        let mut n = [0.0f64; 16];
        let mut left = [0.0f64; 16];
        let mut right = [0.0f64; 16];
        let mut prev = [0.0f64; 16];
        n[0] = 1.0;
        for j in 1..=p {
            // k[s + 1 - j] = kk[p - j]; k[s + j] = kk[p - 1 + j].
            left[j] = t - kk[p - j];
            right[j] = kk[p - 1 + j] - t;
            if j == p {
                prev = n;
            }
            let mut saved = 0.0;
            for r in 0..j {
                let den = right[r + 1] + left[j - r];
                let tmp = if den != 0.0 { n[r] / den } else { 0.0 };
                n[r] = saved + right[r + 1] * tmp;
                saved = left[j - r] * tmp;
            }
            n[j] = saved;
        }
        *out = n;
        // N'_{i,p} = p (N_{i,p-1}/(k[i+p]-k[i]) - N_{i+1,p-1}/(k[i+p+1]-k[i+1])), i = s-p+r:
        // k[i] = kk[r - 1], k[i+p] = kk[r + p - 1] (r >= 1); k[i+1] = kk[r], k[i+p+1] = kk[r + p].
        let pf = p as f64;
        let mut lastq = 0.0;
        for r in 0..p {
            let db = kk[r + p] - kk[r];
            let q = if db != 0.0 { prev[r] / db } else { 0.0 };
            dout[r] = pf * (lastq - q);
            lastq = q;
        }
        dout[p] = pf * lastq;
        s
    }
    /// Taylor coefficients at t of the p+1 basis functions nonzero on span s (deg <= 15):
    /// tc[k][r] is the coefficient of (x - t)^k of function s - p + r (derivatives of all orders
    /// up to p by the triangular table of The NURBS Book, algorithm A2.3, divided by k!).
    pub(crate) fn taylor(&self, s: usize, t: f64) -> [[f64; 16]; 16] {
        let p = self.deg;
        let k = &self.k;
        let mut ndu = [[0.0f64; 16]; 16];
        let mut left = [0.0f64; 16];
        let mut right = [0.0f64; 16];
        ndu[0][0] = 1.0;
        for j in 1..=p {
            left[j] = t - k[s + 1 - j];
            right[j] = k[s + j] - t;
            let mut saved = 0.0;
            for r in 0..j {
                ndu[j][r] = right[r + 1] + left[j - r];
                let tmp = ndu[r][j - 1] / ndu[j][r];
                ndu[r][j] = saved + right[r + 1] * tmp;
                saved = left[j - r] * tmp;
            }
            ndu[j][j] = saved;
        }
        let mut ders = [[0.0f64; 16]; 16];
        for j in 0..=p {
            ders[0][j] = ndu[j][p];
        }
        let pi = p as i64;
        for r in 0..=pi {
            let mut a = [[0.0f64; 16]; 2];
            let (mut s1, mut s2) = (0usize, 1usize);
            a[0][0] = 1.0;
            for kk in 1..=pi {
                let mut d = 0.0;
                let rk = r - kk;
                let pk = pi - kk;
                if r >= kk {
                    a[s2][0] = a[s1][0] / ndu[(pk + 1) as usize][rk as usize];
                    d = a[s2][0] * ndu[rk as usize][pk as usize];
                }
                let j1 = if rk >= -1 { 1 } else { -rk };
                let j2 = if r - 1 <= pk { kk - 1 } else { pi - r };
                for j in j1..=j2 {
                    let (ju, rkj) = (j as usize, (rk + j) as usize);
                    a[s2][ju] = (a[s1][ju] - a[s1][ju - 1]) / ndu[(pk + 1) as usize][rkj];
                    d += a[s2][ju] * ndu[rkj][pk as usize];
                }
                if r <= pk {
                    a[s2][kk as usize] = -a[s1][(kk - 1) as usize] / ndu[(pk + 1) as usize][r as usize];
                    d += a[s2][kk as usize] * ndu[r as usize][pk as usize];
                }
                ders[kk as usize][r as usize] = d;
                std::mem::swap(&mut s1, &mut s2);
            }
        }
        // ders[k] * p!/(p-k)!, then / k!.
        let mut f = p as f64;
        let mut fact = 1.0;
        for kk in 1..=p {
            fact *= kk as f64;
            for j in 0..=p {
                ders[kk][j] *= f / fact;
            }
            f *= (p - kk) as f64;
        }
        ders
    }
    fn basis_slow(&self, t: f64, s: usize, out: &mut [f64; 16], dout: &mut [f64; 16]) -> usize {
        let p = self.deg;
        let k = &self.k;
        // Triangular table of degree-(p-1) functions, then degree p and derivatives.
        let mut n = [0.0f64; 16];
        let mut left = [0.0f64; 16];
        let mut right = [0.0f64; 16];
        n[0] = 1.0;
        let mut prev = [0.0f64; 16];
        for j in 1..=p {
            left[j] = t - k[s + 1 - j];
            right[j] = k[s + j] - t;
            if j == p {
                prev[..p].copy_from_slice(&n[..p]);
            }
            let mut saved = 0.0;
            for r in 0..j {
                let den = right[r + 1] + left[j - r];
                let tmp = if den != 0.0 { n[r] / den } else { 0.0 };
                n[r] = saved + right[r + 1] * tmp;
                saved = left[j - r] * tmp;
            }
            n[j] = saved;
        }
        out[..=p].copy_from_slice(&n[..=p]);
        if p == 0 {
            dout[0] = 0.0;
            return s;
        }
        for r in 0..=p {
            let i = s - p + r;
            let a = if r >= 1 { prev[r - 1] } else { 0.0 };
            let b = if r < p { prev[r] } else { 0.0 };
            let da = k[i + p] - k[i];
            let db = k[i + p + 1] - k[i + 1];
            dout[r] = p as f64 * ((if da != 0.0 { a / da } else { 0.0 }) - (if db != 0.0 { b / db } else { 0.0 }));
        }
        s
    }
}

/// NURBS curve; poles stored homogeneous (w·x, w·y, w·z, w).
#[derive(Clone, Debug)]
pub struct Nurbs {
    pub kn: Knots,
    pub pw: Vec<[f64; 4]>,
    pub rational: bool,
    /// Closed and periodic over its domain (a parameter outside it wraps).
    pub periodic: bool,
    /// Polynomial form per knot span, made on first use.
    pub spans: SpanCache,
}

/// The homogeneous curve on one knot span as a polynomial in t - tc (the span's midpoint).
#[derive(Debug)]
pub struct SpanPoly {
    tc: f64,
    c: Vec<[f64; 4]>,
}

/// Lazily made span polynomials (a clone starts empty: it may get other poles).
#[derive(Default)]
pub struct SpanCache {
    cells: std::sync::OnceLock<Vec<std::sync::OnceLock<Box<SpanPoly>>>>,
    last: std::sync::atomic::AtomicUsize,
    feet: std::sync::OnceLock<Box<Feet>>,
}

/// Points all along a curve or all over a surface, in blocks with a ball round each, and blocks of those: the
/// start of a projection.
struct Feet {
    p: Vec<P3>,
    /// The points block after block, with their numbers.
    tiled: Vec<(P3, u32)>,
    /// Middle, radius, and where the points (the balls) of it begin and end.
    balls: Vec<(P3, f64, u32, u32)>,
    clumps: Vec<(P3, f64, u32, u32)>,
    /// Of a surface: how many steps the points take in its two directions.
    steps: (usize, usize),
}

const FEET: usize = 16;

impl Feet {
    /// Along a curve.
    fn new(p: Vec<P3>) -> Feet {
        let of: Vec<(P3, u32)> = p.iter().enumerate().map(|(i, x)| (*x, i as u32)).collect();
        let block = |i: u32| (i as usize / FEET / FEET, i as usize / FEET);
        Feet::blocks(p, of, &block, (0, 0))
    }
    /// Over a surface, row after row: tiles of 4 by 4 in tiles of 16 by 16.
    fn over(p: Vec<P3>, steps: (usize, usize)) -> Feet {
        let nv = steps.1 + 1;
        let block = |k: u32| {
            let (i, j) = (k as usize / nv, k as usize % nv);
            let wide = i / 16 * nv.div_ceil(16) + j / 16;
            (wide, wide * 16 + i % 16 / 4 * 4 + j % 16 / 4)
        };
        let mut of: Vec<(P3, u32)> = p.iter().enumerate().map(|(i, x)| (*x, i as u32)).collect();
        of.sort_by_key(|x| block(x.1).1);
        Feet::blocks(p, of, &block, steps)
    }
    fn blocks(p: Vec<P3>, of: Vec<(P3, u32)>, block: &dyn Fn(u32) -> (usize, usize), steps: (usize, usize)) -> Feet {
        let middle = |n: usize, at: &mut dyn Iterator<Item = P3>| mul(at.fold([0.0; 3], add), 1.0 / n as f64);
        let (mut balls, mut clumps) = (Vec::new(), Vec::new());
        let mut at = 0;
        for q in of.chunk_by(|x, y| block(x.1).1 == block(y.1).1) {
            let c = middle(q.len(), &mut q.iter().map(|x| x.0));
            let r = q.iter().map(|x| dist(x.0, c)).fold(0.0, f64::max);
            balls.push((c, r * (1.0 + 1e-12), at, at + q.len() as u32));
            at += q.len() as u32;
        }
        let wide = |b: &(P3, f64, u32, u32)| block(of[b.2 as usize].1).0;
        let mut at = 0;
        for q in balls.chunk_by(|x, y| wide(x) == wide(y)) {
            let c = middle(q.len(), &mut q.iter().map(|x| x.0));
            let r = q.iter().map(|x| dist(x.0, c) + x.1).fold(0.0, f64::max);
            clumps.push((c, r * (1.0 + 1e-12), at, at + q.len() as u32));
            at += q.len() as u32;
        }
        Feet { p, tiled: of, balls, clumps, steps }
    }
    /// The number of the first of the points nearest to q.
    fn nearest(&self, q: P3) -> usize {
        let part = |b: &(P3, f64, u32, u32)| b.2 as usize..b.3 as usize;
        // How near one of them is at any rate: a point of the block that seems nearest.
        let mut near = f64::INFINITY;
        if self.clumps.len() > 1 {
            let seems = |b: &[(P3, f64, u32, u32)]| b.iter().map(|x| dist(x.0, q)).enumerate().fold((0, f64::INFINITY), |m, x| if x.1 < m.1 { x } else { m }).0;
            let balls = &self.balls[part(&self.clumps[seems(&self.clumps)])];
            near = self.tiled[part(&balls[seems(balls)])].iter().map(|x| dist(x.0, q)).fold(near, f64::min);
        }
        let mut best = (f64::INFINITY, u32::MAX);
        for m in &self.clumps {
            if dist(m.0, q) - m.1 > near {
                continue;
            }
            for b in &self.balls[part(m)] {
                if dist(b.0, q) - b.1 > near {
                    continue;
                }
                for (x, k) in &self.tiled[part(b)] {
                    let d = dist(*x, q);
                    if d < best.0 || d == best.0 && *k < best.1 {
                        best = (d, *k);
                    }
                }
                near = near.min(best.0);
            }
        }
        if best.1 == u32::MAX { 0 } else { best.1 as usize }
    }
}

impl Clone for SpanCache {
    fn clone(&self) -> Self {
        SpanCache::default()
    }
}

impl std::fmt::Debug for SpanCache {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("SpanCache")
    }
}

impl Nurbs {
    pub fn new(deg: usize, poles: &[P3], weights: Option<&[f64]>, knots: &[f64], mults: &[usize]) -> Nurbs {
        let pw = poles.iter().enumerate().map(|(i, p)| {
            let w = weights.map(|w| w[i]).unwrap_or(1.0);
            [p[0] * w, p[1] * w, p[2] * w, w]
        });
        Nurbs { kn: Knots::from_mults(deg, knots, mults), pw: pw.collect(), rational: weights.map_or(false, |w| w.iter().any(|x| (x - w[0]).abs() > 1e-15)), periodic: false, spans: SpanCache::default() }
    }
    pub fn d1(&self, t: f64) -> (P3, P3) {
        let p = self.kn.deg;
        if p == 0 || p > 15 || !patches_on() {
            return self.d1_deboor(t);
        }
        let sp = self.kn.span_near(t, &self.spans.last);
        let cells = self.spans.cells.get_or_init(|| (0..self.kn.k.len()).map(|_| std::sync::OnceLock::new()).collect());
        let poly = cells[sp].get_or_init(|| {
            let tc = 0.5 * (self.kn.k[sp] + self.kn.k[sp + 1]);
            let tt = self.kn.taylor(sp, tc);
            let mut c = vec![[0.0f64; 4]; p + 1];
            for r in 0..=p {
                let q = self.pw[sp - p + r];
                for a in 0..=p {
                    for k in 0..4 {
                        c[a][k] += tt[a][r] * q[k];
                    }
                }
            }
            Box::new(SpanPoly { tc, c })
        });
        let x = t - poly.tc;
        let mut c = poly.c[p];
        let mut dc = [0.0f64; 4];
        for a in (0..p).rev() {
            for k in 0..4 {
                dc[k] = dc[k] * x + c[k];
                c[k] = c[k] * x + poly.c[a][k];
            }
        }
        let w = c[3];
        let pt = [c[0] / w, c[1] / w, c[2] / w];
        let dv = [(dc[0] - dc[3] * pt[0]) / w, (dc[1] - dc[3] * pt[1]) / w, (dc[2] - dc[3] * pt[2]) / w];
        (pt, dv)
    }
    /// Evaluation by the basis functions (reference for the span polynomials; any degree).
    pub fn d1_deboor(&self, t: f64) -> (P3, P3) {
        let mut b = [0.0; 16];
        let mut d = [0.0; 16];
        let s = self.kn.basis(t, &mut b, &mut d);
        let p = self.kn.deg;
        let mut c = [0.0; 4];
        let mut dc = [0.0; 4];
        for r in 0..=p {
            let q = self.pw[s - p + r];
            for k in 0..4 {
                c[k] += b[r] * q[k];
                dc[k] += d[r] * q[k];
            }
        }
        let w = c[3];
        let pt = [c[0] / w, c[1] / w, c[2] / w];
        let dv = [(dc[0] - dc[3] * pt[0]) / w, (dc[1] - dc[3] * pt[1]) / w, (dc[2] - dc[3] * pt[2]) / w];
        (pt, dv)
    }
    pub fn pole(&self, i: usize) -> (P3, f64) {
        let q = self.pw[i];
        ([q[0] / q[3], q[1] / q[3], q[2] / q[3]], q[3])
    }
}

/// NURBS surface; poles u-major (index i*nv + j).
#[derive(Clone, Debug)]
pub struct NurbsS {
    pub ku: Knots,
    pub kv: Knots,
    pub pw: Vec<[f64; 4]>,
    pub rational: bool,
    /// Closed in u (v): the domain's two ends meet in space. Such a direction is treated as
    /// periodic: parameters beyond the domain wrap around.
    pub uclosed: bool,
    pub vclosed: bool,
    /// Polynomial form per pair of knot spans, made on first use.
    pub patches: PatchCache,
}

/// The homogeneous surface on one pair of knot spans as a polynomial in (u - uc, v - vc), the
/// spans' midpoints: c[a * (pv + 1) + b] is the coefficient of x^a y^b.
#[derive(Debug)]
pub struct Patch {
    uc: f64,
    vc: f64,
    c: Vec<[f64; 4]>,
}

/// Lazily made patches (a clone starts empty: it may get other poles).
#[derive(Default)]
pub struct PatchCache {
    cells: std::sync::OnceLock<Vec<std::sync::OnceLock<Box<Patch>>>>,
    /// The spans last evaluated (most evaluations follow one another closely).
    last_u: std::sync::atomic::AtomicUsize,
    last_v: std::sync::atomic::AtomicUsize,
    /// Points on a grid all over the surface: the start of a projection onto it.
    feet: std::sync::OnceLock<Box<Feet>>,
}

impl Clone for PatchCache {
    fn clone(&self) -> Self {
        PatchCache::default()
    }
}

impl std::fmt::Debug for PatchCache {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("PatchCache")
    }
}

fn patches_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_PATCH").is_none())
}

impl NurbsS {
    /// The points at every one of `us` with every one of `vs` (those run faster): the functions along each
    /// line are worked out once.
    pub(crate) fn lattice(&self, us: &[f64], vs: &[f64]) -> Vec<P3> {
        let (pu, pv, nv) = (self.ku.deg, self.kv.deg, self.kv.n());
        if us.is_empty() || vs.is_empty() || pu > 15 || pv > 15 || crate::budget::env_on!("BZK_NO_LATTICE") {
            return us.iter().flat_map(|&u| vs.iter().map(move |&v| self.at(u, v))).collect();
        }
        let mut d = [0.0; 16];
        let across: Vec<(usize, [f64; 16])> = vs.iter().map(|&v| {
            let mut b = [0.0; 16];
            (self.kv.basis(self.wrap(us[0], v).1, &mut b, &mut d) - pv, b)
        }).collect();
        let mut out = Vec::with_capacity(us.len() * vs.len());
        let mut row = vec![[0.0f64; 4]; nv];
        for &u in us {
            let mut b = [0.0; 16];
            let s = self.ku.basis(self.wrap(u, vs[0]).0, &mut b, &mut d) - pu;
            row.fill([0.0; 4]);
            for (i, &w) in b[..=pu].iter().enumerate() {
                for (r, q) in row.iter_mut().zip(&self.pw[(s + i) * nv..(s + i + 1) * nv]) {
                    for k in 0..4 {
                        r[k] += w * q[k];
                    }
                }
            }
            for (s, b) in &across {
                let mut x = [0.0f64; 4];
                for (r, &w) in row[*s..].iter().zip(&b[..=pv]) {
                    for k in 0..4 {
                        x[k] += w * r[k];
                    }
                }
                out.push(if self.rational { [x[0] / x[3], x[1] / x[3], x[2] / x[3]] } else { [x[0], x[1], x[2]] });
            }
        }
        out
    }
    /// The same surface with its closed direction `dir` (0 = u) starting at c instead of the domain's
    /// start: domain [c, c + period], the old ends joined inside it (C0). Needs clamped ends; None
    /// otherwise. The other direction is unchanged.
    pub fn reseamed(&self, dir: usize, c: f64) -> Option<NurbsS> {
        let (kn, ko) = if dir == 0 { (&self.ku, &self.kv) } else { (&self.kv, &self.ku) };
        let p = kn.deg;
        let (a, b) = kn.domain();
        let n = kn.n();
        let no = ko.n();
        if !(c > a && c < b) || kn.k[0] != a || kn.k[n + p] != b || kn.k[p] != a || kn.k[n] != b {
            return None;
        }
        // Lines of poles along `dir`, each a whole row of the other direction.
        let mut lines: Vec<Vec<[f64; 4]>> = (0..n)
            .map(|i| (0..no).map(|j| if dir == 0 { self.pw[i * no + j] } else { self.pw[j * n + i] }).collect())
            .collect();
        let mut k = kn.k.clone();
        let have = k.iter().filter(|&&x| x == c).count();
        for _ in have..p {
            // Boehm: one insertion of c.
            let s = (0..k.len() - 1).rev().find(|&i| k[i] <= c && c < k[i + 1])?;
            let mut q = Vec::with_capacity(lines.len() + 1);
            for i in 0..=lines.len() {
                if i + p <= s {
                    q.push(lines[i].clone());
                } else if i > s {
                    q.push(lines[i - 1].clone());
                } else {
                    let al = (c - k[i]) / (k[i + p] - k[i]);
                    q.push(lines[i - 1].iter().zip(&lines[i]).map(|(x, y)| {
                        [0, 1, 2, 3].map(|m| (1.0 - al) * x[m] + al * y[m])
                    }).collect());
                }
            }
            k.insert(s + 1, c);
            lines = q;
        }
        // The pole at c: the line before c's first knot.
        let j = k.iter().position(|&x| x == c)?;
        let jc = j - 1;
        let per = b - a;
        let m = lines.len();
        let mut nl: Vec<Vec<[f64; 4]>> = lines[jc..m].to_vec();
        // The old start line equals the old end line (closed): dropped.
        nl.extend(lines[1..=jc].iter().cloned());
        let mut nk = vec![c; p + 1];
        nk.extend(k.iter().filter(|&&x| x > c && x < b));
        nk.extend(std::iter::repeat(b).take(p));
        nk.extend(k.iter().filter(|&&x| x > a && x < c).map(|x| x + per));
        nk.extend(std::iter::repeat(c + per).take(p + 1));
        if nk.len() != nl.len() + p + 1 {
            return None;
        }
        let nn = nl.len();
        let mut pw = vec![[0.0; 4]; nn * no];
        for (i, l) in nl.iter().enumerate() {
            for (jj, q) in l.iter().enumerate() {
                if dir == 0 {
                    pw[i * no + jj] = *q;
                } else {
                    pw[jj * nn + i] = *q;
                }
            }
        }
        let kd = Knots { deg: p, k: nk };
        let (ku, kv) = if dir == 0 { (kd, ko.clone()) } else { (ko.clone(), kd) };
        Some(NurbsS { ku, kv, pw, rational: self.rational, uclosed: self.uclosed, vclosed: self.vclosed, patches: PatchCache::default() })
    }

    /// A surface with its closed directions found (ends within tol of each other).
    pub fn new(ku: Knots, kv: Knots, pw: Vec<[f64; 4]>, rational: bool, tol: f64) -> NurbsS {
        let mut s = NurbsS { ku, kv, pw, rational, uclosed: false, vclosed: false, patches: PatchCache::default() };
        let ((u0, u1), (v0, v1)) = (s.ku.domain(), s.kv.domain());
        let (mut du, mut dv): (f64, f64) = (0.0, 0.0);
        for k in 0..=32 {
            let t = k as f64 / 32.0;
            du = du.max(dist(s.d1(u0, v0 + (v1 - v0) * t).0, s.d1(u1, v0 + (v1 - v0) * t).0));
            dv = dv.max(dist(s.d1(u0 + (u1 - u0) * t, v0).0, s.d1(u0 + (u1 - u0) * t, v1).0));
        }
        // A surface collapsed to a curve or point along a direction is not closed in it.
        let span = |a: P2, b: P2| dist(s.d1(a[0], a[1]).0, s.d1(b[0], b[1]).0);
        let uc = du <= tol && span([u0, 0.5 * (v0 + v1)], [0.5 * (u0 + u1), 0.5 * (v0 + v1)]) > 10.0 * tol;
        let vc = dv <= tol && span([0.5 * (u0 + u1), v0], [0.5 * (u0 + u1), 0.5 * (v0 + v1)]) > 10.0 * tol;
        s.uclosed = uc;
        s.vclosed = vc;
        if crate::budget::env_on!("BZK_PATCHCHECK") {
            let (mut ep, mut ed, mut sc) = (0.0f64, 0.0f64, 0.0f64);
            for i in 0..=40 {
                for j in 0..=40 {
                    let u = u0 + (u1 - u0) * (i as f64 + 0.13) / 41.3;
                    let v = v0 + (v1 - v0) * (j as f64 + 0.71) / 41.3;
                    let (a, au, av) = s.d1(u, v);
                    let (b, bu, bv) = s.d1_deboor(u, v);
                    sc = sc.max(len(b)).max(len(bu) * (u1 - u0)).max(len(bv) * (v1 - v0));
                    ep = ep.max(dist(a, b));
                    ed = ed.max(dist(au, bu) * (u1 - u0)).max(dist(av, bv) * (v1 - v0));
                }
            }
            eprintln!("patchcheck deg {} {} poles {} rational {}: point {:e} deriv {:e} scale {:e}", s.ku.deg, s.kv.deg, s.pw.len(), s.rational, ep, ed, sc);
        }
        s
    }
    fn wrap(&self, u: f64, v: f64) -> (f64, f64) {
        let w = |x: f64, k: &Knots| {
            let (a, b) = k.domain();
            if x < a || x > b { a + (x - a).rem_euclid(b - a) } else { x }
        };
        (if self.uclosed { w(u, &self.ku) } else { u }, if self.vclosed { w(v, &self.kv) } else { v })
    }
    fn patch(&self, su: usize, sv: usize) -> &Patch {
        let nkv = self.kv.k.len();
        let cells = self.patches.cells.get_or_init(|| (0..self.ku.k.len() * nkv).map(|_| std::sync::OnceLock::new()).collect());
        cells[su * nkv + sv].get_or_init(|| {
            let (pu, pv) = (self.ku.deg, self.kv.deg);
            let uc = 0.5 * (self.ku.k[su] + self.ku.k[su + 1]);
            let vc = 0.5 * (self.kv.k[sv] + self.kv.k[sv + 1]);
            let tu = self.ku.taylor(su, uc);
            let tv = self.kv.taylor(sv, vc);
            let nv = self.kv.n();
            let n = pv + 1;
            let mut c = vec![[0.0f64; 4]; (pu + 1) * n];
            for r in 0..=pu {
                for q in 0..=pv {
                    let pp = self.pw[(su - pu + r) * nv + (sv - pv + q)];
                    for a in 0..=pu {
                        let fa = tu[a][r];
                        if fa == 0.0 {
                            continue;
                        }
                        for b in 0..=pv {
                            let f = fa * tv[b][q];
                            let cc = &mut c[a * n + b];
                            for k in 0..4 {
                                cc[k] += f * pp[k];
                            }
                        }
                    }
                }
            }
            Box::new(Patch { uc, vc, c })
        })
    }
    pub fn d1(&self, u: f64, v: f64) -> (P3, P3, P3) {
        let (u, v) = self.wrap(u, v);
        let (pu, pv) = (self.ku.deg, self.kv.deg);
        if pu == 0 || pv == 0 || pu > 15 || pv > 15 || !patches_on() {
            return self.d1_deboor(u, v);
        }
        let pt = self.patch(self.ku.span_near(u, &self.patches.last_u), self.kv.span_near(v, &self.patches.last_v));
        let (x, y) = (u - pt.uc, v - pt.vc);
        let n = pv + 1;
        let (mut s, mut sx, mut sy) = ([0.0f64; 4], [0.0f64; 4], [0.0f64; 4]);
        for a in (0..=pu).rev() {
            let row = &pt.c[a * n..(a + 1) * n];
            let mut r = row[pv];
            let mut rd = [0.0f64; 4];
            for b in (0..pv).rev() {
                for k in 0..4 {
                    rd[k] = rd[k] * y + r[k];
                    r[k] = r[k] * y + row[b][k];
                }
            }
            for k in 0..4 {
                sx[k] = sx[k] * x + s[k];
                s[k] = s[k] * x + r[k];
                sy[k] = sy[k] * x + rd[k];
            }
        }
        let w = s[3];
        let p = [s[0] / w, s[1] / w, s[2] / w];
        let f = |d: [f64; 4]| [(d[0] - d[3] * p[0]) / w, (d[1] - d[3] * p[1]) / w, (d[2] - d[3] * p[2]) / w];
        (p, f(sx), f(sy))
    }
    /// The point only: the same sums as d1 without the derivatives (bit-identical point).
    pub fn at(&self, u: f64, v: f64) -> P3 {
        let (u, v) = self.wrap(u, v);
        let (pu, pv) = (self.ku.deg, self.kv.deg);
        if pu == 0 || pv == 0 || pu > 15 || pv > 15 || !patches_on() {
            return self.d1_deboor(u, v).0;
        }
        let pt = self.patch(self.ku.span_near(u, &self.patches.last_u), self.kv.span_near(v, &self.patches.last_v));
        let (x, y) = (u - pt.uc, v - pt.vc);
        let n = pv + 1;
        let mut s = [0.0f64; 4];
        for a in (0..=pu).rev() {
            let row = &pt.c[a * n..(a + 1) * n];
            let mut r = row[pv];
            for b in (0..pv).rev() {
                for k in 0..4 {
                    r[k] = r[k] * y + row[b][k];
                }
            }
            for k in 0..4 {
                s[k] = s[k] * x + r[k];
            }
        }
        let w = s[3];
        [s[0] / w, s[1] / w, s[2] / w]
    }
    /// Evaluation by the basis functions (reference for the patches; any degree).
    pub fn d1_deboor(&self, u: f64, v: f64) -> (P3, P3, P3) {
        let (mut bu, mut du, mut bv, mut dv) = ([0.0; 16], [0.0; 16], [0.0; 16], [0.0; 16]);
        let su = self.ku.basis(u, &mut bu, &mut du);
        let sv = self.kv.basis(v, &mut bv, &mut dv);
        let (pu, pv) = (self.ku.deg, self.kv.deg);
        let nv = self.kv.n();
        let mut s = [0.0; 4];
        let mut su_ = [0.0; 4];
        let mut sv_ = [0.0; 4];
        for a in 0..=pu {
            let i = su - pu + a;
            let row = &self.pw[i * nv + sv - pv..=i * nv + sv];
            // Per row the v sums (value and v-derivative), then weighted by the u functions.
            let mut r0 = [0.0; 4];
            let mut rv = [0.0; 4];
            for (b, q) in row.iter().enumerate() {
                for k in 0..4 {
                    r0[k] += bv[b] * q[k];
                    rv[k] += dv[b] * q[k];
                }
            }
            for k in 0..4 {
                s[k] += bu[a] * r0[k];
                su_[k] += du[a] * r0[k];
                sv_[k] += bu[a] * rv[k];
            }
        }
        let w = s[3];
        let p = [s[0] / w, s[1] / w, s[2] / w];
        let f = |d: [f64; 4]| [(d[0] - d[3] * p[0]) / w, (d[1] - d[3] * p[1]) / w, (d[2] - d[3] * p[2]) / w];
        (p, f(su_), f(sv_))
    }
}

/// A curve or surface many bodies may hold at once: a copy costs nothing until it is changed, and
/// what was worked out for its evaluation serves them all. Changing one takes a copy of its own and
/// forgets that.
#[derive(Debug, Default)]
pub struct Shared<T>(std::sync::Arc<T>);

/// What is worked out from the numbers and no longer true once they change.
pub trait Derived {
    fn forget(&mut self);
}

impl<T> Shared<T> {
    pub fn new(x: T) -> Self {
        Shared(std::sync::Arc::new(x))
    }
    /// Whether both are copies of one, unchanged since.
    fn copies(&self, other: &Self) -> bool {
        std::sync::Arc::ptr_eq(&self.0, &other.0)
    }
}

impl<T> From<T> for Shared<T> {
    fn from(x: T) -> Self {
        Shared::new(x)
    }
}

impl<T> FromIterator<T> for Shared<Vec<T>> {
    fn from_iter<I: IntoIterator<Item = T>>(items: I) -> Self {
        Shared::new(items.into_iter().collect())
    }
}

impl<'a, T> IntoIterator for &'a Shared<Vec<T>> {
    type Item = &'a T;
    type IntoIter = std::slice::Iter<'a, T>;
    fn into_iter(self) -> Self::IntoIter {
        self.0.iter()
    }
}

impl<'a, T: Clone> IntoIterator for &'a mut Shared<Vec<T>> {
    type Item = &'a mut T;
    type IntoIter = std::slice::IterMut<'a, T>;
    fn into_iter(self) -> Self::IntoIter {
        std::sync::Arc::make_mut(&mut self.0).iter_mut()
    }
}

impl<T: Clone> IntoIterator for Shared<Vec<T>> {
    type Item = T;
    type IntoIter = std::vec::IntoIter<T>;
    fn into_iter(self) -> Self::IntoIter {
        std::sync::Arc::unwrap_or_clone(self.0).into_iter()
    }
}

/// A list has nothing worked out from it.
impl<T> Derived for Vec<T> {
    fn forget(&mut self) {}
}

impl<T> Clone for Shared<T> {
    fn clone(&self) -> Self {
        Shared(self.0.clone())
    }
}

impl<T> std::ops::Deref for Shared<T> {
    type Target = T;
    fn deref(&self) -> &T {
        &self.0
    }
}

impl<T: Clone + Derived> std::ops::DerefMut for Shared<T> {
    fn deref_mut(&mut self) -> &mut T {
        let own = std::sync::Arc::make_mut(&mut self.0);
        own.forget();
        own
    }
}

impl Derived for Nurbs {
    fn forget(&mut self) {
        self.spans = SpanCache::default();
    }
}

impl Derived for NurbsS {
    fn forget(&mut self) {
        self.patches = PatchCache::default();
    }
}

#[derive(Clone, Debug)]
pub enum Curve {
    /// Unit direction; parameter is arc length from p.
    Line { p: P3, d: P3 },
    Circle { ax: Ax, r: f64 },
    /// a ≥ b, a along ax.x.
    Ellipse { ax: Ax, a: f64, b: f64 },
    Nurbs(Shared<Nurbs>),
}

impl Curve {
    /// The curve under a rigid motion (same parametrisation).
    pub fn moved(&self, m: &Motion) -> Curve {
        match self {
            Curve::Line { p, d } => Curve::Line { p: (m.pt)(*p), d: (m.dir)(*d) },
            Curve::Circle { ax, r } => Curve::Circle { ax: ax.moved(m), r: *r },
            Curve::Ellipse { ax, a, b } => Curve::Ellipse { ax: ax.moved(m), a: *a, b: *b },
            Curve::Nurbs(n) => Curve::Nurbs(Shared::new(Nurbs { kn: n.kn.clone(), pw: moved_pw(&n.pw, m), rational: n.rational, periodic: n.periodic, spans: SpanCache::default() })),
        }
    }
    pub fn d1(&self, t: f64) -> (P3, P3) {
        match self {
            Curve::Line { p, d } => (madd(*p, *d, t), *d),
            Curve::Circle { ax, r } => {
                let (s, c) = t.sin_cos();
                (add(ax.o, add(mul(ax.x, r * c), mul(ax.y, r * s))), add(mul(ax.x, -r * s), mul(ax.y, r * c)))
            }
            Curve::Ellipse { ax, a, b } => {
                let (s, c) = t.sin_cos();
                (add(ax.o, add(mul(ax.x, a * c), mul(ax.y, b * s))), add(mul(ax.x, -a * s), mul(ax.y, b * c)))
            }
            Curve::Nurbs(n) if n.periodic => {
                let (a, b) = n.kn.domain();
                n.d1(a + (t - a).rem_euclid(b - a))
            }
            Curve::Nurbs(n) => n.d1(t),
        }
    }
    pub fn at(&self, t: f64) -> P3 { self.d1(t).0 }
    pub fn period(&self) -> Option<f64> {
        match self {
            Curve::Circle { .. } | Curve::Ellipse { .. } => Some(TAU),
            Curve::Nurbs(n) if n.periodic => {
                let (a, b) = n.kn.domain();
                Some(b - a)
            }
            _ => None,
        }
    }
    pub fn domain(&self) -> (f64, f64) {
        match self {
            Curve::Line { .. } => (f64::NEG_INFINITY, f64::INFINITY),
            Curve::Circle { .. } | Curve::Ellipse { .. } => (0.0, TAU),
            Curve::Nurbs(n) => n.kn.domain(),
        }
    }
    /// Parameter of the point of the curve nearest p (near `hint` for periodic curves).
    pub fn project(&self, p: P3, hint: Option<f64>) -> f64 {
        let near = |t: f64| match hint {
            Some(h) => t + TAU * ((h - t) / TAU).round(),
            None => t.rem_euclid(TAU),
        };
        match self {
            Curve::Line { p: o, d } => dot(sub(p, *o), *d),
            Curve::Circle { ax, .. } => {
                let q = ax.local(p);
                near(q[1].atan2(q[0]))
            }
            Curve::Ellipse { ax, a, b } => {
                let q = ax.local(p);
                let t0 = (q[1] / b).atan2(q[0] / a);
                let t = self.newton(p, t0, None);
                let (c, d) = self.d1(t);
                if (dot(sub(p, c), d) / dot(d, d)).abs() < 1e-9 && (t - t0).abs() < 1.0 {
                    return near(t);
                }
                // That way runs apart where p is farther off than the curve is round there. In the
                // quarter p lies in, the distance has one least place.
                let (x, y) = (a * q[0].abs(), b * q[1].abs());
                let (mut lo, mut hi) = (0.0f64, std::f64::consts::FRAC_PI_2);
                for _ in 0..60 {
                    let m = 0.5 * (lo + hi);
                    let (s, c) = m.sin_cos();
                    if (b * b - a * a) * s * c + x * s - y * c < 0.0 { lo = m } else { hi = m }
                }
                let m = 0.5 * (lo + hi);
                let m = if q[0] < 0.0 { std::f64::consts::PI - m } else { m };
                near(if q[1] < 0.0 { -m } else { m })
            }
            Curve::Nurbs(n) => {
                let (a, b) = n.kn.domain();
                let t0 = match hint {
                    Some(h) => h,
                    None => {
                        let feet = n.spans.feet.get_or_init(|| self.samples(n));
                        a + (b - a) * feet.nearest(p) as f64 / (feet.p.len() - 1) as f64
                    }
                };
                self.newton(p, t0, Some((a, b)))
            }
        }
    }
    /// Points of a spline at even steps, eight for each pole.
    fn samples(&self, n: &Nurbs) -> Box<Feet> {
        let (a, b) = n.kn.domain();
        let m = 8 * n.pw.len().max(4);
        Box::new(Feet::new((0..=m).map(|i| self.at(a + (b - a) * i as f64 / m as f64)).collect()))
    }
    fn newton(&self, p: P3, mut t: f64, dom: Option<(f64, f64)>) -> f64 {
        for _ in 0..30 {
            let (c, d) = self.d1(t);
            let dd = dot(d, d);
            if dd == 0.0 {
                break;
            }
            let step = dot(sub(p, c), d) / dd;
            t += step;
            if let Some((a, b)) = dom {
                t = t.clamp(a, b);
            }
            if step.abs() < 1e-15 * (1.0 + t.abs()) {
                break;
            }
        }
        t
    }
    /// The curve under a rigid map given by a point map and a vector map.
    pub fn mapped(&self, fp: &dyn Fn(P3) -> P3, fv: &dyn Fn(P3) -> P3) -> Curve {
        let mx = |ax: &Ax| Ax { o: fp(ax.o), z: fv(ax.z), x: fv(ax.x), y: fv(ax.y) };
        match self {
            Curve::Line { p, d } => Curve::Line { p: fp(*p), d: fv(*d) },
            Curve::Circle { ax, r } => Curve::Circle { ax: mx(ax), r: *r },
            Curve::Ellipse { ax, a, b } => Curve::Ellipse { ax: mx(ax), a: *a, b: *b },
            Curve::Nurbs(n) => {
                let mut m = (**n).clone();
                for q in m.pw.iter_mut() {
                    let w = q[3];
                    let p = fp([q[0] / w, q[1] / w, q[2] / w]);
                    *q = [p[0] * w, p[1] * w, p[2] * w, w];
                }
                Curve::Nurbs(Shared::new(m))
            }
        }
    }
}

fn section_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_SECTION_START").is_none())
}

#[derive(Clone, Debug)]
pub enum Surface {
    Plane(Ax),
    Cyl(Ax, f64),
    /// Reference radius at the frame origin, semi-angle.
    Cone(Ax, f64, f64),
    Sphere(Ax, f64),
    Torus(Ax, f64, f64),
    Nurbs(Shared<NurbsS>),
    /// Basis curve (u) swept along unit direction (v).
    Extrusion(Box<Curve>, P3),
    /// Basis curve (v) turned about the axis through o along unit a (u).
    Revolution(Box<Curve>, P3, P3),
}

/// The same numbers, bit for bit.
fn same_numbers<const N: usize>(a: &[[f64; N]], b: &[[f64; N]]) -> bool {
    a.len() == b.len() && a.iter().flatten().zip(b.iter().flatten()).all(|(x, y)| x.to_bits() == y.to_bits())
}

impl Ax {
    fn is(&self, b: &Ax) -> bool {
        same_numbers(&[self.o, self.z, self.x, self.y], &[b.o, b.z, b.x, b.y])
    }
}

impl Knots {
    fn is(&self, b: &Knots) -> bool {
        self.deg == b.deg && self.k.len() == b.k.len() && self.k.iter().zip(&b.k).all(|(x, y)| x.to_bits() == y.to_bits())
    }
}

impl Curve {
    /// Whether both are written down with the same numbers.
    pub fn is(&self, b: &Curve) -> bool {
        match (self, b) {
            (Curve::Line { p, d }, Curve::Line { p: q, d: e }) => same_numbers(&[*p, *d], &[*q, *e]),
            (Curve::Circle { ax, r }, Curve::Circle { ax: x, r: q }) => ax.is(x) && same_numbers(&[[*r]], &[[*q]]),
            (Curve::Ellipse { ax, a, b }, Curve::Ellipse { ax: x, a: c, b: d }) => ax.is(x) && same_numbers(&[[*a, *b]], &[[*c, *d]]),
            (Curve::Nurbs(m), Curve::Nurbs(n)) => m.copies(n) || m.rational == n.rational && m.periodic == n.periodic && m.kn.is(&n.kn) && same_numbers(&m.pw, &n.pw),
            _ => false,
        }
    }
}

impl Surface {
    /// Whether both are written down with the same numbers.
    pub fn is(&self, b: &Surface) -> bool {
        use Surface::*;
        match (self, b) {
            (Plane(x), Plane(y)) => x.is(y),
            (Cyl(x, p), Cyl(y, q)) | (Sphere(x, p), Sphere(y, q)) => x.is(y) && same_numbers(&[[*p]], &[[*q]]),
            (Cone(x, p, u), Cone(y, q, v)) | (Torus(x, p, u), Torus(y, q, v)) => x.is(y) && same_numbers(&[[*p, *u]], &[[*q, *v]]),
            (Nurbs(m), Nurbs(n)) => {
                m.copies(n) || (m.rational, m.uclosed, m.vclosed) == (n.rational, n.uclosed, n.vclosed) && m.ku.is(&n.ku) && m.kv.is(&n.kv) && same_numbers(&m.pw, &n.pw)
            }
            (Extrusion(c, d), Extrusion(e, f)) => c.is(e) && same_numbers(&[*d], &[*f]),
            (Revolution(c, o, z), Revolution(e, p, y)) => c.is(e) && same_numbers(&[*o, *z], &[*p, *y]),
            _ => false,
        }
    }
    /// The surface under a rigid motion (same parametrisation).
    pub fn moved(&self, m: &Motion) -> Surface {
        match self {
            Surface::Plane(a) => Surface::Plane(a.moved(m)),
            Surface::Cyl(a, r) => Surface::Cyl(a.moved(m), *r),
            Surface::Cone(a, r, g) => Surface::Cone(a.moved(m), *r, *g),
            Surface::Sphere(a, r) => Surface::Sphere(a.moved(m), *r),
            Surface::Torus(a, r1, r2) => Surface::Torus(a.moved(m), *r1, *r2),
            Surface::Nurbs(n) => Surface::Nurbs(Shared::new(NurbsS { ku: n.ku.clone(), kv: n.kv.clone(), pw: moved_pw(&n.pw, m), rational: n.rational, uclosed: n.uclosed, vclosed: n.vclosed, patches: PatchCache::default() })),
            Surface::Extrusion(c, d) => Surface::Extrusion(Box::new(c.moved(m)), (m.dir)(*d)),
            Surface::Revolution(c, o, a) => Surface::Revolution(Box::new(c.moved(m)), (m.pt)(*o), (m.dir)(*a)),
        }
    }
    pub fn d1(&self, u: f64, v: f64) -> (P3, P3, P3) {
        match self {
            Surface::Plane(a) => (add(a.o, add(mul(a.x, u), mul(a.y, v))), a.x, a.y),
            Surface::Cyl(a, r) => {
                let (s, c) = u.sin_cos();
                let e = add(mul(a.x, c), mul(a.y, s));
                let de = add(mul(a.x, -s), mul(a.y, c));
                (add(add(a.o, mul(e, *r)), mul(a.z, v)), mul(de, *r), a.z)
            }
            Surface::Cone(a, r, ang) => {
                let (s, c) = u.sin_cos();
                let e = add(mul(a.x, c), mul(a.y, s));
                let de = add(mul(a.x, -s), mul(a.y, c));
                let (sa, ca) = ang.sin_cos();
                let rr = r + v * sa;
                (add(add(a.o, mul(e, rr)), mul(a.z, v * ca)), mul(de, rr), add(mul(e, sa), mul(a.z, ca)))
            }
            Surface::Sphere(a, r) => {
                let (s, c) = u.sin_cos();
                let (sv, cv) = v.sin_cos();
                let e = add(mul(a.x, c), mul(a.y, s));
                let de = add(mul(a.x, -s), mul(a.y, c));
                (add(a.o, mul(add(mul(e, cv), mul(a.z, sv)), *r)), mul(de, r * cv), mul(add(mul(e, -sv), mul(a.z, cv)), *r))
            }
            Surface::Torus(a, rr, r) => {
                let (s, c) = u.sin_cos();
                let (sv, cv) = v.sin_cos();
                let e = add(mul(a.x, c), mul(a.y, s));
                let de = add(mul(a.x, -s), mul(a.y, c));
                let k = rr + r * cv;
                (add(add(a.o, mul(e, k)), mul(a.z, r * sv)), mul(de, k), add(mul(e, -r * sv), mul(a.z, r * cv)))
            }
            Surface::Nurbs(n) => n.d1(u, v),
            Surface::Extrusion(c, d) => {
                let (p, dp) = c.d1(u);
                (madd(p, *d, v), dp, *d)
            }
            Surface::Revolution(c, o, a) => {
                let (p, dp) = c.d1(v);
                let w = sub(p, *o);
                let q = add(*o, rotv(w, *a, u));
                (q, cross(*a, sub(q, *o)), rotv(dp, *a, u))
            }
        }
    }
    pub fn at(&self, u: f64, v: f64) -> P3 {
        match self {
            Surface::Nurbs(n) => n.at(u, v),
            _ => self.d1(u, v).0,
        }
    }
    pub fn normal(&self, u: f64, v: f64) -> P3 {
        let (_, a, b) = self.d1(u, v);
        cross(a, b)
    }
    pub fn uperiod(&self) -> Option<f64> {
        match self {
            Surface::Nurbs(n) if n.uclosed => {
                let (a, b) = n.ku.domain();
                Some(b - a)
            }
            Surface::Cyl(..) | Surface::Cone(..) | Surface::Sphere(..) | Surface::Torus(..) | Surface::Revolution(..) => Some(TAU),
            Surface::Extrusion(c, _) => c.period(),
            _ => None,
        }
    }
    pub fn vperiod(&self) -> Option<f64> {
        match self {
            Surface::Nurbs(n) if n.vclosed => {
                let (a, b) = n.kv.domain();
                Some(b - a)
            }
            Surface::Torus(..) => Some(TAU),
            Surface::Revolution(c, ..) => c.period(),
            _ => None,
        }
    }
    /// Parameter domain (infinite where unbounded).
    pub fn domain(&self) -> ([f64; 2], [f64; 2]) {
        let inf = [f64::NEG_INFINITY, f64::INFINITY];
        match self {
            Surface::Plane(_) => (inf, inf),
            Surface::Cyl(..) | Surface::Cone(..) => ([0.0, TAU], inf),
            Surface::Sphere(..) => ([0.0, TAU], [-PI / 2.0, PI / 2.0]),
            Surface::Torus(..) => ([0.0, TAU], [0.0, TAU]),
            Surface::Nurbs(n) => {
                let (a, b) = n.ku.domain();
                let (c, d) = n.kv.domain();
                ([a, b], [c, d])
            }
            Surface::Extrusion(c, _) => {
                let (a, b) = c.domain();
                ([a, b], inf)
            }
            Surface::Revolution(c, ..) => {
                let (a, b) = c.domain();
                ([0.0, TAU], [a, b])
            }
        }
    }
    /// Parameters of the surface point nearest p, near `hint` where given (periodic parameters
    /// are unwrapped toward it; at singular points the hint's u is kept).
    pub fn invert(&self, p: P3, hint: Option<P2>) -> P2 {
        let near = |x: f64, h: Option<f64>| match h {
            Some(h) => x + TAU * ((h - x) / TAU).round(),
            None => x.rem_euclid(TAU),
        };
        let hu = hint.map(|h| h[0]);
        let hv = hint.map(|h| h[1]);
        match self {
            Surface::Plane(a) => {
                let q = a.local(p);
                [q[0], q[1]]
            }
            Surface::Cyl(a, _) => {
                let q = a.local(p);
                [near(q[1].atan2(q[0]), hu), q[2]]
            }
            Surface::Cone(a, r, ang) => {
                let q = a.local(p);
                let (sa, ca) = ang.sin_cos();
                let rho = (q[0] * q[0] + q[1] * q[1]).sqrt();
                // Nearest point on the generator line in the half-plane of p.
                let v = (rho - r) * sa + q[2] * ca;
                let rr = r + v * sa;
                // Within the modelling tolerance of the apex the angle is the hint's.
                let u = if rho < 1e-7 || rr.abs() < 1e-7 { hu.unwrap_or(0.0) } else { near(q[1].atan2(q[0]), hu) };
                [u, v]
            }
            Surface::Sphere(a, _) => {
                let q = a.local(p);
                let rho = (q[0] * q[0] + q[1] * q[1]).sqrt();
                let v = q[2].atan2(rho);
                let u = if rho < 1e-7 { hu.unwrap_or(0.0) } else { near(q[1].atan2(q[0]), hu) };
                [u, v]
            }
            Surface::Torus(a, rr, _) => {
                let q = a.local(p);
                let rho = (q[0] * q[0] + q[1] * q[1]).sqrt();
                [near(q[1].atan2(q[0]), hu), near(q[2].atan2(rho - rr), hv)]
            }
            _ => self.invert_numeric(p, hint),
        }
    }
    /// The parameters of p from the hint h, with the surface points at h and at the result
    /// (numerically inverted surfaces take both from the Newton iteration: the first at h, the
    /// last from the converged step, first order in a step below 1e-11).
    pub fn invert_at(&self, p: P3, h: P2) -> (P2, P3, P3) {
        match self {
            Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Sphere(..) | Surface::Torus(..) => {
                let uv = self.invert(p, Some(h));
                (uv, self.at(h[0], h[1]), self.at(uv[0], uv[1]))
            }
            _ => {
                let (uv, first, last) = self.invert_numeric_pts(p, Some(h));
                let first = first.unwrap_or_else(|| self.at(h[0], h[1]));
                let last = last.unwrap_or_else(|| self.at(uv[0], uv[1]));
                (uv, first, last)
            }
        }
    }
    /// The surface point at q, and the distance from it to the foot point of p (the projection of
    /// p onto the surface, found from q): how far q is from where p projects. Away from `tol`
    /// (below half or above twice) one Gauss-Newton step from q gives that distance to a relative
    /// error of about |p - s(q)| times the curvature, which cannot change which side of `tol` it
    /// is on; near `tol`, at a domain bound or a singular point, the projection is solved fully.
    pub fn fit_at(&self, p: P3, q: P2, tol: f64) -> (P3, f64) {
        if let Surface::Nurbs(_) | Surface::Extrusion(..) | Surface::Revolution(..) = self {
            if fit_fast() {
                let (s, a, b) = self.d1(q[0], q[1]);
                let r = sub(p, s);
                let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
                let det = aa * bb - ab * ab;
                if det > 1e-12 * aa * bb && det > 0.0 {
                    let (ra, rb) = (dot(r, a), dot(r, b));
                    let (mut x, mut y) = ((ra * bb - rb * ab) / det, (aa * rb - ab * ra) / det);
                    // The first step of invert_numeric_pts, with its handling of a domain bound:
                    // clamped there, and the step along the other direction alone.
                    let (du, dv) = self.domain();
                    let (up, vp) = (self.uperiod().is_some(), self.vperiod().is_some());
                    let clamp = |t: f64, d: [f64; 2], per: bool| if per || !d[0].is_finite() { t } else { t.clamp(d[0], d[1]) };
                    let (u1, v1) = (clamp(q[0] + x, du, up), clamp(q[1] + y, dv, vp));
                    let (cu, cv) = (u1 != q[0] + x, v1 != q[1] + y);
                    let ok = if cu && cv {
                        false
                    } else if cv {
                        x = clamp(q[0] + ra / aa, du, up) - q[0];
                        y = v1 - q[1];
                        true
                    } else if cu {
                        x = u1 - q[0];
                        y = clamp(q[1] + rb / bb, dv, vp) - q[1];
                        true
                    } else {
                        true
                    };
                    let step3 = len(add(mul(a, x), mul(b, y)));
                    if ok && (step3 < 0.5 * tol || step3 > 2.0 * tol) {
                        return (s, step3);
                    }
                }
            }
        }
        let (_, sq, sp) = self.invert_at(p, q);
        (sq, dist(sq, sp))
    }
    /// Whether the start of a projection comes from the section of a sweep.
    fn has_section(&self) -> bool {
        let (Surface::Extrusion(c, _) | Surface::Revolution(c, ..)) = self else { return false };
        match **c {
            Curve::Nurbs(_) => true,
            Curve::Circle { .. } | Curve::Ellipse { .. } => !crate::budget::env_on!("BZK_NO_ROUND_SECTION"),
            _ => false,
        }
    }
    /// Parameters near the foot of p on a swept or turned curve: of the section's samples the one
    /// nearest p as the sweep carries it, so a section of many bends starts on the right one.
    fn start_on_section(&self, p: P3) -> P2 {
        let (Surface::Extrusion(c, _) | Surface::Revolution(c, ..)) = self else { return [0.0; 2] };
        let round;
        let ((a, b), feet): (_, &[P3]) = match &**c {
            Curve::Nurbs(n) => (n.kn.domain(), &n.spans.feet.get_or_init(|| c.samples(n)).p),
            _ => {
                let (a, b) = c.domain();
                round = std::array::from_fn::<P3, 33, _>(|i| c.at(a + (b - a) * i as f64 / 32.0));
                ((a, b), &round)
            }
        };
        let at = |i: usize| a + (b - a) * i as f64 / (feet.len() - 1) as f64;
        let nearest = |off: &dyn Fn(P3) -> f64| (0..feet.len()).map(|i| (off(feet[i]), i)).min_by(|x, y| x.0.total_cmp(&y.0)).map_or(0, |x| x.1);
        match self {
            Surface::Extrusion(_, d) => {
                let dd = dot(*d, *d);
                let i = nearest(&|q| { let r = sub(p, q); dot(r, r) - dot(r, *d).powi(2) / dd });
                [at(i), dot(sub(p, feet[i]), *d) / dd]
            }
            Surface::Revolution(_, o, z) => {
                let part = |q: P3| { let w = sub(q, *o); let h = dot(w, *z); (h, madd(w, *z, -h)) };
                let (h, r) = part(p);
                // The section may cross the axis: it is met on either side of it.
                let i = nearest(&|q| { let (k, s) = part(q); (h - k).powi(2) + (len(r) - len(s)).powi(2) });
                let (_, s) = part(feet[i]);
                [dot(cross(s, r), *z).atan2(dot(s, r)).rem_euclid(TAU), at(i)]
            }
            _ => [0.0; 2],
        }
    }
    fn invert_numeric(&self, p: P3, hint: Option<P2>) -> P2 {
        self.invert_numeric_pts(p, hint).0
    }
    fn invert_numeric_pts(&self, p: P3, hint: Option<P2>) -> (P2, Option<P3>, Option<P3>) {
        let (du, dv) = self.domain();
        let clampd = |x: f64, d: [f64; 2]| x.clamp(d[0], d[1]);
        let finite = |d: [f64; 2], c: f64| if d[0].is_finite() { d } else { [c - 1.0, c + 1.0] };
        let start = match hint {
            Some(h) => h,
            None if section_on() && self.has_section() => self.start_on_section(p),
            None => {
                // Grid search over the domain (for infinite directions, around the projection).
                let (du2, dv2) = match self {
                    Surface::Extrusion(c, d) => {
                        let (a, b) = c.domain();
                        let du2 = if a.is_finite() { [a, b] } else { let t = c.project(p, None); [t - 1.0, t + 1.0] };
                        let t = clampd(c.project(p, None), du2);
                        let v = dot(sub(p, c.at(t)), *d);
                        (du2, [v - 1.0, v + 1.0])
                    }
                    _ => (finite(du, 0.0), finite(dv, 0.0)),
                };
                if count_on() {
                    GRID_SEARCHES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                }
                // A B-spline surface of many knot spans (a thread winding many times) gets at least
                // four samples per span, so the start lies on the right turn.
                let steps = |n: &NurbsS| {
                    if !span_grid_on() {
                        return (24, 24);
                    }
                    let spans = |k: &Knots| { let (a, b) = k.domain(); k.distinct().0.iter().filter(|&&x| x > a && x <= b).count().max(1) };
                    let (mut mu, mut mv) = ((4 * spans(&n.ku)).max(24), (4 * spans(&n.kv)).max(24));
                    while mu * mv > 40_000 {
                        if mu >= mv { mu = (mu / 2).max(24) } else { mv = (mv / 2).max(24) }
                        if mu == 24 && mv == 24 { break; }
                    }
                    (mu, mv)
                };
                let along = |d: [f64; 2], k: usize, m: usize| d[0] + (d[1] - d[0]) * k as f64 / m as f64;
                if let Surface::Nurbs(n) = self {
                    let feet = n.patches.feet.get_or_init(|| {
                        let (mu, mv) = steps(n);
                        Box::new(Feet::over(n.lattice(&(0..=mu).map(|i| along(du2, i, mu)).collect::<Vec<_>>(), &(0..=mv).map(|j| along(dv2, j, mv)).collect::<Vec<_>>()), (mu, mv)))
                    });
                    let (k, (mu, mv)) = (feet.nearest(p), feet.steps);
                    [along(du2, k / (mv + 1), mu), along(dv2, k % (mv + 1), mv)]
                } else {
                    let mut best = (f64::INFINITY, [du2[0], dv2[0]]);
                    for i in 0..=24 {
                        for j in 0..=24 {
                            let uv = [along(du2, i, 24), along(dv2, j, 24)];
                            let d = dist(self.at(uv[0], uv[1]), p);
                            if d < best.0 {
                                best = (d, uv);
                            }
                        }
                    }
                    best.1
                }
            }
        };
        let (up, vp) = (self.uperiod().is_some(), self.vperiod().is_some());
        if count_on() {
            INVERTS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
        let mut uv = start;
        let mut first: Option<P3> = None;
        let mut last: Option<P3> = None;
        // The steps below leave out the surface's curvature (r . S_uu and so on), so away from
        // the surface they close in by a constant factor only. Once they do so steadily, what the
        // gradient (r . S_u, r . S_v) changed by over the last step gives the missing term (a
        // symmetric rank one update e of the matrix).
        let quick = !crate::budget::env_on!("BZK_NO_FOOT_SECANT");
        let mut e = [0.0f64; 3];
        let mut before: Option<(P2, P2, f64)> = None;
        // The same along a bound of the domain: direction, bound, parameter, gradient.
        let mut on_bound: Option<(usize, f64, f64, f64)> = None;
        // A step that led farther from p is halved (at most three times in a row): without it the
        // search jumps about on a thread whose axis p is near, turns away each time.
        let mut from: Option<(P2, f64)> = None;
        let mut halved = 0;
        for _it in 0..40 {
            if count_on() {
                ITERS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            }
            let (s, a, b) = self.d1(uv[0], uv[1]);
            if _it == 0 {
                first = Some(s);
            }
            let r = sub(p, s);
            if let Some((uv0, d0)) = from.filter(|_| quick) {
                if halved < 3 && len(r) > d0 * (1.0 + 1e-6) + 1e-9 {
                    halved += 1;
                    uv = [0.5 * (uv[0] + uv0[0]), 0.5 * (uv[1] + uv0[1])];
                    continue;
                }
            }
            halved = 0;
            from = Some((uv, len(r)));
            let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
            let (ra, rb) = (dot(r, a), dot(r, b));
            let det = aa * bb - ab * ab;
            let (x, y) = if det.abs() > 1e-24 * aa.max(bb).max(1e-300).powi(2) {
                ((ra * bb - rb * ab) / det, (aa * rb - ab * ra) / det)
            } else if aa >= bb && aa > 0.0 {
                (ra / aa, 0.0)
            } else if bb > 0.0 {
                (0.0, rb / bb)
            } else {
                (0.0, 0.0)
            };
            let mut x = x;
            let mut y = y;
            if let Some((uv0, g0, s0)) = before.filter(|_| quick) {
                let (p, q) = (uv[0] - uv0[0], uv[1] - uv0[1]);
                let z = [g0[0] - ra - ((aa + e[0]) * p + (ab + e[1]) * q), g0[1] - rb - ((ab + e[1]) * p + (bb + e[2]) * q)];
                let zs = z[0] * p + z[1] * q;
                if zs.abs() > 1e-8 * (z[0] * z[0] + z[1] * z[1]).sqrt() * (p * p + q * q).sqrt() {
                    e = [e[0] + z[0] * z[0] / zs, e[1] + z[0] * z[1] / zs, e[2] + z[1] * z[1] / zs];
                }
                let plain = len(add(mul(a, x), mul(b, y)));
                let (h0, h1, h2) = (aa + e[0], ab + e[1], bb + e[2]);
                let d = h0 * h2 - h1 * h1;
                if plain < 0.7 * s0 && h0 > 0.2 * aa && h2 > 0.2 * bb && d > 0.1 * det && det > 1e-12 * aa * bb {
                    let w = ((ra * h2 - rb * h1) / d, (h0 * rb - h1 * ra) / d);
                    if len(add(mul(a, w.0), mul(b, w.1))) < 4.0 * plain {
                        (x, y) = w;
                    }
                }
            }
            // Beside the axis of a turned surface one turn takes no way at all: never on by more than half of it.
            for (d, per) in [(&mut x, self.uperiod()), (&mut y, self.vperiod())] {
                if let Some(t) = per {
                    *d = d.clamp(-0.5 * t, 0.5 * t);
                }
            }
            let old = uv;
            uv[0] += x;
            uv[1] += y;
            let mut cu = false;
            let mut cv = false;
            if !up && du[0].is_finite() {
                let c = clampd(uv[0], du);
                cu = c != uv[0];
                uv[0] = c;
            }
            if !vp && dv[0].is_finite() {
                let c = clampd(uv[1], dv);
                cv = c != uv[1];
                uv[1] = c;
            }
            // At a domain bound the step along the other direction alone (the nearest point on
            // the boundary curve).
            let mut along = |k: usize, g: f64, gg: f64| -> f64 {
                let (at, x) = (uv[1 - k], old[k]);
                let mut step = g / gg;
                if quick {
                    if let Some((_, _, x0, g0)) = on_bound.filter(|o| o.0 == k && o.1 == at && o.2 != x) {
                        let slope = (g - g0) / (x - x0);
                        if slope < -0.2 * gg {
                            step = -g / slope;
                        }
                    }
                    on_bound = (old[1 - k] == at).then_some((k, at, x, g));
                }
                x + step
            };
            if cv && !cu && aa > 0.0 {
                uv[0] = along(0, ra, aa);
                if !up && du[0].is_finite() {
                    uv[0] = clampd(uv[0], du);
                }
            } else if cu && !cv && bb > 0.0 {
                uv[1] = along(1, rb, bb);
                if !vp && dv[0].is_finite() {
                    uv[1] = clampd(uv[1], dv);
                }
            }
            // Converged when the step taken moves the surface point by less than 1e-11 (mm).
            let (x, y) = (uv[0] - old[0], uv[1] - old[1]);
            let step3 = len(add(mul(a, x), mul(b, y)));
            before = if cu || cv { None } else { Some((old, [ra, rb], step3)) };
            if _it >= 37 && crate::budget::env_on!("BZK_DBGINV") {
                eprintln!("inv it {} uv {:?} step {:?} step3 {:e} r {:e} dom {:?} {:?}", _it, uv, [x, y], step3, len(r), du, dv);
            }
            if step3 < 1e-11 || x.abs() + y.abs() < 1e-15 * (1.0 + uv[0].abs() + uv[1].abs()) {
                last = Some(add(s, add(mul(a, x), mul(b, y))));
                break;
            }
        }
        (uv, first, last)
    }
}

fn span_grid_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_SPAN_GRID").is_none())
}

fn fit_fast() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_FIT_FAST").is_none())
}

fn pc_pole_div() -> usize {
    static G: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var("BZK_PC_DIV").ok().and_then(|x| x.parse().ok()).unwrap_or(1).max(1))
}

pub static GRID_SEARCHES: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
pub static INVERTS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
pub static ITERS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
pub fn count_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_COUNT").is_some())
}

/// A parameter curve of an edge on a face, in the edge's parameter.
#[derive(Clone, Debug)]
pub enum PCurve {
    Line { o: P2, d: P2 },
    /// Cubic C1 Hermite pieces in Bezier form: piece k spans [knots[k], knots[k+1]] with poles
    /// 3k..=3k+3.
    Spline { knots: Shared<Vec<f64>>, poles: Shared<Vec<P2>> },
    /// o + d t + x cos t + y sin t: exact images of circles and ellipses on planes and of plane
    /// sections of cylinders (u affine, v a sinusoid).
    Trig { o: P2, d: P2, x: P2, y: P2 },
}

impl PCurve {
    pub fn at(&self, t: f64) -> P2 {
        match self {
            PCurve::Line { o, d } => [o[0] + d[0] * t, o[1] + d[1] * t],
            PCurve::Trig { o, d, x, y } => {
                let (sn, cs) = t.sin_cos();
                [o[0] + d[0] * t + x[0] * cs + y[0] * sn, o[1] + d[1] * t + x[1] * cs + y[1] * sn]
            }
            PCurve::Spline { knots, poles, .. } => {
                // Piece k covers [knots[k], knots[k+1]] with poles 2k+0..2k+3 as a Bezier segment.
                let n = knots.len() - 1;
                let k = match knots.binary_search_by(|x| x.partial_cmp(&t).unwrap()) {
                    Ok(i) => i.min(n - 1),
                    Err(i) => i.saturating_sub(1).min(n - 1),
                };
                let s = (t - knots[k]) / (knots[k + 1] - knots[k]);
                let (b0, b1, b2, b3) = (poles[3 * k], poles[3 * k + 1], poles[3 * k + 2], poles[3 * k + 3]);
                let q = 1.0 - s;
                let f = |i: usize| q * q * q * b0[i] + 3.0 * q * q * s * b1[i] + 3.0 * q * s * s * b2[i] + s * s * s * b3[i];
                [f(0), f(1)]
            }
        }
    }
    /// The same curve with its parameter counted from t0.
    pub(crate) fn from_parameter(&self, t0: f64) -> PCurve {
        match self {
            PCurve::Line { o, d } => PCurve::Line { o: [o[0] + d[0] * t0, o[1] + d[1] * t0], d: *d },
            PCurve::Trig { o, d, x, y } => {
                let (s, c) = t0.sin_cos();
                PCurve::Trig { o: [o[0] + d[0] * t0, o[1] + d[1] * t0], d: *d, x: [x[0] * c + y[0] * s, x[1] * c + y[1] * s], y: [y[0] * c - x[0] * s, y[1] * c - x[1] * s] }
            }
            PCurve::Spline { knots, poles } => PCurve::Spline { knots: knots.iter().map(|k| k - t0).collect(), poles: poles.clone() },
        }
    }
    pub fn shifted(&self, du: f64, dv: f64) -> PCurve {
        match self {
            PCurve::Line { o, d } => PCurve::Line { o: [o[0] + du, o[1] + dv], d: *d },
            PCurve::Trig { o, d, x, y } => PCurve::Trig { o: [o[0] + du, o[1] + dv], d: *d, x: *x, y: *y },
            PCurve::Spline { knots, poles } => PCurve::Spline { knots: knots.clone(), poles: poles.iter().map(|p| [p[0] + du, p[1] + dv]).collect() },
        }
    }
}

/// Parameter curve of curve c over [t0, t1] on surface s, and the largest distance found between
/// the curve and the surface along it (the edge needs at least that tolerance). `tol` is the fit
/// target; `start` an optional parameter hint at t0.
pub fn pcurve(c: &Curve, t0: f64, t1: f64, s: &Surface, tol: f64, start: Option<P2>) -> (PCurve, f64) {
    if exact_pc_on() {
        if let Some(r) = pcurve_exact(c, t0, t1, s, tol, start) {
            return r;
        }
    }
    let (pc, dev) = pcurve_fit(c, t0, t1, s, tol, start);
    let dev = if dev.is_finite() && between_on() { dev.max(dev_between(c, t0, t1, s, &pc)) } else { dev };
    (pc, dev)
}

fn between_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_BETWEEN").is_none())
}

/// The distance between a curve and its parameter curve on a spline surface, at places that
/// follow no pattern. The fit's own samples lie at regular fractions, where a surface that is
/// itself fitted to the curve in equal pieces can meet it exactly and stray between them.
fn dev_between(c: &Curve, t0: f64, t1: f64, s: &Surface, pc: &PCurve) -> f64 {
    let Surface::Nurbs(ns) = s else { return 0.0 };
    // Two a piece of the surface along the way, at least 16.
    let (a, b) = (pc.at(t0), pc.at(t1));
    let pieces = |k: &Knots, x: f64, y: f64| {
        let (lo, hi) = (x.min(y), x.max(y));
        k.k.windows(2).filter(|w| w[0] < w[1] && w[1] > lo && w[0] < hi).count()
    };
    let n = (2 * (pieces(&ns.ku, a[0], b[0]) + pieces(&ns.kv, a[1], b[1]))).clamp(16, 256);
    let mut m: f64 = 0.0;
    for k in 0..n {
        // Multiples of the golden ratio, modulo 1: evenly spread for every n.
        let t = t0 + (t1 - t0) * (0.5 + k as f64 * 0.618_033_988_749_894_9).fract();
        let q = pc.at(t);
        m = m.max(dist(c.at(t), s.at(q[0], q[1])));
    }
    // The largest value may lie between them.
    1.05 * m
}

fn exact_pc_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_EXACT_PC").is_none())
}

/// Parameter curves that are lines by construction: a line on a plane, a line along a ruling of a
/// cylinder or cone, a circle about the axis of a surface of revolution (cylinder, cone, sphere,
/// torus). Checked at three inner points against the curve; None leaves it to the fit.
fn pcurve_exact(c: &Curve, t0: f64, t1: f64, s: &Surface, tol: f64, start: Option<P2>) -> Option<(PCurve, f64)> {
    let dt = t1 - t0;
    if !(dt.abs() > 0.0) || !dt.is_finite() {
        return None;
    }
    let pc = match (c, s) {
        (Curve::Line { p, d }, Surface::Plane(a)) => {
            let q = sub(*p, a.o);
            PCurve::Line { o: [dot(q, a.x), dot(q, a.y)], d: [dot(*d, a.x), dot(*d, a.y)] }
        }
        (Curve::Line { d, .. }, Surface::Cyl(..) | Surface::Cone(..)) => {
            let inner = s.invert(c.at(t0 + 1e-3 * dt), start);
            let uv0 = s.invert(c.at(t0), Some(inner));
            let (_, _, sv) = s.d1(uv0[0], uv0[1]);
            let lv = len(sv);
            if !(lv > 0.0) {
                return None;
            }
            let sv = mul(sv, 1.0 / lv);
            if len(cross(*d, sv)) > 1e-12 {
                return None;
            }
            let k = dot(*d, sv) / lv;
            PCurve::Line { o: [uv0[0], uv0[1] - k * t0], d: [0.0, k] }
        }
        (Curve::Circle { ax, r }, Surface::Cyl(a, _) | Surface::Cone(a, _, _) | Surface::Sphere(a, _) | Surface::Torus(a, _, _)) => {
            let zz = dot(ax.z, a.z);
            if zz.abs() < 1.0 - 1e-12 || len(cross(sub(ax.o, a.o), a.z)) > 1e-12 * (1.0 + r) {
                return None;
            }
            let k = if zz > 0.0 { 1.0 } else { -1.0 };
            let inner = s.invert(c.at(t0 + 1e-3 * dt), start);
            let uv0 = s.invert(c.at(t0), Some(inner));
            PCurve::Line { o: [uv0[0] - k * t0, uv0[1]], d: [k, 0.0] }
        }
        (Curve::Circle { ax, r }, Surface::Plane(a)) => conic_on_plane(ax, *r, *r, a)?,
        (Curve::Ellipse { ax, a: ma, b: mb }, Surface::Plane(a)) => conic_on_plane(ax, *ma, *mb, a)?,
        (Curve::Ellipse { ax, a: ma, b: mb }, Surface::Cyl(a, r)) => {
            // A plane section of the cylinder: its projection across the axis is the cylinder's
            // circle, so u turns with t and v is a sinusoid.
            let (xa, yb) = (mul(ax.x, *ma), mul(ax.y, *mb));
            let px = [dot(xa, a.x), dot(xa, a.y)];
            let py = [dot(yb, a.x), dot(yb, a.y)];
            let c = sub(ax.o, a.o);
            let off = sub(c, mul(a.z, dot(c, a.z)));
            let lx = (px[0] * px[0] + px[1] * px[1]).sqrt();
            let ly = (py[0] * py[0] + py[1] * py[1]).sqrt();
            let cr = px[0] * py[1] - px[1] * py[0];
            let e = 1e-12 * (1.0 + r);
            if (lx - r).abs() > e || (ly - r).abs() > e || (px[0] * py[0] + px[1] * py[1]).abs() > e * r || len(off) > e {
                return None;
            }
            let k = if cr > 0.0 { 1.0 } else { -1.0 };
            let phi = px[1].atan2(px[0]);
            // The branch of u nearest the inverted start point.
            let inner = s.invert(c_at(c_ell(ax, *ma, *mb), t0 + 1e-3 * dt), start);
            let uv0 = s.invert(c_at(c_ell(ax, *ma, *mb), t0), Some(inner));
            let u0 = phi + k * t0;
            let m = ((uv0[0] - u0) / TAU).round();
            PCurve::Trig { o: [phi + m * TAU, dot(c, a.z)], d: [k, 0.0], x: [0.0, dot(xa, a.z)], y: [0.0, dot(yb, a.z)] }
        }
        _ => return None,
    };
    // Deviation of the curve from the surface (exactly linear or constant along these curves):
    // at the ends and three inner points; the parameter line must reproduce the curve there.
    let mut dev: f64 = 0.0;
    let mut gap: f64 = 0.0;
    for f in [0.0, 0.29, 0.5, 0.71, 1.0] {
        let t = t0 + dt * f;
        let q = pc.at(t);
        let ct = c.at(t);
        let sp = s.at(q[0], q[1]);
        let (_, su, sv) = s.d1(q[0], q[1]);
        let n = cross(su, sv);
        let ln = len(n);
        if !(ln > 0.0) {
            return None;
        }
        let w = sub(ct, sp);
        let off = dot(w, n) / ln;
        dev = dev.max(off.abs());
        gap = gap.max(len(sub(w, mul(n, off / ln))));
    }
    if gap > 0.1 * tol {
        return None;
    }
    Some((pc, dev))
}

fn c_ell(ax: &Ax, a: f64, b: f64) -> Curve { Curve::Ellipse { ax: *ax, a, b } }
fn c_at(c: Curve, t: f64) -> P3 { c.at(t) }

/// A circle or ellipse lying in a plane: its image in the plane's coordinates.
fn conic_on_plane(ax: &Ax, ma: f64, mb: f64, a: &Ax) -> Option<PCurve> {
    if dot(ax.z, a.z).abs() < 1.0 - 1e-12 {
        return None;
    }
    let q = sub(ax.o, a.o);
    let (xa, yb) = (mul(ax.x, ma), mul(ax.y, mb));
    Some(PCurve::Trig { o: [dot(q, a.x), dot(q, a.y)], d: [0.0, 0.0], x: [dot(xa, a.x), dot(xa, a.y)], y: [dot(yb, a.x), dot(yb, a.y)] })
}

fn more_rounds_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_MORE_ROUNDS").is_none())
}

fn pole_limit_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_POLE_LIMIT").is_none())
}

/// The parameters of a curve end lying on a singular point of the surface, as the limit of the
/// curve's own parameters there: None when the surface is regular at the end. `dt` points from the
/// end into the curve (its length the curve's parameter span); `near` is a parameter point of the
/// curve close to the end, a hint for the inversions. Only the free parameter (along the
/// collapsed line) is replaced; the limit must lie on the same collapsed line, at the end point.
fn singular_end_limit(c: &Curve, s: &Surface, te: f64, dt: f64, near: P2) -> Option<P2> {
    let pe = c.at(te);
    let uve = s.invert(pe, Some(near));
    let (sp, su, sv) = s.d1(uve[0], uve[1]);
    let (aa, bb) = (dot(su, su), dot(sv, sv));
    let free = if bb <= 1e-12 * aa { 1 } else if aa <= 1e-12 * bb { 0 } else { return None };
    // Two points inside the end, walking in from the neighbour so the inversion follows the curve.
    let mut h = near;
    let mut q = [[0.0; 2]; 2];
    for (k, f) in [1e-3, 1e-4, 1e-5].iter().enumerate() {
        h = s.invert(c.at(te + f * dt), Some(h));
        if k >= 1 {
            q[k - 1] = h;
        }
    }
    // Linear extrapolation in the curve parameter (points at 1e-4 and 1e-5 of the span).
    let lim = q[1][free] + (q[1][free] - q[0][free]) * (1e-5 / (1e-4 - 1e-5));
    let mut out = uve;
    out[free] = lim;
    // The limit must stay on the collapsed line: the same point in space.
    let scale = 1.0 + len(sp);
    if !(dist(s.at(out[0], out[1]), sp) <= 1e-9 * scale) || !lim.is_finite() {
        return None;
    }
    Some(out)
}

fn pcurve_fit(c: &Curve, t0: f64, t1: f64, s: &Surface, tol: f64, start: Option<P2>) -> (PCurve, f64) {
    // A first hint from a point just inside, so a singular end point (pole, apex) takes the u of
    // its neighbourhood.
    let inner = s.invert(c.at(t0 + 1e-3 * (t1 - t0)), start);
    let mut ts: Vec<f64> = Vec::new();
    let mut uvs: Vec<P2> = Vec::new();
    let n0 = match c {
        Curve::Line { .. } => 4,
        _ => ((t1 - t0).abs() / (PI / 8.0)).ceil().max(4.0) as usize,
    }
    .max(match c {
        Curve::Nurbs(n) => n.pw.len() / pc_pole_div(),
        _ => 0,
    });
    let mut h = inner;
    for i in 0..=n0 {
        let t = t0 + (t1 - t0) * i as f64 / n0 as f64;
        let p = c.at(t);
        let (mut uv, _, back) = s.invert_at(p, h);
        let miss = dist(back, p);
        if miss > 10.0 * tol.max(1e-7) {
            // A long step may have led to another bend of the surface: the nearest foot of all.
            let far = s.invert(p, None);
            if dist(s.at(far[0], far[1]), p) < 0.1 * miss {
                let near = |x: f64, h: f64, per: Option<f64>| per.map_or(x, |per| x + per * ((h - x) / per).round());
                uv = [near(far[0], h[0], s.uperiod()), near(far[1], h[1], s.vperiod())];
            }
        }
        ts.push(t);
        uvs.push(uv);
        h = uv;
    }
    // At an end on a singular point of the surface (a pole: one partial derivative vanishes) the
    // parameter along the collapsed line is free, and the inversion picks any value on it. The
    // curve's own limit is taken instead: extrapolated from two points just inside the end.
    if pole_limit_on() {
        for (e, sgn) in [(0usize, 1.0f64), (n0, -1.0)] {
            if let Some(q) = singular_end_limit(c, s, ts[e], sgn * (t1 - t0), uvs[if e == 0 { 1 } else { n0 - 1 }]) {
                uvs[e] = q;
            }
        }
    }
    // Affine in t? Then the parameter curve is a line, exactly.
    let (a, b) = (uvs[0], uvs[n0]);
    let dt = t1 - t0;
    let d = [(b[0] - a[0]) / dt, (b[1] - a[1]) / dt];
    let line = PCurve::Line { o: [a[0] - d[0] * t0, a[1] - d[1] * t0], d };
    let mut affine = true;
    let mut dev: f64 = 0.0;
    for k in 0..=2 * n0 {
        let t = t0 + dt * (k as f64 + 0.37) / (2 * n0 + 1) as f64;
        let q = line.at(t);
        let ct = c.at(t);
        let (sq, e) = s.fit_at(ct, q, tol);
        dev = dev.max(dist(sq, ct));
        if e > tol {
            affine = false;
            break;
        }
    }
    if affine {
        return (line, dev);
    }
    // Hermite pieces with derivatives from the surface Jacobian, refined until the midpoints fit.
    let span = t1 - t0;
    let deriv = |t: f64, uv: P2| -> Option<P2> {
        let (pc, dc) = c.d1(t);
        let (ps, su, sv) = s.d1(uv[0], uv[1]);
        let (aa0, ab0, bb0) = (dot(su, su), dot(su, sv), dot(sv, sv));
        if dist(pc, ps) > tol && aa0 * bb0 - ab0 * ab0 > 1e-12 * aa0 * bb0 {
            // Clearly off the surface (and not at a singular point): the derivative of the
            // projection, by central differences.
            let h = 1e-6 * span;
            let a = s.invert(c.at(t - h), Some(uv));
            let b = s.invert(c.at(t + h), Some(uv));
            return Some([(b[0] - a[0]) / (2.0 * h), (b[1] - a[1]) / (2.0 * h)]);
        }
        let (aa, ab, bb) = (dot(su, su), dot(su, sv), dot(sv, sv));
        let det = aa * bb - ab * ab;
        // Near a pole one partial vanishes and the Jacobian solve blows up: differences instead.
        if det <= 1e-12 * aa * bb || det == 0.0 || (pole_limit_on() && aa.min(bb) <= 1e-12 * aa.max(bb)) {
            return None;
        }
        let (ra, rb) = (dot(dc, su), dot(dc, sv));
        Some([(ra * bb - rb * ab) / det, (aa * rb - ab * ra) / det])
    };
    let mut pts: Vec<(f64, P2)> = ts.into_iter().zip(uvs).collect();
    // Surface-Jacobian derivative per point, computed once (it depends on the point alone).
    let mut ders: Vec<Option<P2>> = pts.iter().map(|&(t, uv)| deriv(t, uv)).collect();
    let build = |pts: &[(f64, P2)], ders: &[Option<P2>]| -> PCurve {
        let n = pts.len();
        let mut m: Vec<P2> = Vec::with_capacity(n);
        for i in 0..n {
            let fd = || -> P2 {
                let (i0, i1) = if i == 0 { (0, 1) } else if i == n - 1 { (n - 2, n - 1) } else { (i - 1, i + 1) };
                let (ta, a) = pts[i0];
                let (tb, b) = pts[i1];
                [(b[0] - a[0]) / (tb - ta), (b[1] - a[1]) / (tb - ta)]
            };
            m.push(ders[i].unwrap_or_else(fd));
        }
        // Bezier form: 3 poles per piece plus the last end point.
        let mut bez = vec![pts[0].1];
        for i in 0..n - 1 {
            let (ta, a) = pts[i];
            let (tb, b) = pts[i + 1];
            let hh = (tb - ta) / 3.0;
            bez.push([a[0] + m[i][0] * hh, a[1] + m[i][1] * hh]);
            bez.push([b[0] - m[i + 1][0] * hh, b[1] - m[i + 1][1] * hh]);
            bez.push(b);
        }
        PCurve::Spline { knots: pts.iter().map(|p| p.0).collect(), poles: bez.into() }
    };
    let mut pc = build(&pts, &ders);
    let mut fit: f64 = 0.0;
    // Per piece: checked already (its worst fit error and deviation), or to be checked.
    let mut known: Vec<Option<(f64, f64)>> = vec![None; pts.len() - 1];
    // Twelve rounds; up to 40 while no more than two pieces still fail (an end where the
    // parameters change like a square root needs many halvings, each cheap). The last round
    // checks every sample of every piece.
    const ROUNDS: usize = 12;
    const MORE_ROUNDS: usize = 40;
    let mut prev_adds = usize::MAX;
    // Where the curve lies off the surface that distance is the edge's tolerance: a fit finer than this
    // part of it says nothing more, and the foot of such a curve is not smooth enough to reach it.
    const OFF: f64 = 1e-3;
    // At its knots a curve may change speed without changing direction. The parameter curve is C1:
    // it takes such a corner in a piece short enough not to matter, one for every knot.
    let mut corners = false;
    for round in 0..MORE_ROUNDS {
        let last = round + 1 >= MORE_ROUNDS || (round + 1 >= ROUNDS && ((prev_adds > 2 && !corners) || !more_rounds_on()));
        let can_recheck = !last && pts.len() <= 2048;
        fit = 0.0;
        let mut add_at: Vec<usize> = Vec::new();
        dev = 0.0;
        for i in 0..pts.len() - 1 {
            if let Some((w, d)) = known[i] {
                fit = fit.max(w);
                dev = dev.max(d);
                continue;
            }
            let (ta, _) = pts[i];
            let (tb, _) = pts[i + 1];
            let mut worst: f64 = 0.0;
            let mut pdev: f64 = 0.0;
            for f in [0.25, 0.5, 0.75] {
                let t = ta + (tb - ta) * f;
                let q = pc.at(t);
                // Fit error against the projection of the curve point (the curve itself may lie
                // off the surface; that distance is the edge's tolerance, not a fit error).
                let ct = c.at(t);
                let (sq, e) = s.fit_at(ct, q, tol);
                worst = worst.max(e);
                pdev = pdev.max(dist(sq, ct));
                // A failed piece is replaced and both children checked anew.
                // At either limit the current maxima still decide acceptance.
                if e > tol.max(OFF * pdev) && can_recheck {
                    break;
                }
            }
            let tol = tol.max(OFF * pdev);
            dev = dev.max(pdev);
            // A piece that fits stays as it is (its Hermite data do not change).
            if worst <= tol {
                known[i] = Some((worst, pdev));
            }
            fit = fit.max(worst);
            if worst > tol {
                add_at.push(i);
            }
        }
        if add_at.is_empty() || pts.len() > 2048 {
            break;
        }
        prev_adds = add_at.len();
        for &i in add_at.iter().rev() {
            let (ta, a) = pts[i];
            let (tb, _) = pts[i + 1];
            let t = 0.5 * (ta + tb);
            let uv = s.invert(c.at(t), Some(a));
            pts.insert(i + 1, (t, uv));
            ders.insert(i + 1, deriv(t, uv));
            known[i] = None;
            known.insert(i + 1, None);
            // Only a finite difference at the shared end uses the new point.
            // The right end moved to i + 2 when the midpoint was inserted.
            if i > 0 && ders[i].is_none() {
                known[i - 1] = None;
            }
            if i + 2 < known.len() && ders[i + 2].is_none() {
                known[i + 2] = None;
            }
        }
        pc = build(&pts, &ders);
        if last {
            if !corners && fit > 1e-5 && prev_adds <= 64 && round + 1 < MORE_ROUNDS && pts.len() <= 1024 && more_rounds_on() {
                corners = true;
                continue;
            }
            break;
        }
    }
    // A curve that cannot be followed in parameter space (through a pole, across a seam of a
    // closed non-periodic surface) has no usable parameter curve.
    if fit > 1e-5 {
        if crate::budget::env_on!("BZK_DEBUG_FIT") {
            eprintln!("pcurve fit {fit:e} over {} points, t {t0}..{t1}", pts.len());
            for i in 0..pts.len() - 1 {
                let (ta, a) = pts[i];
                let (tb, b) = pts[i + 1];
                let t = 0.5 * (ta + tb);
                let (_, e) = s.fit_at(c.at(t), pc.at(t), tol);
                if e > tol {
                    let (_, su, sv) = s.d1(a[0], a[1]);
                    eprintln!("  bad piece {i} t {ta:.6}..{tb:.6} a {a:?} b {b:?} mid {:?} err {e:e} |su| {:.2e} |sv| {:.2e} da {:?} db {:?}", pc.at(t), len(su), len(sv), ders[i], ders[i + 1]);
                }
            }
        }
        dev = f64::INFINITY;
    }
    (pc, dev)
}

impl PCurve {
    /// A Trig curve over [t0, t1] as C1 cubic Hermite pieces within about 1e-9 of it (for writing).
    pub fn trig_spline(&self, t0: f64, t1: f64) -> PCurve {
        let PCurve::Trig { d, x, y, .. } = self else { return self.clone() };
        let amp = (x[0] * x[0] + x[1] * x[1]).sqrt() + (y[0] * y[0] + y[1] * y[1]).sqrt();
        // Cubic Hermite error <= h^4/384 max|f''''|, and |f''''| <= amp.
        let h = (384.0 * 1e-9 / amp.max(1e-300)).powf(0.25).min(0.25);
        let n = (((t1 - t0).abs() / h).ceil() as usize).clamp(1, 100_000);
        let der = |t: f64| {
            let (sn, cs) = t.sin_cos();
            [d[0] - x[0] * sn + y[0] * cs, d[1] - x[1] * sn + y[1] * cs]
        };
        let knots: Vec<f64> = (0..=n).map(|i| t0 + (t1 - t0) * i as f64 / n as f64).collect();
        let mut poles = vec![self.at(t0)];
        for k in 0..n {
            let (ta, tb) = (knots[k], knots[k + 1]);
            let (a, b) = (self.at(ta), self.at(tb));
            let (ma, mb) = (der(ta), der(tb));
            let hh = (tb - ta) / 3.0;
            poles.push([a[0] + ma[0] * hh, a[1] + ma[1] * hh]);
            poles.push([b[0] - mb[0] * hh, b[1] - mb[1] * hh]);
            poles.push(b);
        }
        PCurve::Spline { knots: knots.into(), poles: poles.into() }
    }
    /// Over [t0, t1] as cubic Bezier pieces: the breaks, and three poles a piece and one.
    pub(crate) fn cubics(&self, t0: f64, t1: f64) -> (Vec<f64>, Vec<P2>) {
        match self {
            PCurve::Line { .. } => {
                let (a, b) = (self.at(t0), self.at(t1));
                (vec![t0, t1], [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0].iter().map(|k| [a[0] + k * (b[0] - a[0]), a[1] + k * (b[1] - a[1])]).collect())
            }
            PCurve::Trig { .. } => match self.trig_spline(t0, t1) {
                PCurve::Spline { knots, poles } => (knots.to_vec(), poles.to_vec()),
                _ => unreachable!(),
            },
            PCurve::Spline { knots, poles } => {
                // The pieces' parts within.
                let (mut ks, mut ps) = (vec![t0], vec![self.at(t0)]);
                for (k, w) in knots.windows(2).enumerate() {
                    let first = k == 0;
                    let last = k + 2 == knots.len();
                    let (lo, hi) = (if first { t0 } else { w[0].max(t0) }, if last { t1 } else { w[1].min(t1) });
                    if hi - lo <= 1e-13 * (t1 - t0) {
                        continue;
                    }
                    let (a, b) = ((lo - w[0]) / (w[1] - w[0]), (hi - w[0]) / (w[1] - w[0]));
                    for m in 1..4 {
                        // The polar form at m times b, else a.
                        let mut q = [0, 1, 2, 3].map(|j| poles[3 * k + j]);
                        for r in 0..3 {
                            let t = if r < m { b } else { a };
                            for j in 0..3 - r {
                                q[j] = [q[j][0] + t * (q[j + 1][0] - q[j][0]), q[j][1] + t * (q[j + 1][1] - q[j][1])];
                            }
                        }
                        ps.push(q[0]);
                    }
                    ks.push(hi);
                }
                (ks, ps)
            }
        }
    }
    /// Knots, multiplicities and poles of the cubic B-spline form (for writing): C1, but where the pieces
    /// leave a break at different speeds.
    pub fn bspline(&self) -> Option<(Vec<f64>, Vec<usize>, Vec<P2>)> {
        match self {
            PCurve::Line { .. } | PCurve::Trig { .. } => None,
            PCurve::Spline { knots, poles } => {
                let n = knots.len() - 1;
                let kink = |i: usize| {
                    let (h, k) = (knots[i] - knots[i - 1], knots[i + 1] - knots[i]);
                    let (a, p, b) = (poles[3 * i - 1], poles[3 * i], poles[3 * i + 1]);
                    (0..2).any(|c| (((b[c] - p[c]) * h - (p[c] - a[c]) * k) / (h + k)).abs() > 1e-7 * (1.0 + p[c].abs()))
                };
                let kinks: Vec<bool> = (0..=n).map(|i| i > 0 && i < n && kink(i)).collect();
                let mut ps = vec![poles[0]];
                for k in 0..n {
                    if kinks[k] {
                        ps.push(poles[3 * k]);
                    }
                    ps.push(poles[3 * k + 1]);
                    ps.push(poles[3 * k + 2]);
                }
                ps.push(poles[3 * n]);
                let mults = (0..=n).map(|i| if i == 0 || i == n { 4 } else if kinks[i] { 3 } else { 2 }).collect();
                Some((knots.to_vec(), mults, ps))
            }
        }
    }
}

#[test]
fn adaptive_projection_retains_the_oblique_cylinder_section() {
    // The projected major radius is 5 * 0.8 = 4. Height varies as 3 cos(t),
    // so the cubic fit needs more subdivisions near the two extrema.
    let s = Surface::Cyl(Ax::new([0.; 3], [0., 0., 1.], None), 4.);
    let c = Curve::Ellipse {
        ax: Ax::new([0.; 3], [-0.6, 0., 0.8], Some([0.8, 0., 0.6])),
        a: 5.,
        b: 4.,
    };
    let tol = 1e-7;
    let (pc, dev) = pcurve_fit(&c, 0., TAU, &s, tol, None);
    let PCurve::Spline { ref knots, .. } = pc else { panic!("expected adaptive fit") };
    assert!(knots.len() > 17);
    let mut worst: f64 = 0.;
    for span in knots.windows(2) {
        for f in [0.25, 0.5, 0.75] {
            let t = span[0] + (span[1] - span[0]) * f;
            let [u, v] = pc.at(t);
            worst = worst.max(dist(s.at(u, v), c.at(t)));
        }
    }
    assert!(worst <= tol);
    assert_eq!(dev, worst);
}

#[cfg(test)]
mod foot_on_ellipse {
    use super::*;

    /// The foot of a point on an ellipse is where the distance is least, however far off it is.
    #[test]
    fn is_the_nearest_point() {
        for (a, b) in [(2f64.sqrt(), 1.0), (1.0, 3.0), (5.0, 0.5)] {
            let c = Curve::Ellipse { ax: Ax::new([1.0, 2.0, 3.0], [0.3, -0.2, 1.0], None), a, b };
            let Curve::Ellipse { ax, .. } = &c else { unreachable!() };
            for k in 0..40 {
                for r in [0.0, 0.3, 0.9, 1.1, 2.5, 20.0] {
                    let t = k as f64 * std::f64::consts::TAU / 40.0 + 0.013;
                    let p = add(ax.o, add(add(mul(ax.x, r * t.cos()), mul(ax.y, r * t.sin())), mul(ax.z, 0.2)));
                    let d = dist(p, c.at(c.project(p, None)));
                    let least = (0..20000).map(|i| dist(p, c.at(i as f64 * std::f64::consts::TAU / 20000.0))).fold(f64::INFINITY, f64::min);
                    assert!(d <= least + 1e-12, "{a} {b} at {t} {r}: {d} instead of {least}");
                }
            }
        }
    }
}
