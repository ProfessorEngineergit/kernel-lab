//! The zero set of a plane's signed height h on a surface, over a box of its parameters, with its
//! topology certified.
//!
//! The box is cut into cells until h is bounded away from zero on a cell or strictly monotone
//! along one parameter over it (bounds from Bezier control values, or interval arithmetic with a
//! mean value form for round surfaces). On a monotone cell the zero set is a graph over the other
//! parameter, so its pieces follow from the roots of h on the cell's four sides, which are
//! isolated by the same bounds in one dimension. Pieces of neighbouring cells join at those roots
//! into chains, closed or ending on the box: nothing is sampled, so no loop is missed and no two
//! branches are mixed up. A cell that lies within the tolerance of the plane without h being
//! monotone on it holds a tangency, which is refused unless it lies outside the face or at a
//! boundary vertex on the plane: there the signs of h on the boundary to both sides of the vertex
//! say whether a branch leaves it into the face, and that branch is joined to the vertex.
//!
//! An exact zero at a cell's corner (a symmetric surface cut through its middle) is moved off by
//! a shift of h of 1e-14 of its size, the same for all cells. Where the set runs along a line
//! between patches the two sides find its crossings at slightly different places: they are paired
//! in order.

use crate::geom::*;

type R<T> = Result<T, String>;
type Bx = [f64; 4];

/// A function of one parameter, on one span.
#[derive(Clone, Debug)]
enum Fun {
    /// a + b t
    Lin(f64, f64),
    /// c + x cos t + y sin t
    Trig(f64, f64, f64),
    /// Bernstein coefficients over the span.
    Bez(Vec<f64>),
}

/// Range of c + x cos t + y sin t over [a, b].
fn trig_range(c: f64, x: f64, y: f64, a: f64, b: f64) -> [f64; 2] {
    let f = |t: f64| c + x * t.cos() + y * t.sin();
    let r = x.hypot(y);
    if b - a >= std::f64::consts::TAU {
        return [c - r, c + r];
    }
    let (fa, fb) = (f(a), f(b));
    let (mut lo, mut hi) = (fa.min(fb), fa.max(fb));
    let phi = y.atan2(x);
    let holds = |z: f64| a + (z - a).rem_euclid(std::f64::consts::TAU) <= b;
    if holds(phi) {
        hi = c + r;
    }
    if holds(phi + std::f64::consts::PI) {
        lo = c - r;
    }
    [lo, hi]
}

/// Multi-affine form of a Bernstein polynomial over [0, 1] at the arguments a (n - k times) and
/// b (k times): the k-th coefficient over [a, b].
fn blossom(c: &[f64], stride: usize, a: f64, b: f64, k: usize) -> f64 {
    let n = c.len().div_ceil(stride) - 1;
    let mut d = [0.0f64; 16];
    for i in 0..=n {
        d[i] = c[i * stride];
    }
    for r in 0..n {
        let t = if r < k { b } else { a };
        for i in 0..n - r {
            d[i] += t * (d[i + 1] - d[i]);
        }
    }
    d[0]
}

/// Value and derivative (over [0, 1]) of a Bernstein polynomial.
fn bez_d1(c: &[f64], t: f64) -> (f64, f64) {
    let n = c.len() - 1;
    let mut d = [0.0f64; 16];
    d[..=n].copy_from_slice(c);
    for r in 0..n.saturating_sub(1) {
        for i in 0..n - r {
            d[i] += t * (d[i + 1] - d[i]);
        }
    }
    if n == 0 {
        return (d[0], 0.0);
    }
    (d[0] + t * (d[1] - d[0]), n as f64 * (d[1] - d[0]))
}

fn minmax(it: impl Iterator<Item = f64>) -> [f64; 2] {
    it.fold([f64::INFINITY, f64::NEG_INFINITY], |m, x| [m[0].min(x), m[1].max(x)])
}

impl Fun {
    fn d1(&self, sp: (f64, f64), t: f64) -> (f64, f64) {
        match self {
            Fun::Lin(a, b) => (a + b * t, *b),
            Fun::Trig(c, x, y) => {
                let (s, k) = t.sin_cos();
                (c + x * k + y * s, y * k - x * s)
            }
            Fun::Bez(c) => {
                let w = sp.1 - sp.0;
                let (f, d) = bez_d1(c, (t - sp.0) / w);
                (f, d / w)
            }
        }
    }
    /// Ranges of the value and the derivative over [a, b].
    fn range(&self, sp: (f64, f64), a: f64, b: f64) -> ([f64; 2], [f64; 2]) {
        match self {
            Fun::Lin(p, q) => {
                let (x, y) = (p + q * a, p + q * b);
                ([x.min(y), x.max(y)], [*q, *q])
            }
            Fun::Trig(c, x, y) => (trig_range(*c, *x, *y, a, b), trig_range(0.0, *y, -*x, a, b)),
            Fun::Bez(c) => {
                let w = sp.1 - sp.0;
                let (ta, tb) = ((a - sp.0) / w, (b - sp.0) / w);
                let n = c.len() - 1;
                let mut d = [0.0f64; 16];
                for (k, x) in d.iter_mut().enumerate().take(n + 1) {
                    *x = blossom(c, 1, ta, tb, k);
                }
                let v = minmax(d[..=n].iter().copied());
                if b <= a {
                    let g = bez_d1(c, ta).1 / w;
                    return (v, [g, g]);
                }
                let g = n as f64 / (b - a);
                (v, if n == 0 { [0.0; 2] } else { minmax((0..n).map(|i| g * (d[i + 1] - d[i]))) })
            }
        }
    }
}

fn imul(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    minmax([a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]].into_iter())
}
fn iadd(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] + b[0], a[1] + b[1]]
}
fn icap(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0].max(b[0]), a[1].min(b[1])]
}

#[derive(Clone, Debug)]
enum Form {
    /// Bernstein coefficients in u and v over the patch, u-major, with the degree in v.
    Bez(Vec<f64>, usize),
    /// A(v) + P(v) cos u + Q(v) sin u
    Round([Fun; 3]),
    /// F(u) + v G(u)
    Ruled([Fun; 2]),
}

/// h (times a positive weight) on one patch of the parameters.
#[derive(Clone, Debug)]
struct Patch {
    /// Where the form is defined (the scale of its Bernstein parameters).
    d: Bx,
    /// The part of the parameters it stands for.
    bx: Bx,
    f: Form,
}

impl Patch {
    /// H, dH/du, dH/dv.
    fn d1(&self, u: f64, v: f64) -> [f64; 3] {
        let d = &self.d;
        match &self.f {
            Form::Bez(c, pv) => {
                let (wu, wv) = (d[1] - d[0], d[3] - d[2]);
                let (s, t) = ((u - d[0]) / wu, (v - d[2]) / wv);
                let n = c.len() / (pv + 1);
                let (mut a, mut b) = ([0.0f64; 16], [0.0f64; 16]);
                for i in 0..n {
                    let (x, y) = bez_d1(&c[i * (pv + 1)..(i + 1) * (pv + 1)], t);
                    a[i] = x;
                    b[i] = y;
                }
                let (h, hu) = bez_d1(&a[..n], s);
                [h, hu / wu, bez_d1(&b[..n], s).0 / wv]
            }
            Form::Round(f) => {
                let [a, p, q] = [0, 1, 2].map(|k| f[k].d1((d[2], d[3]), v));
                let (s, c) = u.sin_cos();
                [a.0 + p.0 * c + q.0 * s, q.0 * c - p.0 * s, a.1 + p.1 * c + q.1 * s]
            }
            Form::Ruled(f) => {
                let [a, g] = [0, 1].map(|k| f[k].d1((d[0], d[1]), u));
                [a.0 + v * g.0, a.1 + v * g.1, g.0]
            }
        }
    }
    /// Ranges of H, dH/du and dH/dv over a box in the patch (also one without width).
    fn range(&self, b: &Bx) -> [[f64; 2]; 3] {
        let d = &self.d;
        match &self.f {
            Form::Bez(c, pv) => {
                let (wu, wv) = (d[1] - d[0], d[3] - d[2]);
                let (s0, s1) = ((b[0] - d[0]) / wu, (b[1] - d[0]) / wu);
                let (t0, t1) = ((b[2] - d[2]) / wv, (b[3] - d[2]) / wv);
                let nv = pv + 1;
                let nu = c.len() / nv;
                let mut m = [0.0f64; 256];
                let mut r = [0.0f64; 256];
                for i in 0..nu {
                    for j in 0..nv {
                        m[i * nv + j] = blossom(&c[i * nv..(i + 1) * nv], 1, t0, t1, j);
                    }
                }
                for j in 0..nv {
                    for i in 0..nu {
                        r[i * nv + j] = blossom(&m[j..(nu - 1) * nv + j + 1], nv, s0, s1, i);
                    }
                }
                let at = |i: usize, j: usize| r[i * nv + j];
                let h = minmax(r[..nu * nv].iter().copied());
                // Without width in a direction the derivative there is not needed (0 is no claim).
                let hu = if b[1] > b[0] && nu > 1 {
                    let k = (nu - 1) as f64 / (b[1] - b[0]);
                    minmax((0..nu - 1).flat_map(|i| (0..nv).map(move |j| (i, j))).map(|(i, j)| k * (at(i + 1, j) - at(i, j))))
                } else {
                    [0.0; 2]
                };
                let hv = if b[3] > b[2] && nv > 1 {
                    let k = (nv - 1) as f64 / (b[3] - b[2]);
                    minmax((0..nu).flat_map(|i| (0..nv - 1).map(move |j| (i, j))).map(|(i, j)| k * (at(i, j + 1) - at(i, j))))
                } else {
                    [0.0; 2]
                };
                [h, hu, hv]
            }
            Form::Round(f) => {
                let [a, p, q] = [0, 1, 2].map(|k| f[k].range((d[2], d[3]), b[2], b[3]));
                let c = trig_range(0.0, 1.0, 0.0, b[0], b[1]);
                let s = trig_range(0.0, 0.0, 1.0, b[0], b[1]);
                let neg = |x: [f64; 2]| [-x[1], -x[0]];
                let h = iadd(a.0, iadd(imul(p.0, c), imul(q.0, s)));
                let hu = iadd(imul(q.0, c), neg(imul(p.0, s)));
                let hv = iadd(a.1, iadd(imul(p.1, c), imul(q.1, s)));
                self.mean_value(b, h, hu, hv)
            }
            Form::Ruled(f) => {
                let [a, g] = [0, 1].map(|k| f[k].range((d[0], d[1]), b[0], b[1]));
                let v = [b[2], b[3]];
                let h = iadd(a.0, imul(v, g.0));
                let hu = iadd(a.1, imul(v, g.1));
                self.mean_value(b, h, hu, g.0)
            }
        }
    }
    /// H within its centre's value plus the gradient's range times the half widths: second-order
    /// tight, where the plain interval sum is only first-order.
    fn mean_value(&self, b: &Bx, h: [f64; 2], hu: [f64; 2], hv: [f64; 2]) -> [[f64; 2]; 3] {
        let m = self.d1(0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3]))[0];
        let e = 0.5 * (b[1] - b[0]) * hu[0].abs().max(hu[1].abs()) + 0.5 * (b[3] - b[2]) * hv[0].abs().max(hv[1].abs());
        [icap(h, [m - e, m + e]), hu, hv]
    }
}

/// The k-th Bernstein coefficient over [a, b] of the B-spline whose span sp has the local control
/// values d (degree + 1 of them).
fn boor_blossom(k: &[f64], p: usize, sp: usize, d: &[f64], a: f64, b: f64, m: usize) -> f64 {
    let mut x = [0.0f64; 16];
    x[..=p].copy_from_slice(d);
    for r in 1..=p {
        let t = if r <= m { b } else { a };
        for j in (r..=p).rev() {
            let i = sp - p + j;
            let (lo, hi) = (k[i], k[i + p + 1 - r]);
            let s = (t - lo) / (hi - lo);
            x[j] = (1.0 - s) * x[j - 1] + s * x[j];
        }
    }
    x[p]
}

/// The spans of a curve meeting [t0, t1] with the functions l.(c(t) - o) + e, each times the
/// curve's weight where it is rational.
fn curve_funs(c: &Curve, ls: &[(P3, f64)], t0: f64, t1: f64) -> Option<Vec<((f64, f64), Vec<Fun>)>> {
    match c {
        Curve::Line { p, d } => Some(vec![((t0, t1), ls.iter().map(|&(l, e)| Fun::Lin(dot(l, *p) + e, dot(l, *d))).collect())]),
        Curve::Circle { ax, r } => Some(vec![((t0, t1), ls.iter().map(|&(l, e)| Fun::Trig(dot(l, ax.o) + e, r * dot(l, ax.x), r * dot(l, ax.y))).collect())]),
        Curve::Ellipse { ax, a, b } => Some(vec![((t0, t1), ls.iter().map(|&(l, e)| Fun::Trig(dot(l, ax.o) + e, a * dot(l, ax.x), b * dot(l, ax.y))).collect())]),
        Curve::Nurbs(nb) => {
            let p = nb.kn.deg;
            let (d0, d1) = nb.kn.domain();
            if p == 0 || p > 15 || nb.pw.iter().any(|q| !(q[3] > 0.0)) {
                return None;
            }
            let per = d1 - d0;
            let shifts: Vec<f64> = if nb.periodic { (((t0 - d0) / per).floor() as i64..=((t1 - d0) / per).floor() as i64).map(|m| m as f64 * per).collect() } else { vec![0.0] };
            let mut out = Vec::new();
            for sh in shifts {
                for sp in p..nb.kn.n() {
                    let (k0, k1) = (nb.kn.k[sp], nb.kn.k[sp + 1]);
                    if !(k1 > k0) {
                        continue;
                    }
                    // Beyond an open curve's ends its end pieces go on.
                    let a = if !nb.periodic && k0 <= d0 { k0.min(t0) } else { k0 };
                    let b = if !nb.periodic && k1 >= d1 { k1.max(t1) } else { k1 };
                    if b + sh <= t0 || a + sh >= t1 {
                        continue;
                    }
                    let fs = ls
                        .iter()
                        .map(|&(l, e)| {
                            let v: Vec<f64> = (0..=p).map(|r| nb.pw[sp - p + r]).map(|q| dot(l, [q[0], q[1], q[2]]) + e * q[3]).collect();
                            Fun::Bez((0..=p).map(|m| boor_blossom(&nb.kn.k, p, sp, &v, a, b, m)).collect())
                        })
                        .collect();
                    out.push(((a + sh, b + sh), fs));
                }
            }
            Some(out)
        }
    }
}

/// h on a surface over a box of its parameters.
pub(crate) struct Field {
    patches: Vec<Patch>,
    bx: Bx,
    /// Values of |H| up to this count as within the tolerance of the plane.
    tau: f64,
}

/// Where a cell lies: clear of the face, with its middle clearly inside it, or neither.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Place {
    Outside,
    Inside,
    Near,
}

/// A vertex of the face on the plane, where the plane may be tangent to the surface.
pub(crate) struct Spot {
    /// Its parameters, and how far from it (in u and v) a tangency still counts as at it.
    pub(crate) q: P2,
    pub(crate) reach: P2,
}

impl Field {
    /// The height n.(p - o) on the surface over the box (beyond the domain of a B-spline that is
    /// not closed its end patches go on). None for kinds not covered.
    pub(crate) fn new(s: &Surface, o: P3, n: P3, tau: f64, bx: Bx) -> Option<Field> {
        let off = -dot(o, n);
        let mut patches: Vec<Patch> = Vec::new();
        let mut wmin = 1.0f64;
        let round = |ax: &Ax| (dot(ax.x, n), dot(ax.y, n), dot(ax.z, n), dot(sub(ax.o, o), n));
        match s {
            Surface::Sphere(ax, r) => {
                let (x, y, z, h0) = round(ax);
                patches.push(Patch { d: bx, bx, f: Form::Round([Fun::Trig(h0, 0.0, r * z), Fun::Trig(0.0, r * x, 0.0), Fun::Trig(0.0, r * y, 0.0)]) });
            }
            Surface::Torus(ax, big, r) => {
                let (x, y, z, h0) = round(ax);
                patches.push(Patch { d: bx, bx, f: Form::Round([Fun::Trig(h0, 0.0, r * z), Fun::Trig(big * x, r * x, 0.0), Fun::Trig(big * y, r * y, 0.0)]) });
            }
            Surface::Cyl(ax, r) => {
                let (x, y, z, h0) = round(ax);
                patches.push(Patch { d: bx, bx, f: Form::Round([Fun::Lin(h0, z), Fun::Lin(r * x, 0.0), Fun::Lin(r * y, 0.0)]) });
            }
            Surface::Cone(ax, r, ang) => {
                let (x, y, z, h0) = round(ax);
                let (sa, ca) = ang.sin_cos();
                patches.push(Patch { d: bx, bx, f: Form::Round([Fun::Lin(h0, ca * z), Fun::Lin(r * x, sa * x), Fun::Lin(r * y, sa * y)]) });
            }
            Surface::Revolution(c, co, a) => {
                // p(u, v) = o + z a + cos u w + sin u (a x w), w the part of c(v) - o across a.
                let na = dot(n, *a);
                let nt = sub(n, mul(*a, na));
                let q = cross(nt, *a);
                let l = [(mul(*a, na), dot(*co, n) + off - na * dot(*a, *co)), (nt, -dot(nt, *co)), (q, -dot(q, *co))];
                for (sp, f) in curve_funs(c, &l, bx[2], bx[3])? {
                    let f: [Fun; 3] = f.try_into().ok()?;
                    patches.push(Patch { d: [bx[0], bx[1], sp.0, sp.1], bx: [bx[0], bx[1], sp.0.max(bx[2]), sp.1.min(bx[3])], f: Form::Round(f) });
                }
                if let Curve::Nurbs(nb) = &**c {
                    wmin = nb.pw.iter().fold(f64::INFINITY, |m, q| m.min(q[3]));
                }
            }
            Surface::Extrusion(c, d) => {
                for (sp, f) in curve_funs(c, &[(n, off), ([0.0; 3], dot(*d, n))], bx[0], bx[1])? {
                    let f: [Fun; 2] = f.try_into().ok()?;
                    patches.push(Patch { d: [sp.0, sp.1, bx[2], bx[3]], bx: [sp.0.max(bx[0]), sp.1.min(bx[1]), bx[2], bx[3]], f: Form::Ruled(f) });
                }
                if let Curve::Nurbs(nb) = &**c {
                    wmin = nb.pw.iter().fold(f64::INFINITY, |m, q| m.min(q[3]));
                }
            }
            Surface::Nurbs(ns) => {
                let (pu, pv, nv) = (ns.ku.deg, ns.kv.deg, ns.kv.n());
                if pu == 0 || pv == 0 || pu > 15 || pv > 15 || ns.pw.iter().any(|q| !(q[3] > 0.0)) {
                    return None;
                }
                wmin = ns.pw.iter().fold(f64::INFINITY, |m, q| m.min(q[3]));
                let c: Vec<f64> = ns.pw.iter().map(|q| dot(n, [q[0], q[1], q[2]]) + q[3] * off).collect();
                // Spans of one direction: (span, form's interval, period shift, at an open end).
                let spans = |k: &Knots, closed: bool, lo: f64, hi: f64| -> Vec<(usize, f64, f64, f64, bool)> {
                    let (d0, d1) = k.domain();
                    let per = d1 - d0;
                    let shifts: Vec<f64> = if closed { (((lo - d0) / per).floor() as i64..=((hi - d0) / per).floor() as i64).map(|m| m as f64 * per).collect() } else { vec![0.0] };
                    let mut out = Vec::new();
                    for sh in shifts {
                        for sp in k.deg..k.n() {
                            let (k0, k1) = (k.k[sp], k.k[sp + 1]);
                            if !(k1 > k0) {
                                continue;
                            }
                            let a = if !closed && k0 <= d0 { k0.min(lo) } else { k0 };
                            let b = if !closed && k1 >= d1 { k1.max(hi) } else { k1 };
                            if b + sh > lo && a + sh < hi {
                                out.push((sp, a, b, sh, a < k0 || b > k1));
                            }
                        }
                    }
                    out
                };
                let us = spans(&ns.ku, ns.uclosed, bx[0], bx[1]);
                let vs = spans(&ns.kv, ns.vclosed, bx[2], bx[3]);
                let hmax = c.iter().fold(0.0f64, |m, x| m.max(x.abs()));
                for &(su, ua, ub, shu, ue) in &us {
                    for &(sv, va, vb, shv, ve) in &vs {
                        let loc = |i: usize, j: usize| c[(su - pu + i) * nv + sv - pv + j];
                        if !ue && !ve {
                            // One sign of the control values: no zero.
                            let r = minmax((0..=pu).flat_map(|i| (0..=pv).map(move |j| (i, j))).map(|(i, j)| loc(i, j)));
                            if r[0] > 1e-12 * hmax || r[1] < -1e-12 * hmax {
                                continue;
                            }
                        }
                        let mut m = vec![0.0; (pu + 1) * (pv + 1)];
                        for i in 0..=pu {
                            let row: Vec<f64> = (0..=pv).map(|j| loc(i, j)).collect();
                            for j in 0..=pv {
                                m[i * (pv + 1) + j] = boor_blossom(&ns.kv.k, pv, sv, &row, va, vb, j);
                            }
                        }
                        let mut z = m.clone();
                        for j in 0..=pv {
                            let col: Vec<f64> = (0..=pu).map(|i| m[i * (pv + 1) + j]).collect();
                            for i in 0..=pu {
                                z[i * (pv + 1) + j] = boor_blossom(&ns.ku.k, pu, su, &col, ua, ub, i);
                            }
                        }
                        let d = [ua + shu, ub + shu, va + shv, vb + shv];
                        patches.push(Patch { d, bx: [d[0].max(bx[0]), d[1].min(bx[1]), d[2].max(bx[2]), d[3].min(bx[3])], f: Form::Bez(z, pv) });
                    }
                }
            }
            Surface::Plane(_) => return None,
        }
        // The shift off exact zeros.
        let size = patches.iter().map(|p| p.range(&p.bx)[0]).fold(0.0f64, |m, r| m.max(r[0].abs()).max(r[1].abs()));
        let e = 1e-14 * size;
        for p in &mut patches {
            match &mut p.f {
                Form::Bez(c, _) => c.iter_mut().for_each(|x| *x += e),
                Form::Round([f, ..]) | Form::Ruled([f, _]) => match f {
                    Fun::Lin(a, _) | Fun::Trig(a, _, _) => *a += e,
                    Fun::Bez(c) => c.iter_mut().for_each(|x| *x += e),
                },
            }
        }
        Some(Field { patches, bx, tau: tau * wmin })
    }

    /// Roots of H on a cell's side: the parameter along it (0: u, 1: v) over [a, b], the other
    /// one fixed.
    fn side_roots(&self, p: usize, along: usize, fixed: f64, a: f64, b: f64) -> Vec<f64> {
        let pt = &self.patches[p];
        let h = |t: f64| if along == 0 { pt.d1(t, fixed)[0] } else { pt.d1(fixed, t)[0] };
        let mut out = Vec::new();
        let mut st = vec![(a, b, h(a), h(b), 0)];
        while let Some((a, b, ha, hb, k)) = st.pop() {
            let r = pt.range(&if along == 0 { [a, b, fixed, fixed] } else { [fixed, fixed, a, b] });
            let one = (ha >= 0.0) == (hb >= 0.0);
            if one && (r[0][0] >= 0.0 || r[0][1] < 0.0) {
                continue;
            }
            let g = r[1 + along];
            if g[0] > 0.0 || g[1] < 0.0 || k > 45 {
                // Monotone (or not to be told apart from a double root): one root or none.
                if !one {
                    let (mut lo, mut hi) = (a, b);
                    for _ in 0..200 {
                        let m = 0.5 * (lo + hi);
                        if m <= lo || m >= hi {
                            break;
                        }
                        if (h(m) >= 0.0) == (ha >= 0.0) {
                            lo = m;
                        } else {
                            hi = m;
                        }
                    }
                    out.push(0.5 * (lo + hi));
                }
                continue;
            }
            let m = 0.5 * (a + b);
            let hm = h(m);
            st.push((a, m, ha, hm, k + 1));
            st.push((m, b, hm, hb, k + 1));
        }
        out.sort_by(|x, y| x.partial_cmp(y).unwrap());
        out
    }

    /// The zero set over the box as chains. `place` tells where a cell lies: clear of the face,
    /// what cannot be settled there is left out, as is a tangency at a spot or in the `strip` next
    /// to a boundary on the plane (whether a cell lies in it, and its middle). `at` is where cells are halved (0.5 or near it;
    /// another value moves the cells' sides off a tangency with the zero set).
    pub(crate) fn chains(&self, place: &dyn Fn(&Bx) -> Place, strip: &dyn Fn(&Bx) -> (bool, bool), spots: &[Spot], at: f64) -> R<Vec<Chain>> {
        const MAX_CELLS: usize = 60000;
        let mut segs: Vec<Seg> = Vec::new();
        let mut ends: Vec<End> = Vec::new();
        let mut left_out: Vec<(Bx, Option<usize>)> = Vec::new();
        let mut n = 0;
        for (p, pt) in self.patches.iter().enumerate() {
            let mut st = vec![(pt.bx, 0u32)];
            while let Some((b, depth)) = st.pop() {
                if !(b[1] > b[0]) || !(b[3] > b[2]) {
                    continue;
                }
                n += 1;
                if n % 64 == 0 {
                    crate::budget::check("split")?;
                }
                let [h, hu, hv] = pt.range(&b);
                if h[0] >= 0.0 || h[1] < 0.0 {
                    continue;
                }
                let (wu, wv) = (b[1] - b[0], b[3] - b[2]);
                // How strictly monotone along u, v: the least change across the cell.
                let mono = |g: [f64; 2], w: f64| if g[0] > 0.0 { g[0] * w } else if g[1] < 0.0 { -g[1] * w } else { 0.0 };
                let (mu, mv) = (mono(hu, wu), mono(hv, wv));
                if mu > 0.0 || mv > 0.0 {
                    self.leaf(p, &b, if mv >= mu { 0 } else { 1 }, &mut segs, &mut ends)?;
                    continue;
                }
                let flat = -h[0] <= self.tau && h[1] <= self.tau;
                let at_face = if depth >= 12 || flat || n > MAX_CELLS / 2 { place(&b) } else { Place::Near };
                if at_face == Place::Outside {
                    left_out.push((b, None));
                    continue;
                }
                let mut touch = false;
                if flat {
                    let near = |x: &Spot| (0..2).all(|k| b[2 * k] >= x.q[k] - x.reach[k] && b[2 * k + 1] <= x.q[k] + x.reach[k]);
                    if let Some(k) = spots.iter().position(near) {
                        left_out.push((b, Some(k)));
                        continue;
                    }
                    let c = [0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])];
                    let by_spot = spots.iter().any(|x| (0..2).all(|k| (c[k] - x.q[k]).abs() <= x.reach[k]));
                    let (whole, part) = strip(&b);
                    if whole {
                        left_out.push((b, None));
                        continue;
                    }
                    // Halved on while it may still come out clear of the face or in the strip.
                    let small = wu <= 1e-5 * (self.bx[1] - self.bx[0]) || wv <= 1e-5 * (self.bx[3] - self.bx[2]);
                    touch = small || (at_face == Place::Inside && !part && !by_spot);
                }
                if touch || depth > 60 || n > MAX_CELLS {
                    if crate::budget::env_on!("BZK_DEBUG_SPLIT") {
                        eprintln!("zero set: cell {b:?} depth {depth} count {n} h {h:?} hu {hu:?} hv {hv:?} box {:?} tau {:e}", self.bx, self.tau);
                    }
                    return Err("split: the plane touches a freeform face".into());
                }
                let (du, dv) = (wu * hu[0].abs().max(hu[1].abs()), wv * hv[0].abs().max(hv[1].abs()));
                // (A cell within the tolerance only has to come out clear of something: evenly.)
                let (du, dv) = if flat { (wu / (self.bx[1] - self.bx[0]), wv / (self.bx[3] - self.bx[2])) } else { (du, dv) };
                if du >= dv {
                    let m = b[0] + at * wu;
                    st.push(([b[0], m, b[2], b[3]], depth + 1));
                    st.push(([m, b[1], b[2], b[3]], depth + 1));
                } else {
                    let m = b[2] + at * wv;
                    st.push(([b[0], b[1], b[2], m], depth + 1));
                    st.push(([b[0], b[1], m, b[3]], depth + 1));
                }
            }
        }
        self.join(segs, ends, &left_out)
    }

    /// Whether the face, all on one side of the plane but for touching it (side 1: above; never
    /// farther than the tolerance beyond it), has its material on that side where it touches:
    /// `out` is the outward normal's height. (With the void there, a cap through the touching point
    /// would meet the face in it.)
    pub(crate) fn rests(&self, place: &dyn Fn(&Bx) -> Place, side: f64, out: &dyn Fn(P2) -> f64) -> bool {
        let mut n = 0;
        for pt in &self.patches {
            let mut st = vec![(pt.bx, 0u32)];
            while let Some((b, depth)) = st.pop() {
                if !(b[1] > b[0]) || !(b[3] > b[2]) {
                    continue;
                }
                let h = pt.range(&b)[0];
                let least = if side > 0.0 { h[0] } else { -h[1] };
                if least > self.tau || place(&b) == Place::Outside {
                    continue;
                }
                n += 1;
                let c = [0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])];
                if least >= -self.tau && depth >= 12 && out(c) * side < -0.99 {
                    continue;
                }
                if depth > 40 || n > 20000 {
                    return false;
                }
                let (wu, wv) = ((b[1] - b[0]) / (self.bx[1] - self.bx[0]), (b[3] - b[2]) / (self.bx[3] - self.bx[2]));
                if wu >= wv {
                    st.push(([b[0], c[0], b[2], b[3]], depth + 1));
                    st.push(([c[0], b[1], b[2], b[3]], depth + 1));
                } else {
                    st.push(([b[0], b[1], b[2], c[1]], depth + 1));
                    st.push(([b[0], b[1], c[1], b[3]], depth + 1));
                }
            }
        }
        true
    }

    /// The pieces of the zero set in a cell on which H is strictly monotone along v (dir 0: the
    /// set is a graph over u) or u (dir 1).
    fn leaf(&self, p: usize, b: &Bx, dir: usize, segs: &mut Vec<Seg>, ends: &mut Vec<End>) -> R<()> {
        // In the graph's own terms: s along it, x the other parameter.
        let (s0, s1, x0, x1) = if dir == 0 { (b[0], b[1], b[2], b[3]) } else { (b[2], b[3], b[0], b[1]) };
        // Each end: position s, x; the side it is on (0: s = const, 1: x = const).
        let mut v: Vec<(f64, f64, usize)> = Vec::new();
        v.extend(self.side_roots(p, 1 - dir, s0, x0, x1).first().map(|&x| (s0, x, 0)));
        let mut mid: Vec<(f64, f64, usize)> = Vec::new();
        for x in [x0, x1] {
            mid.extend(self.side_roots(p, dir, x, s0, s1).into_iter().map(|s| (s, x, 1)));
        }
        mid.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        v.extend(mid);
        v.extend(self.side_roots(p, 1 - dir, s1, x0, x1).first().map(|&x| (s1, x, 0)));
        if v.len() % 2 != 0 {
            return Err("split: an intersection curve touches a cell's side".into());
        }
        for w in v.chunks(2) {
            let uv = |e: &(f64, f64, usize)| if dir == 0 { [e.0, e.1] } else { [e.1, e.0] };
            for (k, e) in w.iter().enumerate() {
                // On a line u = const (axis 0) or v = const (axis 1).
                let axis = if e.2 == 0 { dir } else { 1 - dir };
                let q = uv(e);
                ends.push(End { axis, line: q[axis], above: q[axis] == b[2 * axis], pos: q[1 - axis], seg: segs.len(), k });
            }
            segs.push(Seg { a: uv(&w[0]), b: uv(&w[1]), p, x: (x0, x1), dir, bridge: None });
        }
        Ok(())
    }

    /// Chains of the pieces: each end on a line inside the box belongs to one piece on either side
    /// of it, in the same order along the line.
    fn join(&self, segs: Vec<Seg>, mut ends: Vec<End>, left_out: &[(Bx, Option<usize>)]) -> R<Vec<Chain>> {
        let bx = &self.bx;
        let w = [bx[1] - bx[0], bx[3] - bx[2]];
        ends.sort_by(|a, b| (a.axis, a.line, a.pos).partial_cmp(&(b.axis, b.line, b.pos)).unwrap());
        // The left-out cell an end borders on.
        let gap = |e: &End| -> Option<Option<usize>> {
            let q = if e.axis == 0 { [e.line, e.pos] } else { [e.pos, e.line] };
            left_out.iter().find(|(b, _)| (0..2).all(|k| q[k] >= b[2 * k] - 1e-9 * w[k] && q[k] <= b[2 * k + 1] + 1e-9 * w[k])).map(|x| x.1)
        };
        let mut mate: Vec<[Option<(usize, usize)>; 2]> = vec![[None; 2]; segs.len()];
        let mut spot: Vec<[Option<usize>; 2]> = vec![[None; 2]; segs.len()];
        let mut i = 0;
        while i < ends.len() {
            let mut j = i;
            while j < ends.len() && ends[j].axis == ends[i].axis && ends[j].line == ends[i].line {
                j += 1;
            }
            let on = |up: bool| ends[i..j].iter().filter(|e| e.above == up).collect::<Vec<&End>>();
            let (lo, hi) = (on(false), on(true));
            let eps = 1e-6 * w[1 - ends[i].axis];
            let (mut x, mut y) = (0, 0);
            while x < lo.len() || y < hi.len() {
                let d = match (lo.get(x), hi.get(y)) {
                    (Some(e), Some(f)) => e.pos - f.pos,
                    (Some(_), None) => f64::NEG_INFINITY,
                    _ => f64::INFINITY,
                };
                if d.abs() <= eps {
                    let (e, f) = (lo[x], hi[y]);
                    mate[e.seg][e.k] = Some((f.seg, f.k));
                    mate[f.seg][f.k] = Some((e.seg, e.k));
                    x += 1;
                    y += 1;
                    continue;
                }
                // Alone: on the box, or beside a cell left out.
                let e = if d < 0.0 { lo[x] } else { hi[y] };
                if d < 0.0 { x += 1 } else { y += 1 }
                let edge = |v: f64, k: usize| v <= bx[2 * k] || v >= bx[2 * k + 1];
                if edge(e.line, e.axis) || edge(e.pos, 1 - e.axis) {
                    continue;
                }
                match gap(e) {
                    Some(k) => spot[e.seg][e.k] = k,
                    None => {
                        if crate::budget::env_on!("BZK_DEBUG_SPLIT") {
                            eprintln!("zero set: lone end at {} on axis {} line {}; ends there {:?}", e.pos, e.axis, e.line, ends[i..j].iter().map(|x| (x.pos, x.above)).collect::<Vec<_>>());
                        }
                        return Err("split: pieces of an intersection curve do not join".into());
                    }
                }
            }
            i = j;
        }
        let mut done = vec![false; segs.len()];
        let mut out = Vec::new();
        // Open chains from their free ends first, then closed ones.
        let starts: Vec<(usize, usize)> = (0..segs.len()).flat_map(|i| [(i, 0), (i, 1)]).filter(|&(i, k)| mate[i][k].is_none()).chain((0..segs.len()).map(|i| (i, 0))).collect();
        for (i, k) in starts {
            if done[i] {
                continue;
            }
            let closed = mate[i][k].is_some();
            let mut c: Vec<Seg> = Vec::new();
            let mut at_spot = [spot[i][k], None];
            let (mut s, mut k) = (i, k);
            loop {
                if done[s] {
                    break;
                }
                done[s] = true;
                let mut g = segs[s].clone();
                if k == 1 {
                    std::mem::swap(&mut g.a, &mut g.b);
                }
                // Pieces cut off at a cell's very corner have no length.
                if (0..2).any(|d| (g.a[d] - g.b[d]).abs() > 1e-13 * w[d]) {
                    c.push(g);
                }
                match mate[s][1 - k] {
                    Some((t, m)) => {
                        s = t;
                        k = m;
                    }
                    None => {
                        at_spot[1] = spot[s][1 - k];
                        break;
                    }
                }
            }
            if c.is_empty() {
                continue;
            }
            out.push(Chain::new(c, closed, at_spot));
        }
        Ok(out)
    }
}

/// Directions of a chain that differ by more than this meet at a corner (a vertex of its own).
const CORNER: f64 = 1e-5;

/// An end of a piece on a cell's side: the line it is on (u or v = const), where, whose.
struct End {
    axis: usize,
    line: f64,
    /// The piece's cell is on the line's upper side.
    above: bool,
    pos: f64,
    seg: usize,
    k: usize,
}

/// A piece of the zero set from a to b, in a cell where it is a graph over u (dir 0) or v (1);
/// x: the cell's range of the other parameter.
#[derive(Clone, Debug)]
struct Seg {
    a: P2,
    b: P2,
    p: usize,
    x: (f64, f64),
    dir: usize,
    /// A straight piece that joins a branch to a tangency at a vertex, with the gradient of h
    /// where the branch begins.
    bridge: Option<P2>,
}

/// A connected piece of the zero set, with a parameter that is about its length in (u, v).
#[derive(Clone, Debug)]
pub(crate) struct Chain {
    segs: Vec<Seg>,
    cum: Vec<f64>,
    pub(crate) closed: bool,
    /// The spots (vertices with a tangency) its two ends border on.
    pub(crate) spots: [Option<usize>; 2],
}

impl Chain {
    fn new(segs: Vec<Seg>, closed: bool, spots: [Option<usize>; 2]) -> Chain {
        let mut cum = vec![0.0];
        for g in &segs {
            cum.push(cum.last().unwrap() + (g.a[0] - g.b[0]).hypot(g.a[1] - g.b[1]));
        }
        Chain { segs, cum, closed, spots }
    }
    /// The chain with its end k carried on to the vertex at q.
    pub(crate) fn bridged(mut self, f: &Field, k: usize, q: P2) -> Chain {
        let i = if k == 0 { 0 } else { self.segs.len() - 1 };
        let e = if k == 0 { self.segs[i].a } else { self.segs[i].b };
        let (_, g) = self.dir_at(f, i, e);
        let (a, b) = if k == 0 { (q, e) } else { (e, q) };
        let dir = if (a[0] - b[0]).abs() >= (a[1] - b[1]).abs() { 0 } else { 1 };
        let s = Seg { a, b, p: self.segs[i].p, x: (0.0, 0.0), dir, bridge: Some(g) };
        if a != b {
            self.segs.insert(if k == 0 { 0 } else { i + 1 }, s);
        }
        Chain::new(self.segs, self.closed, self.spots)
    }
    pub(crate) fn len(&self) -> f64 {
        *self.cum.last().unwrap()
    }
    /// The piece holding s; at a joint the one before it if `left`.
    fn seg_of(&self, s: f64, left: bool) -> (usize, f64) {
        let l = self.len();
        let s = if self.closed && !(0.0..=l).contains(&s) { s.rem_euclid(l) } else { s.clamp(0.0, l) };
        let s = match (self.closed, left) {
            (true, true) if s <= 0.0 => l,
            (true, false) if s >= l => 0.0,
            _ => s,
        };
        let n = self.segs.len();
        let i = if left { self.cum.partition_point(|&c| c < s) } else { self.cum.partition_point(|&c| c <= s) }.clamp(1, n) - 1;
        (i, ((s - self.cum[i]) / (self.cum[i + 1] - self.cum[i])).clamp(0.0, 1.0))
    }
    /// The point of piece i at the graph parameter w.
    fn on_seg(&self, f: &Field, i: usize, w: f64) -> P2 {
        let g = &self.segs[i];
        if g.bridge.is_some() {
            let t = (w - g.a[g.dir]) / (g.b[g.dir] - g.a[g.dir]);
            return [g.a[0] + t * (g.b[0] - g.a[0]), g.a[1] + t * (g.b[1] - g.a[1])];
        }
        let pt = &f.patches[g.p];
        let mk = |x: f64| if g.dir == 0 { [w, x] } else { [x, w] };
        let ev = |x: f64| {
            let q = mk(x);
            let r = pt.d1(q[0], q[1]);
            (r[0], r[2 - g.dir])
        };
        let (mut lo, mut hi) = g.x;
        let (fl, fh) = (ev(lo).0, ev(hi).0);
        if (fl >= 0.0) == (fh >= 0.0) {
            // At the very end of the piece, by rounding: the nearer side.
            return mk(if fl.abs() < fh.abs() { lo } else { hi });
        }
        let mut x = lo + (hi - lo) * (fl / (fl - fh)).clamp(0.0, 1.0);
        for _ in 0..100 {
            let (h, d) = ev(x);
            if (h >= 0.0) == (fl >= 0.0) {
                lo = x;
            } else {
                hi = x;
            }
            let nx = x - h / d;
            let nx = if nx > lo && nx < hi { nx } else { 0.5 * (lo + hi) };
            let dx = (nx - x).abs();
            x = nx;
            if dx <= 1e-15 * (1.0 + x.abs()) {
                break;
            }
        }
        mk(x)
    }
    /// Direction of the chain in (u, v) (not scaled) at a point of piece i, and the gradient of h.
    fn dir_at(&self, f: &Field, i: usize, q: P2) -> (P2, P2) {
        let g = &self.segs[i];
        if let Some(gr) = g.bridge {
            return ([g.b[0] - g.a[0], g.b[1] - g.a[1]], gr);
        }
        let [_, hu, hv] = f.patches[g.p].d1(q[0], q[1]);
        let t = [-hv, hu];
        let along = t[g.dir] * (g.b[g.dir] - g.a[g.dir]);
        (if along >= 0.0 { t } else { [hv, -hu] }, [hu, hv])
    }
    pub(crate) fn at(&self, f: &Field, s: f64) -> P2 {
        let (i, t) = self.seg_of(s, false);
        let g = &self.segs[i];
        self.on_seg(f, i, g.a[g.dir] + t * (g.b[g.dir] - g.a[g.dir]))
    }
    /// Direction of the chain and gradient of h at s.
    pub(crate) fn frame(&self, f: &Field, s: f64) -> (P2, P2) {
        let (i, _) = self.seg_of(s, false);
        self.dir_at(f, i, self.at(f, s))
    }
    /// The chain's parameter nearest a point near it, and the distance across the chain there.
    pub(crate) fn locate(&self, f: &Field, q: P2) -> (f64, f64) {
        let mut best = (f64::INFINITY, 0, 0.0);
        for (i, g) in self.segs.iter().enumerate() {
            let d = [g.b[0] - g.a[0], g.b[1] - g.a[1]];
            let l2 = d[0] * d[0] + d[1] * d[1];
            let t = (((q[0] - g.a[0]) * d[0] + (q[1] - g.a[1]) * d[1]) / l2).clamp(0.0, 1.0);
            let e = (q[0] - g.a[0] - t * d[0]).hypot(q[1] - g.a[1] - t * d[1]);
            if e < best.0 {
                best = (e, i, t);
            }
        }
        // On the exact curve of the pieces next to the nearest chord, the foot of q.
        let n = self.segs.len();
        let near = |k: usize| -> (f64, f64) {
            let g = &self.segs[k];
            let (a, b) = (g.a[g.dir], g.b[g.dir]);
            let mut w = q[g.dir].clamp(a.min(b), a.max(b));
            let mut p = self.on_seg(f, k, w);
            for _ in 0..20 {
                let (t, _) = self.dir_at(f, k, p);
                let l2 = t[0] * t[0] + t[1] * t[1];
                if !(l2 > 0.0) {
                    break;
                }
                let c = ((q[0] - p[0]) * t[0] + (q[1] - p[1]) * t[1]) / l2;
                let nw = (w + c * t[g.dir]).clamp(a.min(b), a.max(b));
                let stop = (nw - w).abs() <= 1e-15 * (1.0 + w.abs());
                w = nw;
                p = self.on_seg(f, k, w);
                if stop {
                    break;
                }
            }
            (self.cum[k] + (self.cum[k + 1] - self.cum[k]) * (w - a) / (b - a), (q[0] - p[0]).hypot(q[1] - p[1]))
        };
        let i = best.1;
        let mut r = near(i);
        let mut try_k = |k: usize| {
            let x = near(k);
            if x.1 < r.1 {
                r = x;
            }
        };
        if i > 0 || self.closed {
            try_k((i + n - 1) % n);
        }
        if i + 1 < n || self.closed {
            try_k((i + 1) % n);
        }
        r
    }

    /// Where the chain turns a corner between s0 and s1: patches that meet with an edge.
    pub(crate) fn corners(&self, f: &Field, s: &Surface, s0: f64, s1: f64) -> Vec<f64> {
        let l = self.len();
        let mut out = Vec::new();
        for m in if self.closed { 0..=1 } else { 0..=0 } {
            for (i, &c) in self.cum.iter().enumerate() {
                let x = c + m as f64 * l;
                let g = 1e-9 * (s1 - s0);
                if x <= s0 + g || x >= s1 - g || out.last().is_some_and(|&y: &f64| x - y <= g) {
                    continue;
                }
                let n = self.segs.len();
                let (a, b) = ((i + n - 1) % n, i % n);
                if self.segs[a].p == self.segs[b].p || self.segs[a].bridge.is_some() || self.segs[b].bridge.is_some() {
                    continue;
                }
                let q = self.at(f, x);
                let (_, su, sv) = s.d1(q[0], q[1]);
                let d = |k: usize| {
                    let (t, _) = self.dir_at(f, k, q);
                    unit(add(mul(su, t[0]), mul(sv, t[1])))
                };
                if dist(d(a), d(b)) > CORNER {
                    out.push(x);
                }
            }
        }
        out
    }

    /// The edge along the chain from s0 to s1 > s0: a cubic B-spline in 3D through exact points
    /// and tangents with its parameter curve, by length, refined until curve, surface and plane
    /// agree within a fraction of `fit`
    /// (within tau next to a tangency). (3D curve, parameter curve, first and last parameter, deviation found.)
    pub(crate) fn edge(&self, f: &Field, s: &Surface, h: &dyn Fn(P3) -> f64, s0: f64, s1: f64, fit: f64, tau: f64) -> R<(Curve, PCurve, f64, f64, f64)> {
        #[derive(Clone, Copy)]
        struct Node {
            s: f64,
            q: P2,
            p: P3,
            /// Derivatives by length just before and just after.
            d: [(P2, P3); 2],
            /// Where a straight piece to a tangency at a vertex begins (after it or before it).
            bridge: [bool; 2],
            su: P3,
            sv: P3,
        }
        let node = |x: f64| -> R<Node> {
            let q = self.at(f, x);
            let (p, su, sv) = s.d1(q[0], q[1]);
            let mut d = [([0.0; 2], [0.0; 3]); 2];
            let bridge = [true, false].map(|left| self.segs[self.seg_of(x, left).0].bridge.is_some());
            for (k, left) in [(0, true), (1, false)] {
                // At a joint the pieces may lie on patches that meet with an edge between them.
                // (Next to a straight piece both take the branch's own direction.)
                let (i, _) = self.seg_of(x, if bridge[k] { !left } else { left });
                let (t, _) = self.dir_at(f, i, q);
                let t3 = add(mul(su, t[0]), mul(sv, t[1]));
                let l = len(t3);
                if !(l > 1e-12 * t[0].abs().max(t[1].abs()) * len(su).max(len(sv))) || !l.is_finite() {
                    return Err("split: an intersection curve has no direction on its surface".into());
                }
                d[k] = ([t[0] / l, t[1] / l], mul(t3, 1.0 / l));
            }
            // One direction where patches meet smoothly but for rounding (corners are ends).
            if dist(d[0].1, d[1].1) <= CORNER {
                let q2 = [0, 1].map(|k| 0.5 * (d[0].0[k] + d[1].0[k]));
                d = [(q2, mul(add(d[0].1, d[1].1), 0.5)); 2];
            }
            Ok(Node { s: x, q, p, d, bridge, su, sv })
        };
        // First nodes: the ends, the joints with straight pieces, and some of those between.
        let mut xs: Vec<f64> = vec![s0];
        let l = self.len();
        let gap = 1e-4 * (s1 - s0);
        let mut joints: Vec<f64> = Vec::new();
        for m in if self.closed { 0..=1 } else { 0..=0 } {
            joints.extend(self.cum.iter().map(|c| c + m as f64 * l).filter(|&c| c > s0 + 1e-9 * (s1 - s0) && c < s1 - 1e-9 * (s1 - s0)));
        }
        joints.dedup_by(|a, b| (*a - *b).abs() < 1e-12 * l);
        let step = (s1 - s0) / 48.0;
        for x in joints {
            let last = *xs.last().unwrap();
            let n = node(x)?;
            let kink = n.bridge[0] != n.bridge[1];
            if kink && x - last <= gap && last > s0 {
                xs.pop();
            }
            if kink || (x - last >= step && s1 - x > gap) {
                xs.push(x);
            }
        }
        xs.push(s1);
        let (tol, touch_tol) = (0.02 * fit, tau);
        let mut ns: Vec<Node> = Vec::new();
        for x in xs {
            ns.push(node(x)?);
        }
        // A small loop cuts off a thin cap: its gaps must be small against its own size.
        let ps: Vec<P3> = (0..=8).map(|i| self.at(f, s0 + (s1 - s0) * i as f64 / 8.0)).map(|q| s.at(q[0], q[1])).collect();
        let size = (0..3).map(|k| minmax(ps.iter().map(|p| p[k]))).map(|r| r[1] - r[0]).fold(0.0, f64::max);
        let tol = tol.min(1e-7 * size).max(1e-12 * len(ns[0].p));
        // A straight piece becomes a parabola from the branch's direction to the vertex.
        for i in 0..ns.len() - 1 {
            if !(ns[i].bridge[1] && ns[i + 1].bridge[0]) {
                continue;
            }
            let (a, b) = (ns[i], ns[i + 1]);
            let l = dist(a.p, b.p);
            let par = |d: P2, n: &Node| -> (P2, P3) {
                let e = [2.0 * (b.q[0] - a.q[0]) / l - d[0], 2.0 * (b.q[1] - a.q[1]) / l - d[1]];
                (e, add(mul(n.su, e[0]), mul(n.sv, e[1])))
            };
            match (a.bridge[0], b.bridge[1]) {
                (true, false) => ns[i].d[1] = par(b.d[0].0, &a),
                (false, true) => ns[i + 1].d[0] = par(a.d[1].0, &b),
                _ => return Err("split: an intersection curve between two tangencies".into()),
            }
        }
        // About halfway in the parameters (the chain's own s runs unevenly where a piece bends
        // away from the parameter it is a graph over).
        let mid = |a: &Node, b: &Node| -> R<Node> {
            let (mut lo, mut hi) = (a.s, b.s);
            for _ in 0..20 {
                let q = self.at(f, 0.5 * (lo + hi));
                let (x, y) = ((q[0] - a.q[0]).hypot(q[1] - a.q[1]), (q[0] - b.q[0]).hypot(q[1] - b.q[1]));
                if x > 1.5 * y {
                    hi = 0.5 * (lo + hi);
                } else if y > 1.5 * x {
                    lo = 0.5 * (lo + hi);
                } else {
                    break;
                }
            }
            node(0.5 * (lo + hi))
        };
        let turn = |a: &Node, b: &Node| {
            let c2 = |x: P2, y: P2| (x[0] * y[0] + x[1] * y[1]) / (x[0].hypot(x[1]) * y[0].hypot(y[1]));
            dot(a.d[1].1, b.d[0].1) < 0.9 || c2(a.d[1].0, b.d[0].0) < 0.8 || dot(sub(b.p, a.p), a.d[1].1) <= 0.0
        };
        let mut dev = f64::INFINITY;
        for round in 0..40 {
            let mut out: Vec<Node> = vec![ns[0]];
            dev = 0.0;
            for w in ns.windows(2) {
                let (a, b) = (&w[0], &w[1]);
                let l = arc_len(a.p, a.d[1].1, b.p, b.d[0].1);
                let mut e = f64::INFINITY;
                if !turn(a, b) {
                    e = 0.0;
                    for k in [0.25, 0.5, 0.75] {
                        let c = herm3(a.p, a.d[1].1, b.p, b.d[0].1, l, k);
                        let q = herm2(a.q, a.d[1].0, b.q, b.d[0].0, l, k);
                        let sp = s.at(q[0], q[1]);
                        e = e.max(dist(c, sp)).max(h(c).abs()).max(h(sp).abs());
                    }
                }
                dev = dev.max(e);
                // Next to a tangency the plane is within the tolerance over a wider stretch.
                if a.bridge[1] && b.bridge[0] && e <= touch_tol {
                    out.push(*b);
                    continue;
                }
                if e > tol {
                    if a.bridge[1] && b.bridge[0] {
                        return Err("split: an intersection curve does not reach a tangency".into());
                    }
                    if (b.s - a.s) < 1e-13 * (1.0 + b.s.abs()) {
                        return Err("split: an intersection curve does not converge".into());
                    }
                    out.push(mid(a, b)?);
                }
                out.push(*b);
            }
            let done = out.len() == ns.len();
            ns = out;
            if done {
                break;
            }
            if ns.len() > 20000 || round == 39 {
                return Err("split: an intersection curve needs too many pieces".into());
            }
        }
        // By length along the chords.
        let mut ts = vec![0.0];
        for w in ns.windows(2) {
            let l = arc_len(w[0].p, w[0].d[1].1, w[1].p, w[1].d[0].1);
            if !(l > 0.0) {
                return Err("split: an intersection curve stands still".into());
            }
            ts.push(ts.last().unwrap() + l);
        }
        let n = ns.len() - 1;
        let (mut bp, mut p2, mut mults) = (vec![ns[0].p], vec![ns[0].q], vec![4]);
        for i in 0..n {
            let (a, b) = (&ns[i], &ns[i + 1]);
            let l = ts[i + 1] - ts[i];
            bp.push(add(a.p, mul(a.d[1].1, l / 3.0)));
            bp.push(sub(b.p, mul(b.d[0].1, l / 3.0)));
            p2.push([a.q[0] + a.d[1].0[0] * l / 3.0, a.q[1] + a.d[1].0[1] * l / 3.0]);
            p2.push([b.q[0] - b.d[0].0[0] * l / 3.0, b.q[1] - b.d[0].0[1] * l / 3.0]);
            p2.push(b.q);
            if i + 1 == n {
                bp.push(b.p);
            }
            mults.push(if i + 1 == n { 4 } else { 2 });
        }
        let t1 = ts[n];
        let curve = Curve::Nurbs(Shared::new(Nurbs::new(3, &bp, None, &ts, &mults)));
        Ok((curve, PCurve::Spline { knots: ts.into(), poles: p2.into() }, 0.0, t1, dev))
    }
}

/// Length of a short arc between two points with unit tangents: the chord by 1 + angle^2 / 24.
fn arc_len(p: P3, d: P3, q: P3, e: P3) -> f64 {
    let c = sub(e, d);
    dist(p, q) * (1.0 + dot(c, c) / 24.0)
}

fn herm3(p0: P3, d0: P3, p1: P3, d1: P3, h: f64, s: f64) -> P3 {
    let (s2, s3) = (s * s, s * s * s);
    let (a, b, c, d) = (2.0 * s3 - 3.0 * s2 + 1.0, s3 - 2.0 * s2 + s, -2.0 * s3 + 3.0 * s2, s3 - s2);
    add(add(mul(p0, a), mul(d0, b * h)), add(mul(p1, c), mul(d1, d * h)))
}

fn herm2(p0: P2, d0: P2, p1: P2, d1: P2, h: f64, s: f64) -> P2 {
    let q = herm3([p0[0], p0[1], 0.0], [d0[0], d0[1], 0.0], [p1[0], p1[1], 0.0], [d1[0], d1[1], 0.0], h, s);
    [q[0], q[1]]
}
