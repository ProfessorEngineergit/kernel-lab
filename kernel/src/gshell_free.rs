//! Free-form faces of a shell. The wall behind a spline surface S is S + d n, which is no spline;
//! it is fitted over the same parameters until the fit lies within a tolerance of it at points
//! between the ones it goes through, and refused where the offset folds (where d reaches a radius
//! of curvature). Imported splines meet their neighbours smoothly only to a few 1e-6 in the angle,
//! so the moved faces part by about d times that along a smooth edge: the moved edge runs midway
//! and carries the measured gap as its tolerance.

use crate::gbrep::*;
use crate::geom::*;

type R<T> = Result<T, String>;

pub(crate) fn free(s: &Surface) -> bool {
    matches!(s, Surface::Nurbs(_) | Surface::Revolution(..))
}

/// The unit normal, also where the surface comes together in a point: there the limit from inside.
pub(crate) fn normal(s: &Surface, uv: P2) -> P3 {
    place(s, uv).1
}

/// The surface's point there, and that normal.
pub(crate) fn place(s: &Surface, uv: P2) -> (P3, P3) {
    let (p, a, b) = s.d1(uv[0], uv[1]);
    (p, normal_of(s, uv, a, b))
}

/// The normal from the derivatives there.
fn normal_of(s: &Surface, uv: P2, a: P3, b: P3) -> P3 {
    let (du, dv) = s.domain();
    if !(free(s) && du[0].is_finite() && dv[0].is_finite()) {
        return unit(cross(a, b));
    }
    let (la, lb) = (len(a) * (du[1] - du[0]), len(b) * (dv[1] - dv[0]));
    if la > 1e-6 * lb && lb > 1e-6 * la {
        return unit(cross(a, b));
    }
    // Along the direction that does not collapse, into the surface.
    let k = if la < lb { 1 } else { 0 };
    let d = [du, dv][k];
    let h = 1e-5 * (d[1] - d[0]) * if uv[k] < 0.5 * (d[0] + d[1]) { 1.0 } else { -1.0 };
    let n = |m: f64| {
        let mut q = uv;
        q[k] += m * h;
        let (_, a, b) = s.d1(q[0], q[1]);
        unit(cross(a, b))
    };
    unit(add(mul(sub(n(1.0), n(2.0)), 3.0), n(3.0)))
}

/// Signed distance from p to a free-form surface (positive on its normal's side) and the foot's
/// parameters, searched from `hint`. Past the surface's end, to its tangent plane there.
pub(crate) fn distance(s: &Surface, p: P3, hint: Option<P2>) -> (f64, P2) {
    let uv = s.invert(p, hint);
    let (q, n) = place(s, uv);
    let w = sub(p, q);
    let x = dot(w, n);
    let (du, dv) = s.domain();
    let inside = |t: f64, d: [f64; 2], per: Option<f64>| per.is_some() || t > d[0] && t < d[1];
    if inside(uv[0], du, s.uperiod()) && inside(uv[1], dv, s.vperiod()) { (len(w).copysign(x), uv) } else { (x, uv) }
}

const DEG: usize = 5;

/// One direction of the fit: its breaks (with their multiplicities in the knots) and the
/// parameters it goes through.
struct Dir {
    at: Vec<f64>,
    mult: Vec<usize>,
}

impl Dir {
    /// The breaks of k within [a, b]. The offset is a class rougher than the surface: where that
    /// is less than C2 the fit may bend.
    fn new(k: &[(f64, usize)], a: f64, b: f64) -> Dir {
        let eps = 1e-9 * (b - a);
        let (mut at, mut mult) = (vec![a], vec![DEG + 1]);
        for &(x, class) in k.iter().filter(|x| x.0 > a + eps && x.0 < b - eps) {
            at.push(x);
            mult.push(if class < 2 { DEG } else { DEG - 1 });
        }
        at.push(b);
        mult.push(DEG + 1);
        Dir { at, mult }
    }
    fn knots(&self) -> Knots {
        Knots::from_mults(DEG, &self.at, &self.mult)
    }
    fn sites(k: &Knots) -> Vec<f64> {
        let n = k.n();
        let mut s: Vec<f64> = (0..n).map(|i| k.k[i + 1..=i + DEG].iter().sum::<f64>() / DEG as f64).collect();
        (s[0], s[n - 1]) = k.domain();
        s
    }
    /// Splits the pieces whose error is too large.
    fn split(&mut self, err: &[f64], tol: f64) -> bool {
        let (mut at, mut mult) = (vec![self.at[0]], vec![self.mult[0]]);
        for (i, &e) in err.iter().enumerate() {
            let (a, b) = (self.at[i], self.at[i + 1]);
            let n = if e > tol { (1.2 * (e / tol).powf(1.0 / (DEG + 1) as f64)).ceil().clamp(2.0, 8.0) as usize } else { 1 };
            for j in 1..n {
                at.push(a + (b - a) * j as f64 / n as f64);
                mult.push(1);
            }
            at.push(b);
            mult.push(self.mult[i + 1]);
        }
        let grown = at.len() > self.at.len();
        (self.at, self.mult) = (at, mult);
        grown
    }
}

/// The nonzero basis functions at t in the span s.
fn basis(k: &Knots, s: usize, t: f64) -> [f64; DEG + 1] {
    let mut n = [0.0; DEG + 1];
    n[0] = 1.0;
    for j in 1..=DEG {
        let mut saved = 0.0;
        for r in 0..j {
            let (lo, hi) = (k.k[s + 1 + r - j], k.k[s + 1 + r]);
            let x = n[r] / (hi - lo);
            n[r] = saved + (hi - t) * x;
            saved = (t - lo) * x;
        }
        n[j] = saved;
    }
    n
}

/// The banded system of the values at the sites, eliminated once for many right-hand sides (it is
/// totally positive, so no rows need to change places).
struct Band {
    n: usize,
    /// Row i holds the columns i - DEG ..= i + DEG.
    a: Vec<[f64; 2 * DEG + 1]>,
}

impl Band {
    fn new(k: &Knots, sites: &[f64]) -> R<Band> {
        let n = k.n();
        let mut a = vec![[0.0; 2 * DEG + 1]; n];
        for (i, &t) in sites.iter().enumerate() {
            let mut s = DEG;
            while s + 1 < n && k.k[s + 1] <= t {
                s += 1;
            }
            for (r, v) in basis(k, s, t).into_iter().enumerate() {
                let (col, c) = (s - DEG + r, v);
                if c != 0.0 {
                    let at = (col + DEG).checked_sub(i).filter(|&x| x <= 2 * DEG).ok_or("shell: a free-form face does not fit")?;
                    a[i][at] = c;
                }
            }
        }
        for i in 0..n {
            let p = a[i][DEG];
            if !(p.abs() > 1e-14) {
                return Err("shell: a free-form face does not fit".into());
            }
            for j in i + 1..(i + DEG + 1).min(n) {
                let f = a[j][DEG + i - j] / p;
                a[j][DEG + i - j] = f;
                for c in i + 1..(i + DEG + 1).min(n) {
                    a[j][DEG + c - j] -= f * a[i][DEG + c - i];
                }
            }
        }
        Ok(Band { n, a })
    }
    /// Solves in place for the values b[at(0)], b[at(1)], ...
    fn solve(&self, b: &mut [P3], at: impl Fn(usize) -> usize) {
        for i in 0..self.n {
            for j in i.saturating_sub(DEG)..i {
                b[at(i)] = madd(b[at(i)], b[at(j)], -self.a[i][DEG + j - i]);
            }
        }
        for i in (0..self.n).rev() {
            for j in i + 1..(i + DEG + 1).min(self.n) {
                b[at(i)] = madd(b[at(i)], b[at(j)], -self.a[i][DEG + j - i]);
            }
            b[at(i)] = mul(b[at(i)], 1.0 / self.a[i][DEG]);
        }
    }
}

/// The breaks of a surface's two directions, each with its class (how often it can be derived).
fn breaks(s: &Surface) -> R<[Vec<(f64, usize)>; 2]> {
    let of = |k: &Knots| {
        let (x, m) = k.distinct();
        x.into_iter().zip(m).map(|(x, m)| (x, k.deg.saturating_sub(m))).collect::<Vec<_>>()
    };
    Ok(match s {
        Surface::Nurbs(n) => [of(&n.ku), of(&n.kv)],
        Surface::Revolution(c, ..) => match &**c {
            Curve::Nurbs(n) => [Vec::new(), of(&n.kn)],
            _ => [Vec::new(), Vec::new()],
        },
        _ => return Err("shell: a face of this kind cannot be offset yet".into()),
    })
}

/// The surface S + d n over the parameters `lo..hi` of the face, within `tol`.
pub(crate) fn offset(s: &Surface, lo: P2, hi: P2, d: f64, tol: f64) -> R<Surface> {
    offset_to(s, lo, hi, 0.05, d, tol)
}

/// The same with the part `more` of the face's extent beside it, as far as the surface goes.
pub(crate) fn offset_to(s: &Surface, lo: P2, hi: P2, more: f64, d: f64, tol: f64) -> R<Surface> {
    let (du, dv) = s.domain();
    let per = [s.uperiod().is_some(), s.vperiod().is_some()];
    // A little more than the face where the surface goes on: its edges may move outwards.
    let mut rg = [[0.0; 2]; 2];
    for k in 0..2 {
        let dom = [du, dv][k];
        if !(dom[0].is_finite() && dom[1].is_finite()) {
            return Err("shell: a face of this kind cannot be offset yet".into());
        }
        let pad = more * (hi[k] - lo[k]);
        rg[k] = if per[k] { dom } else { [(lo[k] - pad).max(dom[0]), (hi[k] + pad).min(dom[1])] };
        if !(rg[k][1] > rg[k][0]) {
            return Err("shell: a free-form face without extent".into());
        }
    }
    let point = |u: f64, v: f64| { let (p, n) = place(s, [u, v]); madd(p, n, d) };
    // The offset must not fold in the face.
    let check = |u: f64, v: f64, fit: &NurbsS| {
        if !per[0] && (u < lo[0] || u > hi[0]) || !per[1] && (v < lo[1] || v > hi[1]) {
            return Ok(());
        }
        let ((_, a, b), (_, p, q)) = (s.d1(u, v), fit.d1_deboor(u, v));
        // The offset's derivatives in terms of the surface's: both 1 - d k positive.
        let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
        let det = aa * bb - ab * ab;
        let co = |x: P3| [(dot(x, a) * bb - dot(x, b) * ab) / det, (dot(x, b) * aa - dot(x, a) * ab) / det];
        let (m, n) = (co(p), co(q));
        let (tr, dt) = (m[0] + n[1], m[0] * n[1] - m[1] * n[0]);
        // The smaller of the two factors.
        let least = 0.5 * tr - (0.25 * tr * tr - dt).max(0.0).sqrt();
        if least > 1e-3 { Ok(()) } else { Err("shell: a free-form face folds when moved".into()) }
    };
    Ok(Surface::Nurbs(Shared::new(fit(&point, breaks(s)?, rg, tol, &check)?)))
}

/// The surface S + d n over the range `rg` of its parameters, whether it folds there or not.
pub(crate) fn offset_any(s: &Surface, rg: [[f64; 2]; 2], d: f64, tol: f64) -> R<Surface> {
    let br = if let Surface::Extrusion(c, _) = s {
        match &**c {
            Curve::Nurbs(n) => {
                let (x, m) = n.kn.distinct();
                [x.into_iter().zip(m).map(|(x, m)| (x, n.kn.deg.saturating_sub(m))).collect(), Vec::new()]
            }
            Curve::Ellipse { .. } => [Vec::new(), Vec::new()],
            _ => return Err("shell: a face of this kind cannot be offset yet".into()),
        }
    } else {
        breaks(s)?
    };
    // Past the seam of a closed one the same places come again.
    let [bu, bv] = br;
    let again = |b: Vec<(f64, usize)>, t: Option<f64>| match t {
        Some(t) => [-t, 0.0, t].iter().flat_map(|m| b.iter().map(move |x| (x.0 + m, x.1))).fold(Vec::new(), |mut v: Vec<(f64, usize)>, x| {
            match v.last_mut() {
                Some(l) if (x.0 - l.0).abs() < 1e-9 * t => l.1 = l.1.min(x.1),
                _ => v.push(x),
            }
            v
        }),
        None => b,
    };
    let br = [again(bu, s.uperiod()), again(bv, s.vperiod())];
    let point = |u: f64, v: f64| { let (p, n) = place(s, [u, v]); madd(p, n, d) };
    Ok(Surface::Nurbs(Shared::new(fit(&point, br, rg, tol, &|_, _, _| Ok(()))?)))
}

/// A spline surface through `point` over the range `rg`, within `tol` of it; `check` sees it at
/// places all over. (breaks: where the points change their law, with how often they can be derived.)
pub(crate) fn fit(point: &dyn Fn(f64, f64) -> P3, breaks: [Vec<(f64, usize)>; 2], rg: [[f64; 2]; 2], tol: f64, check: &dyn Fn(f64, f64, &NurbsS) -> R<()>) -> R<NurbsS> {
    let [bu, bv] = breaks;
    let mut dir = [Dir::new(&bu, rg[0][0], rg[0][1]), Dir::new(&bv, rg[1][0], rg[1][1])];
    // Seen along few lines until it seems to do, then along many.
    let mut lines = 12;
    for _ in 0..14 {
        crate::budget::check("shell")?;
        let k = [dir[0].knots(), dir[1].knots()];
        let st = [Dir::sites(&k[0]), Dir::sites(&k[1])];
        let (nu, nv) = (st[0].len(), st[1].len());
        if nu * nv > 150_000 {
            break;
        }
        let mut b: Vec<P3> = st[0].iter().flat_map(|&u| st[1].iter().map(move |&v| (u, v))).map(|(u, v)| point(u, v)).collect();
        let bands = [Band::new(&k[0], &st[0])?, Band::new(&k[1], &st[1])?];
        for i in 0..nu {
            bands[1].solve(&mut b, |j| i * nv + j);
        }
        for j in 0..nv {
            bands[0].solve(&mut b, |i| i * nv + j);
        }
        let pw = b.iter().map(|p| [p[0], p[1], p[2], 1.0]).collect();
        let fit = NurbsS::new(k[0].clone(), k[1].clone(), pw, false, tol);
        // Along the lines through the sites of the other direction the fit errs in one alone.
        // (Asked a few times in every piece: no use working out each piece's polynomial.)
        let off = |u: f64, v: f64| dist(fit.d1_deboor(u, v).0, point(u, v));
        let mut grown = false;
        loop {
        for q in 0..2 {
            let other: Vec<f64> = st[1 - q].iter().copied().step_by((st[1 - q].len() / lines).max(1)).collect();
            // Five places in each piece.
            let xs: Vec<f64> = dir[q].at.windows(2).flat_map(|w| [0.07, 0.31, 0.5, 0.77, 0.94].map(|x| w[0] + (w[1] - w[0]) * x)).collect();
            let there = if q == 0 { fit.lattice(&xs, &other) } else { fit.lattice(&other, &xs) };
            let mut err = vec![0.0f64; dir[q].at.len() - 1];
            for (i, &x) in xs.iter().enumerate() {
                for (j, &y) in other.iter().enumerate() {
                    let d = if q == 0 { dist(there[i * other.len() + j], point(x, y)) } else { dist(there[j * xs.len() + i], point(y, x)) };
                    err[i / 5] = if d.is_finite() { err[i / 5].max(d) } else { f64::MAX };
                }
            }
            grown |= dir[q].split(&err, 0.25 * tol);
        }
        if grown || lines == 40 {
            break;
        }
        lines = 40;
        }
        if grown {
            continue;
        }
        // Between the lines both errors add up.
        for wu in dir[0].at.windows(2) {
            for wv in dir[1].at.windows(2) {
                for (x, y) in [(0.23, 0.61), (0.68, 0.19), (0.45, 0.88)] {
                    let (u, v) = (wu[0] + (wu[1] - wu[0]) * x, wv[0] + (wv[1] - wv[0]) * y);
                    if !(off(u, v) <= tol) {
                        if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                            eprintln!("fit off {:e} of {tol:e} at {u} {v}, pieces {} {}", off(u, v), dir[0].at.len(), dir[1].at.len());
                        }
                        return Err("shell: a free-form face does not fit".into());
                    }
                    check(u, v, &fit)?;
                }
            }
        }
        return Ok(fit);
    }
    if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
        for (q, d) in dir.iter().enumerate() {
            let n = d.at.len();
            let m = d.at.windows(2).map(|w| w[1] - w[0]).fold(f64::INFINITY, f64::min);
            let at: Vec<f64> = d.at.windows(2).filter(|w| w[1] - w[0] < 3.0 * m).map(|w| w[0]).take(6).collect();
            eprintln!("fit: direction {q} over {} {}: {n} breaks, shortest {m:e} at {at:?}, mults {:?}", d.at[0], d.at[n - 1], &d.mult[..n.min(8)]);
        }
    }
    Err("shell: a free-form face needs too many pieces".into())
}

/// A smooth edge (or a seam) moved with its faces: over the old edge's parameter t the middle of
/// the points straight across from it on each face.
pub(crate) struct Moved<'a> {
    c: &'a Curve,
    f: Vec<&'a GFace>,
    d: f64,
    hint: Vec<Option<P2>>,
    /// The edge's own parameter curves on the faces, over its range.
    pcs: Vec<Option<&'a PCurve>>,
    own: (f64, f64),
    lim: (f64, f64),
}

impl<'a> Moved<'a> {
    pub(crate) fn new(g: &'a GBrep, e: usize, f: [usize; 2], d: f64) -> R<Moved<'a>> {
        let ed = &g.edges[e];
        let c = ed.curve.as_ref().unwrap();
        if !(ed.t1 > ed.t0) {
            return Err("shell: a smooth edge runs backwards".into());
        }
        let f: Vec<usize> = if f[0] == f[1] { vec![f[0]] } else { f.to_vec() };
        let hint = f.iter().map(|&f| ed.pcs.iter().find(|x| x.0 == f).map(|x| x.1.at(0.5 * (ed.t0 + ed.t1)))).collect();
        let pcs = f.iter().map(|&f| ed.pcs.iter().find(|x| x.0 == f).map(|x| &x.1)).collect();
        let (lo, hi) = c.domain();
        // Past the old ends as far as the curve goes, but no more than its own length.
        let l = ed.t1 - ed.t0;
        let closed = ed.v0 == ed.v1;
        let lim = if closed { (ed.t0, ed.t1) } else if matches!(c, Curve::Nurbs(_)) { (lo.max(ed.t0 - l), hi.min(ed.t1 + l)) } else { (ed.t0 - l, ed.t1 + l) };
        Ok(Moved { c, f: f.into_iter().map(|f| &g.faces[f]).collect(), d, hint, pcs, own: (ed.t0, ed.t1), lim })
    }
    pub(crate) fn at(&self, t: f64) -> P3 {
        let p = self.c.at(t);
        let mut m = [0.0; 3];
        for ((f, h), pc) in self.f.iter().zip(&self.hint).zip(&self.pcs) {
            // The hint is the edge's middle: on a closed surface it keeps to one side.
            let uv = f.surf.invert(p, if free(&f.surf) { pc.filter(|_| t >= self.own.0 && t <= self.own.1).map(|c| c.at(t)) } else { *h });
            let (q, n) = place(&f.surf, uv);
            m = add(m, madd(q, n, if f.rev { -self.d } else { self.d }));
        }
        mul(m, 1.0 / self.f.len() as f64)
    }
    fn d1(&self, t: f64, h: f64) -> (P3, P3) {
        // From the side h points to, over four steps: long ones, as the points of a fitted surface
        // and near its poles are good to about 1e-9 only.
        let p = self.at(t);
        let q = [mul(p, -25.0), mul(self.at(t + h), 48.0), mul(self.at(t + 2.0 * h), -36.0), mul(self.at(t + 3.0 * h), 16.0), mul(self.at(t + 4.0 * h), -3.0)];
        (p, mul(q.into_iter().fold([0.0; 3], add), 1.0 / (12.0 * h)))
    }
    /// The parameter near t0 where `f` is zero on the moved edge.
    pub(crate) fn meet(&self, t0: f64, l: f64, f: impl Fn(P3) -> f64, tol: f64) -> Option<f64> {
        let clamp = |t: f64| t.clamp(self.lim.0, self.lim.1);
        let s = 1e-3 * l;
        let (mut a, mut b) = (t0, if t0 + s > self.lim.1 { t0 - s } else { t0 + s });
        let (mut fa, mut fb) = (f(self.at(a)), f(self.at(b)));
        for _ in 0..40 {
            if fb.abs() <= tol {
                return Some(b);
            }
            if fa.abs() <= tol {
                return Some(a);
            }
            if fb == fa {
                return None;
            }
            let x = clamp(b - fb * (b - a) / (fb - fa));
            (a, fa) = (b, fb);
            b = x;
            fb = f(self.at(b));
        }
        None
    }
    /// The parameter near t0 whose point is nearest q.
    pub(crate) fn nearest(&self, t0: f64, l: f64, q: P3) -> f64 {
        let h = 2e-3 * l;
        let mut t = t0;
        for _ in 0..30 {
            // Seen from inside the old edge: past its ends the faces may be at theirs.
            let h = if t + 4.0 * h > self.lim.1 || t <= self.own.1 && t + 4.0 * h > self.own.1 { -h } else { h };
            let (p, d) = self.d1(t, h);
            if dist(p, q) <= 1e-13 * len(p).max(len(d) * l) {
                break;
            }
            let x = dot(sub(q, p), d) / dot(d, d);
            let n = (t + x).clamp(self.lim.0, self.lim.1);
            let done = (n - t).abs() < 1e-13 * l;
            t = n;
            if done {
                break;
            }
        }
        t
    }
    /// The moved edge over [a, b]: a line or circle where it is one, else a fitted spline.
    pub(crate) fn curve(&self, a: f64, b: f64, tol: f64) -> R<(Curve, f64, f64)> {
        let n = 16;
        let qs: Vec<P3> = (0..=n).map(|k| self.at(a + (b - a) * k as f64 / n as f64)).collect();
        let closed = dist(qs[0], qs[n]) < tol;
        match self.c {
            Curve::Line { .. } => {
                let l = dist(qs[0], qs[n]);
                let x = unit(sub(qs[n], qs[0]));
                if l > 10.0 * tol && qs.iter().all(|q| len(cross(sub(*q, qs[0]), x)) <= tol) {
                    return Ok((Curve::Line { p: qs[0], d: x }, 0.0, l));
                }
            }
            Curve::Circle { ax, .. } => {
                let o = madd(ax.o, ax.z, dot(sub(qs[n / 2], ax.o), ax.z));
                let r = dist(qs[n / 2], o);
                if r > 10.0 * tol && qs.iter().all(|q| dot(sub(*q, o), ax.z).abs() <= tol && (dist(*q, o) - r).abs() <= tol) {
                    let c = Curve::Circle { ax: Ax { o, ..*ax }, r };
                    let t0 = c.project(qs[0], Some(a));
                    let t1 = if closed { t0 + b - a } else { c.project(qs[n], Some(b)) };
                    if t1 > t0 {
                        return Ok((c, t0, t1));
                    }
                }
            }
            _ => {}
        }
        let mut ts = vec![a];
        if let Curve::Nurbs(c) = self.c {
            let eps = 1e-4 * (b - a);
            ts.extend(c.kn.distinct().0.into_iter().filter(|&t| t > a + eps && t < b - eps));
        }
        ts.push(b);
        let mut todo: Vec<[f64; 2]> = ts.windows(2).rev().map(|w| [w[0], w[1]]).collect();
        let mut done: Vec<(f64, f64, [(P3, P3); 2])> = Vec::new();
        while let Some([x, y]) = todo.pop() {
            let h = 0.05 * (y - x);
            let e = [self.d1(x, h), self.d1(y, -h)];
            let mut off: f64 = 0.0;
            for s in [0.2, 0.5, 0.8] {
                let q = crate::gbool::hermite3(e[0].0, e[0].1, e[1].0, e[1].1, y - x, s);
                off = off.max(dist(q, self.at(x + (y - x) * s)));
            }
            if off <= tol {
                // (The piece may go round half a circle: its chord tells nothing.)
                if [(x, &e[0]), (y, &e[1])].iter().any(|(t, m)| dot(m.1, self.c.d1(*t).1) <= 0.0) {
                    return Err("shell: a smooth edge turns when moved".into());
                }
                done.push((x, y, e));
            } else if done.len() + todo.len() > 1000 || y - x < 1e-5 * (b - a) {
                if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                    eprintln!("moved edge over {a} {b}: piece {x} {y} off {off:e} of {tol:e}, {} pieces", done.len() + todo.len());
                    for k in 0..=8 {
                        let q = x + (y - x) * k as f64 / 8.0;
                        let p = self.c.at(q);
                        let f: Vec<_> = self.f.iter().map(|f| { let uv = f.surf.invert(p, None); (uv, dist(p, f.surf.at(uv[0], uv[1])), normal(&f.surf, uv)) }).collect();
                        eprintln!("  {q} {:?} {f:?}", self.at(q));
                    }
                }
                return Err("shell: a moved edge needs too many pieces".into());
            } else {
                let m = 0.5 * (x + y);
                todo.push([m, y]);
                todo.push([x, m]);
            }
        }
        let mut poles = vec![done[0].2[0].0];
        let (mut knots, mut mults) = (vec![a], vec![4]);
        for (k, (x, y, e)) in done.iter().enumerate() {
            // Where the moved surface bends in its parameters the curve may run on at another pace.
            if k > 0 {
                mults.push(if dist(done[k - 1].2[1].1, e[0].1) > 1e-6 * len(e[0].1) { 3 } else { 2 });
                if mults[k] == 3 {
                    poles.push(e[0].0);
                }
            }
            let h = (y - x) / 3.0;
            poles.push(madd(e[0].0, e[0].1, h));
            poles.push(madd(e[1].0, e[1].1, -h));
            knots.push(*y);
        }
        mults.push(4);
        poles.push(done.last().unwrap().2[1].0);
        Ok((Curve::Nurbs(Shared::new(Nurbs::new(3, &poles, None, &knots, &mults))), a, b))
    }
}

/// Gives every edge the tolerance its parameter curves need, measured at places that follow no
/// pattern (a fit's own estimate looks near its samples), and its vertices no less. An edge may
/// be off by `most` of it. Those before `from` are left as they are.
pub(crate) fn measure(g: &mut GBrep, from: usize, most: impl Fn(usize) -> f64) -> R<()> {
    // Edges that pipes or rings took the place of are still listed, but in no wire.
    let mut used: Vec<Vec<usize>> = vec![Vec::new(); g.edges.len()];
    for (fi, f) in g.faces.iter().enumerate() {
        f.wires.iter().flatten().for_each(|u| used[u.0].push(fi));
    }
    for e in from..g.edges.len() {
        let ed = &g.edges[e];
        let Some(c) = &ed.curve else { continue };
        let mut off: f64 = 0.0;
        for (f, pc, pc2) in ed.pcs.iter().filter(|x| used[e].contains(&x.0)) {
            let s = &g.faces[*f].surf;
            for pc in [Some(pc), pc2.as_ref()].into_iter().flatten() {
                // Lines and sinusoids are what the edge is, or nowhere near it; a fit wavers from piece
                // to piece.
                let n = match pc {
                    PCurve::Spline { knots, .. } => (3 * knots.len()).clamp(16, 1000),
                    _ => 5,
                };
                for k in 0..n {
                    let x = match k {
                        0 => 0.0,
                        1 => 1.0,
                        _ => (k as f64 * 0.618_033_988_749_894_9).fract(),
                    };
                    let t = ed.t0 + (ed.t1 - ed.t0) * x;
                    let q = pc.at(t);
                    off = off.max(dist(c.at(t), s.at(q[0], q[1])));
                }
            }
        }
        if !(off <= most(e).max(ed.tol)) {
            if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                eprintln!("moved edge e{e} off its faces {:?} by {off:e}", used[e]);
            }
            return Err("shell: a moved edge is off its faces".into());
        }
        let tol = ed.tol.max(1.1 * off);
        let (v0, v1) = (ed.v0, ed.v1);
        g.edges[e].tol = tol;
        for v in [v0, v1] {
            g.verts[v].tol = g.verts[v].tol.max(tol);
        }
    }
    Ok(())
}

/// Lets the parameter curves of edges that end at a pole of a free-form face end where the pole's
/// line does: in space the point is the same for any parameter along it.
pub(crate) fn pin_poles(g: &mut GBrep) {
    for fi in 0..g.faces.len() {
        if !free(&g.faces[fi].surf) {
            continue;
        }
        let mut pins: Vec<(usize, bool, P2)> = Vec::new();
        for w in &g.faces[fi].wires {
            let n = w.len();
            for k in 0..n {
                let (e, fw) = w[k];
                let ed = &g.edges[e];
                let (None, Some((_, pc, _))) = (&ed.curve, ed.pcs.iter().find(|x| x.0 == fi)) else { continue };
                let (a, b) = if fw { (pc.at(ed.t0), pc.at(ed.t1)) } else { (pc.at(ed.t1), pc.at(ed.t0)) };
                let ((p, pf), (q, qf)) = (w[(k + n - 1) % n], w[(k + 1) % n]);
                // The edge before it ends there, the one after it begins there.
                pins.push((p, pf, a));
                pins.push((q, !qf, b));
            }
        }
        for (e, last, to) in pins {
            let s = &g.faces[fi].surf;
            let ed = &g.edges[e];
            let (Some(c), Some(i)) = (&ed.curve, ed.pcs.iter().position(|x| x.0 == fi && x.2.is_none())) else { continue };
            let PCurve::Spline { knots, poles } = &ed.pcs[i].1 else { continue };
            let (mut poles, n) = (poles.clone(), knots.len() - 1);
            let (x, y) = if last { (knots[n - 1], knots[n]) } else { (knots[1], knots[0]) };
            let (from, near, end) = if last { (3 * n - 3, 3 * n - 1, 3 * n) } else { (3, 1, 0) };
            let a = poles[from];
            let m = s.invert(c.at(0.5 * (x + y)), Some([0.5 * (a[0] + to[0]), 0.5 * (a[1] + to[1])]));
            // The slope at the end of the parabola through the piece's start, its middle and the pole.
            for k in 0..2 {
                poles[end][k] = to[k];
                poles[near][k] = to[k] - (a[k] - 4.0 * m[k] + 3.0 * to[k]) / 3.0;
            }
            let pc = PCurve::Spline { knots: knots.clone(), poles };
            let ed = &mut g.edges[e];
            ed.pcs[i].1 = pc;
        }
    }
}

/// The solid with its revolved straight lines written as the cylinders and cones they are; None
/// where there are none.
pub(crate) fn plain_revolved(g: &GBrep) -> Option<GBrep> {
    let mut out: Option<GBrep> = None;
    for (fi, f) in g.faces.iter().enumerate() {
        let Surface::Revolution(c, o, a) = &f.surf else { continue };
        let (lo, hi) = c.domain();
        let (v0, v1) = if lo.is_finite() && hi.is_finite() { (lo, hi) } else { (0.0, 1.0) };
        let (p, q) = (c.at(v0), c.at(v1));
        let l = dist(p, q);
        // Straight, and at an even pace.
        if !(l > 0.0) || !(1..8).all(|k| { let s = k as f64 / 8.0; dist(c.at(v0 + (v1 - v0) * s), madd(p, sub(q, p), s)) <= 1e-12 * l }) {
            continue;
        }
        let z = unit(*a);
        let w = sub(p, *o);
        let h = dot(w, z);
        let rad = sub(w, mul(z, h));
        let r = len(rad);
        let along = dot(sub(q, p), z);
        let seam = f.wires.iter().flatten().any(|u| f.wires.iter().flatten().filter(|w| w.0 == u.0).count() > 1);
        if along.abs() <= 1e-12 * l && !seam && !f.wires.iter().flatten().any(|u| g.edges[u.0].curve.is_none()) {
            // Square to the axis: a plane, with the normal the turning line had.
            let m = f.surf.normal(0.5, 0.5 * (v0 + v1));
            let x = unit(sub(q, p));
            let z = mul(z, dot(m, z).signum());
            let out = out.get_or_insert_with(|| g.clone());
            out.faces[fi].surf = Surface::Plane(Ax { o: p, z, x, y: cross(z, x) });
            for e in out.edges.iter_mut() {
                e.pcs.retain(|x| x.0 != fi);
            }
            continue;
        }
        if !(r > 1e-9 * l) || along.abs() < 1e-6 * l {
            continue;
        }
        let x = mul(rad, 1.0 / r);
        // The line must lie in a plane with the axis.
        if dot(sub(q, p), cross(z, x)).abs() > 1e-12 * l {
            continue;
        }
        let ax = Ax { o: madd(*o, z, h), z, x, y: cross(z, x) };
        let up = along.signum();
        let sa = dot(sub(q, p), x) * up / l;
        let surf = if sa.abs() < 1e-13 { Surface::Cyl(ax, r) } else { Surface::Cone(ax, r, sa.asin()) };
        let k = up * l / (v1 - v0);
        if (0..6).any(|i| { let (u, v) = (i as f64, v0 + (v1 - v0) * i as f64 / 5.0); dist(f.surf.at(u, v), surf.at(u, k * (v - v0))) > 1e-11 * (l + r) }) {
            continue;
        }
        let out = out.get_or_insert_with(|| g.clone());
        let nf = &mut out.faces[fi];
        nf.surf = surf;
        if k < 0.0 {
            // Its normal points the other way now.
            nf.rev = !nf.rev;
            for w in nf.wires.iter_mut() {
                w.reverse();
                w.iter_mut().for_each(|u| u.1 = !u.1);
            }
        }
        let m = |p: P2| [p[0], k * (p[1] - v0)];
        let d = |p: P2| [p[0], k * p[1]];
        let scaled = |pc: &PCurve| match pc {
            PCurve::Line { o, d: e } => PCurve::Line { o: m(*o), d: d(*e) },
            PCurve::Trig { o, d: e, x, y } => PCurve::Trig { o: m(*o), d: d(*e), x: d(*x), y: d(*y) },
            PCurve::Spline { knots, poles } => PCurve::Spline { knots: knots.clone(), poles: poles.iter().map(|p| m(*p)).collect() },
        };
        for e in out.edges.iter_mut() {
            for (_, pc, pc2) in e.pcs.iter_mut().filter(|x| x.0 == fi) {
                *pc = scaled(pc);
                *pc2 = pc2.as_ref().map(|p| scaled(p));
                // A seam's first curve is that of its forward use, which is the other one now.
                if let (true, Some(p2)) = (k < 0.0, pc2.as_mut()) {
                    std::mem::swap(pc, p2);
                }
            }
        }
    }
    out
}
