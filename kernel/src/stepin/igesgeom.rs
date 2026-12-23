//! Curves and surfaces of IGES entities in the kernel's forms.

use super::*;
use crate::fxhash::FxSet;
use crate::iges::{Entity, File as Iges};

/// A curve with the stretch of it that is meant.
#[derive(Clone, Debug)]
pub(super) struct Piece {
    pub c: Curve,
    pub t0: f64,
    pub t1: f64,
    /// The stretch in the file's own parameter.
    pub own: (f64, f64),
}

impl Piece {
    fn new(c: Curve, t0: f64, t1: f64) -> Self { Piece { c, t0, t1, own: (t0, t1) } }
    pub fn start(&self) -> P3 { self.c.at(self.t0) }
    pub fn end(&self) -> P3 { self.c.at(self.t1) }
    pub fn length(&self) -> f64 {
        let at = |i: usize| self.c.at(self.t0 + (self.t1 - self.t0) * i as f64 / 16.0);
        (0..16).map(|i| dist(at(i), at(i + 1))).sum()
    }
    fn reversed(&self) -> Piece {
        let c = crate::convert::reversed(&self.c);
        let turn = |t: f64| match &self.c {
            Curve::Nurbs(n) => n.kn.k[0] + n.kn.k[n.kn.k.len() - 1] - t,
            _ => -t,
        };
        Piece { t0: turn(self.t1), t1: turn(self.t0), own: (self.own.1, self.own.0), c }
    }
    /// The parameter of the kernel's curve at the file's.
    fn at_own(&self, x: f64) -> f64 { self.t0 + (x - self.own.0) * (self.t1 - self.t0) / (self.own.1 - self.own.0) }
}

/// A matrix with orthonormal rows, and a translation.
#[derive(Clone, Copy)]
struct Place {
    r: [P3; 3],
    t: P3,
}

impl Place {
    fn dir(&self, v: P3) -> P3 { self.r.map(|r| dot(r, v)) }
    fn pt(&self, p: P3) -> P3 { add(self.dir(p), self.t) }
}

/// A frame that a mirroring transformation left left-handed: the same curve, seen from the other
/// side; for a surface of revolution its own mirror image.
fn righted(a: &Ax) -> Ax { Ax { z: cross(a.x, a.y), ..*a } }

/// A surface of the file.
pub(super) struct Sheet {
    /// As the file gives it, and as the elementary surface it may be in truth.
    pub raw: Surface,
    pub surf: Surface,
    /// Whether the normal of `surf` is the one the file's parameters give.
    pub same: bool,
    /// The file's (u, v) to those of `raw`: whether swapped, then scale and offset of each.
    map: Option<(bool, [P2; 2])>,
    /// The natural bounds, on `raw`.
    pub dom: Option<[P2; 2]>,
}

pub(super) struct Geo<'a> {
    pub f: &'a Iges,
    /// Surfaces that faces lie on or other surfaces are made from.
    pub used: std::cell::RefCell<FxSet<u32>>,
}

impl<'a> Geo<'a> {
    pub fn ent(&self, id: u32) -> R<&'a Entity> { self.f.ents.get(&id).ok_or_else(|| format!("IGES: no entity {id}")) }
    pub fn of(&self, id: u32, kind: u32) -> R<&'a Entity> {
        let e = self.ent(id)?;
        if e.kind == kind { Ok(e) } else { Err(format!("IGES: entity {} where {kind} belongs", e.kind)) }
    }

    /// The transformation of an entity with lengths scaled by k: the ones it refers to in turn come after it.
    fn place(&self, e: &Entity, k: f64) -> R<Option<Place>> {
        let mut out: Option<Place> = None;
        let mut next = e.transform;
        for _ in 0..16 {
            if next == 0 {
                return Ok(out);
            }
            let m = self.of(next, 124)?;
            if m.args.is_empty() {
                return Ok(out);
            }
            let a = m.nums(0, 12)?;
            let mut r = [[a[0], a[1], a[2]], [a[4], a[5], a[6]], [a[8], a[9], a[10]]];
            for i in 0..3 {
                for j in 0..=i {
                    let want = if i == j { 1.0 } else { 0.0 };
                    if !((dot(r[i], r[j]) - want).abs() < 1e-5) {
                        return Err("IGES: transformation that is no motion unsupported".into());
                    }
                }
            }
            // Written with few digits: made exactly orthonormal.
            let mirror = dot(cross(r[0], r[1]), r[2]) < 0.0;
            r[0] = unit(r[0]);
            r[1] = unit(sub(r[1], mul(r[0], dot(r[0], r[1]))));
            r[2] = mul(cross(r[0], r[1]), if mirror { -1.0 } else { 1.0 });
            let p = Place { r, t: [a[3] * k, a[7] * k, a[11] * k] };
            out = Some(match out {
                None => p,
                // First the inner one, then this.
                Some(q) => {
                    let col = |j: usize| p.dir([q.r[0][j], q.r[1][j], q.r[2][j]]);
                    let (x, y, z) = (col(0), col(1), col(2));
                    Place { r: [0, 1, 2].map(|i| [x[i], y[i], z[i]]), t: p.pt(q.t) }
                }
            });
            next = m.transform;
        }
        Err("IGES: cyclic transformation".into())
    }

    fn placed(&self, e: &Entity, k: f64, pieces: Vec<Piece>) -> R<Vec<Piece>> {
        let Some(m) = self.place(e, k)? else { return Ok(pieces) };
        let m = Motion { pt: &|p| m.pt(p), dir: &|v| m.dir(v) };
        Ok(pieces.into_iter().map(|p| {
            let c = match p.c.moved(&m) {
                Curve::Circle { ax, r } => Curve::Circle { ax: righted(&ax), r },
                Curve::Ellipse { ax, a, b } => Curve::Ellipse { ax: righted(&ax), a, b },
                c => c,
            };
            Piece { c, ..p }
        }).collect())
    }

    /// The pieces of a curve one after the other, lengths scaled by k.
    pub fn curve(&self, id: u32, k: f64, depth: usize) -> R<Vec<Piece>> {
        if depth > 16 {
            return Err("IGES: cyclic composite curve".into());
        }
        let e = self.ent(id)?;
        let spline = |deg: usize, ks: Vec<f64>, pw: Vec<[f64; 4]>, own: (f64, f64)| -> R<Piece> {
            let kn = Knots { deg, k: ks };
            let (a, b) = kn.domain();
            if !(b > a) || kn.k.windows(2).any(|w| !(w[1] >= w[0])) || pw.iter().any(|q| !(q[3] > 0.0)) {
                return Err("IGES: spline with wrong knots or weights".into());
            }
            let w0 = pw[0][3];
            let rational = pw.iter().any(|q| (q[3] - w0).abs() > 1e-14 * w0);
            let (kn, rows) = crate::convert::clamp(&kn, pw.into_iter().map(|q| vec![q]).collect());
            let mut pw = rows.concat();
            if !rational {
                pw.iter_mut().for_each(|q| *q = [q[0] / q[3], q[1] / q[3], q[2] / q[3], 1.0]);
            }
            let eps = 1e-9 * (b - a);
            let (t0, t1) = (own.0.max(a), own.1.min(b));
            if !(t1 > t0) || own.0 < a - eps || own.1 > b + eps {
                return Err("IGES: spline beyond its knots".into());
            }
            Ok(Piece { c: Curve::Nurbs(Box::new(Nurbs { kn, pw, rational, periodic: false, spans: SpanCache::default() })), t0, t1, own: (t0, t1) })
        };
        let line = |a: P3, b: P3| (dist(a, b) > 0.0).then(|| Piece { c: Curve::Line { p: a, d: unit(sub(b, a)) }, t0: 0.0, t1: dist(a, b), own: (0.0, 1.0) });
        let out = match e.kind {
            100 => {
                let a = e.nums(0, 7)?;
                let o = [a[1] * k, a[2] * k, a[0] * k];
                let (s, t) = ([(a[3] - a[1]) * k, (a[4] - a[2]) * k, 0.0], [(a[5] - a[1]) * k, (a[6] - a[2]) * k, 0.0]);
                let (r, r1) = (len(s), len(t));
                if !(r > 0.0) || (r - r1).abs() > 1e-3 * r {
                    return Err("IGES: arc whose ends differ in radius".into());
                }
                let from = s[1].atan2(s[0]);
                let mut by = (t[1].atan2(t[0]) - from).rem_euclid(TAU);
                if by < 1e-9 || TAU - by < 1e-9 {
                    by = TAU;
                }
                let x = unit(s);
                let ax = Ax { o, z: [0.0, 0.0, 1.0], x, y: [-x[1], x[0], 0.0] };
                let start = from.rem_euclid(TAU);
                vec![Piece { c: Curve::Circle { ax, r }, t0: 0.0, t1: by, own: (start, start + by) }]
            }
            102 => {
                let mut out = Vec::new();
                for i in 0..e.count(0)? {
                    out.extend(self.curve(e.at(i + 1)?, k, depth + 1)?);
                }
                out
            }
            104 => vec![conic(e, k)?],
            106 => {
                let n = e.count(1)?;
                let ps: Vec<P3> = match (e.int(0)?, e.form) {
                    (1, 11 | 63) => (0..n).map(|i| Ok([e.num(3 + 2 * i)? * k, e.num(4 + 2 * i)? * k, e.num(2)? * k])).collect::<R<_>>()?,
                    (2, 12) => (0..n).map(|i| Ok(mul(e.p3(2 + 3 * i)?, k))).collect::<R<_>>()?,
                    _ => return Err("IGES: point data that is no curve".into()),
                };
                ps.windows(2).filter_map(|w| line(w[0], w[1])).collect()
            }
            110 if e.form == 0 => line(mul(e.p3(0)?, k), mul(e.p3(3)?, k)).into_iter().collect(),
            110 => return Err("IGES: unbounded line as a curve".into()),
            112 => {
                let n = e.count(3)?;
                let ts = e.nums(4, n + 1)?;
                if n == 0 || ts.windows(2).any(|w| !(w[1] > w[0])) {
                    return Err("IGES: spline with wrong breaks".into());
                }
                // One spline through all segments that meet smoothly; a corner starts a new one.
                let mut runs: Vec<(Vec<f64>, Vec<P3>)> = Vec::new();
                for i in 0..n {
                    let c = e.nums(5 + n + 12 * i, 12)?;
                    let h = ts[i + 1] - ts[i];
                    let cubic = |j: usize| bezier([c[4 * j] * k, c[4 * j + 1] * k * h, c[4 * j + 2] * k * h * h, c[4 * j + 3] * k * h * h * h]);
                    let (x, y, z) = (cubic(0), cubic(1), cubic(2));
                    let q: Vec<P3> = (0..4).map(|m| [x[m], y[m], z[m]]).collect();
                    let l: f64 = q.windows(2).map(|w| dist(w[0], w[1])).sum();
                    let smooth = runs.last().is_some_and(|(ks, ps)| {
                        let h0 = ks[ks.len() - 1] - ks[ks.len() - 5];
                        let (p3, p2) = (ps[ps.len() - 1], ps[ps.len() - 2]);
                        dist(p3, q[0]) <= 1e-9 * l && dist(mul(sub(p3, p2), h / h0), sub(q[1], q[0])) <= 1e-7 * l
                    });
                    if let (true, Some((ks, ps))) = (smooth, runs.last_mut()) {
                        // The shared pole lies between its neighbours: the knot twice is enough.
                        ks.truncate(ks.len() - 2);
                        ks.extend([ts[i + 1]; 4]);
                        ps.pop();
                        ps.extend(&q[1..]);
                    } else {
                        runs.push(([[ts[i]; 4], [ts[i + 1]; 4]].concat(), q));
                    }
                }
                runs.into_iter().map(|(ks, ps)| {
                    let own = (ks[0], ks[ks.len() - 1]);
                    spline(3, ks, ps.into_iter().map(|q| [q[0], q[1], q[2], 1.0]).collect(), own)
                }).collect::<R<_>>()?
            }
            126 => {
                let (n, d) = (e.count(0)?, e.count(1)?);
                if d == 0 || d > 25 || n < d {
                    return Err("IGES: wrong spline degree".into());
                }
                let ks = e.nums(6, n + d + 2)?;
                let ws = e.nums(8 + n + d, n + 1)?;
                let from = 9 + 2 * n + d;
                let mut pw = Vec::with_capacity(n + 1);
                for i in 0..=n {
                    let (p, w) = (mul(e.p3(from + 3 * i)?, k), ws[i]);
                    pw.push([p[0] * w, p[1] * w, p[2] * w, w]);
                }
                let (a, b) = (ks[d], ks[n + 1]);
                let own = (e.num_or(from + 3 * n + 3, a)?, e.num_or(from + 3 * n + 4, b)?);
                if n == 1 && ws[0] == ws[1] {
                    let ps = [0, 1].map(|i| [pw[i][0] / ws[i], pw[i][1] / ws[i], pw[i][2] / ws[i]]);
                    let at = |t: f64| add(ps[0], mul(sub(ps[1], ps[0]), (t - a) / (b - a)));
                    line(at(own.0), at(own.1)).map(|p| Piece { own, ..p }).into_iter().collect()
                } else {
                    vec![spline(d, ks, pw, own)?]
                }
            }
            n => return Err(format!("IGES: curve entity {n} unsupported")),
        };
        self.placed(e, k, out)
    }

    /// The pieces of a boundary in space, lines and arcs as such.
    pub fn boundary(&self, id: u32) -> R<Vec<Piece>> { Ok(self.curve(id, self.f.unit, 0)?.into_iter().map(plain).collect()) }

    /// The one piece of a curve a surface is made from.
    fn profile(&self, id: u32) -> R<Piece> {
        let mut p = self.curve(id, self.f.unit, 0)?;
        match p.len() {
            1 => Ok(p.remove(0)),
            _ => Err("IGES: surface over a composite curve unsupported".into()),
        }
    }

    fn point(&self, id: u32) -> R<P3> {
        let e = self.of(id, 116)?;
        let p = mul(e.p3(0)?, self.f.unit);
        Ok(self.place(e, self.f.unit)?.map_or(p, |m| m.pt(p)))
    }
    fn direction(&self, id: u32) -> R<P3> {
        let e = self.of(id, 123)?;
        let d = e.p3(0)?;
        if !(len(d) > 0.0) {
            return Err("IGES: direction without length".into());
        }
        Ok(unit(self.place(e, 1.0)?.map_or(d, |m| m.dir(d))))
    }
    fn frame(&self, e: &Entity, o: usize, z: usize, x: usize) -> R<Ax> {
        let z = if e.at(z)? == 0 { [0.0, 0.0, 1.0] } else { self.direction(e.at(z)?)? };
        let x = if e.at(x)? == 0 { None } else { Some(self.direction(e.at(x)?)?) };
        Ok(Ax::new(self.point(e.at(o)?)?, z, x))
    }

    pub fn sheet(&self, id: u32, depth: usize) -> R<Sheet> {
        if depth > 16 {
            return Err("IGES: cyclic surface".into());
        }
        self.used.borrow_mut().insert(id);
        let e = self.ent(id)?;
        let k = self.f.unit;
        let len_at = |i: usize| -> R<f64> {
            let r = e.num(i)? * k;
            if r > 0.0 { Ok(r) } else { Err("IGES: radius not positive".into()) }
        };
        let unit_map = Some((false, [[1.0, 0.0], [1.0, 0.0]]));
        let (raw, map, dom) = match e.kind {
            108 => {
                let n = e.p3(0)?;
                let l = len(n);
                if !(l > 0.0) {
                    return Err("IGES: plane without a normal".into());
                }
                (Surface::Plane(Ax::new(mul(n, e.num(3)? * k / (l * l)), n, None)), None, None)
            }
            114 => {
                let (m, n) = (e.count(2)?, e.count(3)?);
                let (tu, tv) = (e.nums(4, m + 1)?, e.nums(5 + m, n + 1)?);
                if m == 0 || n == 0 || tu.windows(2).chain(tv.windows(2)).any(|w| !(w[1] > w[0])) {
                    return Err("IGES: spline with wrong breaks".into());
                }
                let from = 6 + m + n;
                // One polynomial patch after the other; each strip has one more after its last.
                let mut pw = vec![[0.0, 0.0, 0.0, 1.0]; (3 * m + 1) * (3 * n + 1)];
                for i in 0..m {
                    for j in 0..n {
                        let c = e.nums(from + 48 * (i * (n + 1) + j), 48)?;
                        let (hu, hv) = (tu[i + 1] - tu[i], tv[j + 1] - tv[j]);
                        for x in 0..3 {
                            // Coefficient of s^a t^b at a + 4 b.
                            let rows = [0, 1, 2, 3].map(|b| {
                                let h = k * hv.powi(b as i32);
                                bezier([0, 1, 2, 3].map(|a| c[16 * x + 4 * b + a] * h * hu.powi(a as i32)))
                            });
                            for a in 0..4 {
                                let q = bezier([rows[0][a], rows[1][a], rows[2][a], rows[3][a]]);
                                for (b, y) in q.into_iter().enumerate() {
                                    pw[(3 * i + a) * (3 * n + 1) + 3 * j + b][x] = y;
                                }
                            }
                        }
                    }
                }
                let kn = |t: &[f64]| Knots::from_mults(3, t, &(0..t.len()).map(|i| if i == 0 || i + 1 == t.len() { 4 } else { 3 }).collect::<Vec<_>>());
                let dom = [[tu[0], tu[m]], [tv[0], tv[n]]];
                (Surface::Nurbs(Box::new(NurbsS::new(kn(&tu), kn(&tv), pw, false, 1e-7))), unit_map, Some(dom))
            }
            118 => {
                let (a, mut b) = (self.profile(e.at(0)?)?, self.profile(e.at(1)?)?);
                if e.int(2)? == 1 {
                    b = b.reversed();
                }
                (ruled(&a, &b, e.form)?, Some((false, [[1.0, 0.0], [1.0, 0.0]])), Some([[0.0, 1.0], [0.0, 1.0]]))
            }
            120 => {
                let ax = self.profile(e.at(0)?)?;
                let g = self.profile(e.at(1)?)?;
                let (o, d) = (ax.start(), sub(ax.end(), ax.start()));
                if !matches!(ax.c, Curve::Line { .. }) || !(len(d) > 0.0) {
                    return Err("IGES: axis that is no line".into());
                }
                let (s0, s1) = (e.num(2)?, e.num(3)?);
                // Some systems let a trimmed surface run on past a full turn.
                if !(s1 > s0) {
                    return Err("IGES: wrong angles of revolution".into());
                }
                let s = (g.t1 - g.t0) / (g.own.1 - g.own.0);
                let map = (true, [[1.0, 0.0], [s, g.t0 - s * g.own.0]]);
                let dom = [[s0, s1.min(s0 + TAU)], [g.t0, g.t1]];
                let mut c = trimmed(&g);
                close_basis(&mut c);
                (Surface::Revolution(Box::new(c), o, unit(d)), Some(map), Some(dom))
            }
            122 => {
                let g = self.profile(e.at(0)?)?;
                let to = sub(mul(e.p3(1)?, k), g.start());
                let l = len(to);
                if !(l > 0.0) {
                    return Err("IGES: cylinder without height".into());
                }
                let mut c = trimmed(&g);
                close_basis(&mut c);
                (Surface::Extrusion(Box::new(c), unit(to)), Some((false, [[g.t1 - g.t0, g.t0], [l, 0.0]])), Some([[g.t0, g.t1], [0.0, l]]))
            }
            128 => {
                let (n, m, du, dv) = (e.count(0)?, e.count(1)?, e.count(2)?, e.count(3)?);
                if du == 0 || dv == 0 || du > 25 || dv > 25 || n < du || m < dv {
                    return Err("IGES: wrong spline degree".into());
                }
                let ku = Knots { deg: du, k: e.nums(9, n + du + 2)? };
                let kv = Knots { deg: dv, k: e.nums(11 + n + du, m + dv + 2)? };
                let mut i = 13 + n + du + m + dv;
                let ws = e.nums(i, (n + 1) * (m + 1))?;
                i += ws.len();
                let w0 = ws[0];
                let rational = ws.iter().any(|w| (w - w0).abs() > 1e-14 * w0);
                let wrong = |k: &Knots| k.k.windows(2).any(|w| !(w[1] >= w[0])) || !(k.domain().1 > k.domain().0);
                if wrong(&ku) || wrong(&kv) || ws.iter().any(|w| !(*w > 0.0)) {
                    return Err("IGES: spline with wrong knots or weights".into());
                }
                // The file runs along u first.
                let mut rows = vec![Vec::with_capacity(m + 1); n + 1];
                for j in 0..=m {
                    for (r, row) in rows.iter_mut().enumerate() {
                        let at = j * (n + 1) + r;
                        let (p, w) = (mul(e.p3(i + 3 * at)?, k), if rational { ws[at] } else { 1.0 });
                        row.push([p[0] * w, p[1] * w, p[2] * w, w]);
                    }
                }
                i += 3 * ws.len();
                let (a, b) = (ku.domain(), kv.domain());
                let dom = [[e.num_or(i, a.0)?.max(a.0), e.num_or(i + 1, a.1)?.min(a.1)], [e.num_or(i + 2, b.0)?.max(b.0), e.num_or(i + 3, b.1)?.min(b.1)]];
                let (ku, rows) = crate::convert::clamp(&ku, rows);
                let turn = |r: &[Vec<[f64; 4]>]| -> Vec<Vec<[f64; 4]>> { (0..r[0].len()).map(|j| r.iter().map(|x| x[j]).collect()).collect() };
                let (kv, cols) = crate::convert::clamp(&kv, turn(&rows));
                (Surface::Nurbs(Box::new(NurbsS::new(ku, kv, turn(&cols).concat(), rational, 1e-7))), unit_map, Some(dom))
            }
            140 => {
                let base = self.sheet(e.at(4)?, depth + 1)?;
                let d = e.num(3)? * k;
                // The side is the one the given vector points to at the start of the parameters.
                let [u, v] = base.dom.ok_or("IGES: offset of an unbounded surface")?;
                let n = base.raw.normal(0.5 * (u[0] + u[1]), 0.5 * (v[0] + v[1]));
                let side = dot(n, e.p3(0)?);
                if !(side.abs() > 0.1 * len(n)) {
                    return Err("IGES: offset without a clear side".into());
                }
                (offset::surface(base.raw, d * side.signum())?, base.map, base.dom)
            }
            190 => (Surface::Plane(self.frame(e, 0, 1, 2)?), None, None),
            192 => (Surface::Cyl(self.frame(e, 0, 1, 3)?, len_at(2)?), None, None),
            194 => {
                let ang = e.num(3)?.to_radians();
                let r = e.num(2)? * k;
                if !(ang.abs() > 1e-12 && ang.abs() < PI / 2.0 && r >= 0.0) {
                    return Err("IGES: bad cone".into());
                }
                (Surface::Cone(self.frame(e, 0, 1, 4)?, r, ang), None, None)
            }
            196 => (Surface::Sphere(self.frame(e, 0, 2, 3)?, len_at(1)?), None, None),
            198 => {
                let (a, r1, r2) = (self.frame(e, 0, 1, 4)?, len_at(2)?, len_at(3)?);
                (torus(a, r1, r2), None, None)
            }
            n => return Err(format!("IGES: surface entity {n} unsupported")),
        };
        let raw = match self.place(e, k)? {
            None => raw,
            Some(p) => {
                let s = raw.moved(&Motion { pt: &|q| p.pt(q), dir: &|v| p.dir(v) });
                match s {
                    // The frames stay right-handed: the same surfaces, the normal still outwards.
                    Surface::Plane(a) => Surface::Plane(righted(&a)),
                    Surface::Cyl(a, r) => Surface::Cyl(Ax { y: cross(a.z, a.x), ..a }, r),
                    Surface::Cone(a, r, g) => Surface::Cone(Ax { y: cross(a.z, a.x), ..a }, r, g),
                    Surface::Sphere(a, r) => Surface::Sphere(Ax { y: cross(a.z, a.x), ..a }, r),
                    Surface::Revolution(c, o, d) if e.kind == 198 => Surface::Revolution(Box::new(unmirrored(*c)), o, d),
                    Surface::Torus(a, r, q) => Surface::Torus(Ax { y: cross(a.z, a.x), ..a }, r, q),
                    Surface::Extrusion(c, d) => Surface::Extrusion(Box::new(unmirrored(*c)), d),
                    // Turned the other way about the mirrored axis; the angle runs back.
                    Surface::Revolution(c, o, a) => {
                        let mirror = dot(cross(p.r[0], p.r[1]), p.r[2]) < 0.0;
                        Surface::Revolution(Box::new(unmirrored(*c)), o, if mirror { mul(a, -1.0) } else { a })
                    }
                    s => s,
                }
            }
        };
        // The file's u runs along the profile, ours round the axis.
        let turned = e.kind == 120;
        let (surf, opposite) = crate::gcanon::elementary(&raw, 1e-8).unwrap_or_else(|| (raw.clone(), false));
        Ok(Sheet { raw, surf, same: opposite == turned, map, dom })
    }

    /// The curve in space that a curve in the parameters of a surface stands for.
    pub fn lifted(&self, s: &Sheet, id: u32) -> R<Vec<Piece>> {
        let (swap, m) = s.map.ok_or("IGES: boundary only in the parameters of a surface without any")?;
        let at = |p: P3| {
            let q = if swap { [p[1], p[0]] } else { [p[0], p[1]] };
            [q[0] * m[0][0] + m[0][1], q[1] * m[1][0] + m[1][1]]
        };
        let mut out = Vec::new();
        for p in self.curve(id, 1.0, 0)? {
            let f = |t: f64| { let q = at(p.c.at(t)); s.raw.at(q[0], q[1]) };
            let df = |t: f64| {
                let (q, d) = p.c.d1(t);
                let (q, d) = (at(q), if swap { [d[1], d[0]] } else { [d[0], d[1]] });
                let (_, su, sv) = s.raw.d1(q[0], q[1]);
                add(mul(su, d[0] * m[0][0]), mul(sv, d[1] * m[1][0]))
            };
            let size: f64 = (0..16).map(|i| dist(f(p.t0 + (p.t1 - p.t0) * i as f64 / 16.0), f(p.t0 + (p.t1 - p.t0) * (i + 1) as f64 / 16.0))).sum();
            if size < 1e-9 {
                // Along a pole.
                continue;
            }
            let mut ks = vec![p.t0];
            if let Curve::Nurbs(n) = &p.c {
                ks.extend(n.kn.distinct().0.into_iter().filter(|x| *x > p.t0 && *x < p.t1));
            }
            ks.push(p.t1);
            let n = offset::fit(&f, &df, &ks, 1e-9 * size.max(1e-3)).map_err(|_| "IGES: boundary curve does not converge")?;
            out.push(plain(Piece::new(Curve::Nurbs(Box::new(n)), p.t0, p.t1)));
        }
        Ok(out)
    }
}

fn unmirrored(c: Curve) -> Curve {
    match c {
        Curve::Circle { ax, r } => Curve::Circle { ax: righted(&ax), r },
        Curve::Ellipse { ax, a, b } => Curve::Ellipse { ax: righted(&ax), a, b },
        c => c,
    }
}

/// The poles of a cubic given by its powers on [0, 1].
fn bezier(c: [f64; 4]) -> [f64; 4] {
    [c[0], c[0] + c[1] / 3.0, c[0] + (2.0 * c[1] + c[2]) / 3.0, c[0] + c[1] + c[2] + c[3]]
}

/// A line as a spline over its stretch: what is swept or turned from it is then seen at its size.
fn trimmed(p: &Piece) -> Curve {
    match &p.c {
        Curve::Line { .. } => Curve::Nurbs(Box::new(Nurbs::new(1, &[p.start(), p.end()], None, &[p.t0, p.t1], &[2, 2]))),
        c => c.clone(),
    }
}

/// A spline that is a line or an arc in truth, as such.
pub(super) fn plain(p: Piece) -> Piece {
    if !matches!(p.c, Curve::Nurbs(_)) {
        return p;
    }
    let n = 24;
    let q: Vec<P3> = (0..=n).map(|i| p.c.at(p.t0 + (p.t1 - p.t0) * i as f64 / n as f64)).collect();
    let l: f64 = q.windows(2).map(|w| dist(w[0], w[1])).sum();
    let eps = 1e-9 * l;
    if !(l > 1e-6) {
        return p;
    }
    let chord = dist(q[0], q[n]);
    if chord > 0.5 * l {
        let d = mul(sub(q[n], q[0]), 1.0 / chord);
        let along: Vec<f64> = q.iter().map(|x| dot(sub(*x, q[0]), d)).collect();
        if along.windows(2).all(|w| w[1] > w[0]) && q.iter().zip(&along).all(|(x, &t)| dist(*x, madd(q[0], d, t)) <= eps) {
            return Piece { c: Curve::Line { p: q[0], d }, t0: 0.0, t1: chord, own: p.own };
        }
    }
    // The circle through three of the points.
    let (a, b) = (sub(q[n / 3], q[0]), sub(q[2 * n / 3], q[0]));
    let z = cross(a, b);
    let zz = dot(z, z);
    if !(zz.sqrt() > 1e-9 * l * l) {
        return p;
    }
    let o = add(q[0], mul(add(mul(cross(z, a), dot(b, b)), mul(cross(b, z), dot(a, a))), 0.5 / zz));
    let r = dist(o, q[0]);
    let x = unit(sub(q[0], o));
    let z = unit(z);
    let ax = Ax { o, z, x, y: cross(z, x) };
    if r > 1e3 * l || q.iter().any(|w| { let v = ax.local(*w); (v[0].hypot(v[1]) - r).abs() > eps || v[2].abs() > eps }) {
        return p;
    }
    let mut t = 0.0;
    for w in q.windows(2) {
        let (u, v) = (ax.local(w[0]), ax.local(w[1]));
        let s = (u[0] * v[1] - u[1] * v[0]).atan2(u[0] * v[0] + u[1] * v[1]);
        if !(s > 0.0) {
            return p;
        }
        t += s;
    }
    let closed = dist(q[0], q[n]) <= eps;
    if t > TAU + 1e-9 || (t - TAU).abs() < 1e-9 && !closed {
        return p;
    }
    Piece { c: Curve::Circle { ax, r }, t0: 0.0, t1: if closed { TAU } else { t }, own: p.own }
}

/// Entity 104: A x^2 + B x y + C y^2 + D x + E y + F = 0 in the plane z = T, from a start to an end.
fn conic(e: &Entity, k: f64) -> R<Piece> {
    let a = e.nums(0, 11)?;
    let (qa, qb, qc, qd, qe, qf, zt) = (a[0], 0.5 * a[1], a[2], a[3], a[4], a[5], a[6]);
    let (p0, p1) = ([a[7] * k, a[8] * k, zt * k], [a[9] * k, a[10] * k, zt * k]);
    // Principal axes.
    let phi = 0.5 * (2.0 * qb).atan2(qa - qc);
    let (s, c) = phi.sin_cos();
    let (mut l1, mut l2) = (qa * c * c + 2.0 * qb * s * c + qc * s * s, qa * s * s - 2.0 * qb * s * c + qc * c * c);
    let (mut x, mut y) = ([c, s], [-s, c]);
    let size = l1.abs().max(l2.abs());
    if !(size > 0.0) {
        return Err("IGES: conic that is none".into());
    }
    let frame = |o: P2, x: P2| Ax { o: [o[0] * k, o[1] * k, zt * k], z: [0.0, 0.0, 1.0], x: [x[0], x[1], 0.0], y: [-x[1], x[0], 0.0] };
    let bad = || "IGES: conic with imaginary axes".to_string();
    let off = |c: &Curve, p: P3, t: f64| dist(c.at(t), p) > 1e-4 * k.max(1.0) + 1e-6 * len(p);
    if l1.abs().min(l2.abs()) < 1e-10 * size {
        // Parabola: x along the axis, l2 y^2 + d x + e y + f = 0.
        if l2.abs() < l1.abs() {
            (l1, l2) = (l2, l1);
            (x, y) = (y, [-x[0], -x[1]]);
        }
        let _ = l1;
        let (d, e1) = (qd * x[0] + qe * x[1], qd * y[0] + qe * y[1]);
        if !(d.abs() > 0.0) {
            return Err(bad());
        }
        let v = -0.5 * e1 / l2;
        let u = -(qf + l2 * v * v + e1 * v) / d;
        let f = -0.25 * d / l2;
        let o = [u * x[0] + v * y[0], u * x[1] + v * y[1]];
        let ax = frame(o, if f < 0.0 { [-x[0], -x[1]] } else { x });
        let f = f.abs() * k;
        let (t0, t1) = (crate::convert::parabola_at(&ax, f, p0), crate::convert::parabola_at(&ax, f, p1));
        return arc(crate::convert::parabola(&ax, f, t0.min(t1), t0.max(t1)), t0, t1, p0, p1, &off);
    }
    // Centre, and the value there.
    let det = qa * qc - qb * qb;
    let o = [(qb * qe - qc * qd) / (2.0 * det), (qb * qd - qa * qe) / (2.0 * det)];
    let v = -(qf + 0.5 * (qd * o[0] + qe * o[1]));
    let (r1, r2) = (v / l1, v / l2);
    if r1 > 0.0 && r2 > 0.0 {
        let (mut ra, mut rb) = (r1.sqrt() * k, r2.sqrt() * k);
        if ra < rb {
            (ra, rb) = (rb, ra);
            x = y;
        }
        let c = if ra - rb < 1e-12 * ra { Curve::Circle { ax: frame(o, x), r: ra } } else { Curve::Ellipse { ax: frame(o, x), a: ra, b: rb } };
        let t0 = c.project(p0, None);
        let by = (c.project(p1, None) - t0).rem_euclid(TAU);
        let t1 = t0 + if by < 1e-9 || TAU - by < 1e-9 { TAU } else { by };
        if off(&c, p0, t0) || off(&c, p1, t1) {
            return Err("IGES: conic arc whose ends lie off it".into());
        }
        return Ok(Piece::new(c, t0, t1));
    }
    if r1 <= 0.0 && r2 <= 0.0 {
        return Err(bad());
    }
    let (ra, rb) = if r1 > 0.0 { (r1.sqrt() * k, (-r2).sqrt() * k) } else { (r2.sqrt() * k, (-r1).sqrt() * k) };
    if r1 <= 0.0 {
        x = y;
    }
    let side = (p0[0] - o[0] * k) * x[0] + (p0[1] - o[1] * k) * x[1];
    let ax = frame(o, if side < 0.0 { [-x[0], -x[1]] } else { x });
    let (t0, t1) = (crate::convert::hyperbola_at(&ax, rb, p0), crate::convert::hyperbola_at(&ax, rb, p1));
    arc(crate::convert::hyperbola(&ax, ra, rb, t0.min(t1), t0.max(t1)), t0, t1, p0, p1, &off)
}

/// The whole of a conic arc made between two parameters, from the point at t0 to that at t1.
fn arc(c: Curve, t0: f64, t1: f64, p0: P3, p1: P3, off: &dyn Fn(&Curve, P3, f64) -> bool) -> R<Piece> {
    let c = if t0 < t1 { c } else { crate::convert::reversed(&c) };
    let (a, b) = c.domain();
    if !(b > a) || off(&c, p0, a) || off(&c, p1, b) {
        return Err("IGES: conic arc whose ends lie off it".into());
    }
    Ok(Piece::new(c, a, b))
}

/// The straight lines between two curves: a spline surface linear in v.
fn ruled(a: &Piece, b: &Piece, form: i32) -> R<Surface> {
    // Lines and arcs run evenly: equal lengths are equal parameters there, and arcs of the same
    // angle have the same spline form. Other pairs only where the file means equal parameters.
    let even = |p: &Piece| match &p.c {
        Curve::Line { .. } => Some(0.0),
        Curve::Circle { .. } => Some(p.t1 - p.t0),
        _ => None,
    };
    let no = || Err("IGES: ruled surface between these curves unsupported".to_string());
    match (even(a), even(b)) {
        (Some(x), Some(y)) if (x - y).abs() < 1e-9 => {}
        (None, None) if form == 1 => {}
        _ => return no(),
    }
    let net = |p: &Piece| -> Option<(Knots, Vec<[f64; 4]>)> {
        match &p.c {
            Curve::Line { .. } => {
                let q = |x: P3| [x[0], x[1], x[2], 1.0];
                Some((Knots { deg: 1, k: vec![0.0, 0.0, 1.0, 1.0] }, vec![q(p.start()), q(p.end())]))
            }
            Curve::Circle { ax, r } => {
                let n = ((p.t1 - p.t0) / (PI / 2.0) - 1e-9).ceil().max(1.0) as usize;
                let h = (p.t1 - p.t0) / n as f64;
                let w = (0.5 * h).cos();
                let at = |t: f64, r: f64| add(ax.o, add(mul(ax.x, r * t.cos()), mul(ax.y, r * t.sin())));
                let mut pw = Vec::new();
                for i in 0..=2 * n {
                    let t = p.t0 + 0.5 * h * i as f64;
                    let (q, w) = if i % 2 == 0 { (at(t, *r), 1.0) } else { (at(t, r / w), w) };
                    pw.push([q[0] * w, q[1] * w, q[2] * w, w]);
                }
                let ks: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
                let ms: Vec<usize> = (0..=n).map(|i| if i == 0 || i == n { 3 } else { 2 }).collect();
                Some((Knots::from_mults(2, &ks, &ms), pw))
            }
            Curve::Nurbs(n) => {
                let (s, e) = n.kn.domain();
                let whole = (p.t0 - s).abs() < 1e-9 * (e - s) && (p.t1 - e).abs() < 1e-9 * (e - s);
                whole.then(|| (Knots { deg: n.kn.deg, k: n.kn.k.iter().map(|x| (x - s) / (e - s)).collect() }, n.pw.clone()))
            }
            _ => None,
        }
    };
    let (Some((ka, pa)), Some((kb, pb))) = (net(a), net(b)) else { return no() };
    if ka.deg != kb.deg || ka.k.len() != kb.k.len() || ka.k.iter().zip(&kb.k).any(|(x, y)| (x - y).abs() > 1e-9) {
        return no();
    }
    let rational = pa.iter().chain(&pb).any(|q| (q[3] - 1.0).abs() > 1e-14);
    let pw = pa.iter().zip(&pb).flat_map(|(x, y)| [*x, *y]).collect();
    Ok(Surface::Nurbs(Box::new(NurbsS::new(ka, Knots { deg: 1, k: vec![0.0, 0.0, 1.0, 1.0] }, pw, rational, 1e-7))))
}
