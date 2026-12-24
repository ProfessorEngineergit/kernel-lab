//! Clearance of a shell's walls: every point of the inner side keeps the distance t from every
//! face it was moved from. Where the offset folds over itself, or two parts of it meet, some
//! point of it comes nearer to a wall that is not its own. Sampled both ways (inner points
//! against outer faces and outer points against inner faces), so a small feature on either side
//! is met by its own samples.

use crate::gbrep::*;
use crate::geom::*;
use crate::gshell::sdist;
use crate::gshell_free::free;

pub(crate) type Bx = [P3; 2];

fn grow(b: &mut Bx, p: P3) {
    for k in 0..3 {
        b[0][k] = b[0][k].min(p[k]);
        b[1][k] = b[1][k].max(p[k]);
    }
}

/// Whether the gap between two boxes (or a box and a point) reaches d along some axis.
pub(crate) fn apart(a: &Bx, b: &Bx, d: f64) -> bool {
    (0..3).any(|k| a[0][k] - b[1][k] >= d || b[0][k] - a[1][k] >= d)
}

/// A face with its parameter polygons, boxes of it and of each of its edges, and (made when first
/// asked for) points inside it.
pub(crate) struct Side<'a> {
    pub id: usize,
    f: &'a GFace,
    polys: Vec<Poly<'a>>,
    inner: std::cell::OnceCell<Vec<P3>>,
    /// Points all over a free-form face, and how far from the nearest of them it goes.
    net: std::cell::OnceCell<(Vec<(P2, P3)>, f64)>,
    pub bx: Bx,
    pub ebx: Vec<Bx>,
}

/// Points along an edge and their box.
pub(crate) struct Rail {
    pub pts: Vec<P3>,
    pub bx: Bx,
}

const GRID: usize = 8;

fn cross2(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

/// A parameter polygon of a wire with its chords that stand for arcs: start, chord and second
/// difference there, and one over their determinant.
pub(crate) struct Poly<'a> {
    pts: &'a [P2],
    lo: P2,
    hi: P2,
    /// Its chords, and the arcs, by the bands of the second parameter they reach into.
    bands: Vec<(Vec<(P2, P2)>, Vec<(P2, P2, P2, f64)>)>,
}

impl Poly<'_> {
    fn band(&self, v: f64) -> usize {
        let n = self.bands.len();
        ((v - self.lo[1]) / (self.hi[1] - self.lo[1]) * n as f64).clamp(0.0, n as f64 - 1.0) as usize
    }
}

fn poly<'a>(g: &GBrep, w: &[(usize, bool)], pts: &'a [P2], dev: f64) -> Poly<'a> {
    let n = pts.len();
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for q in pts {
        for k in 0..2 {
            lo[k] = lo[k].min(q[k]);
            hi[k] = hi[k].max(q[k]);
        }
    }
    let second = |k: usize| {
        let (p, m, x) = (pts[(k + n - 1) % n], pts[k], pts[(k + 1) % n]);
        [p[0] - 2.0 * m[0] + x[0], p[1] - 2.0 * m[1] + x[1]]
    };
    let mut arcs = Vec::new();
    let mut start = 0;
    for &(e, _) in w {
        let Some(c) = &g.edges[e].curve else {
            // A pole, straight in the parameters.
            start += if g.edges[e].pcs.is_empty() { 0 } else { 4 };
            continue;
        };
        // As many chords as wire_polys gives the edge; those of a line stand for themselves.
        let line = matches!(c, Curve::Line { .. });
        let m = crate::gshell::chords(&g.edges[e], c, dev);
        for k in start..if line { start } else { start + m } {
            let (a, b) = (pts[k], pts[(k + 1) % n]);
            let d = [b[0] - a[0], b[1] - a[1]];
            for i in [k, k + 1] {
                if i == start || i == start + m {
                    continue;
                }
                let c = second(i);
                let det = cross2(d, c);
                if det.abs() > 1e-9 * (d[0] * d[0] + d[1] * d[1]) {
                    arcs.push((a, d, c, 1.0 / det));
                }
            }
        }
        start += m;
    }
    let m = if hi[1] > lo[1] { (n / 8).clamp(1, 128) } else { 1 };
    let mut p = Poly { pts, lo, hi, bands: vec![Default::default(); m] };
    for k in 0..n {
        let (a, b) = (pts[(k + n - 1) % n], pts[k]);
        for i in p.band(a[1].min(b[1]))..=p.band(a[1].max(b[1])) {
            p.bands[i].0.push((a, b));
        }
    }
    for x in arcs {
        // (The heights at which `inside` may find a point beside it.)
        let (a, d, c) = (x.0[1], x.1[1], x.2[1]);
        let (l, h) = (a + (-0.1 * d).min(1.1 * d) - 0.26 * c.abs(), a + (-0.1 * d).max(1.1 * d) + 0.26 * c.abs());
        for i in p.band(l)..=p.band(h) {
            p.bands[i].1.push(x);
        }
    }
    p
}

/// Whether q lies inside the polygons (even-odd), and whether that is sure: the arc a chord stands
/// for may run on the other side of q.
fn inside(polys: &[Poly], uper: Option<f64>, vper: Option<f64>, q: P2) -> (bool, bool) {
    let shifts = |per: Option<f64>, x: f64, x0: f64| -> [Option<f64>; 3] {
        match per {
            Some(t) => {
                let b = x + t * ((x0 - x) / t).round();
                [Some(b), Some(b - t), Some(b + t)]
            }
            None => [Some(x), None, None],
        }
    };
    let (mut odd, mut sure) = (false, true);
    for poly in polys {
        let Some(first) = poly.pts.first() else { continue };
        let pad = [0.1 * (poly.hi[0] - poly.lo[0]), 0.1 * (poly.hi[1] - poly.lo[1])];
        // A polygon may cover more than one side of its first point's period: try those near.
        let mut hit = false;
        for u in shifts(uper, q[0], first[0]).into_iter().flatten() {
            for v in shifts(vper, q[1], first[1]).into_iter().flatten() {
                if u < poly.lo[0] - pad[0] || u > poly.hi[0] + pad[0] || v < poly.lo[1] - pad[1] || v > poly.hi[1] + pad[1] {
                    continue;
                }
                let mut c = false;
                let band = &poly.bands[poly.band(v)];
                for &(a, b) in &band.0 {
                    if (a[1] > v) != (b[1] > v) && a[0] + (v - a[1]) * (b[0] - a[0]) / (b[1] - a[1]) > u {
                        c = !c;
                    }
                }
                hit |= c;
                // The arc strays from its chord along the second difference, by an eighth of it.
                sure &= !band.1.iter().any(|&(a, d, c2, inv)| {
                    let w = [u - a[0], v - a[1]];
                    (cross2(d, w) * inv).abs() <= 0.25 && (-0.1..=1.1).contains(&(cross2(w, c2) * inv))
                });
            }
        }
        odd ^= hit;
    }
    (odd, sure)
}

/// Whether the surface point at uv lies in the face: by its polygons, near a curved edge by the
/// side of the edge it lies on.
fn holds(g: &GBrep, f: &GFace, polys: &[Poly], ebx: &[Bx], uper: Option<f64>, vper: Option<f64>, uv: P2) -> bool {
    let (by_polygon, sure) = inside(polys, uper, vper, uv);
    if sure {
        return by_polygon;
    }
    let foot = f.surf.at(uv[0], uv[1]);
    let mut best = (f64::INFINITY, None);
    for (k, &(e, fw)) in f.wires.iter().flatten().enumerate() {
        let ed = &g.edges[e];
        let Some(c) = &ed.curve else { continue };
        if ebx.get(k).is_some_and(|b| (0..3).map(|k| (b[0][k] - foot[k]).max(foot[k] - b[1][k]).max(0.0).powi(2)).sum::<f64>().sqrt() > best.0) {
            continue;
        }
        let (x, t) = nearest(ed, c, foot);
        if x < best.0 {
            let (q, tan) = c.d1(t);
            let tan = if fw == (ed.t1 >= ed.t0) { tan } else { mul(tan, -1.0) };
            // At a corner, and along a seam, the edge's side does not tell.
            let eps = 1e-6 * (ed.t1 - ed.t0).abs();
            let inner = (t - ed.t0).abs() > eps && (t - ed.t1).abs() > eps || ed.v0 == ed.v1;
            let seam = f.wires.iter().flatten().filter(|u| u.0 == e).count() > 1;
            best = (x, (inner && !seam).then(|| dot(cross(f.surf.normal(uv[0], uv[1]), tan), sub(foot, q)) >= 0.0));
        }
    }
    best.1.unwrap_or(by_polygon)
}

/// Distance from q to an edge and the parameter there.
pub(crate) fn nearest(ed: &GEdge, c: &Curve, q: P3) -> (f64, f64) {
    let (lo, hi) = (ed.t0.min(ed.t1), ed.t0.max(ed.t1));
    // On a line or circle the foot or an end is nearest; elsewhere samples find the branch.
    let n = if matches!(c, Curve::Line { .. } | Curve::Circle { .. }) { 1 } else { 16 };
    let mut b = (f64::INFINITY, lo);
    for k in 0..=n {
        let t = lo + (hi - lo) * k as f64 / n as f64;
        let x = dist(c.at(t), q);
        if x < b.0 {
            b = (x, t);
        }
    }
    let t = c.project(q, Some(if n == 1 { 0.5 * (lo + hi) } else { b.1 })).clamp(lo, hi);
    let x = dist(c.at(t), q);
    if x < b.0 { (x, t) } else { b }
}

fn widen(b: &mut Bx, m: f64) {
    for k in 0..3 {
        b[0][k] -= m;
        b[1][k] += m;
    }
}

const EMPTY: Bx = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];

/// The edges of all faces but `skip`, each once.
pub(crate) fn rails(g: &GBrep, skip: &[usize]) -> Vec<Option<Rail>> {
    let mut out: Vec<Option<Rail>> = g.edges.iter().map(|_| None).collect();
    for (_, f) in g.faces.iter().enumerate().filter(|(fi, _)| !skip.contains(fi)) {
        for &(e, _) in f.wires.iter().flatten() {
            let ed = &g.edges[e];
            let (None, Some(c)) = (&out[e], &ed.curve) else { continue };
            let line = matches!(c, Curve::Line { .. });
            let n = if line { 4 } else { 12 };
            let pts: Vec<P3> = (0..=n).map(|k| c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / n as f64)).collect();
            let mut bx = EMPTY;
            pts.iter().for_each(|&p| grow(&mut bx, p));
            if !line {
                let m = 0.1 * dist(bx[0], bx[1]);
                widen(&mut bx, m);
            }
            out[e] = Some(Rail { pts, bx });
        }
    }
    out
}

pub(crate) fn sides<'a>(g: &'a GBrep, polys: &'a [Vec<Vec<P2>>], rails: &[Option<Rail>], skip: &[usize], dev: f64) -> Vec<Side<'a>> {
    let mut out = Vec::new();
    for (fi, f) in g.faces.iter().enumerate() {
        if skip.contains(&fi) {
            continue;
        }
        let ebx: Vec<Bx> = f.wires.iter().flatten().map(|&(e, _)| rails[e].as_ref().map_or(EMPTY, |r| r.bx)).collect();
        let mut bx = EMPTY;
        for b in ebx.iter().filter(|b| b[0][0] <= b[1][0]) {
            grow(&mut bx, b[0]);
            grow(&mut bx, b[1]);
        }
        if !matches!(f.surf, Surface::Plane(_)) {
            // A curved face bulges out of its boundary's box, and between samples a little more.
            let (lo, hi) = extent(&polys[fi]);
            for i in 0..=4 {
                for j in 0..=4 {
                    let at = |i: usize, k: usize| lo[k] + (hi[k] - lo[k]) * i as f64 / 4.0;
                    grow(&mut bx, f.surf.at(at(i, 0), at(j, 1)));
                }
            }
            let m = 0.15 * dist(bx[0], bx[1]);
            widen(&mut bx, m);
        }
        out.push(Side { id: fi, f, polys: polys[fi].iter().zip(&f.wires).map(|(p, w)| poly(g, w, p, dev)).collect(), inner: std::cell::OnceCell::new(), net: std::cell::OnceCell::new(), bx, ebx });
    }
    out
}

fn extent(polys: &[Vec<P2>]) -> (P2, P2) {
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for q in polys.iter().flatten() {
        for k in 0..2 {
            lo[k] = lo[k].min(q[k]);
            hi[k] = hi[k].max(q[k]);
        }
    }
    (lo, hi)
}

/// Whether the surface point at uv lies in the face.
pub(crate) fn has(g: &GBrep, s: &Side, uv: P2) -> bool {
    holds(g, s.f, &s.polys, &s.ebx, s.f.surf.uperiod(), s.f.surf.vperiod(), uv)
}

/// Points of the face on a grid of its parameters.
fn grid(g: &GBrep, f: &GFace, polys: &[Poly]) -> Vec<P3> {
    let lo = polys.iter().fold([f64::INFINITY; 2], |m, p| [m[0].min(p.lo[0]), m[1].min(p.lo[1])]);
    let hi = polys.iter().fold([f64::NEG_INFINITY; 2], |m, p| [m[0].max(p.hi[0]), m[1].max(p.hi[1])]);
    let at = |i: usize, k: usize| lo[k] + (hi[k] - lo[k]) * (i as f64 + 0.5) / GRID as f64;
    let mut out = Vec::new();
    for i in 0..GRID {
        for j in 0..GRID {
            let q = [at(i, 0), at(j, 1)];
            if holds(g, f, polys, &[], None, None, q) {
                out.push(f.surf.at(q[0], q[1]));
            }
        }
    }
    out
}

const NET: usize = 20;

fn net(s: &Side) -> (Vec<(P2, P3)>, f64) {
    let lo = s.polys.iter().fold([f64::INFINITY; 2], |m, p| [m[0].min(p.lo[0]), m[1].min(p.lo[1])]);
    let hi = s.polys.iter().fold([f64::NEG_INFINITY; 2], |m, p| [m[0].max(p.hi[0]), m[1].max(p.hi[1])]);
    let mut out = Vec::with_capacity((NET + 1) * (NET + 1));
    for i in 0..=NET {
        for j in 0..=NET {
            let q = [lo[0] + (hi[0] - lo[0]) * i as f64 / NET as f64, lo[1] + (hi[1] - lo[1]) * j as f64 / NET as f64];
            out.push((q, s.f.surf.at(q[0], q[1])));
        }
    }
    // The longest step to a neighbour: twice what is needed where the points are evenly spread.
    let mut far: f64 = 0.0;
    for i in 0..=NET {
        for j in 0..=NET {
            let p = out[i * (NET + 1) + j].1;
            if i < NET {
                far = far.max(dist(p, out[(i + 1) * (NET + 1) + j].1));
            }
            if j < NET {
                far = far.max(dist(p, out[i * (NET + 1) + j + 1].1));
            }
        }
    }
    (out, 1.5 * far)
}

/// No point of the box comes nearer than d to the surface (its distance changes by at most the
/// way gone from the middle of the box; for a plane, along the box's sides).
fn beyond(s: &Surface, b: &Bx, d: f64) -> bool {
    if free(s) {
        return false;
    }
    let mid = mul(add(b[0], b[1]), 0.5);
    let half = mul(sub(b[1], b[0]), 0.5);
    let reach = match s {
        Surface::Plane(a) => {
            let n = unit(cross(a.x, a.y));
            (0..3).map(|k| (n[k] * half[k]).abs()).sum()
        }
        _ => len(half),
    };
    sdist(s, mid).is_some_and(|x| x.abs() - reach >= d)
}

/// The point p lies nearer than d to the face.
fn nearer(g: &GBrep, s: &Side, p: P3, d: f64) -> bool {
    let mut hint = None;
    if free(&s.f.surf) {
        let (pts, far) = s.net.get_or_init(|| net(s));
        let (x, uv) = pts.iter().map(|q| (dist(q.1, p), q.0)).fold((f64::INFINITY, [0.0; 2]), |m, x| if x.0 < m.0 { x } else { m });
        if x - far >= d {
            return false;
        }
        hint = Some(uv);
    } else if sdist(&s.f.surf, p).is_some_and(|x| x.abs() >= d) {
        return false;
    }
    let uv = s.f.surf.invert(p, hint);
    if dist(s.f.surf.at(uv[0], uv[1]), p) >= d {
        return false;
    }
    let near = |(k, &(e, _)): (usize, &(usize, bool))| {
        let ed = &g.edges[e];
        !apart(&s.ebx[k], &[p, p], d) && ed.curve.as_ref().is_some_and(|c| nearest(ed, c, p).0 < d)
    };
    s.f.wires.iter().flatten().enumerate().any(near) || holds(g, s.f, &s.polys, &s.ebx, s.f.surf.uperiod(), s.f.surf.vperiod(), uv)
}

/// Where the two sides come together by design: the inner side's faces that reach the outer side
/// (ribbons along the edges of an opening), and the points where a wall joins them.
pub(crate) struct Meet<'a> {
    pub faces: std::ops::Range<usize>,
    pub at: &'a [P3],
}

/// Whether the inner side ig keeps the distance t from the outer one g; the faces `open` (and
/// their images, of the same numbers) take no part, nor do the inner side's faces before `from`. `margin` is what the models' own tolerances
/// allow; `dev` is how far the polygons' chords stray from their edges.
pub(crate) fn keeps_distance(g: &GBrep, gp: &[Vec<Vec<P2>>], ig: &GBrep, ip: &[Vec<Vec<P2>>], open: &[usize], from: usize, t: f64, margin: f64, dev: f64, meet: &Meet) -> bool {
    let d = t - margin;
    let inner: Vec<usize> = open.iter().copied().chain(0..from).chain(meet.faces.clone()).collect();
    let (ra, rb) = (rails(g, open), rails(ig, &inner));
    let (a, b) = (sides(g, gp, &ra, open, dev), sides(ig, ip, &rb, &inner, dev));
    let one_way = |ga: &GBrep, a: &[Side], gb: &GBrep, b: &[Side], rb: &[Option<Rail>]| -> bool {
        for t in a {
            let plane = match &t.f.surf {
                Surface::Plane(a) => Some((a.o, unit(cross(a.x, a.y)))),
                _ => None,
            };
            let far = |bx: &Bx| apart(&t.bx, bx, d) || beyond(&t.f.surf, bx, d);
            let near = |p: &P3| {
                let p = *p;
                if meet.at.iter().any(|&q| dist(p, q) < 1.5 * d) {
                    return false;
                }
                if plane.is_some_and(|(o, n)| dot(sub(p, o), n).abs() >= d) || apart(&t.bx, &[p, p], d) || !nearer(ga, t, p, d) {
                    return false;
                }
                if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                    eprintln!("clearance: {p:?} nearer than {d} to {:?}", t.f.surf);
                }
                true
            };
            if rb.iter().flatten().any(|r| !far(&r.bx) && r.pts.iter().any(near)) {
                return false;
            }
            for s in b {
                // Two flat faces come nearest at a boundary point of one of them. A moved plane,
                // cylinder or sphere is everywhere at the distance t from the face it was; other
                // surfaces may curl back to within t of themselves.
                let own = s.id == t.id && matches!(s.f.surf, Surface::Plane(_) | Surface::Cyl(..) | Surface::Sphere(..));
                if own || plane.is_some() && matches!(s.f.surf, Surface::Plane(_)) || far(&s.bx) {
                    continue;
                }
                if s.inner.get_or_init(|| grid(gb, s.f, &s.polys)).iter().any(near) {
                    return false;
                }
            }
        }
        true
    };
    one_way(g, &a, ig, &b, &rb) && one_way(ig, &b, g, &a, &ra)
}
