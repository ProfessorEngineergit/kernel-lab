//! A boolean of solids with elementary faces in which contact is the ordinary case: corners on
//! edges and faces, edges along edges, faces on faces, as parts with round dimensions have them.
//!
//! 1. The solids share their vertices: corners in the same place are one, a corner of one solid on
//!    an edge or in a face of the other belongs to that too, and so does every point in which an
//!    edge meets an edge or a face.
//! 2. Edges are cut at these vertices. Two pieces in the same place are one; a piece in a face of
//!    the other solid is a cut of that face.
//! 3. Where the surfaces of two faces meet, the curve is cut at the vertices that lie on both
//!    faces. A part inside both faces is a new edge, unless a piece already runs there.
//! 4. Each side of each piece on each face is inside or outside the other solid, or lies on a
//!    face of it: next to the other solid's boundary by the angles there, elsewhere by a ray. The
//!    operation keeps or drops the side, and the kept sides chain into faces.
//!
//! Places are the same within `eps`. Between that and `grey()` times it nothing is decided: refused.

use super::*;
use crate::gxsect::{box_of_edge, box_of_face, surfaces_meet, FaceDomain, Meet, RayClass};
use std::f64::consts::TAU;

const WIDE: f64 = 30.0;

thread_local! {
    static GREY: std::cell::Cell<f64> = const { std::cell::Cell::new(WIDE) };
}

thread_local! {
    /// What an attempt that stopped at two things nearly in one place would have had to take for one place.
    static WANTED: std::cell::Cell<f64> = const { std::cell::Cell::new(0.0) };
    /// What is taken for one place at the least, where an earlier attempt told.
    static LEAST: std::cell::Cell<f64> = const { std::cell::Cell::new(0.0) };
}

/// A refusal of two things this far from each other.
fn nearly<T>(d: f64, what: &str) -> R<T> {
    WANTED.with(|x| x.set(d));
    Err(format!("overlay: {what}"))
}

fn grey() -> f64 {
    GREY.with(|x| x.get())
}

/// Places along a part, the middle first.
const PLACES: [f64; 6] = [0.5, 0.37, 0.71, 0.19, 0.86, 0.6];

fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_OVERLAY").is_none())
}

type Bx = (P3, P3);

fn meets(a: &Bx, b: &Bx, d: f64) -> bool {
    (0..3).all(|k| a.0[k] <= b.1[k] + d && b.0[k] <= a.1[k] + d)
}

/// What of the other solid lies along a piece.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Along {
    Nothing,
    Face(usize),
    /// A piece of one of its edges.
    Piece(usize),
}

#[derive(Clone, Debug)]
struct Piece {
    e: usize,
    t0: f64,
    t1: f64,
    v0: usize,
    v1: usize,
    along: Along,
    /// Inside the other solid (where nothing of its boundary lies along the piece).
    inside: Option<bool>,
}

/// A new edge where two faces meet.
struct Section {
    fa: usize,
    fb: usize,
    curve: Curve,
    t0: f64,
    t1: f64,
    v0: usize,
    v1: usize,
    /// Parameter curves on the faces where they are known.
    pc: Option<(PCurve, PCurve)>,
    tol: f64,
}

struct Vx {
    p: P3,
    tol: f64,
    /// On the boundary of both solids.
    both: bool,
    /// How far the faces it is on miss it, where that is more than what is told apart: it is on an
    /// edge two faces of a solid run past each other at, as a round drawn a little off its walls does.
    off: f64,
}

struct Overlay<'a> {
    g: [&'a GBrep; 2],
    scale: f64,
    eps: f64,
    v: Vec<Vx>,
    grid: FxMap<[i64; 3], Vec<usize>>,
    /// The shared vertex of each solid's vertices.
    own: [Vec<usize>; 2],
    ebox: [Vec<Option<Bx>>; 2],
    fbox: [Vec<Bx>; 2],
    /// Faces using each edge, with the use's direction.
    ef: [Vec<Vec<(usize, bool)>>; 2],
    /// Vertices along each edge, by parameter.
    cuts: [Vec<Vec<(f64, usize)>>; 2],
    /// Vertices inside each face.
    inner: [Vec<Vec<usize>>; 2],
    doms: [Vec<std::cell::OnceCell<Option<FaceDomain<'a>>>>; 2],
    /// The torus or sphere of which a spline face is a part.
    arcs: [Vec<Option<Surface>>; 2],
    /// Where a solid touches itself along pieces: the first piece there for each piece, and the
    /// edges that lie there by that piece.
    first: [Vec<usize>; 2],
    round: [FxMap<usize, Vec<usize>>; 2],
}

fn note(s: impl Fn() -> String) {
    if crate::budget::debug_on() {
        eprintln!("overlay: {}", s());
    }
}

/// The sine of the angle between two surfaces at a point.
fn flatness(sa: &Surface, sb: &Surface, q: P3) -> f64 {
    let m = |s: &Surface| {
        let uv = s.invert(q, None);
        unit(s.normal(uv[0], uv[1]))
    };
    len(cross(m(sa), m(sb)))
}

/// Whether a branch that ends a little before a point in which the surfaces touch goes on to it:
/// following it stops where they are too flat to each other.
fn runs_into(sa: &Surface, sb: &Surface, c: &crate::gxsect::Comp, last: bool, p: P3, scale: f64) -> bool {
    let n = c.pts.len();
    if n < 3 || crate::budget::env_on!("BZK_NO_RUNS_INTO") {
        return false;
    }
    let (e, before) = if last { (c.pts[n - 1].0, c.pts[n - 2].0) } else { (c.pts[0].0, c.pts[1].0) };
    let gap = sub(p, e);
    let l = len(gap);
    if l > 1e-3 * scale {
        return false;
    }
    // Straight on, and as flat as it gets there only.
    let on = unit(sub(e, before));
    dot(on, gap) > 0.98 * l && flatness(sa, sb, p) < 1e-6 && flatness(sa, sb, e) < 0.05
}

/// Whether p is certainly further than `within` from the whole of a circle or an ellipse, by its height over
/// their plane and by the equation, which changes by at most 1/b along a unit of length.
fn far_off(c: &Curve, p: P3, within: f64) -> bool {
    let (ax, a, b) = match c {
        Curve::Circle { ax, r } => (ax, *r, *r),
        Curve::Ellipse { ax, a, b } => (ax, *a, *b),
        _ => return false,
    };
    let q = ax.local(p);
    q[2].abs() > within || ((q[0] / a).hypot(q[1] / b) - 1.0).abs() * a.min(b) > within
}

/// Distance from p to the part [t0, t1] of a curve, and where.
pub(crate) fn near_curve(c: &Curve, t0: f64, t1: f64, p: P3) -> (f64, f64) {
    let mut t = c.project(p, None);
    if let Some(per) = c.period() {
        t = t0 + (t - t0).rem_euclid(per);
        if t > t1 {
            // Nearer to one of the ends, the end.
            t = if t - t1 < t0 + per - t { t1 } else { t0 };
        }
    }
    let t = t.clamp(t0, t1);
    let mut best = (dist(c.at(t), p), t);
    for x in [t0, t1] {
        let d = dist(c.at(x), p);
        if d < best.0 {
            best = (d, x);
        }
    }
    best
}

/// Where a curve is on a surface: over its whole length, or at single places (true: it only touches
/// there).
enum Hits {
    All,
    At(Vec<(f64, bool)>),
}

/// The signed distance of p from a surface. A freeform one goes on flat beyond its borders: what
/// lies on it there is on no face.
fn off_surface(s: &Surface, p: P3) -> Option<f64> {
    crate::gxsect::off_surface(s, p).or_else(|| {
        let q = s.invert(p, None);
        let (d, n) = (sub(p, s.at(q[0], q[1])), s.normal(q[0], q[1]));
        let l = len(n);
        let x = if l > 0.0 { dot(d, n) / l } else { len(d) };
        x.is_finite().then_some(x)
    })
}

/// How fast a point runs along a curve at most, by its parameter.
fn speed_of(c: &Curve) -> f64 {
    match c {
        Curve::Line { d, .. } => len(*d),
        Curve::Circle { r, .. } => *r,
        Curve::Ellipse { a, b, .. } => a.max(*b),
        Curve::Nurbs(b) => spline_speed(b),
    }
}

/// The same for a spline, from its poles: with A = w (P - o) and w both splines of their own, |C'| is at most
/// (|A'| + |w'| |C - o|) / w.
fn spline_speed(b: &Nurbs) -> f64 {
    let (p, k) = (b.kn.deg, &b.kn.k);
    if crate::budget::env_on!("BZK_NO_SPLINE_SPEED") || p == 0 || b.pw.iter().any(|q| !(q[3] > 0.0)) {
        return f64::INFINITY;
    }
    let at = |q: &[f64; 4]| [q[0] / q[3], q[1] / q[3], q[2] / q[3]];
    let o = at(&b.pw[b.pw.len() / 2]);
    let (mut a, mut w, mut far, mut least) = (0.0f64, 0.0f64, 0.0f64, f64::INFINITY);
    let own = |q: &[f64; 4]| sub([q[0], q[1], q[2]], mul(o, q[3]));
    for (i, q) in b.pw.iter().enumerate() {
        far = far.max(dist(at(q), o));
        least = least.min(q[3]);
        if let (Some(n), Some(u), Some(v)) = (b.pw.get(i + 1), k.get(i + 1), k.get(i + p + 1)) {
            if v > u {
                a = a.max(p as f64 * dist(own(n), own(q)) / (v - u));
                w = w.max(p as f64 * (n[3] - q[3]).abs() / (v - u));
            }
        }
    }
    (a + w * far) / least * (1.0 + 1e-9)
}

/// Whether a distance that changes no faster than `speed` stays above `tol` from a to b, as far as
/// a few places tell.
fn stays_off(f: &dyn Fn(f64) -> f64, a: f64, b: f64, speed: f64, tol: f64, depth: usize) -> bool {
    let m = 0.5 * (a + b);
    // (Nothing said of a distance that is no number.)
    f(m).abs() > 0.5 * speed * (b - a) + tol || depth > 0 && speed.is_finite() && stays_off(f, a, m, speed, tol, depth - 1) && stays_off(f, m, b, speed, tol, depth - 1)
}

/// How much the distance of a circle's points from what is turned about the axis (o, z) can vary, at most: not at all
/// if that is the circle's own axis. None: far from it.
fn wavers(ax: &Ax, r: f64, o: P3, z: P3) -> Option<f64> {
    let turned = len(cross(ax.z, z));
    (turned < 1e-3).then(|| 2.0 * (1.1 * r * turned + len(cross(sub(ax.o, o), z))))
}

/// Whether a circle keeps clear of a surface about the same axis. Its distance is the same all round but for
/// rounding, and every wave of that would have to be looked at (off: BZK_NO_STEADY_CIRCLE).
fn steady(c: &Curve, t: f64, s: &Surface, least: f64) -> bool {
    let Curve::Circle { ax, r } = c else { return false };
    let waver = match s {
        Surface::Plane(p) => wavers(ax, *r, ax.o, p.z),
        Surface::Cyl(p, _) | Surface::Cone(p, ..) | Surface::Torus(p, ..) => wavers(ax, *r, p.o, p.z),
        Surface::Sphere(p, _) => wavers(ax, *r, p.o, ax.z),
        _ => None,
    };
    waver.is_some_and(|w| off_surface(s, c.at(t)).is_some_and(|d| d.abs() > w + least)) && !crate::budget::env_on!("BZK_NO_STEADY_CIRCLE")
}

fn curve_hits(c: &Curve, t0: f64, t1: f64, s: &Surface, eps: f64) -> R<Hits> {
    let f = |t: f64| off_surface(s, c.at(t)).unwrap_or(f64::NAN);
    if let (Curve::Line { .. }, Surface::Plane(_)) = (c, s) {
        let (a, b) = (f(t0), f(t1));
        if a.abs() <= eps && b.abs() <= eps {
            return Ok(Hits::All);
        }
        if a.abs() <= eps || b.abs() <= eps || (a < 0.0) == (b < 0.0) {
            return Ok(Hits::At(Vec::new()));
        }
        return Ok(Hits::At(vec![(t0 + (t1 - t0) * a / (a - b), false)]));
    }
    let w = t1 - t0;
    // The distance changes no faster than the way along the curve.
    if steady(c, t0, s, grey() * eps) || stays_off(&f, t0, t1, speed_of(c), grey() * eps, 7) {
        return Ok(Hits::At(Vec::new()));
    }
    const ODD: [f64; 9] = [0.0, 0.11, 0.23, 0.37, 0.5, 0.61, 0.78, 0.89, 1.0];
    let m = ODD.iter().map(|x| f(t0 + (t1 - t0) * x).abs()).fold(0.0, f64::max);
    if !m.is_finite() {
        return Err("overlay: a surface without a distance".into());
    }
    if m <= eps {
        return Ok(Hits::All);
    }
    if m <= grey() * eps {
        note(|| format!("an edge {m:e} from {s:?} from {:?} to {:?} (eps {eps:e})", c.at(t0), c.at(t1)));
        return nearly(m, "an edge nearly on a surface");
    }
    let n = match c {
        Curve::Nurbs(b) => (8 * b.pw.len()).clamp(64, 1024),
        _ => 64,
    };
    let mut ts: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
    // Crowded at the ends, where a second meeting can hide next to a vertex on the surface.
    ts.extend((1..=14).flat_map(|k| [0.5f64.powi(k) / n as f64, 1.0 - 0.5f64.powi(k) / n as f64]));
    ts.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let ts: Vec<f64> = ts.into_iter().map(|x| t0 + w * x).collect();
    let fs: Vec<f64> = ts.iter().map(|&t| f(t)).collect();
    let root = |mut a: f64, mut b: f64| {
        let neg = f(a) < 0.0;
        for _ in 0..100 {
            let m = 0.5 * (a + b);
            if m <= a || m >= b {
                break;
            }
            if (f(m) < 0.0) == neg { a = m } else { b = m }
        }
        0.5 * (a + b)
    };
    // Where the curve comes nearest between samples on one side (`up`: the positive one), or goes
    // furthest through.
    let lowest = |up: bool, mut a: f64, mut b: f64| {
        let f = |t: f64| if up { f(t) } else { -f(t) };
        let r = 0.618_033_988_749_894_9;
        let (mut x, mut y) = (b - r * (b - a), a + r * (b - a));
        let (mut fx, mut fy) = (f(x), f(y));
        for _ in 0..80 {
            if fx < fy {
                (b, y, fy) = (y, x, fx);
                x = b - r * (b - a);
                fx = f(x);
            } else {
                (a, x, fx) = (x, y, fy);
                y = a + r * (b - a);
                fy = f(y);
            }
        }
        // Where it is level, which tells the place better than the least value does.
        let mut t = 0.5 * (a + b);
        for h in [1e-3 * w, 1e-4 * w, 1e-5 * w] {
            if t - h < t0 || t + h > t1 {
                break;
            }
            let (l, m, u) = (f(t - h), f(t), f(t + h));
            let d = 0.5 * h * (u - l) / (u - 2.0 * m + l);
            if !(d.abs() < 0.1 * h) {
                break;
            }
            t -= d;
        }
        // Flatter than a parabola there (a curve touching the line in which two surfaces touch):
        // the middle between two places of the same height tells it better than the bottom.
        let h = 1e-3 * w;
        if t - 8.0 * h >= t0 && t + 8.0 * h <= t1 && !crate::budget::env_on!("BZK_NO_FLAT_TOUCH") {
            let rise = |h: f64| f(t - h) + f(t + h) - 2.0 * f(t);
            if rise(h) > 0.0 && rise(2.0 * h) > 10.0 * rise(h) {
                let level = f(t) + 0.5 * rise(4.0 * h);
                let reach = |dir: f64| {
                    let (mut a, mut b) = (0.0, 8.0 * h);
                    for _ in 0..60 {
                        let m = 0.5 * (a + b);
                        if f(t + dir * m) < level { a = m } else { b = m }
                    }
                    a
                };
                t += 0.5 * (reach(1.0) - reach(-1.0));
            }
        }
        t
    };
    let mut out = Vec::new();
    // Samples clear of the surface, in order; what lies between two of them.
    let clear: Vec<usize> = (0..ts.len()).filter(|&i| fs[i].abs() > eps).collect();
    for x in clear.windows(2) {
        let (i, j) = (x[0], x[1]);
        if (fs[i] < 0.0) != (fs[j] < 0.0) {
            out.push((root(ts[i], ts[j]), false));
        } else if j > i + 1 {
            let k = (i + 1..j).min_by(|&p, &q| fs[p].abs().partial_cmp(&fs[q].abs()).unwrap()).unwrap();
            let (l, h) = (k.saturating_sub(1), (k + 1).min(ts.len() - 1));
            let up = fs[i] > 0.0;
            let t = if l < k && k < h { lowest(up, ts[l], ts[h]) } else { ts[k] };
            if (if up { f(t) } else { -f(t) }) < -eps {
                out.push((root(ts[i], t), false));
                out.push((root(t, ts[j]), false));
                continue;
            }
            out.push((if f(t).abs() <= eps { t } else { ts[k] }, true));
        }
    }
    for i in 0..ts.len() {
        if fs[i].abs() <= eps {
            continue;
        }
        let same = |j: usize| (fs[j] < 0.0) == (fs[i] < 0.0);
        let (l, h) = (i.saturating_sub(1), (i + 1).min(ts.len() - 1));
        if fs[i].abs() > fs[l].abs() && same(l) || fs[i].abs() > fs[h].abs() && same(h) || l == i || h == i {
            continue;
        }
        let g = |t: f64| if fs[i] < 0.0 { -f(t) } else { f(t) };
        for (a, b) in [(ts[l], ts[i]), (ts[i], ts[h])] {
            if !same(if a == ts[i] { h } else { l }) {
                continue;
            }
            let t = lowest(fs[i] > 0.0, a, b);
            if g(t) < -eps {
                out.push((root(a, t), false));
                out.push((root(t, b), false));
            } else if g(t) <= eps && (t - a).min(b - t) > 1e-9 * w {
                out.push((t, true));
            }
        }
        let t = lowest(fs[i] > 0.0, ts[l], ts[h]);
        if same(l) && same(h) && g(t).abs() <= eps {
            out.push((t, true));
        }
    }
    // Touches at either side of a clean sample are one.
    out.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    out.dedup_by(|b, a| dist(c.at(a.0), c.at(b.0)) <= eps || (a.1 && b.1 && b.0 - a.0 < 4.0 * w / n as f64));
    Ok(Hits::At(out))
}

/// Where circles, or a line and a circle, of one plane cross in two places, however close these are to each other, as long
/// as they are told from a touch. None where that is not so.
fn flat_crossings(a: &Curve, b: &Curve, eps: f64) -> Option<[P3; 2]> {
    if crate::budget::env_on!("BZK_NO_FLAT_CROSS") {
        return None;
    }
    let (ax, r) = match (a, b) {
        (Curve::Circle { ax, r }, _) | (_, Curve::Circle { ax, r }) => (ax, *r),
        _ => return None,
    };
    let size = len(ax.o) + r;
    // The middle of the common chord, its direction and half its length.
    let (m, u, y) = match (a, b) {
        (Curve::Circle { .. }, Curve::Circle { ax: bx, r: q }) => {
            let w = sub(bx.o, ax.o);
            let d = len(w);
            if len(cross(ax.z, bx.z)) > 1e-10 || dot(w, ax.z).abs() > 0.01 * eps || !(d > 1e2 * eps) {
                return None;
            }
            let x = 0.5 * (d + (r - q) * (r + q) / d);
            let n = mul(w, 1.0 / d);
            (madd(ax.o, n, x), cross(ax.z, n), (r - x) * (r + x))
        }
        (Curve::Line { p, d }, _) | (_, Curve::Line { p, d }) => {
            let w = sub(ax.o, *p);
            if dot(*d, ax.z).abs() > 1e-10 || dot(w, ax.z).abs() > 0.01 * eps {
                return None;
            }
            let m = madd(*p, *d, dot(w, *d));
            let x = dist(m, ax.o);
            (m, *d, (r - x) * (r + x))
        }
        _ => return None,
    };
    let y = y.max(0.0).sqrt();
    // Rounding moves the crossings along the curves the more, the shallower they are.
    (y > 1e2 * eps && 1e-14 * size * r / y < 0.1 * eps).then(|| [madd(m, u, -y), madd(m, u, y)])
}

/// Places within eps of each other on two curves (not runs of them: those end at vertices).
pub(crate) fn curves_meet(a: &Curve, ta: (f64, f64), b: &Curve, tb: (f64, f64), eps: f64) -> R<Vec<(f64, f64)>> {
    let d = |t: f64| near_curve(b, tb.0, tb.1, a.at(t));
    if let (Curve::Line { p, d: u }, Curve::Line { p: q, d: v }) = (a, b) {
        let n = cross(*u, *v);
        if len(n) < 1e-9 {
            return Ok(Vec::new());
        }
        let r = sub(*q, *p);
        let k = 1.0 / dot(n, n);
        let (t, s) = (dot(cross(r, *v), n) * k, dot(cross(r, *u), n) * k);
        let gap = dist(a.at(t), b.at(s));
        let tol = 1e-12;
        if gap > eps || t < ta.0 - tol || t > ta.1 + tol || s < tb.0 - tol || s > tb.1 + tol {
            return Ok(Vec::new());
        }
        return Ok(vec![(t, s)]);
    }
    if let (Curve::Circle { ax, r }, Curve::Circle { ax: bx, r: br }, false) = (a, b, crate::budget::env_on!("BZK_NO_STEADY_CIRCLE")) {
        // From the whole of the other circle.
        let v = sub(a.at(ta.0), bx.o);
        let h = dot(v, bx.z);
        let d = h.hypot(len(sub(v, mul(bx.z, h))) - br);
        if wavers(ax, *r, bx.o, bx.z).is_some_and(|w| d > w + grey() * eps) {
            return Ok(Vec::new());
        }
    }
    if ta.1 > ta.0 && stays_off(&|t| d(t).0, ta.0, ta.1, speed_of(a), grey() * eps, 7) {
        return Ok(Vec::new());
    }
    if let Some(ps) = flat_crossings(a, b, eps) {
        let mut out = Vec::new();
        for p in ps {
            let ((g, t), (h, s)) = (near_curve(a, ta.0, ta.1, p), near_curve(b, tb.0, tb.1, p));
            if g <= eps && h <= eps {
                out.push((t, s));
            }
        }
        return Ok(out);
    }
    let n = 96usize;
    let ts: Vec<f64> = (0..=n).map(|i| ta.0 + (ta.1 - ta.0) * i as f64 / n as f64).collect();
    let ds: Vec<f64> = ts.iter().map(|&t| d(t).0).collect();
    let mut out: Vec<(f64, f64)> = Vec::new();
    for i in 0..=n {
        let (l, h) = (i.saturating_sub(1), (i + 1).min(n));
        if ds[i] > ds[l] || ds[i] > ds[h] {
            continue;
        }
        if ds[l] <= eps && ds[h] <= eps {
            continue; // along each other
        }
        let (mut x, mut y) = (ts[l], ts[h]);
        for _ in 0..90 {
            let (p, q) = (x + (y - x) * 0.381_966, x + (y - x) * 0.618_034);
            if d(p).0 <= d(q).0 { y = q } else { x = p }
        }
        let mut t = 0.5 * (x + y);
        // Where they touch, the place in which they are parallel is known far better.
        let turn = |t: f64| cross(unit(a.d1(t).1), unit(b.d1(d(t).1).1));
        if len(turn(t)) < 1e-3 {
            for h in [1e-3, 1e-4, 1e-5].map(|h| h * (ta.1 - ta.0)) {
                if t - h < ta.0 || t + h > ta.1 {
                    break;
                }
                let (p, q) = (turn(t - h), turn(t + h));
                let u = sub(q, p);
                let e = -h * dot(add(p, q), u) / dot(u, u);
                if !(e.abs() < 0.1 * h) || d(t + e).0 > eps {
                    break;
                }
                t += e;
            }
        }
        let (g, s) = d(t);
        if g <= eps {
            if !out.iter().any(|o| dist(a.at(o.0), a.at(t)) <= 2.0 * eps) {
                out.push((t, s));
            }
        } else if g <= grey() * eps {
            return Err("overlay: two edges nearly meet".into());
        }
    }
    Ok(out)
}

/// Whether two splines run in each other wherever both are: parts of one, cut in different places. From an end
/// of either to the next they do so all along or meet nowhere.
fn parts_of_one(a: &Curve, b: &Curve, eps: f64) -> bool {
    let (ta, tb) = (a.domain(), b.domain());
    let spans = |c: &Curve| if let Curve::Nurbs(n) = c { n.kn.distinct().0.len() } else { 1 };
    let mut ends = vec![ta.0, ta.1];
    for t in [tb.0, tb.1] {
        let (d, t) = near_curve(a, ta.0, ta.1, b.at(t));
        if d <= eps {
            ends.push(t);
        }
    }
    ends.sort_by(f64::total_cmp);
    let n = 8 * (spans(a) + spans(b));
    let mut found = false;
    for w in ends.windows(2).filter(|w| w[1] - w[0] > 1e-6 * (ta.1 - ta.0)) {
        let on = (1..n).filter(|&i| near_curve(b, tb.0, tb.1, a.at(w[0] + (w[1] - w[0]) * i as f64 / n as f64)).0 <= eps).count();
        if on == n - 1 {
            found = true;
        } else if on > 0 {
            return false;
        }
    }
    found
}

/// Whether two walls straight in one direction stand on the same outline seen in that direction, or two spline
/// surfaces have the same poles: walls of one sketch. r is how far the direction reaches.
fn same_outline(a: &Surface, b: &Surface, r: f64, eps: f64) -> bool {
    if crate::budget::env_on!("BZK_NO_SAME_OUTLINE") {
        return false;
    }
    // By the poles, each moved within the wall as far as `flat` does; the other way round as well.
    let alike = |ka: &[&Knots], kb: &[&Knots], p: &[[f64; 4]], q: &[[f64; 4]], flat: &dyn Fn(P3) -> P3, eps: f64| {
        let knots = |x: &Knots, y: &Knots, back: bool| {
            let (n, (x0, y0)) = (x.k.len(), (x.k[0], y.k[0]));
            let (lx, ly) = (x.k[n - 1] - x0, y.k[y.k.len() - 1] - y0);
            x.deg == y.deg && n == y.k.len() && (0..n).all(|i| {
                let w = (y.k[if back { n - 1 - i } else { i }] - y0) / ly;
                ((x.k[i] - x0) / lx - if back { 1.0 - w } else { w }).abs() < 1e-9
            })
        };
        let place = |q: &[f64; 4]| flat(mul([q[0], q[1], q[2]], 1.0 / q[3]));
        let same = |back: bool| {
            let n = p.len();
            n == q.len() && ka.iter().zip(kb).all(|(x, y)| knots(x, y, back)) && (0..n).all(|i| {
                let y = &q[if back { n - 1 - i } else { i }];
                // Weights count up to a common factor.
                let w = q[if back { n - 1 } else { 0 }][3] / p[0][3];
                (p[i][3] * w - y[3]).abs() < 1e-9 * y[3] && dist(place(&p[i]), place(y)) <= eps
            })
        };
        same(false) || same(true)
    };
    if let (Surface::Nurbs(x), Surface::Nurbs(y)) = (a, b) {
        if alike(&[&x.ku, &x.kv], &[&y.ku, &y.kv], &x.pw, &y.pw, &|p| p, 4.0 * eps) {
            return true;
        }
    }
    let (Some((ca, da)), Some((cb, db))) = (crate::gxsect::extruded(a), crate::gxsect::extruded(b)) else { return false };
    if len(cross(da, db)) * r > eps {
        return false;
    }
    let flat = |p: P3| madd(p, da, -dot(p, da));
    match (&ca, &cb) {
        (Curve::Nurbs(x), Curve::Nurbs(y)) => {
            alike(&[&x.kn], &[&y.kn], &x.pw, &y.pw, &flat, 3.0 * eps) || {
                let m = Motion { pt: &flat, dir: &|v| v };
                parts_of_one(&ca.moved(&m), &cb.moved(&m), eps)
            }
        }
        (Curve::Ellipse { ax: x, a: p, b: q }, Curve::Ellipse { ax: y, a: u, b: v }) => {
            // Half axes as vectors, without a sign.
            let half = |x: P3, y: P3| dist(flat(x), flat(y)).min(len(add(flat(x), flat(y))));
            dist(flat(x.o), flat(y.o)) + half(mul(x.x, *p), mul(y.x, *u)) + half(mul(x.y, *q), mul(y.y, *v)) <= 3.0 * eps
        }
        _ => false,
    }
}

/// Whether two elementary surfaces are the same one over a box (centre c, half diagonal r).
pub(crate) fn same_surface(a: &Surface, b: &Surface, c: P3, r: f64, eps: f64) -> R<bool> {
    use Surface::*;
    let axis_gap = |x: &Ax, y: &Ax| {
        let turn = len(cross(x.z, y.z)) * r;
        let at = |x: &Ax| add(x.o, mul(x.z, dot(sub(c, x.o), x.z)));
        turn + dist(at(x), at(y))
    };
    let d = match (a, b) {
        (Plane(x), Plane(y)) => len(cross(x.z, y.z)) * r + (dot(sub(c, x.o), x.z).abs() - dot(sub(c, y.o), y.z).abs()).abs().max(dot(sub(add(c, mul(x.z, -dot(sub(c, x.o), x.z))), y.o), y.z).abs()),
        (Cyl(x, p), Cyl(y, q)) => axis_gap(x, y) + (p - q).abs(),
        (Sphere(x, p), Sphere(y, q)) => dist(x.o, y.o) + (p - q).abs(),
        (Torus(x, p, u), Torus(y, q, v)) => axis_gap(x, y) + dist(x.o, y.o) + (p - q).abs() + (u - v).abs(),
        (Cone(x, p, u), Cone(y, q, v)) => {
            let tip = |x: &Ax, p: &f64, u: &f64| add(x.o, mul(x.z, -p / u.tan()));
            let turned = if dot(x.z, y.z) < 0.0 { -v } else { *v };
            dist(tip(x, p, u), tip(y, q, v)) + len(cross(x.z, y.z)) * r + (u - turned).abs() * r
        }
        (Nurbs(_) | Extrusion(..) | Revolution(..), Nurbs(_) | Extrusion(..) | Revolution(..)) => {
            return match (crate::gxsect::turned_arc(a, r.max(1.0)), crate::gxsect::turned_arc(b, r.max(1.0))) {
                (Some(x), Some(y)) => same_surface(&x, &y, c, r, eps),
                _ => Ok(same_outline(a, b, r, eps) || a.is(b)),
            };
        }
        _ => return Ok(false),
    };
    if d <= 4.0 * eps {
        return Ok(true);
    }
    if d <= grey() * eps {
        return nearly(d / 4.0, "two faces nearly on one surface");
    }
    Ok(false)
}

/// Whether a spline surface keeps to one side of a plane by its poles, and reaches it at its own
/// border at most: a point of it is a mean of the poles of its spans, so it lies in the plane only
/// where all of them do.
fn beside_plane(n: &NurbsS, p: &Ax, eps: f64) -> bool {
    if crate::budget::env_on!("BZK_NO_BESIDE") || n.pw.iter().any(|q| q[3] <= 0.0) {
        return false;
    }
    let d: Vec<f64> = n.pw.iter().map(|q| dot(sub(mul([q[0], q[1], q[2]], 1.0 / q[3]), p.o), p.z)).collect();
    if !(d.iter().all(|x| *x >= -eps) || d.iter().all(|x| *x <= eps)) {
        return false;
    }
    // The poles that count within each span and at each knot between two.
    let runs = |k: &Knots| -> Vec<(usize, usize)> {
        let mut out: Vec<(usize, usize)> = Vec::new();
        for i in k.deg..k.n() {
            if k.k[i + 1] > k.k[i] {
                if let Some(&(_, b)) = out.last() {
                    out.push((i - k.deg, b));
                }
                out.push((i - k.deg, i));
            }
        }
        out
    };
    let nv = n.kv.n();
    let vs = runs(&n.kv);
    runs(&n.ku).iter().all(|&(a, b)| vs.iter().all(|&(e, f)| (a..=b).any(|i| (e..=f).any(|j| d[i * nv + j].abs() > eps))))
}

/// The parameters a face takes up on its surface, which can go on a little beyond the face's edges.
fn reach(g: &GBrep, f: usize, n: &NurbsS) -> ((f64, f64), (f64, f64)) {
    let (u, v) = (n.ku.domain(), n.kv.domain());
    let mut r = [(f64::INFINITY, f64::NEG_INFINITY); 2];
    for &(e, _) in g.faces[f].wires.iter().flatten() {
        let ed = &g.edges[e];
        let Some(pc) = ed.pcs.iter().find(|x| x.0 == f).map(|x| &x.1) else { return (u, v) };
        for k in 0..=32 {
            let q = pc.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0);
            (0..2).for_each(|d| r[d] = (r[d].0.min(q[d]), r[d].1.max(q[d])));
        }
    }
    let within = |d: (f64, f64), r: (f64, f64)| if r.1 > r.0 { (d.0.max(r.0), d.1.min(r.1)) } else { d };
    (within(u, r[0]), within(v, r[1]))
}

/// Whether a freeform face meets another surface along one of its own edges only, as a blend or a
/// chamfer does the face it starts from, or one half of a tube the other: nothing new comes of the two there.
fn meets_along_edge(g: &GBrep, f: usize, s: &Surface, other: &Bx, eps: f64) -> bool {
    let sf = &g.faces[f].surf;
    let Surface::Nurbs(n) = sf else { return false };
    let free = crate::gxsect::implicit(s, [0.0; 3]).is_none();
    if (free && crate::budget::env_on!("BZK_NO_FREE_ALONG")) || crate::budget::env_on!("BZK_NO_TOUCH_ALONG") {
        return false;
    }
    if matches!(s, Surface::Plane(p) if beside_plane(n, p, eps)) {
        return true;
    }
    // From a spline surface to its nearest place, which may be on its border: there without a side if square to it.
    let off = |p: P3| crate::gxsect::implicit(s, p).unwrap_or_else(|| {
        let q = s.invert(p, None);
        let (d, n) = (sub(p, s.at(q[0], q[1])), s.normal(q[0], q[1]));
        let (l, x) = (len(d), dot(d, n) / len(n));
        if l <= eps { l } else if x.abs() > 1e-3 * l { l.copysign(x) } else { f64::NAN }
    });
    // Edges along sides of the surface (first and last u, first and last v), on the other one.
    let mut on = [false; 4];
    let ((u0, u1), (v0, v1)) = if crate::budget::env_on!("BZK_NO_FACE_SIDES") { (n.ku.domain(), n.kv.domain()) } else { reach(g, f, n) };
    let ends = [(0, u0), (0, u1), (1, v0), (1, v1)];
    for &(e, _) in g.faces[f].wires.iter().flatten() {
        let ed = &g.edges[e];
        let Some((c, pc)) = ed.curve.as_ref().zip(ed.pcs.iter().find(|x| x.0 == f).map(|x| &x.1)) else { continue };
        let at = |k: usize| ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0;
        if (0..=16).any(|k| !(off(c.at(at(k))).abs() <= eps)) {
            continue;
        }
        let q = [pc.at(ed.t0), pc.at(0.5 * (ed.t0 + ed.t1)), pc.at(ed.t1)];
        let Some(i) = ends.iter().position(|&(d, w)| {
            let by = q.iter().map(|q| (q[d] - w).abs()).fold(0.0, f64::max) / [u1 - u0, v1 - v0][d];
            // The surface may go on for a little, still on the other one.
            by < 1e-6 || (by < 1e-3 && !crate::budget::env_on!("BZK_NO_STRIP") && (0..=16).all(|k| {
                let x = k as f64 / 16.0;
                off(if d == 0 { sf.at(w, v0 + (v1 - v0) * x) } else { sf.at(u0 + (u1 - u0) * x, w) }).abs() <= eps
            }))
        }) else {
            note(|| format!("face {f} edge {e} along a surface, not at a side: {q:?} of {u0}..{u1} {v0}..{v1}"));
            return false;
        };
        on[i] = true;
    }
    note(|| format!("face {f} along a surface: sides {on:?} of {u0}..{u1} {v0}..{v1}"));
    if !on.contains(&true) || (crate::budget::env_on!("BZK_NO_TOUCH_SIDES") && (on[0] || on[1] || (on[2] && on[3]))) {
        return false;
    }
    // Everywhere else it is clear of it, on one side.
    let m = 4 * (n.ku.k.windows(2).filter(|w| w[1] > w[0]).count()).clamp(4, 64);
    let mv = if on[0] || on[1] { 4 * (n.kv.k.windows(2).filter(|w| w[1] > w[0]).count()).clamp(4, 64) } else { 16 };
    let pts: Vec<P3> = (0..=m).flat_map(|i| (0..=mv).map(move |j| (i, j))).map(|(i, j)| sf.at(u0 + (u1 - u0) * i as f64 / m as f64, v0 + (v1 - v0) * j as f64 / mv as f64)).collect();
    let at = |i: usize, j: usize| pts[i * (mv + 1) + j];
    let mut way = 0.0;
    for i in 0..m {
        for j in 0..mv {
            let c = [(i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)];
            // What the other face does not reach does not matter.
            let mut x = (at(i, j), at(i, j));
            for &(i, j) in &c[1..] {
                (0..3).for_each(|k| x = { let p = at(i, j)[k]; x.0[k] = x.0[k].min(p); x.1[k] = x.1[k].max(p); x });
            }
            if !crate::budget::env_on!("BZK_NO_REACHED_CELLS") && !meets(&x, other, eps + 0.5 * dist(x.0, x.1)) {
                continue;
            }
            for (i, j) in c {
                if (on[0] && i == 0) || (on[1] && i == m) || (on[2] && j == 0) || (on[3] && j == mv) {
                    continue;
                }
                let d = off(at(i, j));
                // It may come back to the other's surface where the other face has ended, as a wall between a
                // square and a circle does that stands on a block flush with its side.
                if d.abs() < grey() * eps && !meets(&(at(i, j), at(i, j)), other, 10.0 * grey() * eps) && !crate::budget::env_on!("BZK_NO_BEYOND_FACE") {
                    continue;
                }
                if d.abs() < grey() * eps || d * way < 0.0 {
                    note(|| format!("not clear of it at {i}/{m} {j}/{mv}: {d:e} (eps {eps:e})"));
                    return false;
                }
                if !d.is_nan() {
                    way = d;
                }
            }
        }
    }
    true
}

/// Whether an edge can come as near as m to a face of a surface within a box, told piece by piece.
fn comes_near(ed: &GEdge, s: &Surface, y: &Bx, m: f64) -> bool {
    const N: usize = 32;
    let Some(c) = &ed.curve else { return true };
    if crate::budget::env_on!("BZK_NO_COMES_NEAR") {
        return true;
    }
    let p: Vec<P3> = (0..=2 * N).map(|k| c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / (2 * N) as f64)).collect();
    (0..N).any(|k| {
        let (a, q, b) = (p[2 * k], p[2 * k + 1], p[2 * k + 2]);
        // No part of the piece is farther from its middle, unless it turns more than such a piece does.
        let r = 1.5 * dist(a, q).max(dist(q, b)) + m;
        meets(&(q, q), y, r) && crate::gxsect::off_surface(s, q).is_none_or(|d| d.abs() <= r)
    })
}

/// How far a point lies off the surface of a face.
fn off_face(g: &GBrep, f: usize, p: P3) -> f64 {
    let s = &g.faces[f].surf;
    crate::gxsect::off_surface(s, p).map_or_else(|| { let q = s.invert(p, None); dist(s.at(q[0], q[1]), p) }, f64::abs)
}

/// How far solid `g` lies off itself where the solid `h` can reach it, by its measured places: an
/// edge can miss one of its faces in its middle by much more than at the end that touches `h`, and
/// its corners bear that number although all curves meet in them. Told only of parts looser than
/// `fine`; the rest count with what is written. With `alone`, corners looser than `fine` are written
/// there with how far they are off, and do not count for the rest.
fn loose_there(g: &GBrep, h: &GBrep, ebox: &[Option<Bx>], hbox: &[Bx], scale: f64, fine: f64, mut alone: Option<&mut FxMap<usize, f64>>) -> f64 {
    let mut around: FxMap<usize, Vec<usize>> = FxMap::default();
    for (v, x) in g.verts.iter().enumerate() {
        if x.tol > fine {
            around.insert(v, Vec::new());
        }
    }
    let mut on: FxMap<usize, Vec<usize>> = FxMap::default();
    for (e, d) in g.edges.iter().enumerate() {
        for v in [d.v0, d.v1] {
            if let Some(x) = around.get_mut(&v) {
                x.push(e);
            }
        }
        if d.tol > fine {
            on.insert(e, Vec::new());
        }
    }
    for (f, x) in g.faces.iter().enumerate() {
        for &(e, _) in x.wires.iter().flatten() {
            if let Some(x) = on.get_mut(&e) {
                x.push(f);
            }
        }
    }
    let off = |f: usize, p: P3| off_face(g, f, p);
    let corner = |v: usize| {
        let Some(es) = around.get(&v) else { return g.verts[v].tol };
        let p = g.verts[v].p;
        es.iter().fold(1e-7, |t: f64, &e| {
            let d = &g.edges[e];
            let Some(c) = &d.curve else { return t.max(d.tol.min(fine)) };
            let ends = [(d.v0, d.t0), (d.v1, d.t1)].into_iter().filter(|x| x.0 == v).map(|x| dist(c.at(x.1), p)).fold(t, f64::max);
            // Of the faces of a loose edge too: its curve may miss one there already.
            on.get(&e).map_or(ends, |fs| fs.iter().fold(ends, |t, &f| t.max(off(f, p))))
        })
    };
    let m = 1e-3 * scale;
    let mut t = 0.0f64;
    for (e, ed) in g.edges.iter().enumerate() {
        let near: Vec<usize> = (0..hbox.len()).filter(|&f| ebox[e].as_ref().is_none_or(|x| meets(x, &hbox[f], m)) && comes_near(ed, &h.faces[f].surf, &hbox[f], m.max(4.0 * ed.tol))).collect();
        if near.is_empty() {
            continue;
        }
        for v in [ed.v0, ed.v1] {
            let v_ = &g.verts[v];
            let at = (v_.p.map(|x| x - v_.tol), v_.p.map(|x| x + v_.tol));
            if hbox.iter().any(|y| meets(&at, y, m)) {
                match (corner(v), &mut alone) {
                    (d, Some(x)) if d > fine => { x.insert(v, d); }
                    (d, _) => t = t.max(d),
                }
            }
        }
        // A loose one counts only where the other solid parts it: see `parted_where_loose`.
        if ed.tol <= fine {
            t = t.max(ed.tol);
        }
    }
    t
}

impl<'a> Overlay<'a> {
    fn new(a: &'a GBrep, b: &'a GBrep, scale: f64, free: bool, coarser: f64) -> R<Overlay<'a>> {
        let g = [a, b];
        let ebox = g.map(|g| g.edges.iter().map(box_of_edge).collect::<Vec<_>>());
        let fbox = g.map(|g| (0..g.faces.len()).map(|f| box_of_face(g, f)).collect::<Vec<_>>());
        // A freeform face matters only where the other solid may reach it.
        let reached = |s: usize, f: usize| crate::gxsect::off_surface(&g[s].faces[f].surf, [0.0; 3]).is_none() && fbox[1 - s].iter().any(|x| meets(&fbox[s][f], x, 1e-3 * scale));
        if (!free || crate::budget::env_on!("BZK_NO_FREE_OVERLAY")) && (0..2).any(|s| (0..g[s].faces.len()).any(|f| reached(s, f))) {
            return Err("overlay: a face that is not elementary".into());
        }
        // The accuracy of what can meet the other solid: how far an edge elsewhere lies off its
        // faces does not matter (BZK_NO_LOCAL_TOL: of everything).
        let all = |s: usize| g[s].verts.iter().map(|v| v.tol).chain(g[s].edges.iter().map(|e| e.tol)).fold(0.0, f64::max);
        let near = |s: usize| {
            let m = 1e-3 * scale;
            g[s].edges.iter().enumerate().fold(0.0f64, |t, (e, ed)| {
                let hit = ebox[s][e].as_ref().is_none_or(|x| (0..fbox[1 - s].len()).any(|f| meets(x, &fbox[1 - s][f], m) && comes_near(ed, &g[1 - s].faces[f].surf, &fbox[1 - s][f], m.max(4.0 * ed.tol))));
                if !hit {
                    return t;
                }
                // Of its ends those the other solid may reach.
                let ends = [ed.v0, ed.v1].into_iter().map(|v| &g[s].verts[v]).filter(|v| {
                    let at = (v.p.map(|x| x - v.tol), v.p.map(|x| x + v.tol));
                    crate::budget::env_on!("BZK_NO_LOCAL_ENDS") || fbox[1 - s].iter().any(|y| meets(&at, y, m))
                });
                ends.fold(t.max(ed.tol), |t, v| t.max(v.tol))
            })
        };
        let tol = if crate::budget::env_on!("BZK_NO_LOCAL_TOL") { all(0).max(all(1)) } else { near(0).max(near(1)) };
        let fine = 1e-6 * scale / 1.5;
        let mut loose: [FxMap<usize, f64>; 2] = Default::default();
        let tol = if tol <= fine || crate::budget::env_on!("BZK_NO_LOOSE_THERE") { tol } else {
            let own = !crate::budget::env_on!("BZK_NO_LOOSE_CORNERS");
            let t = tol.min((0..2).map(|s| loose_there(g[s], g[1 - s], &ebox[s], &fbox[1 - s], scale, fine, own.then_some(&mut loose[s]))).fold(0.0, f64::max));
            note(|| format!("written {tol:e}, measured where it matters {t:e}, loose corners {:?}", loose.iter().map(|x| x.len()).collect::<Vec<_>>()));
            t
        };
        note(|| format!("accuracy {:e} (of everything {:e}), size {scale:e}", tol, all(0).max(all(1))));
        note(|| {
            let mut w = Vec::new();
            for s in 0..2 {
                for (e, ed) in g[s].edges.iter().enumerate() {
                    if ed.tol.max(g[s].verts[ed.v0].tol).max(g[s].verts[ed.v1].tol) >= 0.5 * tol && ebox[s][e].as_ref().is_none_or(|x| fbox[1 - s].iter().any(|y| meets(x, y, 1e-3 * scale))) {
                        w.push(format!("solid {s} edge {e} {} {:?} to {:?}: {:e}, ends {:e} {:e}", ed.curve.as_ref().map_or("none", crate::gfillet_chain::kind_c), g[s].verts[ed.v0].p, g[s].verts[ed.v1].p, ed.tol, g[s].verts[ed.v0].tol, g[s].verts[ed.v1].tol));
                    }
                }
            }
            format!("the least precise there: {}", w.join("; "))
        });
        let most = if coarser > 1.0 { 1e-4 } else { 1e-6 } * scale;
        let eps = (2e-7f64).max(1e-9 * scale).max(1.5 * tol);
        let eps = if coarser > 1.0 { eps.max((coarser * eps).min(1e-6 * scale)) } else { eps };
        let eps = eps.max(LEAST.with(|x| x.get()));
        if eps > most {
            return Err("overlay: the solids are not precise enough".into());
        }
        let ef = g.map(|g| {
            let mut ef = vec![Vec::new(); g.edges.len()];
            for (fi, f) in g.faces.iter().enumerate() {
                for &(e, fw) in f.wires.iter().flatten() {
                    ef[e].push((fi, fw));
                }
            }
            ef
        });
        let arcs = [0, 1].map(|s: usize| (0..g[s].faces.len()).map(|f| if reached(s, f) { crate::gxsect::turned_arc(&g[s].faces[f].surf, scale) } else { None }).collect());
        let mut o = Overlay {
            g,
            scale,
            eps,
            v: Vec::new(),
            grid: FxMap::default(),
            own: [Vec::new(), Vec::new()],
            ebox,
            fbox,
            ef,
            cuts: g.map(|g| vec![Vec::new(); g.edges.len()]),
            inner: g.map(|g| vec![Vec::new(); g.faces.len()]),
            doms: g.map(|g| (0..g.faces.len()).map(|_| Default::default()).collect()),
            arcs,
            first: Default::default(),
            round: Default::default(),
        };
        for s in 0..2 {
            for (k, v) in g[s].verts.iter().enumerate() {
                // A solid's own vertices stay apart, however close, unless it touches itself there.
                let of_other = if s == 1 { o.find_among(v.p, |i| !o.own[1].contains(&i))? } else { None };
                let id = match of_other {
                    Some(i) => {
                        o.v[i].both = true;
                        i
                    }
                    None => match o.nearest(v.p, |i| o.own[s].contains(&i)) {
                        (d, i) if d <= 1e-9 * scale => i,
                        _ => o.put(v.p, v.tol),
                    },
                };
                if let Some(&d) = loose[s].get(&k) {
                    o.v[id].off = o.v[id].off.max(d + dist(o.v[id].p, v.p));
                    o.v[id].tol = o.v[id].tol.max(1.5 * o.v[id].off);
                }
                o.own[s].push(id);
            }
            for (e, ed) in g[s].edges.iter().enumerate() {
                o.cuts[s][e] = vec![(ed.t0, o.own[s][ed.v0]), (ed.t1, o.own[s][ed.v1])];
            }
        }
        Ok(o)
    }

    /// Refuses a cut of an edge at a place it misses one of its own faces by more than is told apart.
    fn parted_where_loose(&self) -> R<()> {
        for s in 0..2 {
            for (e, ed) in self.g[s].edges.iter().enumerate().filter(|x| x.1.tol > self.eps) {
                let Some(c) = &ed.curve else { continue };
                let (a, b) = (self.own[s][ed.v0], self.own[s][ed.v1]);
                for &(t, v) in self.cuts[s][e].iter().filter(|x| x.1 != a && x.1 != b) {
                    let d = self.ef[s][e].iter().map(|x| off_face(self.g[s], x.0, c.at(t))).fold(0.0, f64::max);
                    if d > 2.0 * self.eps.max(self.v[v].off) {
                        note(|| format!("edge {e} of solid {s} is parted where it lies {d:e} off its faces"));
                        return nearly(d / 2.0, "the solids are not precise enough");
                    }
                }
            }
        }
        Ok(())
    }

    fn cell(&self, p: P3) -> [i64; 3] {
        p.map(|x| (x / (4.0 * grey() * self.eps)).floor() as i64)
    }

    fn put(&mut self, p: P3, tol: f64) -> usize {
        let c = self.cell(p);
        self.v.push(Vx { p, tol, both: false, off: 0.0 });
        self.grid.entry(c).or_default().push(self.v.len() - 1);
        self.v.len() - 1
    }

    /// The vertex at p.
    fn find(&self, p: P3) -> R<Option<usize>> {
        self.find_among(p, |_| true)
    }

    /// The nearest of some vertices, if one is in reach, and how far it is.
    fn nearest(&self, p: P3, of: impl Fn(usize) -> bool) -> (f64, usize) {
        let c = self.cell(p);
        let mut best = (f64::INFINITY, 0);
        for i in 0..27i64 {
            let k = [c[0] + i % 3 - 1, c[1] + i / 3 % 3 - 1, c[2] + i / 9 - 1];
            for &v in self.grid.get(&k).into_iter().flatten() {
                let d = dist(self.v[v].p, p);
                if d < best.0 && of(v) {
                    best = (d, v);
                }
            }
        }
        best
    }

    fn find_among(&self, p: P3, of: impl Fn(usize) -> bool) -> R<Option<usize>> {
        let best = self.nearest(p, of);
        if best.0 <= 3.0 * self.eps {
            return Ok(Some(best.1));
        }
        if best.0 <= grey() * self.eps {
            note(|| format!("near miss {:e} (eps {:e}) at {p:?}", best.0, self.eps));
            return nearly(best.0 / 3.0, "two corners nearly in one place");
        }
        Ok(None)
    }

    /// The vertex at p, new or not, on both solids.
    fn shared(&mut self, p: P3) -> R<usize> {
        let i = match self.find(p)? {
            Some(i) => i,
            None => self.put(p, 1e-7),
        };
        self.v[i].both = true;
        Ok(i)
    }

    fn dom(&self, s: usize, f: usize) -> R<&FaceDomain<'a>> {
        self.doms[s][f].get_or_init(|| FaceDomain::new(self.g[s], f, self.scale)).as_ref().ok_or_else(|| "overlay: a face's boundary cannot be sampled".into())
    }

    /// The surface of a face, or the elementary one of which it is a part.
    fn shape(&self, s: usize, f: usize) -> &Surface {
        self.arcs[s][f].as_ref().unwrap_or(&self.g[s].faces[f].surf)
    }

    #[track_caller]
    fn holds(&self, s: usize, f: usize, p: P3) -> R<Option<P2>> {
        match self.dom(s, f)?.holds(p) {
            // On another part of that surface.
            Some((_, uv)) if self.arcs[s][f].is_some() && dist(self.g[s].faces[f].surf.at(uv[0], uv[1]), p) > 1e-5 * self.scale => Ok(None),
            Some((true, uv)) => Ok(Some(uv)),
            Some((false, _)) => Ok(None),
            None => {
                let at = std::panic::Location::caller().line();
                note(|| format!("undecided: solid {s} face {f} at {p:?} (line {at}, {:?} from its edges)", self.nearest_edge(s, f, p, self.scale)));
                Err("overlay: a point too near a face's boundary".into())
            }
        }
    }

    /// Whether a curve that nowhere crosses the boundary of the part common to two faces runs in it:
    /// by the first of some places on it that tells.
    fn in_both(&self, fa: usize, fb: usize, places: &mut dyn Iterator<Item = R<P3>>) -> R<bool> {
        let (a, b) = (self.dom(0, fa)?, self.dom(1, fb)?);
        let mut last = [0.0; 3];
        for p in places {
            let p = p?;
            last = p;
            // (A curve of the whole surface of which a spline or a swept profile is a part goes on off it.)
            let off = |s: usize, f: usize, d: &FaceDomain| match &self.g[s].faces[f].surf {
                n @ (Surface::Nurbs(_) | Surface::Extrusion(..) | Surface::Revolution(..)) => {
                    let uv = d.foot(p, None);
                    dist(n.at(uv[0], uv[1]), p) > (10.0 * self.eps).max(1e-7 * self.scale).min(1e-5 * self.scale)
                }
                _ => false,
            };
            let ins = |s: usize, f: usize, d: &FaceDomain| if meets(&self.fbox[s][f], &(p, p), self.eps) && !off(s, f, d) { d.holds(p).map(|x| x.0) } else { Some(false) };
            match (ins(0, fa, a), ins(1, fb, b)) {
                (Some(false), _) | (_, Some(false)) => return Ok(false),
                (Some(true), Some(true)) => return Ok(true),
                _ => {}
            }
        }
        note(|| format!("undecided: faces {fa}/{fb} near {last:?}: {:?} and {:?}, edges {:?} {:?}", a.holds(last), b.holds(last), self.nearest_edge(0, fa, last, self.scale), self.nearest_edge(1, fb, last, self.scale)));
        Err("overlay: a curve along a face's boundary".into())
    }

    fn cut(&mut self, s: usize, e: usize, t: f64, v: usize) {
        if self.cuts[s][e].iter().any(|x| x.1 == v) {
            return;
        }
        self.cuts[s][e].push((t, v));
        let ed = &self.g[s].edges[e];
        if ed.tol > self.eps && !self.own[s].contains(&v) && !crate::budget::env_on!("BZK_NO_LOOSE_CORNERS") {
            let Some(c) = &ed.curve else { return };
            let p = c.at(t);
            let d = self.ef[s][e].iter().map(|x| off_face(self.g[s], x.0, p)).fold(0.0, f64::max);
            if d > self.eps {
                let x = &mut self.v[v];
                x.off = x.off.max(1.01 * d + dist(x.p, p));
                x.tol = x.tol.max(1.5 * x.off);
            }
        }
    }

    /// Whether a place where two faces touch lies in both. On an edge of either it has to be a corner
    /// from the start: noted for another attempt.
    fn touch_inside(&self, fa: usize, fb: usize, p: P3) -> R<bool> {
        self.in_both(fa, fb, &mut std::iter::once(Ok(p))).map_err(|e| {
            let on = [(0, fa), (1, fb)].into_iter().any(|(s, f)| self.nearest_edge(s, f, p, self.eps).is_some_and(|x| x.0 <= self.eps));
            if !on || crate::budget::env_on!("BZK_NO_TOUCH_ON_EDGE") {
                return e;
            }
            TOUCH.with(|t| t.borrow_mut().push(p));
            "overlay: faces touch on an edge".into()
        })
    }

    /// Corners where faces touch on an edge.
    fn touched_edges(&mut self) -> R<()> {
        for p in TOUCH.with(|t| t.borrow().clone()) {
            for s in 0..2 {
                for e in 0..self.g[s].edges.len() {
                    let ed = &self.g[s].edges[e];
                    let (Some(b), Some(c)) = (&self.ebox[s][e], &ed.curve) else { continue };
                    if !meets(b, &(p, p), self.eps) || far_off(c, p, self.eps) {
                        continue;
                    }
                    let (d, t) = near_curve(c, ed.t0, ed.t1, p);
                    if d <= self.eps {
                        let v = self.shared(p)?;
                        self.cut(s, e, t, v);
                    }
                }
            }
        }
        Ok(())
    }

    /// The edge of face f nearest p: (distance, edge, parameter).
    fn nearest_edge(&self, s: usize, f: usize, p: P3, within: f64) -> Option<(f64, usize, f64)> {
        let mut best: Option<(f64, usize, f64)> = None;
        for &(e, _) in self.g[s].faces[f].wires.iter().flatten() {
            let (Some(b), Some(c)) = (&self.ebox[s][e], &self.g[s].edges[e].curve) else { continue };
            if !meets(b, &(p, p), within) || far_off(c, p, within) {
                continue;
            }
            let ed = &self.g[s].edges[e];
            let (d, t) = near_curve(c, ed.t0, ed.t1, p);
            if d <= within && best.map_or(true, |b| d < b.0) {
                best = Some((d, e, t));
            }
        }
        best
    }

    /// Corners of each solid on the edges and faces of the other.
    fn corners(&mut self) -> R<()> {
        let reach = grey() * self.eps;
        for s in 0..2 {
            let o = 1 - s;
            for v in 0..self.g[s].verts.len() {
                let id = self.own[s][v];
                if self.own[o].contains(&id) {
                    continue;
                }
                let p = self.v[id].p;
                let bp = (p, p);
                // What counts as on something for this one.
                let eps = self.eps.max(self.v[id].off);
                let reach = reach.max(eps);
                let mut done: Vec<usize> = Vec::new();
                for e in 0..self.g[o].edges.len() {
                    let ed = &self.g[o].edges[e];
                    let (Some(b), Some(c)) = (&self.ebox[o][e], &ed.curve) else { continue };
                    if !meets(b, &bp, reach) || far_off(c, p, reach) {
                        continue;
                    }
                    let (d, t) = near_curve(c, ed.t0, ed.t1, p);
                    if d <= eps {
                        self.cut(o, e, t, id);
                        self.v[id].both = true;
                        done.push(e);
                        continue;
                    }
                    if d <= reach {
                        note(|| format!("corner {v} of solid {s} {d:e} from edge {e} at {p:?} (eps {:e}, vertex {:e}, edge {:e})", self.eps, self.g[s].verts[v].tol, ed.tol));
                        return nearly(d, "a corner nearly on an edge");
                    }
                }
                // A face away from those edges, too, where the solid touches itself.
                for f in 0..self.g[o].faces.len() {
                    if !meets(&self.fbox[o][f], &bp, reach) || done.iter().any(|&e| self.ef[o][e].iter().any(|x| x.0 == f)) {
                        continue;
                    }
                    let d = off_surface(self.shape(o, f), p).unwrap().abs();
                    if d > reach || !done.is_empty() && d > eps {
                        continue;
                    }
                    if self.holds(o, f, p)?.is_some() {
                        if d > eps {
                            note(|| format!("corner {v} of solid {s} {d:e} from face {f} at {p:?} (eps {:e}, reach {reach:e})", self.eps));
                            return nearly(d, "a corner nearly on a face");
                        }
                        self.inner[o][f].push(id);
                        self.v[id].both = true;
                    }
                }
            }
        }
        Ok(())
    }

    /// Common corners on edges and faces that do not know them: a solid touches itself there.
    fn missed_corners(&mut self) {
        for v in 0..self.v.len() {
            if !self.v[v].both {
                continue;
            }
            let p = self.v[v].p;
            for s in 0..2 {
                for e in 0..self.g[s].edges.len() {
                    let ed = &self.g[s].edges[e];
                    let (Some(b), Some(c)) = (&self.ebox[s][e], &ed.curve) else { continue };
                    if !meets(b, &(p, p), self.eps) || far_off(c, p, self.eps) || self.cuts[s][e].iter().any(|x| x.1 == v || dist(self.v[x.1].p, p) <= 3.0 * self.eps) {
                        continue;
                    }
                    let (d, t) = near_curve(c, ed.t0, ed.t1, p);
                    if d <= self.eps {
                        self.cut(s, e, t, v);
                    }
                }
                for f in 0..self.g[s].faces.len() {
                    let face = &self.g[s].faces[f];
                    if !meets(&self.fbox[s][f], &(p, p), self.eps) || self.inner[s][f].contains(&v) || off_surface(self.shape(s, f), p).unwrap().abs() > self.eps {
                        continue;
                    }
                    if face.wires.iter().flatten().any(|x| self.cuts[s][x.0].iter().any(|c| c.1 == v)) {
                        continue;
                    }
                    if self.dom(s, f).is_ok_and(|d| matches!(d.holds(p), Some((true, _)))) {
                        self.inner[s][f].push(v);
                    }
                }
            }
        }
    }

    /// Where the two curves of one pair of faces (equal cylinders on crossing axes) cross on an edge
    /// that runs along one of them: the other one ends there.
    fn crossed_edges(&mut self) -> R<()> {
        let round = |s: &Surface| matches!(s, Surface::Cyl(..) | Surface::Cone(..));
        for fa in 0..self.g[0].faces.len() {
            for fb in 0..self.g[1].faces.len() {
                let (ba, bb) = (self.fbox[0][fa], self.fbox[1][fb]);
                let g = self.g;
                let (sa, sb) = (&g[0].faces[fa].surf, &g[1].faces[fb].surf);
                if !round(sa) || !round(sb) || !meets(&ba, &bb, self.eps) || matches!((sa, sb), (Surface::Cyl(_, p), Surface::Cyl(_, q)) if (p - q).abs() > 10.0 * self.eps) {
                    continue;
                }
                if same_surface(sa, sb, mul(add(ba.0, ba.1), 0.5), 0.5 * dist(ba.0, ba.1), self.eps)? {
                    continue;
                }
                let Ok(Meet::Curves(cs)) = surfaces_meet(self.dom(0, fa)?, self.dom(1, fb)?, ba, bb, self.eps, self.scale) else { continue };
                let [a @ Curve::Ellipse { .. }, b @ Curve::Ellipse { .. }] = cs.as_slice() else { continue };
                for (t, _) in curves_meet(a, (0.0, TAU), b, (0.0, TAU), self.eps)? {
                    let p = a.at(t);
                    let near = [(0, fa), (1, fb)].map(|(s, f)| self.nearest_edge(s, f, p, self.eps).filter(|x| x.0 <= self.eps));
                    if let [Some(x), Some(y)] = near {
                        let v = self.shared(p)?;
                        self.cut(0, x.1, x.2, v);
                        self.cut(1, y.1, y.2, v);
                    }
                }
            }
        }
        Ok(())
    }

    /// Corners of each solid on edges of its own: it touches itself there.
    fn own_corners(&mut self) {
        for s in 0..2 {
            for v in 0..self.g[s].verts.len() {
                let id = self.own[s][v];
                let p = self.v[id].p;
                for e in 0..self.g[s].edges.len() {
                    let ed = &self.g[s].edges[e];
                    let (Some(b), Some(c)) = (&self.ebox[s][e], &ed.curve) else { continue };
                    if !meets(b, &(p, p), self.eps) || far_off(c, p, self.eps) || self.cuts[s][e].iter().any(|x| x.1 == id || dist(self.v[x.1].p, p) <= 3.0 * self.eps) {
                        continue;
                    }
                    let (d, t) = near_curve(c, ed.t0, ed.t1, p);
                    if d <= 1e-9 * self.scale {
                        self.cut(s, e, t, id);
                    }
                }
            }
        }
    }

    /// Finds the pieces of one solid that lie in one place.
    fn doubles(&mut self, ps: &[Vec<Piece>; 2]) {
        for s in 0..2 {
            let mut at: FxMap<(usize, usize), Vec<usize>> = FxMap::default();
            self.first[s] = (0..ps[s].len()).collect();
            for (i, p) in ps[s].iter().enumerate() {
                let Some(c) = &self.g[s].edges[p.e].curve else { continue };
                let there = at.entry((p.v0.min(p.v1), p.v0.max(p.v1))).or_default();
                if let Some(&j) = there.iter().find(|&&j| self.first[s][j] == j && self.runs_along(s, &ps[s][j], c, p.t0, p.t1) == Ok(true)) {
                    self.first[s][i] = j;
                    let e = ps[s][j].e;
                    self.round[s].entry(j).or_insert_with(|| vec![e]).push(p.e);
                }
                there.push(i);
            }
        }
    }

    /// Where the edges of each solid meet the faces and edges of the other.
    fn crossings(&mut self) -> R<()> {
        let eps = self.eps;
        for s in 0..2 {
            let o = 1 - s;
            for e in 0..self.g[s].edges.len() {
                crate::budget::check("overlay")?;
                let ed = &self.g[s].edges[e];
                let (Some(be), Some(c)) = (self.ebox[s][e], &ed.curve) else { continue };
                for f in 0..self.g[o].faces.len() {
                    if !meets(&be, &self.fbox[o][f], grey() * eps) {
                        continue;
                    }
                    let (g, arc) = (self.g, self.arcs[o][f].clone());
                    let surf = arc.as_ref().unwrap_or(&g[o].faces[f].surf);
                    // Every distance to a freeform face is a search over it: not for an edge that never comes near.
                    if !crate::budget::env_on!("BZK_NO_CLEAR") && self.dom(o, f)?.clear_of(c, ed.t0, ed.t1, grey() * eps) {
                        continue;
                    }
                    let hits = match curve_hits(c, ed.t0, ed.t1, surf, eps)? {
                        Hits::At(h) => h,
                        Hits::All => {
                            // In the face's surface: it crosses the boundary there.
                            for k in 0..self.g[o].faces[f].wires.iter().map(|w| w.len()).sum() {
                                let e2 = self.g[o].faces[f].wires.iter().flatten().nth(k).unwrap().0;
                                self.edges_meet(s, e, e2)?;
                            }
                            continue;
                        }
                    };
                    for (t, touch) in hits {
                        let p = c.at(t);
                        // A touch is placed only to the root of the tolerance.
                        let reach = if touch {
                            let h = 1e-3 * (ed.t1 - ed.t0);
                            let bend = [t - h, t + h].iter().filter(|x| **x >= ed.t0 && **x <= ed.t1).map(|&x| off_surface(surf, c.at(x)).unwrap().abs()).fold(0.0, f64::max) / dist(c.at(t), c.at(t + h)).powi(2);
                            (3.0 * (eps / bend.max(1e-300)).sqrt()).min(1e-2 * self.scale)
                        } else {
                            grey() * eps
                        };
                        if let Some(&(_, v)) = self.cuts[s][e].iter().find(|x| dist(self.v[x.1].p, p) <= reach && self.v[x.1].both && off_surface(surf, self.v[x.1].p).unwrap().abs() <= 3.0 * eps && (touch || dist(self.v[x.1].p, p) <= 3.0 * eps)) {
                            // Known from another face; on this one too where the solid touches itself.
                            let known = self.inner[o][f].contains(&v) || self.g[o].faces[f].wires.iter().flatten().any(|x| self.cuts[o][x.0].iter().any(|c| c.1 == v));
                            if !known && matches!(self.dom(o, f)?.holds(self.v[v].p), Some((true, _))) {
                                self.inner[o][f].push(v);
                            }
                            continue;
                        }
                        if let Some((d, e2, _)) = self.nearest_edge(o, f, p, reach) {
                            if self.edges_meet(s, e, e2)? {
                                continue;
                            }
                            if d <= grey() * eps {
                                return nearly(d, "an edge passes close to another");
                            }
                        }
                        if self.holds(o, f, p)?.is_some() {
                            let v = self.shared(p)?;
                            self.cut(s, e, t, v);
                            if !self.inner[o][f].contains(&v) {
                                self.inner[o][f].push(v);
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Shares the vertices in which edge e of solid s meets edge e2 of the other; whether there are any.
    fn edges_meet(&mut self, s: usize, e: usize, e2: usize) -> R<bool> {
        let o = 1 - s;
        let (x, y) = (&self.g[s].edges[e], &self.g[o].edges[e2]);
        let (Some(a), Some(b)) = (&x.curve, &y.curve) else { return Ok(false) };
        let (Some(ba), Some(bb)) = (&self.ebox[s][e], &self.ebox[o][e2]) else { return Ok(false) };
        if !meets(ba, bb, grey() * self.eps) {
            return Ok(false);
        }
        let hits = curves_meet(a, (x.t0, x.t1), b, (y.t0, y.t1), self.eps)?;
        for &(t, u) in &hits {
            // At a place where they touch, a corner on both is nearer than the search tells.
            let known = self.cuts[s][e].iter().find(|c| self.cuts[o][e2].iter().any(|d| d.1 == c.1) && dist(self.v[c.1].p, a.at(t)) <= 1e-3 * self.scale && c.0 != t && dist(a.at(t), b.at(u)) <= self.eps && near_curve(b, y.t0, y.t1, a.at(0.5 * (c.0 + t))).0 <= self.eps);
            if known.is_some() {
                continue;
            }
            let v = self.shared(mul(add(a.at(t), b.at(u)), 0.5))?;
            self.cut(s, e, t, v);
            self.cut(o, e2, u, v);
        }
        Ok(!hits.is_empty())
    }

    fn pieces(&mut self, s: usize) -> R<Vec<Piece>> {
        let mut out = Vec::new();
        for e in 0..self.g[s].edges.len() {
            let ed = &self.g[s].edges[e];
            self.cuts[s][e].sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            for w in self.cuts[s][e].windows(2) {
                if ed.curve.is_none() {
                    if self.v[w[0].1].both && crate::budget::env_on!("BZK_NO_POLE_KEPT") {
                        return Err("overlay: contact at a pole".into());
                    }
                } else if w[0].1 == w[1].1 && self.cuts[s][e].len() > 2 {
                    return Err("overlay: an edge meets a place twice".into());
                }
                out.push(Piece { e, t0: w[0].0, t1: w[1].0, v0: w[0].1, v1: w[1].1, along: Along::Nothing, inside: None });
            }
        }
        Ok(out)
    }

    /// Whether a curve part runs along a piece of solid s with the same ends.
    fn runs_along(&self, s: usize, pc: &Piece, c: &Curve, t0: f64, t1: f64) -> R<bool> {
        let Some(d) = &self.g[s].edges[pc.e].curve else { return Ok(false) };
        let gap = |x: f64| near_curve(d, pc.t0, pc.t1, c.at(t0 + (t1 - t0) * x)).0;
        let m = gap(0.5);
        if m > grey() * self.eps {
            return Ok(false);
        }
        let w = gap(0.2).max(gap(0.83));
        // Only touching halfway.
        if w > grey() * self.eps && !crate::budget::env_on!("BZK_NO_HALFWAY") {
            return Ok(false);
        }
        if m.max(w) > 2.0 * self.eps {
            note(|| format!("edge {} of {s} {d:?} [{} {}] and {c:?} [{t0} {t1}]: {:e} {m:e} {:e} apart", pc.e, pc.t0, pc.t1, gap(0.2), gap(0.83)));
            return nearly(m.max(w) / 2.0, "two edges nearly along each other");
        }
        Ok(true)
    }

    /// Vertices of a face: on its boundary and inside.
    fn on_face(&self, s: usize, f: usize) -> Vec<usize> {
        let mut v: Vec<usize> = self.g[s].faces[f].wires.iter().flatten().flat_map(|&(e, _)| self.cuts[s][e].iter().map(|x| x.1)).chain(self.inner[s][f].iter().copied()).collect();
        v.sort_unstable();
        v.dedup();
        v
    }

    /// Finds what lies along each piece.
    fn contacts(&self, ps: &mut [Vec<Piece>; 2]) -> R<()> {
        let mut at: FxMap<(usize, usize), Vec<usize>> = FxMap::default();
        for (i, p) in ps[1].iter().enumerate() {
            at.entry((p.v0.min(p.v1), p.v0.max(p.v1))).or_default().push(i);
        }
        for i in 0..ps[0].len() {
            let p = ps[0][i].clone();
            let Some(c) = &self.g[0].edges[p.e].curve else { continue };
            for &j in at.get(&(p.v0.min(p.v1), p.v0.max(p.v1))).into_iter().flatten() {
                if self.runs_along(1, &ps[1][j], c, p.t0, p.t1)? {
                    ps[0][i].along = Along::Piece(j);
                    if !matches!(ps[1][j].along, Along::Piece(_)) {
                        ps[1][j].along = Along::Piece(self.first[0][i]);
                    }
                }
            }
        }
        for s in 0..2 {
            let o = 1 - s;
            let on: Vec<Vec<usize>> = (0..self.g[o].faces.len()).map(|f| self.on_face(o, f)).collect();
            for p in ps[s].iter_mut() {
                if p.along != Along::Nothing || !self.v[p.v0].both || !self.v[p.v1].both {
                    continue;
                }
                let Some(c) = &self.g[s].edges[p.e].curve else { continue };
                let m = c.at(0.5 * (p.t0 + p.t1));
                for f in 0..on.len() {
                    if on[f].binary_search(&p.v0).is_err() || on[f].binary_search(&p.v1).is_err() || !meets(&self.fbox[o][f], &(m, m), self.eps) {
                        continue;
                    }
                    let sf = self.shape(o, f);
                    let d = [0.5, 0.21, 0.77].iter().map(|x| off_surface(sf, c.at(p.t0 + (p.t1 - p.t0) * x)).unwrap().abs()).fold(0.0, f64::max);
                    if d > self.eps {
                        continue;
                    }
                    // By the first place on it that tells: the middle can lie where the face touches
                    // itself or an edge of the other solid.
                    let mut held = Err(String::new());
                    for x in PLACES {
                        held = self.holds(o, f, c.at(p.t0 + (p.t1 - p.t0) * x));
                        if held.is_ok() {
                            break;
                        }
                    }
                    if held?.is_some() {
                        p.along = Along::Face(f);
                        break;
                    }
                }
            }
        }
        Ok(())
    }

    /// New edges where two faces meet.
    fn sections(&mut self, ps: &[Vec<Piece>; 2]) -> R<Vec<Section>> {
        let mut at: [FxMap<(usize, usize), Vec<usize>>; 2] = Default::default();
        for s in 0..2 {
            for (i, p) in ps[s].iter().enumerate() {
                at[s].entry((p.v0.min(p.v1), p.v0.max(p.v1))).or_default().push(i);
            }
        }
        let taken = |x: &Self, f: [usize; 2], v0: usize, v1: usize, c: &Curve, t0: f64, t1: f64| -> R<bool> {
            for s in 0..2 {
                for &i in at[s].get(&(v0.min(v1), v0.max(v1))).into_iter().flatten() {
                    if x.runs_along(s, &ps[s][i], c, t0, t1)? {
                        // The face's cut there would need an edge of its own.
                        let here = x.round[s].get(&x.first[s][i]);
                        if !here.map_or(&[ps[s][i].e][..], |r| &r[..]).iter().any(|&e| x.ef[s][e].iter().any(|y| y.0 == f[s])) && !matches!(ps[s][i].along, Along::Face(o) if o == f[1 - s]) {
                            // Unless it does not run in the face at all: the edge bounds others there.
                            if !x.in_both(f[0], f[1], &mut PLACES.iter().map(|q| Ok(c.at(t0 + (t1 - t0) * q))))? {
                                return Ok(true);
                            }
                            note(|| {
                                let on: Vec<_> = x.ef[s][ps[s][i].e].iter().map(|y| (y.0, &x.g[s].faces[y.0].surf)).collect();
                                format!("touching itself: solid {s} edge {} {:?} -> {:?} of faces {on:?} along the cut of {f:?}, {:?} and {:?}", ps[s][i].e, x.v[v0].p, x.v[v1].p, x.g[0].faces[f[0]].surf, x.g[1].faces[f[1]].surf)
                            });
                            return Err("overlay: a solid touches itself along a cut".into());
                        }
                        return Ok(true);
                    }
                }
            }
            Ok(false)
        };
        let on: [Vec<Vec<usize>>; 2] = [0, 1].map(|s| (0..self.g[s].faces.len()).map(|f| self.on_face(s, f)).collect());
        let mut out = Vec::new();
        for fa in 0..self.g[0].faces.len() {
            for fb in 0..self.g[1].faces.len() {
                let (ba, bb) = (self.fbox[0][fa], self.fbox[1][fb]);
                if !meets(&ba, &bb, self.eps) {
                    continue;
                }
                let g = self.g;
                let (sa, sb) = (&g[0].faces[fa].surf, &g[1].faces[fb].surf);
                let c = mul(add(ba.0, ba.1), 0.5);
                if same_surface(sa, sb, c, 0.5 * dist(ba.0, ba.1), self.eps)? {
                    continue;
                }
                crate::budget::check("overlay")?;
                let cand: Vec<usize> = on[0][fa].iter().copied().filter(|v| on[1][fb].binary_search(v).is_ok()).collect();
                let flat = |s: &Surface| matches!(s, Surface::Plane(_));
                // Two planes meet in a line, which has no loops.
                if cand.len() < 2 && flat(sa) && flat(sb) {
                    continue;
                }
                if meets_along_edge(g[1], fb, sa, &self.fbox[0][fa], self.eps) || meets_along_edge(g[0], fa, sb, &self.fbox[1][fb], self.eps) {
                    continue;
                }
                match surfaces_meet(self.dom(0, fa)?, self.dom(1, fb)?, ba, bb, self.eps, self.scale)? {
                    Meet::Curves(cs) => self.along_curves(fa, fb, &cs, cand, &taken, &mut out)?,
                    Meet::Branches(cs) => self.along_branches(fa, fb, &cs, &cand, &taken, &mut out)?,
                }
            }
        }
        Ok(out)
    }

    /// How far a vertex on both faces may be from the curve in which they meet.
    fn slack(&self, sa: &Surface, sb: &Surface, v: usize) -> f64 {
        let (p, eps) = (self.v[v].p, self.eps.max(self.v[v].off));
        let n = |s: &Surface| {
            let uv = s.invert(p, None);
            unit(s.normal(uv[0], uv[1]))
        };
        let x = len(cross(n(sa), n(sb)));
        if x.is_finite() { 3.0 * eps / x.max(1e-3) } else { 3.0 * eps }
    }

    fn along_curves(&mut self, fa: usize, fb: usize, cs: &[Curve], mut cand: Vec<usize>, taken: &dyn Fn(&Self, [usize; 2], usize, usize, &Curve, f64, f64) -> R<bool>, out: &mut Vec<Section>) -> R<()> {
        let g = self.g;
        let (sa, sb) = (&g[0].faces[fa].surf, &g[1].faces[fb].surf);
        // Curves of one pair that cross each other (equal cylinders on crossing axes).
        for i in 0..cs.len() {
            for j in i + 1..cs.len() {
                if !matches!((&cs[i], &cs[j]), (Curve::Ellipse { .. }, Curve::Ellipse { .. })) {
                    continue;
                }
                for (t, _) in curves_meet(&cs[i], (0.0, TAU), &cs[j], (0.0, TAU), self.eps)? {
                    let p = cs[i].at(t);
                    if cand.iter().any(|&v| dist(self.v[v].p, p) <= 3.0 * self.eps) {
                        continue;
                    }
                    if self.in_both(fa, fb, &mut std::iter::once(Ok(p)))? {
                        let v = self.shared(p)?;
                        cand.push(v);
                    }
                }
            }
        }
        for c in cs {
            let per = c.period();
            let mut at: Vec<(f64, usize)> = Vec::new();
            for &v in &cand {
                let p = self.v[v].p;
                let mut t = c.project(p, None);
                let d = dist(c.at(t), p);
                if d > self.slack(sa, sb, v) {
                    continue;
                }
                if let Some(per) = per {
                    t = t.rem_euclid(per);
                }
                at.push((t, v));
            }
            at.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            let mut parts: Vec<(f64, f64, usize, usize)> = at.windows(2).map(|w| (w[0].0, w[1].0, w[0].1, w[1].1)).collect();
            if let Some(per) = per {
                match (at.first(), at.last()) {
                    (Some(a), Some(b)) => parts.push((b.0, a.0 + per, b.1, a.1)),
                    _ => {
                        // No vertex on it: all of it in both faces, or none.
                        if self.in_both(fa, fb, &mut PLACES.iter().map(|x| Ok(c.at(per * x))))? {
                            let v = self.shared(c.at(0.0))?;
                            parts.push((0.0, per, v, v));
                        }
                    }
                }
            }
            if crate::budget::env_on!("BZK_DEBUG_OVERLAY") {
                eprintln!("curve {fa}/{fb} {c:?}: vertices {:?} of {:?}", at, cand.iter().map(|&v| self.v[v].p).collect::<Vec<_>>());
            }
            for (t0, t1, v0, v1) in parts {
                if taken(self, [fa, fb], v0, v1, c, t0, t1)? {
                    continue;
                }
                if !self.in_both(fa, fb, &mut PLACES.iter().map(|x| Ok(c.at(t0 + (t1 - t0) * x))))? {
                    continue;
                }
                // (What a corner is off is the corner's, not the edge's.)
                let tol = [(t0, v0), (t1, v1)].iter().filter(|x| self.v[x.1].off == 0.0).map(|&(t, v)| dist(c.at(t), self.v[v].p)).fold(1e-7, f64::max);
                // A line's base point next to the piece.
                let (c, t0, t1) = match c {
                    Curve::Line { p, d } => (Curve::Line { p: add(*p, mul(*d, t0)), d: *d }, 0.0, t1 - t0),
                    c => (c.clone(), t0, t1),
                };
                out.push(Section { fa, fb, curve: c, t0, t1, v0, v1, pc: None, tol });
            }
        }
        Ok(())
    }

    /// Whether the faces' curve leaves vertex v in the direction of an edge of either face there.
    fn leaves_along_an_edge(&self, fa: usize, fb: usize, v: usize) -> bool {
        let p = self.v[v].p;
        let n = [(0, fa), (1, fb)].map(|(s, f)| {
            let sf = &self.g[s].faces[f].surf;
            let uv = sf.invert(p, None);
            unit(sf.normal(uv[0], uv[1]))
        });
        let t = unit(cross(n[0], n[1]));
        [(0, fa), (1, fb)].into_iter().any(|(s, f)| {
            self.g[s].faces[f].wires.iter().flatten().any(|&(e, _)| {
                let Some(c) = &self.g[s].edges[e].curve else { return false };
                self.cuts[s][e].iter().any(|x| x.1 == v && len(cross(unit(c.d1(x.0).1), t)) < 1e-2)
            })
        })
    }

    fn along_branches(&mut self, fa: usize, fb: usize, cs: &[crate::gxsect::Comp], cand: &[usize], taken: &dyn Fn(&Self, [usize; 2], usize, usize, &Curve, f64, f64) -> R<bool>, out: &mut Vec<Section>) -> R<()> {
        let g = self.g;
        let (sa, sb) = (&g[0].faces[fa].surf, &g[1].faces[fb].surf);
        let scale = self.scale;
        // Each vertex on the nearest branch: (place among the samples, vertex).
        let mut at: Vec<Vec<(f64, usize)>> = vec![Vec::new(); cs.len()];
        // Where the surfaces touch inside both faces the curve crosses itself: a corner of the
        // result that no edge gives.
        let mut cand = cand.to_vec();
        for c in cs.iter().filter(|c| !c.closed) {
            for x in [&c.pts[0], &c.pts[c.pts.len() - 1]] {
                let (na, nb) = (sa.normal(x.1[0], x.1[1]), sb.normal(x.2[0], x.2[1]));
                if len(cross(na, nb)) < 1e-6 && !cand.iter().any(|&v| dist(self.v[v].p, x.0) <= self.slack(sa, sb, v)) && self.touch_inside(fa, fb, x.0)? {
                    let v = self.shared(x.0)?;
                    cand.push(v);
                }
            }
        }
        for &v in &cand {
            let p = self.v[v].p;
            let mut best = (f64::INFINITY, 0, 0.0, 0.0);
            let mut each = vec![(f64::INFINITY, 0.0); cs.len()];
            for (i, c) in cs.iter().enumerate() {
                let m = c.pts.len();
                for k in 0..if c.closed { m } else { m - 1 } {
                    let (x, y) = (c.pts[k].0, c.pts[(k + 1) % m].0);
                    let d = sub(y, x);
                    let l = dot(d, d);
                    let t = if l > 0.0 { (dot(sub(p, x), d) / l).clamp(0.0, 1.0) } else { 0.0 };
                    let r = dist(add(x, mul(d, t)), p);
                    if r < each[i].0 {
                        each[i] = (r, k as f64 + t);
                    }
                    if r < best.0 {
                        best = (r, i, k as f64 + t, l.sqrt());
                    }
                }
            }
            if best.0.is_infinite() {
                continue;
            }
            // Off the chord by no more than the branch bends between two samples.
            if best.0 > self.slack(sa, sb, v) + 0.25 * best.3 {
                if ends_in(sa, sb, p, self.slack(sa, sb, v)) {
                    continue;
                }
                note(|| format!("vertex {v} {p:?} on faces {fa}/{fb} is {:e} off their branches (step {:e}): {sa:?} and {sb:?}, branches {:?}", best.0, best.3, cs.iter().map(|c| (c.pts.len(), c.pts[0].0, c.pts[c.pts.len() - 1].0)).collect::<Vec<_>>()));
                return Err("overlay: a vertex off the curve in which its faces meet".into());
            }
            // A branch is given in parts where it leaves the box of parameters or crosses another:
            // the vertex can be the end of several. Where the surfaces touch, two go through it.
            let crossing = flatness(sa, sb, p) < 1e-6 && !crate::budget::env_on!("BZK_NO_CROSSING_BRANCHES");
            for (i, c) in cs.iter().enumerate() {
                let last = c.pts.len() - 1;
                let near = |k: usize| !c.closed && (dist(c.pts[k].0, p) <= self.slack(sa, sb, v) || runs_into(sa, sb, c, k == last, p, scale));
                if near(0) {
                    at[i].push((0.0, v));
                }
                if near(last) {
                    at[i].push((last as f64, v));
                }
                if i == best.1 && !near(0) && !near(last) {
                    at[i].push((best.2, v));
                } else if crossing && !near(0) && !near(last) && each[i].0 <= 10.0 * self.eps {
                    at[i].push((each[i].1, v));
                }
            }
        }
        if crate::budget::env_on!("BZK_DEBUG_OVERLAY") {
            for (i, c) in cs.iter().enumerate() {
                eprintln!("branch {fa}/{fb}: {} samples, closed {}, {:?} .. {:?} .. {:?}, vertices {:?}", c.pts.len(), c.closed, c.pts[0].0, c.pts[c.pts.len() / 2].0, c.pts[c.pts.len() - 1].0, at[i].iter().map(|x| (x.0, self.v[x.1].p)).collect::<Vec<_>>());
            }
        }
        for (i, c) in cs.iter().enumerate() {
            let m = c.pts.len();
            let mut list = std::mem::take(&mut at[i]);
            list.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            // The point at a place, on both surfaces.
            let point = |me: &Self, x: f64| -> R<P3> {
                let k = x.floor() as usize;
                let (a, b) = (&c.pts[k % m], &c.pts[(k + 1) % m]);
                if x == x.floor() {
                    return Ok(a.0);
                }
                let q = add(a.0, mul(sub(b.0, a.0), x - x.floor()));
                let d = sub(b.0, a.0);
                if len(d) < 1e-12 * scale {
                    return Ok(a.0);
                }
                surf_surf(sa, sb, me.dom(0, fa)?.foot(q, None), me.dom(1, fb)?.foot(q, None), q, unit(d), scale).map(|r| r.2).ok_or_else(|| "overlay: a branch that cannot be followed".into())
            };
            let mut parts: Vec<(f64, f64, usize, usize)> = list.windows(2).map(|w| (w[0].0, w[1].0, w[0].1, w[1].1)).collect();
            if c.closed {
                match (list.first(), list.last()) {
                    (Some(a), Some(b)) => parts.push((b.0, a.0 + m as f64, b.1, a.1)),
                    _ => {
                        if self.in_both(fa, fb, &mut PLACES.iter().map(|x| point(self, m as f64 * x)))? {
                            let v = self.shared(c.pts[0].0)?;
                            parts.push((0.0, m as f64, v, v));
                        }
                    }
                }
            }
            for (t0, t1, v0, v1) in parts {
                // A sample if there is one: exact also where the surfaces are tangent.
                let at_sample = (0.5 * (t0 + t1)).round();
                let mid = point(self, if at_sample > t0 + 0.25 && at_sample < t1 - 0.25 { at_sample } else { 0.5 * (t0 + t1) })?;
                // Along an edge already there: by a short chord at the middle.
                let chord = Curve::Line { p: mid, d: [1.0, 0.0, 0.0] };
                if taken(self, [fa, fb], v0, v1, &chord, 0.0, 0.0)? {
                    continue;
                }
                if !self.in_both(fa, fb, &mut PLACES.iter().map(|x| point(self, t0 + (t1 - t0) * x)))? {
                    continue;
                }
                // From the corner itself, or from the curve beside it where the faces miss the corner.
                let end = |t: f64, v: usize| if self.v[v].off > 0.0 { point(self, t) } else { Ok(self.v[v].p) };
                let mut ps = vec![end(t0, v0)?];
                for k in t0.floor() as usize + 1..t1.ceil() as usize {
                    ps.push(c.pts[k % m].0);
                }
                ps.push(end(t1, v1)?);
                // No sample right beside another, nor within the reach of a corner known less well
                // (it could lie behind it).
                let step = 1e-6 * scale;
                let [r0, r1] = [v0, v1].map(|v| if self.v[v].off > 0.0 { step } else { step.max(10.0 * self.v[v].tol) });
                let last = ps.len() - 1;
                let (p0, p1) = (ps[0], ps[last]);
                let mut q = vec![p0];
                for &p in &ps[1..last] {
                    if dist(p, q[q.len() - 1]) > step && dist(p, p0) > r0 && dist(p, p1) > r1 {
                        q.push(p);
                    }
                }
                if q.len() == 1 {
                    q.push(mid);
                }
                q.push(p1);
                // Beside an edge that starts in the same direction the curve must be right to far
                // less than the tolerance, or the two cross: samples closing in on the vertex.
                let mut fine = false;
                for end in 0..2 {
                    let v = [v0, v1][end];
                    if !self.leaves_along_an_edge(fa, fb, v) {
                        continue;
                    }
                    fine = true;
                    for _ in 0..5 {
                        let (i, j) = if end == 0 { (0, 1) } else { (q.len() - 1, q.len() - 2) };
                        let d = sub(q[j], q[i]);
                        if len(d) < 1e-5 * scale {
                            break;
                        }
                        let m = add(q[i], mul(d, 0.25));
                        let Some(r) = surf_surf(sa, sb, self.dom(0, fa)?.foot(m, None), self.dom(1, fb)?.foot(m, None), m, unit(d), scale) else { break };
                        q.insert(i.max(j), r.2);
                    }
                }
                if crate::budget::env_on!("BZK_DEBUG_OVERLAY") {
                    let n = q.len();
                    eprintln!("samples {fa}/{fb} {t0} .. {t1}: {n}, first {:?} last {:?}", &q[..n.min(5)], &q[n.saturating_sub(5)..]);
                }
                let mut xs: Vec<XS> = Vec::new();
                for k in 0..q.len() {
                    let (ua, ub) = match xs.last() {
                        Some(x) => (self.dom(0, fa)?.foot(q[k], Some(x.ua)), self.dom(1, fb)?.foot(q[k], Some(x.ub))),
                        None => (self.dom(0, fa)?.foot(q[k], None), self.dom(1, fb)?.foot(q[k], None)),
                    };
                    let along = sub(q[(k + 1).min(q.len() - 1)], q[k.saturating_sub(1)]);
                    // Where the faces touch, the direction is found below.
                    let t = xtangent(sa, sb, ua, ub).unwrap_or([0.0; 3]);
                    xs.push(XS { p: q[k], ua, ub, d: if dot(t, along) < 0.0 { mul(t, -1.0) } else { t } });
                }
                let m = xs.len();
                if m < 3 || xs[1..m - 1].iter().any(|x| dot(x.d, x.d) < 0.5) {
                    if xs.iter().any(|x| dot(x.d, x.d) < 0.5) {
                        return Err("overlay: faces tangent along their curve".into());
                    }
                }
                // At an end where the faces touch, as on a circle through it and the next sample.
                for (e, n) in [(0, 1), (m - 1, m - 2)] {
                    if dot(xs[e].d, xs[e].d) < 0.5 {
                        let u = unit(sub(xs[e].p, xs[n].p));
                        xs[e].d = unit(sub(mul(u, 2.0 * dot(u, xs[n].d)), xs[n].d));
                    }
                }
                KEEP_SAMPLES.with(|k| k.set(fine));
                let x = build_edge(sa, sb, xs, if fine { 1e-10 * scale } else { 1e-7 }, scale);
                KEEP_SAMPLES.with(|k| k.set(false));
                let x = x?;
                out.push(Section { fa, fb, curve: x.curve, t0: 0.0, t1: x.t1, v0, v1, pc: Some((x.pa, x.pb)), tol: (1.5 * x.dev).max(1e-7) });
                if crate::budget::env_on!("BZK_DEBUG_OVERLAY") {
                    let x = out.last().unwrap();
                    let n = 400;
                    let turns = (1..n).filter(|&i| dot(x.curve.d1(x.t1 * i as f64 / n as f64).1, x.curve.d1(x.t1 * (i - 1) as f64 / n as f64).1) < 0.0).count();
                    eprintln!("branch section {fa}/{fb} {t0} .. {t1}: vertex tolerances {:e} {:e}, turns back {turns}", self.v[v0].tol, self.v[v1].tol);
                }
            }
        }
        Ok(())
    }

    /// Inside or outside the other solid, for each piece away from its boundary: pieces that meet
    /// away from it are on one side.
    fn sides(&self, s: usize, ps: &mut [Piece], rays: &mut Option<RayClass<'a>>) -> R<()> {
        let mut root: Vec<usize> = (0..self.v.len()).collect();
        fn find(r: &mut [usize], mut x: usize) -> usize {
            while r[x] != x {
                r[x] = r[r[x]];
                x = r[x];
            }
            x
        }
        for p in ps.iter().filter(|p| p.along == Along::Nothing && !self.v[p.v0].both && !self.v[p.v1].both) {
            let (a, b) = (find(&mut root, p.v0), find(&mut root, p.v1));
            root[a] = b;
        }
        let mut known: FxMap<usize, bool> = FxMap::default();
        for p in ps.iter_mut().filter(|p| p.along == Along::Nothing) {
            if self.g[s].edges[p.e].curve.is_none() && self.v[p.v0].both {
                continue; // told by the edges next to it
            }
            let free = [p.v0, p.v1].into_iter().find(|&v| !self.v[v].both).map(|v| find(&mut root, v));
            if let Some(&i) = free.as_ref().and_then(|r| known.get(r)) {
                p.inside = Some(i);
                continue;
            }
            let at = |x: f64| match &self.g[s].edges[p.e].curve {
                Some(c) => c.at(p.t0 + (p.t1 - p.t0) * x),
                None => self.v[p.v0].p,
            };
            let o = self.g[1 - s];
            // Beyond the other solid's box it is outside.
            let m = at(0.5);
            let apart = !self.fbox[1 - s].iter().any(|b| meets(b, &(m, m), 0.0)) && {
                let all = self.fbox[1 - s].iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |a, b| (std::array::from_fn(|k| a.0[k].min(b.0[k])), std::array::from_fn(|k| a.1[k].max(b.1[k]))));
                !meets(&all, &(m, m), 0.0)
            };
            let i = if apart {
                false
            } else {
                if rays.is_none() {
                    *rays = Some(RayClass::new(o, self.scale).ok_or("overlay: no rays")?);
                }
                [0.5, 0.37, 0.71, 0.19, 0.86].iter().find_map(|&x| rays.as_ref().unwrap().inside_near(at(x), self.eps)).ok_or_else(|| {
                    note(|| format!("not classified: solid {s} edge {} {:?} .. {:?}", p.e, at(0.0), at(1.0)));
                    "overlay: a piece not classified"
                })?
            };
            p.inside = Some(i);
            if let Some(r) = free {
                known.insert(r, i);
            }
        }
        Ok(())
    }

    /// Where a side of a face (surface `sf`, going in the direction w from p across the tangent t, outward
    /// normal nf there) lies against what of solid o is at p. h: a length small against every radius.
    fn side_of(&self, o: usize, at: Side, p: P3, t: P3, sf: &Surface, w: P3, nf: P3, h: f64) -> R<Loc> {
        let r = self.side_at(o, at, p, t, sf, w, nf, h);
        let mut near = self.side_at(o, at, p, t, sf, w, nf, 0.25 * h);
        // Beside a very short piece the smaller step can be below what the arithmetic tells
        // (where faces touch the distance falls with its square): two steps have to agree all the same.
        if r.is_ok() && near.is_err() && !crate::budget::env_on!("BZK_NO_WIDER_STEP") {
            near = self.side_at(o, at, p, t, sf, w, nf, 4.0 * h);
        }
        if r.is_err() || r != near {
            note(|| format!("side of {sf:?} at {p:?} going {w:?} against {at:?} {:?} of solid {o}: {r:?}, {near:?} (h {h:e})", match at { Side::Face(f) => vec![&self.g[o].faces[f].surf], Side::Edge(e, _) => self.ef[o][e].iter().map(|x| &self.g[o].faces[x.0].surf).collect() }));
            return r.and(near).and(Err("overlay: faces too flat to each other".into()));
        }
        r
    }

    fn side_at(&self, o: usize, at: Side, p: P3, t: P3, sf: &Surface, w: P3, nf: P3, h: f64) -> R<Loc> {
        let g = self.g[o];
        let x = {
            let q = add(p, mul(w, h));
            let uv = sf.invert(q, None);
            sf.at(uv[0], uv[1])
        };
        let least = (1e-11 * self.scale).max(1e-12);
        // Outward distance of x from a face's surface.
        let out = |f: usize, n: P3| {
            let s = &g.faces[f].surf;
            let up = off_surface(s, add(p, mul(n, h))).unwrap() > 0.0;
            let d = off_surface(s, x).unwrap() - off_surface(s, p).unwrap();
            if up { d } else { -d }
        };
        // Over a stretch along which a turn would show against the accuracy.
        let same = |f: usize| same_surface(sf, &g.faces[f].surf, p, (10.0 * h).max(1e4 * self.eps), self.eps);
        let alike = |n: P3| if dot(nf, n) > 0.0 { Loc::Same } else { Loc::Opp };
        let by = |d: f64| if d > least { Ok(Loc::Out) } else if d < -least { Ok(Loc::In) } else { Err("overlay: faces too flat to each other".to_string()) };
        match at {
            Side::Face(f) => {
                let s = &g.faces[f].surf;
                let n = out_normal(&g.faces[f], s.invert(p, None));
                if same(f)? { Ok(alike(n)) } else { by(out(f, n)) }
            }
            Side::Edge(e, i) if self.round[o].contains_key(&i) => {
                // The solid touches itself there: by the faces next to w round the edge.
                let c = g.edges[e].curve.as_ref().ok_or("overlay: contact at a pole")?;
                let te = unit(c.d1(near_curve(c, g.edges[e].t0, g.edges[e].t1, p).1).1);
                let wb = bent(sf, p, te, w, h);
                let mut r: Vec<(f64, P3, P3, usize)> = Vec::new();
                for &e in &self.round[o][&i] {
                    let ed = &g.edges[e];
                    let c = ed.curve.as_ref().ok_or("overlay: contact at a pole")?;
                    let t = unit(c.d1(near_curve(c, ed.t0, ed.t1, p).1).1);
                    for &(f, fw) in &self.ef[o][e] {
                        let (wf, n) = into_face(g, f, p, t, fw);
                        // From w on.
                        let b = bent(&g.faces[f].surf, p, te, wf, h);
                        r.push((dot(b, cross(te, wb)).atan2(dot(b, wb)).rem_euclid(TAU), wf, n, f));
                    }
                }
                for x in &r {
                    if dot(w, x.1) > 0.9 && same(x.3)? {
                        return Ok(alike(x.2));
                    }
                }
                let x = r.iter().min_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
                if x.0 < FLAT || r.iter().any(|y| y.0 > TAU - FLAT || (y.0 != x.0 && y.0 - x.0 < FLAT)) {
                    return Err("overlay: faces too flat to each other".into());
                }
                Ok(if dot(x.2, cross(te, x.1)) < 0.0 { Loc::Out } else { Loc::In })
            }
            Side::Edge(e, _) => {
                let inc = &self.ef[o][e];
                if inc.len() != 2 {
                    note(|| format!("edge {e} of solid {o} used by {inc:?}"));
                    return Err("overlay: an edge not used by two faces".into());
                }
                let c = g.edges[e].curve.as_ref().ok_or("overlay: contact at a pole")?;
                let te = unit(c.d1(near_curve(c, g.edges[e].t0, g.edges[e].t1, p).1).1);
                let _ = t;
                let f = [0, 1].map(|i| inc[i].0);
                let fs = [0, 1].map(|i| into_face(g, inc[i].0, p, te, inc[i].1));
                for i in 0..2 {
                    if dot(w, fs[i].0) > 0.9 && same(f[i])? {
                        return Ok(alike(fs[i].1));
                    }
                }
                let d = [0, 1].map(|i| out(f[i], fs[i].1));
                if len(cross(fs[0].1, fs[1].1)) < 1e-6 {
                    if dot(fs[0].1, fs[1].1) < 0.0 {
                        // A cusp: the faces leave the edge in one direction and part in their
                        // curvature, with the solid or a gap between them.
                        let s0 = &g.faces[f[0]].surf;
                        let y = {
                            let uv = s0.invert(add(p, mul(fs[0].0, h)), None);
                            s0.at(uv[0], uv[1])
                        };
                        let s1 = &g.faces[f[1]].surf;
                        let up = off_surface(s1, add(p, mul(fs[1].1, h))).unwrap() > 0.0;
                        let q = off_surface(s1, y).unwrap() - off_surface(s1, p).unwrap();
                        let gap = by(if up { q } else { -q })? == Loc::Out;
                        if dot(w, fs[0].0) <= 1e-9 {
                            return Ok(if gap { Loc::In } else { Loc::Out });
                        }
                        let (a, b) = (by(d[0])? == Loc::In, by(d[1])? == Loc::In);
                        return Ok(if if gap { a || b } else { a && b } { Loc::In } else { Loc::Out });
                    }
                    // One smooth face there: by the nearer of its halves.
                    return by(d[if dot(w, fs[0].0) >= dot(w, fs[1].0) { 0 } else { 1 }]);
                }
                let neg = |i: usize| -> R<bool> {
                    // Along the face continued beyond the edge the other face tells.
                    if d[i].abs() <= least && dot(w, fs[i].0) > 0.0 {
                        return Err("overlay: faces too flat to each other".into());
                    }
                    Ok(d[i] < -least)
                };
                let (a, b) = (neg(0)?, neg(1)?);
                let inside = if dot(fs[0].0, fs[1].1) < 0.0 { a && b } else { a || b };
                Ok(if inside { Loc::In } else { Loc::Out })
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
enum Side {
    Face(usize),
    /// An edge, and the first piece in that place.
    Edge(usize, usize),
}

/// A kept side of a piece on a face.
#[derive(Clone)]
struct Kept {
    s: usize,
    f: usize,
    /// Which edge of the result, before copies are made.
    id: usize,
    /// Along the result edge's curve.
    fw: bool,
    /// Into the face, and its outward normal in the result.
    w: P3,
    n: P3,
    /// Parameters at the middle of the edge.
    uv: P2,
    copy: usize,
    /// Of an edge in a pole: its parameters, where it is parted.
    part: Option<(f64, f64)>,
}

/// Where in a pole's edge (parameter curve pc over r) a curve of the face ends that comes from b to a.
fn into_pole(sf: &Surface, c: &Curve, a: f64, b: f64, pc: &PCurve, r: (f64, f64)) -> Option<f64> {
    let (p, q) = (pc.at(r.0), pc.at(r.1));
    let d = [q[0] - p[0], q[1] - p[1]];
    let l = d[0] * d[0] + d[1] * d[1];
    let along = |x: f64| {
        let uv = sf.invert(c.at(a + (b - a) * x), None);
        // Whole turns on or back into the edge's range.
        let turns = |w: Option<f64>| w.map_or(vec![0.0], |w| vec![0.0, w, -w]);
        let at = |k: f64, m: f64| ((uv[0] + k - p[0]) * d[0] + (uv[1] + m - p[1]) * d[1]) / l;
        turns(sf.uperiod()).into_iter().flat_map(|k| turns(sf.vperiod()).into_iter().map(move |m| (k, m))).map(|(k, m)| at(k, m)).min_by(|x, y| (x - 0.5).abs().total_cmp(&(y - 0.5).abs()))
    };
    // From two places close to it, straight on.
    let (x, y) = (along(1e-3)?, along(2e-3)?);
    let t = 2.0 * x - y;
    (l > 0.0 && (x - y).abs() < 0.05 && t > -1e-6 && t < 1.0 + 1e-6).then(|| r.0 + (r.1 - r.0) * t.clamp(0.0, 1.0))
}

/// `free`: also where freeform faces are met, which takes longer.
pub(super) fn boolean(a: &GBrep, b: &GBrep, ops: &[BoolOp], scale: f64, free: bool) -> R<Vec<BooleanResult>> {
    if !on() {
        return Err("overlay: off".into());
    }
    let r = attempt(a, b, ops, scale, free, 1.0);
    // Contact written more coarsely than it is told from crossing: where nothing is decided between
    // the two, once more with what is nearly in one place taken for one place.
    match r {
        Err(e) if COARSER.iter().any(|x| e.contains(x)) && !crate::budget::env_on!("BZK_NO_COARSER") => {
            note(|| format!("{e}: once more, coarser"));
            let x = match attempt(a, b, ops, scale, free, WIDE) {
                Err(x) => x,
                r => return r,
            };
            note(|| format!("coarser: {x}"));
            if x.contains("time budget") {
                return Err(x);
            }
            // Not in one place that way either: apart then, if by some times what the solids are
            // known to. The parts of an assembly stand a little off each other by numbers of their
            // own: then what was nearly in one place is, as far as it takes and no farther.
            if crate::budget::env_on!("BZK_NO_NARROW_GREY") {
                return Err(e);
            }
            let mut least = 0.0;
            for k in 0..6 {
                WANTED.with(|x| x.set(0.0));
                GREY.with(|g| g.set(NARROW));
                LEAST.with(|x| x.set(least));
                let r = attempt(a, b, ops, scale, free, if k == 0 { 1.0 } else { WIDE });
                GREY.with(|g| g.set(WIDE));
                LEAST.with(|x| x.set(0.0));
                let x = match r {
                    Err(x) if x.contains("time budget") => return Err(x),
                    Err(x) => x,
                    r => return r,
                };
                let more = 1.3 * WANTED.with(|x| x.get());
                note(|| format!("narrower, {least:e} in one place: {x}"));
                if more <= least || more > 1e-4 * scale || !COARSER.iter().any(|y| x.contains(y)) || crate::budget::env_on!("BZK_NO_BETWEEN") {
                    break;
                }
                least = more;
            }
            Err(e)
        }
        r => r,
    }
}

const NARROW: f64 = 4.0;
const COARSER: [&str; 6] = ["nearly along each other", "passes close", "nearly on", "nearly in one place", "nearly meet", "not precise enough"];

thread_local! {
    /// Places where faces touch on an edge, found by the attempts so far.
    static TOUCH: std::cell::RefCell<Vec<P3>> = const { std::cell::RefCell::new(Vec::new()) };
}

fn attempt(a: &GBrep, b: &GBrep, ops: &[BoolOp], scale: f64, free: bool, coarser: f64) -> R<Vec<BooleanResult>> {
    TOUCH.with(|t| t.borrow_mut().clear());
    loop {
        let n = TOUCH.with(|t| t.borrow().len());
        let r = attempt_with(a, b, ops, scale, free, coarser);
        let m = TOUCH.with(|t| t.borrow().len());
        if r.is_ok() || m == n || m > 16 {
            return r;
        }
        note(|| format!("once more with a corner where faces touch at {:?}", TOUCH.with(|t| t.borrow().last().copied())));
    }
}

fn attempt_with(a: &GBrep, b: &GBrep, ops: &[BoolOp], scale: f64, free: bool, coarser: f64) -> R<Vec<BooleanResult>> {
    let mut o = Overlay::new(a, b, scale, free, coarser)?;
    let t0 = std::time::Instant::now();
    let lap = |what: &str| note(|| format!("{what} after {:.1} ms", t0.elapsed().as_secs_f64() * 1e3));
    o.own_corners();
    lap("own corners");
    o.corners()?;
    lap("corners");
    o.crossings()?;
    lap("crossings");
    o.crossed_edges()?;
    lap("crossed edges");
    o.touched_edges()?;
    lap("touched edges");
    o.missed_corners();
    o.parted_where_loose()?;
    lap("loose corners");
    let mut ps = [o.pieces(0)?, o.pieces(1)?];
    o.doubles(&ps);
    lap("pieces");
    o.contacts(&mut ps)?;
    lap("contacts");
    let secs = o.sections(&ps)?;
    lap("sections");
    crate::budget::check("boolean")?;
    let mut rays = [None, None];
    for s in 0..2 {
        o.sides(s, &mut ps[s], &mut rays[1 - s])?;
    }
    note(|| format!("{} vertices, {} + {} pieces, {} sections", o.v.len(), ps[0].len(), ps[1].len(), secs.len()));
    if crate::budget::env_on!("BZK_DEBUG_OVERLAY") {
        for s in 0..2 {
            for p in &ps[s] {
                eprintln!("piece of {s}: edge {} {:?} -> {:?} {:?} inside {:?} faces {:?}", p.e, o.v[p.v0].p, o.v[p.v1].p, p.along, p.inside, o.ef[s][p.e]);
            }
        }
        for x in &secs {
            eprintln!("section {}/{} {:?} -> {:?}", x.fa, x.fb, o.v[x.v0].p, o.v[x.v1].p);
        }
    }
    ops.iter().map(|&op| result(&o, &ps, &secs, op)).collect()
}

/// The result edges: pieces of a, pieces of b (its own number where one of a runs along it), sections.
fn result(o: &Overlay, ps: &[Vec<Piece>; 2], secs: &[Section], op: BoolOp) -> R<BooleanResult> {
    let scale = o.scale;
    let (na, nb) = (ps[0].len(), ps[1].len());
    let id_of = |s: usize, i: usize| match (s, ps[s][i].along) {
        (0, _) => o.first[0][i],
        (_, Along::Piece(j)) => o.first[0][j],
        _ => na + o.first[1][i],
    };
    let curve_of = |id: usize| -> (Option<&Curve>, f64, f64, usize, usize) {
        if id < na + nb {
            let (s, p) = if id < na { (0, &ps[0][id]) } else { (1, &ps[1][id - na]) };
            (o.g[s].edges[p.e].curve.as_ref(), p.t0, p.t1, p.v0, p.v1)
        } else {
            let x = &secs[id - na - nb];
            (Some(&x.curve), x.t0, x.t1, x.v0, x.v1)
        }
    };
    let least = [0, 1].map(|s| o.g[s].faces.iter().map(|f| radius(&f.surf)).fold(f64::INFINITY, f64::min));
    let small = |t0: f64, t1: f64, c: &Curve| 1e-2 * least[0].min(least[1]).min(dist(c.at(t0), c.at(0.5 * (t0 + t1)))).min(0.1 * scale);
    // Pieces and sections across each face.
    let mut across: [Vec<Vec<(usize, Side)>>; 2] = [vec![Vec::new(); o.g[0].faces.len()], vec![Vec::new(); o.g[1].faces.len()]];
    for s in 0..2 {
        for (i, p) in ps[s].iter().enumerate() {
            if let Along::Face(f) = p.along {
                if o.first[s][i] != i {
                    continue;
                }
                across[1 - s][f].push((id_of(s, i), Side::Edge(p.e, i)));
            }
        }
    }
    for (k, x) in secs.iter().enumerate() {
        across[0][x.fa].push((na + nb + k, Side::Face(x.fb)));
        across[1][x.fb].push((na + nb + k, Side::Face(x.fa)));
    }
    let mut by_edge: [Vec<Vec<usize>>; 2] = [vec![Vec::new(); o.g[0].edges.len()], vec![Vec::new(); o.g[1].edges.len()]];
    for s in 0..2 {
        for (i, p) in ps[s].iter().enumerate() {
            by_edge[s][p.e].push(i);
        }
    }
    let mut kept: Vec<Kept> = Vec::new();
    let mut whole: Vec<Kept> = Vec::new();
    for s in 0..2 {
        let g = o.g[s];
        let turn = if s == 1 && op == BoolOp::Cut { -1.0 } else { 1.0 };
        for (fi, f) in g.faces.iter().enumerate() {
            for &(e, fw) in f.wires.iter().flatten() {
                let ed = &g.edges[e];
                for &i in &by_edge[s][e] {
                    let p = &ps[s][i];
                    let tm = 0.5 * (p.t0 + p.t1);
                    let pcs = ed.pcs.iter().find(|x| x.0 == fi);
                    let Some(c) = &ed.curve else {
                        if o.v[p.v0].both {
                            continue;
                        }
                        let (_, p1, p2) = pcs.ok_or("overlay: an edge without its parameter curve")?;
                        let pc = if !fw && p2.is_some() { p2.as_ref().unwrap() } else { p1 };
                        if keeps(s, op, if p.inside == Some(true) { Loc::In } else { Loc::Out }) {
                            kept.push(Kept { s, f: fi, id: id_of(s, i), fw, w: [0.0; 3], n: [0.0; 3], uv: pc.at(tm), copy: 0, part: None });
                        }
                        continue;
                    };
                    let (m, d) = c.d1(tm);
                    let t = unit(d);
                    let (w, n) = into_face(g, fi, m, t, fw);
                    let side = match p.along {
                        Along::Nothing => None,
                        Along::Face(x) => Some(Side::Face(x)),
                        Along::Piece(j) => Some(Side::Edge(ps[1 - s][j].e, o.first[1 - s][j])),
                    };
                    let loc = match side {
                        None => if p.inside == Some(true) { Loc::In } else { Loc::Out },
                        Some(x) => o.side_of(1 - s, x, m, t, &f.surf, w, n, small(p.t0, p.t1, c))?,
                    };
                    if !keeps(s, op, loc) {
                        continue;
                    }
                    let uv = match (&f.surf, pcs) {
                        (Surface::Plane(ax), _) => local2(ax, m),
                        (_, Some((_, p1, p2))) => if !fw && p2.is_some() { p2.as_ref().unwrap().at(tm) } else { p1.at(tm) },
                        _ => return Err("overlay: an edge without its parameter curve".into()),
                    };
                    // In the direction of the result edge.
                    let id = id_of(s, i);
                    let along = id == if s == 0 { i } else { na + i } || {
                        let (ca, a0, a1, ..) = curve_of(id);
                        let ca = ca.ok_or("overlay: contact at a pole")?;
                        dot(ca.d1(near_curve(ca, a0, a1, m).1).1, d) > 0.0
                    };
                    kept.push(Kept { s, f: fi, id, fw: fw == along, w, n: mul(n, turn), uv, copy: 0, part: None });
                }
            }
            for &(id, side) in &across[s][fi] {
                let (c, t0, t1, ..) = curve_of(id);
                let c = c.unwrap();
                let (m, d) = c.d1(0.5 * (t0 + t1));
                let t = unit(d);
                let mut two = Vec::new();
                for fw in [true, false] {
                    let (w, n) = into_face(g, fi, m, t, fw);
                    if keeps(s, op, o.side_of(1 - s, side, m, t, &f.surf, w, n, small(t0, t1, c))?) {
                        let uv = o.holds(s, fi, m)?.ok_or("overlay: a cut outside its face")?;
                        two.push(Kept { s, f: fi, id, fw, w, n: mul(n, turn), uv, copy: 0, part: None });
                    }
                }
                // Both sides kept: the face goes on across it.
                if two.len() == 1 {
                    kept.append(&mut two);
                } else {
                    whole.append(&mut two);
                }
            }
            // A pole on both boundaries is parted where cuts of the face end in it, and goes with the edges next to it.
            for w in &f.wires {
                for (k, &(e, fw)) in w.iter().enumerate() {
                    let i = by_edge[s][e][0];
                    let p = &ps[s][i];
                    if g.edges[e].curve.is_some() || !o.v[p.v0].both {
                        continue;
                    }
                    let (_, p1, p2) = g.edges[e].pcs.iter().find(|x| x.0 == fi).ok_or("overlay: an edge without its parameter curve")?;
                    let pc = if !fw && p2.is_some() { p2.as_ref().unwrap() } else { p1 };
                    let keeps_it = |id: usize| kept.iter().filter(|x| (x.s, x.f) == (s, fi) && x.id == id).count();
                    let next = |after: bool| {
                        let (e, fw) = w[(k + if after { 1 } else { w.len() - 1 }) % w.len()];
                        let is = &by_edge[s][e];
                        let i = if after == fw { is[0] } else { is[is.len() - 1] };
                        // This side of it, where it is a seam.
                        let (_, p1, p2) = g.edges[e].pcs.iter().find(|x| x.0 == fi)?;
                        let uv = if !fw && p2.is_some() { p2.as_ref().unwrap() } else { p1 }.at(0.5 * (ps[s][i].t0 + ps[s][i].t1));
                        g.edges[e].curve.as_ref().map(|_| kept.iter().any(|x| (x.s, x.f) == (s, fi) && x.id == id_of(s, i) && x.uv == uv))
                    };
                    // Before and after it, in the direction of its parameter.
                    let (Some(mut on), Some(last)) = (next(!fw), next(fw)) else { return Err("overlay: contact at a pole".into()) };
                    let mut cuts: Vec<(f64, bool)> = Vec::new();
                    for &(id, _) in &across[s][fi] {
                        let (c, t0, t1, v0, v1) = curve_of(id);
                        for (v, a, b) in [(v0, t0, t1), (v1, t1, t0)] {
                            if v == p.v0 {
                                let t = into_pole(&f.surf, c.unwrap(), a, b, pc, (p.t0, p.t1)).ok_or("overlay: contact at a pole")?;
                                cuts.push((t, keeps_it(id) == 1));
                            }
                        }
                    }
                    cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
                    let (mut from, mut n) = (p.t0, 0);
                    let least = 1e-6 * (p.t1 - p.t0);
                    for (t, parts) in cuts.into_iter().filter(|x| x.1).chain([(p.t1, false)]) {
                        if on && t - from > least {
                            kept.push(Kept { s, f: fi, id: id_of(s, i), fw, w: [0.0; 3], n: [0.0; 3], uv: pc.at(0.5 * (from + t)), copy: n, part: Some((from, t)) });
                            n += 1;
                        }
                        if parts {
                            on = !on;
                            from = t;
                        }
                    }
                    if on != last {
                        note(|| format!("pole of face {fi} of solid {s} at {:?} left on the other side", o.v[p.v0].p));
                        return Err("overlay: contact at a pole".into());
                    }
                }
            }
        }
    }
    // Unless other faces end there or go on across it as well, touching it along the edge: then
    // it is parted too, where the edge parts it (its ends are joined by other edges).
    loop {
        let n = whole.len();
        let mut uses: FxMap<usize, usize> = FxMap::default();
        for k in kept.iter().chain(&whole) {
            *uses.entry(k.id).or_default() += 1;
        }
        whole.retain(|k| uses[&k.id] > 2);
        let parts: Vec<bool> = whole
            .iter()
            .map(|k| {
                let mut links: Vec<(usize, usize)> = kept.iter().chain(&whole).filter(|x| (x.s, x.f) == (k.s, k.f) && x.id != k.id).map(|x| curve_of(x.id)).map(|c| (c.3, c.4)).collect();
                let (_, _, _, v0, v1) = curve_of(k.id);
                let mut seen = vec![v0];
                let mut at = 0;
                while at < seen.len() && !seen.contains(&v1) {
                    let v = seen[at];
                    at += 1;
                    links.retain(|&(a, b)| {
                        if a != v && b != v {
                            return true;
                        }
                        let w = if a == v { b } else { a };
                        if !seen.contains(&w) {
                            seen.push(w);
                        }
                        false
                    });
                }
                seen.contains(&v1)
            })
            .collect();
        let mut k = 0;
        whole.retain(|_| {
            k += 1;
            parts[k - 1]
        });
        if whole.len() == n {
            break;
        }
    }
    if !whole.is_empty() {
        kept.append(&mut whole);
        // Face by face.
        kept.sort_by_key(|k| (k.s, k.f));
    }
    if kept.is_empty() {
        return Err(super::EMPTY.into());
    }
    // An edge bounds two faces. Where four or more meet, parts of the result touch along it: each
    // pair with the solid between them gets its own copy.
    let mut of: FxMap<usize, Vec<usize>> = FxMap::default();
    for (i, k) in kept.iter().enumerate() {
        of.entry(k.id).or_default().push(i);
    }
    let mut ids: Vec<usize> = of.keys().copied().collect();
    ids.sort_unstable();
    for &id in &ids {
        let us = &of[&id];
        let (c, t0, t1, ..) = curve_of(id);
        let Some(c) = c else { continue };
        if us.len() == 2 {
            continue;
        }
        if us.len() % 2 == 1 {
            note(|| format!("edge {id} used {} times: {:?} {:?}", us.len(), us.iter().map(|&k| (kept[k].s, kept[k].f, kept[k].fw)).collect::<Vec<_>>(), c.at(0.5 * (t0 + t1))));
            return Err("overlay: a result edge used an odd number of times".into());
        }
        let t = unit(c.d1(0.5 * (t0 + t1)).1);
        let (m, h) = (c.at(0.5 * (t0 + t1)), small(t0, t1, c));
        let pairs = pairs_round_edge(t, &us.iter().map(|&k| (bent(&o.g[kept[k].s].faces[kept[k].f].surf, m, t, kept[k].w, h), kept[k].n)).collect::<Vec<_>>())?;
        for (i, p) in pairs.into_iter().enumerate() {
            kept[us[p.0]].copy = i;
            kept[us[p.1]].copy = i;
        }
    }
    // Vertices, edges, faces.
    let mut out = GBrep::default();
    let mut vmap: FxMap<usize, usize> = FxMap::default();
    let mut emap: FxMap<(usize, usize), usize> = FxMap::default();
    for k in &kept {
        if emap.contains_key(&(k.id, k.copy)) {
            continue;
        }
        let (c, t0, t1, v0, v1) = curve_of(k.id);
        let (t0, t1) = k.part.unwrap_or((t0, t1));
        if crate::budget::env_on!("BZK_DEBUG_OVERLAY") {
            eprintln!("kept {} copy {}: {:?} -> {:?} by {:?}", k.id, k.copy, o.v[v0].p, o.v[v1].p, kept.iter().filter(|x| (x.id, x.copy) == (k.id, k.copy)).map(|x| (x.s, x.f, x.fw)).collect::<Vec<_>>());
        }
        let v = [v0, v1].map(|v| {
            *vmap.entry(v).or_insert_with(|| {
                out.verts.push(GVert { p: o.v[v].p, tol: o.v[v].tol.max(1e-7) });
                out.verts.len() - 1
            })
        });
        let mut tol = if k.id < na { o.g[0].edges[ps[0][k.id].e].tol } else if k.id < na + nb { o.g[1].edges[ps[1][k.id - na].e].tol } else { secs[k.id - na - nb].tol };
        if k.id < na {
            if let Along::Piece(j) = ps[0][k.id].along {
                tol = tol.max(o.g[1].edges[ps[1][j].e].tol).max(o.eps);
            }
        }
        if let Some(c) = c {
            for (v, t) in [(v[0], t0), (v[1], t1)] {
                let d = dist(out.verts[v].p, c.at(t));
                // An end the other solid is not near may be as far off as the model says itself.
                let own = if crate::budget::env_on!("BZK_NO_OWN_ENDS") { 0.0 } else { out.verts[v].tol };
                if d > (grey() * o.eps).max(own) {
                    note(|| format!("edge {} of {na} + {nb} + {} misses {:?} by {d:e}, eps {:e}, by {:?}", k.id, secs.len(), out.verts[v].p, o.eps, kept.iter().filter(|x| x.id == k.id).map(|x| (x.s, x.f)).collect::<Vec<_>>()));
                    return Err("overlay: an edge misses its vertex".into());
                }
                out.verts[v].tol = out.verts[v].tol.max(1.01 * d).max(tol);
            }
        }
        out.edges.push(GEdge { curve: c.cloned(), t0, t1, v0: v[0], v1: v[1], tol, pcs: Vec::new().into() });
        emap.insert((k.id, k.copy), out.edges.len() - 1);
    }
    // Edges that only touch each other in a flat face: the point becomes a corner of both.
    let mut parts: Vec<Vec<usize>> = (0..out.edges.len()).map(|e| vec![e]).collect();
    let mut i = 0;
    while i < kept.len() {
        let of = |k: &Kept| (k.s, k.f);
        let j = i + kept[i..].iter().take_while(|k| of(k) == of(&kept[i])).count();
        if matches!(o.g[kept[i].s].faces[kept[i].f].surf, Surface::Plane(_)) {
            let es: Vec<usize> = kept[i..j].iter().map(|k| emap[&(k.id, k.copy)]).collect();
            touches(&mut out, &mut parts, &es, o.eps, scale);
        }
        i = j;
    }
    // The edge of the result that is an edge of a solid from end to end, before copies are made.
    let own_id: [Vec<Option<usize>>; 2] = [0, 1].map(|s| {
        let mut own = vec![None; o.g[s].edges.len()];
        for (i, p) in ps[s].iter().enumerate() {
            let e = &o.g[s].edges[p.e];
            if (p.t0, p.t1) == (e.t0, e.t1) {
                own[p.e] = Some(if s == 0 { i } else { na + i });
            }
        }
        own
    });
    let mut from = Vec::new();
    let mut i = 0;
    while i < kept.len() {
        let (s, fi) = (kept[i].s, kept[i].f);
        let mut j = i;
        while j < kept.len() && (kept[j].s, kept[j].f) == (s, fi) {
            j += 1;
        }
        let f = &o.g[s].faces[fi];
        let plane = if let Surface::Plane(ax) = &f.surf { Some(*ax) } else { None };
        // A face with nothing of its boundary parted or left out goes over as it is: it may be worse
        // than what is asked of a new one, and is no worse for this.
        let whole = |k: &Kept| {
            let e = if s == 0 && k.id < na { ps[0][k.id].e } else if s == 1 && (na..na + nb).contains(&k.id) { ps[1][k.id - na].e } else { return None };
            let is = emap[&(k.id, k.copy)];
            (own_id[s][e] == Some(k.id) && k.part.is_none() && parts[is].len() == 1).then_some(((e, k.fw), is))
        };
        let own: Option<FxMap<(usize, bool), usize>> = if crate::budget::env_on!("BZK_NO_UNTOUCHED") { None } else { kept[i..j].iter().map(whole).collect() };
        if let Some(own) = own.filter(|own| own.len() == j - i && f.wires.iter().map(Vec::len).sum::<usize>() == j - i && f.wires.iter().flatten().all(|u| own.contains_key(u))) {
            let nf = out.faces.len();
            for &(e, fw) in f.wires.iter().flatten() {
                let is = own[&(e, fw)];
                if plane.is_none() && !out.edges[is].pcs.iter().any(|x| x.0 == nf) {
                    let (_, p1, p2) = o.g[s].edges[e].pcs.iter().find(|x| x.0 == fi).ok_or("overlay: an edge without its parameter curve")?.clone();
                    out.edges[is].pcs.push((nf, p1, p2));
                }
            }
            let wires: Vec<Vec<(usize, bool)>> = f.wires.iter().map(|w| w.iter().map(|u| (own[u], u.1)).collect()).collect();
            out.faces.push(GFace { surf: f.surf.clone(), rev: f.rev ^ (s == 1 && op == BoolOp::Cut), wires: wires.into(), tol: f.tol, tag: f.tag });
            from.push((s, fi));
            i = j;
            continue;
        }
        let mut uses: Vec<Use> = Vec::new();
        for (k, e) in kept[i..j].iter().flat_map(|k| parts[emap[&(k.id, k.copy)]].iter().map(move |&e| (k, e))) {
            let (t0, t1, v0, v1) = { let x = &out.edges[e]; (x.t0, x.t1, x.v0, x.v1) };
            let pc = if let Some(ax) = plane {
                let c = out.edges[e].curve.as_ref().unwrap();
                let (a0, a1) = (local2(&ax, c.at(t0)), local2(&ax, c.at(t1)));
                // An edge of the other solid is in the plane to the accuracy only.
                if !crate::budget::env_on!("BZK_NO_PLANE_TOL") {
                    let dev = (0..=8).map(|k| dot(sub(c.at(t0 + (t1 - t0) * k as f64 / 8.0), ax.o), ax.z).abs()).fold(0.0, f64::max);
                    if 1.01 * dev > out.edges[e].tol {
                        out.edges[e].tol = 1.01 * dev;
                    }
                }
                let (v0, v1, uv0, uv1) = if k.fw { (v0, v1, a0, a1) } else { (v1, v0, a1, a0) };
                uses.push(Use { e, fw: k.fw, pc: PCurve::Line { o: [0.0; 2], d: [0.0; 2] }, pc2: None, v0, v1, uv0, uv1 });
                continue;
            } else {
                // The input edge's own parameter curve, the section's, or a new one.
                let own = if s == 0 && k.id < na { Some(ps[0][k.id].e) } else if s == 1 && (na..na + nb).contains(&k.id) { Some(ps[1][k.id - na].e) } else { None };
                let own = own.and_then(|e| o.g[s].edges[e].pcs.iter().find(|x| x.0 == fi)).map(|(_, p1, p2)| if !k.fw && p2.is_some() { p2.clone().unwrap() } else { p1.clone() });
                let known = own.or_else(|| secs.get(k.id.wrapping_sub(na + nb)).and_then(|x| x.pc.as_ref()).map(|x| if s == 0 { x.0.clone() } else { x.1.clone() }));
                let pc = match known {
                    Some(pc) => pc,
                    None => {
                        let c = out.edges[e].curve.as_ref().ok_or("overlay: a pole without its parameter curve")?;
                        let (pc, dev) = pcurve(c, t0, t1, &f.surf, 1e-8f64.max(1e-10 * scale), None);
                        if !(dev <= 3.0 * o.eps) {
                            return Err("overlay: an edge leaves its face".into());
                        }
                        let x = &mut out.edges[e];
                        x.tol = x.tol.max(1.01 * dev);
                        for v in [v0, v1] {
                            out.verts[v].tol = out.verts[v].tol.max(1.01 * dev);
                        }
                        pc
                    }
                };
                // In the turn of the face's boundary.
                let q = pc.at(0.5 * (t0 + t1));
                let by = |per: Option<f64>, d: f64| per.map_or(0.0, |p| p * (d / p).round());
                let sh = [by(f.surf.uperiod(), k.uv[0] - q[0]), by(f.surf.vperiod(), k.uv[1] - q[1])];
                if sh == [0.0, 0.0] { pc } else { pc.shifted(sh[0], sh[1]) }
            };
            let (a0, a1) = (pc.at(t0), pc.at(t1));
            let (v0, v1, uv0, uv1) = if k.fw { (v0, v1, a0, a1) } else { (v1, v0, a1, a0) };
            uses.push(Use { e, fw: k.fw, pc, pc2: None, v0, v1, uv0, uv1 });
        }
        // A seam: the forward use's curve first, the other second.
        for x in 0..uses.len() {
            if let Some(y) = (x + 1..uses.len()).find(|&y| uses[y].e == uses[x].e && uses[y].fw != uses[x].fw) {
                if plane.is_none() {
                    let (f, r) = if uses[x].fw { (uses[x].pc.clone(), uses[y].pc.clone()) } else { (uses[y].pc.clone(), uses[x].pc.clone()) };
                    for z in [x, y] {
                        uses[z].pc = f.clone();
                        uses[z].pc2 = Some(r.clone());
                    }
                }
            }
        }
        // The boundaries of it that are left as they were.
        let as_was: Vec<Vec<usize>> = f.wires.iter().filter_map(|w| {
            let mut es: Vec<usize> = w.iter().map(|&(e, _)| emap.get(&(own_id[s][e]?, 0)).copied()).collect::<Option<_>>()?;
            es.sort_unstable();
            Some(es)
        }).collect();
        let came = |es: &[usize]| {
            let mut es = es.to_vec();
            es.sort_unstable();
            as_was.contains(&es)
        };
        let made = faces_from_uses_of(&mut out, &f.surf, f.rev ^ (s == 1 && op == BoolOp::Cut), f.tol, &uses, scale, &came).inspect_err(|e| note(|| format!("face {fi} of solid {s} with the edges {:?} from {:?}: {e}", f.wires, kept[i..j].iter().map(|k| (k.id, k.fw)).collect::<Vec<_>>())))?;
        for nf in made {
            out.faces[nf].tag = f.tag;
            from.push((s, fi));
        }
        i = j;
    }
    assemble_touching(&mut out, 1e-3 * scale)?;
    out.rings_from_zero();
    out.fix_tolerances();
    if from.len() != out.faces.len() {
        return Err("boolean: missing face origin".into());
    }
    Ok((out, from))
}

/// Finds where circles touch lines or circles among the edges `es` of a flat face, away from
/// their ends, and splits both edges there. parts: what each edge has been split into.
fn touches(out: &mut GBrep, parts: &mut [Vec<usize>], es: &[usize], eps: f64, scale: f64) {
    let near = 1e-6 * scale;
    let circle = |c: &Option<Curve>| if let Some(Curve::Circle { ax, r }) = c { Some((ax.o, *r)) } else { None };
    for (i, &a) in es.iter().enumerate() {
        let Some((o, r)) = circle(&out.edges[a].curve) else { continue };
        for (j, &b) in es.iter().enumerate() {
            let p = match &out.edges[b].curve {
                Some(Curve::Line { p, d }) => {
                    let d = unit(*d);
                    let f = add(*p, mul(d, dot(sub(o, *p), d)));
                    if (dist(o, f) - r).abs() > eps { continue }
                    f
                }
                c => {
                    let Some((q, s)) = circle(c) else { continue };
                    let l = dist(o, q);
                    if j <= i || l < near || ((l - r - s).abs() > eps && (l - (r - s).abs()).abs() > eps) { continue }
                    let u = mul(sub(q, o), 1.0 / l);
                    // Towards the other centre, or away from it where that circle holds this one.
                    add(o, mul(u, if s > r && l < s { -r } else { r }))
                }
            };
            // The part of each edge that holds the point, and the end there if it is one.
            let find = |out: &GBrep, e: usize| -> Option<(usize, usize, f64, Option<usize>)> {
                parts[e].iter().enumerate().find_map(|(k, &x)| {
                    let ed = &out.edges[x];
                    let (d, t) = near_curve(ed.curve.as_ref().unwrap(), ed.t0, ed.t1, p);
                    let end = [ed.v0, ed.v1].into_iter().find(|&v| dist(out.verts[v].p, p) <= near);
                    (d <= near && t >= ed.t0 && t <= ed.t1).then_some((k, x, t, end))
                })
            };
            let (Some(x), Some(y)) = (find(out, a), find(out, b)) else { continue };
            if x.3.is_some() && y.3.is_some() {
                continue;
            }
            let v = x.3.or(y.3).unwrap_or_else(|| {
                out.verts.push(GVert { p, tol: 1e-7 });
                out.verts.len() - 1
            });
            for (e, x) in [(a, x), (b, y)] {
                if x.3.is_none() {
                    let mut second = out.edges[x.1].clone();
                    second.v0 = v;
                    second.t0 = x.2;
                    out.edges[x.1].v1 = v;
                    out.edges[x.1].t1 = x.2;
                    let d = dist(second.curve.as_ref().unwrap().at(x.2), out.verts[v].p);
                    out.verts[v].tol = out.verts[v].tol.max(1.01 * d).max(second.tol);
                    out.edges.push(second);
                    parts[e].insert(x.0 + 1, out.edges.len() - 1);
                }
            }
        }
    }
}

/// Makes a corner where edges of one flat face only touch.
pub(crate) fn corners_where_touching(g: &mut GBrep, scale: f64) {
    if crate::budget::env_on!("BZK_NO_TOUCH_CORNERS") || !touches_itself(g, scale) {
        return;
    }
    let mut parts: Vec<Vec<usize>> = (0..g.edges.len()).map(|e| vec![e]).collect();
    for f in 0..g.faces.len() {
        if matches!(g.faces[f].surf, Surface::Plane(_)) {
            let mut es: Vec<usize> = g.faces[f].wires.iter().flatten().map(|u| u.0).filter(|&e| g.edges[e].curve.is_some()).collect();
            es.sort_unstable();
            es.dedup();
            touches(g, &mut parts, &es, 1e-7, scale);
        }
    }
    for w in g.faces.iter_mut().flat_map(|f| &mut f.wires) {
        *w = w.iter().flat_map(|&(e, fw)| {
            let mut p: Vec<(usize, bool)> = parts[e].iter().map(|&x| (x, fw)).collect();
            if !fw { p.reverse() }
            p
        }).collect();
    }
}

/// Whether a flat face's boundary touches itself where a circle meets a line or another circle
/// without a corner of either there.
pub(crate) fn touches_itself(g: &GBrep, scale: f64) -> bool {
    let (eps, near) = (1e-7, 1e-6 * scale);
    let hold = |e: &GEdge, p: P3| {
        let (d, t) = near_curve(e.curve.as_ref().unwrap(), e.t0, e.t1, p);
        d <= near && t >= e.t0 && t <= e.t1 && ![e.v0, e.v1].iter().any(|&v| dist(g.verts[v].p, p) <= near)
    };
    g.faces.iter().filter(|f| matches!(f.surf, Surface::Plane(_))).any(|f| {
        let es: Vec<&GEdge> = f.wires.iter().flatten().map(|u| &g.edges[u.0]).collect();
        es.iter().enumerate().any(|(i, a)| {
            let Some(Curve::Circle { ax, r }) = &a.curve else { return false };
            es.iter().enumerate().any(|(j, b)| {
                let p = match &b.curve {
                    Some(Curve::Line { p, d }) => {
                        let f = madd(*p, *d, dot(sub(ax.o, *p), *d) / dot(*d, *d));
                        if (dist(ax.o, f) - r).abs() > eps { return false }
                        f
                    }
                    Some(Curve::Circle { ax: bx, r: s }) => {
                        let l = dist(ax.o, bx.o);
                        if j <= i || l < near || ((l - r - s).abs() > eps && (l - (r - s).abs()).abs() > eps) { return false }
                        madd(ax.o, sub(bx.o, ax.o), if s > r && l < *s { -r } else { *r } / l)
                    }
                    _ => return false,
                };
                hold(a, p) && hold(b, p)
            })
        })
    })
}

/// Least radius of an analytic surface.
fn radius(s: &Surface) -> f64 {
    match s {
        Surface::Cyl(_, r) | Surface::Sphere(_, r) | Surface::Torus(_, _, r) => *r,
        _ => f64::INFINITY,
    }
}

/// Least angle between two faces at an edge, as `bent` tells it.
const FLAT: f64 = 1e-7;

/// The direction from p on an edge (tangent t) to the point of a face a little way in: w is the
/// direction into the face at the edge itself.
fn bent(sf: &Surface, p: P3, t: P3, w: P3, h: f64) -> P3 {
    let uv = sf.invert(add(p, mul(w, h)), None);
    let d = sub(sf.at(uv[0], uv[1]), p);
    unit(sub(d, mul(t, dot(d, t))))
}

/// Pairs the faces round an edge where parts of a solid touch, each with the next one across the
/// solid between them. t: along the edge; per face the direction into it (`bent`: faces that
/// leave the edge in one direction part in their curvature) and its outward normal.
fn pairs_round_edge(t: P3, us: &[(P3, P3)]) -> R<Vec<(usize, usize)>> {
    let x = us[0].0;
    let y = cross(t, x);
    let mut r: Vec<(f64, usize)> = us.iter().enumerate().map(|(k, u)| (if k == 0 { 0.0 } else { dot(u.0, y).atan2(dot(u.0, x)).rem_euclid(TAU) }, k)).collect();
    r.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let n = r.len();
    if (0..n).any(|i| (r[(i + 1) % n].0 - r[i].0).rem_euclid(TAU).min((r[i].0 - r[(i + 1) % n].0).rem_euclid(TAU)) < FLAT) {
        return Err("overlay: parts of the result touch at a cusp".into());
    }
    let ahead = |k: usize| dot(us[k].1, cross(t, us[k].0)) < 0.0;
    let pairs: Vec<(usize, usize)> = (0..n).filter(|&i| ahead(r[i].1)).map(|i| (r[i].1, r[(i + 1) % n].1)).collect();
    if pairs.len() != n / 2 || pairs.iter().any(|p| ahead(p.1)) {
        return Err("overlay: faces round an edge do not alternate".into());
    }
    Ok(pairs)
}

/// Sorts faces into shells and solids whose parts may touch in vertices and along edges.
pub(crate) fn assemble_touching(out: &mut GBrep, defl: f64) -> R<()> {
    FREE_PTS.with(|f| *f.borrow_mut() = out.verts.iter().map(|v| v.p).collect());
    let r = assemble(out, defl);
    FREE_PTS.with(|f| f.borrow_mut().clear());
    r
}

/// Gives each pair of faces round an edge that more than two use its own copy of the edge.
pub(crate) fn split_touching_edges(g: &mut GBrep) -> R<()> {
    let mut uses: Vec<Vec<(usize, usize, usize)>> = vec![Vec::new(); g.edges.len()];
    for (f, face) in g.faces.iter().enumerate() {
        for (w, wire) in face.wires.iter().enumerate() {
            for (k, x) in wire.iter().enumerate() {
                uses[x.0].push((f, w, k));
            }
        }
    }
    for e in 0..uses.len() {
        let us = &uses[e];
        if us.len() <= 2 {
            continue;
        }
        let Some(c) = &g.edges[e].curve else { return Err("overlay: contact at a pole".into()) };
        if us.len() % 2 == 1 || (0..us.len()).any(|i| us[..i].iter().any(|x| x.0 == us[i].0)) {
            return Err(format!("overlay: an edge used {} times", us.len()));
        }
        let (m, d) = c.d1(0.5 * (g.edges[e].t0 + g.edges[e].t1));
        let t = unit(d);
        let h = 1e-2 * us.iter().map(|u| radius(&g.faces[u.0].surf)).fold(dist(c.at(g.edges[e].t0), m), f64::min);
        let round: Vec<(P3, P3)> = us
            .iter()
            .map(|&(f, w, k)| {
                let (x, n) = into_face(g, f, m, t, g.faces[f].wires[w][k].1);
                (bent(&g.faces[f].surf, m, t, x, h), n)
            })
            .collect();
        for (a, b) in pairs_round_edge(t, &round)?.into_iter().skip(1) {
            let mut copy = g.edges[e].clone();
            copy.pcs.retain(|x| x.0 == us[a].0 || x.0 == us[b].0);
            g.edges[e].pcs.retain(|x| x.0 != us[a].0 && x.0 != us[b].0);
            g.edges.push(copy);
            for k in [a, b] {
                let (f, w, i) = us[k];
                g.faces[f].wires[w][i].0 = g.edges.len() - 1;
            }
        }
    }
    Ok(())
}

#[test]
fn a_patch_beside_a_plane() {
    // A quarter bowl whose first two rows of poles lie in the plane z = 0.
    let flat = |z: [f64; 4]| NurbsS::new(Knots::from_mults(3, &[0.0, 1.0], &[4, 4]), Knots::from_mults(1, &[0.0, 1.0], &[2, 2]), z.iter().enumerate().flat_map(|(i, &z)| [0.0, 1.0].map(|y| [i as f64, y, z, 1.0])).collect(), false, 1e-7);
    let p = Ax { o: [0.0; 3], z: [0.0, 0.0, 1.0], x: [1.0, 0.0, 0.0], y: [0.0, 1.0, 0.0] };
    assert!(beside_plane(&flat([0.0, 0.0, 1.0, 2.0]), &p, 1e-7));
    assert!(beside_plane(&flat([0.5, 0.0, 0.0, 2.0]), &p, 1e-7));
    assert!(!beside_plane(&flat([0.0, 0.0, 0.0, 0.0]), &p, 1e-7));
    assert!(!beside_plane(&flat([0.0, 0.0, 1.0, -1.0]), &p, 1e-7));
}

/// Whether two surfaces have only the point p in common there, not a curve: one that is bounded has
/// its corner in it, and the curve in which they would meet leaves it both ways.
fn ends_in(sa: &Surface, sb: &Surface, p: P3, close: f64) -> bool {
    if crate::budget::env_on!("BZK_NO_CORNER_ONLY") {
        return false;
    }
    let at = [sa, sb].map(|s| {
        let q = s.invert(p, None);
        (q, s.d1(q[0], q[1]))
    });
    if at.iter().any(|x| dist(x.1.0, p) > close) {
        return false;
    }
    let n = at.map(|x| unit(cross(x.1.1, x.1.2)));
    let t = cross(n[0], n[1]);
    if !(len(t) > 1e-2) {
        return false;
    }
    let t = unit(t);
    [1.0, -1.0].iter().all(|w| {
        [sa, sb].iter().zip(&at).zip(&n).any(|((s, (q, (_, su, sv))), n)| {
            let nn = len(cross(*su, *sv));
            // The way of the curve in the parameters, in lengths.
            let go = [dot(cross(t, *sv), *n) / nn, dot(cross(*su, t), *n) / nn];
            let (du, dv) = s.domain();
            [(du, s.uperiod(), *su), (dv, s.vperiod(), *sv)].iter().enumerate().any(|(k, (d, per, along))| {
                let out = w * go[k] * len(*along);
                per.is_none() && (d[0].is_finite() && (q[k] - d[0]) * len(*along) <= close && out < -1e-2 || d[1].is_finite() && (d[1] - q[k]) * len(*along) <= close && out > 1e-2)
            })
        })
    })
}
