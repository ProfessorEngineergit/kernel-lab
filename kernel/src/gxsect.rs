//! Exact section of two solids for the boolean (DESIGN.md, "Exact section").
//!
//! Where every pair of faces that can meet does so along lines, circles or ellipses (planes,
//! cylinders, cones, spheres and tori in the positions that give those), the intersection edges
//! and the points where edges cross faces come from closed forms and one-dimensional root
//! finding on the surfaces' implicit equations; no mesh decides anything. Each face pair's
//! curves are cut at the crossings of either face's boundary, and a piece is kept where its
//! midpoint lies inside both faces. Anything else (a general intersection curve, a tangency, a
//! crossing at or near a vertex or an edge of the other solid, faces on a common surface)
//! returns None, and the boolean uses its mesh-based section instead.

use crate::gbrep::*;
use crate::geom::*;
use crate::tess::face_box;
use std::f64::consts::TAU;

/// A point where an edge of one solid crosses a face of the other.
pub(crate) struct XEv {
    pub p: P3,
    /// Solid of the edge (0: A, 1: B), the edge, its parameter there.
    pub side: u8,
    pub edge: usize,
    pub t: f64,
    /// The face of the other solid, and the point's parameters on it.
    pub face: usize,
    pub uv: P2,
}

/// An intersection edge: on face fa of A and fb of B, curve over [t0, t1], between two events
/// (None: a closed curve inside both faces).
pub(crate) struct XArc {
    pub fa: usize,
    pub fb: usize,
    pub curve: Curve,
    pub t0: f64,
    pub t1: f64,
    pub ends: Option<(usize, usize)>,
    /// For a curve with no closed form: exact samples from start to end (curve, t0, t1 unused).
    pub samples: Option<Vec<crate::gbool::XS>>,
    /// Parameters of the start on fa and on fb, in the ranges of those faces' boundaries.
    pub hint: (P2, P2),
}

thread_local! {
    /// Whether the last refusal is of a kind that edges elsewhere may avoid.
    static AT_EDGE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether the last section was refused for an edge in a special position (see gseam).
pub(crate) fn refused_at_edge() -> bool {
    AT_EDGE.with(|x| x.replace(false))
}

pub(crate) fn dbg<T>(why: &str) -> Option<T> {
    let at_edge = ["an edge touches the other surface", "an edge ends on the other surface", "an edge lies on the other surface", "an edge crosses near the boundary of a face", "two crossings at one point"];
    AT_EDGE.with(|x| x.set(at_edge.contains(&why)));
    if crate::budget::debug_on() {
        eprintln!("exact section: {why}");
    }
    None
}

/// Implicit function of an analytic surface: zero on it, about the distance near it.
fn ell_near_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_ELL_NEAR").is_none())
}

/// Analytic section curves that cross each other inside both faces (equal cylinders on crossing
/// axes): cut at the crossing, a new vertex there (BZK_NO_CROSSING off).
fn crossing_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_CROSSING").is_none())
}

fn zero_seg_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_ZERO_SEG").is_none())
}

pub(crate) fn near_end_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_NEAR_END").is_none())
}

fn shallow_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_SHALLOW").is_some())
}

fn tight_off_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_TIGHT_OFF").is_none())
}

pub(crate) fn implicit(s: &Surface, p: P3) -> Option<f64> {
    Some(match s {
        Surface::Plane(a) => dot(sub(p, a.o), a.z),
        Surface::Cyl(a, r) => {
            let q = sub(p, a.o);
            let h = dot(q, a.z);
            len(sub(q, mul(a.z, h))) - r
        }
        Surface::Cone(a, r, al) => {
            // Height along the axis is v cos(al), radius r + v sin(al).
            let q = sub(p, a.o);
            let h = dot(q, a.z);
            let rho = len(sub(q, mul(a.z, h)));
            (rho - (r + h * al.tan())) * al.cos()
        }
        Surface::Sphere(a, r) => dist(p, a.o) - r,
        Surface::Torus(a, rr, r) => {
            let q = sub(p, a.o);
            let h = dot(q, a.z);
            let rho = len(sub(q, mul(a.z, h)));
            (rho - rr).hypot(h) - r
        }
        _ => return None,
    })
}

pub(crate) fn axis_of(s: &Surface) -> Option<&Ax> {
    match s {
        Surface::Cyl(a, _) | Surface::Cone(a, _, _) | Surface::Sphere(a, _) | Surface::Torus(a, _, _) => Some(a),
        _ => None,
    }
}

/// Radius of a surface of revolution at height h along its axis (from its frame origin), for
/// the coaxial cases: cylinder, cone, sphere (one radius each; None outside the sphere).
fn radius_at(s: &Surface, h: f64) -> Option<f64> {
    match s {
        Surface::Cyl(_, r) => Some(*r),
        Surface::Cone(_, r, al) => Some(r + h * al.tan()),
        Surface::Sphere(_, r) => {
            let x = r * r - h * h;
            if x > 0.0 { Some(x.sqrt()) } else { None }
        }
        _ => None,
    }
}

enum Ssi {
    Curves(Vec<Curve>),
    Unsupported(&'static str),
}

fn circle(c: P3, z: P3, xref: Option<P3>, r: f64) -> Curve {
    Curve::Circle { ax: Ax::new(c, z, xref), r }
}

/// The common curve of two elementary surfaces in closed form, where it is a line, circle or ellipse that follows c over a
/// range between two points of it, with its own range.
pub(crate) fn closed_form(sa: &Surface, sb: &Surface, c: &Curve, t: [f64; 2], p: [P3; 2], reach: f64) -> Option<(Curve, f64, f64)> {
    if implicit(sa, p[0]).is_none() || implicit(sb, p[0]).is_none() {
        return None;
    }
    let Ssi::Curves(cs) = ssi(sa, sb, 1e-9 * (1.0 + len(p[0]))) else { return None };
    let at = |x: f64| c.at(t[0] + (t[1] - t[0]) * x);
    cs.into_iter().find_map(|k| {
        let on = (0..=16).all(|i| { let q = at(i as f64 / 16.0); dist(k.at(k.project(q, None)), q) <= reach });
        if !on || p.iter().any(|q| dist(k.at(k.project(*q, None)), *q) > 1e-7) {
            return None;
        }
        // Along c, or the other way: then turned round.
        let ahead = |k: &Curve| dot(k.d1(k.project(at(0.5), None)).1, c.d1(0.5 * (t[0] + t[1])).1) > 0.0;
        let k = if ahead(&k) {
            k
        } else {
            match k {
                Curve::Line { p, d } => Curve::Line { p, d: mul(d, -1.0) },
                Curve::Circle { ax, r } => Curve::Circle { ax: Ax::new(ax.o, mul(ax.z, -1.0), Some(ax.x)), r },
                Curve::Ellipse { ax, a, b } => Curve::Ellipse { ax: Ax::new(ax.o, mul(ax.z, -1.0), Some(ax.x)), a, b },
                Curve::Nurbs(_) => return None,
            }
        };
        let t0 = k.project(p[0], None);
        let t1 = match k.period() {
            Some(_) if dist(p[0], p[1]) < 1e-7 => t0 + TAU,
            Some(w) => { let x = k.project(p[1], None); if x > t0 { x } else { x + w } }
            None => k.project(p[1], None),
        };
        (t1 > t0 && dist(k.at(0.5 * (t0 + t1)), at(0.5)) < 0.5 * dist(at(0.25), at(0.75)).max(reach)).then_some((k, t0, t1))
    })
}

/// Intersection of two analytic surfaces where it is a set of lines, circles or ellipses.
fn ssi(sa: &Surface, sb: &Surface, tau: f64) -> Ssi {
    use Surface::*;
    match (sa, sb) {
        (Plane(p), Plane(q)) => {
            let d = cross(p.z, q.z);
            let s = len(d);
            if s < 1e-12 {
                return if dot(sub(q.o, p.o), p.z).abs() < tau { Ssi::Unsupported("coincident planes") } else { Ssi::Curves(vec![]) };
            }
            let (h1, h2, c) = (dot(p.z, p.o), dot(q.z, q.o), dot(p.z, q.z));
            let det = 1.0 - c * c;
            let o = add(mul(p.z, (h1 - h2 * c) / det), mul(q.z, (h2 - h1 * c) / det));
            Ssi::Curves(vec![Curve::Line { p: o, d: mul(d, 1.0 / s) }])
        }
        (Plane(p), Cyl(a, r)) | (Cyl(a, r), Plane(p)) => {
            let c = dot(p.z, a.z);
            if c.abs() > 1.0 - 1e-12 {
                let t = dot(sub(p.o, a.o), p.z) / c;
                return Ssi::Curves(vec![circle(add(a.o, mul(a.z, t)), a.z, Some(a.x), *r)]);
            }
            if c.abs() < 1e-12 {
                let d = dot(sub(a.o, p.o), p.z);
                if (d.abs() - r).abs() < plane_same() * tau {
                    nearly((d.abs() - r).abs() / tau);
                    return Ssi::Unsupported("plane tangent to a cylinder");
                }
                if d.abs() > *r {
                    return Ssi::Curves(vec![]);
                }
                let f = sub(a.o, mul(p.z, d));
                let w = (r * r - d * d).sqrt();
                let m = unit(cross(a.z, p.z));
                return Ssi::Curves(vec![Curve::Line { p: add(f, mul(m, w)), d: a.z }, Curve::Line { p: sub(f, mul(m, w)), d: a.z }]);
            }
            if c.abs() < 1e-3 {
                return Ssi::Unsupported("plane nearly parallel to a cylinder");
            }
            let t = dot(sub(p.o, a.o), p.z) / c;
            let ctr = add(a.o, mul(a.z, t));
            let m = unit(cross(a.z, p.z));
            let mj = cross(p.z, m);
            Ssi::Curves(vec![Curve::Ellipse { ax: Ax { o: ctr, z: p.z, x: mj, y: cross(p.z, mj) }, a: r / c.abs(), b: *r }])
        }
        (Plane(p), Sphere(a, r)) | (Sphere(a, r), Plane(p)) => {
            let d = dot(sub(a.o, p.o), p.z);
            if (d.abs() - r).abs() < 1e3 * tau {
                return Ssi::Unsupported("plane tangent to a sphere");
            }
            if d.abs() > *r {
                return Ssi::Curves(vec![]);
            }
            Ssi::Curves(vec![circle(sub(a.o, mul(p.z, d)), p.z, None, (r * r - d * d).sqrt())])
        }
        // A plane through the apex, not across the axis: two rulings, or none.
        (Plane(p), Cone(a, r, al)) | (Cone(a, r, al), Plane(p))
            if dot(p.z, a.z).abs() < 1.0 - 1e-12 && al.abs() > 1e-9 && dot(sub(madd(a.o, a.z, -r / al.tan()), p.o), p.z).abs() < tau && !crate::budget::env_on!("BZK_NO_APEX_LINES") =>
        {
            let apex = madd(a.o, a.z, -r / al.tan());
            let (sn, cs) = al.sin_cos();
            // The ruling at u runs along z cos + (x cos u + y sin u) sin.
            let (nx, ny) = (dot(p.z, a.x), dot(p.z, a.y));
            let k = -dot(p.z, a.z) * cs / (sn * nx.hypot(ny));
            if (k.abs() - 1.0).abs() < 1e-6 {
                return Ssi::Unsupported("plane tangent to a cone");
            }
            if k.abs() > 1.0 {
                return Ssi::Curves(vec![]);
            }
            let (mid, half) = (ny.atan2(nx), k.acos());
            Ssi::Curves(
                [mid - half, mid + half]
                    .iter()
                    .map(|u| {
                        let d = unit(add(mul(a.z, cs), mul(add(mul(a.x, u.cos()), mul(a.y, u.sin())), sn)));
                        // Based where the ruling is as wide as the cone's own circle.
                        Curve::Line { p: madd(apex, d, r / sn), d }
                    })
                    .collect(),
            )
        }
        // A plane through the axis: the tube's own circle on either side.
        (Plane(p), Torus(a, big, r)) | (Torus(a, big, r), Plane(p))
            if *big > *r * (1.0 + 1e-9) && dot(p.z, a.z).abs() * (big + r) < tau && dot(sub(a.o, p.o), p.z).abs() < tau && !crate::budget::env_on!("BZK_NO_MERIDIAN_CIRCLES") =>
        {
            let e = unit(cross(p.z, a.z));
            Ssi::Curves([1.0, -1.0].iter().map(|s| circle(madd(a.o, e, s * big), p.z, Some(mul(e, *s)), *r)).collect())
        }
        (Plane(p), Cone(a, _, _)) | (Cone(a, _, _), Plane(p)) | (Plane(p), Torus(a, _, _)) | (Torus(a, _, _), Plane(p)) => {
            let c = dot(p.z, a.z);
            if c.abs() < 1.0 - 1e-12 {
                return Ssi::Unsupported("plane oblique to a cone or torus");
            }
            let t = dot(sub(p.o, a.o), p.z) / c;
            let ctr = add(a.o, mul(a.z, t));
            let s = if matches!(sa, Plane(_)) { sb } else { sa };
            match s {
                Cone(_, r, al) => {
                    // t is the height; the slant parameter is t / cos(al).
                    let rho = r + t * al.tan();
                    if rho.abs() < 1e3 * tau {
                        return Ssi::Unsupported("plane through a cone's apex");
                    }
                    if rho < 0.0 {
                        return Ssi::Curves(vec![]);
                    }
                    Ssi::Curves(vec![circle(ctr, a.z, Some(a.x), rho)])
                }
                Torus(_, rr, r) => {
                    let x = r * r - t * t;
                    if x.abs() < 1e3 * tau * r {
                        return Ssi::Unsupported("plane tangent to a torus");
                    }
                    if x < 0.0 {
                        return Ssi::Curves(vec![]);
                    }
                    let w = x.sqrt();
                    let mut v = vec![circle(ctr, a.z, Some(a.x), rr + w)];
                    if rr - w > 1e3 * tau {
                        v.push(circle(ctr, a.z, Some(a.x), rr - w));
                    } else if rr - w > -1e3 * tau {
                        return Ssi::Unsupported("torus circle through the axis");
                    }
                    Ssi::Curves(v)
                }
                _ => unreachable!(),
            }
        }
        (Sphere(p, r1), Sphere(q, r2)) => {
            let dv = sub(q.o, p.o);
            let d = len(dv);
            if d < 1e3 * tau {
                return if (r1 - r2).abs() < 1e3 * tau { Ssi::Unsupported("coincident spheres") } else { Ssi::Curves(vec![]) };
            }
            if d > r1 + r2 + 1e3 * tau || d < (r1 - r2).abs() - 1e3 * tau {
                return Ssi::Curves(vec![]);
            }
            if (d - r1 - r2).abs() < 1e3 * tau || (d - (r1 - r2).abs()).abs() < 1e3 * tau {
                return Ssi::Unsupported("spheres touching");
            }
            let n = mul(dv, 1.0 / d);
            let x = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
            Ssi::Curves(vec![circle(add(p.o, mul(n, x)), n, None, (r1 * r1 - x * x).sqrt())])
        }
        _ => {
            let (Some(a), Some(b)) = (axis_of(sa), axis_of(sb)) else { return Ssi::Unsupported("general surface") };
            let par = len(cross(a.z, b.z)) < 1e-12;
            // Distance of b's origin from a's axis.
            let q = sub(b.o, a.o);
            let off = len(sub(q, mul(a.z, dot(q, a.z))));
            let is_sphere = |s: &Surface| matches!(s, Sphere(..));
            if let (Cyl(_, r1), Cyl(_, r2)) = (sa, sb) {
                // Equal radii on axes that cross: two ellipses in the planes bisecting the
                // axes, crossing each other where the cylinders touch (the section is cut there,
                // see free crossings in section).
                if !par && (r1 - r2).abs() < 1e3 * tau && crossing_on() {
                    let w = cross(a.z, b.z);
                    let wl = len(w);
                    // Distance between the axes along their common normal.
                    let gap = dot(sub(b.o, a.o), mul(w, 1.0 / wl)).abs();
                    if gap < 1e3 * tau {
                        let w = mul(w, 1.0 / wl);
                        // The axes' crossing point: on a's axis where b's plane through w holds it.
                        let nb = cross(b.z, w);
                        let ta = dot(sub(b.o, a.o), nb) / dot(a.z, nb);
                        let o = add(a.o, mul(a.z, ta));
                        let r = 0.5 * (r1 + r2);
                        let (sp, dm) = (add(a.z, b.z), sub(a.z, b.z));
                        let (ls, ld) = (len(sp), len(dm));
                        // |a + b| = 2 cos(th/2), |a - b| = 2 sin(th/2).
                        let e1 = Curve::Ellipse { ax: Ax::new(o, mul(dm, 1.0 / ld), Some(mul(sp, 1.0 / ls))), a: r / (0.5 * ld), b: r };
                        let e2 = Curve::Ellipse { ax: Ax::new(o, mul(sp, 1.0 / ls), Some(mul(dm, 1.0 / ld))), a: r / (0.5 * ls), b: r };
                        return Ssi::Curves(vec![e1, e2]);
                    }
                }
                if par && off > 1e3 * tau {
                    // Parallel cylinders: lines through the crossings of two circles.
                    let (d, r1, r2) = (off, *r1, *r2);
                    if d > r1 + r2 + 1e3 * tau || d < (r1 - r2).abs() - 1e3 * tau {
                        return Ssi::Curves(vec![]);
                    }
                    if (d - r1 - r2).abs() < 1e3 * tau || (d - (r1 - r2).abs()).abs() < 1e3 * tau {
                        return Ssi::Unsupported("parallel cylinders touching");
                    }
                    let n = unit(sub(q, mul(a.z, dot(q, a.z))));
                    let x = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
                    let y = (r1 * r1 - x * x).sqrt();
                    let m = cross(a.z, n);
                    let f = add(a.o, mul(n, x));
                    return Ssi::Curves(vec![Curve::Line { p: add(f, mul(m, y)), d: a.z }, Curve::Line { p: sub(f, mul(m, y)), d: a.z }]);
                }
            }
            // A sphere is coaxial with any axis through its centre.
            let coax = if is_sphere(sa) && is_sphere(sb) {
                false
            } else if is_sphere(sa) {
                let q = sub(a.o, b.o);
                len(sub(q, mul(b.z, dot(q, b.z)))) < 1e3 * tau
            } else if is_sphere(sb) {
                off < 1e3 * tau
            } else {
                par && off < 1e3 * tau
            };
            if !coax {
                return Ssi::Unsupported("surfaces of revolution not coaxial");
            }
            if matches!(sa, Torus(..)) || matches!(sb, Torus(..)) {
                return Ssi::Unsupported("torus against a surface of revolution");
            }
            // Common axis: that of the non-sphere (or a's). Heights where the radii agree.
            let ax = if is_sphere(sa) { b } else { a };
            let z = ax.z;
            let h_of = |_s: &Surface, base: P3| dot(sub(base, ax.o), z);
            let (ha, hb) = (h_of(sa, a.o), h_of(sb, b.o));
            // The radius of each as a function of height on the common axis.
            let za = dot(a.z, z).signum();
            let zb = dot(b.z, z).signum();
            let rad = |s: &Surface, h0: f64, sg: f64, h: f64| radius_at(s, sg * (h - h0));
            // Roots of ra(h) - rb(h) by sampling over the spheres' extents or a wide range.
            let ext = |s: &Surface, h0: f64| match s {
                Sphere(_, r) => Some((h0 - r, h0 + r)),
                _ => None,
            };
            let (lo, hi) = match (ext(sa, ha), ext(sb, hb)) {
                (Some(x), Some(y)) => (x.0.max(y.0), x.1.min(y.1)),
                (Some(x), None) | (None, Some(x)) => x,
                (None, None) => {
                    // Two of cylinder and cone: linear radii, one root at most.
                    let f = |h: f64| rad(sa, ha, za, h).unwrap() - rad(sb, hb, zb, h).unwrap();
                    let (f0, f1) = (f(0.0), f(1.0));
                    let s = f1 - f0;
                    if s.abs() < 1e-12 {
                        return if f0.abs() < 1e3 * tau { Ssi::Unsupported("coincident surfaces of revolution") } else { Ssi::Curves(vec![]) };
                    }
                    let h = -f0 / s;
                    let r = rad(sa, ha, za, h).unwrap();
                    if r < 1e3 * tau {
                        return if r > -1e3 * tau { Ssi::Unsupported("circle at an apex") } else { Ssi::Curves(vec![]) };
                    }
                    return Ssi::Curves(vec![circle(add(ax.o, mul(z, h)), z, Some(ax.x), r)]);
                }
            };
            if hi <= lo {
                return Ssi::Curves(vec![]);
            }
            let f = |h: f64| match (rad(sa, ha, za, h), rad(sb, hb, zb, h)) {
                (Some(x), Some(y)) => x - y,
                _ => f64::NAN,
            };
            let n = 256;
            let mut out = Vec::new();
            let hs: Vec<f64> = (0..=n).map(|i| lo + (hi - lo) * (i as f64 + 0.5) / (n as f64 + 1.0)).collect();
            let fs: Vec<f64> = hs.iter().map(|&h| f(h)).collect();
            for i in 0..n {
                let (f0, f1) = (fs[i], fs[i + 1]);
                if !(f0.is_finite() && f1.is_finite()) {
                    return Ssi::Unsupported("radius undefined");
                }
                if f0.abs() < 1e3 * tau {
                    return Ssi::Unsupported("surfaces of revolution touching");
                }
                if (f0 < 0.0) != (f1 < 0.0) {
                    let (mut x0, mut x1) = (hs[i], hs[i + 1]);
                    for _ in 0..200 {
                        let m = 0.5 * (x0 + x1);
                        if (f(m) < 0.0) == (f0 < 0.0) { x0 = m } else { x1 = m }
                        if x1 - x0 < 1e-15 * (1.0 + x0.abs()) {
                            break;
                        }
                    }
                    let h = 0.5 * (x0 + x1);
                    let r = rad(sa, ha, za, h).unwrap();
                    if r < 1e3 * tau {
                        return Ssi::Unsupported("circle at an apex");
                    }
                    out.push(circle(add(ax.o, mul(z, h)), z, Some(ax.x), r));
                } else if i > 0 && f0.abs() < fs[i - 1].abs() && f0.abs() < f1.abs() && f0.abs() < 1e-2 * (hi - lo) {
                    return Ssi::Unsupported("surfaces of revolution nearly touching");
                }
            }
            Ssi::Curves(out)
        }
    }
}

/// Parameter of a point on an analytic curve.
/// Samples of an analytic intersection curve from t0 to t1 with the ends replaced by p0 and p1,
/// parameters chained from `hint` (those at t0), tangents along the curve.
fn arc_samples(c: &Curve, t0: f64, t1: f64, p0: P3, p1: P3, sa: &Surface, sb: &Surface, hint: (P2, P2), scale: f64) -> Option<Vec<crate::gbool::XS>> {
    let n = match c {
        Curve::Line { .. } => ((t1 - t0).abs() / (0.02 * scale)).ceil().max(4.0) as usize,
        _ => ((t1 - t0).abs() / (TAU / 128.0)).ceil().max(4.0) as usize,
    };
    let (mut ha, mut hb) = hint;
    let mut out = Vec::with_capacity(n + 1);
    for i in 0..=n {
        let p = if i == 0 { p0 } else if i == n { p1 } else { c.at(t0 + (t1 - t0) * i as f64 / n as f64) };
        ha = sa.invert(p, Some(ha));
        hb = sb.invert(p, Some(hb));
        let t = crate::gbool::xtangent(sa, sb, ha, hb)?;
        let along = sub(c.at(t0 + (t1 - t0) * ((i as f64 + 0.5) / n as f64).min(1.0)), c.at(t0 + (t1 - t0) * ((i as f64 - 0.5) / n as f64).max(0.0)));
        out.push(crate::gbool::XS { p, ua: ha, ub: hb, d: if dot(t, along) < 0.0 { mul(t, -1.0) } else { t } });
    }
    Some(out)
}

fn curve_param(c: &Curve, p: P3) -> Option<f64> {
    match c {
        Curve::Line { p: o, d } => Some(dot(sub(p, *o), *d)),
        Curve::Circle { ax, .. } => {
            let q = ax.local(p);
            Some(q[1].atan2(q[0]).rem_euclid(TAU))
        }
        Curve::Ellipse { ax, a, b } => {
            let q = ax.local(p);
            let mut t = (q[1] / b).atan2(q[0] / a);
            // The eccentric angle is exact on the ellipse; off it, the nearest point (Newton on
            // the distance's derivative, from the eccentric angle; kept only if nearer).
            if ell_near_on() && (a - b).abs() > 1e-12 * a.abs().max(b.abs()) {
                let d2 = |t: f64| (a * t.cos() - q[0]).powi(2) + (b * t.sin() - q[1]).powi(2);
                let t0 = t;
                let mut x = t;
                for _ in 0..8 {
                    let (c, s) = (x.cos(), x.sin());
                    let (ex, ey) = (a * c - q[0], b * s - q[1]);
                    let g = -ex * a * s + ey * b * c;
                    let h = a * a * s * s + b * b * c * c - ex * a * c - ey * b * s;
                    if !(h > 0.0) {
                        break;
                    }
                    let dx = g / h;
                    x -= dx;
                    if dx.abs() < 1e-15 {
                        break;
                    }
                }
                if x.is_finite() && (x - t0).abs() < 0.5 && d2(x) < d2(t0) {
                    t = x;
                }
            }
            Some(t.rem_euclid(TAU))
        }
        Curve::Nurbs(_) => None,
    }
}

/// Roots of the surface's implicit function along an edge, strictly inside its parameter range.
/// None where the edge touches the surface without crossing, crosses it at or near an end, or
/// lies on it.
pub static ROOTS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
fn pair_analytic() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_ALL_ANALYTIC").is_none())
}

fn closed_fix() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_CLOSED_FIX").is_none())
}

fn tight_cls() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_TIGHT").is_none())
}

thread_local! {
    /// Whether an edge's end on the surface is told as a touch (else: refused).
    static ENDS_TOUCH: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    static TOUCH_T: std::cell::RefCell<Vec<f64>> = const { std::cell::RefCell::new(Vec::new()) };
}

fn tight_touch_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_TIGHT_TOUCH").is_none())
}

fn touch_face_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_TOUCH_FACE").is_none())
}

fn edge_tight_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_EDGE_TIGHT").is_none())
}

/// Faces whose stretches of a tangent ruling are apart do not touch (BZK_NO_TANGENT_SPAN).
fn tangent_span_on() -> bool {
    !crate::budget::env_on!("BZK_NO_TANGENT_SPAN")
}

fn tangent_edge_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_TANGENT_EDGE").is_some())
}

fn tangent_miss() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_TANGENT_MISS").is_none())
}

/// Distance between the segment a-b and the line through p along unit d.
fn seg_line_dist(a: P3, b: P3, p: P3, d: P3) -> f64 {
    // Components across the line: the segment's distance to the line is that of its projection
    // onto the plane normal to d to the point p there.
    let perp = |x: P3| {
        let q = sub(x, p);
        sub(q, mul(d, dot(q, d)))
    };
    let (qa, qb) = (perp(a), perp(b));
    let ab = sub(qb, qa);
    let l2 = dot(ab, ab);
    let t = if l2 > 0.0 { (-dot(qa, ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
    len(add(qa, mul(ab, t)))
}

fn far_skip() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_FAR_SKIP").is_none())
}

fn golden_exit() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_GOLDEN_EXIT").is_none())
}

/// The band at an edge's end in units of its vertices' tolerance; 0 (the default) sets it by how far
/// apart the edges at that vertex really end.
fn end_factor() -> f64 {
    static ON: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("BZK_END_FACTOR").ok().and_then(|x| x.parse().ok()).unwrap_or(0.0))
}

/// Per vertex, the largest distance between the ends of two edges meeting there.
fn end_spread(at: &[Vec<P3>]) -> Vec<f64> {
    at.iter().map(|ps| ps.iter().enumerate().flat_map(|(i, p)| ps[..i].iter().map(move |q| dist(*p, *q))).fold(0.0, f64::max)).collect()
}

/// Where the edges at each vertex end, on their curves.
fn edge_ends(g: &GBrep) -> Vec<Vec<P3>> {
    let mut at: Vec<Vec<P3>> = vec![Vec::new(); g.verts.len()];
    for e in &g.edges {
        if let Some(c) = &e.curve {
            at[e.v0].push(c.at(e.t0));
            at[e.v1].push(c.at(e.t1));
        }
    }
    at
}

fn tip_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_TIP").is_none())
}

fn sheet_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_SHEET").is_none())
}

fn same_side_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_SAME_SIDE").is_none())
}

fn end_dip_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_END_DIP").is_none())
}

fn fast_roots() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_FAST_ROOTS").is_none())
}

fn edge_roots(c: &Curve, t0: f64, t1: f64, s: &Surface, tau: f64, scale: f64, cover: Option<&crate::gfree::FaceCover>, hull: Option<&crate::gfree::Hull>, etol: [f64; 2]) -> Option<Vec<f64>> {
    ROOTS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    TOUCH_T.with(|x| x.borrow_mut().clear());
    // A parametric surface: by enclosure, which misses no crossing. The signed distance below
    // is one to a foot point that may jump between two parts of the surface.
    if let Some(cv) = cover {
        let near = |t: f64| crate::gfree::comes_near(s, cv, c.at(t), 1e3 * tau).unwrap_or(true);
        if near(t0) || near(t1) {
            return dbg("an edge ends on the other surface");
        }
        if let Some(hits) = crate::gfree::curve_hits(c, t0, t1, s, cv, scale) {
            if hits.iter().any(|(t, uv)| dot(unit(c.d1(*t).1), unit(s.normal(uv[0], uv[1]))).abs() < 1e-4) {
                return dbg("an edge crosses the other surface at a grazing angle");
            }
            return Some(hits.into_iter().map(|x| x.0).collect());
        }
    }
    // A parametric surface has no implicit function: the signed distance to its foot point
    // instead (projection, continued from the last foot), without the Lipschitz shortcut (a
    // foot that is only a local nearest point would not bound the distance), sampled densely
    // and each root checked to lie on the surface.
    let param = implicit(s, [0.0; 3]).is_none();
    let foot: std::cell::Cell<Option<P2>> = std::cell::Cell::new(None);
    let pdist = |p: P3, hint: Option<P2>| -> (f64, P2, f64) {
        let uv = s.invert(p, hint);
        let (q, su, sv) = s.d1(uv[0], uv[1]);
        let r = sub(p, q);
        let nn = cross(su, sv);
        let l = len(nn);
        let g = if l > 0.0 { dot(r, nn) / l } else { len(r) };
        (g, uv, len(r))
    };
    let g = |t: f64| -> f64 {
        let p = c.at(t);
        if !param {
            return implicit(s, p).unwrap();
        }
        let (g, uv, _) = pdist(p, foot.get());
        foot.set(Some(uv));
        g
    };
    // The band within which a touch cannot be told from a miss or a crossing: an analytic edge
    // against an implicit surface has exact values (rounding only), so a narrower band.
    // A spline edge is as exact as its own tolerance.
    let sharp = !matches!(c, Curve::Nurbs(_)) || etol[0].max(etol[1]) < 100.0 * tau && !crate::budget::env_on!("BZK_NO_SPLINE_TOUCH");
    let ttol = if !param && sharp && tight_touch_on() { plane_same() * tau } else { 1e4 * tau };
    let n = match c {
        Curve::Line { .. } => 32,
        Curve::Circle { .. } | Curve::Ellipse { .. } => 64,
        Curve::Nurbs(nb) => (8 * nb.pw.len()).clamp(64, 2048),
    };
    let n = if param { n.max(256) } else { n };
    // Samples at the spacing (t1 - t0) / n only where a root is possible: the implicit
    // functions change no faster than distance (gradient of length 1), so an interval whose end
    // values have one sign and |g(a)| + |g(b)| above its arc length (bounded by its length in t
    // times 1.5 the largest speed at its ends and middle) holds no root.
    // Lines and circles have one speed; an ellipse's is at most its larger radius.
    let cspeed = match c {
        Curve::Line { d, .. } => Some(len(*d)),
        Curve::Circle { r, .. } => Some(r.abs()),
        Curve::Ellipse { a, b, .. } => Some(a.abs().max(b.abs())),
        _ => None,
    };
    let speed = |t: f64| cspeed.unwrap_or_else(|| len(c.d1(t).1));
    let fine = (t1 - t0) / n as f64;
    let mut ts: Vec<f64> = Vec::with_capacity(64);
    let mut gs: Vec<f64> = Vec::with_capacity(64);
    let n0 = n.min(16);
    let mut stack: Vec<(f64, f64, f64, f64)> = Vec::new();
    let top: Vec<f64> = (0..=n0).map(|i| t0 + (t1 - t0) * i as f64 / n0 as f64).collect();
    let gtop: Vec<f64> = top.iter().map(|&t| g(t)).collect();
    for i in (0..n0).rev() {
        stack.push((top[i], top[i + 1], gtop[i], gtop[i + 1]));
    }
    ts.push(t0);
    gs.push(gtop[0]);
    while let Some((a, b, ga, gb)) = stack.pop() {
        let w = b - a;
        let clear = if param {
            // Farther from the balls covering the face's part of the surface than half the
            // interval's length: no crossing there.
            hull.map_or(false, |h| h.dist_lb(c.at(0.5 * (a + b))) > 0.75 * w * cspeed.unwrap_or_else(|| speed(a).max(speed(b)).max(speed(0.5 * (a + b)))) + 1e3 * tau)
        } else {
            (ga < 0.0) == (gb < 0.0) && ga.abs() + gb.abs() > 1.5 * w * cspeed.unwrap_or_else(|| speed(a).max(speed(b)).max(speed(0.5 * (a + b))))
        };
        if clear || w <= fine * 1.000001 {
            ts.push(b);
            gs.push(gb);
            continue;
        }
        let k = ((w / fine).round() as usize).clamp(2, 8);
        let sub: Vec<f64> = (0..=k).map(|j| if j == k { b } else { a + w * j as f64 / k as f64 }).collect();
        let gsub: Vec<f64> = sub.iter().enumerate().map(|(j, &t)| if j == 0 { ga } else if j == k { gb } else { g(t) }).collect();
        for j in (0..k).rev() {
            stack.push((sub[j], sub[j + 1], gsub[j], gsub[j + 1]));
        }
    }
    let n = ts.len() - 1;
    // An end this close to the surface cannot be put on one side. Exact values (an analytic
    // edge against an implicit surface): the band is set by the tolerances of the edge and its
    // vertices, not by a fixed fraction of the size.
    let eband = etol.map(|x| if !param && !matches!(c, Curve::Nurbs(_)) && tight_touch_on() { (10.0 * tau).max(x) } else { 1e3 * tau });
    // On the surface, but perhaps far from the face: a touch, which counts only inside the face.
    let mut ends_on = [false; 2];
    for (i, j, t) in [(0, 1, t0), (n, n - 1, t1)] {
        if gs[i].abs() < eband[(i > 0) as usize] && ENDS_TOUCH.with(|x| x.get()) && gs[j].abs() >= eband[(i > 0) as usize] {
            TOUCH_T.with(|x| x.borrow_mut().push(t));
            gs[i] = eband[(i > 0) as usize].copysign(gs[j]);
            ends_on[(i > 0) as usize] = true;
        }
    }
    if gs[0].abs() < eband[0] || gs[n].abs() < eband[1] {
        if crate::budget::debug_on() {
            eprintln!("edge end on surface: g {:e} {:e} tau {tau:e} curve {:?} surf {:?}", gs[0], gs[n], c, s);
        }
        return dbg("an edge ends on the other surface");
    }
    // A line parallel to a cylinder keeps its distance: with both ends clear of it, it misses it.
    if let (Curve::Line { d, .. }, Surface::Cyl(a, _)) = (c, s) {
        if len(cross(*d, a.z)) * (t1 - t0).abs() < tau && (gs[0] < 0.0) == (gs[n] < 0.0) && !crate::budget::env_on!("BZK_NO_LINE_TOUCH") {
            return Some(Vec::new());
        }
    }
    if gs.iter().all(|x| x.abs() < ttol.min(1e3 * tau)) {
        return dbg("an edge lies on the other surface");
    }
    // The root in [a, b] (g(a) = ga and g(b) = gb of opposite signs): regula falsi with the
    // Illinois rule, which keeps the bracket and converges superlinearly; a step that is not
    // inside the bracket halves it instead.
    let bisect = |mut a: f64, mut b: f64, mut ga: f64, mut gb: f64| -> f64 {
        if fast_roots() {
            let mut side = 0;
            for _ in 0..200 {
                if (b - a).abs() < 1e-15 * (t1 - t0).abs().max(1e-300) {
                    break;
                }
                let mut m = (a * gb - b * ga) / (gb - ga);
                if !(m > a && m < b) {
                    m = 0.5 * (a + b);
                }
                let gm = g(m);
                if gm.abs() <= 1e-6 * tau {
                    return m;
                }
                if (gm < 0.0) == (ga < 0.0) {
                    a = m;
                    ga = gm;
                    if side == -1 {
                        gb *= 0.5;
                    }
                    side = -1;
                } else {
                    b = m;
                    gb = gm;
                    if side == 1 {
                        ga *= 0.5;
                    }
                    side = 1;
                }
            }
            return 0.5 * (a + b);
        }
        let _ = gb;
        for _ in 0..200 {
            let m = 0.5 * (a + b);
            if (g(m) < 0.0) == (ga < 0.0) { a = m } else { b = m }
            if (b - a).abs() < 1e-15 * (t1 - t0).abs().max(1e-300) {
                break;
            }
        }
        0.5 * (a + b)
    };
    let mut roots = Vec::new();
    for i in 0..n {
        if (gs[i] < 0.0) != (gs[i + 1] < 0.0) {
            roots.push(bisect(ts[i], ts[i + 1], gs[i], gs[i + 1]));
        }
    }
    // A local minimum of |g| without a sign change: a touch, or two roots between samples.
    let mut dips: Vec<(usize, usize)> = (1..n)
        .filter(|&i| gs[i].abs() <= gs[i - 1].abs() && gs[i].abs() <= gs[i + 1].abs() && (gs[i - 1] < 0.0) == (gs[i] < 0.0) && (gs[i + 1] < 0.0) == (gs[i] < 0.0))
        .map(|i| (i - 1, i + 1))
        .collect();
    // The first and last interval, and one next to a sign change, can hold such a minimum while
    // the samples show none: |g| falls into the interval from its lower end.
    if end_dip_on() {
        for i in 0..n {
            let same = (gs[i] < 0.0) == (gs[i + 1] < 0.0);
            let w = ts[i + 1] - ts[i];
            if !same || !(w > 0.0) {
                continue;
            }
            let h = 1e-6 * w;
            let falls = if gs[i].abs() <= gs[i + 1].abs() {
                (i == 0 || (gs[i - 1] < 0.0) != (gs[i] < 0.0)) && g(ts[i] + h).abs() < gs[i].abs()
            } else {
                (i + 1 == n || (gs[i + 2] < 0.0) != (gs[i + 1] < 0.0)) && g(ts[i + 1] - h).abs() < gs[i + 1].abs()
            };
            if falls {
                dips.push((i, i + 1));
            }
        }
    }
    for (i0, i1) in dips {
        {
            let i = i0;
            // Golden-section search for the smallest |g| between the neighbours.
            let (mut a, mut b) = (ts[i0], ts[i1]);
            let r = 0.5 * (5f64.sqrt() - 1.0);
            let mut c1 = b - r * (b - a);
            let mut c2 = a + r * (b - a);
            let (mut g1, mut g2) = (g(c1), g(c2));
            let mut split = None;
            for _ in 0..100 {
                // A point of the other sign: two crossings between the samples, each found by
                // bisection on its side of that point.
                if (g1 < 0.0) != (gs[i] < 0.0) {
                    split = Some((c1, g1));
                    break;
                }
                if (g2 < 0.0) != (gs[i] < 0.0) {
                    split = Some((c2, g2));
                    break;
                }
                if g1.abs() < g2.abs() {
                    b = c2;
                    c2 = c1;
                    g2 = g1;
                    c1 = b - r * (b - a);
                    g1 = g(c1);
                } else {
                    a = c1;
                    c1 = c2;
                    g1 = g2;
                    c2 = a + r * (b - a);
                    g2 = g(c2);
                }
                if (b - a).abs() < 1e-12 * (t1 - t0).abs() {
                    break;
                }
                // |g| changes no faster than the speed: once the larger of the two values less
                // the speed times the bracket's width is above the touching tolerance, no point
                // of the bracket is a touch or has the other sign, so the search cannot end
                // differently.
                if golden_exit() {
                    let l = 1.5 * cspeed.unwrap_or_else(|| speed(a).max(speed(b)).max(speed(0.5 * (a + b))));
                    if g1.abs().max(g2.abs()) - l * (b - a) > ttol {
                        break;
                    }
                }
            }
            if let Some((m, gm)) = split {
                roots.push(bisect(ts[i0], m, gs[i0], gm));
                roots.push(bisect(m, ts[i1], gm, gs[i1]));
                continue;
            }
            // A straight edge's distance from a plane changes evenly: it has no touch inside, only
            // an end near the plane, however slowly the edge leaves it.
            if matches!((c, s), (Curve::Line { .. }, Surface::Plane(_))) && !crate::budget::env_on!("BZK_NO_FLAT_TOUCH") {
                continue;
            }
            if g1.abs().min(g2.abs()) < ttol {
                // An arc that runs out along the surface is nearest at its end, which is noted already.
                let tm = if g1.abs() < g2.abs() { c1 } else { c2 };
                let runs_out = |k: usize, t: f64| ends_on[k] && (0..=8).all(|j| g(t + (tm - t) * j as f64 / 8.0).abs() < eband[k]);
                if (i0 == 0 && runs_out(0, t0) || i1 == n && runs_out(1, t1)) && !crate::budget::env_on!("BZK_NO_RUNS_OUT") {
                    continue;
                }
                // Left to the caller, which knows the face: a touch outside it is no contact.
                // Only an isolated touch (the edge clear of the surface at the neighbouring
                // samples); an edge along the surface is refused here.
                // A line that is not along a cylinder leaves it on both sides of the touch, however close
                // the edge's end is.
                let alone = match (c, s) {
                    (Curve::Line { d, .. }, Surface::Cyl(a, _)) => !crate::budget::env_on!("BZK_NO_LINE_TOUCH") && len(cross(*d, a.z)) > 1e-2 * len(*d),
                    _ => false,
                };
                if touch_face_on() && (alone || gs[i0].abs() > ttol && gs[i1].abs() > ttol) {
                    TOUCH_T.with(|x| x.borrow_mut().push(tm));
                    continue;
                }
                if crate::budget::debug_on() {
                    eprintln!("edge touch: gmin {:e} ttol {ttol:e} nb {:e} {:e} touch_face {} curve {:?} surf {:?}", g1.abs().min(g2.abs()), gs[i0], gs[i1], touch_face_on(), std::mem::discriminant(c), std::mem::discriminant(s));
                }
                return dbg("an edge touches the other surface");
            }
        }
    }
    if param {
        // A sign change of the signed distance is a crossing only where the foot point is on
        // the surface (else the foot sits on the domain's edge and the edge passes beside it);
        // a root off the surface is checked again from a fresh (global) projection.
        let mut kept = Vec::new();
        for &t in &roots {
            let p = c.at(t);
            let (_, uv, d) = pdist(p, foot.get());
            let (uv, d) = if d < 1e3 * tau { (uv, d) } else { let (_, u2, d2) = pdist(p, None); (u2, d2) };
            if d < 1e3 * tau {
                kept.push(t);
                continue;
            }
            // Off the surface even from a fresh (grid) projection: the sign changed where the
            // foot point jumps (the edge passes a centre of curvature or beside the domain's
            // edge), not on the surface.
            if crate::budget::debug_on() {
                eprintln!("param root off (dropped): t {t} p {p:?} uv {uv:?} d {d:e}");
            }
        }
        roots = kept;
    }
    // Two crossings with nothing but rounding between them: a touch.
    let slope = |t: f64| {
        let h = 1e-6 * (t1 - t0).abs();
        (g(t + h) - g(t - h)) / (2.0 * h)
    };
    roots.sort_by(|a, b| a.partial_cmp(b).unwrap());
    if !param && touch_face_on() && !crate::budget::env_on!("BZK_NO_TOUCH_PAIR") {
        let mut i = 0;
        while i + 1 < roots.len() {
            let (a, b) = (roots[i], roots[i + 1]);
            let shallow = |t: f64| slope(t).abs() < 1e-4 * len(c.d1(t).1);
            if shallow(a) && shallow(b) && (1..8).all(|k| g(a + (b - a) * k as f64 / 8.0).abs() < 10.0 * tau) {
                TOUCH_T.with(|x| x.borrow_mut().push(0.5 * (a + b)));
                roots.drain(i..i + 2);
            } else {
                i += 1;
            }
        }
    }
    // A crossing where the edge is nearly tangent to the surface is refused too.
    for &t in &roots {
        let h = 1e-6 * (t1 - t0).abs();
        let slope = slope(t);
        let speed = len(c.d1(t).1);
        if slope.abs() < 1e-4 * speed {
            if crate::budget::debug_on() {
                eprintln!("grazing root: t {t} p {:?} g {:e} g+-h {:e} {:e} (h {h:e}) roots {roots:?} pdist {:?}", c.at(t), g(t), g(t - h), g(t + h), if param { Some(pdist(c.at(t), None)) } else { None });
            }
            return dbg("an edge crosses the other surface at a grazing angle");
        }
    }
    roots.sort_by(|a, b| a.partial_cmp(b).unwrap());
    Some(roots)
}

/// A box holding the edge (conservative: a whole circle, the control polygon of a spline).
fn edge_box(ed: &crate::gbrep::GEdge) -> Option<(P3, P3)> {
    let c = ed.curve.as_ref()?;
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut put = |p: P3, r: f64| {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k] - r);
            hi[k] = hi[k].max(p[k] + r);
        }
    };
    match c {
        Curve::Line { .. } => {
            put(c.at(ed.t0), 0.0);
            put(c.at(ed.t1), 0.0);
        }
        Curve::Circle { ax, r } => put(ax.o, *r),
        Curve::Ellipse { ax, a, .. } => put(ax.o, *a),
        Curve::Nurbs(nb) => {
            for q in &nb.pw {
                if q[3] <= 0.0 {
                    return None;
                }
                put([q[0] / q[3], q[1] / q[3], q[2] / q[3]], 0.0);
            }
        }
    }
    Some((lo, hi))
}

/// Kinds of the face pairs whose boxes meet, and what the closed forms say of each (debugging).
fn census(a: &GBrep, b: &GBrep, tau: f64) {
    let kind = |s: &Surface| match s {
        Surface::Plane(_) => "plane",
        Surface::Cyl(..) => "cyl",
        Surface::Cone(..) => "cone",
        Surface::Sphere(..) => "sphere",
        Surface::Torus(..) => "torus",
        Surface::Nurbs(_) => "nurbs",
        Surface::Extrusion(..) => "extrusion",
        Surface::Revolution(..) => "revolution",
    };
    let ba: Vec<(P3, P3)> = (0..a.faces.len()).map(|f| face_box(a, f)).collect();
    let bb: Vec<(P3, P3)> = (0..b.faces.len()).map(|f| face_box(b, f)).collect();
    let mut seen: std::collections::BTreeMap<String, usize> = Default::default();
    for fa in 0..a.faces.len() {
        for fb in 0..b.faces.len() {
            let (x, y) = (&ba[fa], &bb[fb]);
            if !(0..3).all(|k| x.0[k] <= y.1[k] && y.0[k] <= x.1[k]) {
                continue;
            }
            let (sa, sb) = (&a.faces[fa].surf, &b.faces[fb].surf);
            let (ka, kb) = (kind(sa), kind(sb));
            let (k1, k2) = if ka <= kb { (ka, kb) } else { (kb, ka) };
            let r = if implicit(sa, [0.0; 3]).is_none() || implicit(sb, [0.0; 3]).is_none() {
                "no closed form".to_string()
            } else {
                match ssi(sa, sb, tau) {
                    Ssi::Curves(_) => "curves".to_string(),
                    Ssi::Unsupported(w) => w.to_string(),
                }
            };
            *seen.entry(format!("{k1}/{k2}: {r}")).or_default() += 1;
        }
    }
    for (k, n) in seen {
        eprintln!("census {k} x{n}");
    }
}

/// Distance between segments a0-a1 and b0-b1.
fn seg_seg(a0: P3, a1: P3, b0: P3, b1: P3) -> f64 {
    let (d1, d2, r) = (sub(a1, a0), sub(b1, b0), sub(a0, b0));
    let (a, e, f) = (dot(d1, d1), dot(d2, d2), dot(d2, r));
    let (s, t);
    if a <= 1e-300 && e <= 1e-300 {
        return dist(a0, b0);
    }
    if a <= 1e-300 {
        s = 0.0;
        t = (f / e).clamp(0.0, 1.0);
    } else {
        let c = dot(d1, r);
        if e <= 1e-300 {
            t = 0.0;
            s = (-c / a).clamp(0.0, 1.0);
        } else {
            let b = dot(d1, d2);
            let den = a * e - b * b;
            let mut s0 = if den > 1e-300 { ((b * f - c * e) / den).clamp(0.0, 1.0) } else { 0.0 };
            let mut t0 = (b * s0 + f) / e;
            if t0 < 0.0 {
                t0 = 0.0;
                s0 = (-c / a).clamp(0.0, 1.0);
            } else if t0 > 1.0 {
                t0 = 1.0;
                s0 = ((b - c) / a).clamp(0.0, 1.0);
            }
            s = s0;
            t = t0;
        }
    }
    dist(add(a0, mul(d1, s)), add(b0, mul(d2, t)))
}

/// Whether two polylines come as near to each other as d somewhere. Halves whose boxes are further apart are
/// left out, so fine ones cost little.
fn lines_near(a: &[P3], b: &[P3], d: f64) -> bool {
    if a.len() < 2 || b.len() < 2 {
        return false;
    }
    let span = |l: &[P3]| l.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), p| ([0, 1, 2].map(|i| p[i].min(lo[i])), [0, 1, 2].map(|i| p[i].max(hi[i]))));
    let (x, y) = (span(a), span(b));
    if (0..3).any(|i| x.0[i] - y.1[i] > d || y.0[i] - x.1[i] > d) {
        return false;
    }
    if a.len() < 6 && b.len() < 6 {
        return !a.windows(2).all(|u| b.windows(2).all(|v| seg_seg(v[0], v[1], u[0], u[1]) > d));
    }
    if a.len() >= b.len() {
        let m = a.len() / 2;
        lines_near(&a[..=m], b, d) || lines_near(&a[m..], b, d)
    } else {
        let m = b.len() / 2;
        lines_near(a, &b[..=m], d) || lines_near(a, &b[m..], d)
    }
}

fn circle_dom() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_CIRCLE_DOM").is_none())
}

/// A face's boundary, sampled finely, for point-in-face tests.
struct FDom<'a> {
    /// The surface's enclosing pieces over the face's parameters, once needed.
    cover: std::cell::OnceCell<Option<Box<crate::gfree::FaceCover>>>,
    /// Where the face comes from, and how finely to sample it when a point is too close to
    /// this (coarser) boundary to decide: the finer domain is made then, once.
    src: Option<(&'a GBrep, usize, f64)>,
    band: f64,
    fine: std::cell::OnceCell<Option<Box<FDom<'a>>>>,
    /// A still finer domain with its margin, for points the fine one leaves undecided.
    tight: std::cell::OnceCell<Option<(Box<FDom<'a>>, f64)>>,
    /// As tight, a tenth as far from the boundary.
    tightest: std::cell::OnceCell<Option<(Box<FDom<'a>>, f64)>>,
    /// Measured deviation of the parameter polygon from the 3D boundary (0 if not measured).
    dev: f64,
    polys: Vec<Vec<P2>>,
    /// Boundary polylines per edge use in 3D, without seams (the face lies on both sides).
    pts: Vec<Vec<P3>>,
    period: Option<f64>,
    /// Runs of boundary segments with their boxes: (polyline, first point, last point, box).
    pbox: Vec<(usize, usize, usize, [f64; 6])>,
    /// Runs of parameter polygon segments (i-1, i) for i in first..end, with their boxes.
    ubox: Vec<(usize, usize, usize, [f64; 4])>,
}

fn face_dom<'a>(g: &'a GBrep, f: usize, defl: f64, fine: Option<f64>) -> Option<FDom<'a>> {
    face_dom_m(g, f, defl, fine, false)
}

/// As face_dom; with `measure`, also how far the parameter polygon's points lie from the 3D
/// boundary samples (the parameter curves' deviation, which a tight margin must cover).
fn face_dom_m<'a>(g: &'a GBrep, f: usize, defl: f64, fine: Option<f64>, measure: bool) -> Option<FDom<'a>> {
    let face = &g.faces[f];
    let mut dev: f64 = 0.0;
    let mut polys = Vec::new();
    let mut pts = Vec::new();
    for w in &face.wires {
        let mut poly = Vec::new();
        for &(e, fw) in w {
            let ed = &g.edges[e];
            let seam = face.wires.iter().flatten().filter(|x| x.0 == e).count() > 1;
            let mut p3: Vec<P3> = Vec::new();
            let Some(c) = &ed.curve else {
                // A degenerate edge (pole, apex): its parameter curve still bounds the face.
                let (_, p1, p2) = ed.pcs.iter().find(|x| x.0 == f)?;
                let pc = if !fw && p2.is_some() { p2.as_ref().unwrap() } else { p1 };
                let pt = g.verts[ed.v0].p;
                for k in 0..8 {
                    let s = k as f64 / 8.0;
                    let t = if fw { ed.t0 + (ed.t1 - ed.t0) * s } else { ed.t1 - (ed.t1 - ed.t0) * s };
                    poly.push(pc.at(t));
                    p3.push(pt);
                }
                pts.push(p3);
                continue;
            };
            let pc = ed.pcs.iter().find(|x| x.0 == f).map(|x| if !fw && x.2.is_some() { x.2.as_ref().unwrap() } else { &x.1 });
            let uv_at = |t: f64| -> Option<P2> {
                match (&face.surf, pc) {
                    (Surface::Plane(ax), _) => {
                        let q = ax.local(c.at(t));
                        Some([q[0], q[1]])
                    }
                    (_, Some(pc)) => Some(pc.at(t)),
                    _ => None,
                }
            };
            let par = |s: f64| if fw { ed.t0 + (ed.t1 - ed.t0) * s } else { ed.t1 - (ed.t1 - ed.t0) * s };
            let conic = match c {
                Curve::Circle { ax, r } => Some((ax, *r, *r)),
                Curve::Ellipse { ax, a, b } => Some((ax, *a, *b)),
                _ => None,
            };
            if let (Some((ax, ra, rb)), true) = (conic, circle_dom()) {
                // A circle's chord of angle h leaves it by r (1 - cos(h / 2)); an ellipse's by at
                // most a h^2 / 8 (its second derivative is at most a): as many equal steps as that
                // bound needs (at least the 8 of the general case), the points by rotation, with
                // the exact angle every 64 steps.
                let (t0, t1) = (par(0.0), par(1.0));
                let h = if ra == rb { 2.0 * (1.0 - 0.5 * defl / ra).clamp(-1.0, 1.0).acos() } else { (4.0 * defl / ra).sqrt() };
                let n = if h > 0.0 { ((t1 - t0).abs() / h).ceil().clamp(8.0, 8.0 * 65536.0) as usize } else { 8 * 65536 };
                let dt = (t1 - t0) / n as f64;
                let (ds, dc) = dt.sin_cos();
                let (mut sn, mut cs) = (0.0, 1.0);
                for k in 0..=n {
                    if k % 64 == 0 {
                        (sn, cs) = (t0 + dt * k as f64).sin_cos();
                    }
                    let q = add(ax.o, add(mul(ax.x, ra * cs), mul(ax.y, rb * sn)));
                    let q = if k == 0 { c.at(t0) } else if k == n { c.at(t1) } else { q };
                    if k < n {
                        let uv = uv_at(t0 + dt * k as f64)?;
                        if measure {
                            dev = dev.max(dist(face.surf.at(uv[0], uv[1]), q));
                        }
                        poly.push(uv);
                    }
                    p3.push(q);
                    (sn, cs) = (sn * dc + cs * ds, cs * dc - sn * ds);
                }
                if !seam {
                    pts.push(p3);
                }
                continue;
            }
            let n0 = 8;
            let mut ss: Vec<(f64, P3)> = (0..=n0).map(|k| {
                let s = k as f64 / n0 as f64;
                (s, c.at(par(s)))
            }).collect();
            let mut out = vec![ss[0]];
            let mut stack: Vec<((f64, P3), (f64, P3), u32)> = ss.windows(2).rev().map(|w| (w[0], w[1], 0)).collect();
            ss.clear();
            while let Some((a, b, d)) = stack.pop() {
                let sm = 0.5 * (a.0 + b.0);
                let pm = c.at(par(sm));
                if d < 16 && dist(pm, mul(add(a.1, b.1), 0.5)) > 0.5 * defl {
                    stack.push(((sm, pm), b, d + 1));
                    stack.push((a, (sm, pm), d + 1));
                } else {
                    out.push(b);
                }
            }
            for (k, &(s, p)) in out.iter().enumerate() {
                if k + 1 < out.len() {
                    let uv = uv_at(par(s))?;
                    if measure {
                        dev = dev.max(dist(face.surf.at(uv[0], uv[1]), p));
                    }
                    poly.push(uv);
                }
                p3.push(p);
            }
            if !seam {
                pts.push(p3);
            }
        }
        if poly.len() > 2 {
            polys.push(poly);
        }
    }
    let period = match &face.surf {
        Surface::Cyl(..) | Surface::Cone(..) | Surface::Sphere(..) | Surface::Torus(..) => Some(TAU),
        s @ (Surface::Extrusion(..) | Surface::Revolution(..) | Surface::Nurbs(_)) if free_period_on() => s.uperiod(),
        _ => None,
    };
    // Boxes of runs of 32 segments, so tests skip most of a long boundary.
    const RUN: usize = 32;
    let mut pbox = Vec::new();
    for (wi, w) in pts.iter().enumerate() {
        let mut k = 0;
        while k + 1 < w.len() {
            let e = (k + RUN).min(w.len() - 1);
            let mut b = [f64::INFINITY, f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
            for q in &w[k..=e] {
                for d in 0..3 {
                    b[d] = b[d].min(q[d]);
                    b[d + 3] = b[d + 3].max(q[d]);
                }
            }
            pbox.push((wi, k, e, b));
            k = e;
        }
    }
    let mut ubox = Vec::new();
    for (pi, poly) in polys.iter().enumerate() {
        let n = poly.len();
        let mut k = 0;
        while k < n {
            let e = (k + RUN).min(n);
            // Segments (i-1, i) for i in k..e (i-1 wrapping).
            let mut b = [f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
            for i in k..e {
                for q in [poly[i], poly[(i + n - 1) % n]] {
                    b = [b[0].min(q[0]), b[1].min(q[1]), b[2].max(q[0]), b[3].max(q[1])];
                }
            }
            ubox.push((pi, k, e, b));
            k = e;
        }
    }
    Some(FDom { cover: Default::default(), src: fine.map(|x| (g, f, x)), band: 4.0 * defl, fine: std::cell::OnceCell::new(), tight: std::cell::OnceCell::new(), tightest: std::cell::OnceCell::new(), dev, polys, pts, period, pbox, ubox })
}

impl<'a> FDom<'a> {
    /// The finely sampled domain (this one if it is fine already).
    fn finest(&self) -> Option<&FDom<'a>> {
        match self.src {
            None => Some(self),
            Some((g, f, d)) => self.fine.get_or_init(|| face_dom(g, f, d, None).map(Box::new)).as_deref(),
        }
    }

    /// Whether p (on the face's surface) lies inside the face; None within `margin` of its
    /// boundary. Also the point's parameters, in the range of the boundary's. Decided on the
    /// coarse boundary when p is clear of it, else on the fine one.
    fn classify(&self, s: &Surface, p: P3, margin: f64) -> Option<(bool, P2)> {
        if self.src.is_none() {
            return self.classify_here(s, p, margin, None);
        }
        let cv = self.cover(s);
        if let Some(r) = self.classify_here(s, p, margin + self.band, cv) {
            return Some(r);
        }
        self.finest()?.classify_here(s, p, margin, cv)
    }

    /// The enclosures of a parametric surface over the face, made once, and how far off it a
    /// point may lie.
    fn cover(&self, s: &Surface) -> Option<(&crate::gfree::FaceCover, f64)> {
        if crate::gfree::elementary(s) || !foot_cover_on() {
            return None;
        }
        self.cover.get_or_init(|| uv_box(s, self, self.band, self.band / 8e-4).map(|(bx, tx)| Box::new(crate::gfree::FaceCover::new(s, bx, tx)))).as_deref().map(|c| (c, 12.5 * self.band))
    }

    /// As classify, with a margin set by the face's own accuracy instead of the size: the
    /// largest of 1e-6 of the size, twice the tolerance of its edges and vertices, and three
    /// times the measured deviation of its parameter curves; on a boundary sampled to a tenth
    /// of that margin. None where that cannot be built or the point is within the margin.
    fn classify_tight(&self, s: &Surface, p: P3, scale: f64) -> Option<(bool, P2)> {
        let (d, m) = self.tight_at(&self.tight, 1e-6 * scale).as_ref()?;
        let cv = self.cover(s);
        d.classify_here(s, p, *m, cv).or_else(|| if edge_side_on() { self.classify_edge(s, p, scale).map(|i| (i, d.classify_here(s, p, 0.0, cv).map_or_else(|| s.invert(p, None), |x| x.1))) } else { None })
    }

    /// As classify_tight, closer still.
    fn classify_tightest(&self, s: &Surface, p: P3, scale: f64) -> Option<(bool, P2)> {
        let (d, m) = self.tight_at(&self.tightest, 1e-7 * scale).as_ref()?;
        d.classify_here(s, p, *m, self.cover(s))
    }

    /// The boundary sampled for a margin of at least `least`, and that margin.
    fn tight_at<'c>(&self, cell: &'c std::cell::OnceCell<Option<(Box<FDom<'a>>, f64)>>, least: f64) -> &'c Option<(Box<FDom<'a>>, f64)> {
        cell.get_or_init(|| {
            let (g, f, _) = self.src?;
            let face = &g.faces[f];
            let mut mt: f64 = 0.0;
            for w in &face.wires {
                for &(e, _) in w {
                    let ed = &g.edges[e];
                    mt = mt.max(ed.tol).max(g.verts[ed.v0].tol).max(g.verts[ed.v1].tol);
                }
            }
            let m0 = least.max(2.0 * mt);
            let d = face_dom_m(g, f, 0.1 * m0, None, true)?;
            let m = m0.max(3.0 * d.dev);
            Some((Box::new(d), m))
        })
    }

    /// Whether a point p of the surface next to the face's boundary lies in the face: by the side
    /// of the nearest boundary point q on the edge curves themselves (nothing of the boundary
    /// lies between the two). None where q is an end of its edge, where p is not clear of the
    /// edge by twice its tolerance and its distance from the surface, or not square to it.
    fn classify_edge(&self, s: &Surface, p: P3, scale: f64) -> Option<bool> {
        let (g, f, _) = self.src?;
        let face = &g.faces[f];
        let mut uses: Vec<(usize, bool)> = face.wires.iter().flatten().copied().collect();
        uses.sort_unstable();
        // (distance, edge, forward, parameter, at an end)
        let mut best: Option<(f64, usize, bool, f64, bool)> = None;
        for (k, &(e, fwd)) in uses.iter().enumerate() {
            // A seam (used both ways) bounds nothing.
            if (k > 0 && uses[k - 1].0 == e) || (k + 1 < uses.len() && uses[k + 1].0 == e) {
                continue;
            }
            let ed = &g.edges[e];
            let c = ed.curve.as_ref()?;
            let n = match c {
                Curve::Line { .. } => 1,
                Curve::Nurbs(b) => (4 * b.kn.n()).clamp(16, 512),
                _ => 32,
            };
            let (a, dt) = (ed.t0, (ed.t1 - ed.t0) / n as f64);
            let at = |t: f64| dist(c.at(t), p);
            let ds: Vec<f64> = (0..=n).map(|i| at(a + dt * i as f64)).collect();
            for i in 0..=n {
                // Every sampled local minimum that the nearest point can belong to.
                let (l, h) = (i.saturating_sub(1), (i + 1).min(n));
                if ds[i] > ds[l] || ds[i] > ds[h] {
                    continue;
                }
                let (mut x0, mut x1) = (a + dt * l as f64, a + dt * h as f64);
                for _ in 0..90 {
                    let (u, v) = (x0 + (x1 - x0) * 0.381966, x0 + (x1 - x0) * 0.618034);
                    if at(u) <= at(v) { x1 = v } else { x0 = u }
                    if (x1 - x0).abs() <= 1e-9 * dt.abs() {
                        break;
                    }
                }
                let t = 0.5 * (x0 + x1);
                let d = at(t);
                if best.map_or(true, |b| d < b.0) {
                    let q = c.at(t);
                    let end = (q == c.at(ed.t0) || dist(q, c.at(ed.t0)) < 0.5 * d || dist(q, c.at(ed.t1)) < 0.5 * d) && g.edges[e].v0 != g.edges[e].v1;
                    best = Some((d, e, fwd, t, end));
                }
            }
        }
        let (d, e, fwd, t, end) = best?;
        if end {
            return None;
        }
        let ed = &g.edges[e];
        let c = ed.curve.as_ref()?;
        let q = c.at(t);
        let uv = s.invert(q, None);
        let off = dist(s.at(uv[0], uv[1]), q);
        if d <= 2.0 * ed.tol.max(off) + 1e-9 * scale {
            return None;
        }
        // Boundaries run with the face on their left about the surface's normal.
        let h = 1e-6 * (ed.t1 - ed.t0);
        let tg = sub(c.at(t + h), c.at(t - h));
        let nm = s.normal(uv[0], uv[1]);
        if !(len(tg) > 0.0 && len(nm) > 0.0) {
            return None;
        }
        let left = cross(unit(nm), unit(tg));
        let x = dot(left, sub(p, q)) / d;
        if x.abs() < 0.9 {
            return None;
        }
        Some((x > 0.0) == fwd)
    }

    fn classify_here(&self, s: &Surface, p: P3, margin: f64, cover: Option<(&crate::gfree::FaceCover, f64)>) -> Option<(bool, P2)> {
        for &(wi, k0, k1, b) in &self.pbox {
            if (0..3).any(|d| p[d] < b[d] - margin || p[d] > b[d + 3] + margin) {
                continue;
            }
            let w = &self.pts[wi];
            for k in k0..k1 {
                let (a, b) = (w[k], w[k + 1]);
                let ab = sub(b, a);
                let l2 = dot(ab, ab);
                let t = if l2 > 0.0 { (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
                if dist(p, add(a, mul(ab, t))) < margin {
                    return None;
                }
            }
        }
        let mut uv = cover
            .and_then(|(c, wide)| {
                let near = margin.max(0.25 * self.band);
                // A branch traced on past the surface's border lies off it: farther out then.
                crate::gfree::foot_within(s, c, p, near).or_else(|| crate::gfree::foot_within(s, c, p, wide.max(4.0 * near)))
            })
            .map_or_else(|| s.invert(p, None), |x| x.0);
        // A point of a spline surface continued beyond its borders: its nearest point is on a
        // border, away from it. An inner nearest point away from it is a failed inversion.
        // (A turned or swept open spline ends at its domain just so.)
        let ends = |c: &Curve| crate::gfree::hull_ssi_on() && matches!(c, Curve::Nurbs(n) if !n.periodic);
        let limited = match s {
            Surface::Nurbs(_) => [true, true],
            Surface::Extrusion(c, _) => [ends(c), false],
            Surface::Revolution(c, ..) => [false, ends(c)],
            _ => [false, false],
        };
        if margin > 0.0 && limited != [false; 2] && foot_on() && dist(s.at(uv[0], uv[1]), p) > margin {
            let d = s.domain();
            let border = (0..2).any(|k| {
                let d = if k == 0 { d.0 } else { d.1 };
                let e = 1e-9 * (d[1] - d[0]);
                limited[k] && (uv[k] <= d[0] + e || uv[k] >= d[1] - e)
            });
            // Or it is nowhere near the face at all: on another part of the round surface this one is a piece of, say.
            let far = || !crate::budget::env_on!("BZK_NO_FAR_POINT") && self.cover(s).is_some_and(|(c, _)| crate::gfree::comes_near(s, c, p, margin) == Some(false));
            return if border || far() { Some((false, uv)) } else { None };
        }
        // A torus is periodic in v as well: v into the turn that starts at the boundary's
        // lowest v (a point below it is outside either way).
        if matches!(s, Surface::Torus(..)) && torus_v_fix() {
            let vmin = self.ubox.iter().fold(f64::INFINITY, |m, x| m.min(x.3[1]));
            if vmin.is_finite() {
                uv[1] = vmin + (uv[1] - vmin).rem_euclid(TAU);
            }
        }
        // Every turn the boundary's parameters reach: a thread's face runs over many, and may lie
        // several turns off the point's own.
        let mut ks: Vec<f64> = if self.period.is_some() { vec![0.0, -1.0, 1.0] } else { vec![0.0] };
        if let (Some(w), false) = (self.period, crate::budget::env_on!("BZK_NO_FAR_TURNS")) {
            let (lo, hi) = self.ubox.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |m, x| (m.0.min(x.3[0]), m.1.max(x.3[2])));
            if lo <= hi && hi - lo < 1e4 * w {
                let (a, b) = (((lo - uv[0]) / w).ceil() as i64, ((hi - uv[0]) / w).floor() as i64);
                ks.extend((a..=b).filter(|k| k.abs() > 1).map(|k| k as f64));
            }
        }
        let mut first = None;
        for k in ks {
            let q = [uv[0] + k * self.period.unwrap_or(0.0), uv[1]];
            // Parity of crossings of the ray from q towards +u (the rule of point_in), over the
            // runs whose box the ray meets.
            let mut inside = false;
            for &(pi, k0, k1, b) in &self.ubox {
                if q[1] < b[1] || q[1] > b[3] || q[0] > b[2] {
                    continue;
                }
                let poly = &self.polys[pi];
                let n = poly.len();
                for i in k0..k1 {
                    let (a, bb) = (poly[i], poly[(i + n - 1) % n]);
                    if (a[1] > q[1]) != (bb[1] > q[1]) && q[0] < (bb[0] - a[0]) * (q[1] - a[1]) / (bb[1] - a[1]) + a[0] {
                        inside = !inside;
                    }
                }
            }
            if inside {
                return Some((true, q));
            }
            first.get_or_insert(q);
        }
        Some((false, first.unwrap()))
    }
}

thread_local! {
    /// Face pairs (of a, of b) of the last section that touch along a line without crossing,
    /// with a point of that line inside both.
    static TOUCHES: std::cell::RefCell<Vec<(usize, usize, P3)>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// The touching face pairs the last section found (see TOUCHES).
pub(crate) fn take_touches() -> Vec<(usize, usize, P3)> {
    TOUCHES.with(|t| std::mem::take(&mut *t.borrow_mut()))
}

// Off: no corpus case reaches it (3047's tangent line is also an edge of the cylinder face, a
// coincident-face case), so it is untested against the checker.
fn tangent_touch() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_TOUCH").is_some())
}

/// Contact of the two solids in common planes (faces of both on one plane): the planes, the
/// faces and edges of each solid in them, and per in-plane edge the face of the other solid in
/// that plane that holds it (None: it lies outside the other solid's faces there).
#[derive(Clone, Default)]
pub(crate) struct Copl {
    pub planes: Vec<(P3, P3)>,
    pub face_pl: [Vec<Option<usize>>; 2],
    /// Contact planes of each edge (one, or two where it is the line where two of them meet).
    pub edge_pl: [Vec<Vec<usize>>; 2],
    /// Edges that lie in a contact plane though no face at them does, clear of the other solid's
    /// faces in that plane (edge, plane).
    pub beside: [Vec<(usize, usize)>; 2],
    /// Points where the boundaries of the two solids meet in a contact plane: a crossing of two
    /// edges, a vertex of one solid on an edge of the other, or a vertex of each.
    pub cv: Vec<CVert>,
    /// In-plane edges in contact (cut at contact points, inside a face of the other solid, or
    /// along an edge of it): their pieces.
    pub contact: [Vec<bool>; 2],
    pub pieces: [Vec<Vec<CPiece>>; 2],
}

#[derive(Clone, Debug)]
pub(crate) struct CVert {
    pub p: P3,
    /// The vertex of each solid there, if any.
    pub v: [Option<usize>; 2],
    /// Edges through it, with their parameters there (ends included).
    pub on: Vec<(usize, usize, f64)>,
    /// The section's event there, where an intersection curve ends at it.
    pub ev: Option<usize>,
}

/// The section's event at the corner v of solid o that lies in contact plane k, inside the other solid's contact face:
/// made once. None where boundaries in the plane pass there.
fn corner_event(cp: &mut Copl, xev: &mut Vec<Option<usize>>, evs: &mut Vec<XEv>, g: &GBrep, o: usize, v: usize, k: usize, fb: usize, sb: &Surface) -> Option<usize> {
    let p = g.verts[v].p;
    let xi = match cp.cv.iter().position(|x| x.v[o] == Some(v)) {
        Some(i) => {
            if cp.cv[i].on.iter().any(|x| x.0 != o) || cp.cv[i].v[1 - o].is_some() {
                return dbg("a notch ends on a boundary in a contact plane");
            }
            i
        }
        None => {
            let mut vv = [None, None];
            vv[o] = Some(v);
            let on = (0..g.edges.len())
                .filter(|&e| cp.edge_pl[o][e].contains(&k))
                .flat_map(|e| [(g.edges[e].v0, e, g.edges[e].t0), (g.edges[e].v1, e, g.edges[e].t1)])
                .filter(|x| x.0 == v)
                .map(|x| (o, x.1, x.2))
                .collect();
            cp.cv.push(CVert { p, v: vv, on, ev: None });
            xev.push(None);
            cp.cv.len() - 1
        }
    };
    Some(*xev[xi].get_or_insert_with(|| {
        evs.push(XEv { p, side: 3, edge: usize::MAX, t: 0.0, face: fb, uv: sb.invert(p, None) });
        evs.len() - 1
    }))
}

impl CVert {
    /// Whether an edge of solid s ends here or, in a contact plane, passes here.
    fn at(&self, s: usize, e: usize, g: &GBrep) -> bool {
        self.on.iter().any(|o| o.0 == s && o.1 == e) || self.v[s].is_some_and(|v| g.edges[e].v0 == v || g.edges[e].v1 == v)
    }
    /// Whether it lies on the boundary of a face of solid s.
    fn of_face(&self, s: usize, f: usize, g: &GBrep) -> bool {
        g.faces[f].wires.iter().flatten().any(|u| self.at(s, u.0, g))
    }
}

fn corner_on() -> bool {
    !crate::budget::env_on!("BZK_NO_CONTACT_CORNER")
}

#[derive(Clone, Debug)]
pub(crate) struct CPiece {
    pub t0: f64,
    pub t1: f64,
    /// Contact points at the ends (None: the edge's own vertex, not in contact).
    pub x0: Option<usize>,
    pub x1: Option<usize>,
    /// The face of the other solid holding the piece, or the other solid's edge and its piece
    /// that the piece runs along.
    pub inface: Option<usize>,
    pub along: Option<(usize, usize)>,
}

thread_local! {
    /// The contact plane between the solids of the last section, where it has one on each side.
    pub(crate) static PARTED: std::cell::Cell<Option<(P3, P3)>> = const { std::cell::Cell::new(None) };
    static COPL: std::cell::RefCell<Option<Copl>> = const { std::cell::RefCell::new(None) };
}

/// The coplanar contact the last section found, if any.
pub(crate) fn take_copl() -> Option<Copl> {
    COPL.with(|c| c.borrow_mut().take())
}

/// Whether a spline surface lies strictly on one side of the plane (po, n) at every point of its
/// open domain, poles within `tol` of the plane counting as on it. A point's value is a positive
/// combination of the poles whose basis functions are positive there; those are, per direction,
/// the indices i with k_i < t < k_{i+p+1}. Every such block over the open spans and the interior
/// knots must hold a pole strictly off the plane, all off-plane poles on one side.
///
/// With `near`, only the blocks whose hull meets that box count (none: nothing of it there).
fn nurbs_strictly_one_side(ns: &crate::geom::NurbsS, po: P3, n: P3, tol: f64, near: Option<(P3, P3)>) -> bool {
    let (nu, nv) = (ns.ku.n(), ns.kv.n());
    if nu * nv != ns.pw.len() || ns.pw.iter().any(|q| !(q[3] > 0.0)) {
        return false;
    }
    let pole = |i: usize, j: usize| -> P3 {
        let q = ns.pw[i * nv + j];
        [q[0] / q[3], q[1] / q[3], q[2] / q[3]]
    };
    // Per direction, the sets of positive basis functions over the open domain.
    let sets = |kn: &crate::geom::Knots| -> Vec<(usize, usize)> {
        let (p, k, m) = (kn.deg, &kn.k, kn.n());
        let (lo, hi) = (k[p], k[m]);
        let mut ts: Vec<f64> = Vec::new();
        for j in p..m {
            if k[j + 1] > k[j] {
                ts.push(0.5 * (k[j] + k[j + 1]));
                if k[j + 1] < hi {
                    ts.push(k[j + 1]);
                }
            }
        }
        let _ = lo;
        ts.iter()
            .map(|&t| {
                let act: Vec<usize> = (0..m).filter(|&i| k[i] < t && k[i + p + 1] > t).collect();
                (act[0], *act.last().unwrap())
            })
            .collect()
    };
    let (su, sv) = (sets(&ns.ku), sets(&ns.kv));
    let mut side = 0i8;
    for &(u0, u1) in &su {
        for &(v0, v1) in &sv {
            if let Some(nb) = &near {
                let mut b = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
                for i in u0..=u1 {
                    for j in v0..=v1 {
                        let q = pole(i, j);
                        for d in 0..3 {
                            b.0[d] = b.0[d].min(q[d]);
                            b.1[d] = b.1[d].max(q[d]);
                        }
                    }
                }
                if !boxes_meet(&b, nb) {
                    continue;
                }
            }
            let mut off = false;
            for i in u0..=u1 {
                for j in v0..=v1 {
                    let d = dot(sub(pole(i, j), po), n);
                    if d.abs() > tol {
                        let sg = if d > 0.0 { 1 } else { -1 };
                        if side != 0 && side != sg {
                            return false;
                        }
                        side = sg;
                        off = true;
                    }
                }
            }
            if !off {
                return false;
            }
        }
    }
    side != 0 || near.is_some()
}

/// Whether the distance to the plane (po, n) is strictly monotone in u for every v, or in v for
/// every u, on a spline surface. Along a parameter line the surface is a rational curve whose
/// control values d_j(t) = sum N_i(t) w_ij d_ij / sum N_i(t) w_ij; where they rise strictly in j
/// so does the curve (positive weights: no more sign changes than its control values). And
/// d_(j+1)(t) > d_j(t) where, cleared of its denominators, every product N_i N_k of basis
/// functions that are positive together has a positive coefficient.
fn nurbs_monotone(ns: &crate::geom::NurbsS, po: P3, n: P3) -> bool {
    let (nu, nv) = (ns.ku.n(), ns.kv.n());
    if nu * nv != ns.pw.len() || nu < 2 || nv < 2 || ns.pw.iter().any(|q| !(q[3] > 0.0)) {
        return false;
    }
    // Weight and distance of a pole, (i, j) = (along the lines' family, along the line).
    let get = |i: usize, j: usize, by_v: bool| -> (f64, f64) {
        let q = if by_v { ns.pw[i * nv + j] } else { ns.pw[j * nv + i] };
        (q[3], dot(sub([q[0] / q[3], q[1] / q[3], q[2] / q[3]], po), n))
    };
    let size = ns.pw.iter().fold(0.0f64, |m, q| m.max(dist([q[0] / q[3], q[1] / q[3], q[2] / q[3]], po)));
    let least = 1e-12 * size;
    [true, false].into_iter().any(|by_v| {
        let (ni, nj, deg) = if by_v { (nu, nv, ns.ku.deg) } else { (nv, nu, ns.kv.deg) };
        [1.0, -1.0].into_iter().any(|sg| {
            (0..nj - 1).all(|j| {
                (0..ni).all(|i| {
                    (i..ni.min(i + deg + 1)).all(|k| {
                        let ((wi0, di0), (wi1, di1)) = (get(i, j, by_v), get(i, j + 1, by_v));
                        let ((wk0, dk0), (wk1, dk1)) = (get(k, j, by_v), get(k, j + 1, by_v));
                        let (a, b) = (wi1 * wk0, wk1 * wi0);
                        sg * (a * (di1 - dk0) + b * (dk1 - di0)) > least * (a + b)
                    })
                })
            })
        })
    })
}

fn monotone_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_MONOTONE").is_none())
}

fn ruled_sides_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_RULED_SIDES").is_none())
}

pub(crate) fn coplanar_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_COPLANAR").is_none())
}

/// A polyline within `defl` of an edge (its ends exact).
fn edge_poly(ed: &crate::gbrep::GEdge, defl: f64) -> Option<Vec<P3>> {
    let c = ed.curve.as_ref()?;
    let n = match c {
        Curve::Line { .. } => 1,
        Curve::Circle { r, .. } => {
            let h = 2.0 * (1.0 - (defl / r.abs()).min(1.0)).acos();
            (((ed.t1 - ed.t0).abs() / h.max(1e-6)).ceil() as usize).clamp(4, 1 << 14)
        }
        Curve::Ellipse { a, b, .. } => {
            let r = a.abs().max(b.abs());
            let h = 2.0 * (1.0 - (defl / r).min(1.0)).acos();
            (((ed.t1 - ed.t0).abs() / h.max(1e-6)).ceil() as usize).clamp(8, 1 << 14)
        }
        Curve::Nurbs(nb) => (16 * nb.pw.len()).clamp(256, 1 << 14).next_multiple_of(16),
    };
    let mut l: Vec<P3> = (0..=n).map(|k| c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / n as f64)).collect();
    // A spline of many short pieces needs no more points than its bends ask for.
    while matches!(c, Curve::Nurbs(_)) && l.len() > 65 && l.len() % 2 == 1 && !crate::budget::env_on!("BZK_NO_POLY_THIN") {
        if !l.windows(3).step_by(2).all(|w| seg_seg(w[0], w[2], w[1], w[1]) < 0.1 * defl) {
            break;
        }
        l = l.into_iter().step_by(2).collect();
    }
    Some(l)
}

/// The coplanar contact of a and b, if any: faces of both on one plane (within 1e3 tau). Each
/// in-plane edge of one solid must stay clear of the other solid's in-plane boundary (no two
/// boundaries in a contact plane meet or cross), and is then inside one face of the other solid
/// there or outside all of them. Outer None: refused.
#[allow(clippy::too_many_arguments)]
fn copl_setup<'a>(solids: [&'a GBrep; 2], pairs: &[(usize, usize)], tau: f64, margin: f64, cdefl: f64, ddefl: f64, doms: &mut [Vec<Option<FDom<'a>>>; 2]) -> Option<Option<Copl>> {
    let ctol = 1e3 * tau;
    let ptol = plane_same() * tau;
    let same = |p: &Ax, o: P3, n: P3| len(cross(n, p.z)) < 1e-9 && {
        let d = dot(sub(p.o, o), n).abs();
        if d < ptol { nearly(d / tau) }
        d < ptol
    };
    let mut planes: Vec<(P3, P3)> = Vec::new();
    for &(fa, fb) in pairs {
        let (Surface::Plane(p), Surface::Plane(q)) = (&solids[0].faces[fa].surf, &solids[1].faces[fb].surf) else { continue };
        if same(q, p.o, p.z) && !planes.iter().any(|&(o, n)| same(p, o, n)) {
            planes.push((p.o, p.z));
        }
    }
    if planes.is_empty() {
        return Some(None);
    }
    let mut cp = Copl { planes, ..Default::default() };
    for s in 0..2 {
        let g = solids[s];
        cp.face_pl[s] = vec![None; g.faces.len()];
        cp.edge_pl[s] = vec![Vec::new(); g.edges.len()];
        for (f, fc) in g.faces.iter().enumerate() {
            if let Surface::Plane(p) = &fc.surf {
                cp.face_pl[s][f] = cp.planes.iter().position(|&(o, n)| same(p, o, n));
            }
        }
        for (f, fc) in g.faces.iter().enumerate() {
            let Some(k) = cp.face_pl[s][f] else { continue };
            for &(e, _) in fc.wires.iter().flatten() {
                if !cp.edge_pl[s][e].contains(&k) {
                    cp.edge_pl[s][e].push(k);
                }
            }
        }
    }
    for s in 0..2 {
        let g = solids[s];
        for (k, &(o, n)) in cp.planes.clone().iter().enumerate() {
            let other = solids[1 - s];
            let clr = 2.0 * cdefl + 2.0 * margin;
            // The other solid's faces in the plane: outlines and domains, made when needed.
            let mut there: Option<Option<Vec<(usize, Vec<Vec<P3>>, FDom)>>> = None;
            for (e, ed) in g.edges.iter().enumerate() {
                let Some(c) = ed.curve.as_ref() else { continue };
                let off = |q: P3| dot(sub(q, o), n).abs() > 10.0 * tau;
                if cp.edge_pl[s][e].contains(&k) || [0.0, 0.31, 0.62, 1.0].iter().any(|x| off(c.at(ed.t0 + (ed.t1 - ed.t0) * x))) {
                    continue;
                }
                let Some(pl) = edge_poly(ed, cdefl) else { continue };
                if pl.iter().any(|q| off(*q)) {
                    continue;
                }
                let there = there.get_or_insert_with(|| {
                    (0..other.faces.len()).filter(|&f| cp.face_pl[1 - s][f] == Some(k)).map(|f| {
                        let ps: Option<Vec<Vec<P3>>> = other.faces[f].wires.iter().flatten().map(|u| edge_poly(&other.edges[u.0], cdefl)).collect();
                        Some((f, ps?, face_dom(other, f, ddefl, None)?))
                    }).collect()
                });
                // Apart: the edge meets none of their outlines and starts outside them.
                let apart = there.as_ref().is_some_and(|x| x.iter().all(|(f, ps, dom)| {
                    dom.classify(&other.faces[*f].surf, pl[0], margin).map(|r| r.0) == Some(false)
                        && ps.iter().all(|q| !lines_near(q, &pl, clr))
                }));
                if apart {
                    cp.beside[s].push((e, k));
                }
            }
        }
    }
    let exact = exact_contact_on();
    let common = |ka: &Vec<usize>, kb: &Vec<usize>| ka.iter().any(|k| kb.contains(k));
    // Polylines of the in-plane edges, and their boxes.
    struct EP {
        e: usize,
        pl: Vec<P3>,
        lo: P3,
        hi: P3,
    }
    let mut polys: [Vec<EP>; 2] = [Vec::new(), Vec::new()];
    for s in 0..2 {
        for e in 0..solids[s].edges.len() {
            if cp.edge_pl[s][e].is_empty() {
                continue;
            }
            let pl = edge_poly(&solids[s].edges[e], cdefl).or_else(|| dbg("a degenerate edge in a contact plane"))?;
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for q in &pl {
                for i in 0..3 {
                    lo[i] = lo[i].min(q[i]);
                    hi[i] = hi[i].max(q[i]);
                }
            }
            polys[s].push(EP { e, pl, lo, hi });
        }
    }
    let clr = 2.0 * cdefl + 2.0 * margin;
    let apart = |x: &EP, y: &EP| (0..3).any(|i| x.lo[i] - clr > y.hi[i] || y.lo[i] - clr > x.hi[i]);
    // The parameter of the point of an edge nearest p (from its polyline, then Newton), and
    // the distance.
    let foot = |ed: &crate::gbrep::GEdge, pl: &[P3], p: P3| -> Option<(f64, f64)> {
        let c = ed.curve.as_ref()?;
        let n = pl.len() - 1;
        let (mut bi, mut bd) = (0usize, f64::INFINITY);
        for i in 0..n {
            let d = seg_seg(pl[i], pl[i + 1], p, p);
            if d < bd {
                bd = d;
                bi = i;
            }
        }
        let (lo, hi) = (ed.t0.min(ed.t1), ed.t0.max(ed.t1));
        let mut t = ed.t0 + (ed.t1 - ed.t0) * (bi as f64 + 0.5) / n as f64;
        for _ in 0..40 {
            let (q, d) = c.d1(t);
            let dd = dot(d, d);
            if dd <= 1e-300 {
                break;
            }
            let step = dot(sub(p, q), d) / dd;
            t = (t + step).clamp(lo, hi);
            if step.abs() < 1e-15 * (hi - lo).max(1e-300) {
                break;
            }
        }
        Some((t, dist(c.at(t), p)))
    };
    // In-plane vertices of each solid, and the edges at them (with the parameter there).
    let mut vat: [FxMapV; 2] = [FxMapV::default(), FxMapV::default()];
    for s in 0..2 {
        for x in &polys[s] {
            let ed = &solids[s].edges[x.e];
            vat[s].entry(ed.v0).or_default().push((x.e, ed.t0));
            vat[s].entry(ed.v1).or_default().push((x.e, ed.t1));
        }
    }
    let mut cvs: Vec<CVert> = Vec::new();
    // A vertex of each solid at one point.
    for (&va, ea) in vat[0].iter() {
        let pa = solids[0].verts[va].p;
        for (&vb, eb) in vat[1].iter() {
            let d = dist(pa, solids[1].verts[vb].p);
            if d < ctol {
                let mut on: Vec<(usize, usize, f64)> = ea.iter().map(|&(e, t)| (0, e, t)).collect();
                on.extend(eb.iter().map(|&(e, t)| (1, e, t)));
                cvs.push(CVert { p: pa, v: [Some(va), Some(vb)], on, ev: None });
            } else if d < clr {
                return dbg("two vertices close together in a contact plane");
            }
        }
    }
    // A vertex of one solid on an edge of the other (inside it).
    for s in 0..2 {
        let o = 1 - s;
        for (&v, es) in vat[s].iter() {
            if cvs.iter().any(|c| c.v[s] == Some(v)) {
                continue;
            }
            let p = solids[s].verts[v].p;
            let pv = EP { e: 0, pl: Vec::new(), lo: p, hi: p };
            for y in &polys[o] {
                if apart(&pv, y) || !es.iter().any(|&(e, _)| common(&cp.edge_pl[s][e], &cp.edge_pl[o][y.e])) {
                    continue;
                }
                let ed = &solids[o].edges[y.e];
                let (t, d) = foot(ed, &y.pl, p)?;
                if d >= clr {
                    continue;
                }
                let ends = [solids[o].verts[ed.v0].p, solids[o].verts[ed.v1].p];
                // On a line or a circle the distance is exact: clear beyond a few tolerances.
                let ex = exact && matches!(ed.curve, Some(Curve::Line { .. } | Curve::Circle { .. }));
                let near = if ex { 10.0 * ctol } else { clr };
                if ex && d >= near {
                    continue;
                }
                if d >= ctol || ends.iter().any(|q| dist(*q, p) < near) {
                    if std::env::var("BZK_DEBUG_PAIR").is_ok() {
                        eprintln!("  near vertex: solid {s} v{v} {p:?} edge {} d={d:.3e} ctol={ctol:.1e} clr={clr:.3e} cdefl={cdefl:.3e} margin={margin:.3e} ends={:?} {:?}", y.e, ends.map(|q| dist(q, p)), ed.curve.as_ref().map(std::mem::discriminant));
                    }
                    return dbg("a vertex next to a boundary in a contact plane");
                }
                let i = match cvs.iter().position(|c| c.v[s] == Some(v)) {
                    Some(i) => i,
                    None => {
                        let mut vv = [None, None];
                        vv[s] = Some(v);
                        cvs.push(CVert { p, v: vv, on: es.iter().map(|&(e, t)| (s, e, t)).collect(), ev: None });
                        cvs.len() - 1
                    }
                };
                cvs[i].on.push((o, y.e, t));
            }
        }
    }
    // Pairs of edges along one curve (lines on one line, arcs of one circle).
    let mut along: Vec<(usize, usize)> = Vec::new();
    let colinear = |ca: &Curve, cb: &Curve| -> bool {
        match (ca, cb) {
            (Curve::Line { p: pa, d: da }, Curve::Line { p: pb, d: db }) => {
                let (ua, ub) = (unit(*da), unit(*db));
                let r = sub(*pb, *pa);
                len(cross(ua, ub)) < 1e-9 && len(sub(r, mul(ua, dot(r, ua)))) < ctol
            }
            (Curve::Circle { ax: a1, r: r1 }, Curve::Circle { ax: a2, r: r2 }) => dist(a1.o, a2.o) < ctol && (r1 - r2).abs() < ctol && len(cross(a1.z, a2.z)) < 1e-9,
            (Curve::Ellipse { ax: a1, a: p1, b: q1 }, Curve::Ellipse { ax: a2, a: p2, b: q2 }) => {
                // (Either radius may be the greater one.)
                let same = (p1 - p2).abs() < ctol && (q1 - q2).abs() < ctol && len(cross(a1.x, a2.x)) < 1e-9;
                let turned = (p1 - q2).abs() < ctol && (q1 - p2).abs() < ctol && dot(a1.x, a2.x).abs() < 1e-9;
                dist(a1.o, a2.o) < ctol && len(cross(a1.z, a2.z)) < 1e-9 && (same || turned)
            }
            (Curve::Nurbs(x), Curve::Nurbs(y)) => {
                // The same poles, from either end.
                let at = |q: &[f64; 4]| [q[0] / q[3], q[1] / q[3], q[2] / q[3]];
                let n = x.pw.len();
                x.kn.deg == y.kn.deg && n == y.pw.len() && [false, true].iter().any(|&back| (0..n).all(|i| {
                    let (p, q) = (&x.pw[i], &y.pw[if back { n - 1 - i } else { i }]);
                    dist(at(p), at(q)) < ctol && (p[3] * y.pw[0][3] - q[3] * x.pw[0][3]).abs() < 1e-9 * p[3].abs().max(q[3].abs())
                })) && {
                    // And the same course between them.
                    let (a, b) = (x.kn.domain(), y.kn.domain());
                    let back = dist(ca.at(a.0), cb.at(b.0)) > ctol;
                    (1..8).all(|i| {
                        let t = i as f64 / 8.0;
                        let u = if back { 1.0 - t } else { t };
                        dist(ca.at(a.0 + (a.1 - a.0) * t), cb.at(b.0 + (b.1 - b.0) * u)) < ctol
                    })
                }
            }
            _ => false,
        }
    };
    for x in &polys[0] {
        for y in &polys[1] {
            if apart(x, y) || !common(&cp.edge_pl[0][x.e], &cp.edge_pl[1][y.e]) {
                continue;
            }
            let (eda, edb) = (&solids[0].edges[x.e], &solids[1].edges[y.e]);
            let (ca, cb) = (eda.curve.as_ref()?, edb.curve.as_ref()?);
            if colinear(ca, cb) {
                // Along one curve: they share a piece if one's interior point lies on the other.
                // (A few points of either are for safety; the middles between the ends of both tell.)
                let on = |ed: &crate::gbrep::GEdge, n: usize| -> Vec<P3> {
                    let n = n.min(16);
                    ed.curve.iter().flat_map(|c| (0..n).map(move |k| c.at(ed.t0 + (ed.t1 - ed.t0) * (k as f64 + 0.5) / n as f64))).collect()
                };
                // And the middles between the ends of both.
                let mut ts = vec![eda.t0, eda.t1];
                ts.extend([edb.t0, edb.t1].iter().filter_map(|&t| foot(eda, &x.pl, cb.at(t)).map(|r| r.0)));
                ts.sort_by(|a, b| a.total_cmp(b));
                let mids: Vec<P3> = ts.windows(2).filter(|w| w[1] > w[0]).map(|w| ca.at(0.5 * (w[0] + w[1]))).collect();
                let shares = mids.into_iter().chain(on(eda, x.pl.len() - 1)).chain(on(edb, y.pl.len() - 1)).any(|q| {
                    let (_, da) = foot(eda, &x.pl, q).unwrap_or((0.0, f64::INFINITY));
                    let (_, db) = foot(edb, &y.pl, q).unwrap_or((0.0, f64::INFINITY));
                    da < ctol && db < ctol
                });
                if shares {
                    along.push((x.e, y.e));
                }
                continue;
            }
            // Lines and circles in the plane: every meeting in closed form.
            if exact {
                if let Some(ms) = plane_meets(ca, cb, 10.0 * ctol) {
                    for (pt, touch) in ms {
                        let at = |ed: &crate::gbrep::GEdge, pl: &[P3]| foot(ed, pl, pt);
                        let ((ta, da), (tb, db)) = (at(eda, &x.pl)?, at(edb, &y.pl)?);
                        // The meeting of the whole curves lies off one of the edges.
                        let off = if touch { 1e3 * ctol } else { 10.0 * ctol };
                        if da > off || db > off {
                            continue;
                        }
                        // At a contact point already found on both edges, or where one ends.
                        if cvs.iter().any(|c| dist(c.p, pt) < 10.0 * ctol && c.on.iter().any(|o| o.0 == 0 && o.1 == x.e) && c.on.iter().any(|o| o.0 == 1 && o.1 == y.e)) {
                            continue;
                        }
                        if touch {
                            return dbg("boundaries touch in a contact plane");
                        }
                        let ends = [solids[0].verts[eda.v0].p, solids[0].verts[eda.v1].p, solids[1].verts[edb.v0].p, solids[1].verts[edb.v1].p];
                        if da > ctol || db > ctol || ends.iter().any(|w| dist(*w, pt) < 10.0 * ctol) {
                            return dbg("a vertex on a boundary in a contact plane");
                        }
                        cvs.push(CVert { p: pt, v: [None, None], on: vec![(0, x.e, ta), (1, y.e, tb)], ev: None });
                    }
                    continue;
                }
            }
            // Transversal: crossings by Newton's method from each close pair of segments.
            let n = cp.planes[*cp.edge_pl[0][x.e].iter().find(|k| cp.edge_pl[1][y.e].contains(k)).unwrap()].1;
            let u = unit(if n[0].abs() < 0.9 { cross(n, [1.0, 0.0, 0.0]) } else { cross(n, [0.0, 1.0, 0.0]) });
            let v = cross(n, u);
            let (na, nb) = (x.pl.len() - 1, y.pl.len() - 1);
            for i in 0..na {
                if !lines_near(&x.pl[i..i + 2], &y.pl, clr) {
                    continue;
                }
                for j in 0..nb {
                    if seg_seg(x.pl[i], x.pl[i + 1], y.pl[j], y.pl[j + 1]) >= clr {
                        continue;
                    }
                    let mut ta = eda.t0 + (eda.t1 - eda.t0) * (i as f64 + 0.5) / na as f64;
                    let mut tb = edb.t0 + (edb.t1 - edb.t0) * (j as f64 + 0.5) / nb as f64;
                    let mut ok = false;
                    for _ in 0..60 {
                        let ((p, da), (q, db)) = (ca.d1(ta), cb.d1(tb));
                        let r = sub(p, q);
                        let (f0, f1) = (dot(r, u), dot(r, v));
                        if (f0 * f0 + f1 * f1).sqrt() < 1e-3 * tau {
                            ok = true;
                            break;
                        }
                        let (a00, a01, a10, a11) = (dot(da, u), -dot(db, u), dot(da, v), -dot(db, v));
                        let det = a00 * a11 - a01 * a10;
                        if det.abs() < 1e-300 {
                            break;
                        }
                        ta -= (a11 * f0 - a01 * f1) / det;
                        tb -= (-a10 * f0 + a00 * f1) / det;
                        if !ta.is_finite() || !tb.is_finite() {
                            break;
                        }
                    }
                    let inr = |t: f64, ed: &crate::gbrep::GEdge| t >= ed.t0.min(ed.t1) - 1e-12 && t <= ed.t0.max(ed.t1) + 1e-12;
                    // A meeting at a contact point already found (a vertex of one on the other,
                    // or of both) that lies on both edges.
                    let p_est = if ok { ca.at(ta) } else { mul(add(x.pl[i], y.pl[j]), 0.5) };
                    if let Some(c) = cvs.iter().find(|c| dist(c.p, p_est) < 4.0 * clr) {
                        if c.on.iter().any(|o| o.0 == 0 && o.1 == x.e) && c.on.iter().any(|o| o.0 == 1 && o.1 == y.e) {
                            continue;
                        }
                        // An edge ending at the point, the other passing it: the end's contact.
                        if (c.v[0].is_some() && (eda.v0 == c.v[0].unwrap() || eda.v1 == c.v[0].unwrap()) && c.on.iter().any(|o| o.0 == 1 && o.1 == y.e))
                            || (c.v[1].is_some() && (edb.v0 == c.v[1].unwrap() || edb.v1 == c.v[1].unwrap()) && c.on.iter().any(|o| o.0 == 0 && o.1 == x.e))
                        {
                            continue;
                        }
                    }
                    if !ok || !inr(ta, eda) || !inr(tb, edb) {
                        return dbg("boundaries come close without crossing in a contact plane");
                    }
                    let ((p, da), (q, db)) = (ca.d1(ta), cb.d1(tb));
                    if dist(p, q) > ctol {
                        return dbg("crossing boundaries apart off a contact plane");
                    }
                    if len(cross(unit(da), unit(db))) < 1e-3 {
                        return dbg("boundaries touch in a contact plane");
                    }
                    let pt = mul(add(p, q), 0.5);
                    let ends = [solids[0].verts[eda.v0].p, solids[0].verts[eda.v1].p, solids[1].verts[edb.v0].p, solids[1].verts[edb.v1].p];
                    if ends.iter().any(|w| dist(*w, pt) < clr) {
                        return dbg("a vertex on a boundary in a contact plane");
                    }
                    if cvs.iter().any(|c| c.v == [None, None] && c.on.iter().any(|o| o.0 == 0 && o.1 == x.e) && dist(c.p, pt) < 1e4 * tau) {
                        continue;
                    }
                    cvs.push(CVert { p: pt, v: [None, None], on: vec![(0, x.e, ta), (1, y.e, tb)], ev: None });
                }
            }
        }
    }
    // Contact points apart from each other.
    for (i, x) in cvs.iter().enumerate() {
        if cvs[i + 1..].iter().any(|y| dist(x.p, y.p) < clr) {
            return dbg("contact points close together in a contact plane");
        }
    }
    cp.cv = cvs;
    // Each in-plane edge, piece by piece between contact points: along an edge of the other
    // solid, inside one face of it in the plane, or outside them.
    for s in 0..2 {
        let o = 1 - s;
        cp.contact[s] = vec![false; solids[s].edges.len()];
        cp.pieces[s] = vec![Vec::new(); solids[s].edges.len()];
        for x in &polys[s] {
            let e = x.e;
            let ed = &solids[s].edges[e];
            let c = ed.curve.as_ref()?;
            let span = (ed.t1 - ed.t0).abs();
            // Contact points on the edge: at its ends (x0, x1) and inside it.
            let mut inner: Vec<(f64, usize)> = Vec::new();
            let (mut x0, mut x1) = (None, None);
            for (i, cv) in cp.cv.iter().enumerate() {
                for &(so, eo, t) in &cv.on {
                    if so != s || eo != e {
                        continue;
                    }
                    if (t - ed.t0).abs() <= 1e-12 * span.max(1.0) && cv.v[s] == Some(ed.v0) {
                        x0 = Some(i);
                    } else if (t - ed.t1).abs() <= 1e-12 * span.max(1.0) && cv.v[s] == Some(ed.v1) {
                        x1 = Some(i);
                    } else {
                        inner.push((t, i));
                    }
                }
            }
            inner.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            let mut bounds: Vec<(f64, Option<usize>)> = vec![(ed.t0, x0)];
            bounds.extend(inner.iter().map(|&(t, i)| (t, Some(i))));
            bounds.push((ed.t1, x1));
            let mut pcs = Vec::new();
            for w in bounds.windows(2) {
                let p = c.at(0.5 * (w[0].0 + w[1].0));
                let mut pc = CPiece { t0: w[0].0, t1: w[1].0, x0: w[0].1, x1: w[1].1, inface: None, along: None };
                // Along an edge of the other solid.
                for &(ea, eb) in &along {
                    let eo = if s == 0 { (ea == e).then_some(eb) } else { (eb == e).then_some(ea) };
                    let Some(eo) = eo else { continue };
                    let y = polys[o].iter().find(|y| y.e == eo).unwrap();
                    let (_, d) = foot(&solids[o].edges[eo], &y.pl, p)?;
                    if d < ctol {
                        pc.along = Some((eo, usize::MAX));
                    }
                }
                if pc.along.is_none() {
                    for g in 0..solids[o].faces.len() {
                        let Some(k) = cp.face_pl[o][g] else { continue };
                        if !cp.edge_pl[s][e].contains(&k) {
                            continue;
                        }
                        if doms[o][g].is_none() {
                            doms[o][g] = Some(face_dom(solids[o], g, cdefl, Some(ddefl))?);
                        }
                        let (inside, _) = doms[o][g].as_ref().unwrap().classify(&solids[o].faces[g].surf, p, margin).or_else(|| doms[o][g].as_ref().unwrap().classify_tight(&solids[o].faces[g].surf, p, 1e9 * tau)).or_else(|| {
                            if crate::budget::debug_on() {
                                eprintln!("in plane: solid {s} edge {e} {c:?} {}..{} at {p:?}, face {g}, pieces {bounds:?}", w[0].0, w[1].0);
                            }
                            dbg("an in-plane edge near a boundary of the other solid")
                        })?;
                        if inside {
                            if pc.inface.is_some() {
                                return dbg("an in-plane edge inside two faces");
                            }
                            pc.inface = Some(g);
                        }
                    }
                }
                pcs.push(pc);
            }
            cp.contact[s][e] = pcs.len() > 1 || pcs[0].inface.is_some() || pcs[0].along.is_some();
            if cp.contact[s][e] {
                cp.pieces[s][e] = pcs;
            }
        }
    }
    // Pieces along each other: each of a's with the piece of b on the same stretch.
    for e in 0..solids[0].edges.len() {
        for j in 0..cp.pieces[0][e].len() {
            let Some((eb, _)) = cp.pieces[0][e][j].along else { continue };
            let pa = &cp.pieces[0][e][j];
            let ca = solids[0].edges[e].curve.as_ref()?;
            let ma = ca.at(0.5 * (pa.t0 + pa.t1));
            let cb = solids[1].edges[eb].curve.as_ref()?;
            let jb = cp.pieces[1][eb].iter().position(|pb| pb.along.map(|x| x.0) == Some(e) && dist(cb.at(0.5 * (pb.t0 + pb.t1)), ma) < 1e4 * tau).or_else(|| dbg("pieces along each other do not match"))?;
            let pb = &cp.pieces[1][eb][jb];
            let ends_a = [pa.x0, pa.x1];
            if !(ends_a == [pb.x0, pb.x1] || ends_a == [pb.x1, pb.x0]) || pa.x0.is_none() || pa.x1.is_none() {
                return dbg("pieces along each other end apart");
            }
            cp.pieces[0][e][j].along = Some((eb, jb));
            cp.pieces[1][eb][jb].along = Some((e, j));
        }
    }
    if cp.pieces[1].iter().flatten().any(|p| p.along.is_some_and(|x| x.1 == usize::MAX)) {
        return dbg("pieces along each other do not match");
    }
    Some(Some(cp))
}

type FxMapV = crate::fxhash::FxMap<usize, Vec<(usize, f64)>>;

/// Meetings of lines and circles in a contact plane in closed form (BZK_NO_EXACT_CONTACT: only
/// from polylines, refusing near misses).
fn exact_contact_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("BZK_NO_EXACT_CONTACT").is_err())
}

/// The points where two whole curves of one plane meet, for lines and circles; None for other
/// curves. The flag marks a touch: the curves come within `gap` of each other without a clear
/// crossing (for parallel lines within `gap`, a point of each end is not known: None).
fn plane_meets(a: &Curve, b: &Curve, gap: f64) -> Option<Vec<(P3, bool)>> {
    match (a, b) {
        (Curve::Line { p: pa, d: da }, Curve::Line { p: pb, d: db }) => {
            let (ua, ub) = (unit(*da), unit(*db));
            let r = sub(*pb, *pa);
            let c = cross(ua, ub);
            let s2 = dot(c, c);
            if s2 < 1e-18 {
                let d = len(sub(r, mul(ua, dot(r, ua))));
                return if d < gap { None } else { Some(vec![]) };
            }
            let t = dot(cross(r, ub), c) / s2;
            Some(vec![(add(*pa, mul(ua, t)), s2 < 1e-6)])
        }
        (Curve::Line { p, d }, Curve::Circle { ax, r }) | (Curve::Circle { ax, r }, Curve::Line { p, d }) => {
            let u = unit(*d);
            let w = sub(ax.o, *p);
            let m = add(*p, mul(u, dot(w, u)));
            let h = dist(m, ax.o);
            if (h - r).abs() < gap {
                return Some(vec![(m, true)]);
            }
            if h > *r {
                return Some(vec![]);
            }
            let k = (r * r - h * h).sqrt();
            Some(vec![(add(m, mul(u, k)), false), (sub(m, mul(u, k)), false)])
        }
        (Curve::Circle { ax: a1, r: r1 }, Curve::Circle { ax: a2, r: r2 }) => {
            let w = sub(a2.o, a1.o);
            let d = len(w);
            if d < gap && (r1 - r2).abs() < gap {
                return None;
            }
            // Apart, or one inside the other.
            if d > r1 + r2 + gap || d < (r1 - r2).abs() - gap {
                return Some(vec![]);
            }
            let u = unit(w);
            let v = cross(unit(a1.z), u);
            let x = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
            if (d - r1 - r2).abs() <= gap || (d - (r1 - r2).abs()).abs() <= gap {
                return Some(vec![(add(a1.o, mul(u, r1 * x.signum())), true)]);
            }
            let k = (r1 * r1 - x * x).max(0.0).sqrt();
            let m = add(a1.o, mul(u, x));
            Some(vec![(add(m, mul(v, k)), false), (sub(m, mul(v, k)), false)])
        }
        _ => None,
    }
}

/// The parameter of the point of curve c nearest p, in [t0, t1] (from 64 samples, then Newton).
pub(crate) fn param_near(c: &Curve, p: P3, t0: f64, t1: f64) -> f64 {
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    let mut t = lo;
    let mut bd = f64::INFINITY;
    for k in 0..=64 {
        let u = lo + (hi - lo) * k as f64 / 64.0;
        let d = dist(c.at(u), p);
        if d < bd {
            bd = d;
            t = u;
        }
    }
    for _ in 0..40 {
        let (q, d) = c.d1(t);
        let dd = dot(d, d);
        if dd <= 1e-300 {
            break;
        }
        let step = dot(sub(p, q), d) / dd;
        t = (t + step).clamp(lo, hi);
        if step.abs() < 1e-15 * (hi - lo).max(1e-300) {
            break;
        }
    }
    t
}

/// For a face g of solid o not in contact plane k but with an edge in it: whether g lies on one
/// side of the plane, touching it only along its in-plane edges and their ends (Some(true)), or
/// has no edge in it (Some(false)). None: refused (it crosses the plane, or its surface is one
/// whose side cannot be read from its boundary).
/// With `near`, only the part of g within that box counts: what it meets there is what matters to
/// a face of the other solid that lies in the box.
fn copl_one_sided(cp: &Copl, g: &GBrep, o: usize, f: usize, k: usize, tau: f64, cdefl: f64, near: Option<(P3, P3)>) -> Option<bool> {
    let near = near.filter(|_| near_sides_on());
    let r = one_sided_in(cp, g, o, f, k, tau, cdefl, None);
    if r.is_none() && near.is_some() {
        return one_sided_in(cp, g, o, f, k, tau, cdefl, near);
    }
    r
}

/// Whether a contact plane has one solid on each side, both reaching it only with the faces and
/// edges known to lie in it. None also where that is not certain.
fn parted(cp: &Copl, solids: [&GBrep; 2], tau: f64, margin: f64, cdefl: f64, ddefl: f64) -> Option<(P3, P3)> {
    if crate::budget::env_on!("BZK_NO_PARTED") {
        return None;
    }
    let tol = 1e3 * tau;
    let no = |k: usize, o: usize, what: &str, i: usize| {
        if crate::budget::debug_on() {
            eprintln!("not parted by plane {k}: solid {o} {what} {i}");
        }
        false
    };
    let ok = |k: usize, o: usize, out: P3| -> bool {
        let (g, h) = (solids[o], |p: P3| dot(sub(p, cp.planes[k].0), out));
        let inpl = |e: usize| cp.edge_pl[o][e].contains(&k) || cp.beside[o].contains(&(e, k));
        let mut flat = vec![false; g.verts.len()];
        for e in (0..g.edges.len()).filter(|&e| inpl(e)) {
            flat[g.edges[e].v0] = true;
            flat[g.edges[e].v1] = true;
        }
        let used: std::collections::BTreeSet<usize> = g.faces.iter().flat_map(|f| f.wires.iter().flatten().map(|u| u.0)).collect();
        for e in used {
            let ed = &g.edges[e];
            let Some(c) = &ed.curve else { continue };
            if inpl(e) {
                continue;
            }
            for (v, t) in [(ed.v0, ed.t0), (ed.v1, ed.t1)] {
                let x = h(c.at(t));
                if x > tol || x > -tol && !flat[v] {
                    return no(k, o, "end of edge", e);
                }
            }
            // Where a curved edge comes nearest to the plane between its ends.
            let turn = |a: P3, b: P3, m: P3| -> bool {
                let t = dot(b, out).atan2(dot(a, out));
                let l = dot(a, out).hypot(dot(b, out));
                let t = ed.t0 + (t - ed.t0).rem_euclid(TAU);
                t < ed.t1 && h(m) + l > -tol && l > tol && {
                    // At a vertex in the plane it is that vertex.
                    let p = c.at(t);
                    ![ed.v0, ed.v1].iter().any(|&v| flat[v] && dist(p, g.verts[v].p) < 100.0 * tol)
                }
            };
            let bad = match c {
                Curve::Line { .. } => false,
                Curve::Circle { ax, r } => turn(mul(ax.x, *r), mul(ax.y, *r), ax.o),
                Curve::Ellipse { ax, a, b } => turn(mul(ax.x, *a), mul(ax.y, *b), ax.o),
                Curve::Nurbs(n) => n.pw.iter().any(|q| !(q[3] > 0.0) || h([q[0] / q[3], q[1] / q[3], q[2] / q[3]]) > tol),
            };
            if bad {
                return no(k, o, "edge", e);
            }
        }
        g.faces.iter().enumerate().all(|(fi, f)| {
            if cp.face_pl[o][fi] == Some(k) {
                return true;
            }
            let lies = || f.wires.iter().flatten().any(|u| inpl(u.0));
            // Ruled surfaces come nearest on their boundaries, unless a ruling lies in the plane.
            // The surface's farthest point: off the plane, a vertex in it, or outside the face
            // (whose own farthest point is then on its boundary).
            let away = |p: P3| {
                h(p) < -tol
                    || h(p) < tol && f.wires.iter().flatten().any(|u| [g.edges[u.0].v0, g.edges[u.0].v1].iter().any(|&v| flat[v] && dist(g.verts[v].p, p) < 100.0 * tol))
                    || face_dom(g, fi, cdefl, Some(ddefl)).and_then(|d| d.classify(&f.surf, p, margin)).is_some_and(|x| !x.0)
            };
            let clear = match &f.surf {
                Surface::Plane(_) => true,
                Surface::Cyl(a, r) => dot(a.z, out).abs() > 1e-9 || (h(a.o) + r).abs() > tol || lies(),
                Surface::Cone(a, r, al) => {
                    let tip = sub(a.o, mul(a.z, r / al.tan()));
                    h(tip).abs() > tol || (dot(a.z, out).abs() - al.sin().abs()).abs() > 1e-9 || lies()
                }
                Surface::Sphere(a, r) => away(add(a.o, mul(out, *r))),
                Surface::Torus(a, r1, r2) => {
                    let across = sub(out, mul(a.z, dot(a.z, out)));
                    let w = len(across);
                    if w < 1e-9 { h(a.o) + r2 < -tol || h(a.o) + r2 < tol && lies() } else { away(add(a.o, add(mul(across, r1 / w), mul(out, *r2)))) }
                }
                Surface::Nurbs(n) => n.pw.iter().all(|q| q[3] > 0.0 && h([q[0] / q[3], q[1] / q[3], q[2] / q[3]]) < tol),
                // Its straight lines all end on its boundary; where they run along the plane, one may touch it.
                Surface::Extrusion(c, d) if !crate::budget::env_on!("BZK_NO_PARTED_EXTRUSION") => {
                    let below = |c: &Curve| matches!(c, Curve::Nurbs(n) if n.pw.iter().all(|q| q[3] > 0.0 && h([q[0] / q[3], q[1] / q[3], q[2] / q[3]]) < -tol));
                    dot(*d, out).abs() > 1e-9 * len(*d) || lies() || below(c)
                }
                _ => false,
            };
            if !clear && crate::budget::debug_on() {
                eprintln!("face {fi} {:?}", f.surf);
            }
            clear || no(k, o, "face", fi)
        })
    };
    (0..cp.planes.len()).find_map(|k| {
        let n = unit(cp.planes[k].1);
        [n, mul(n, -1.0)].iter().any(|&n| ok(k, 0, n) && ok(k, 1, mul(n, -1.0))).then_some((cp.planes[k].0, n))
    })
}

/// A plane face that crosses a contact plane and has edges in it (a notch in the face stands on
/// the plane).
#[derive(Clone)]
struct Notch {
    /// The face's solid.
    o: usize,
    k: usize,
    /// Its vertices at the ends of those edges where the face goes on along the planes' line.
    verts: Vec<usize>,
    /// Those edges, as segments.
    own: Vec<(P3, P3)>,
}

/// Where the plane face f of solid o meets contact plane k within the box. The two planes share
/// one line: every stretch of it in the box, between the crossings of f's boundary, is one of
/// f's own edges in the plane, lies outside f, or inside it. The last kind may end at vertices
/// of such edges: those are returned (none, and no edges: no stretch lies inside). None: not
/// certain.
fn flat_in_contact(cp: &Copl, g: &GBrep, o: usize, f: usize, k: usize, bx: &(P3, P3), dm: &FDom, tau: f64, cdefl: f64, scale: f64) -> Option<Notch> {
    let nothing = Notch { o, k, verts: Vec::new(), own: Vec::new() };
    let Surface::Plane(ax) = &g.faces[f].surf else { return None };
    let (po, n) = cp.planes[k];
    let dir = cross(ax.z, n);
    // sin of the angle; the line's nearest point to the face's frame origin.
    let sn = len(dir);
    if sn < 1e-3 {
        return None;
    }
    let dir = mul(dir, 1.0 / sn);
    let to = cross(dir, ax.z);
    let c = mul(add(bx.0, bx.1), 0.5);
    let c = sub(c, mul(ax.z, dot(sub(c, ax.o), ax.z)));
    let q = add(c, mul(to, dot(sub(po, c), n) / dot(to, n)));
    let (mut t0, mut t1) = (f64::NEG_INFINITY, f64::INFINITY);
    for d in 0..3 {
        if dir[d].abs() < 1e-12 {
            if q[d] < bx.0[d] || q[d] > bx.1[d] {
                return Some(nothing);
            }
            continue;
        }
        let (x, y) = ((bx.0[d] - q[d]) / dir[d], (bx.1[d] - q[d]) / dir[d]);
        t0 = t0.max(x.min(y));
        t1 = t1.min(x.max(y));
    }
    if !(t1 > t0) {
        return Some(nothing);
    }
    let ctol = 1e3 * tau;
    let mut cuts = vec![t0, t1];
    let mut own: Vec<(f64, f64)> = Vec::new();
    // Ends of the own edges, and of other edges that end in the plane.
    let mut tips: Vec<(f64, usize)> = Vec::new();
    let mut bare: Vec<f64> = Vec::new();
    let mut slanted = false;
    for &(e, _) in g.faces[f].wires.iter().flatten() {
        let Some(pl) = edge_poly(&g.edges[e], cdefl) else { return None };
        let at = |p: P3| dot(sub(p, q), dir);
        if cp.edge_pl[o][e].contains(&k) || cp.beside[o].contains(&(e, k)) {
            let (x, y) = (at(pl[0]), at(pl[pl.len() - 1]));
            own.push((x.min(y), x.max(y)));
            tips.extend([(x, g.edges[e].v0), (y, g.edges[e].v1)]);
            slanted = slanted || !cp.edge_pl[o][e].contains(&k);
            cuts.extend([x, y]);
            continue;
        }
        let line = matches!(g.edges[e].curve, Some(Curve::Line { .. }));
        let off = |p: P3| dot(sub(p, po), n);
        let last = pl.len() - 2;
        // Between its samples a smooth edge strays from the chord by an eighth of the second
        // difference: twice that.
        let stray = if line { 0.0 } else { 0.25 * pl.windows(3).map(|w| (off(w[0]) - 2.0 * off(w[1]) + off(w[2])).abs()).fold(0.0, f64::max) };
        for (i, w) in pl.windows(2).enumerate() {
            let (x, y) = (off(w[0]), off(w[1]));
            let (a, b) = (at(w[0]), at(w[1]));
            if a.max(b) < t0 - 2.0 * cdefl || a.min(b) > t1 + 2.0 * cdefl {
                continue;
            }
            if x * y < 0.0 && x.abs().min(y.abs()) > ctol {
                cuts.push(a + (b - a) * x / (x - y));
                continue;
            }
            // An end of the edge in the plane, the edge leaving it.
            if (i == 0 && x.abs() <= ctol && y.abs() > 10.0 * ctol) || (i == last && y.abs() <= ctol && x.abs() > 10.0 * ctol) {
                cuts.push(if x.abs() <= ctol { a } else { b });
                bare.push(if x.abs() <= ctol { a } else { b });
                continue;
            }
            if x.abs().min(y.abs()) <= ctol.max(stray) {
                if crate::budget::debug_on() {
                    eprintln!("flat face {f} of solid {o}: edge {e} near plane {k}, {x:e} {y:e}");
                }
                return None;
            }
        }
    }
    cuts.sort_by(|a, b| a.total_cmp(b));
    let near = |x: f64, y: f64| (x - y).abs() <= 1e4 * tau;
    let mut verts: Vec<usize> = Vec::new();
    let mut any = false;
    for w in cuts.windows(2) {
        let (x, y) = (w[0].max(t0), w[1].min(t1));
        let m = 0.5 * (x + y);
        if y - x <= 1e4 * tau || own.iter().any(|r| r.0 < m && m < r.1) {
            continue;
        }
        let p = add(q, mul(dir, m));
        let c = dm.classify(&g.faces[f].surf, p, 1e-5 * scale).or_else(|| dm.classify_tight(&g.faces[f].surf, p, scale)).map(|r| r.0);
        if c == Some(false) {
            continue;
        }
        // Its edges really in the plane: off it by a little, the curve ends elsewhere.
        let off = g.faces[f].wires.iter().flatten().filter(|&&(e, _)| cp.edge_pl[o][e].contains(&k)).map(|&(e, _)| dot(sub(g.verts[g.edges[e].v0].p, po), n).abs().max(dot(sub(g.verts[g.edges[e].v1].p, po), n).abs())).fold(0.0, f64::max);
        if c.is_none() || slanted || off > 10.0 * tau || !notch_on() {
            if crate::budget::debug_on() {
                eprintln!("flat face {f} of solid {o} meets plane {k} off its edges: {x} to {y} of {t0}..{t1}, at {p:?} {c:?}; own {own:?} cuts {cuts:?}");
            }
            return None;
        }
        any = true;
        for z in [x, y] {
            if let Some(&(_, v)) = tips.iter().find(|t| near(t.0, z)) {
                if verts.contains(&v) {
                    return None;
                }
                verts.push(v);
            } else if bare.iter().any(|&t| near(t, z)) {
                return None;
            }
        }
    }
    if !any {
        return Some(nothing);
    }
    Some(Notch { o, k, verts, own: own.iter().map(|r| (add(q, mul(dir, r.0)), add(q, mul(dir, r.1)))).collect() })
}

/// Whether an edge with its start (z0) or end (z1) in the plane leaves it there and stays on one
/// side: every sample off the plane by more than the edge strays between samples.
fn leaves_plane(ed: &crate::gbrep::GEdge, pl: (P3, P3), z0: bool, z1: bool, tau: f64, cdefl: f64) -> bool {
    let Some(ps) = edge_poly(ed, cdefl) else { return false };
    let off: Vec<f64> = ps.iter().map(|p| dot(sub(*p, pl.0), pl.1)).collect();
    let n = off.len();
    let ctol = 1e3 * tau;
    if matches!(ed.curve, Some(Curve::Line { .. })) {
        return (z0 != z1) && off[0].abs().max(off[n - 1].abs()) > 10.0 * ctol;
    }
    let stray = 0.25 * off.windows(3).map(|w| (w[0] - 2.0 * w[1] + w[2]).abs()).fold(0.0, f64::max);
    let inner = &off[usize::from(z0)..n - usize::from(z1)];
    let Some(&x) = inner.first() else { return false };
    // Next to an end in the plane the chord rises faster than the edge strays from it.
    inner.iter().all(|y| x * y > 0.0 && y.abs() > 10.0 * ctol.max(stray * 0.1)) && inner[0].abs() > 2.0 * stray && inner[inner.len() - 1].abs() > 2.0 * stray
}

thread_local! { static PLANE_SAME: std::cell::Cell<f64> = const { std::cell::Cell::new(1e3) }; }
thread_local! { static NEARLY: std::cell::Cell<bool> = const { std::cell::Cell::new(false) }; }

/// Notes a distance (in tau) taken as none although it is more than noise.
fn nearly(d: f64) {
    if d > 10.0 {
        NEARLY.with(|x| x.set(true));
    }
}

/// How far apart (in tau) parallel planes count as one, and how near to touching a plane and a
/// cylinder count as tangent.
fn plane_same() -> f64 {
    PLANE_SAME.with(|x| x.get())
}

fn notch_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_NOTCH").is_none())
}

fn far_edges_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_FAR_EDGES").is_none())
}

fn near_sides_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_NEAR_SIDES").is_none())
}

fn boxes_meet(a: &(P3, P3), b: &(P3, P3)) -> bool {
    (0..3).all(|k| a.0[k] <= b.1[k] && b.0[k] <= a.1[k])
}

fn one_sided_in(cp: &Copl, g: &GBrep, o: usize, f: usize, k: usize, tau: f64, cdefl: f64, near: Option<(P3, P3)>) -> Option<bool> {
    let fc = &g.faces[f];
    if !fc.wires.iter().flatten().any(|&(e, _)| cp.edge_pl[o][e].contains(&k)) {
        return Some(false);
    }
    let (po, n) = cp.planes[k];
    let ctol0 = 1e3 * tau;
    // Surfaces that touch the plane only tangentially (a blend on the plane's edge) lie wholly on
    // one side of it: a cylinder with its axis in a parallel plane at distance r, a torus about
    // the normal with its tube centre at distance r, a sphere at distance r.
    let tangent = match &fc.surf {
        Surface::Cyl(a, r) => dot(a.z, n).abs() < 1e-12 && (dot(sub(a.o, po), n).abs() - r).abs() <= ctol0,
        Surface::Torus(a, _, r) => len(cross(a.z, n)) < 1e-12 && (dot(sub(a.o, po), n).abs() - r).abs() <= ctol0,
        Surface::Sphere(a, r) => (dot(sub(a.o, po), n).abs() - r).abs() <= ctol0,
        _ => false,
    };
    // On a cylinder across the normal the distance to the plane depends on the angle alone, on a
    // torus about the normal on the tube angle alone: the plane cuts the parameter plane in
    // straight lines, so a face that does not wrap round (no seam) lies within the strip its
    // boundary lies in, and the boundary check below decides.
    // A seam is an isoline of the parameter the face wraps in. Wrapping in the parameter the
    // distance does not depend on is harmless; wrapping in the other one is not, and its seam
    // keeps one distance along its length.
    let seam = || {
        let mut es: Vec<usize> = fc.wires.iter().flatten().map(|&(e, _)| e).collect();
        es.sort_unstable();
        es.windows(2).filter(|w| w[0] == w[1]).any(|w| {
            let Some(pl) = edge_poly(&g.edges[w[0]], cdefl) else { return true };
            let ds: Vec<f64> = pl.iter().map(|q| dot(sub(*q, po), n)).collect();
            let (lo, hi) = ds.iter().fold((f64::MAX, f64::MIN), |(a, b), &d| (a.min(d), b.max(d)));
            hi - lo <= 10.0 * ctol0
        })
    };
    let striped = match &fc.surf {
        Surface::Cyl(a, _) => dot(a.z, n).abs() < 1e-12 && !seam(),
        Surface::Torus(a, _, _) => len(cross(a.z, n)) < 1e-12 && !seam(),
        // An extrusion across the normal: the distance depends on the basis parameter alone; a
        // revolution about the normal: on the profile parameter alone.
        Surface::Extrusion(_, d) => dot(*d, n).abs() < 1e-12 && !seam(),
        Surface::Revolution(_, _, ax) => len(cross(*ax, n)) < 1e-12 && !seam(),
        _ => false,
    };
    // A spline surface lies in the hull of its control points (positive weights): with every
    // pole on one side, so is the surface. Poles in the plane are allowed only on the net's
    // border, where the surface can touch the plane only along its own boundary.
    let hull = match &fc.surf {
        Surface::Nurbs(ns) => {
            let (nu, nv) = (ns.ku.n(), ns.kv.n());
            let (mut pos, mut neg, mut ok) = (false, false, nu * nv == ns.pw.len());
            for (idx, q) in ns.pw.iter().enumerate() {
                if !ok {
                    break;
                }
                if !(q[3] > 0.0) {
                    ok = false;
                    break;
                }
                let d = dot(sub([q[0] / q[3], q[1] / q[3], q[2] / q[3]], po), n);
                if d.abs() <= ctol0 {
                    let (i, j) = (idx / nv, idx % nv);
                    if i != 0 && i != nu - 1 && j != 0 && j != nv - 1 {
                        ok = false;
                    }
                } else if d > 0.0 {
                    pos = true
                } else {
                    neg = true
                }
            }
            ok && !(pos && neg)
        }
        _ => false,
    };
    // A ruled surface whose rulings are parameter lines (cylinders, cones, extrusions, a spline
    // of one linear span in one direction): along a ruling the distance to the plane is affine,
    // and the face meets each ruling in segments that end on its boundary. So the face's
    // extreme distances are those of its boundary, which the check below samples.
    let ruled = ruled_sides_on()
        && match &fc.surf {
            Surface::Cyl(..) | Surface::Cone(..) | Surface::Extrusion(..) => true,
            Surface::Nurbs(ns) => (ns.ku.deg == 1 && ns.ku.n() == 2) || (ns.kv.deg == 1 && ns.kv.n() == 2),
            _ => false,
        };
    let blocks = !hull && ruled_sides_on() && matches!(&fc.surf, Surface::Nurbs(ns) if nurbs_strictly_one_side(ns, po, n, ctol0, near));
    // The distance to the plane strictly monotone along one parameter: the face meets each such
    // parameter line in segments that end on its boundary, so its extremes are the boundary's.
    let monotone = !hull && !blocks && monotone_on() && matches!(&fc.surf, Surface::Nurbs(ns) if nurbs_monotone(ns, po, n));
    let ok_surf = tangent
        || striped
        || hull
        || blocks
        || ruled
        || monotone
        || match &fc.surf {
            Surface::Plane(_) => true,
            Surface::Cyl(a, _) | Surface::Cone(a, _, _) => len(cross(a.z, n)) < 1e-9,
            _ => false,
        };
    // Nothing of the surface comes into the box.
    let elsewhere = || {
        near.as_ref().is_some_and(|b| matches!(fc.surf, Surface::Torus(..) | Surface::Sphere(..)) && !crate::budget::env_on!("BZK_NO_ELSEWHERE") && {
            let c = mul(add(b.0, b.1), 0.5);
            crate::gshell::sdist(&fc.surf, c).is_some_and(|d| d.abs() > 0.5 * dist(b.0, b.1) + ctol0)
        })
    };
    if !ok_surf && elsewhere() {
        return Some(true);
    }
    if !ok_surf {
        if crate::budget::debug_on() {
            eprintln!("contact plane face: {:?} solid {o} face {f} near {near:?} plane {po:?} {n:?}", std::mem::discriminant(&fc.surf));
            for &(e, _) in fc.wires.iter().flatten() {
                if let Some(pl) = edge_poly(&g.edges[e], cdefl) {
                    let m = pl.len() - 1;
                    eprintln!("  edge {e} in plane {} : {:?}", cp.edge_pl[o][e].contains(&k), [0, m / 4, m / 2, 3 * m / 4, m].map(|i| (pl[i], dot(sub(pl[i], po), n))));
                }
            }
            if let Surface::Nurbs(ns) = &fc.surf {
                let (nu, nv) = (ns.ku.n(), ns.kv.n());
                let ds: Vec<String> = ns.pw.iter().map(|q| format!("{:.2e}", dot(sub([q[0] / q[3], q[1] / q[3], q[2] / q[3]], po), n))).collect();
                eprintln!("  nurbs deg {} {} poles {nu}x{nv} rational {} dists {:?}", ns.ku.deg, ns.kv.deg, ns.rational, ds);
            }
            if let Surface::Cyl(a, r) = &fc.surf { eprintln!("  cyl axis.n {:e} dist-r {:e}", dot(a.z, n), dot(sub(a.o, po), n).abs() - r); }
            if let Surface::Torus(a, _, r) = &fc.surf { eprintln!("  torus axis x n {:e} dist-r {:e}", len(cross(a.z, n)), dot(sub(a.o, po), n).abs() - r); }
        }
        return dbg("a face along a contact plane that is not a plane, or a cylinder or cone across it");
    }
    let ctol = 1e3 * tau;
    let (mut pos, mut neg) = (false, false);
    for &(e, _) in fc.wires.iter().flatten() {
        if cp.edge_pl[o][e].contains(&k) || cp.beside[o].contains(&(e, k)) {
            continue;
        }
        // A degenerate edge (a corner where a patch closes to a point) is a vertex, an end of the
        // edges beside it.
        if g.edges[e].curve.is_none() && monotone_on() {
            continue;
        }
        let pl = edge_poly(&g.edges[e], cdefl)?;
        let m = pl.len() - 1;
        // A sample counts where a chord at it comes near the box.
        let counts = |i: usize| {
            near.as_ref().is_none_or(|nb| {
                [(i.max(1) - 1, i), (i, (i + 1).min(m))].iter().any(|&(x, y)| {
                    let (x, y) = (pl[x], pl[y]);
                    boxes_meet(&(std::array::from_fn(|d| x[d].min(y[d]) - cdefl), std::array::from_fn(|d| x[d].max(y[d]) + cdefl)), nb)
                })
            })
        };
        // Clearly off the plane though inside the coarse band: well beyond the edge's own
        // tolerance (an edge that meets the plane tangentially, the side of a blend into it).
        let clear = if ruled_sides_on() { (10.0 * tau).max(4.0 * g.edges[e].tol) } else { f64::INFINITY };
        // An edge that leaves the plane tangentially from an end in it (a blend running out):
        // the samples next to that end, rising steadily to one side until clear of the band.
        let ds: Vec<f64> = pl.iter().map(|q| dot(sub(*q, po), n)).collect();
        let rises = |it: &mut dyn Iterator<Item = f64>| -> usize {
            let (mut last, mut cnt) = (it.next().unwrap(), 0usize);
            if last.abs() > ctol {
                return 0;
            }
            let mut sg = 0.0;
            for d in it {
                if d.abs() <= last.abs() || d.abs() <= tau || (sg != 0.0 && d.signum() != sg) {
                    return 0;
                }
                if d.abs() > ctol {
                    return cnt;
                }
                sg = d.signum();
                last = d;
                cnt += 1;
            }
            0
        };
        let (from0, from1) = if ruled_sides_on() { (rises(&mut ds.iter().copied()), rises(&mut ds.iter().rev().copied())) } else { (0, 0) };
        for (i, q) in pl.iter().enumerate() {
            if !counts(i) {
                continue;
            }
            let d = ds[i];
            if d.abs() <= ctol && !(i != 0 && i != m && (d.abs() > clear || i <= from0 || m - i <= from1)) {
                // Only an end may lie in the plane.
                if i != 0 && i != m {
                    if crate::budget::debug_on() {
                        let ds: Vec<String> = [0, 1, m / 4, m / 2, m - 1, m].iter().map(|&j| format!("{:.2e}", dot(sub(pl[j], po), n))).collect();
                        let _ = q;
                        eprintln!("edge {e} of face {f} at contact plane: sample {i}/{m} d {d:.2e} clear {clear:.1e} ctol {ctol:.1e} etol {:.1e} ds {ds:?} {:?} face {:?}", g.edges[e].tol, g.edges[e].curve.as_ref().map(std::mem::discriminant), std::mem::discriminant(&fc.surf));
                    }
                    return dbg("an edge touches a contact plane");
                }
                continue;
            }
            if d > 0.0 { pos = true } else { neg = true }
        }
    }
    if pos && neg {
        if crate::budget::debug_on() {
            eprintln!("face {f} of solid {o} crosses contact plane {k} ({po:?} {n:?}): {:?}", fc.surf);
        }
        return dbg("a face crosses a contact plane along its edge");
    }
    Some(true)
}

/// Whether face f of g holds p (on its surface): None within 1e-5 of the size of its boundary.
pub(crate) fn face_holds(g: &GBrep, f: usize, p: P3, scale: f64) -> Option<bool> {
    let dm = face_dom(g, f, 2e-4 * scale, Some(1e-6 * scale))?;
    dm.classify(&g.faces[f].surf, p, 1e-5 * scale).map(|r| r.0)
}

/// The exact section of solids a and b, or None where it cannot be decided exactly.
pub(crate) fn section(a: &GBrep, b: &GBrep, scale: f64) -> Option<(Vec<XEv>, Vec<XArc>)> {
    PARTED.with(|x| x.set(None));
    PLANE_SAME.with(|x| x.set(1e3));
    NEARLY.with(|x| x.set(false));
    let r = section_at(a, b, scale);
    if r.is_some() || !NEARLY.with(|x| x.get()) || crate::budget::env_on!("BZK_NO_NEARLY") {
        return r;
    }
    // Planes taken as one although a little apart (or a plane as tangent to a cylinder): again
    // with each where it is.
    PLANE_SAME.with(|x| x.set(10.0));
    let r = section_at(a, b, scale);
    PLANE_SAME.with(|x| x.set(1e3));
    r
}

fn section_at(a: &GBrep, b: &GBrep, scale: f64) -> Option<(Vec<XEv>, Vec<XArc>)> {
    TOUCHES.with(|t| t.borrow_mut().clear());
    COPL.with(|c| *c.borrow_mut() = None);
    NURBS_HI.with(|m| m.borrow_mut().clear());
    let tau = 1e-9 * scale.max(1.0);
    let margin = 1e-5 * scale;
    let ddefl = 1e-6 * scale;
    let cdefl = 2e-4 * scale;
    let solids = [a, b];
    let ends = [edge_ends(a), edge_ends(b)];
    let spread = [end_spread(&ends[0]), end_spread(&ends[1])];
    if crate::budget::env_on!("BZK_CENSUS") {
        census(a, b, tau);
    }
    // Every face, unless only the faces that can meet the other solid need be analytic.
    if !pair_analytic() {
        for g in solids {
            for f in &g.faces {
                if implicit(&f.surf, [0.0; 3]).is_none() {
                    return dbg("a face that is not analytic");
                }
            }
        }
    }
    let boxes: [Vec<(P3, P3)>; 2] = [(0..a.faces.len()).map(|f| face_box(a, f)).collect(), (0..b.faces.len()).map(|f| face_box(b, f)).collect()];
    let pad = 1e-6 * scale;
    let meet = |x: &(P3, P3), y: &(P3, P3)| (0..3).all(|k| x.0[k] - pad <= y.1[k] && y.0[k] - pad <= x.1[k]);
    // Face pairs whose boxes meet.
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for fa in 0..a.faces.len() {
        for fb in 0..b.faces.len() {
            if meet(&boxes[0][fa], &boxes[1][fb]) {
                pairs.push((fa, fb));
            }
        }
    }
    if pairs.is_empty() {
        // No two faces' boxes meet: the boundaries are apart (the boolean then settles
        // containment by point tests).
        if !crate::budget::env_on!("BZK_NO_APART") {
            return Some((Vec::new(), Vec::new()));
        }
        return dbg("no faces meet");
    }
    if crate::budget::debug_pair() {
        // Vertices and whole edges on surfaces of the other solid.
        eprintln!("scale {scale:e} tau {tau:e}");
        for s in 0..2 {
            let (g, og) = (solids[s], solids[1 - s]);
            for (of, fc) in og.faces.iter().enumerate() {
                let vs: Vec<usize> = (0..g.verts.len()).filter(|&v| implicit(&fc.surf, g.verts[v].p).is_some_and(|d| d.abs() < 1e3 * tau)).collect();
                if vs.is_empty() { continue }
                let es: Vec<usize> = (0..g.edges.len()).filter(|&e| g.edges[e].curve.as_ref().is_some_and(|c| (0..=8).all(|i| implicit(&fc.surf, c.at(g.edges[e].t0 + (g.edges[e].t1 - g.edges[e].t0) * i as f64 / 8.0)).is_some_and(|d| d.abs() < 1e3 * tau)))).collect();
                eprintln!("solid {s}: on surface of face {of} ({:?}): {} vertices {:?}, {} whole edges {:?}", std::mem::discriminant(&fc.surf), vs.len(), vs.iter().take(6).map(|&v| (v, implicit(&fc.surf, g.verts[v].p).unwrap())).collect::<Vec<_>>(), es.len(), es.iter().take(12).collect::<Vec<_>>());
            }
        }
    }
    let mut doms: [Vec<Option<FDom>>; 2] = [(0..a.faces.len()).map(|_| None).collect(), (0..b.faces.len()).map(|_| None).collect()];
    // Faces of both solids on a common plane: their boundaries there are handled by the
    // boolean's rebuild (BZK_COPLANAR), not as crossings.
    let mut copl = if coplanar_on() { copl_setup(solids, &pairs, tau, margin, cdefl, ddefl, &mut doms)? } else { None };
    // Solids on the two sides of a contact plane meet nowhere else, however their other surfaces
    // go on beyond it.
    let apart = copl.as_ref().and_then(|cp| parted(cp, solids, tau, margin, cdefl, ddefl));
    PARTED.with(|x| x.set(apart));
    let pairs = if apart.is_some() { Vec::new() } else { pairs };
    // Events at the crossings of boundaries in contact planes, made when a curve ends there.
    let mut xev: Vec<Option<usize>> = vec![None; copl.as_ref().map_or(0, |c| c.cv.len())];
    let mut evs: Vec<XEv> = Vec::new();
    // Those where an edge only touches the face: a curve goes through there or stays away.
    let mut grazed: std::collections::HashSet<usize> = Default::default();
    // Events of an edge against a face of the other solid, computed once.
    let mut ev_of: crate::fxhash::FxMap<(u8, usize, usize), Vec<usize>> = Default::default();
    let mut hulls: crate::fxhash::FxMap<(u8, usize), Option<crate::gfree::Hull>> = Default::default();
    // The enclosing pieces of each face's surface over its parameter box.
    let mut covers: crate::fxhash::FxMap<(u8, usize), Option<std::rc::Rc<crate::gfree::FaceCover>>> = Default::default();
    // The faces' parameter boxes, tight and for tracing.
    let uvboxes: std::cell::RefCell<crate::fxhash::FxMap<(u8, usize), Option<([f64; 4], [f64; 4])>>> = Default::default();
    let mut arcs: Vec<XArc> = Vec::new();
    for &(fa, fb) in &pairs {
        let mut notches: Vec<Notch> = Vec::new();
        if let Some(cp) = &copl {
            let (ka, kb) = (cp.face_pl[0][fa], cp.face_pl[1][fb]);
            // Two faces on one contact plane.
            if ka.is_some() && ka == kb {
                continue;
            }
            // A face on a contact plane against one that touches the plane only along its own
            // in-plane edges: they meet only there.
            let mut skip = false;
            for (f, o, g, k) in [(fa, 1usize, fb, ka), (fb, 0usize, fa, kb)] {
                if let Some(k) = k {
                    // The other solid's contact face, with room to spare.
                    let bx = &boxes[1 - o][f];
                    let w = cdefl + 1e-3 * scale;
                    let close = (sub(bx.0, [w; 3]), add(bx.1, [w; 3]));
                    let w = w + 0.05 * dist(bx.0, bx.1);
                    let bx = (sub(bx.0, [w; 3]), add(bx.1, [w; 3]));
                    let sided = copl_one_sided(cp, solids[o], o, g, k, tau, cdefl, Some(bx));
                    // It crosses the plane, or cannot be told: a face like any other where all its
                    // edges in the plane, and those that end on one, are far from the contact face.
                    if sided.is_none() && far_edges_on() && {
                        let gs = solids[o];
                        let es: Vec<usize> = gs.faces[g].wires.iter().flatten().map(|x| x.0).collect();
                        let inpl: Vec<usize> = es.iter().copied().filter(|&e| cp.edge_pl[o][e].contains(&k) || cp.beside[o].contains(&(e, k))).collect();
                        let ends: Vec<usize> = inpl.iter().flat_map(|&e| [gs.edges[e].v0, gs.edges[e].v1]).collect();
                        es.iter().filter(|&&e| inpl.contains(&e) || ends.contains(&gs.edges[e].v0) || ends.contains(&gs.edges[e].v1)).all(|&e| edge_box(&gs.edges[e]).is_some_and(|b| !boxes_meet(&b, &close)))
                    } {
                        continue;
                    }
                    if sided.is_none() && far_edges_on() && matches!(solids[o].faces[g].surf, Surface::Plane(_)) {
                        if doms[o][g].is_none() {
                            doms[o][g] = Some(face_dom(solids[o], g, cdefl, Some(ddefl))?);
                        }
                        let nt = flat_in_contact(cp, solids[o], o, g, k, &close, doms[o][g].as_ref().unwrap(), tau, cdefl, scale)?;
                        if nt.own.is_empty() {
                            skip = true;
                        } else {
                            notches.push(nt);
                        }
                        continue;
                    }
                    if sided? {
                        skip = true;
                    }
                }
            }
            if skip {
                continue;
            }
        }
        // The line of a notched face and the contact face starts at the notch's vertices: events
        // there, where they lie inside the contact face.
        let mut tips: Vec<usize> = Vec::new();
        for nt in &notches {
            let (o, f) = (nt.o, if nt.o == 1 { fa } else { fb });
            let cp = copl.as_mut().unwrap();
            for &v in &nt.verts {
                let p = solids[o].verts[v].p;
                if !cp.cv.iter().any(|x| x.v[o] == Some(v)) {
                    if doms[1 - o][f].is_none() {
                        doms[1 - o][f] = Some(face_dom(solids[1 - o], f, cdefl, Some(ddefl))?);
                    }
                    let (inside, _) = doms[1 - o][f].as_ref().unwrap().classify(&solids[1 - o].faces[f].surf, p, margin).or_else(|| dbg("a notch ends near a boundary in a contact plane"))?;
                    if !inside {
                        continue;
                    }
                }
                let k = corner_event(cp, &mut xev, &mut evs, solids[o], o, v, nt.k, fb, &b.faces[fb].surf)?;
                tips.push(k);
            }
        }
        let (sa, sb) = (&a.faces[fa].surf, &b.faces[fb].surf);
        // The implicit forms grow no faster than the distance: a face's box whose centre lies
        // farther from the other surface than the box's half diagonal holds no point of it, and
        // the pair meets nowhere (no edge of either face crosses the other face either).
        if sep_on() {
            let clear = |bx: &(P3, P3), s: &Surface| -> bool {
                // The box is from 17 samples per edge: a curved edge can bulge past it by a
                // few percent of the box (a full circle: 1.4 % of the diagonal), so 10 % spare.
                let c = mul(add(bx.0, bx.1), 0.5);
                let h = 0.5 * dist(bx.0, bx.1);
                implicit(s, c).is_some_and(|v| v.abs() > 1.1 * h + 1e3 * tau + pad)
            };
            if clear(&boxes[0][fa], sb) || clear(&boxes[1][fb], sa) {
                continue;
            }
        }
        // A spline surface whose control points all lie strictly on one side of the other
        // face's plane (positive weights: the surface lies in their hull) meets it nowhere.
        {
            let off = |s: &Surface, pl: &Surface| -> bool {
                let (Surface::Nurbs(ns), Surface::Plane(ax)) = (s, pl) else { return false };
                let (mut pos, mut neg) = (false, false);
                for q in &ns.pw {
                    if !(q[3] > 0.0) {
                        return false;
                    }
                    let d = dot(sub([q[0] / q[3], q[1] / q[3], q[2] / q[3]], ax.o), ax.z);
                    if d > 1e3 * tau { pos = true } else if d < -1e3 * tau { neg = true } else { return false }
                }
                !(pos && neg)
            };
            if off(sa, sb) || off(sb, sa) {
                continue;
            }
        }
        let (na, nb) = (implicit(sa, [0.0; 3]).is_none(), implicit(sb, [0.0; 3]).is_none());
        // One parametric surface against an analytic one: by contours on the parametric one.
        // With faces in contact the mesh path cannot take over: there the contour code runs too.
        let free_ok = freeform_on() || (copl.is_some() && !crate::budget::env_on!("BZK_NO_COPL_FREE"));
        let free = na != nb && free_ok;
        // Two parametric surfaces: by enclosure and tracing.
        let free2 = na && nb && free_ok;
        if (na || nb) && !free && !free2 {
            if crate::budget::debug_pair() {
                let k = |s: &Surface| match s { Surface::Plane(_) => "plane", Surface::Cyl(..) => "cyl", Surface::Cone(..) => "cone", Surface::Sphere(..) => "sphere", Surface::Torus(..) => "torus", Surface::Nurbs(n) => if n.rational { "rnurbs" } else { "nurbs" }, Surface::Extrusion(..) => "extr", Surface::Revolution(..) => "rev" };
                eprintln!("pair refused: {} {} (not analytic)", k(sa), k(sb));
            }
            return dbg("a face that is not analytic");
        }
        let mut general: Vec<Comp> = Vec::new();
        let curves = match if free { Ssi::Unsupported("a parametric surface") } else if free2 { Ssi::Unsupported("two parametric surfaces") } else { match ssi(sa, sb, tau) {
            // About one axis: circles.
            Ssi::Unsupported(w @ "torus against a surface of revolution") => rings(sa, sb, tau).map_or(Ssi::Unsupported(w), Ssi::Curves),
            r => r,
        } } {
            Ssi::Curves(c) => c,
            Ssi::Unsupported(why) => {
                // A cylinder or cone against a quadric: by rulings.
                let ruled = |s: &Surface| matches!(s, Surface::Cyl(..) | Surface::Cone(..));
                let quad = |s: &Surface| matches!(s, Surface::Plane(..) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Sphere(..));
                let swap = if ruled(sa) && quad(sb) { Some(false) } else if ruled(sb) && quad(sa) { Some(true) } else { None };
                // A plane tangent to a cylinder touches it along one ruling: no contact when
                // that line misses either face. A bounded face holding a point of the line also
                // holds where the line leaves it, on its boundary; so a boundary farther from the
                // line than its sampling error (both faces' coarse domains) settles it.
                if why == "plane tangent to a cylinder" && tangent_miss() {
                    let (pl, ax) = match (sa, sb) {
                        (Surface::Plane(p), Surface::Cyl(a, _)) | (Surface::Cyl(a, _), Surface::Plane(p)) => (*p, *a),
                        _ => unreachable!(),
                    };
                    let d = dot(sub(ax.o, pl.o), pl.z);
                    let lp = sub(ax.o, mul(pl.z, d));
                    for (s, f) in [(0usize, fa), (1, fb)] {
                        if doms[s][f].is_none() {
                            doms[s][f] = Some(face_dom(solids[s], f, cdefl, Some(ddefl))?);
                        }
                    }
                    let band = 4.0 * cdefl + margin;
                    let miss = |dm: &FDom| dm.pts.iter().all(|w| w.windows(2).all(|x| seg_line_dist(x[0], x[1], lp, ax.z) > band));
                    if crate::budget::debug_on() {
                        let md = |dm: &FDom| dm.pts.iter().flat_map(|w| w.windows(2).map(|x| seg_line_dist(x[0], x[1], lp, ax.z))).fold(f64::INFINITY, f64::min);
                        eprintln!("tangent pair {fa}/{fb}: line {lp:?} dir {:?}, boundary to line a {:e} b {:e}, band {band:e}", ax.z, md(doms[0][fa].as_ref().unwrap()), md(doms[1][fb].as_ref().unwrap()));
                    }
                    if miss(doms[0][fa].as_ref().unwrap()) || miss(doms[1][fb].as_ref().unwrap()) {
                        continue;
                    }
                    // What a face holds of the line ends on its boundary, so lies between the
                    // first and the last place its boundary comes near the line. Two such
                    // stretches apart: no contact.
                    if tangent_span_on() {
                        let span = |dm: &FDom| {
                            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
                            for x in dm.pts.iter().flat_map(|w| w.windows(2)) {
                                if seg_line_dist(x[0], x[1], lp, ax.z) <= band {
                                    for q in x {
                                        let t = dot(sub(*q, lp), ax.z);
                                        lo = lo.min(t - band);
                                        hi = hi.max(t + band);
                                    }
                                }
                            }
                            (lo, hi)
                        };
                        let (a, b) = (span(doms[0][fa].as_ref().unwrap()), span(doms[1][fb].as_ref().unwrap()));
                        if crate::budget::debug_on() {
                            eprintln!("tangent spans {a:?} {b:?}");
                        }
                        if a.1 < b.0 || b.1 < a.0 {
                            continue;
                        }
                    }
                    // Undecided at the coarse boundary: again on a fine one (a boundary near the
                    // line, as where a plane of one solid touches a fillet of the other next to
                    // that fillet's own tangent edge).
                    if tangent_edge_on() {
                        let fdefl = 1e-3 * cdefl;
                        let fband = 4.0 * fdefl + margin;
                        let fmiss = |s: usize, f: usize| -> Option<bool> {
                            let dm = face_dom(solids[s], f, fdefl, Some(fdefl))?;
                            if crate::budget::debug_on() {
                                let md = dm.pts.iter().flat_map(|w| w.windows(2).map(|x| seg_line_dist(x[0], x[1], lp, ax.z))).fold(f64::INFINITY, f64::min);
                                eprintln!("tangent fine: side {s} face {f} boundary to line {md:e} band {fband:e}");
                            }
                            Some(dm.pts.iter().all(|w| w.windows(2).all(|x| seg_line_dist(x[0], x[1], lp, ax.z) > fband)))
                        };
                        if fmiss(0, fa)? || fmiss(1, fb)? {
                            continue;
                        }
                    }
                    // The line runs in both faces: a contact along it that separates no region
                    // of either face (each stays on one side of the other). No curve; the
                    // boolean then refuses a result that keeps both faces there (two parts
                    // joined along a line).
                    if tangent_touch() {
                        let (da, db) = (doms[0][fa].as_ref().unwrap(), doms[1][fb].as_ref().unwrap());
                        // A point of the line inside both faces, over the span of their boundaries.
                        let mut lo = f64::INFINITY;
                        let mut hi = f64::NEG_INFINITY;
                        for dm in [da, db] {
                            for q in dm.pts.iter().flatten() {
                                let t = dot(sub(*q, lp), ax.z);
                                lo = lo.min(t);
                                hi = hi.max(t);
                            }
                        }
                        let mut found = None;
                        if lo < hi {
                            for k in 1..64 {
                                let p = add(lp, mul(ax.z, lo + (hi - lo) * k as f64 / 64.0));
                                if da.classify(sa, p, margin).map(|r| r.0) == Some(true) && db.classify(sb, p, margin).map(|r| r.0) == Some(true) {
                                    found = Some(p);
                                    break;
                                }
                            }
                        }
                        if let Some(p) = found {
                            TOUCHES.with(|t| t.borrow_mut().push((fa, fb, p)));
                            continue;
                        }
                    }
                }
                // A plane tangent to a cylinder along one face's own boundary (that face's
                // edge lies on the line): the contact is along that edge, which the edge
                // crossings settle; no curve.
                if why == "plane tangent to a cylinder" && tangent_edge_on() {
                    let (pl, ax) = match (sa, sb) {
                        (Surface::Plane(p), Surface::Cyl(a, _)) | (Surface::Cyl(a, _), Surface::Plane(p)) => (*p, *a),
                        _ => unreachable!(),
                    };
                    let lp = sub(ax.o, mul(pl.z, dot(sub(ax.o, pl.o), pl.z)));
                    // An edge of either face lying on the line over its whole length.
                    let on_line = |g: &GBrep, f: usize| {
                        g.faces[f].wires.iter().flatten().any(|&(e, _)| {
                            let ed = &g.edges[e];
                            match &ed.curve {
                                Some(Curve::Line { d, .. }) if len(cross(*d, ax.z)) < 1e-9 => {
                                    let lt = |p: P3| {
                                        let r = sub(p, lp);
                                        len(sub(r, mul(ax.z, dot(r, ax.z))))
                                    };
                                    lt(g.verts[ed.v0].p) <= margin && lt(g.verts[ed.v1].p) <= margin
                                }
                                _ => false,
                            }
                        })
                    };
                    if on_line(solids[0], fa) || on_line(solids[1], fb) {
                        if crate::budget::debug_on() {
                            eprintln!("tangent along an edge: pair {fa}/{fb}");
                        }
                        continue;
                    }
                }
                // A plane tangent to a torus touches it along a circle, to a sphere at a point.
                if (why == "plane tangent to a torus" || why == "plane tangent to a sphere") && round_touch_on() {
                    let (pl, ax, rho) = match (sa, sb) {
                        (Surface::Plane(p), Surface::Torus(a, rr, _)) | (Surface::Torus(a, rr, _), Surface::Plane(p)) => (*p, *a, *rr),
                        (Surface::Plane(p), Surface::Sphere(a, _)) | (Surface::Sphere(a, _), Surface::Plane(p)) => (*p, *a, 0.0),
                        _ => unreachable!(),
                    };
                    let ctr = sub(ax.o, mul(pl.z, dot(sub(ax.o, pl.o), pl.z)));
                    // Distance of a point to the contact circle (or point).
                    let off = |p: P3| {
                        let r = sub(p, ctr);
                        let h = dot(r, pl.z);
                        let q = len(sub(r, mul(pl.z, h)));
                        (q - rho).hypot(h)
                    };
                    let ring = |k: usize, n: usize| {
                        let (sn, cs) = (TAU * k as f64 / n as f64).sin_cos();
                        add(ctr, add(mul(ax.x, rho * cs), mul(ax.y, rho * sn)))
                    };
                    let n = if rho > 0.0 { 64 } else { 1 };
                    // The distance to the contact changes by at most the way along the boundary:
                    // a segment stays off by the smaller end distance less half its length.
                    let (mut out, mut inside_both) = (false, false);
                    for (dd, sag) in [(cdefl, ddefl), (1e-3 * cdefl, 1e-3 * cdefl)] {
                        let band = 4.0 * dd + margin;
                        let (Some(da), Some(db)) = (face_dom(solids[0], fa, dd, Some(sag)), face_dom(solids[1], fb, dd, Some(sag))) else { return dbg(why) };
                        for (dm, sf) in [(&da, sa), (&db, sb)] {
                            let clear = dm.pts.iter().all(|w| w.windows(2).all(|x| off(x[0]).min(off(x[1])) - 0.5 * dist(x[0], x[1]) > band));
                            // A boundary clear of the contact has all of it on one side.
                            if clear && dm.classify(sf, ring(0, n), margin).map(|r| r.0) == Some(false) {
                                out = true;
                            }
                        }
                        if out {
                            break;
                        }
                        for k in 0..n {
                            let q = ring(k, n);
                            if da.classify(sa, q, margin).map(|r| r.0) == Some(true) && db.classify(sb, q, margin).map(|r| r.0) == Some(true) {
                                inside_both = true;
                                TOUCHES.with(|t| t.borrow_mut().push((fa, fb, q)));
                                break;
                            }
                        }
                        if inside_both {
                            break;
                        }
                    }
                    // The contact along an edge of one of the faces: the edge crossings settle it.
                    let on_ring = |g: &GBrep, f: usize| {
                        g.faces[f].wires.iter().flatten().any(|&(e, _)| {
                            let ed = &g.edges[e];
                            matches!(&ed.curve, Some(c @ Curve::Circle { .. }) if (0..=8).all(|k| off(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0)) <= margin))
                        })
                    };
                    if out || inside_both || (rho > 0.0 && (on_ring(solids[0], fa) || on_ring(solids[1], fb))) {
                        if crate::budget::debug_on() {
                            eprintln!("round touch: pair {fa}/{fb} clear {out} inside both {inside_both}");
                        }
                        continue;
                    }
                }
                if why.starts_with("coincident") || why.contains("touching") || why.contains("tangent") || why.contains("apex") {
                    if crate::budget::debug_on() {
                        eprintln!("refused pair {fa}/{fb}: {why}");
                    }
                    return dbg(why);
                }
                for (s, f) in [(0usize, fa), (1, fb)] {
                    if doms[s][f].is_none() {
                        doms[s][f] = Some(face_dom(solids[s], f, cdefl, Some(ddefl))?);
                    }
                }
                let pbox = |polys: &Vec<Vec<P2>>| {
                    let mut bx = [f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
                    for q in polys.iter().flatten() {
                        bx = [bx[0].min(q[0]), bx[1].min(q[1]), bx[2].max(q[0]), bx[3].max(q[1])];
                    }
                    bx
                };
                let wpad = 4.0 * cdefl;
                let mut ruled_cs: Option<Vec<Comp>> = None;
                // Two ruled surfaces: where the first one's rulings do not settle it (a thin hole
                // through a large cylinder spans too little of a turn there), the other's.
                let both = ruled(sa) && ruled(sb) && other_rulings_on();
                for swap in swap.into_iter().chain(if both { Some(true) } else { None }) {
                    if ruled_cs.is_some() {
                        break;
                    }
                    let (rs, os, dm) = if swap { (sb, sa, doms[1][fb].as_ref().unwrap()) } else { (sa, sb, doms[0][fa].as_ref().unwrap()) };
                    // The face's parameter box from its coarse boundary, widened by that boundary's
                    // error (4 x its deflection, in length along the rulings and in angle by the
                    // smallest radius); the fine boundary where the radius gets small.
                    let cb = pbox(&dm.polys);
                    let rmin = match rs {
                        Surface::Cyl(_, r) => *r,
                        Surface::Cone(_, r, al) => (r + (cb[1] - wpad) * al.sin()).abs().min((r + (cb[3] + wpad) * al.sin()).abs()),
                        _ => 0.0,
                    };
                    let bx = if rmin > 1e-2 * scale {
                        let upad = if cb[2] - cb[0] > TAU - 1e-9 { 0.0 } else { wpad / rmin };
                        let ub = if cb[2] - cb[0] + 2.0 * upad >= TAU { [cb[0], cb[0] + TAU] } else { [cb[0] - upad, cb[2] + upad] };
                        [ub[0], cb[1] - wpad, ub[1], cb[3] + wpad]
                    } else {
                        pbox(&dm.finest()?.polys)
                    };
                    let pu = 1e-9 * (bx[2] - bx[0]).abs().max(1.0);
                    let bx = [bx[0] - pu, bx[1], bx[2] + pu, bx[3]];
                    // A frame far from the face (its v range at 5e5 in some files) costs the
                    // quadratic its digits: the surface is cut in a frame moved to the face.
                    let wm = 0.5 * (bx[1] + bx[3]);
                    let shifted = if recenter_on() && wm.abs() > 4.0 * (bx[3] - bx[1]).abs() + 1e-3 * scale { shift_v(rs, wm) } else { None };
                    let obox = if swap { boxes[0][fa] } else { boxes[1][fb] };
                    let rr = match &shifted {
                        Some(rs2) => ruled_ssi(rs2, os, [bx[0], bx[1] - wm, bx[2], bx[3] - wm], Some(obox), tau, scale).map(|mut cs| {
                            for c in &mut cs {
                                for x in &mut c.pts {
                                    x.1[1] += wm;
                                }
                            }
                            cs
                        }),
                        None => ruled_ssi(rs, os, bx, Some(obox), tau, scale),
                    };
                    if crate::budget::debug_on() {
                        eprintln!("ruled pair {fa}/{fb}: cb {cb:?} bx {bx:?} rmin {rmin}: {:?}", rr.as_ref().map(|cs| cs.iter().map(|c| (c.closed, c.pts.len(), c.pts.first().map(|x| x.1), c.pts.last().map(|x| x.1))).collect::<Vec<_>>()));
                    }
                    if let Some(mut cs) = rr {
                        if swap {
                            for c in &mut cs {
                                for x in &mut c.pts {
                                    std::mem::swap(&mut x.1, &mut x.2);
                                }
                            }
                        }
                        ruled_cs = Some(cs);
                    }
                }
                // The enclosures of both faces first: cheap where the faces are apart and general
                // where they meet. What they refuse goes to the special methods.
                let enclosed = |covers: &mut crate::fxhash::FxMap<(u8, usize), Option<std::rc::Rc<crate::gfree::FaceCover>>>, first: bool| -> Option<Vec<Comp>> {
                    for (s, f, sf) in [(0u8, fa, sa), (1, fb, sb)] {
                        if !covers.contains_key(&(s, f)) {
                            let b = *uvboxes.borrow_mut().entry((s, f)).or_insert_with(|| uv_box(sf, doms[s as usize][f].as_ref().unwrap(), wpad, scale));
                            let c = b.map(|(bx, tx)| std::rc::Rc::new(crate::gfree::FaceCover::new(sf, bx, tx)));
                            covers.insert((s, f), c);
                        }
                    }
                    let (Some(ca), Some(cb)) = (&covers[&(0, fa)], &covers[&(1, fb)]) else { return dbg("no parameter box for an enclosed pair") };
                    let cs = crate::gfree::free_ssi(sa, sb, ca, cb, first, tau, scale)?;
                    if crate::budget::debug_on() {
                        eprintln!("enclosed pair {fa}/{fb}: ba {:?} bb {:?}: {:?}", ca.b, cb.b, cs.iter().map(|c| (c.closed, c.pts.len(), c.pts[0].0, c.pts[c.pts.len() - 1].0)).collect::<Vec<_>>());
                    }
                    Some(cs)
                };
                // A spline surface straight in one direction against a plane or quadric.
                if ruled_cs.is_none() && !crate::budget::env_on!("BZK_NO_RULED_FREE") {
                    for (s, f, sf, os) in [(0u8, fa, sa, sb), (1, fb, sb, sa)] {
                        if crate::gruled::straight_way(sf).is_none() {
                            continue;
                        }
                        let b = *uvboxes.borrow_mut().entry((s, f)).or_insert_with(|| uv_box(sf, doms[s as usize][f].as_ref().unwrap(), wpad, scale));
                        let Some((_, tx)) = b else { continue };
                        if let Some(mut cs) = crate::gruled::ruled_free_ssi(sf, os, tx, scale) {
                            // Found over the spline face's whole box: a branch that comes nowhere
                            // near the other face is no part of the section.
                            if !crate::budget::env_on!("BZK_NO_RULED_NEAR") {
                                let ob = &boxes[1 - s as usize][[fa, fb][1 - s as usize]];
                                cs.retain(|c| c.pts.windows(2).any(|w| {
                                    let pad = 0.05 * dist(w[0].0, w[1].0) + wpad + 1e4 * tau;
                                    (0..3).all(|k| w[0].0[k].min(w[1].0[k]) - pad <= ob.1[k] && w[0].0[k].max(w[1].0[k]) + pad >= ob.0[k])
                                }));
                            }
                            if s == 1 {
                                cs.iter_mut().flat_map(|c| &mut c.pts).for_each(|x| std::mem::swap(&mut x.1, &mut x.2));
                            }
                            ruled_cs = Some(cs);
                            break;
                        }
                    }
                }
                let tried = ruled_cs.is_none() && crate::gfree::hull_ssi_on() && hull_first_on();
                if tried {
                    ruled_cs = enclosed(&mut covers, true);
                }
                // A torus against a plane, quadric or torus: by the torus's meridian circles.
                if ruled_cs.is_none() && family_on() {
                    let tor = |s: &Surface| matches!(s, Surface::Torus(..));
                    let other = |s: &Surface| matches!(s, Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Sphere(..) | Surface::Torus(..));
                    let tswap = if tor(sa) && other(sb) { Some(false) } else if tor(sb) && other(sa) { Some(true) } else { None };
                    if let Some(swap) = tswap {
                        let (ts, os, dm) = if swap { (sb, sa, doms[1][fb].as_ref().unwrap()) } else { (sa, sb, doms[0][fa].as_ref().unwrap()) };
                        let Surface::Torus(_, rr, r) = ts else { unreachable!() };
                        // The face's parameter box from its coarse boundary, widened by that
                        // boundary's error in angle (by the smallest radius in u, the tube's in v).
                        let cb = pbox(&dm.polys);
                        let (upad, vpad) = (wpad / (rr - r).max(1e-300), wpad / r);
                        let ub = if cb[2] - cb[0] + 2.0 * upad >= TAU { [cb[0], cb[0] + TAU] } else { [cb[0] - upad, cb[2] + upad] };
                        let vb = if cb[3] - cb[1] + 2.0 * vpad >= TAU { [cb[1], cb[1] + TAU] } else { [cb[1] - vpad, cb[3] + vpad] };
                        // Each implicit function here is a signed distance (Lipschitz 1): a face
                        // box whose centre is farther from the other surface than its half
                        // diagonal holds no point of it, so no curve.
                        let apart = |s: usize, f: usize, other: &Surface| {
                            let b = &boxes[s][f];
                            let c = mul(add(b.0, b.1), 0.5);
                            implicit(other, c).map_or(false, |d| d.abs() > 0.5 * len(sub(b.1, b.0)) + 1e3 * tau)
                        };
                        let rr = if apart(0, fa, sb) || apart(1, fb, sa) {
                            Some(Vec::new())
                        } else {
                            crate::gfamily::torus_ssi(ts, os, [ub[0], vb[0], ub[1], vb[1]], tau, scale)
                        };
                        if crate::budget::debug_on() {
                            eprintln!("torus pair {fa}/{fb}: cb {cb:?} other {os:?}: {:?}", rr.as_ref().map(|cs| cs.iter().map(|c| (c.closed, c.pts.len(), c.pts[0].0, c.pts[c.pts.len() - 1].0)).collect::<Vec<_>>()));
                        }
                        if let Some(mut cs) = rr {
                            if swap {
                                for c in &mut cs {
                                    for x in &mut c.pts {
                                        std::mem::swap(&mut x.1, &mut x.2);
                                    }
                                }
                            }
                            ruled_cs = Some(cs);
                        }
                    }
                }
                if ruled_cs.is_none() && crate::budget::debug_pair() {
                    let k = |s: &Surface| match s { Surface::Plane(_) => "plane", Surface::Cyl(..) => "cyl", Surface::Cone(..) => "cone", Surface::Sphere(..) => "sphere", Surface::Torus(..) => "torus", Surface::Nurbs(_) => "nurbs", Surface::Extrusion(..) => "extr", Surface::Revolution(..) => "rev" };
                    eprintln!("pair refused: {} {} ({why}) ruled_tried {}", k(sa), k(sb), swap.is_some());
                }
                let cs = match ruled_cs {
                    Some(cs) => cs,
                    None if free2 || (!free && crate::gfree::hull_ssi_on() && crate::gfree::elementary(sa) && crate::gfree::elementary(sb)) => {
                        // Two parametric surfaces, or two elementary ones in general position that
                        // the special methods leave.
                        if tried { return dbg(why); }
                        enclosed(&mut covers, false).or_else(|| dbg(why))?
                    }
                    None if contour_on() || free => {
                        // By contours on one face's parameters against the other's implicit
                        // function: on the face that is not a plane, else the smaller one.
                        let size = |s: usize, f: usize| {
                            let b = &boxes[s][f];
                            len(sub(b.1, b.0))
                        };
                        let pick_b = if free { nb } else { match (matches!(sa, Surface::Plane(_)), matches!(sb, Surface::Plane(_))) {
                            (true, false) => true,
                            (false, true) => false,
                            _ => size(1, fb) < size(0, fa),
                        } };
                        let (ps, os, dm) = if pick_b { (sb, sa, doms[1][fb].as_ref().unwrap()) } else { (sa, sb, doms[0][fa].as_ref().unwrap()) };
                        let hk = if pick_b { (1u8, fb) } else { (0u8, fa) };
                        if free && !hulls.contains_key(&hk) {
                            let h = face_hull(ps, dm, cdefl, scale);
                            hulls.insert(hk, h);
                        }
                        let clear_side = free && hulls[&hk].as_ref().map_or(false, |h| h.one_side(|p| implicit(os, p).unwrap(), 1e3 * tau));
                        if clear_side {
                            Vec::new()
                        } else {
                        let cb = pbox(&dm.polys);

                        let Some((_, lo)) = speed_bounds(ps, cb) else {
                            if crate::budget::debug_on() {
                                eprintln!("no speed bounds for {ps:?} over {cb:?}");
                            }
                            return dbg(why);
                        };
                        let period = |k: usize| if free { if k == 0 { ps.uperiod() } else { ps.vperiod() } } else { None };
                        let per = |k: usize| match ps {
                            Surface::Plane(_) => false,
                            Surface::Torus(..) => true,
                            Surface::Sphere(..) | Surface::Cyl(..) | Surface::Cone(..) => k == 0,
                            _ => period(k).is_some(),
                        };
                        let plen = [period(0).unwrap_or(TAU), period(1).unwrap_or(TAU)];
                        let dom = ps.domain();
                        let mut bx = [0.0; 4];
                        let mut full = [false; 2];
                        for k in 0..2 {
                            let pad = if lo[k] > 1e-2 * scale.min(1.0) { wpad / lo[k] } else { f64::INFINITY };
                            let d = if k == 0 { dom.0 } else { dom.1 };
                            if per(k) && (cb[k + 2] - cb[k] + 2.0 * pad >= plen[k] || !pad.is_finite()) {
                                bx[k] = cb[k];
                                bx[k + 2] = cb[k] + plen[k];
                                full[k] = true;
                            } else if pad.is_finite() {
                                bx[k] = cb[k] - pad;
                                bx[k + 2] = cb[k + 2] + pad;
                            } else if free && !per(k) && d[0].is_finite() {
                                // A parametric surface stops at its domain.
                                bx[k] = d[0];
                                bx[k + 2] = d[1];
                            } else {
                                return dbg("no parameter box for the contour");
                            }
                            if free && !per(k) && d[0].is_finite() {
                                bx[k] = bx[k].max(d[0]);
                                bx[k + 2] = bx[k + 2].min(d[1]);
                            }
                        }
                        if matches!(ps, Surface::Sphere(..)) {
                            bx[1] = bx[1].max(-0.5 * std::f64::consts::PI);
                            bx[3] = bx[3].min(0.5 * std::f64::consts::PI);
                        }
                        // A parametric face all of whose covering balls lie clear on one side
                        // of the analytic surface (a distance) does not meet it.
                        let mut cs = contour_ssi(ps, os, bx, full[0], full[1], plen, tau, scale).or_else(|| dbg(why))?;
                        if crate::budget::debug_on() {
                            eprintln!("contour pair {fa}/{fb} on {}: {ps:?} vs {os:?} cb {cb:?} bx {bx:?} full {full:?}: {:?}", if pick_b { "b" } else { "a" }, cs.iter().map(|c| (c.closed, c.pts.len(), c.pts.first().map(|x| if pick_b { x.2 } else { x.1 }), c.pts.last().map(|x| if pick_b { x.2 } else { x.1 }))).collect::<Vec<_>>());
                        }
                        if pick_b {
                            for c in &mut cs {
                                for x in &mut c.pts {
                                    std::mem::swap(&mut x.1, &mut x.2);
                                }
                            }
                        }
                        cs
                        }
                    }
                    None => return dbg(why),
                };
                general = cs;
                Vec::new()
            }
        };
        if curves.is_empty() && general.is_empty() {
            continue;
        }
        for c in &curves {
            for k in 0..8 {
                let t = match c {
                    Curve::Line { .. } => k as f64,
                    _ => k as f64 * TAU / 8.0,
                };
                let p = c.at(t);
                if implicit(sa, p)?.abs() > 1e3 * tau || implicit(sb, p)?.abs() > 1e3 * tau {
                    return dbg("intersection curve off its surfaces");
                }
            }
        }
        for (s, f) in [(0usize, fa), (1, fb)] {
            if doms[s][f].is_none() {
                doms[s][f] = Some(face_dom(solids[s], f, cdefl, Some(ddefl))?);
            }
        }
        // Events on this pair: edges of fa through fb, edges of fb through fa.
        let mut here: Vec<usize> = Vec::new();
        for (s, f, of) in [(0u8, fa, fb), (1u8, fb, fa)] {
            let g = solids[s as usize];
            let og = solids[1 - s as usize];
            let osurf = &og.faces[of].surf;
            for &(e, _) in g.faces[f].wires.iter().flatten() {
                // A notched face's edges in the contact plane bound no piece of the line; one
                // that ends on them must leave the plane for good (its end is no crossing).
                if let Some(nt) = notches.iter().find(|n| n.o == s as usize) {
                    let cp = copl.as_ref().unwrap();
                    let inpl = |x: usize| cp.edge_pl[nt.o][x].contains(&nt.k);
                    if inpl(e) {
                        continue;
                    }
                    let ends = |v: usize| g.faces[f].wires.iter().flatten().any(|&(x, _)| inpl(x) && (g.edges[x].v0 == v || g.edges[x].v1 == v));
                    let (z0, z1) = (ends(g.edges[e].v0), ends(g.edges[e].v1));
                    if z0 || z1 {
                        if !leaves_plane(&g.edges[e], cp.planes[nt.k], z0, z1, tau, cdefl) {
                            return dbg("an edge from a notch comes back to the contact plane");
                        }
                        continue;
                    }
                }
                let key = (s, e, of);
                if !ev_of.contains_key(&key) {
                    let ed = &g.edges[e];
                    let mut list = Vec::new();
                    // An edge whose box misses the other face's box has no crossing inside it.
                    let ebox = edge_box(ed);
                    let mut away = ebox.map_or(false, |bx| !meet(&bx, &boxes[1 - s as usize][of]));
                    // The implicit functions are distances (gradient of length at most 1): a
                    // value at the box's centre above its half diagonal leaves no point of the
                    // box, so none of the edge, on the surface or near it.
                    if let (false, Some((lo, hi)), true) = (away, ebox, far_skip()) {
                        let m = mul(add(lo, hi), 0.5);
                        if let Some(gm) = implicit(osurf, m) {
                            away = gm.abs() > 0.5 * dist(lo, hi) * (1.0 + 1e-9) + 1e5 * tau;
                        }
                    }
                    // A parametric surface: balls covering it over the face's parameter box
                    // (made once per face), for the same test and to skip the edge outright.
                    let mut hull: Option<&crate::gfree::Hull> = None;
                    let mut cover: Option<std::rc::Rc<crate::gfree::FaceCover>> = None;
                    if !away && implicit(osurf, [0.0; 3]).is_none() {
                        let hk = (1 - s, of);
                        if doms[1 - s as usize][of].is_none() {
                            doms[1 - s as usize][of] = Some(face_dom(og, of, cdefl, Some(ddefl))?);
                        }
                        if curve_hits_on() {
                            let dm = doms[1 - s as usize][of].as_ref().unwrap();
                            cover = covers.entry(hk).or_insert_with(|| uv_box(osurf, dm, 4.0 * cdefl, scale).map(|(bx, tx)| std::rc::Rc::new(crate::gfree::FaceCover::new(osurf, bx, tx)))).clone().filter(|c| c.settled());
                        }
                        if cover.is_none() && !hulls.contains_key(&hk) {
                            let h = face_hull(osurf, doms[1 - s as usize][of].as_ref().unwrap(), cdefl, scale);
                            hulls.insert(hk, h);
                        }
                        hull = hulls.get(&hk).and_then(|h| h.as_ref());
                        if let (Some(h), Some((lo, hi))) = (hull, ebox) {
                            if h.dist_lb(mul(add(lo, hi), 0.5)) > 0.5 * dist(lo, hi) * (1.0 + 1e-9) + 1e5 * tau {
                                away = true;
                            }
                        }
                    }
                    if let (false, Some(c)) = (away, &ed.curve) {
                        // How far apart the edges meeting at its ends really end: beyond that band all of
                        // them end on one side.
                        let vtol = ed.tol.max(g.verts[ed.v0].tol).max(g.verts[ed.v1].tol);
                        let sp = &spread[s as usize];
                        let vtol = if end_factor() == 0.0 { vtol.max(1.01 * sp[ed.v0].max(sp[ed.v1])) } else { end_factor() * vtol };
                        // Where all of them end on one side of the surface, that is the vertex's side,
                        // however near it is.
                        let vtol = [ed.v0, ed.v1].map(|v| {
                            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
                            for q in &ends[s as usize][v] {
                                let d = implicit(osurf, *q).unwrap_or(0.0);
                                lo = lo.min(d);
                                hi = hi.max(d);
                            }
                            if same_side_on() && (lo > 10.0 * tau || hi < -10.0 * tau) { 0.0 } else { vtol }
                        });
                        ENDS_TOUCH.with(|x| x.set(!crate::budget::env_on!("BZK_NO_ENDS_TOUCH") && (copl.is_none() || !crate::budget::env_on!("BZK_NO_ENDS_TOUCH_COPL"))));
                        let roots = edge_roots(c, ed.t0, ed.t1, osurf, tau, scale, cover.as_deref(), hull, vtol);
                        ENDS_TOUCH.with(|x| x.set(false));
                        let Some(roots) = roots else {
                            if crate::budget::debug_on() {
                                eprintln!("edge roots refused: side {s} edge {e} {:?} [{} {}] face {of} {:?}", c, ed.t0, ed.t1, osurf);
                            }
                            return None;
                        };
                        let mut roots = roots;
                        let mut grazes: Vec<f64> = Vec::new();
                        let mut corners: Vec<P3> = Vec::new();
                        // Touches: refused unless clearly outside the other face.
                        for t in TOUCH_T.with(|x| x.borrow().clone()) {
                            let p = c.at(t);
                            // An edge in a contact plane against a face that meets that plane
                            // only along its own edges there: they meet only at the contact
                            // points, found in the plane.
                            if let Some(cp) = &copl {
                                let mut apart = false;
                                for &k in &cp.edge_pl[s as usize][e] {
                                    apart = apart || (cp.face_pl[1 - s as usize][of] != Some(k) && copl_one_sided(cp, og, 1 - s as usize, of, k, tau, cdefl, None) == Some(true));
                                }
                                if apart {
                                    match cp.cv.iter().find(|x| dist(x.p, p) <= 1e4 * tau) {
                                        None => continue,
                                        // At a contact point on this edge and an edge of the face
                                        // (a blend tangent to the plane there): it meets the face
                                        // in that point.
                                        Some(x) => {
                                            let me = x.on.iter().find(|o| o.0 == s as usize && o.1 == e);
                                            let ot = x.on.iter().any(|o| o.0 == 1 - s as usize && og.faces[of].wires.iter().flatten().any(|y| y.0 == o.1));
                                            if let (Some(&(_, _, tc)), true) = (me, ot) {
                                                if !roots.iter().any(|&r| dist(c.at(r), x.p) < 1e4 * tau) {
                                                    roots.push(tc);
                                                }
                                                continue;
                                            }
                                        }
                                    }
                                }
                            }
                            // An edge that leaves the contact plane from a contact point where the other face has
                            // its own corner or edge: they meet there, and the section may start there.
                            if copl.as_ref().is_some_and(|cp| cp.cv.iter().any(|x| dist(x.p, p) < 1e4 * tau && x.at(s as usize, e, g) && x.of_face(1 - s as usize, of, og))) && corner_on() {
                                if !roots.iter().any(|&r| dist(c.at(r), p) < 1e4 * tau) {
                                    roots.push(t);
                                }
                                continue;
                            }
                            let dm = doms[1 - s as usize][of].as_ref().unwrap();
                            let cls = dm.classify(osurf, p, margin).or_else(|| dm.classify_tight(osurf, p, scale));
                            if crate::budget::debug_on() {
                                eprintln!("touch side {s} edge {e} face {of} at {p:?}: {:?} g {:?} edge planes {:?} face plane {:?} one-sided {:?} surf {:?} edge {:?}", cls.map(|r| r.0), implicit(osurf, p), copl.as_ref().map(|c| c.edge_pl[s as usize][e].clone()), copl.as_ref().map(|c| c.face_pl[1 - s as usize][of]), copl.as_ref().map(|cp| cp.edge_pl[s as usize][e].iter().map(|&k| copl_one_sided(cp, og, 1 - s as usize, of, k, tau, cdefl, None)).collect::<Vec<_>>()), osurf, c);
                            }
                            if cls.map(|r| r.0) != Some(false) {
                                // An end of the edge that is a corner of the solid's own part of the contact plane, inside the
                                // other's contact face: a section may start there (a side wall that goes on past the plane).
                                if let (Some(true), Some(cp), false) = (cls.map(|r| r.0), &mut copl, crate::budget::env_on!("BZK_NO_CORNER_EVENT")) {
                                    let v = if (t - ed.t0).abs() <= (t - ed.t1).abs() { ed.v0 } else { ed.v1 };
                                    let k = cp.face_pl[1 - s as usize][of].filter(|k| (0..g.edges.len()).any(|x| cp.edge_pl[s as usize][x].contains(k) && (g.edges[x].v0 == v || g.edges[x].v1 == v)));
                                    if let Some(k) = k.filter(|_| dist(g.verts[v].p, p) < 1e4 * tau) {
                                        list.push(corner_event(cp, &mut xev, &mut evs, g, s as usize, v, k, fb, &b.faces[fb].surf)?);
                                        corners.push(p);
                                        continue;
                                    }
                                }
                                // Inside the face it is a point of both edge and section.
                                if cls.map(|r| r.0) == Some(true) && crate::budget::env_on!("BZK_TOUCH_EVENT") {
                                    roots.push(t);
                                    grazes.push(t);
                                    continue;
                                }
                                return dbg("an edge touches the other surface");
                            }
                        }
                        for t in roots {
                            let p = c.at(t);
                            if corners.iter().any(|&q| dist(p, q) < 1e4 * tau) {
                                continue;
                            }
                            // A crossing of two boundaries in a contact plane, this edge's and one
                            // of the other face's: one event for both.
                            if let Some(cp) = &copl {
                                let ow = &og.faces[of];
                                let hit = cp.cv.iter().position(|x| {
                                    dist(x.p, p) < 1e4 * tau
                                        && (x.on.iter().any(|o| o.0 == s as usize && o.1 == e)
                                        && (x.on.iter().any(|o| o.0 == 1 - s as usize && ow.wires.iter().flatten().any(|y| y.0 == o.1)))
                                            || corner_on() && x.at(s as usize, e, g) && x.of_face(1 - s as usize, of, og))
                                });
                                if let Some(xi) = hit {
                                    let k = match xev[xi] {
                                        Some(k) => k,
                                        None => {
                                            // On an edge of a (side 3: a contact point of the
                                            // boundaries in a contact plane).
                                            let x = &cp.cv[xi];
                                            let &(_, ea, ta) = x.on.iter().find(|o| o.0 == 0)?;
                                            evs.push(XEv { p: x.p, side: 3, edge: ea, t: ta, face: of, uv: osurf.invert(x.p, None) });
                                            xev[xi] = Some(evs.len() - 1);
                                            evs.len() - 1
                                        }
                                    };
                                    list.push(k);
                                    continue;
                                }
                            }
                            let dm = doms[1 - s as usize][of].as_ref().unwrap();
                            // Near the boundary: again on the face's boundary sampled to its own
                            // accuracy; on it within that accuracy refused.
                            let (inside, uv) = dm.classify(osurf, p, margin).or_else(|| if edge_tight_on() { dm.classify_tight(osurf, p, scale) } else { None }).or_else(|| {
                                if crate::budget::debug_on() {
                                    eprintln!("near boundary: side {s} edge {e} ({:?} {}..{}) t {t} at {p:?} face {of} {osurf:?} tol {:e}", c, solids[s as usize].edges[e].t0, solids[s as usize].edges[e].t1, solids[s as usize].edges[e].tol);
                                }
                                dbg("an edge crosses near the boundary of a face")
                            })?;
                            if inside {
                                evs.push(XEv { p, side: s, edge: e, t, face: of, uv });
                                list.push(evs.len() - 1);
                                if grazes.contains(&t) {
                                    grazed.insert(evs.len() - 1);
                                }
                            }
                        }
                    }
                    ev_of.insert(key, list);
                }
                here.extend(ev_of[&key].iter().copied());
            }
        }
        here.extend(tips.iter().copied());
        here.sort_unstable();
        here.dedup();
        // Each event on exactly one curve of the pair (analytic ones first, then the general
        // branches, as indices curves.len()..).
        // A line's base point taken next to the faces (a line from a surface frame far away
        // carries parameters of 5e5 into the result's edges).
        let curves: Vec<Curve> = if rebase_on() {
            // (A cone's face through its apex can have an unbounded box.)
            let c0 = [&boxes[0][fa], &boxes[1][fb]].iter().map(|b| mul(add(b.0, b.1), 0.5)).find(|c| c.iter().all(|x| x.is_finite()));
            curves
                .into_iter()
                .map(|c| match c {
                    Curve::Line { p, d } => Curve::Line { p: c0.map_or(p, |c0| add(p, mul(d, dot(sub(c0, p), d)))), d },
                    c => c,
                })
                .collect()
        } else {
            curves
        };
        let nc = curves.len();
        let mut on: Vec<Vec<(f64, usize)>> = vec![Vec::new(); nc + general.len()];
        for &k in &here {
            let p = evs[k].p;
            let mut best: Option<(f64, usize, f64)> = None;
            let mut second = f64::INFINITY;
            for (ci, c) in curves.iter().enumerate() {
                let t = curve_param(c, p)?;
                let d = dist(c.at(t), p);
                if best.map_or(true, |x| d < x.0) {
                    second = second.min(best.map_or(f64::INFINITY, |x| x.0));
                    best = Some((d, ci, t));
                } else {
                    second = second.min(d);
                }
            }
            for (gi, c) in general.iter().enumerate() {
                let (d, t) = poly_param(c, p);
                let (d, t) = by_parameters(c, p, (d, t), 1e-3 * scale, &evs[k], [(sa, &solids[0], fa), (sb, &solids[1], fb)]);
                if best.map_or(true, |x| d < x.0) {
                    second = second.min(best.map_or(f64::INFINITY, |x| x.0));
                    best = Some((d, nc + gi, t));
                } else {
                    second = second.min(d);
                }
            }
            let (d, ci, t) = best?;
            // The input's edges lie within their tolerance of their faces, so a crossing can sit
            // that far off the exact curve (the arc then ends at it through samples).
            let etol = if evs[k].edge == usize::MAX { 0.0 } else { solids[if evs[k].side == 1 { 1 } else { 0 }].edges[evs[k].edge].tol.min(1e-3 * scale) };
            // With nearest-point distances (ellipses included) an end crossing more than twice
            // its edge's tolerance from the curve leaves a vertex that does not cover the curve's
            // end (BZK_NO_TIGHT_OFF: four times, as with the eccentric-angle distance).
            let kt = if tight_off_on() { 2.0 } else { 4.0 };
            let mut lim = if ci < nc { (1e4 * tau).max(kt * etol) } else { 2e-3 * scale };
            // An edge off its face by e crosses the other surface up to e / sin(angle) from the
            // curve along it, where the two surfaces meet at a shallow angle (measured at the
            // curve's nearest point; at most a 20-fold widening).
            if ci < nc && shallow_on() && d > lim {
                let q = curves[ci].at(t);
                let h = 1e-6 * scale.max(1.0);
                let gr = |s: &Surface| -> Option<P3> {
                    let mut g = [0.0; 3];
                    for k in 0..3 {
                        let (mut x, mut y) = (q, q);
                        x[k] += h;
                        y[k] -= h;
                        g[k] = (implicit(s, x)? - implicit(s, y)?) / (2.0 * h);
                    }
                    Some(g)
                };
                if let (Some(ga), Some(gb)) = (gr(sa), gr(sb)) {
                    let sn = len(cross(ga, gb)) / (len(ga) * len(gb)).max(1e-300);
                    if crate::budget::debug_on() { eprintln!("off angle: sin {sn:e} scale {scale:e} p off sa {:?} sb {:?}", implicit(sa, p), implicit(sb, p)); }
                    if sn.is_finite() && sn > 0.0 {
                        lim = lim.max((4.0 * etol / sn.max(0.05)).min(1e-3 * scale));
                    }
                }
            }
            if crate::budget::env_on!("BZK_DEBUG_OFF") && d > 1e4 * tau {
                eprintln!("accepted off: d {d:.3e} etol {etol:.1e} lim {lim:.1e} curve {ci}/{nc} p {:?} side {} edge {}", p, evs[k].side, evs[k].edge);
            }
            if d > lim {
                if crate::budget::debug_on() { eprintln!("off: d {d:.3e} etol {etol:.1e} lim {lim:.1e} curve {ci}/{nc} p {:?} side {} edge {} sa {:?} sb {:?} branches {:?}", p, evs[k].side, evs[k].edge, sa, sb, general.iter().map(|c| (c.closed, c.pts.first().map(|x| x.0), c.pts.last().map(|x| x.0), c.pts.len())).collect::<Vec<_>>()); }
                return dbg("a crossing off the intersection curves");
            }
            if ci < nc && d > 1e4 * tau && second < 4.0 * d {
                return dbg("a crossing off its curve between two curves");
            }
            if ci >= nc && second < 4.0 * d.max(1e-4 * scale) {
                return dbg("a crossing between two close branches");
            }
            on[ci].push((t, k));
        }
        let (da, db) = (doms[0][fa].as_ref().unwrap(), doms[1][fb].as_ref().unwrap());
        // Clearly outside one face decides, however near the other's boundary.
        let inside_both = |p: P3| -> Option<bool> {
            let x = da.classify(sa, p, margin).map(|r| r.0);
            if x == Some(false) {
                return Some(false);
            }
            let y = db.classify(sb, p, margin).map(|r| r.0);
            match (x, y) {
                (_, Some(false)) => Some(false),
                (Some(true), Some(true)) => Some(true),
                _ => None,
            }
        };
        // Whether a piece between consecutive crossings lies inside both faces: the whole piece
        // is on one side, so where its middle is too near a boundary to decide, other points of
        // it decide (all those decided must agree).
        let piece_in = |f: &dyn Fn(f64) -> Option<P3>, t0: f64, t1: f64| -> Option<bool> {
            if let Some(x) = inside_both(f(0.5 * (t0 + t1))?) {
                return Some(x);
            }
            let mut res: Option<bool> = None;
            for k in [0.25, 0.75, 0.125, 0.375, 0.625, 0.875] {
                if let Some(x) = inside_both(f(t0 + (t1 - t0) * k)?) {
                    if res.is_some_and(|r| r != x) {
                        return None;
                    }
                    res = Some(x);
                }
            }
            if res.is_none() && tight_cls() {
                // Too near the boundaries for the size's margin: the faces' own accuracy.
                let tb = |p: P3| -> Option<bool> {
                    let x = da.classify_tight(sa, p, scale).map(|r| r.0);
                    if x == Some(false) {
                        return Some(false);
                    }
                    let y = db.classify_tight(sb, p, scale).map(|r| r.0);
                    match (x, y) {
                        (_, Some(false)) => Some(false),
                        (Some(true), Some(true)) => Some(true),
                        _ => None,
                    }
                };
                for k in [0.5, 0.25, 0.75, 0.125, 0.375, 0.625, 0.875] {
                    if let Some(x) = tb(f(t0 + (t1 - t0) * k)?) {
                        if res.is_some_and(|r| r != x) {
                            return None;
                        }
                        res = Some(x);
                    }
                }
            }
            if res.is_none() && crate::budget::debug_on() {
                let p = f(0.5 * (t0 + t1))?;
                eprintln!("piece undecided: faces {fa}/{fb} t {t0}..{t1} mid {p:?} ends {:?} {:?} cls {:?} {:?} margin {margin:e}", f(t0), f(t1), da.classify(sa, p, margin).map(|r| r.0), db.classify(sb, p, margin).map(|r| r.0));
            }
            res
        };
        // Parameters at t0 on both faces, continued from the midpoint tm (inside both, so in
        // the ranges of their boundaries).
        let walk = |c: &Curve, t0: f64, tm: f64| -> Option<(P2, P2)> {
            let pm = c.at(tm);
            let (mut ha, mut hb) = (da.classify(sa, pm, 0.0)?.1, db.classify(sb, pm, 0.0)?.1);
            for j in 1..=16 {
                let p = c.at(tm + (t0 - tm) * j as f64 / 16.0);
                ha = sa.invert(p, Some(ha));
                hb = sb.invert(p, Some(hb));
            }
            Some((ha, hb))
        };
        for (gi, c) in general.iter().enumerate() {
            let list = &mut on[nc + gi];
            list.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
            let m = c.pts.len();
            let span = if c.closed { m as f64 } else { (m - 1) as f64 };
            for w in list.windows(2) {
                if (w[1].0 - w[0].0).abs() < 1e-9 {
                    if crate::budget::debug_on() {
                        let (x, y) = (&evs[w[0].1], &evs[w[1].1]);
                        eprintln!("two at one: pair {fa}/{fb} t {} {}: side {} edge {} p {:?} / side {} edge {} p {:?}", w[0].0, w[1].0, x.side, x.edge, x.p, y.side, y.edge, y.p);
                    }
                    return dbg("two crossings at one point");
                }
            }
            // A point of the branch at parameter s, snapped onto both surfaces.
            let at = |s: f64| -> Option<(P3, P2, P2)> {
                let s = if c.closed { s.rem_euclid(span) } else { s.clamp(0.0, span) };
                let i = (s.floor() as usize).min(if c.closed { m - 1 } else { m.saturating_sub(2) });
                let f = s - i as f64;
                let (x, y) = (c.pts[i], c.pts[(i + 1) % m]);
                let g = add(x.0, mul(sub(y.0, x.0), f));
                let mut dir = sub(y.0, x.0);
                // A closed branch whose last sample repeats its first: the segment between them
                // has no length, and the snap needs a direction (else it may land anywhere on
                // the curve). The neighbours' chord instead.
                if zero_seg_on() && len(dir) <= 1e-12 * scale.max(1.0) && m >= 3 {
                    let (pi, ni) = if c.closed { ((i + m - 1) % m, (i + 2) % m) } else { (i.saturating_sub(1), (i + 2).min(m - 1)) };
                    dir = sub(c.pts[ni].0, c.pts[pi].0);
                }
                // Across a closed branch's closing segment the parameters can jump by whole
                // turns (the last sample one turn on from the first): unwrapped toward x.
                // A direction that is an angle: any jump of more than half a turn is one (the
                // step between samples need not be small). A length keeps its value.
                let unturn = |s: &Surface, d: usize, a: f64, b: f64| -> f64 {
                    let own = if turn_seg_on() { if d == 0 { s.uperiod() } else { s.vperiod() } } else { None };
                    let p = own.unwrap_or(TAU);
                    let k = ((b - a) / p).round();
                    if zero_seg_on() && k != 0.0 && (own.is_some() || (b - a - k * p).abs() < 1e-3) { b - k * p } else { b }
                };
                let lerp = |s: &Surface, a: P2, b: P2| {
                    let b = [unturn(s, 0, a[0], b[0]), unturn(s, 1, a[1], b[1])];
                    [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f]
                };
                let (ua, ub, p) = crate::gbool::surf_surf(sa, sb, lerp(sa, x.1, y.1), lerp(sb, x.2, y.2), g, if len(dir) > 0.0 { unit(dir) } else { dir }, scale)?;
                Some((p, ua, ub))
            };
            let n = list.len();
            // Exact samples from s0 to s1 (events at the ends, when given).
            let samples = |s0: f64, s1: f64, e0: Option<usize>, e1: Option<usize>| -> Option<Vec<crate::gbool::XS>> {
                let mut v: Vec<(P3, P2, P2)> = Vec::new();
                let first = s0.floor() as i64 + 1;
                let last = s1.ceil() as i64 - 1;
                let ev = |k: usize, hint: (P2, P2)| (evs[k].p, sa.invert(evs[k].p, Some(hint.0)), sb.invert(evs[k].p, Some(hint.1)));
                let h0 = at(s0)?;
                v.push(match e0 { Some(k) => ev(k, (h0.1, h0.2)), None => h0 });
                for j in first..=last {
                    let x = c.pts[(j.rem_euclid(m as i64)) as usize];
                    let hint = (v.last().unwrap().1, v.last().unwrap().2);
                    v.push((x.0, sa.invert(x.0, Some(hint.0)), sb.invert(x.0, Some(hint.1))));
                }
                let h1 = at(s1)?;
                let hint = (v.last().unwrap().1, v.last().unwrap().2);
                v.push(match e1 { Some(k) => ev(k, hint), None => (h1.0, sa.invert(h1.0, Some(hint.0)), sb.invert(h1.0, Some(hint.1))) });
                v.dedup_by(|x, y| dist(x.0, y.0) < 1e-9 * scale);
                // A sample right next to an end (an end crossing taken from an input edge can
                // lie off the exact curve by the edge's tolerance, beside the sample before it):
                // dropped, else the end piece is degenerate.
                if near_end_on() {
                    while v.len() > 2 && dist(v[0].0, v[1].0) < 0.25 * dist(v[1].0, v[2].0) {
                        v.remove(1);
                    }
                    while v.len() > 2 {
                        let k = v.len();
                        if dist(v[k - 1].0, v[k - 2].0) < 0.25 * dist(v[k - 2].0, v[k - 3].0) {
                            v.remove(k - 2);
                        } else {
                            break;
                        }
                    }
                }
                if v.len() < 2 {
                    return None;
                }
                // Whole turns so the middle sample's parameters are those of the faces' ranges.
                let mid = v[v.len() / 2];
                let (ca, cb) = (da.classify(sa, mid.0, 0.0)?.1, db.classify(sb, mid.0, 0.0)?.1);
                let turns = |x: f64, y: f64, per: Option<f64>| per.map_or(0.0, |w| w * ((y - x) / w).round());
                let (ka, kb) = (turns(mid.1[0], ca[0], da.period), turns(mid.2[0], cb[0], db.period));
                for x in &mut v {
                    x.1[0] += ka;
                    x.2[0] += kb;
                }
                let mut out = Vec::with_capacity(v.len());
                for k in 0..v.len() {
                    let (p, ua, ub) = v[k];
                    let along = sub(v[(k + 1).min(v.len() - 1)].0, v[k.saturating_sub(1)].0);
                    let t = crate::gbool::xtangent(sa, sb, ua, ub)?;
                    out.push(crate::gbool::XS { p, ua, ub, d: if dot(t, along) < 0.0 { mul(t, -1.0) } else { t } });
                }
                Some(out)
            };
            if n == 0 {
                let ins = inside_both(at(0.5 * span)?.0).or_else(|| dbg("a branch near a face boundary"))?;
                if ins {
                    if !c.closed {
                        return dbg("an open branch inside both faces without crossings");
                    }
                    // The whole loop must be inside both faces.
                    for k in 0..8 {
                        if !inside_both(at(span * k as f64 / 8.0)?.0).or_else(|| dbg("a branch near a face boundary"))? {
                            return dbg("a closed branch leaves a face without a crossing");
                        }
                    }
                    let xs = samples(0.0, span, None, None)?;
                    let hint = (xs[0].ua, xs[0].ub);
                    arcs.push(XArc { fa, fb, curve: Curve::Line { p: [0.0; 3], d: [1.0, 0.0, 0.0] }, t0: 0.0, t1: 0.0, ends: None, samples: Some(xs), hint });
                }
                continue;
            }
            let mut used = vec![0u8; n];
            let mi = if c.closed { n } else { n - 1 };
            for i in 0..mi {
                let (t0, k0) = list[i];
                let (mut t1, k1) = list[(i + 1) % n];
                if c.closed && i + 1 == n {
                    t1 += span;
                }
                let ins = piece_in(&|t| at(t).map(|x| x.0), t0, t1).or_else(|| dbg("an intersection piece near a face boundary"))?;
                if ins {
                    used[i] += 1;
                    used[(i + 1) % n] += 1;
                    let xs = samples(t0, t1, Some(k0), Some(k1)).or_else(|| dbg("a piece too short to sample"))?;
                    let hint = (xs[0].ua, xs[0].ub);
                    arcs.push(XArc { fa, fb, curve: Curve::Line { p: [0.0; 3], d: [1.0, 0.0, 0.0] }, t0: 0.0, t1: 0.0, ends: Some((k0, k1)), samples: Some(xs), hint });
                }
            }
            let want = |k: usize| {
                let e = &evs[k];
                if e.side == 2 {
                    // A crossing of two curves: both pieces of each curve end there.
                    return 2u8;
                }
                if e.side == 3 {
                    return 1u8;
                }
                let f = if e.side == 0 { fa } else { fb };
                solids[e.side as usize].faces[f].wires.iter().flatten().filter(|x| x.0 == e.edge).count() as u8
            };
            if !c.closed {
                // Before the first and after the last crossing the branch is outside a face.
                // A branch cut where it leaves a face ends at that face's boundary: there the
                // crossing is the end itself.
                for (sm, se, k) in [(0.5 * list[0].0, 0.0, list[0].1), (0.5 * (list[n - 1].0 + span), span, list[n - 1].1)] {
                    if dist(at(se)?.0, evs[k].p) < 1e-4 * scale {
                        continue;
                    }
                    // Traced on past a spline surface's border: outside the face, also where the
                    // surface continued lies over the face itself (the next turn of a thread).
                    let past = |s: u8, f: usize, sf: &Surface, uv: P2| {
                        matches!(sf, Surface::Nurbs(_)) && uvboxes.borrow().get(&(s, f)).and_then(|c| c.as_ref()).is_some_and(|(b, _)| {
                            let w = [1e-3 * (b[2] - b[0]), 1e-3 * (b[3] - b[1])];
                            (0..2).any(|d| [sf.uperiod(), sf.vperiod()][d].is_none() && (uv[d] < b[d] - w[d] || uv[d] > b[d + 2] + w[d]))
                        })
                    };
                    let e = at(se)?;
                    if past(0, fa, sa, e.1) || past(1, fb, sb, e.2) {
                        continue;
                    }
                    let (ta, tb) = if se < sm { (se, 2.0 * sm - se) } else { (2.0 * sm - se, se) };
                    // Undecided (the branch runs on beside the boundary): outside where the piece
                    // on the crossing's other side is the one inside.
                    let ends = |i: usize| evs[list[i].1].side < 2 && want(list[i].1) == 1 && used[i] == 1 && !crate::budget::env_on!("BZK_NO_END_BY_PAIR");
                    let known = if se < sm { ends(0) } else { ends(n - 1) };
                    if piece_in(&|t| at(t).map(|x| x.0), ta, tb).or(if known { Some(false) } else { None }).or_else(|| dbg("a branch end near a face boundary"))? {
                        if crate::budget::debug_on() {
                            let q = at(se)?.0;
                            for (s, f) in [(0usize, fa), (1, fb)] {
                                for &(e, _) in solids[s].faces[f].wires.iter().flatten() {
                                    let ed = &solids[s].edges[e];
                                    if let Some(c) = &ed.curve {
                                        let (d, t) = (0..=4000).map(|k| ed.t0 + (ed.t1 - ed.t0) * k as f64 / 4000.0).map(|t| (dist(c.at(t), q), t)).fold((f64::INFINITY, 0.0), |a, b| if b.0 < a.0 { b } else { a });
                                        eprintln!("  end to side {s} face {f} edge {e}: {d:e} at t {t} of {}..{} tol {:e} {:?}", ed.t0, ed.t1, ed.tol, std::mem::discriminant(c));
                                    }
                                }
                            }
                            eprintln!("  end params {:?} asked {ta}..{tb} crossings {:?}", at(se).map(|x| (x.1, x.2)), list.iter().map(|&(t, k)| (t, evs[k].side, evs[k].edge, evs[k].p, at(t).map(|x| (x.1, x.2)))).collect::<Vec<_>>());
                            for k in 0..=8 { let t = ta + (tb - ta) * k as f64 / 8.0; let Some(x) = at(t) else { continue }; eprintln!("   at {t}: {:?} {:?} inside {:?}", x.1, x.2, inside_both(x.0)); }
                            eprintln!("  all crossings {:?}", evs.iter().map(|e| (e.side, e.edge, e.p)).collect::<Vec<_>>());
                            eprintln!("open end: pair {fa}/{fb} {sa:?} {sb:?} end {:?} first crossing {:?} span {span}", at(se)?.0, evs[k].p);
                        }
                        return dbg("an open branch ends inside both faces");
                    }
                }
            }
            if (0..n).any(|i| if evs[list[i].1].side == 3 { used[i] > 1 } else if grazed.contains(&list[i].1) { used[i] == 1 } else { used[i] != want(list[i].1) }) {
                if crate::budget::debug_on() {
                    eprintln!("unpaired surfaces: {sa:?} {sb:?}; comp uv a {:?} b {:?}", c.pts.iter().map(|x| x.1).collect::<Vec<_>>(), c.pts.iter().map(|x| x.2).collect::<Vec<_>>());
                    if crate::budget::env_on!("BZK_DEBUG_POLY") {
                        eprintln!("poly a: {:?}\npoly b: {:?}", da.polys, db.polys);
                        for (sd, f) in [(0usize, fa), (1, fb)] {
                            for &(e, fw) in solids[sd].faces[f].wires.iter().flatten() {
                                let ed = &solids[sd].edges[e];
                                eprintln!("bounds: side {sd} face {f} edge {e} {fw} {:?} -> {:?} mid {:?} tol {:e} {:?}", solids[sd].verts[ed.v0].p, solids[sd].verts[ed.v1].p, ed.curve.as_ref().map(|c| c.at(0.5 * (ed.t0 + ed.t1))), ed.tol, ed.curve.as_ref().map(std::mem::discriminant));
                            }
                        }
                    }
                    for (nm, dm) in [("a", da), ("b", db)] {
                        eprintln!("unpaired dom {nm}: {:?}", dm.polys.iter().map(|q| (q.len(), q.iter().fold([f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY], |b, x| [b[0].min(x[0]), b[1].min(x[1]), b[2].max(x[0]), b[3].max(x[1])]))).collect::<Vec<_>>());
                    }
                    eprintln!("unpaired: pair {fa}/{fb} closed {} span {span}: {:?}", c.closed, (0..n).map(|i| (list[i].0, evs[list[i].1].side, evs[list[i].1].edge, used[i], want(list[i].1), evs[list[i].1].p)).collect::<Vec<_>>());
                    let ch = |d: &FDom, s: &Surface, t: f64| match at(t).and_then(|x| d.classify(s, x.0, margin)) { Some((true, _)) => 'x', Some(_) => '.', None => '?' };
                    for (nm, d, s) in [("a", da, sa), ("b", db, sb)] {
                        eprintln!("  along {nm}: {}", (0..=120).map(|k| ch(d, s, span * k as f64 / 120.0)).collect::<String>());
                    }
                    for (k, e) in evs.iter().enumerate() {
                        eprintln!("  crossing {k}: side {} edge {} at {:?}, on the branch {}", e.side, e.edge, e.p, list.iter().any(|x| x.1 == k));
                    }
                    for i in 0..mi {
                        let (t0, _) = list[i];
                        let t1 = if c.closed && i + 1 == n { list[0].0 + span } else { list[(i + 1) % n].0 };
                        let pm = at(0.5 * (t0 + t1)).map(|x| x.0);
                        eprintln!("  piece {i} uv: {:?} {:?}", pm.and_then(|p| da.classify(sa, p, margin)), pm.and_then(|p| db.classify(sb, p, margin)));
                        eprintln!("  piece {i}: {t0}..{t1} mid {pm:?} cls {:?} {:?} tight {:?} {:?}", pm.and_then(|p| da.classify(sa, p, margin).map(|r| r.0)), pm.and_then(|p| db.classify(sb, p, margin).map(|r| r.0)), pm.and_then(|p| da.classify_tight(sa, p, scale).map(|r| r.0)), pm.and_then(|p| db.classify_tight(sb, p, scale).map(|r| r.0)));
                    }
                }
                return dbg("crossings do not pair along a general branch");
            }
        }
        // Analytic curves of this pair that cross each other inside both faces: a free vertex
        // there (side 2, no edge) on both curves.
        if crossing_on() && nc >= 2 {
            let mut found: Vec<P3> = Vec::new();
            for i in 0..nc {
                for j in i + 1..nc {
                    let (c1, c2) = (&curves[i], &curves[j]);
                    if matches!(c1, Curve::Line { .. }) || matches!(c2, Curve::Line { .. }) {
                        continue;
                    }
                    let d2 = |t: f64| -> f64 {
                        let p = c1.at(t);
                        curve_param(c2, p).map_or(f64::INFINITY, |s| dist(c2.at(s), p))
                    };
                    let n = 256;
                    let ts: Vec<f64> = (0..n).map(|k| TAU * k as f64 / n as f64).collect();
                    let ds: Vec<f64> = ts.iter().map(|&t| d2(t)).collect();
                    for k in 0..n {
                        let (dl, dm, dr) = (ds[(k + n - 1) % n], ds[k], ds[(k + 1) % n]);
                        if !(dm <= dl && dm <= dr) || dm > 1e-2 * scale {
                            continue;
                        }
                        // Golden section for the minimum of the distance (V-shaped at a crossing).
                        let g = 0.5 * (5f64.sqrt() - 1.0);
                        let (mut x0, mut x1) = (ts[k] - TAU / n as f64, ts[k] + TAU / n as f64);
                        let mut xa = x1 - g * (x1 - x0);
                        let mut xb = x0 + g * (x1 - x0);
                        let (mut fa_, mut fb_) = (d2(xa), d2(xb));
                        for _ in 0..120 {
                            if fa_ <= fb_ {
                                x1 = xb;
                                xb = xa;
                                fb_ = fa_;
                                xa = x1 - g * (x1 - x0);
                                fa_ = d2(xa);
                            } else {
                                x0 = xa;
                                xa = xb;
                                fa_ = fb_;
                                xb = x0 + g * (x1 - x0);
                                fb_ = d2(xb);
                            }
                            if x1 - x0 < 1e-15 * (1.0 + x0.abs()) {
                                break;
                            }
                        }
                        let t1 = 0.5 * (x0 + x1);
                        let dmin = d2(t1);
                        if dmin > 1e2 * tau {
                            if dmin < 1e5 * tau {
                                return dbg("section curves nearly cross");
                            }
                            continue;
                        }
                        let p1 = c1.at(t1);
                        let t2 = curve_param(c2, p1)?;
                        let p = mul(add(p1, c2.at(t2)), 0.5);
                        if found.iter().any(|q| dist(*q, p) < 1e4 * tau) {
                            continue;
                        }
                        found.push(p);
                        match inside_both(p) {
                            Some(false) => continue,
                            None => return dbg("a crossing of section curves near a face boundary"),
                            Some(true) => {}
                        }
                        if crate::budget::debug_on() {
                            eprintln!("free crossing: pair {fa}/{fb} curves {i} {j} at {p:?} t {t1} {t2}");
                        }
                        let uv = sb.invert(p, None);
                        evs.push(XEv { p, side: 2, edge: usize::MAX, t: 0.0, face: fb, uv });
                        let k = evs.len() - 1;
                        on[i].push((t1.rem_euclid(TAU), k));
                        on[j].push((t2.rem_euclid(TAU), k));
                    }
                }
            }
        }
        for (ci, c) in curves.iter().enumerate() {
            let list = &mut on[ci];
            if crate::budget::debug_on() && list.iter().any(|x| !x.0.is_finite()) {
                eprintln!("no number: pair {fa}/{fb} {c:?} of {sa:?} {sb:?}: {list:?}");
            }
            list.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
            let closed = !matches!(c, Curve::Line { .. });
            // On a closed curve the last is next to the first, a turn on.
            let round = if closed && list.len() > 1 { Some([list[list.len() - 1], (list[0].0 + TAU, list[0].1)]) } else { None };
            for w in list.windows(2).chain(round.as_ref().map(|r| &r[..])) {
                // Apart by less than 1e4 tau along the curve (the parameter of a circle or
                // ellipse is an angle: scaled by the curve's speed there).
                // Two exact crossings (analytic edges and surfaces) stay apart ten times closer.
                let exact = |k: usize| {
                    let e = &evs[k];
                    e.side < 2 && solids[e.side as usize].edges[e.edge].tol <= 10.0 * tau && matches!(solids[e.side as usize].edges[e.edge].curve, Some(Curve::Line { .. } | Curve::Circle { .. } | Curve::Ellipse { .. }))
                };
                let lim = if tight_touch_on() && exact(w[0].1) && exact(w[1].1) { 1e3 * tau } else { 1e4 * tau };
                let near = if two_at_len() {
                    (w[1].0 - w[0].0).abs() * len(c.d1(0.5 * (w[0].0 + w[1].0)).1) < lim
                } else {
                    (w[1].0 - w[0].0).abs() < 1e4 * tau
                };
                if near {
                    if crate::budget::debug_on() {
                        let (x, y) = (&evs[w[0].1], &evs[w[1].1]);
                        eprintln!("two at one (curve): pair {fa}/{fb} {c:?} t {} {}: side {} edge {} p {:?} / side {} edge {} p {:?}", w[0].0, w[1].0, x.side, x.edge, x.p, y.side, y.edge, y.p);
                    }
                    return dbg("two crossings at one point");
                }
            }
            let n = list.len();
            if n == 0 {
                if closed {
                    let ins = inside_both(c.at(0.0)).or_else(|| {
                        if crate::budget::debug_on() {
                            eprintln!("pair {fa} {fb} closed curve {c:?}: a {:?} b {:?}", da.classify(sa, c.at(0.0), margin), db.classify(sb, c.at(0.0), margin));
                        }
                        dbg("a closed curve near a face boundary")
                    })?;
                    if ins {
                        // Check a few more points: the whole loop must be inside both faces.
                        for k in 1..8 {
                            if !inside_both(c.at(k as f64 * TAU / 8.0)).or_else(|| dbg("a closed curve near a face boundary"))? {
                                return dbg("a closed curve leaves a face without a crossing");
                            }
                        }
                        arcs.push(XArc { fa, fb, curve: c.clone(), t0: 0.0, t1: TAU, ends: None, samples: None, hint: walk(c, 0.0, 0.5)? });
                    }
                }
                continue;
            }
            // A crossing of an edge bounds one piece; of a seam (an edge twice in its face, the
            // face on both sides) two.
            let want = |k: usize| {
                let e = &evs[k];
                if e.side == 2 {
                    // A crossing of two curves: both pieces of each curve end there.
                    return 2u8;
                }
                if e.side == 3 {
                    return 1u8;
                }
                let f = if e.side == 0 { fa } else { fb };
                solids[e.side as usize].faces[f].wires.iter().flatten().filter(|x| x.0 == e.edge).count() as u8
            };
            let m = if closed { n } else { n - 1 };
            let mut known: Vec<Option<bool>> = (0..m)
                .map(|i| {
                    let t1 = if i + 1 == n { list[0].0 + TAU } else { list[i + 1].0 };
                    // Along a notch's own edge: on the notched face's boundary, no curve.
                    let m = c.at(0.5 * (list[i].0 + t1));
                    if notches.iter().flat_map(|n| &n.own).any(|r| seg_seg(r.0, r.1, m, m) < 1e3 * tau) {
                        return Some(false);
                    }
                    piece_in(&|t| Some(c.at(t)), list[i].0, t1)
                })
                .collect();
            // A piece too short to tell (a few times the tolerance long, or beside a boundary):
            // a crossing of one edge has the curve inside both faces on exactly one side, and an
            // open curve is outside beyond its first and last crossing.
            if alternate_on() && known.iter().any(|x| x.is_none()) {
                let one = |i: usize| { let k = list[i].1; evs[k].side < 2 && want(k) == 1 && !grazed.contains(&k) };
                for _ in 0..m {
                    for i in 0..m {
                        if known[i].is_some() {
                            continue;
                        }
                        let j = (i + 1) % n;
                        let before = if i > 0 { known[i - 1] } else if closed { known[m - 1] } else { Some(false) };
                        let after = if j < m && (j > 0 || closed) { known[j] } else { Some(false) };
                        known[i] = match (before, after) {
                            (Some(x), _) if one(i) => Some(!x),
                            (_, Some(x)) if one(j) => Some(!x),
                            _ => None,
                        };
                    }
                }
            }
            let mut used = vec![0u8; n];
            for i in 0..m {
                let (t0, k0) = list[i];
                let (mut t1, k1) = list[(i + 1) % n];
                if closed && i + 1 == n {
                    t1 += TAU;
                }
                let tm = 0.5 * (t0 + t1);
                let ins = known[i].or_else(|| dbg("an intersection piece near a face boundary"))?;
                if ins {
                    used[i] += 1;
                    used[(i + 1) % n] += 1;
                    let hint = walk(c, t0, tm)?;
                    let (g0, g1) = (dist(evs[k0].p, c.at(t0)), dist(evs[k1].p, c.at(t1)));
                    // The input's edges can lie off a face's surface within their tolerance: the
                    // curve then misses the crossing. Exact samples ending at the crossings, so
                    // the arc meets its vertices.
                    let samples = if g0.max(g1) > 1e2 * tau { Some(arc_samples(c, t0, t1, evs[k0].p, evs[k1].p, sa, sb, hint, scale)?) } else { None };
                    arcs.push(XArc { fa, fb, curve: c.clone(), t0, t1, ends: Some((k0, k1)), samples, hint });
                }
            }
            if (0..n).any(|i| if evs[list[i].1].side == 3 { used[i] > 1 } else if grazed.contains(&list[i].1) { used[i] == 1 } else { used[i] != want(list[i].1) }) {
                if crate::budget::debug_on() {
                    eprintln!("pair {fa} {fb} ({:?} / {:?}) curve {c:?}", std::mem::discriminant(sa), std::mem::discriminant(sb));
                    for (i, &(t, k)) in list.iter().enumerate() {
                        let e = &evs[k];
                        eprintln!("  t {t} event side {} edge {} face {} at {:?} used {}", e.side, e.edge, e.face, e.p, used[i]);
                    }
                }
                return dbg("crossings do not pair along an intersection curve");
            }
        }
    }
    if crate::budget::env_on!("BZK_TIME") {
        eprintln!("section: {} pairs, {} edge root searches, {} events, {} arcs", pairs.len(), ROOTS.load(std::sync::atomic::Ordering::Relaxed), evs.len(), arcs.len());
    }
    if crate::budget::env_on!("BZK_DEBUG_X") {
        for (i, x) in arcs.iter().enumerate() {
            let (sa, sb) = (&a.faces[x.fa].surf, &b.faces[x.fb].surf);
            let mut m = (0.0f64, 0.0f64);
            if x.samples.is_none() {
                for j in 0..=16 {
                    let p = x.curve.at(x.t0 + (x.t1 - x.t0) * j as f64 / 16.0);
                    let (qa, qb) = ({ let w = sa.invert(p, None); sa.at(w[0], w[1]) }, { let w = sb.invert(p, None); sb.at(w[0], w[1]) });
                    m.0 = m.0.max(dist(p, qa));
                    m.1 = m.1.max(dist(p, qb));
                }
            }
            let e = x.ends.map(|(k0, k1)| (dist(evs[k0].p, x.curve.at(x.t0)), dist(evs[k1].p, x.curve.at(x.t1))));
            eprintln!("xarc {i} fa {} fb {} {:?} t {:.6}..{:.6} off {:.2e} {:.2e} ends {:?}", x.fa, x.fb, std::mem::discriminant(&x.curve), x.t0, x.t1, m.0, m.1, e);
        }
    }
    if let Some(cp) = copl.as_mut() {
        // An edge in contact is crossed by a face of the other solid only where it runs clear of the
        // other's part of the plane: that piece is cut there.
        let mut cut = vec![false; evs.len()];
        if !crate::budget::env_on!("BZK_NO_CUT_CONTACT") {
            for k in 0..evs.len() {
                let (s, e, t, p) = (evs[k].side as usize, evs[k].edge, evs[k].t, evs[k].p);
                if s >= 2 || !cp.contact[s][e] {
                    continue;
                }
                let Some(c) = &solids[s].edges[e].curve else { continue };
                let room = 1e4 * tau;
                let Some(j) = cp.pieces[s][e].iter().position(|q| q.inface.is_none() && q.along.is_none() && t > q.t0 && t < q.t1 && dist(c.at(q.t0), p) > room && dist(c.at(q.t1), p) > room) else { continue };
                cp.cv.push(CVert { p, v: [None, None], on: vec![(s, e, t)], ev: None });
                xev.push(Some(k));
                let mut rest = cp.pieces[s][e][j].clone();
                (rest.t0, rest.x0) = (t, Some(cp.cv.len() - 1));
                let q = &mut cp.pieces[s][e][j];
                (q.t1, q.x1) = (t, Some(cp.cv.len() - 1));
                cp.pieces[s][e].insert(j + 1, rest);
                for q in cp.pieces[1 - s].iter_mut().flatten() {
                    if let Some((oe, oj)) = &mut q.along {
                        if *oe == e && *oj > j {
                            *oj += 1;
                        }
                    }
                }
                cut[k] = true;
            }
        }
        if let Some((_, x)) = evs.iter().enumerate().find(|(k, x)| x.side < 2 && !cut[*k] && cp.contact[x.side as usize][x.edge]) {
            if crate::budget::debug_on() {
                eprintln!("crossed in contact: side {} edge {} by face {} at {:?}, planes {:?}, pieces {:?}", x.side, x.edge, x.face, x.p, cp.edge_pl[x.side as usize][x.edge].iter().map(|&k| (k, cp.planes[k])).collect::<Vec<_>>(), cp.pieces[x.side as usize][x.edge]);
            }
            return dbg("a crossing on an edge in contact");
        }
        for (x, k) in cp.cv.iter_mut().zip(xev.iter()) {
            x.ev = *k;
        }
    }
    if let Some(cp) = copl {
        COPL.with(|c| *c.borrow_mut() = Some(cp));
    }
    Some((evs, arcs))
}

// ------------------------------------------------------------------ general curves by rulings

/// A branch of an intersection curve with no closed form, as exact samples in order: point,
/// parameters on the pair's first surface (a) and on its second (b). Closed if it returns to its
/// start (the last sample is not repeated).
pub(crate) struct Comp {
    pub pts: Vec<(P3, P2, P2)>,
    pub closed: bool,
}

fn torus_v_fix() -> bool {
    static C: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *C.get_or_init(|| std::env::var_os("BZK_NO_TORUS_V").is_none())
}

/// The cylinder or cone with its frame moved by v0 along its parameter v (same points; new
/// v = old v - v0).
fn shift_v(s: &Surface, v0: f64) -> Option<Surface> {
    match s {
        Surface::Cyl(a, r) => Some(Surface::Cyl(Ax { o: add(a.o, mul(a.z, v0)), ..*a }, *r)),
        Surface::Cone(a, r, al) => Some(Surface::Cone(Ax { o: add(a.o, mul(a.z, v0 * al.cos())), ..*a }, r + v0 * al.sin(), *al)),
        _ => None,
    }
}

fn recenter_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_RECENTER").is_none())
}

/// Off by default: with it, 4106 cut-shifted goes exact and gives a face whose boundary crosses
/// itself 1.1e-4 from a vertex of imprecise input edges, as 256 or 128 uniform samples do; 512
/// uniform samples happen to refuse there. The breakpoints are right; the result check is not
/// strong enough yet to rely on.
fn exact_breaks_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_EXACT_BREAKS").is_some())
}

/// Roots in [s, e] of f(u) = k0 + k1 cos u + k2 sin u + k3 cos 2u + k4 sin 2u, by subdivision
/// with certified bounds: no root where |f(mid)| exceeds the slope bound times the half width;
/// one at most where |f'(mid)| exceeds the curvature bound times the half width (then by
/// bisection on a sign change). Intervals that stay undecided down to 1e-13 (a double root, a
/// tangency) give their midpoint.
pub(crate) fn trig2_roots(k: &[f64; 5], s: f64, e: f64) -> Vec<f64> {
    trig2_roots_to(k, s, e, false)
}

/// As `trig2_roots`; `quick`: each root to about 1e-12 by Newton steps kept in its bracket.
fn trig2_roots_to(k: &[f64; 5], s: f64, e: f64, quick: bool) -> Vec<f64> {
    let f = |u: f64| {
        let (sn, cs) = u.sin_cos();
        let (s2, c2) = (2.0 * sn * cs, cs * cs - sn * sn);
        k[0] + k[1] * cs + k[2] * sn + k[3] * c2 + k[4] * s2
    };
    let df = |u: f64| {
        let (sn, cs) = u.sin_cos();
        let (s2, c2) = (2.0 * sn * cs, cs * cs - sn * sn);
        -k[1] * sn + k[2] * cs - 2.0 * k[3] * s2 + 2.0 * k[4] * c2
    };
    let l1 = k[1].abs() + k[2].abs() + 2.0 * (k[3].abs() + k[4].abs());
    let l2 = k[1].abs() + k[2].abs() + 4.0 * (k[3].abs() + k[4].abs());
    let mut out = Vec::new();
    if !(e > s) || l1 == 0.0 {
        return out;
    }
    let mut stack = vec![(s, e, f(s), f(e))];
    while let Some((a, b, fa, fb)) = stack.pop() {
        if fa == 0.0 {
            out.push(a);
        }
        let m = 0.5 * (a + b);
        let h = 0.5 * (b - a);
        let fm = f(m);
        if fm.abs() > l1 * h * (1.0 + 1e-12) {
            continue;
        }
        if df(m).abs() > l2 * h * (1.0 + 1e-12) {
            // Monotone: a root only on a sign change.
            if (fa < 0.0) != (fb < 0.0) && fb != 0.0 {
                let (mut x0, mut x1, mut f0) = (a, b, fa);
                if quick {
                    let (mut x, mut fx) = (m, fm);
                    for _ in 0..100 {
                        if (fx < 0.0) == (fa < 0.0) { x0 = x } else { x1 = x }
                        let y = x - fx / df(x);
                        let y = if y > x0 && y < x1 { y } else { 0.5 * (x0 + x1) };
                        let done = (y - x).abs() < 1e-12 * (1.0 + y.abs());
                        x = y;
                        if done {
                            break;
                        }
                        fx = f(x);
                    }
                    out.push(x);
                    continue;
                }
                for _ in 0..200 {
                    let xm = 0.5 * (x0 + x1);
                    let v = f(xm);
                    if v == 0.0 {
                        x0 = xm;
                        x1 = xm;
                        break;
                    }
                    if (v < 0.0) == (f0 < 0.0) { x0 = xm; f0 = v } else { x1 = xm }
                    if x1 - x0 < 1e-15 * (1.0 + x0.abs()) {
                        break;
                    }
                }
                out.push(0.5 * (x0 + x1));
            }
            continue;
        }
        if b - a < 1e-13 * (1.0 + a.abs()) {
            out.push(m);
            continue;
        }
        stack.push((m, b, fm, fb));
        stack.push((a, m, fa, fm));
    }
    if (f(e)) == 0.0 {
        out.push(e);
    }
    out.retain(|&x| x >= s && x <= e);
    out
}

fn branch_n() -> usize {
    static N: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *N.get_or_init(|| std::env::var("BZK_BRANCH_N").ok().and_then(|x| x.parse().ok()).unwrap_or(512))
}

fn rebase_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_REBASE").is_none())
}

fn edge_side_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_EDGE_SIDE").is_none())
}

fn free_ray_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_FREE_RAY").is_none())
}

fn zero_side_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_ZERO_SIDE").is_none())
}

fn pass_through_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_PASS_THROUGH").is_none())
}

fn hull_first_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_HULL_FIRST").is_none())
}

/// A face's parameter box from its coarse boundary, widened by that boundary's error (wpad) over
/// the surface's least speed there, and the box for tracing, as wide again beyond it (a spline
/// is continued beyond its domain). An angle covering a turn runs on without end in tracing.
fn uv_box(sf: &Surface, dm: &FDom, wpad: f64, scale: f64) -> Option<([f64; 4], [f64; 4])> {
    let cb = dm.polys.iter().flatten().fold([f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY], |b, x| [b[0].min(x[0]), b[1].min(x[1]), b[2].max(x[0]), b[3].max(x[1])]);
    let (_, lo) = speed_bounds(sf, cb)?;
    let dom = sf.domain();
    let half = 0.5 * std::f64::consts::PI;
    let (mut bx, mut tx) = ([0.0; 4], [0.0; 4]);
    for k in 0..2 {
        let pad = if lo[k] > 1e-2 * scale.min(1.0) { wpad / lo[k] } else { f64::INFINITY };
        let angle = match sf {
            Surface::Plane(_) | Surface::Nurbs(_) | Surface::Extrusion(..) => false,
            Surface::Torus(..) => true,
            _ => k == 0,
        };
        if angle && !(cb[k + 2] - cb[k] + 2.0 * pad < TAU) {
            (bx[k], bx[k + 2]) = (cb[k], cb[k] + TAU);
            (tx[k], tx[k + 2]) = (f64::NEG_INFINITY, f64::INFINITY);
            continue;
        }
        (bx[k], bx[k + 2]) = (cb[k] - pad, cb[k + 2] + pad);
        (tx[k], tx[k + 2]) = (cb[k] - 2.0 * pad, cb[k + 2] + 2.0 * pad);
        let d = if k == 0 { dom.0 } else { dom.1 };
        // A closed spline or profile: past an end of its domain it runs on from the other.
        let period = if k == 0 { sf.uperiod() } else { sf.vperiod() };
        if !angle && period.is_some() && d[0].is_finite() && (bx[k] < d[0] || bx[k + 2] > d[1]) {
            (bx[k], bx[k + 2]) = (d[0], d[1]);
            (tx[k], tx[k + 2]) = (f64::NEG_INFINITY, f64::INFINITY);
            continue;
        }
        if k == 1 && matches!(sf, Surface::Sphere(..)) {
            for b in [&mut bx, &mut tx] {
                (b[1], b[3]) = (b[1].max(-half), b[3].min(half));
            }
        } else if !angle && d[0].is_finite() {
            bx[k] = bx[k].max(d[0]);
            bx[k + 2] = bx[k + 2].min(d[1]);
            // Where the surface is too slow for a width (a narrow blend), not without end: a rational
            // patch goes on beyond its domain towards a point that no curve reaches.
            if pad.is_infinite() && d[1].is_finite() && !crate::budget::env_on!("BZK_NO_TRACE_END") {
                let w = 0.25 * (d[1] - d[0]);
                (tx[k], tx[k + 2]) = (d[0] - w, d[1] + w);
            }
        }
        if !(bx[k].is_finite() && bx[k + 2].is_finite()) {
            return None;
        }
    }
    Some((bx, tx))
}

/// Crossings of an edge and a parametric face by enclosure (BZK_NO_CURVE_HITS: by the sign of
/// the distance to a foot point).
fn curve_hits_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_CURVE_HITS").is_none())
}

/// Points on a parametric face found by its enclosures, not from a grid over the whole surface
/// (BZK_NO_FOOT_COVER: always the grid).
fn foot_cover_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_FOOT_COVER").is_none())
}

fn turn_seg_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_TURN_SEG").is_none())
}

fn polish_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_POLISH").is_none())
}

fn small_r_step() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_SMALL_R").is_none())
}

fn sep_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_SEP").is_none())
}

fn two_at_len() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_TWO_AT_LEN").is_none())
}

fn touch_far() -> bool {
    static C: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *C.get_or_init(|| std::env::var_os("BZK_NO_TOUCH_FAR").is_none())
}

/// Balls covering a parametric face's surface over its parameter box (from its coarse boundary,
/// widened by that boundary's error, within the domain).
fn face_hull(sf: &Surface, dm: &FDom, cdefl: f64, scale: f64) -> Option<crate::gfree::Hull> {
    let mut cb = [f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
    for q in dm.polys.iter().flatten() {
        cb = [cb[0].min(q[0]), cb[1].min(q[1]), cb[2].max(q[0]), cb[3].max(q[1])];
    }
    let (_, lo) = param_speed_bounds(sf, cb)?;
    let dom = sf.domain();
    let mut bx = cb;
    for k in 0..2 {
        let pad = 4.0 * cdefl / lo[k].max(1e-300) + 1e-6 * (cb[k + 2] - cb[k]);
        bx[k] -= pad;
        bx[k + 2] += pad;
        let d = if k == 0 { dom.0 } else { dom.1 };
        let per = if k == 0 { sf.uperiod() } else { sf.vperiod() }.is_some();
        if !per && d[0].is_finite() {
            bx[k] = bx[k].max(d[0]);
            bx[k + 2] = bx[k + 2].min(d[1]);
        }
    }
    if bx.iter().all(|x| x.is_finite()) { crate::gfree::Hull::new(sf, bx, scale) } else { None }
}

fn round_touch_on() -> bool {
    static C: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *C.get_or_init(|| std::env::var_os("BZK_NO_ROUND_TOUCH").is_none())
}

fn free_period_on() -> bool {
    static C: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *C.get_or_init(|| std::env::var_os("BZK_NO_FREE_PERIOD").is_none())
}

fn foot_on() -> bool {
    static C: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *C.get_or_init(|| std::env::var_os("BZK_NO_FOOT").is_none())
}

fn other_rulings_on() -> bool {
    static C: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *C.get_or_init(|| std::env::var_os("BZK_NO_OTHER_RULINGS").is_none())
}

fn alternate_on() -> bool {
    static C: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *C.get_or_init(|| std::env::var_os("BZK_NO_ALTERNATE").is_none())
}

fn freeform_on() -> bool {
    static C: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    FREE_NOW.with(|x| x.get()) || *C.get_or_init(|| std::env::var_os("BZK_FREEFORM").is_some())
}

thread_local! {
    static FREE_NOW: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Runs f with freeform faces allowed in the exact section.
pub(crate) fn with_freeform<T>(f: impl FnOnce() -> T) -> T {
    let old = FREE_NOW.with(|x| x.replace(true));
    let r = f();
    FREE_NOW.with(|x| x.set(old));
    r
}

fn family_on() -> bool {
    static C: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *C.get_or_init(|| std::env::var_os("BZK_NO_FAMILY").is_none())
}

fn contour_on() -> bool {
    static C: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *C.get_or_init(|| std::env::var_os("BZK_CONTOUR").is_some())
}

/// Bound of the derivative of a homogeneous B-spline (poles hw, knots k, degree p) projected:
/// with X the weighted point and w the weight, d(X/w) = ((X' - c w') - (X/w - c) w') / w for
/// any c; X' - c w' and w' are B-splines whose poles are the hodograph's, so each is bounded by
/// its largest pole, |X/w - c| by the poles' largest distance from c (convex hull, positive
/// weights) and w from below by the smallest weight. `rows` lists the pole sequences along the
/// direction (index sets), all with the same knots.
fn hodo_bound(hw: &[[f64; 4]], rows: &[Vec<usize>], k: &[f64], p: usize) -> Option<f64> {
    if p == 0 {
        return Some(0.0);
    }
    let mut c = [0.0; 3];
    let mut wmin = f64::INFINITY;
    for h in hw {
        if !(h[3] > 0.0) {
            return None;
        }
        wmin = wmin.min(h[3]);
        for i in 0..3 {
            c[i] += h[i] / h[3] / hw.len() as f64;
        }
    }
    let rr = hw.iter().map(|h| dist([h[0] / h[3], h[1] / h[3], h[2] / h[3]], c)).fold(0.0, f64::max);
    let (mut hx, mut hwd) = (0.0f64, 0.0f64);
    for row in rows {
        for i in 0..row.len().saturating_sub(1) {
            let den = k[i + p + 1] - k[i + 1];
            if den <= 0.0 {
                continue;
            }
            let (a, b) = (hw[row[i]], hw[row[i + 1]]);
            let f = p as f64 / den;
            let d = [(b[0] - a[0]) * f, (b[1] - a[1]) * f, (b[2] - a[2]) * f, (b[3] - a[3]) * f];
            hx = hx.max(len([d[0] - c[0] * d[3], d[1] - c[1] * d[3], d[2] - c[2] * d[3]]));
            hwd = hwd.max(d[3].abs());
        }
    }
    Some((hx + rr * hwd) / wmin)
}

/// An upper bound of a curve's speed |c'| over [t0, t1].
fn curve_speed(c: &Curve, t0: f64, t1: f64) -> Option<f64> {
    let _ = (t0, t1);
    Some(match c {
        Curve::Line { d, .. } => len(*d),
        Curve::Circle { r, .. } => r.abs(),
        Curve::Ellipse { a, b, .. } => a.abs().max(b.abs()),
        Curve::Nurbs(n) => hodo_bound(&n.pw, &[(0..n.pw.len()).collect()], &n.kn.k, n.kn.deg)?,
    })
}

/// Upper bounds of |S_u| and |S_v| over bx for the parametric (non-analytic) surfaces, from
/// their poles (certified); lower bounds sampled (used only to widen a box by a length).
pub(crate) fn param_speed_bounds(s: &Surface, bx: [f64; 4]) -> Option<([f64; 2], [f64; 2])> {
    let hi = param_speed_bounds_hi(s, bx)?;
    let mut lo = [f64::INFINITY; 2];
    for i in 0..=4 {
        for j in 0..=4 {
            let (_, su, sv) = s.d1(bx[0] + (bx[2] - bx[0]) * i as f64 / 4.0, bx[1] + (bx[3] - bx[1]) * j as f64 / 4.0);
            lo[0] = lo[0].min(0.5 * len(su));
            lo[1] = lo[1].min(0.5 * len(sv));
        }
    }
    Some((hi, lo))
}

thread_local! {
    /// Speed bounds of spline surfaces over their whole domain, by address (a section's
    /// surfaces do not move while it runs; cleared at its start).
    static NURBS_HI: std::cell::RefCell<crate::fxhash::FxMap<usize, Option<[f64; 2]>>> = Default::default();
}

pub(crate) fn param_speed_bounds_hi(s: &Surface, bx: [f64; 4]) -> Option<[f64; 2]> {
    if let Surface::Nurbs(n) = s {
        let key = &**n as *const NurbsS as usize;
        if let Some(h) = NURBS_HI.with(|m| m.borrow().get(&key).copied()) {
            return h;
        }
        let h = param_speed_hi_raw(s, bx);
        NURBS_HI.with(|m| m.borrow_mut().insert(key, h));
        return h;
    }
    param_speed_hi_raw(s, bx)
}

fn param_speed_hi_raw(s: &Surface, bx: [f64; 4]) -> Option<[f64; 2]> {
    Some(match s {
        Surface::Nurbs(n) => {
            let (nu, nv) = (n.ku.n(), n.kv.n());
            if nu * nv != n.pw.len() {
                return None;
            }
            let urows: Vec<Vec<usize>> = (0..nv).map(|j| (0..nu).map(|i| i * nv + j).collect()).collect();
            let vrows: Vec<Vec<usize>> = (0..nu).map(|i| (0..nv).map(|j| i * nv + j).collect()).collect();
            [hodo_bound(&n.pw, &urows, &n.ku.k, n.ku.deg)?, hodo_bound(&n.pw, &vrows, &n.kv.k, n.kv.deg)?]
        }
        Surface::Extrusion(c, _) => [curve_speed(c, bx[0], bx[2])?, 1.0],
        Surface::Revolution(c, o, a) => {
            // |S_u| is the distance from the axis, convex along the curve: at most its largest
            // over the poles (a spline), the ends (a line) or the circle's centre plus radius.
            let off = |p: P3| {
                let q = sub(p, *o);
                len(sub(q, mul(*a, dot(q, *a))))
            };
            let r = match &**c {
                Curve::Line { .. } => off(c.at(bx[1])).max(off(c.at(bx[3]))),
                Curve::Circle { ax, r } | Curve::Ellipse { ax, a: r, .. } => off(ax.o) + r.abs(),
                Curve::Nurbs(n) => n.pw.iter().map(|h| off([h[0] / h[3], h[1] / h[3], h[2] / h[3]])).fold(0.0, f64::max),
            };
            [r, curve_speed(c, bx[1], bx[3])?]
        }
        _ => return None,
    })
}

/// Upper bounds of |S_u| and |S_v| over the parameter box bx, and lower bounds (for widening
/// a box by a length), for the analytic surfaces.
fn speed_bounds(s: &Surface, bx: [f64; 4]) -> Option<([f64; 2], [f64; 2])> {
    if implicit(s, [0.0; 3]).is_none() {
        return param_speed_bounds(s, bx);
    }
    let cosmax = |v0: f64, v1: f64| if v1 - v0 >= TAU || (v0 / TAU).floor() != (v1 / TAU).floor() || v0.rem_euclid(TAU) <= 0.0 { 1.0 } else { v0.cos().max(v1.cos()) };
    let cosmin = |v0: f64, v1: f64| {
        // Smallest cos over [v0, v1]: -1 if it holds an odd multiple of pi.
        let k = ((v0 - std::f64::consts::PI) / TAU).ceil();
        if std::f64::consts::PI + k * TAU <= v1 { -1.0 } else { v0.cos().min(v1.cos()) }
    };
    Some(match s {
        Surface::Plane(_) => ([1.0, 1.0], [1.0, 1.0]),
        Surface::Cyl(_, r) => ([*r, 1.0], [*r, 1.0]),
        Surface::Cone(_, r, al) => {
            let (a, b) = ((r + bx[1] * al.sin()).abs(), (r + bx[3] * al.sin()).abs());
            // The radius r + v sin(al) passes zero (the apex) inside the box: no lower bound.
            let lo = if (r + bx[1] * al.sin()) * (r + bx[3] * al.sin()) <= 0.0 { 0.0 } else { a.min(b) };
            ([a.max(b), 1.0], [lo, 1.0])
        }
        Surface::Sphere(_, r) => {
            let _ = cosmax;
            let (c0, c1) = (bx[1].cos(), bx[3].cos());
            let hi = if bx[1] <= 0.0 && bx[3] >= 0.0 { 1.0 } else { c0.max(c1) };
            ([r * hi.abs(), *r], [r * c0.min(c1).max(0.0), *r])
        }
        Surface::Torus(_, rr, r) => {
            let lo = rr + r * cosmin(bx[1], bx[3]);
            ([rr + r, *r], [lo.max(0.0), *r])
        }
        _ => return None,
    })
}

/// Unit gradient of the implicit function of s at p, by central differences.
fn igrad(s: &Surface, p: P3, h: f64) -> Option<P3> {
    let mut g = [0.0; 3];
    for k in 0..3 {
        let (mut a, mut b) = (p, p);
        a[k] -= h;
        b[k] += h;
        g[k] = (implicit(s, b)? - implicit(s, a)?) / (2.0 * h);
    }
    Some(g)
}

/// The intersection of the analytic surface pa (by its parameters, over the box bx) with the
/// analytic surface ob (by its implicit function, which is a distance: 1-Lipschitz), as polylines
/// of points exactly on both. Cells of a quadtree over bx are dropped where |f| at the centre
/// exceeds the largest distance the surface reaches within the cell, so no part of the curve
/// is missed; the remaining cells, about h across, each hold one simple arc (checked), whose
/// ends on cell edges are found by bisection. None where that cannot be established.
/// The intersection of the surface pa (by its parameters, over the box bx) with the analytic
/// surface ob (by its implicit function, a distance: 1-Lipschitz), as polylines of points
/// exactly on both. First on coarse cells (a tenth of the radii of curvature, 2 % of the size),
/// then, where a cell does not hold one simple arc, on cells 4 times smaller, down to the old
/// fixed grid; the arcs between their cell-edge points are then sampled more densely by
/// projection onto both surfaces. None where that cannot be established.
fn contour_ssi(pa: &Surface, ob: &Surface, bx: [f64; 4], uper: bool, vper: bool, plen: [f64; 2], tau: f64, scale: f64) -> Option<Vec<Comp>> {
    let rad = |s: &Surface| -> f64 {
        match s {
            Surface::Cyl(_, r) | Surface::Sphere(_, r) => *r,
            Surface::Torus(_, rr, r) => r.min((rr - r).abs().max(*r)),
            _ => f64::INFINITY,
        }
    };
    let hmin = (2e-3 * scale).min(0.05 * rad(pa)).min(0.05 * rad(ob));
    if !fast_contour() {
        return contour_grid(pa, ob, bx, uper, vper, plen, tau, scale, hmin).ok();
    }
    let mut h = (2e-2 * scale).min(0.1 * rad(pa)).min(0.1 * rad(ob)).max(hmin);
    loop {
        match contour_grid(pa, ob, bx, uper, vper, plen, tau, scale, h) {
            Ok(cs) => return contour_refine(pa, ob, cs, uper, vper, plen, tau, scale),
            Err(true) if h > hmin * 1.000001 => h = (0.25 * h).max(hmin),
            // Finer still along a curve that turns sharply or runs through small faces.
            Err(true) if deep_contour() && h > hmin / 63.0 => h *= 0.25,
            Err(_) => return None,
        }
    }
}

fn note(why: &str, retry: bool) -> bool {
    if crate::budget::debug_on() {
        eprintln!("contour note: {why}");
    }
    retry
}

fn deep_contour() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_DEEP_CONTOUR").is_none())
}

fn fast_contour() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_SLOW_CONTOUR").is_none())
}

/// The root of f in [a, b] (fa = f(a) and fb = f(b) of opposite signs) by regula falsi with the
/// Illinois rule; a step outside the bracket halves it. Stops when the bracket is rel times
/// |b - a| wide or |f| is at most ftol.
fn illinois(f: &dyn Fn(f64) -> f64, mut a: f64, mut b: f64, mut fa: f64, mut fb: f64, rel: f64, ftol: f64) -> f64 {
    let w0 = (b - a).abs().max(1e-300);
    let mut side = 0;
    for _ in 0..200 {
        if (b - a).abs() < rel * w0 {
            break;
        }
        let mut m = (a * fb - b * fa) / (fb - fa);
        if !(m > a.min(b) && m < a.max(b)) {
            m = 0.5 * (a + b);
        }
        let fm = f(m);
        if fm.abs() <= ftol {
            return m;
        }
        if (fm < 0.0) == (fa < 0.0) {
            a = m;
            fa = fm;
            if side == -1 {
                fb *= 0.5;
            }
            side = -1;
        } else {
            b = m;
            fb = fm;
            if side == 1 {
                fa *= 0.5;
            }
            side = 1;
        }
    }
    0.5 * (a + b)
}

/// Samples between consecutive contour points, where their chord is long or turns: the
/// midpoint in pa's parameters moved along f's gradient onto ob (Newton on f, bracketed), so
/// every sample stays exactly on both surfaces. Branches that come close to each other are
/// refused (two section edges nearly on top of each other).
fn contour_refine(pa: &Surface, ob: &Surface, cs: Vec<Comp>, uper: bool, vper: bool, plen: [f64; 2], tau: f64, scale: f64) -> Option<Vec<Comp>> {
    let _ = (uper, vper);
    let f = |q: P2| implicit(ob, pa.at(q[0], q[1])).unwrap();
    let hmax = 1e-2 * scale;
    let tangent = |q: P2, p: P3| -> Option<P3> {
        let (_, su, sv) = pa.d1(q[0], q[1]);
        let n = cross(su, sv);
        let g = igrad(ob, p, 1e-7 * scale)?;
        let t = cross(n, g);
        if len(t) == 0.0 { None } else { Some(unit(t)) }
    };
    // A point of the curve near the parameter midpoint of a and b: f's zero on the line through
    // it along f's parameter gradient, bracketed within a quarter of the parameter chord.
    let project = |qa: P2, qb: P2| -> Option<P2> {
        let m = [0.5 * (qa[0] + qb[0]), 0.5 * (qa[1] + qb[1])];
        let w = [qb[0] - qa[0], qb[1] - qa[1]];
        let mut nw = [-w[1], w[0]];
        if implicit(pa, [0.0; 3]).is_none() {
            // Parameters scaled unevenly: the direction across the chord in space (in the
            // tangent plane), as long in space as the chord, taken back to parameters.
            let (_, su, sv) = pa.d1(m[0], m[1]);
            let t = sub(pa.at(qb[0], qb[1]), pa.at(qa[0], qa[1]));
            let e = cross(cross(su, sv), t);
            let el = len(e);
            let (aa, ab, bb) = (dot(su, su), dot(su, sv), dot(sv, sv));
            let det = aa * bb - ab * ab;
            if el > 0.0 && det > 0.0 {
                let e = mul(e, len(t) / el);
                let (ea, eb) = (dot(e, su), dot(e, sv));
                nw = [(ea * bb - eb * ab) / det, (aa * eb - ab * ea) / det];
            }
        }
        let r = 0.5;
        let at = |s: f64| [m[0] + nw[0] * s, m[1] + nw[1] * s];
        let fs = |s: f64| f(at(s));
        let (f0, fl, fr) = (fs(0.0), fs(-r), fs(r));
        if f0 == 0.0 {
            return Some(m);
        }
        if let Some((a, b, fa, fb)) = if (f0 < 0.0) != (fl < 0.0) { Some((-r, 0.0, fl, f0)) } else if (f0 < 0.0) != (fr < 0.0) { Some((0.0, r, f0, fr)) } else { None } {
            let s = illinois(&fs, a, b, fa, fb, 1e-15, 1e-6 * tau);
            return Some(at(s));
        }
        // Parameters scaled very unevenly (a parametric surface): along f's parameter gradient
        // instead, as far as the chord is long in parameters.
        let wl = (w[0] * w[0] + w[1] * w[1]).sqrt();
        let (hu, hv) = (1e-6 * wl.max(1e-300), 1e-6 * wl.max(1e-300));
        let gu = (f([m[0] + hu, m[1]]) - f([m[0] - hu, m[1]])) / (2.0 * hu);
        let gv = (f([m[0], m[1] + hv]) - f([m[0], m[1] - hv])) / (2.0 * hv);
        let gl = (gu * gu + gv * gv).sqrt();
        if !(gl > 0.0) {
            return dbg("a contour midpoint without a gradient");
        }
        // The Newton step along the gradient, its bracket widened until f changes sign (at
        // most to the chord's length in parameters).
        let gd = [gu / gl, gv / gl];
        let at2 = |s: f64| [m[0] + gd[0] * s, m[1] + gd[1] * s];
        let fs2 = |s: f64| f(at2(s));
        let t0 = -f0 / gl;
        let mut k = 2.0;
        let (a, b, fa, fb) = loop {
            let t = t0 * k;
            let ft = fs2(t);
            if (ft < 0.0) != (f0 < 0.0) {
                break if t < 0.0 { (t, 0.0, ft, f0) } else { (0.0, t, f0, ft) };
            }
            k *= 2.0;
            if (t0 * k).abs() > 0.5 * wl {
                if crate::budget::debug_on() {
                    eprintln!("unbracketed: qa {qa:?} qb {qb:?} f0 {f0:e} grad {gu:e} {gv:e}");
                }
                return dbg("a contour midpoint not bracketed");
            }
        };
        let s = illinois(&fs2, a, b, fa, fb, 1e-15, 1e-6 * tau);
        Some(at2(s))
    };
    let mut out = Vec::with_capacity(cs.len());
    for c in cs {
        let m = c.pts.len();
        if m < 2 {
            out.push(c);
            continue;
        }
        let segs = if c.closed { m } else { m - 1 };
        let mut pts: Vec<(P3, P2, P2)> = Vec::with_capacity(2 * m);
        for k in 0..segs {
            let (x, y) = (c.pts[k], c.pts[(k + 1) % m]);
            pts.push(x);
            // The parameter of y continued from x across a period (closed curves wrap).
            let mut qy = y.1;
            if uper { qy[0] -= plen[0] * ((qy[0] - x.1[0]) / plen[0]).round(); }
            if vper { qy[1] -= plen[1] * ((qy[1] - x.1[1]) / plen[1]).round(); }
            let mut stack: Vec<((P3, P2), (P3, P2), u32)> = vec![((x.0, x.1), (y.0, qy), 0)];
            let mut seg: Vec<(P3, P2)> = Vec::new();
            while let Some((a, b, d)) = stack.pop() {
                let chord = dist(a.0, b.0);
                let turn = match (tangent(a.1, a.0), tangent(b.1, b.0)) {
                    (Some(ta), Some(tb)) => dot(ta, tb).abs() < 0.995,
                    _ => false,
                };
                if d < 12 && chord > 1e-6 * scale && (chord > hmax || turn) {
                    let q = project(a.1, b.1)?;
                    let p = pa.at(q[0], q[1]);
                    // The new point lies between its neighbours (not on another branch).
                    if dist(p, a.0) > chord || dist(p, b.0) > chord {
                        if crate::budget::env_on!("BZK_DEBUG_CELL") {
                            eprintln!("off arc: a {:?} {:?} b {:?} {:?} new {p:?} {q:?} chord {chord:e} da {:e} db {:e} depth {d}", a.0, a.1, b.0, b.1, dist(p, a.0), dist(p, b.0));
                        }
                        return dbg("a contour sample off its arc");
                    }
                    stack.push(((p, q), b, d + 1));
                    stack.push((a, (p, q), d + 1));
                    continue;
                }
                seg.push(b);
            }
            seg.pop();
            for (p, q) in seg {
                pts.push((p, q, [0.0, 0.0]));
            }
        }
        if !c.closed {
            pts.push(*c.pts.last().unwrap());
        }
        // Parameters on ob along the refined branch.
        let mut hb: Option<P2> = None;
        for x in &mut pts {
            if implicit(ob, x.0)?.abs() > 1e3 * tau {
                return dbg("a contour sample off the other surface");
            }
            x.2 = ob.invert(x.0, hb);
            hb = Some(x.2);
        }
        out.push(Comp { pts, closed: c.closed });
    }
    // Two branches closer than a hundredth of the sample spacing allows: refused.
    let gap = 1e-3 * scale;
    for i in 0..out.len() {
        for j in i + 1..out.len() {
            for x in &out[i].pts {
                for y in &out[j].pts {
                    if dist(x.0, y.0) < gap {
                        return dbg("two contour branches nearly meet");
                    }
                }
            }
        }
    }
    Some(out)
}

/// The value and gradient of `implicit` at c, and a bound of its second derivative within r of c.
fn implicit_near(s: &Surface, c: P3, r: f64) -> Option<(f64, P3, f64)> {
    let polar = |a: &Ax| {
        let q = sub(c, a.o);
        let h = dot(q, a.z);
        let e = sub(q, mul(a.z, h));
        (h, len(e), e)
    };
    let inv = |x: f64| if x > 0.0 { Some(1.0 / x) } else { None };
    Some(match s {
        Surface::Plane(a) => (dot(sub(c, a.o), a.z), a.z, 0.0),
        Surface::Cyl(a, r0) => {
            let (_, rho, e) = polar(a);
            (rho - r0, mul(e, inv(rho)?), inv(rho - r)?)
        }
        Surface::Cone(a, r0, al) => {
            let (h, rho, e) = polar(a);
            let (sn, cs) = al.sin_cos();
            ((rho - (r0 + h * al.tan())) * cs, sub(mul(e, cs * inv(rho)?), mul(a.z, sn)), cs.abs() * inv(rho - r)?)
        }
        Surface::Sphere(a, r0) => {
            let q = sub(c, a.o);
            let d = len(q);
            (d - r0, mul(q, inv(d)?), inv(d - r)?)
        }
        Surface::Torus(a, rr, r0) => {
            let (h, rho, e) = polar(a);
            let t = (rho - rr).hypot(h);
            let g = add(mul(e, (rho - rr) * inv(rho)? * inv(t)?), mul(a.z, h * inv(t)?));
            (t - r0, g, inv(t - r)?.max(inv(rho - r)?))
        }
        _ => return None,
    })
}

/// The Bezier poles over [a, b] (inside span `s`) as combinations of the span's control points.
fn bezier_rows(k: &crate::geom::Knots, s: usize, a: f64, b: f64) -> [[f64; 6]; 6] {
    let p = k.deg;
    let mut out = [[0.0; 6]; 6];
    for (j, row) in out.iter_mut().enumerate().take(p + 1) {
        let mut d = [[0.0; 6]; 6];
        for (i, x) in d.iter_mut().enumerate() {
            x[i] = 1.0;
        }
        for r in 1..=p {
            let t = if r <= p - j { a } else { b };
            for i in (r..=p).rev() {
                let (k0, k1) = (k.k[s - p + i], k.k[s + 1 + i - r]);
                let w = (t - k0) / (k1 - k0);
                for c in 0..=p {
                    d[i][c] = d[i - 1][c] * (1.0 - w) + d[i][c] * w;
                }
            }
        }
        *row = d[p];
    }
    out
}

/// Whether the spline surface over the box b is certainly clear of ob's zero set: span by span the
/// piece lies in the hull of its Bezier poles, where the distance is linear but for a term of
/// second order. So nearly parallel surfaces part on cells as large as their curvature
/// allows, where the bound by speeds needs cells as small as their distance.
fn spline_clear(ns: &NurbsS, ob: &Surface, b: [f64; 4], tau: f64) -> bool {
    let (ku, kv) = (&ns.ku, &ns.kv);
    let (p, q) = (ku.deg, kv.deg);
    let nv = kv.n();
    if p > 5 || q > 5 || ku.n() * nv != ns.pw.len() {
        return false;
    }
    let spans = |k: &crate::geom::Knots, a: f64, b: f64| -> Option<Vec<(usize, f64, f64)>> {
        let (lo, hi) = k.domain();
        if a < lo || b > hi || !(b > a) {
            return None;
        }
        let v: Vec<_> = (k.deg..k.n()).filter(|&s| k.k[s + 1] > a && k.k[s] < b && k.k[s + 1] > k.k[s]).map(|s| (s, a.max(k.k[s]), b.min(k.k[s + 1]))).collect();
        (v.len() <= 3).then_some(v)
    };
    let (Some(us), Some(vs)) = (spans(ku, b[0], b[2]), spans(kv, b[1], b[3])) else { return false };
    let rv: Vec<_> = vs.iter().map(|&(s, a, b)| (s, bezier_rows(kv, s, a, b))).collect();
    let mut sign = 0.0f64;
    for &(su, a0, a1) in &us {
        let ru = bezier_rows(ku, su, a0, a1);
        for (sv, rv) in &rv {
            // First along v, then along u.
            let mut half = [[[0.0f64; 4]; 6]; 6];
            for i in 0..=p {
                for (l, row) in rv.iter().enumerate().take(q + 1) {
                    for (j, w) in row.iter().enumerate().take(q + 1) {
                        let c = &ns.pw[(su - p + i) * nv + sv - q + j];
                        for d in 0..4 {
                            half[i][l][d] += w * c[d];
                        }
                    }
                }
            }
            let mut pts = [[0.0f64; 3]; 36];
            let mut n = 0;
            let mut mean = [0.0; 3];
            for row in ru.iter().take(p + 1) {
                for l in 0..=q {
                    let mut h = [0.0f64; 4];
                    for (i, w) in row.iter().enumerate().take(p + 1) {
                        for d in 0..4 {
                            h[d] += w * half[i][l][d];
                        }
                    }
                    if !(h[3] > 0.0) {
                        return false;
                    }
                    pts[n] = [h[0] / h[3], h[1] / h[3], h[2] / h[3]];
                    mean = add(mean, pts[n]);
                    n += 1;
                }
            }
            let c = mul(mean, 1.0 / n as f64);
            let sg = hull_side(&pts[..n], c, ob, tau);
            if sg == 0.0 || sign != 0.0 && sg != sign {
                return false;
            }
            sign = sg;
        }
    }
    sign != 0.0
}

/// The same for a surface pulled out of a spline, whose poles over the box are the profile's at
/// both ends of the way.
fn pulled_clear(n: &crate::geom::Nurbs, dir: P3, ob: &Surface, b: [f64; 4], tau: f64) -> bool {
    let k = &n.kn;
    let p = k.deg;
    let (lo, hi) = k.domain();
    if p > 5 || k.n() != n.pw.len() || b[0] < lo || b[2] > hi || !(b[2] > b[0]) {
        return false;
    }
    let mut sign = 0.0f64;
    let spans = (p..k.n()).filter(|&s| k.k[s + 1] > b[0] && k.k[s] < b[2] && k.k[s + 1] > k.k[s]);
    for (m, s) in spans.enumerate() {
        if m == 3 {
            return false;
        }
        let rows = bezier_rows(k, s, b[0].max(k.k[s]), b[2].min(k.k[s + 1]));
        let mut pts = [[0.0f64; 3]; 12];
        let mut c = [0.0; 3];
        for (l, row) in rows.iter().enumerate().take(p + 1) {
            let mut h = [0.0f64; 4];
            for (i, w) in row.iter().enumerate().take(p + 1) {
                for d in 0..4 {
                    h[d] += w * n.pw[s - p + i][d];
                }
            }
            if !(h[3] > 0.0) {
                return false;
            }
            let q = [h[0] / h[3], h[1] / h[3], h[2] / h[3]];
            pts[2 * l] = madd(q, dir, b[1]);
            pts[2 * l + 1] = madd(q, dir, b[3]);
            c = add(c, add(pts[2 * l], pts[2 * l + 1]));
        }
        let pts = &pts[..2 * (p + 1)];
        let c = mul(c, 1.0 / pts.len() as f64);
        let sg = hull_side(pts, c, ob, tau);
        if sg == 0.0 || sign != 0.0 && sg != sign {
            return false;
        }
        sign = sg;
    }
    sign != 0.0
}

/// The side of ob's zero set the hull of `pts` (around c) lies on, 0 where that is not certain.
fn hull_side(pts: &[P3], c: P3, ob: &Surface, tau: f64) -> f64 {
    let r = pts.iter().fold(0.0f64, |m, x| m.max(dist(*x, c)));
    let Some((f0, g, k)) = implicit_near(ob, c, r) else { return 0.0 };
    let (lo, hi) = pts.iter().map(|x| dot(sub(*x, c), g)).fold((0.0f64, 0.0f64), |m, x| (m.0.min(x), m.1.max(x)));
    let slack = 0.5 * k * r * r * (1.0 + 1e-9) + 4.0 * tau;
    if f0 + lo > slack { 1.0 } else if f0 + hi < -slack { -1.0 } else { 0.0 }
}

/// The same for the round surfaces: at the centre of the box the distance and its change along
/// both parameters, less the most it can bend over the box. `hi`: the surface's speeds.
fn round_clear(pa: &Surface, ob: &Surface, b: [f64; 4], hi: [f64; 2], tau: f64) -> bool {
    // The most of the surface's second derivatives (uu, uv, vv).
    let bend = match pa {
        Surface::Plane(_) => [0.0; 3],
        Surface::Cyl(..) => [hi[0], 0.0, 0.0],
        Surface::Cone(_, _, al) => [hi[0], al.sin().abs(), 0.0],
        Surface::Sphere(_, r) | Surface::Torus(_, _, r) => [hi[0], r.abs(), r.abs()],
        Surface::Extrusion(c, _) => match &**c {
            Curve::Line { .. } => [0.0; 3],
            Curve::Circle { r, .. } => [r.abs(), 0.0, 0.0],
            Curve::Ellipse { a, b, .. } => [a.abs().max(b.abs()), 0.0, 0.0],
            Curve::Nurbs(_) => return false,
        },
        _ => return false,
    };
    let (x, y) = (0.5 * (b[2] - b[0]), 0.5 * (b[3] - b[1]));
    let r = hi[0] * x + hi[1] * y;
    let (c, su, sv) = pa.d1(0.5 * (b[0] + b[2]), 0.5 * (b[1] + b[3]));
    let Some((f0, g, k)) = implicit_near(ob, c, r) else { return false };
    let bent = 0.5 * (bend[0] * x * x + 2.0 * bend[1] * x * y + bend[2] * y * y);
    f0.abs() > (dot(su, g).abs() * x + dot(sv, g).abs() * y + bent + 0.5 * k * r * r) * (1.0 + 1e-9) + 4.0 * tau
}

/// Whether f has no zero over the parameter cell b: |f| at the centre above the most it can
/// change there (speeds hi, f a distance), else the same on its four quarters, `depth` levels.
/// `sure` may settle a cell first.
fn cell_clear(f: &dyn Fn(f64, f64) -> f64, sure: &dyn Fn([f64; 4]) -> bool, b: [f64; 4], hi: [f64; 2], tau: f64, depth: u32) -> bool {
    let (uc, vc) = (0.5 * (b[0] + b[2]), 0.5 * (b[1] + b[3]));
    let r = 0.5 * (hi[0] * (b[2] - b[0]) + hi[1] * (b[3] - b[1]));
    if f(uc, vc).abs() > r * (1.0 + 1e-9) + 4.0 * tau {
        return true;
    }
    if sure(b) {
        return true;
    }
    depth > 0
        && cell_clear(f, sure, [b[0], b[1], uc, vc], hi, tau, depth - 1)
        && cell_clear(f, sure, [uc, b[1], b[2], vc], hi, tau, depth - 1)
        && cell_clear(f, sure, [b[0], vc, uc, b[3]], hi, tau, depth - 1)
        && cell_clear(f, sure, [uc, vc, b[2], b[3]], hi, tau, depth - 1)
}

/// Cells a contour grid may look at, whole ones and parts of them each.
const MOST_CELLS: usize = 4_000_000;

fn contour_grid(pa: &Surface, ob: &Surface, bx: [f64; 4], uper: bool, vper: bool, plen: [f64; 2], tau: f64, scale: f64, h: f64) -> Result<Vec<Comp>, bool> {
    let hi = if implicit(pa, [0.0; 3]).is_none() { param_speed_bounds_hi(pa, bx).ok_or(false)? } else { speed_bounds(pa, bx).ok_or(false)?.0 };
    implicit(ob, [0.0; 3]).ok_or(false)?;
    let f = |u: f64, v: f64| implicit(ob, pa.at(u, v)).unwrap();
    let (wu, wv) = (bx[2] - bx[0], bx[3] - bx[1]);
    if !(wu > 0.0 && wv > 0.0) {
        return Err(note("an empty parameter box", false));
    }
    let nu = ((hi[0] * wu / h).ceil() as usize).max(1);
    let nv = ((hi[1] * wv / h).ceil() as usize).max(1);
    if nu > 1 << 14 || nv > 1 << 14 {
        return Err(note("an intersection too long for the contour grid", false));
    }
    let (du, dv) = (wu / nu as f64, wv / nv as f64);
    let ui = |i: usize| bx[0] + du * i as f64;
    let vj = |j: usize| bx[1] + dv * j as f64;
    let sure = |b: [f64; 4]| match pa {
        Surface::Nurbs(ns) if !crate::budget::env_on!("BZK_NO_SPLINE_CLEAR") => spline_clear(ns, ob, b, tau),
        _ if crate::budget::env_on!("BZK_NO_ROUND_CLEAR") => false,
        Surface::Extrusion(c, d) if matches!(**c, Curve::Nurbs(_)) => matches!(&**c, Curve::Nurbs(n) if pulled_clear(n, *d, ob, b, tau)),
        _ => round_clear(pa, ob, b, hi, tau),
    };
    // Quadtree over index ranges: the cells that may hold part of the curve.
    let mut leaves: Vec<(usize, usize)> = Vec::new();
    let mut stack = vec![(0usize, 0usize, nu, nv)];
    let mut evals = 0usize;
    while let Some((i0, j0, i1, j1)) = stack.pop() {
        let (uc, vc) = (0.5 * (ui(i0) + ui(i1)), 0.5 * (vj(j0) + vj(j1)));
        let r = 0.5 * (hi[0] * du * (i1 - i0) as f64 + hi[1] * dv * (j1 - j0) as f64);
        evals += 1;
        if f(uc, vc).abs() > r * (1.0 + 1e-9) + 4.0 * tau {
            continue;
        }
        if sure([ui(i0), vj(j0), ui(i1), vj(j1)]) {
            continue;
        }
        if i1 - i0 == 1 && j1 - j0 == 1 {
            leaves.push((i0, j0));
            continue;
        }
        if evals > MOST_CELLS || evals % 1024 == 0 && crate::budget::check("contour grid").is_err() {
            return Err(note("contour grid too large", false));
        }
        let (im, jm) = ((i0 + i1 + 1) / 2, (j0 + j1 + 1) / 2);
        for (a0, a1) in [(i0, im), (im, i1)] {
            for (b0, b1) in [(j0, jm), (jm, j1)] {
                if a1 > a0 && b1 > b0 {
                    stack.push((a0, b0, a1, b1));
                }
            }
        }
    }
    if leaves.is_empty() {
        return Ok(Vec::new());
    }
    let wrap_i = |i: usize| if uper && i == nu { 0 } else { i };
    let wrap_j = |j: usize| if vper && j == nv { 0 } else { j };
    let mut corner: crate::fxhash::FxMap<(usize, usize), f64> = Default::default();
    let mut fc = |i: usize, j: usize| -> f64 {
        let key = (wrap_i(i), wrap_j(j));
        *corner.entry(key).or_insert_with(|| f(ui(key.0), vj(key.1)))
    };
    // Gradient of f in the parameters, by central differences.
    let fg = |u: f64, v: f64| -> P2 {
        let (eu, ev) = (1e-6 * du, 1e-6 * dv);
        [(f(u + eu, v) - f(u - eu, v)) / (2.0 * eu), (f(u, v + ev) - f(u, v - ev)) / (2.0 * ev)]
    };
    // Crossings on grid edges: key (dir 0: along u from (i, j); 1: along v), and the point.
    let mut xs: crate::fxhash::FxMap<(u8, usize, usize), usize> = Default::default();
    let mut nodes: Vec<(P3, P2)> = Vec::new();
    let mut links: Vec<Vec<usize>> = Vec::new();
    let mut border: Vec<bool> = Vec::new();
    // Beside a wall that touches over a long way every cell may fall into very many.
    let parts = std::cell::Cell::new(0usize);
    let f = |u: f64, v: f64| {
        parts.set(parts.get() + 1);
        f(u, v)
    };
    for (n, &(i, j)) in leaves.iter().enumerate() {
        if parts.get() > MOST_CELLS || n % 64 == 0 && crate::budget::check("contour grid").is_err() {
            return Err(note("contour grid too large", false));
        }
        let c = [fc(i, j), fc(i + 1, j), fc(i + 1, j + 1), fc(i, j + 1)];
        if c.iter().any(|x| x.abs() <= 4.0 * tau) {
            return Err(note("the intersection passes a contour grid corner", true));
        }
        let (u0, v0, u1, v1) = (ui(i), vj(j), ui(i + 1), vj(j + 1));
        // No sign change at the corners and no zero inside, by the same bound on smaller
        // cells: nothing here (surfaces nearly parallel, closer than the cell is wide).
        if c.iter().all(|x| (*x > 0.0) == (c[0] > 0.0)) && cell_clear(&f, &sure, [u0, v0, u1, v1], hi, tau, 10) {
            continue;
        }
        // The surface's gradient keeps its direction over the cell (no critical point, so no
        // closed curve or saddle inside it).
        let gs = [fg(u0, v0), fg(u1, v0), fg(u1, v1), fg(u0, v1), fg(0.5 * (u0 + u1), 0.5 * (v0 + v1))];
        // Gradient in length units (per unit of parameter, scaled to the cell).
        let gl: Vec<P2> = gs.iter().map(|g| [g[0] * du, g[1] * dv]).collect();
        for a in 0..5 {
            for b in a + 1..5 {
                let (x, y) = (gl[a], gl[b]);
                let d = x[0] * y[0] + x[1] * y[1];
                let n = (x[0].hypot(x[1])) * (y[0].hypot(y[1]));
                if !(d > 0.5 * n) {
                    if crate::budget::env_on!("BZK_DEBUG_CELL") {
                        eprintln!("turn cell u {u0}..{u1} v {v0}..{v1} h {h:e} f {c:?} grads {gl:?} at {:?}", pa.at(u0, v0));
                    }
                    return Err(note("the intersection turns within a contour cell", true));
                }
            }
        }
        // Edges: (dir, i, j) with ends (corner a, corner b).
        let edges = [((0u8, i, j), 0usize, 1usize), ((1u8, i + 1, j), 1, 2), ((0u8, i, j + 1), 3, 2), ((1u8, i, j), 0, 3)];
        let mut here: Vec<usize> = Vec::new();
        for (key, a, b) in edges {
            if (c[a] > 0.0) == (c[b] > 0.0) {
                continue;
            }
            let key = (key.0, wrap_i(key.1), wrap_j(key.2));
            let id = match xs.get(&key) {
                Some(&id) => id,
                None => {
                    // Bisection along the edge.
                    let (p0, p1) = match key.0 {
                        0 => ([ui(key.1), vj(key.2)], [ui(key.1) + du, vj(key.2)]),
                        _ => ([ui(key.1), vj(key.2)], [ui(key.1), vj(key.2) + dv]),
                    };
                    let fl = |m: f64| f(p0[0] + (p1[0] - p0[0]) * m, p0[1] + (p1[1] - p0[1]) * m);
                    let m = if fast_contour() {
                        // The edge runs from corner a to corner b: their grid values are its ends'.
                        illinois(&fl, 0.0, 1.0, c[a], c[b], 1e-15, 1e-6 * tau)
                    } else {
                        let (mut x0, mut x1) = (0.0f64, 1.0f64);
                        let g0 = fl(0.0) > 0.0;
                        for _ in 0..64 {
                            let m = 0.5 * (x0 + x1);
                            if (fl(m) > 0.0) == g0 { x0 = m } else { x1 = m }
                        }
                        0.5 * (x0 + x1)
                    };
                    let q = [p0[0] + (p1[0] - p0[0]) * m, p0[1] + (p1[1] - p0[1]) * m];
                    let p = pa.at(q[0], q[1]);
                    if implicit(ob, p).ok_or(false)?.abs() > 1e3 * tau {
                        return Err(note("a contour crossing off the other surface", true));
                    }
                    // Not where the surfaces nearly touch.
                    let n = unit(pa.normal(q[0], q[1]));
                    let g = igrad(ob, p, 1e-7 * scale).ok_or(false)?;
                    let gt = sub(g, mul(n, dot(g, n)));
                    if len(gt) < if deep_contour() { 0.005 } else { 0.05 } * len(g) {
                        return Err(note("the surfaces nearly touch along the intersection", false));
                    }
                    let on_border = (key.0 == 0 && !vper && (key.2 == 0 || key.2 == nv)) || (key.0 == 1 && !uper && (key.1 == 0 || key.1 == nu));
                    nodes.push((p, q));
                    links.push(Vec::new());
                    border.push(on_border);
                    xs.insert(key, nodes.len() - 1);
                    nodes.len() - 1
                }
            };
            here.push(id);
        }
        match here.len() {
            0 => {}
            2 => {
                links[here[0]].push(here[1]);
                links[here[1]].push(here[0]);
            }
            _ => return Err(note("an ambiguous contour cell", true)),
        }
    }
    // Chains: open ones from border nodes, then closed loops.
    let mut used = vec![false; nodes.len()];
    let mut comps: Vec<Comp> = Vec::new();
    for n in 0..nodes.len() {
        let deg = links[n].len();
        if deg > 2 || (deg < 2 && !border[n]) || (deg == 0) {
            return Err(note("a contour that does not close", true));
        }
    }
    let mut order: Vec<usize> = (0..nodes.len()).filter(|&n| links[n].len() == 1).collect();
    order.extend((0..nodes.len()).filter(|&n| links[n].len() == 2));
    for start in order {
        if used[start] {
            continue;
        }
        let mut chain = vec![start];
        used[start] = true;
        let mut prev = usize::MAX;
        let mut cur = start;
        let mut closed = false;
        loop {
            let next = links[cur].iter().copied().find(|&x| x != prev && (!used[x] || (x == start && chain.len() > 2)));
            let Some(nx) = next else { break };
            if nx == start {
                closed = true;
                break;
            }
            used[nx] = true;
            chain.push(nx);
            prev = cur;
            cur = nx;
        }
        if !closed && links[cur].len() != 1 {
            return Err(note("a contour that does not close", true));
        }
        // Parameters on pa made continuous across the periods, and on ob chained.
        let mut pts: Vec<(P3, P2, P2)> = Vec::with_capacity(chain.len());
        let mut hb: Option<P2> = None;
        for &k in &chain {
            let (p, mut q) = nodes[k];
            if let Some(last) = pts.last() {
                if uper {
                    q[0] += plen[0] * ((last.1[0] - q[0]) / plen[0]).round();
                }
                if vper {
                    q[1] += plen[1] * ((last.1[1] - q[1]) / plen[1]).round();
                }
            }
            let ub = ob.invert(p, hb);
            hb = Some(ub);
            pts.push((p, q, ub));
        }
        comps.push(Comp { pts, closed });
    }
    Ok(comps)
}

/// The ruling of a cylinder or cone at angle u: a point and a direction, with the surface's own
/// v as the line's parameter.
fn ruling(s: &Surface, u: f64) -> Option<(P3, P3)> {
    let (sn, cs) = u.sin_cos();
    ruling_sc(s, sn, cs)
}

/// The ruling at the angle with sine sn and cosine cs.
fn ruling_sc(s: &Surface, sn: f64, cs: f64) -> Option<(P3, P3)> {
    match s {
        Surface::Cyl(a, r) => {
            let e = add(mul(a.x, cs), mul(a.y, sn));
            Some((add(a.o, mul(e, *r)), a.z))
        }
        Surface::Cone(a, r, al) => {
            let e = add(mul(a.x, cs), mul(a.y, sn));
            let (sa, ca) = al.sin_cos();
            Some((add(a.o, mul(e, *r)), add(mul(e, sa), mul(a.z, ca))))
        }
        _ => None,
    }
}

/// A quadric's equation as a polynomial of degree two in the point (zero on the surface; a
/// cone's holds on both nappes).
/// The quadratic part of quadric(s, .) at direction d (exact: no cancellation against the rest).
fn quadric2(s: &Surface, d: P3) -> Option<f64> {
    Some(match s {
        Surface::Plane(_) => 0.0,
        Surface::Cyl(a, _) => {
            let h = dot(d, a.z);
            dot(d, d) - h * h
        }
        Surface::Sphere(..) => dot(d, d),
        Surface::Cone(a, _, al) => {
            let h = dot(d, a.z);
            let t = h * al.tan();
            dot(d, d) - h * h - t * t
        }
        _ => return None,
    })
}

fn quadric(s: &Surface, p: P3) -> Option<f64> {
    Some(match s {
        Surface::Plane(a) => dot(sub(p, a.o), a.z),
        Surface::Cyl(a, r) => {
            let q = sub(p, a.o);
            let h = dot(q, a.z);
            dot(q, q) - h * h - r * r
        }
        Surface::Sphere(a, r) => {
            let q = sub(p, a.o);
            dot(q, q) - r * r
        }
        Surface::Cone(a, r, al) => {
            let q = sub(p, a.o);
            let h = dot(q, a.z);
            let k = r + h * al.tan();
            dot(q, q) - h * h - k * k
        }
        _ => return None,
    })
}

/// Whether a point of a cone lies on the face's nappe (radius r + h tan(al) not negative).
pub(crate) fn on_nappe(s: &Surface, p: P3, tau: f64) -> bool {
    match s {
        Surface::Cone(a, r, al) => r + dot(sub(p, a.o), a.z) * al.tan() > -tau,
        _ => true,
    }
}

/// Intersection of a cylinder or cone (ra) with a plane, cylinder, cone or sphere (rb), over the
/// parameter box of a face of ra: each ruling meets rb where a quadratic vanishes, so the
/// branches over u follow the two roots, and they join where its discriminant vanishes (the
/// ruling touches rb). Every component inside the box is found: a closed one spans an interval
/// of u where the discriminant is positive, bounded by its sign changes. None for a touching
/// ruling or a near-double root the samples cannot separate.
fn asym_split() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_ASYM_SPLIT").is_none())
}

fn ruled_ssi(ra: &Surface, rb: &Surface, bx: [f64; 4], other: Option<(P3, P3)>, tau: f64, scale: f64) -> Option<Vec<Comp>> {
    if clear_on() && ruled_clear(ra, rb, bx, other, scale) {
        return Some(Vec::new());
    }
    ruled_ssi_in(ra, rb, bx, None, tau, scale)
}

/// Joins open branches that end where another starts (the pieces of a branch split where a
/// ruling runs parallel to an asymptote), shifting u by whole turns to keep it continuous.
fn join_comps(mut cs: Vec<Comp>, eps: f64) -> Vec<Comp> {
    let mut out: Vec<Comp> = Vec::new();
    while let Some(mut c) = cs.pop() {
        if c.closed {
            out.push(c);
            continue;
        }
        loop {
            let (f, l) = (c.pts[0].0, c.pts.last().unwrap().0);
            let mut hit = None;
            for (j, o) in cs.iter().enumerate() {
                if o.closed {
                    continue;
                }
                let (of, ol) = (o.pts[0].0, o.pts.last().unwrap().0);
                if dist(l, of) < eps {
                    hit = Some((j, false, false));
                } else if dist(l, ol) < eps {
                    hit = Some((j, true, false));
                } else if dist(f, ol) < eps {
                    hit = Some((j, false, true));
                } else if dist(f, of) < eps {
                    hit = Some((j, true, true));
                }
                if hit.is_some() {
                    break;
                }
            }
            let Some((j, rev, front)) = hit else { break };
            let mut o = cs.swap_remove(j);
            if rev {
                o.pts.reverse();
            }
            if front {
                // o ends where c starts.
                let k = ((c.pts[0].1[0] - o.pts.last().unwrap().1[0]) / TAU).round() * TAU;
                for x in &mut o.pts {
                    x.1[0] += k;
                }
                o.pts.pop();
                o.pts.extend(c.pts.drain(..));
                c = o;
            } else {
                let k = ((c.pts.last().unwrap().1[0] - o.pts[0].1[0]) / TAU).round() * TAU;
                for x in &mut o.pts {
                    x.1[0] += k;
                }
                c.pts.extend(o.pts.drain(1..));
            }
        }
        if c.pts.len() > 2 && dist(c.pts[0].0, c.pts.last().unwrap().0) < eps {
            c.pts.pop();
            c.closed = true;
        }
        out.push(c);
    }
    out
}

fn clear_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_RULED_CLEAR").is_none())
}

/// a, b and c of a(u) w^2 + b(u) w + c(u), rb's implicit form along the rulings of ra, each as a
/// trigonometric polynomial of degree 2: k0 + k1 cos u + k2 sin u + k3 cos 2u + k4 sin 2u.
fn ruling_quadric(ra: &Surface, rb: &Surface) -> [[f64; 5]; 3] {
    let coef_direct = |u: f64| -> (f64, f64, f64) {
        let (p, d) = ruling(ra, u).unwrap();
        let c = quadric(rb, p).unwrap();
        let fp = quadric(rb, add(p, d)).unwrap();
        let fm = quadric(rb, sub(p, d)).unwrap();
        (quadric2(rb, d).unwrap(), 0.5 * (fp - fm), c)
    };
    // The ruling's point and direction are linear in (1, cos u, sin u) and rb is a quadric, so
    // a, b and c are trigonometric polynomials of degree 2 in u: their five coefficients each,
    // exact from eight samples (a discrete Fourier transform aliases only degree 6 and up).
    let mut k = [[0.0; 5]; 3];
    for i in 0..8 {
        let t = TAU * i as f64 / 8.0;
        let (sn, cs) = t.sin_cos();
        let (s2, c2) = (2.0 * sn * cs, cs * cs - sn * sn);
        let v = coef_direct(t);
        for (j, x) in [v.0, v.1, v.2].into_iter().enumerate() {
            k[j][0] += x / 8.0;
            k[j][1] += x * cs / 4.0;
            k[j][2] += x * sn / 4.0;
            k[j][3] += x * c2 / 4.0;
            k[j][4] += x * s2 / 4.0;
        }
    }
    k
}

/// Whether ra over the box bx (u, then w along the rulings) has no point in common with the part of rb
/// in the box `other`. Piece by piece of u: the ruling at its middle is clipped to the box, grown by
/// how far the surface strays from that ruling over the piece; there a(u) w^2 + b(u) w + c(u) must
/// stay clear of zero (its exact range over w at the middle, less what the coefficients change over the
/// piece: first derivative there, second bounded throughout). Undecided pieces are halved. false: a
/// common point, or not settled.
fn ruled_clear(ra: &Surface, rb: &Surface, bx: [f64; 4], other: Option<(P3, P3)>, scale: f64) -> bool {
    let (u, w) = ((bx[0], bx[2]), (bx[1], bx[3]));
    if !bx.iter().all(|x| x.is_finite()) {
        return false;
    }
    let k = ruling_quadric(ra, rb);
    let rho = match ra {
        Surface::Cyl(_, r) => r.abs(),
        Surface::Cone(_, r, al) => (r + w.0 * al.sin()).abs().max((r + w.1 * al.sin()).abs()),
        _ => return false,
    };
    let other = other.filter(|b| clear_box_on() && b.0.iter().chain(&b.1).all(|x| x.is_finite()));
    let n0 = ((u.1 - u.0) / (TAU / 12.0)).ceil().max(1.0) as usize;
    let mut left = 96usize;
    let mut stack: Vec<(f64, f64)> = (0..n0).map(|i| (u.0 + (u.1 - u.0) * i as f64 / n0 as f64, u.0 + (u.1 - u.0) * (i + 1) as f64 / n0 as f64)).collect();
    while let Some((s, e)) = stack.pop() {
        if left == 0 {
            return false;
        }
        left -= 1;
        let (m, r) = (0.5 * (s + e), 0.5 * (e - s));
        let (sn, cs) = m.sin_cos();
        let mut z = w;
        if let Some((lo, hi)) = other {
            let Some((p, d)) = ruling_sc(ra, sn, cs) else { return false };
            let g = rho * r + 1e-3 * scale;
            for c in 0..3 {
                let (x, y) = (lo[c] - g - p[c], hi[c] + g - p[c]);
                if d[c].abs() < 1e-9 {
                    // Along the box's side: over the whole range of w within the growth.
                    if x > 1e-3 * scale || y < -1e-3 * scale {
                        z = (1.0, 0.0);
                    }
                    continue;
                }
                let (t0, t1) = (x / d[c], y / d[c]);
                z = (z.0.max(t0.min(t1)), z.1.min(t0.max(t1)));
            }
            if z.0 > z.1 {
                continue;
            }
        }
        let (wm, h) = (0.5 * (z.0 + z.1), 0.5 * (z.1 - z.0));
        // About the middle of the range of w.
        let q: [[f64; 5]; 3] = [k[0], std::array::from_fn(|j| 2.0 * k[0][j] * wm + k[1][j]), std::array::from_fn(|j| (k[0][j] * wm + k[1][j]) * wm + k[2][j])];
        let pw = [h * h, h, 1.0];
        let second: f64 = q.iter().zip(pw).map(|(q, p)| (q[1].hypot(q[2]) + 4.0 * q[3].hypot(q[4])) * p).sum();
        let size: f64 = q.iter().zip(pw).map(|(q, p)| q.iter().map(|x| x.abs()).sum::<f64>() * p).sum();
        let (s2, c2) = (2.0 * sn * cs, cs * cs - sn * sn);
        let f = |q: &[f64; 5]| q[0] + q[1] * cs + q[2] * sn + q[3] * c2 + q[4] * s2;
        let d = |q: &[f64; 5]| (q[2] * cs - q[1] * sn + 2.0 * (q[4] * c2 - q[3] * s2)).abs();
        let (a, b, c) = (f(&q[0]), f(&q[1]), f(&q[2]));
        let slack = r * (d(&q[0]) * pw[0] + d(&q[1]) * pw[1] + d(&q[2])) + 0.5 * r * r * second + 1e-6 * size;
        // Range over [-h, h]: the ends and the vertex.
        let (y0, y1) = ((a * h - b) * h + c, (a * h + b) * h + c);
        let (mut lo, mut hi) = (y0.min(y1), y0.max(y1));
        if a != 0.0 && (0.5 * b / a).abs() < h {
            let v = c - 0.25 * b * b / a;
            lo = lo.min(v);
            hi = hi.max(v);
        }
        if lo > slack || hi < -slack {
            continue;
        }
        // Zero at the middle already, well inside the box: they meet.
        if other.is_none() && lo <= 0.0 && hi >= 0.0 {
            return false;
        }
        if !(m > s && m < e) {
            return false;
        }
        stack.push((s, m));
        stack.push((m, e));
    }
    true
}

fn clear_box_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_CLEAR_BOX").is_none())
}

/// The section of ruled ra with quadric rb over bx; with `urange` = Some((u0, u1)), only over that
/// range of u, whose ends are rulings parallel to an asymptote of rb (not refused there).
/// f of the sines and cosines at `us`, the even samples of [u0, u1]: a face meets many others over
/// the same range.
fn range_sines<T>(u0: f64, u1: f64, us: &[f64], f: impl FnOnce(&[(f64, f64)]) -> T) -> T {
    type Kept = Vec<([u64; 2], Vec<(f64, f64)>)>;
    thread_local! {
        static KEPT: std::cell::RefCell<Kept> = const { std::cell::RefCell::new(Vec::new()) };
    }
    KEPT.with(|k| {
        let mut k = k.borrow_mut();
        let key = [u0.to_bits(), u1.to_bits()];
        let i = match k.iter().position(|x| x.0 == key && x.1.len() == us.len()) {
            Some(i) => i,
            None => {
                if k.len() >= 16 {
                    k.remove(0);
                }
                k.push((key, us.iter().map(|u| u.sin_cos()).collect()));
                k.len() - 1
            }
        };
        f(&k[i].1)
    })
}

thread_local! {
    /// Whether an intersection may cross itself where the surfaces touch: its branches are then
    /// cut there and all end in that point.
    pub(crate) static NODES: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

fn ruled_ssi_in(ra: &Surface, rb: &Surface, bx: [f64; 4], urange: Option<(f64, f64)>, tau: f64, scale: f64) -> Option<Vec<Comp>> {
    let full = urange.is_none() && bx[2] - bx[0] > TAU - 1e-9;
    let (u0, u1) = match urange {
        Some(r) => r,
        None => if full { (bx[0], bx[0] + TAU) } else { (bx[0], bx[2]) },
    };
    let (w0, w1) = (bx[1], bx[3]);
    let fourier = ruling_quadric(ra, rb);
    let coef_sc = |sn: f64, cs: f64| -> (f64, f64, f64) {
        let (s2, c2) = (2.0 * sn * cs, cs * cs - sn * sn);
        let e = |k: &[f64; 5]| k[0] + k[1] * cs + k[2] * sn + k[3] * c2 + k[4] * s2;
        (e(&fourier[0]), e(&fourier[1]), e(&fourier[2]))
    };
    let coef = |u: f64| -> (f64, f64, f64) {
        let (sn, cs) = u.sin_cos();
        coef_sc(sn, cs)
    };
    let disc = |u: f64| {
        let (a, b, c) = coef(u);
        b * b - 4.0 * a * c
    };
    // A plane, or rb's asymptotic directions holding every ruling of ra (cones of one angle on
    // parallel axes): the quadratic term vanishes identically, one root per ruling.
    let linear = matches!(rb, Surface::Plane(_)) || fourier[0].iter().all(|k| k.abs() < 1e-12);
    let roots_sc = |sn: f64, cs: f64| -> Option<(f64, f64)> {
        let (a, b, c) = coef_sc(sn, cs);
        let dd = b * b - 4.0 * a * c;
        // A plane: linear along every ruling (a is rounding only; the quadratic formula would
        // then pair the root with a spurious huge one).
        if a == 0.0 || linear {
            // A plane: one root.
            if b.abs() < 1e-300 {
                return None;
            }
            let w = -c / b;
            return Some((w, w));
        }
        if dd < 0.0 {
            return None;
        }
        let q = -0.5 * (b + b.signum() * dd.sqrt());
        let (x, y) = (q / a, if q != 0.0 { c / q } else { 0.0 });
        Some((x.min(y), x.max(y)))
    };
    let roots = |u: f64| -> Option<(f64, f64)> {
        let (sn, cs) = u.sin_cos();
        roots_sc(sn, cs)
    };
    // The quadratic's leading coefficient must keep its sign (else a root passes infinity).
    let n = 512;
    let nodes_on = NODES.with(|x| x.get());
    // No touching place at the start of a whole turn.
    let (u0, u1) = if nodes_on && full && !linear {
        let far = (0..8).map(|k| u0 + 0.1234 * k as f64).max_by(|&x, &y| disc(x).abs().min(disc(x + 0.02).abs()).min(disc(x - 0.02).abs()).total_cmp(&disc(y).abs().min(disc(y + 0.02).abs()).min(disc(y - 0.02).abs()))).unwrap();
        (far, far + TAU)
    } else {
        (u0, u1)
    };
    let mut nodes: Vec<f64> = Vec::new();
    let us: Vec<f64> = (0..=n).map(|i| u0 + (u1 - u0) * i as f64 / n as f64).collect();
    let mut a_sign = 0.0;
    let mut a_zeros: Vec<f64> = Vec::new();
    let co: Vec<(f64, f64, f64)> = range_sines(u0, u1, &us, |x| x.iter().map(|&(sn, cs)| coef_sc(sn, cs)).collect());
    for (i, &u) in us.iter().enumerate() {
        let a = co[i].0;
        if !linear {
            if urange.is_some() && (i == 0 || i == n) {
                continue;
            }
            if a.abs() < 1e-9 {
                return dbg("a ruling parallel to the other surface's asymptote");
            }
            if a_sign != 0.0 && a.signum() != a_sign {
                if urange.is_some() || !asym_split() {
                    return dbg("rulings cross the other surface's asymptote");
                }
                // The ruling where a vanishes, by bisection: there one root passes infinity.
                let (mut x0, mut x1) = (us[i - 1], u);
                for _ in 0..200 {
                    let m = 0.5 * (x0 + x1);
                    if (coef(m).0 > 0.0) == (a_sign > 0.0) { x0 = m } else { x1 = m }
                    if x1 - x0 < 1e-15 * (1.0 + x0.abs()) {
                        break;
                    }
                }
                a_zeros.push(0.5 * (x0 + x1));
            }
            a_sign = a.signum();
        }
    }
    if !a_zeros.is_empty() {
        // Between those rulings the roots keep their order: each range alone, the branches
        // then joined where the finite root crosses from one range to the next.
        let mut cuts = a_zeros.clone();
        let mut ranges: Vec<(f64, f64)> = Vec::new();
        if full {
            for k in 0..cuts.len() {
                let (s, e) = (cuts[k], if k + 1 < cuts.len() { cuts[k + 1] } else { cuts[0] + TAU });
                ranges.push((s, e));
            }
        } else {
            cuts.insert(0, u0);
            cuts.push(u1);
            for k in 0..cuts.len() - 1 {
                ranges.push((cuts[k], cuts[k + 1]));
            }
        }
        let mut all: Vec<Comp> = Vec::new();
        for (k, &(s, e)) in ranges.iter().enumerate() {
            // Only the ends at a vanishing a are exempt from the test.
            let exempt_lo = full || k > 0;
            let exempt_hi = full || k + 1 < ranges.len();
            if !(exempt_lo && exempt_hi) {
                // A range ending at the face's own end: test that end as usual.
                let end = if exempt_lo { e } else { s };
                let a = coef(end).0;
                if a.abs() < 1e-9 {
                    return dbg("a ruling parallel to the other surface's asymptote");
                }
            }
            all.extend(ruled_ssi_in(ra, rb, bx, Some((s, e)), tau, scale)?);
        }
        return Some(join_comps(all, 1e-9 * scale.max(1.0)));
    }
    let mut ds: Vec<f64> = co.iter().map(|&(a, b, c)| if linear { 1.0 } else { b * b - 4.0 * a * c }).collect();
    // Scale of the discriminant, for the touching test.
    let dscale = ds.iter().fold(0.0f64, |m, x| m.max(x.abs())).max(1e-300);
    if nodes_on {
        // A sample right on a touching place, zero but for rounding: as its neighbours.
        for i in 1..n {
            if ds[i].abs() <= 1e-13 * dscale && (ds[i - 1] > 0.0) == (ds[i + 1] > 0.0) {
                ds[i] = 1e-300f64.copysign(ds[i - 1]);
            }
        }
    }
    // For touching places also the last interval at either end: one more sample beyond it.
    let ends = nodes_on && !full && !linear && urange.is_none();
    let step = (u1 - u0) / n as f64;
    let at = |i: usize| if i == 0 { us[0] - step } else if i == n + 2 { us[n] + step } else { us[i - 1] };
    let val = |i: usize| if i == 0 || i == n + 2 { disc(at(i)) } else { ds[i - 1] };
    for i in if ends { 1..n + 2 } else { 2..n + 1 } {
        let (dl, dm, dr) = (val(i - 1), val(i), val(i + 1));
        if !linear && dm.abs() <= dl.abs() && dm.abs() <= dr.abs() && (dl > 0.0) == (dm > 0.0) && (dr > 0.0) == (dm > 0.0) && dm.abs() < 1e-3 * dscale {
            // A small local extreme of |disc| between samples: located by golden section (disc is
            // an exact trigonometric polynomial here). A sign change the samples missed, or a
            // value near zero (a ruling touching rb), is refused; else the roots stay apart.
            let pos = dm > 0.0;
            let g = 0.5 * (5f64.sqrt() - 1.0);
            let (mut x0, mut x1) = (at(i - 1), at(i + 1));
            let mut xa = x1 - g * (x1 - x0);
            let mut xb = x0 + g * (x1 - x0);
            let (mut fa, mut fb) = (disc(xa).abs(), disc(xb).abs());
            for _ in 0..80 {
                if fa <= fb {
                    x1 = xb;
                    xb = xa;
                    fb = fa;
                    xa = x1 - g * (x1 - x0);
                    fa = disc(xa).abs();
                } else {
                    x0 = xa;
                    xa = xb;
                    fa = fb;
                    xb = x0 + g * (x1 - x0);
                    fb = disc(xb).abs();
                }
                if x1 - x0 < 1e-14 * (1.0 + x0.abs()) {
                    break;
                }
            }
            let xm = 0.5 * (x0 + x1);
            if ends && (xm < u0 || xm > u1) {
                continue;
            }
            let dm = disc(xm);
            if (dm > 0.0) != pos || [xa, xb].iter().any(|&x| (disc(x) > 0.0) != pos) || dm.abs() < 1e-8 * dscale {
                // Where the ruling touches (the double root) is far beyond the face's v range,
                // the branches there are cut off below whichever way they join: no matter.
                let (a, b, _) = coef(xm);
                let wt = -b / (2.0 * a);
                let m = 1e-2 * scale + 0.1 * (w1 - w0);
                if touch_far() && a != 0.0 && wt.is_finite() && (wt < w0 - m || wt > w1 + m) {
                    continue;
                }
                // The place itself, where the discriminant is level.
                if nodes_on && a != 0.0 {
                    let slope = |u: f64| {
                        let (sn, cs) = u.sin_cos();
                        let (s2, c2) = (2.0 * sn * cs, cs * cs - sn * sn);
                        let e = |k: &[f64; 5]| -k[1] * sn + k[2] * cs - 2.0 * k[3] * s2 + 2.0 * k[4] * c2;
                        let (a, b, c) = coef(u);
                        2.0 * b * e(&fourier[1]) - 4.0 * (e(&fourier[0]) * c + a * e(&fourier[2]))
                    };
                    let (mut x0, mut x1) = (at(i - 1), at(i + 1));
                    let up = slope(x1) > 0.0;
                    if (slope(x0) > 0.0) != up {
                        while x1 - x0 > 1e-15 * (1.0 + x0.abs()) {
                            let m = 0.5 * (x0 + x1);
                            if m <= x0 || m >= x1 {
                                break;
                            }
                            if (slope(m) > 0.0) == up { x1 = m } else { x0 = m }
                        }
                        let t = 0.5 * (x0 + x1);
                        let (a, _, _) = coef(t);
                        // How far apart the surfaces are there.
                        if (disc(t) / (4.0 * a)).abs() <= 1e-11 * scale * scale.max(1.0) {
                            // Elsewhere on that side they are apart: a point, no curve.
                            if pos && nodes.last().is_none_or(|&l| t - l > 1e-9) {
                                nodes.push(t);
                            }
                            continue;
                        }
                    }
                }
                if crate::budget::debug_on() {
                    let (a, b, _) = coef(xm);
                    eprintln!("ruling touch: u {xm} disc {dm:e} (scale {dscale:e}) w {} box w {w0}..{w1} u {u0}..{u1}", -b / (2.0 * a));
                }
                return dbg("a ruling nearly touches the other surface");
            }
        }
    }
    // Sign changes of the discriminant: turning points, refined by bisection.
    let turn = |a0: f64, a1: f64| -> f64 {
        let (mut x0, mut x1) = (a0, a1);
        let s0 = disc(x0) > 0.0;
        for _ in 0..200 {
            let m = 0.5 * (x0 + x1);
            if (disc(m) > 0.0) == s0 { x0 = m } else { x1 = m }
            if x1 - x0 < 1e-15 * (1.0 + x0.abs()) {
                break;
            }
        }
        if s0 { x0 } else { x1 }
    };
    // Intervals of u with real roots.
    let mut ivs: Vec<(f64, f64, bool, bool)> = Vec::new(); // (start, end, starts at a turn, ends at a turn)
    let mut cur: Option<(f64, bool)> = if ds[0] > 0.0 { Some((u0, false)) } else { None };
    for i in 0..n {
        if (ds[i] > 0.0) != (ds[i + 1] > 0.0) {
            let t = turn(us[i], us[i + 1]);
            if ds[i] > 0.0 {
                let (s, st) = cur.take().unwrap();
                ivs.push((s, t, st, true));
            } else {
                cur = Some((t, true));
            }
        }
    }
    if let Some((s, st)) = cur {
        ivs.push((s, u1, st, false));
    }
    // Over a full turn, an interval running into u1 continues from u0.
    let mut wrap_all = false;
    if full && ivs.len() >= 2 && ivs[0].0 == u0 && !ivs[0].2 && ivs.last().unwrap().1 == u1 {
        let first = ivs.remove(0);
        let last = ivs.last_mut().unwrap();
        last.1 = first.1 + TAU;
        last.3 = first.3;
    } else if full && ivs.len() == 1 && ivs[0].0 == u0 && ivs[0].1 == u1 {
        wrap_all = true;
    }
    if !nodes.is_empty() {
        if wrap_all {
            let t = nodes[0];
            ivs = vec![(t, t + TAU, false, false)];
            wrap_all = false;
        }
        nodes.extend(nodes.clone().iter().map(|t| t + TAU));
        let mut cut = Vec::new();
        for &(s, e, st, et) in &ivs {
            let mut at = s;
            let mut turn = st;
            for &t in nodes.iter().filter(|&&t| t > s + 1e-12 && t < e - 1e-12) {
                cut.push((at, t, turn, false));
                (at, turn) = (t, false);
            }
            cut.push((at, e, turn, et));
        }
        ivs = cut;
    }
    if crate::budget::debug_ruled() {
        eprintln!("ruled ivs: u {u0}..{u1} full {full} w {w0}..{w1} linear {linear}: {ivs:?} wrap_all {wrap_all}");
    }
    // Samples at most 1 % of the size apart, and a quarter of the smaller radius where a
    // surface curves tightly (a small cylinder's whole loop is shorter than 1 % of the size).
    let hmax = if small_r_step() {
        let rad = |s: &Surface| -> f64 {
            match s {
                Surface::Cyl(_, r) | Surface::Sphere(_, r) => *r,
                Surface::Cone(_, r, al) => (r + w0 * al.sin()).abs().max((r + w1 * al.sin()).abs()),
                _ => f64::INFINITY,
            }
        };
        (0.01 * scale).min(0.25 * rad(ra).min(rad(rb))).max(1e-6 * scale)
    } else {
        0.01 * scale
    };
    let half = match ra { Surface::Cone(.., al) => al.sin_cos(), _ => (0.0, 1.0) };
    let ruling_at = |sn: f64, cs: f64| -> (P3, P3) {
        match ra {
            Surface::Cone(a, r, _) => {
                let e = add(mul(a.x, cs), mul(a.y, sn));
                (add(a.o, mul(e, *r)), add(mul(e, half.0), mul(a.z, half.1)))
            }
            _ => ruling_sc(ra, sn, cs).unwrap(),
        }
    };
    let point = |u: f64, w: f64| -> P3 {
        let (sn, cs) = u.sin_cos();
        let (p, d) = ruling_at(sn, cs);
        add(p, mul(d, w))
    };
    let pad = 1e-6 * (w1 - w0).abs().max(1.0);
    let skip = !exact_breaks_on() && !crate::budget::env_on!("BZK_NO_BRANCH_SKIP");
    // The trigonometric polynomial that vanishes where a root is wc.
    let at_level = |wc: f64| -> [f64; 5] { std::array::from_fn(|j| fourier[0][j] * wc * wc + fourier[1][j] * wc + fourier[2][j]) };
    let cuts_of = |s: f64, e: f64| -> Vec<f64> {
        if !skip {
            return Vec::new();
        }
        let mut cuts: Vec<f64> = Vec::new();
        for wc in [w0 - 2.0 * pad, w1 + 2.0 * pad] {
            cuts.extend(trig2_roots_to(&at_level(wc), s, e, true));
        }
        cuts.sort_by(|a, b| a.total_cmp(b));
        cuts
    };
    // Samples of one root branch over [s, e], refined until neighbours are hmax apart.
    // `cuts`: where either root passes just outside the face's v range; `ends`: where one is at
    // either end of it.
    let branch = |s: f64, e: f64, upper: bool, cuts: &[f64], ends: &[(f64, Vec<f64>)]| -> Option<Vec<(f64, f64)>> {
        // A sample: (u, w) and its point.
        let at = |u: f64| -> Option<((f64, f64), P3)> {
            let (sn, cs) = u.sin_cos();
            // At an end where the quadratic term vanishes one root is infinite, and the rounding
            // of a would decide on which side: the side it has inside the range.
            let at_zero = (u == s || u == e) && urange.is_some() && !linear && zero_side_on() && {
                let (a, b, _) = coef_sc(sn, cs);
                a.abs() < 1e-12 && b != 0.0
            };
            let node = (u == s || u == e) && nodes.contains(&u);
            let (lo, hi) = match if at_zero || node { None } else { roots_sc(sn, cs) } {
                Some(x) => x,
                None if at_zero => {
                    let (_, b, c) = coef_sc(sn, cs);
                    let y = -c / b;
                    // The other root is about -b / a.
                    if -b * a_sign > 0.0 { (y, 1e15 * scale) } else { (-1e15 * scale, y) }
                }
                // The turn at an end of the range, its discriminant below zero by rounding: the
                // double root. Without it the branch would end a step short of its tip.
                None if (tip_on() || node) && !linear && (u == s || u == e) => {
                    let (a, b, _) = coef_sc(sn, cs);
                    let w = -b / (2.0 * a);
                    if !w.is_finite() {
                        return None;
                    }
                    (w, w)
                }
                None => return None,
            };
            let w = if upper { hi } else { lo };
            let (p, d) = ruling_at(sn, cs);
            Some(((u, w), add(p, mul(d, w))))
        };
        // Base samples: uniform, plus (exact_breaks) every u where either root crosses the
        // face's v range ends w0 or w1 (roots of a trigonometric polynomial of degree 2), so that
        // between two base samples no root enters or leaves the range: a pair of samples both
        // beyond one end then holds no piece in the face, however coarse the base.
        let mut base: Vec<f64> = Vec::new();
        if exact_breaks_on() {
            let k = (((e - s) / (u1 - u0)) * 32.0).ceil().max(4.0) as usize;
            base.extend((0..=k).map(|i| s + (e - s) * i as f64 / k as f64));
            for wc in [w0, w1] {
                let q: [f64; 5] = std::array::from_fn(|j| fourier[0][j] * wc * wc + fourier[1][j] * wc + fourier[2][j]);
                base.extend(trig2_roots(&q, s, e));
            }
            base.sort_by(|a, b| a.partial_cmp(b).unwrap());
            base.dedup_by(|a, b| (*a - *b).abs() <= 1e-15 * (1.0 + b.abs()));
        } else {
            let k = (((e - s) / (u1 - u0)) * branch_n() as f64).ceil().max(4.0) as usize;
            base.extend((0..=k).map(|i| s + (e - s) * i as f64 / k as f64));
        }
        // Where the branch enters or leaves the face's v range, exactly: an interval between two
        // base samples that passes more of those places than its ends tell of (through the whole
        // range, or in and out again) gets them, and the middle between them, as samples.
        if !exact_breaks_on() && !linear && pass_through_on() {
            let mut brk: Vec<f64> = Vec::new();
            for (wc, us) in ends {
                // Of this sheet only: the other root meets the range's end there otherwise.
                brk.extend(us.iter().copied().filter(|&u| {
                    let (sn, cs) = u.sin_cos();
                    roots_sc(sn, cs).is_some_and(|(lo, hi)| {
                        let (x, y) = if upper { (hi, lo) } else { (lo, hi) };
                        (x - wc).abs() <= (y - wc).abs()
                    })
                }));
            }
            brk.sort_by(|a, b| a.total_cmp(b));
            let mut more: Vec<f64> = Vec::new();
            if !brk.is_empty() {
                let inside = |u: f64| at(u).is_some_and(|x| x.0 .1 >= w0 && x.0 .1 <= w1);
                for z in base.windows(2) {
                    let i0 = brk.partition_point(|&u| u <= z[0]);
                    let i1 = brk.partition_point(|&u| u < z[1]);
                    if i1 <= i0 || i1 - i0 <= (inside(z[0]) != inside(z[1])) as usize {
                        continue;
                    }
                    for k in i0..i1 {
                        more.push(brk[k]);
                        if k + 1 < i1 {
                            more.push(0.5 * (brk[k] + brk[k + 1]));
                        }
                    }
                }
            }
            if !more.is_empty() {
                base.extend(more);
                base.sort_by(|a, b| a.total_cmp(b));
            }
        }
        // Between two of the cuts a branch stays in the range or out of it. A stretch that is out
        // on one side at every eighth sample keeps its first and last: nothing between them could
        // end up in a piece.
        if skip && base.len() > 16 {
            let side = |u: f64| -> i8 {
                let (sn, cs) = u.sin_cos();
                match roots_sc(sn, cs) {
                    Some((lo, hi)) => {
                        let w = if upper { hi } else { lo };
                        if w < w0 - 2.0 * pad { -1 } else if w > w1 + 2.0 * pad { 1 } else { 0 }
                    }
                    None => 0,
                }
            };
            let mut kept: Vec<f64> = Vec::with_capacity(64);
            let mut a = 0;
            for c in cuts.iter().copied().chain(std::iter::once(f64::INFINITY)) {
                let b = a + base[a..].partition_point(|&u| u <= c);
                // Ends of the whole range are special to `at` (a turn, an asymptote).
                let (x, y) = (a.max(1), b.min(base.len() - 1));
                let out_there = y > x + 8 && {
                    let sd = side(base[x]);
                    sd != 0 && side(base[y - 1]) == sd && (x..y).step_by(8).all(|i| side(base[i]) == sd)
                };
                if out_there {
                    kept.extend_from_slice(&base[a..=x]);
                    kept.extend_from_slice(&base[y - 1..b]);
                } else {
                    kept.extend_from_slice(&base[a..b]);
                }
                a = b;
            }
            base = kept;
        }
        let mut out: Vec<(f64, f64)> = Vec::new();
        let mut prev: Option<((f64, f64), P3)> = None;
        let mut stack: Vec<(((f64, f64), P3), ((f64, f64), P3), u32)> = Vec::new();
        let mut seg: Vec<(f64, f64)> = Vec::new();
        for &u in &base {
            let Some(x) = at(u) else { continue };
            if let Some(pv) = prev {
                // Refine between pv and x.
                stack.clear();
                seg.clear();
                stack.push((pv, x, 0u32));
                while let Some((a, b, dpt)) = stack.pop() {
                    // Only where the branch can be in the face: both ends beyond the same end of
                    // the face's v range need no detail (that part is cut off below).
                    let away = (a.0 .1 < w0 && b.0 .1 < w0) || (a.0 .1 > w1 && b.0 .1 > w1);
                    if !away && dpt < 30 && dist(a.1, b.1) > hmax {
                        if out.len() + seg.len() + stack.len() > 200_000 {
                            return dbg("an intersection branch too long to sample");
                        }
                        if let Some(m) = at(0.5 * (a.0 .0 + b.0 .0)) {
                            stack.push((m, b, dpt + 1));
                            stack.push((a, m, dpt + 1));
                            continue;
                        }
                    }
                    seg.push(b.0);
                }
                out.extend(seg.iter().copied());
            } else {
                out.push(x.0);
            }
            prev = Some(x);
        }
        Some(out)
    };
    let mut comps: Vec<Vec<(f64, f64)>> = Vec::new();
    let mut closed_flags: Vec<bool> = Vec::new();
    for &(s, e, st, et) in &ivs {
        let cuts = cuts_of(s, e);
        let ends: Vec<(f64, Vec<f64>)> = if (skip && cuts.is_empty()) || linear || !pass_through_on() {
            Vec::new()
        } else {
            [w0, w1].map(|wc| (wc, trig2_roots(&at_level(wc), s, e))).into()
        };
        if linear {
            comps.push(branch(s, e, false, &cuts, &ends)?);
            closed_flags.push(false);
            continue;
        }
        let lo = branch(s, e, false, &cuts, &ends)?;
        let hi = branch(s, e, true, &cuts, &ends)?;
        if st && et {
            // A loop: lower forward, upper back.
            let mut l = lo;
            l.extend(hi.into_iter().rev().skip(1));
            if l.len() > 1 && l.first() == l.last() {
                l.pop();
            }
            comps.push(l);
            closed_flags.push(true);
        } else if st {
            let mut l: Vec<(f64, f64)> = hi.into_iter().rev().collect();
            l.extend(lo.into_iter().skip(1));
            comps.push(l);
            closed_flags.push(false);
        } else if et {
            let mut l = lo;
            l.extend(hi.into_iter().rev().skip(1));
            comps.push(l);
            closed_flags.push(false);
        } else {
            comps.push(lo);
            comps.push(hi);
            closed_flags.push(false);
            closed_flags.push(false);
        }
    }
    if linear && full && ivs.len() == 1 && wrap_all {
        if let Some(c) = comps.last_mut() {
            c.pop();
        }
        *closed_flags.last_mut().unwrap() = true;
    } else if wrap_all {
        // Both roots exist all round: two closed branches.
        for k in 0..comps.len() {
            comps[k].pop();
            closed_flags[k] = true;
        }
    }
    // Keep the samples inside the face's v range (and on valid nappes); a branch leaving it is
    // split there (outside the face, so no piece of the result lies there).
    let mut out: Vec<Comp> = Vec::new();
    for (c, closed) in comps.into_iter().zip(closed_flags) {
        let ok = |x: &(f64, f64)| x.1 >= w0 - pad && x.1 <= w1 + pad && on_nappe(ra, point(x.0, x.1), tau) && on_nappe(rb, point(x.0, x.1), tau);
        if c.iter().all(ok) {
            out.push(Comp { pts: c.iter().map(|&(u, w)| (point(u, w), [u, w], [0.0, 0.0])).collect(), closed });
            continue;
        }
        // Rotate a closed branch to start outside, then split into runs inside. A branch round
        // the whole turn of u keeps u continuous: the samples moved to the end gain a turn, and
        // the run that ends there exits towards the first sample (a turn on).
        let mut c = c;
        let mut close_to: Option<(f64, f64)> = None;
        if closed {
            let k = c.iter().position(|x| !ok(x)).unwrap();
            let n = c.len();
            let wraps = closed_fix() && full && n > 1 && (c[n - 1].0 - c[0].0).abs() > std::f64::consts::PI;
            c.rotate_left(k);
            if wraps {
                for x in c[n - k..].iter_mut() {
                    x.0 += TAU;
                }
            }
            if closed_fix() {
                close_to = Some((c[0].0 + if wraps { TAU } else { 0.0 }, c[0].1));
            }
        }
        // Where the branch leaves: bisection between a sample inside and one outside, each
        // step back on the branch: the lower or the upper root, whichever both samples are (at a
        // turn they are both); near a turn, where w runs steeply, the root nearest the
        // interpolated w can be the other one.
        let exit = |a: (f64, f64), b: (f64, f64)| -> Option<(f64, f64)> {
            let (mut x0, mut x1) = (a, b);
            let off = |x: (f64, f64)| roots(x.0).map(|(lo, hi)| ((lo - x.1).abs(), (hi - x.1).abs()));
            let upper = match (off(a), off(b)) {
                (Some(p), Some(q)) if sheet_on() => Some(p.1 + q.1 < p.0 + q.0),
                _ => None,
            };
            for _ in 0..60 {
                let m = (0.5 * (x0.0 + x1.0), 0.5 * (x0.1 + x1.1));
                let (lo, hi) = roots(m.0)?;
                let up = upper.unwrap_or((lo - m.1).abs() > (hi - m.1).abs());
                let m = (m.0, if up { hi } else { lo });
                if ok(&m) { x0 = m } else { x1 = m }
            }
            Some(x0)
        };
        let mut run: Vec<(f64, f64)> = Vec::new();
        let mut last: Option<(f64, f64)> = None;
        for x in c.into_iter().chain(close_to).chain(std::iter::once((f64::NAN, f64::NAN))) {
            if x.0.is_finite() && ok(&x) {
                if run.is_empty() {
                    if let Some(o) = last {
                        run.push(exit(x, o)?);
                    }
                }
                run.push(x);
            } else if !run.is_empty() {
                if x.0.is_finite() {
                    let e = exit(*run.last().unwrap(), x)?;
                    run.push(e);
                }
                out.push(Comp { pts: run.iter().map(|&(u, w)| (point(u, w), [u, w], [0.0, 0.0])).collect(), closed: false });
                run.clear();
            }
            if x.0.is_finite() {
                last = Some(x);
            }
        }
    }
    // Parameters on rb, continuous along each branch; every sample on both surfaces.
    for c in &mut out {
        let mut hint: Option<P2> = None;
        for x in &mut c.pts {
            // Near a double root the quadratic's roots lose half their digits: polish along the
            // ruling (a few Newton steps on the other surface's implicit form).
            if polish_on() && implicit(rb, x.0)?.abs() > 1e2 * tau {
                if let Some((p, d)) = ruling(ra, x.1[0]) {
                    let f = |w: f64| implicit(rb, add(p, mul(d, w))).unwrap_or(f64::NAN);
                    let mut w = x.1[1];
                    let h = 1e-7 * scale.max(1e-3);
                    for _ in 0..8 {
                        let fw = f(w);
                        if !(fw.abs() > 1e-2 * tau) {
                            break;
                        }
                        let df = (f(w + h) - f(w - h)) / (2.0 * h);
                        if !(df.abs() > 1e-6) {
                            break;
                        }
                        let step = fw / df;
                        if !(step.abs() < 1e-3 * scale) {
                            break;
                        }
                        w -= step;
                    }
                    if f(w).abs() < implicit(rb, x.0)?.abs() {
                        x.1[1] = w;
                        x.0 = add(p, mul(d, w));
                    }
                }
            }
            if crate::budget::debug_on() && (implicit(rb, x.0)?.abs() > 1e4 * tau || implicit(ra, x.0)?.abs() > 1e4 * tau) {
                eprintln!("ruling sample off: rb {:e} ra {:e} tau {tau:e} uw {:?}", implicit(rb, x.0)?, implicit(ra, x.0)?, x.1);
            }
            if implicit(rb, x.0)?.abs() > 1e4 * tau || implicit(ra, x.0)?.abs() > 1e4 * tau {
                return dbg("a ruling sample off the surfaces");
            }
            x.2 = rb.invert(x.0, hint);
            hint = Some(x.2);
        }
    }
    Some(out)
}

/// Nearest point of a sampled branch: distance and parameter (sample index plus fraction).
fn poly_param(c: &Comp, p: P3) -> (f64, f64) {
    let m = c.pts.len();
    let segs = if c.closed { m } else { m.saturating_sub(1) };
    let mut best = (f64::INFINITY, 0.0);
    if m == 1 {
        return (dist(c.pts[0].0, p), 0.0);
    }
    for i in 0..segs {
        let (a, b) = (c.pts[i].0, c.pts[(i + 1) % m].0);
        let ab = sub(b, a);
        let l2 = dot(ab, ab);
        let t = if l2 > 0.0 { (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
        let d = dist(p, add(a, mul(ab, t)));
        if d < best.0 {
            best = (d, i as f64 + t);
        }
    }
    best
}

/// The branch may pass a point more than once (a thread's flank continued past its border lies over
/// its next turn): the place where its parameters are those of the crossing on its own edge.
fn by_parameters(c: &Comp, p: P3, first: (f64, f64), near: f64, ev: &XEv, on: [(&Surface, &GBrep, usize); 2]) -> (f64, f64) {
    if ev.side > 1 || ev.edge == usize::MAX || first.0 > near {
        return first;
    }
    let (sf, g, f) = on[ev.side as usize];
    if !matches!(sf, Surface::Nurbs(_)) {
        return first;
    }
    let Some((_, a, b)) = g.edges[ev.edge].pcs.iter().find(|x| x.0 == f) else { return first };
    let own: Vec<P2> = std::iter::once(a).chain(b).map(|x| x.at(ev.t)).collect();
    let m = c.pts.len();
    let segs = if c.closed { m } else { m.saturating_sub(1) };
    let mut best = (f64::INFINITY, first);
    for i in 0..segs {
        let (x, y) = (&c.pts[i], &c.pts[(i + 1) % m]);
        let ab = sub(y.0, x.0);
        let l2 = dot(ab, ab);
        let t = if l2 > 0.0 { (dot(sub(p, x.0), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
        let d = dist(p, add(x.0, mul(ab, t)));
        if d > near {
            continue;
        }
        let (u, v) = if ev.side == 0 { (x.1, y.1) } else { (x.2, y.2) };
        let q = [u[0] + (v[0] - u[0]) * t, u[1] + (v[1] - u[1]) * t];
        let (_, su, sv) = sf.d1(own[0][0], own[0][1]);
        for o in &own {
            let part = |k: usize, w: Option<f64>| { let x = q[k] - o[k]; w.map_or(x, |w| x - w * (x / w).round()) };
            let off = part(0, sf.uperiod()).abs() * len(su) + part(1, sf.vperiod()).abs() * len(sv);
            // Neighbouring segments of one passage: the nearer one.
            if off + d < best.0 - 1e-9 {
                best = (off + d, (d, i as f64 + t));
            }
        }
    }
    best.1
}

/// Points no ray decides are put against a mesh of the solid (BZK_NO_MESH_CLASS: refused).
fn mesh_class_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_MESH_CLASS").is_none())
}

/// A box that surely holds a face: that of its edges and surface, and for a torus or a spline
/// (which rays can only miss) the whole surface's, a spline's from its poles.
fn ray_box(g: &GBrep, f: usize) -> (P3, P3) {
    let (mut lo, mut hi) = face_box(g, f);
    match &g.faces[f].surf {
        Surface::Torus(ax, a, r) => {
            let z = unit(ax.z);
            for k in 0..3 {
                let h = a.abs() * (1.0 - z[k] * z[k]).max(0.0).sqrt() + r.abs();
                lo[k] = lo[k].max(ax.o[k] - h);
                hi[k] = hi[k].min(ax.o[k] + h);
            }
        }
        Surface::Nurbs(ns) if ns.pw.iter().all(|q| q[3] > 0.0) => {
            for k in 0..3 {
                lo[k] = ns.pw.iter().fold(f64::INFINITY, |m, q| m.min(q[k] / q[3]));
                hi[k] = ns.pw.iter().fold(f64::NEG_INFINITY, |m, q| m.max(q[k] / q[3]));
            }
        }
        // Every ruling leaves the face through its boundary at both ends, so the face lies in
        // the convex hull of its edges.
        Surface::Extrusion(..) if free_ray_on() => {
            let mut b = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for &(e, _) in g.faces[f].wires.iter().flatten() {
                let Some((l, h)) = edge_box(&g.edges[e]) else { return (lo, hi) };
                for k in 0..3 {
                    b.0[k] = b.0[k].min(l[k]);
                    b.1[k] = b.1[k].max(h[k]);
                }
            }
            for k in 0..3 {
                lo[k] = lo[k].max(b.0[k]);
                hi[k] = hi[k].min(b.1[k]);
            }
        }
        // The same with the apex as the other end.
        Surface::Cone(..) if !crate::budget::env_on!("BZK_NO_CONE_BOX") => {
            let mut b = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for &(e, _) in g.faces[f].wires.iter().flatten() {
                let ed = &g.edges[e];
                let (l, h) = match (&ed.curve, edge_box(ed)) {
                    (_, Some(x)) => x,
                    (None, None) => (g.verts[ed.v0].p, g.verts[ed.v0].p),
                    _ => return (lo, hi),
                };
                for k in 0..3 {
                    b.0[k] = b.0[k].min(l[k]);
                    b.1[k] = b.1[k].max(h[k]);
                }
            }
            for k in 0..3 {
                lo[k] = lo[k].max(b.0[k]);
                hi[k] = hi[k].min(b.1[k]);
            }
        }
        // The turned profile's poles bound its radius and its extent along the axis.
        Surface::Revolution(c, o, z, ..) if free_ray_on() => {
            if let Some(Surface::Torus(ax, a, r)) = turned_arc(&g.faces[f].surf, 1.0) {
                for k in 0..3 {
                    let h = a * (1.0 - ax.z[k] * ax.z[k]).max(0.0).sqrt() + r;
                    lo[k] = lo[k].max(ax.o[k] - h);
                    hi[k] = hi[k].min(ax.o[k] + h);
                }
            }
            if let Curve::Nurbs(n) = &**c {
                if n.pw.iter().all(|q| q[3] > 0.0) {
                    let z = unit(*z);
                    let (mut r, mut h0, mut h1) = (0.0f64, f64::INFINITY, f64::NEG_INFINITY);
                    for q in &n.pw {
                        let v = sub([q[0] / q[3], q[1] / q[3], q[2] / q[3]], *o);
                        let h = dot(v, z);
                        r = r.max(len(sub(v, mul(z, h))));
                        h0 = h0.min(h);
                        h1 = h1.max(h);
                    }
                    for k in 0..3 {
                        let w = r * (1.0 - z[k] * z[k]).max(0.0).sqrt();
                        lo[k] = lo[k].max(o[k] + (h0 * z[k]).min(h1 * z[k]) - w);
                        hi[k] = hi[k].min(o[k] + (h0 * z[k]).max(h1 * z[k]) + w);
                    }
                }
            }
        }
        _ => {}
    }
    (lo, hi)
}

fn line_hits_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_LINE_HITS").is_none())
}

/// Point-in-solid by ray parity against the exact faces of a solid of planes, cylinders, cones
/// and spheres: along a ray each surface's quadric is a quadratic, and every hit is classified
/// against its face's boundary. A ray that passes near a face boundary, touches a surface or
/// starts on one is not trusted: up to seven directions are tried, then None.
pub(crate) struct RayClass<'a> {
    g: &'a GBrep,
    doms: Vec<std::cell::OnceCell<Option<FDom<'a>>>>,
    boxes: Vec<(P3, P3)>,
    /// The faces' surfaces in enclosing pieces.
    covers: Vec<std::cell::OnceCell<Option<crate::gfree::FaceCover>>>,
    mesh: std::cell::OnceCell<Option<crate::tess::Mesh>>,
    scale: f64,
}

impl<'a> RayClass<'a> {
    pub(crate) fn new(g: &'a GBrep, scale: f64) -> Option<RayClass<'a>> {
        for f in &g.faces {
            let quad = matches!(f.surf, Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Sphere(..));
            if !quad && !mesh_class_on() {
                return None;
            }
        }
        Some(RayClass { g, doms: (0..g.faces.len()).map(|_| std::cell::OnceCell::new()).collect(), boxes: (0..g.faces.len()).map(|f| ray_box(g, f)).collect(), covers: (0..g.faces.len()).map(|_| Default::default()).collect(), mesh: std::cell::OnceCell::new(), scale })
    }

    /// Whether p lies inside the solid: by rays, else against a mesh of the solid.
    pub(crate) fn inside(&self, p: P3) -> Option<bool> {
        self.inside_rays(p).or_else(|| if mesh_class_on() { self.inside_mesh(p) } else { None })
    }

    /// The winding number of a closed mesh of the solid about p, trusted only where p is farther
    /// from the mesh than five times its deflection (the solid's surface cannot pass p there).
    fn inside_mesh(&self, p: P3) -> Option<bool> {
        let defl = 1e-3 * self.scale;
        let m = self.mesh.get_or_init(|| crate::tess::tessellate(self.g, defl, 0.3).ok()).as_ref()?;
        let mut w = 0.0;
        for t in m.idx.chunks_exact(3) {
            let v = [0, 1, 2].map(|k| m.pos[t[k] as usize]);
            if crate::gbool::point_tri_dist(p, &v) < 5.0 * defl {
                return None;
            }
            let [a, b, c] = v.map(|q| sub(q, p));
            let (la, lb, lc) = (len(a), len(b), len(c));
            let num = dot(a, cross(b, c));
            let den = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
            w += 2.0 * num.atan2(den);
        }
        w /= 2.0 * TAU;
        // A closed mesh winds a whole number of times.
        if (w - w.round()).abs() > 1e-6 {
            return None;
        }
        match w.round() as i64 {
            0 => Some(false),
            1 => Some(true),
            _ => None,
        }
    }

    /// Whether the closed boundary's normals point out of the region it encloses (an outer
    /// shell; a void's point into it): by rays from both sides of a point inside a plane or
    /// quadric face, two faces agreeing. None where rays do not settle it.
    pub(crate) fn outward(&self) -> Option<bool> {
        let margin = 1e-5 * self.scale;
        let mut seen: Vec<bool> = Vec::new();
        let mut order: Vec<usize> = (0..self.g.faces.len()).filter(|&f| quadric(&self.g.faces[f].surf, [0.0; 3]).is_some()).collect();
        // The largest boxes first: a point well inside is likeliest there.
        order.sort_by(|&a, &b| dist(self.boxes[b].0, self.boxes[b].1).partial_cmp(&dist(self.boxes[a].0, self.boxes[a].1)).unwrap());
        for f in order.into_iter().take(24) {
            let face = &self.g.faces[f];
            let dom = self.doms[f].get_or_init(|| face_dom(self.g, f, 2e-4 * self.scale, Some(1e-6 * self.scale)));
            let Some(dom) = dom.as_ref() else { continue };
            let mut bx = [f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
            for q in dom.polys.iter().flatten() {
                bx = [bx[0].min(q[0]), bx[1].min(q[1]), bx[2].max(q[0]), bx[3].max(q[1])];
            }
            'pt: for i in 0..7 {
                for j in 0..7 {
                    let (a, b) = ((i as f64 + 0.47) / 7.0, (j as f64 + 0.53) / 7.0);
                    let uv = [bx[0] + (bx[2] - bx[0]) * a, bx[1] + (bx[3] - bx[1]) * b];
                    let p = face.surf.at(uv[0], uv[1]);
                    if dom.classify(&face.surf, p, 10.0 * margin).map(|r| r.0) != Some(true) {
                        continue;
                    }
                    let n = unit(face.surf.normal(uv[0], uv[1]));
                    let n = if face.rev { mul(n, -1.0) } else { n };
                    let (Some(back), Some(front)) = (self.inside_rays(sub(p, mul(n, margin))), self.inside_rays(add(p, mul(n, margin)))) else { continue };
                    if back != front {
                        seen.push(back);
                        break 'pt;
                    }
                }
            }
            if crate::budget::debug_on() {
                eprintln!("outward: face {f} of {}, seen {seen:?}", self.g.faces.len());
            }
            if seen.len() == 2 {
                return if seen[0] == seen[1] { Some(seen[0]) } else { None };
            }
        }
        None
    }

    pub(crate) fn inside_rays(&self, p: P3) -> Option<bool> {
        self.inside_dirs(p, false, None).or_else(|| if free_ray_on() { self.inside_dirs(p, true, None) } else { None })
    }

    /// As inside_rays, for a point known to be off the surface by more than a few times eps, however close to it: rays
    /// are given up only near edges as the solid's own accuracy has it.
    pub(crate) fn inside_near(&self, p: P3, eps: f64) -> Option<bool> {
        self.inside_rays(p).or_else(|| if crate::budget::env_on!("BZK_NO_INSIDE_NEAR") { None } else { self.inside_dirs(p, true, Some(eps)) })
    }

    /// By the first of a few fixed directions whose ray settles it. `free`: also rays that meet
    /// the boxes of faces with no closed form, cut with those as the edges are.
    fn inside_dirs(&self, p: P3, free: bool, eps: Option<f64>) -> Option<bool> {
        let tau = 1e-9 * self.scale.max(1.0);
        let margin = 1e-5 * self.scale;
        let near = eps.map_or(1e-6 * self.scale, |e| 10.0 * e);
        let locate = |dom: &FDom, s: &Surface, x: P3| match eps {
            Some(_) => dom.classify(s, x, margin).or_else(|| dom.classify_tight(s, x, self.scale)),
            None => dom.classify(s, x, margin),
        };
        // Fixed, irregular directions (reproducible).
        const DIRS: [[f64; 3]; 7] = [[0.5773, 0.6312, 0.5180], [-0.2871, 0.8013, -0.5248], [0.9127, -0.3061, 0.2706], [-0.6649, -0.4472, 0.5983], [0.1102, -0.7743, -0.6231], [-0.8517, 0.1729, -0.4946], [0.3810, 0.3326, -0.8627]];
        'dir: for d in DIRS {
            let d = unit(d);
            let mut count = 0usize;
            for (f, face) in self.g.faces.iter().enumerate() {
                // Ray against the face's box.
                let (lo, hi) = self.boxes[f];
                let (mut t0, mut t1) = (0.0f64, f64::INFINITY);
                for k in 0..3 {
                    if d[k].abs() < 1e-300 {
                        if p[k] < lo[k] - margin || p[k] > hi[k] + margin {
                            t1 = -1.0;
                        }
                        continue;
                    }
                    let (a, b) = ((lo[k] - margin - p[k]) / d[k], (hi[k] + margin - p[k]) / d[k]);
                    t0 = t0.max(a.min(b));
                    t1 = t1.min(a.max(b));
                }
                if t1 < t0 {
                    continue;
                }
                let s = &face.surf;
                // No closed form for this face: a direction whose ray misses its box may do.
                let Some(c) = quadric(s, p) else {
                    if !free || !t1.is_finite() {
                        continue 'dir;
                    }
                    let dom = self.doms[f].get_or_init(|| face_dom(self.g, f, 2e-4 * self.scale, Some(1e-6 * self.scale)));
                    let Some(dom) = dom.as_ref() else { continue 'dir };
                    if line_hits_on() {
                        // Every crossing, by enclosure: samples along the ray can step over two.
                        let cv = self.covers[f].get_or_init(|| uv_box(s, dom, 8e-4 * self.scale, self.scale).map(|(bx, tx)| crate::gfree::FaceCover::new(s, bx, tx)));
                        let Some(hits) = cv.as_ref().and_then(|cv| crate::gfree::line_hits(s, cv, p, d, t0, t1, self.scale)) else { continue 'dir };
                        for (t, _) in hits {
                            match locate(dom, s, add(p, mul(d, t))) {
                                Some((false, _)) => {}
                                Some((true, _)) if t > near => count += 1,
                                Some((true, _)) => return None, // on the surface
                                None => continue 'dir,
                            }
                        }
                        continue;
                    }
                    let line = Curve::Line { p, d };
                    let Some(roots) = edge_roots(&line, t0, t1, s, tau, self.scale, None, None, [0.0; 2]) else { continue 'dir };
                    for t in roots.into_iter().chain(TOUCH_T.with(|x| x.borrow().clone()).into_iter().map(|t| -t)) {
                        match locate(dom, s, line.at(t.abs())) {
                            Some((false, _)) => {}
                            Some((true, _)) if t > 0.0 => count += 1,
                            _ => continue 'dir,
                        }
                    }
                    continue;
                };
                let fp = quadric(s, add(p, d))?;
                let fm = quadric(s, sub(p, d))?;
                let (qa, qb) = (0.5 * (fp + fm) - c, 0.5 * (fp - fm));
                let mut roots: Vec<f64> = Vec::new();
                if matches!(s, Surface::Plane(_)) {
                    if qb.abs() < 1e-9 {
                        continue; // parallel: no crossing (on it is caught by the start test)
                    }
                    roots.push(-c / qb);
                } else {
                    let disc = qb * qb - 4.0 * qa * c;
                    if qa.abs() < 1e-12 {
                        continue 'dir; // along a ruling or an asymptote
                    }
                    if disc < 0.0 {
                        continue;
                    }
                    if disc.sqrt() / qa.abs() < near {
                        continue 'dir; // touching (two hits closer than 1e-6 x size)
                    }
                    let q = -0.5 * (qb + qb.signum() * disc.sqrt());
                    roots.push(q / qa);
                    if q != 0.0 {
                        roots.push(c / q);
                    }
                }
                for t in roots {
                    if t.abs() < near {
                        // On the surface: undecided unless clearly outside the face (a point of
                        // a contact plane beside the other solid's face there).
                        if coplanar_on() {
                            let dom = self.doms[f].get_or_init(|| face_dom(self.g, f, 2e-4 * self.scale, Some(1e-6 * self.scale)));
                            if let Some((false, _)) = locate(dom.as_ref()?, s, p) {
                                continue;
                            }
                        }
                        // Close to a round face, and still clearly off it (beside the line where a
                        // contact plane is tangent to it): the root counts as any other.
                        if matches!(s, Surface::Plane(_)) || implicit(s, p).is_none_or(|x| x.abs() < 10.0 * tau) || crate::budget::env_on!("BZK_NO_NEAR_ROUND") {
                            return None; // on the surface
                        }
                    }
                    if t < 0.0 {
                        continue;
                    }
                    let x = add(p, mul(d, t));
                    if !on_nappe(s, x, tau) {
                        continue;
                    }
                    let dom = self.doms[f].get_or_init(|| face_dom(self.g, f, 2e-4 * self.scale, Some(1e-6 * self.scale)));
                    match locate(dom.as_ref()?, s, x) {
                        None => continue 'dir,
                        Some((true, _)) => count += 1,
                        Some((false, _)) => {}
                    }
                }
            }
            return Some(count % 2 == 1);
        }
        None
    }
}

#[cfg(test)]
mod trig_root_tests {
    use super::{ruled_ssi_in, trig2_roots};
    use crate::geom::{Ax, Surface};
    /// Two equal cylinders 3 degrees apart: every branch runs from one end of the range of w to
    /// the other, also where one leaves it within a step of its turning point.
    #[test]
    fn ruled_branches_reach_their_ends() {
        let ra = Surface::Cyl(Ax { o: [-30.0, 23.0, -124.32088863926069], z: [0.0, 0.0, 1.0], x: [1.0, 0.0, 0.0], y: [0.0, 1.0, 0.0] }, 3.5);
        let rb = Surface::Cyl(
            Ax {
                o: [-39.54921673929793, 26.8778918698049, -112.93064890826264],
                z: [0.0548056223316316, -0.01857090625975865, 0.998324328663553],
                x: [0.9927772787222112, 0.1078777915565939, -0.05249435152273919],
                y: [-0.10672215615214768, 0.9939906958968797, 0.024349083281989668],
            },
            3.5,
        );
        for w1 in [140.0, 151.96241621298603, 154.0, 154.8] {
            let w0 = 96.67936106553535;
            let bx = [-4.712388986667873, w0, 1.5707963205117128, w1];
            let cs = ruled_ssi_in(&ra, &rb, bx, None, 1.77e-7, 177.0).unwrap();
            assert_eq!(cs.len(), 2);
            for c in &cs {
                let (a, b) = (c.pts[0].1[1], c.pts.last().unwrap().1[1]);
                assert!((a.min(b) - w0).abs() < 1e-3 && (a.max(b) - w1).abs() < 1e-3, "{a} to {b}, range {w0} to {w1}");
            }
        }
    }

    #[test]
    fn roots_of_known_polynomials() {
        // cos u - 0.5: roots pi/3, 5pi/3.
        let r = trig2_roots(&[-0.5, 1.0, 0.0, 0.0, 0.0], 0.0, std::f64::consts::TAU);
        assert_eq!(r.len(), 2, "{r:?}");
        assert!((r[0] - std::f64::consts::PI / 3.0).abs() < 1e-12);
        assert!((r[1] - 5.0 * std::f64::consts::PI / 3.0).abs() < 1e-12);
        // sin 2u + 0.3 cos u: four roots per turn at most; check each is a root.
        let k = [0.0, 0.3, 0.0, 0.0, 1.0];
        let r = trig2_roots(&k, -1.0, 6.0);
        let f = |u: f64| 0.3 * u.cos() + (2.0 * u).sin();
        assert!(!r.is_empty());
        for x in &r {
            assert!(f(*x).abs() < 1e-12, "{x} {}", f(*x));
        }
        // Count sign changes on a fine grid and compare.
        let n = 100000;
        let mut c = 0;
        for i in 0..n {
            let (a, b) = (-1.0 + 7.0 * i as f64 / n as f64, -1.0 + 7.0 * (i + 1) as f64 / n as f64);
            if (f(a) < 0.0) != (f(b) < 0.0) {
                c += 1;
            }
        }
        assert_eq!(r.len(), c, "{r:?}");
        // A double root: 1 - cos u at 0 (touch).
        let r = trig2_roots(&[1.0, -1.0, 0.0, 0.0, 0.0], -1.0, 1.0);
        assert!(!r.is_empty() && r.iter().all(|x| x.abs() < 1e-6), "{r:?}");
        // No root.
        assert!(trig2_roots(&[2.0, 1.0, 0.0, 0.5, 0.0], 0.0, 6.3).is_empty());
    }
}

#[test]
fn quick_trig_roots_are_the_same_roots() {
    let mut x = 0.37f64;
    let mut next = || { x = (x * 997.13 + 0.123).fract(); 2.0 * x - 1.0 };
    let mut found = 0;
    for _ in 0..20_000 {
        let k = [next(), next(), next(), next(), next()];
        let (a, b) = (trig2_roots(&k, -1.0, 5.0), trig2_roots_to(&k, -1.0, 5.0, true));
        assert_eq!(a.len(), b.len(), "{k:?}");
        for (p, q) in a.iter().zip(&b) {
            assert!((p - q).abs() < 1e-7, "{k:?} {p} {q}");
        }
        found += a.len();
    }
    assert!(found > 20_000);
}

#[test]
fn a_spline_off_a_cylinder_is_clear_and_one_through_it_is_not() {
    // A bicubic patch bulging as a cylinder of radius 1.01 does, near one of radius 1.
    let ax = Ax { o: [0.0; 3], x: [1.0, 0.0, 0.0], y: [0.0, 1.0, 0.0], z: [0.0, 0.0, 1.0] };
    let knots = |n: usize| crate::geom::Knots { k: [vec![0.0; 4], (1..n - 3).map(|i| i as f64 / (n - 3) as f64).collect(), vec![1.0; 4]].concat(), deg: 3 };
    let patch = |r: f64, tilt: f64| {
        let (nu, nv) = (9, 5);
        let mut pw = Vec::new();
        for i in 0..nu {
            for j in 0..nv {
                let (t, z) = (0.1 * i as f64, 0.25 * j as f64);
                let q = r + tilt * z;
                pw.push([q * t.cos(), q * t.sin(), z, 1.0]);
            }
        }
        NurbsS { ku: knots(nu), kv: knots(nv), pw, rational: false, uclosed: false, vclosed: false, patches: Default::default() }
    };
    let cyl = Surface::Cyl(ax, 1.0);
    let ns = patch(1.01, 0.0);
    // The bound by speeds needs cells of the size of the distance; this one parts it at once.
    assert!(spline_clear(&ns, &cyl, [0.1, 0.1, 0.2, 0.3], 1e-9));
    let ns = patch(0.99, 0.02);
    let mut clear = 0;
    for i in 0..20 {
        for j in 0..20 {
            let b = [i as f64 / 20.0, j as f64 / 20.0, (i + 1) as f64 / 20.0, (j + 1) as f64 / 20.0];
            if !spline_clear(&ns, &cyl, b, 1e-9) {
                continue;
            }
            clear += 1;
            let vals: Vec<f64> = (0..=8).flat_map(|k| (0..=8).map(move |l| (k, l))).map(|(k, l)| implicit(&cyl, ns.at(b[0] + (b[2] - b[0]) * k as f64 / 8.0, b[1] + (b[3] - b[1]) * l as f64 / 8.0)).unwrap()).collect();
            assert!(vals.iter().all(|x| *x > 0.0) || vals.iter().all(|x| *x < 0.0), "{b:?}");
        }
    }
    assert!((200..400).contains(&clear), "{clear}");
}

// ------------------------------------------------------------------ for the overlay (gbool/overlay.rs)

/// A face's boundary for point-in-face tests.
pub(crate) struct FaceDomain<'a> {
    d: FDom<'a>,
    s: &'a Surface,
    scale: f64,
    /// Its enclosures as `surfaces_meet` needs them, made once: a face meets many others.
    wide: std::cell::OnceCell<Option<crate::gfree::FaceCover>>,
}

impl<'a> FaceDomain<'a> {
    pub(crate) fn new(g: &'a GBrep, f: usize, scale: f64) -> Option<FaceDomain<'a>> {
        Some(FaceDomain { d: face_dom(g, f, 2e-4 * scale, Some(1e-6 * scale))?, s: &g.faces[f].surf, scale, wide: Default::default() })
    }
    /// Whether a curve keeps more than tol away from the face, where that is freeform. False also where it is not known.
    pub(crate) fn clear_of(&self, c: &Curve, t0: f64, t1: f64, tol: f64) -> bool {
        self.d.cover(self.s).is_some_and(|(x, _)| crate::gfree::clear_of(c, t0, t1, self.s, x, tol))
    }
    /// The parameters of a point on the face's surface, from others nearby: a search from there may end on
    /// the next turn of a thread, and one without them as well.
    pub(crate) fn foot(&self, p: P3, from: Option<P2>) -> P2 {
        let near = 1e-7 * self.scale;
        let off = |q: P2| dist(self.s.at(q[0], q[1]), p);
        let first = self.s.invert(p, from);
        if !matches!(self.s, Surface::Nurbs(_)) || off(first) <= near || crate::budget::env_on!("BZK_NO_FAR_FOOT") {
            return first;
        }
        let other = if from.is_some() { self.s.invert(p, None) } else { first };
        if off(other) <= near {
            return other;
        }
        let best = if off(other) < off(first) { other } else { first };
        self.d.cover(self.s).and_then(|(c, _)| crate::gfree::foot_within(self.s, c, p, off(best))).map_or(best, |x| x.0)
    }
    /// Whether p, on the face's surface, lies in the face, and its parameters in the range of the
    /// boundary's. None too close to the boundary to tell.
    pub(crate) fn holds(&self, p: P3) -> Option<(bool, P2)> {
        let near = || if crate::budget::env_on!("BZK_NO_TIGHTEST") { None } else { self.d.classify_tightest(self.s, p, self.scale) };
        self.d.classify(self.s, p, 1e-5 * self.scale).or_else(|| self.d.classify_tight(self.s, p, self.scale)).or_else(near)
    }
}

/// Where two elementary surfaces meet: whole curves, or branches known by exact samples over the
/// parameter box of either face. A curve along which they only touch is one of the curves; a
/// point in which they touch is left out.
pub(crate) enum Meet {
    Curves(Vec<Curve>),
    Branches(Vec<Comp>),
}

pub(crate) fn surfaces_meet<'a>(da: &FaceDomain<'a>, db: &FaceDomain<'a>, ba: (P3, P3), bb: (P3, P3), eps: f64, scale: f64) -> Result<Meet, String> {
    let old = NODES.with(|x| x.replace(true));
    let r = surfaces_meet_in(da, db, ba, bb, eps, scale);
    NODES.with(|x| x.set(old));
    r
}

fn note_pair(s: impl Fn() -> String) {
    if crate::budget::env_on!("BZK_DEBUG_PAIR") {
        eprintln!("{}", s());
    }
}

/// An extruded profile and its direction: an extrusion, or a spline surface that is one.
pub(crate) fn extruded(s: &Surface) -> Option<(Curve, P3)> {
    let n = match s {
        Surface::Extrusion(c, d) => return Some(((**c).clone(), unit(*d))),
        Surface::Nurbs(n) => n,
        _ => return None,
    };
    let at = |w: [f64; 4]| [w[0] / w[3], w[1] / w[3], w[2] / w[3]];
    let (nu, nv) = (n.ku.n(), n.kv.n());
    // Along the second parameter, or the first.
    for swap in [false, true] {
        let (k, m, kn) = if swap { (nv, nu, &n.kv) } else { (nu, nv, &n.ku) };
        let q = |i: usize, j: usize| n.pw[if swap { j * nv + i } else { i * nv + j }];
        let along = |i: usize, j: usize| sub(at(q(i, j)), at(q(i, 0)));
        let far = along(0, m - 1);
        let l = len(far);
        if !(l > 0.0) {
            continue;
        }
        let same = (0..k).all(|i| (0..m).all(|j| {
            let w = q(i, j);
            dist(along(i, j), along(0, j)) <= 1e-12 * (l + len(at(w))) && (w[3] - q(i, 0)[3]).abs() <= 1e-14 && len(cross(along(0, j), far)) <= 1e-12 * l * (l + len(at(w)))
        }));
        if same {
            let poles: Vec<P3> = (0..k).map(|i| at(q(i, 0))).collect();
            let ws: Vec<f64> = (0..k).map(|i| q(i, 0)[3]).collect();
            let (ks, ms) = kn.distinct();
            return Some((Curve::Nurbs(Shared::new(Nurbs::new(kn.deg, &poles, n.rational.then_some(&ws[..]), &ks, &ms))), mul(far, 1.0 / l)));
        }
    }
    None
}

/// Two profiles extruded in one direction: rulings through the points in which they cross or touch, seen along it.
fn walls_meet(sa: &Surface, sb: &Surface, ba: (P3, P3), bb: (P3, P3), eps: f64) -> Result<Option<Vec<Curve>>, String> {
    if crate::budget::env_on!("BZK_NO_WALLS_MEET") {
        return Ok(None);
    }
    let (Some((ca, d)), Some((cb, e))) = (extruded(sa), extruded(sb)) else { return Ok(None) };
    if len(cross(d, e)) * dist(ba.0, ba.1).max(dist(bb.0, bb.1)) > 0.01 * eps {
        return Ok(None);
    }
    let m = Motion { pt: &|p| madd(p, d, -dot(p, d)), dir: &|v| v };
    let mut cs = Vec::new();
    for c in [&ca, &cb] {
        let r = match c {
            Curve::Nurbs(_) => c.domain(),
            // Seen askew, a circle is none.
            Curve::Circle { ax, .. } | Curve::Ellipse { ax, .. } if len(cross(ax.z, d)) < 1e-12 => (0.0, TAU),
            _ => return Ok(None),
        };
        cs.push((c.moved(&m), r));
    }
    let [(fa, ta), (fb, tb)] = &cs[..] else { unreachable!() };
    // On each other for a stretch: not rulings.
    let on: Vec<bool> = (0..=64).map(|i| crate::gbool::overlay::near_curve(fb, tb.0, tb.1, fa.at(ta.0 + (ta.1 - ta.0) * i as f64 / 64.0)).0 <= eps).collect();
    if on.windows(2).any(|w| w[0] && w[1]) {
        return Ok(None);
    }
    let ps = crate::gbool::overlay::curves_meet(fa, *ta, fb, *tb, eps)?;
    Ok(Some(ps.into_iter().map(|(t, _)| Curve::Line { p: ca.at(t), d }).collect()))
}

/// A plane or cylinder along the direction in which a profile is extruded: rulings, through the points in which the
/// profile crosses it or touches it. Err where it all but touches.
fn along_rulings(p: &Surface, s: &Surface, ba: (P3, P3), bb: (P3, P3), eps: f64) -> Result<Option<Vec<Curve>>, String> {
    let z = match p {
        Surface::Plane(a) | Surface::Cyl(a, _) => a.z,
        _ => return Ok(None),
    };
    if !matches!(s, Surface::Nurbs(_) | Surface::Extrusion(..)) || crate::budget::env_on!("BZK_NO_RULINGS") {
        return Ok(None);
    }
    let Some((c, d)) = extruded(s) else { return Ok(None) };
    // Over the length of the faces it stays as good as along it.
    let long = dist(ba.0, ba.1).max(dist(bb.0, bb.1));
    let turn = if matches!(p, Surface::Plane(_)) { dot(z, d).abs() } else { len(cross(z, d)) };
    if turn * long > 0.01 * eps {
        return Ok(None);
    }
    let (t0, t1) = match c.period() {
        Some(w) if !matches!(c, Curve::Nurbs(_)) => (0.0, w),
        _ => c.domain(),
    };
    if !(t0.is_finite() && t1.is_finite()) {
        return Ok(None);
    }
    let g = |t: f64| implicit(p, c.at(t)).unwrap();
    let mut ks = match &c {
        Curve::Nurbs(n) => n.kn.distinct().0.into_iter().filter(|&t| t >= t0 && t <= t1).collect(),
        _ => vec![t0, t1],
    };
    ks.dedup();
    let per = if matches!(c, Curve::Nurbs(_)) { 16 } else { 64 };
    let mut ts = vec![t0];
    for w in ks.windows(2) {
        ts.extend((1..=per).map(|i| w[0] + (w[1] - w[0]) * i as f64 / per as f64));
    }
    let v: Vec<f64> = ts.iter().map(|&t| g(t)).collect();
    // Along it for a stretch: not rulings.
    if v.windows(3).any(|w| w.iter().all(|x| x.abs() <= eps)) {
        return Ok(None);
    }
    let mut on: Vec<f64> = Vec::new();
    let n = ts.len();
    for i in 0..n {
        if i + 1 < n && v[i] * v[i + 1] < 0.0 {
            let (mut a, mut b) = (ts[i], ts[i + 1]);
            for _ in 0..80 {
                let m = 0.5 * (a + b);
                if g(m) * v[i] > 0.0 { a = m } else { b = m }
            }
            on.push(0.5 * (a + b));
        }
        // The nearest place between crossings, the ends among them.
        let (l, h) = (i.saturating_sub(1), (i + 1).min(n - 1));
        if v[i].abs() > v[l].abs() || v[i].abs() > v[h].abs() || v[l] * v[i] < 0.0 || v[h] * v[i] < 0.0 {
            continue;
        }
        let (mut a, mut b) = (ts[l], ts[h]);
        for _ in 0..80 {
            let (x, y) = (a + 0.381_966 * (b - a), a + 0.618_034 * (b - a));
            if g(x).abs() <= g(y).abs() { b = y } else { a = x }
        }
        let t = if (i == 0 || i == n - 1) && v[i].abs() <= g(0.5 * (a + b)).abs() + 1e-3 * eps { ts[i] } else { 0.5 * (a + b) };
        let m = g(t).abs();
        if m <= 0.1 * eps {
            on.push(t);
        } else if m <= 10.0 * eps {
            return Err("overlay: a face all but touches another".into());
        }
    }
    on.sort_by(f64::total_cmp);
    // Crossings with hardly anything between them are one place in which they touch.
    let mut out: Vec<f64> = Vec::new();
    for t in on {
        match out.last_mut() {
            Some(x) if (1..8).all(|i| g(*x + (t - *x) * i as f64 / 8.0).abs() <= 0.1 * eps) => {
                if g(t).abs() < g(*x).abs() {
                    *x = t;
                }
            }
            _ => out.push(t),
        }
    }
    // The two ends of a closed profile are one place.
    if out.len() > 1 && dist(c.at(out[0]), c.at(out[out.len() - 1])) <= eps {
        out.pop();
    }
    Ok(Some(out.into_iter().map(|t| Curve::Line { p: c.at(t), d }).collect()))
}

/// A plane across an extruded spline: the spline moved along its direction into the plane.
fn across_wall(p: &Surface, s: &Surface) -> Option<Curve> {
    let Surface::Plane(pl) = p else { return None };
    let (c, d) = extruded(s)?;
    let k = dot(pl.z, d);
    if !matches!(c, Curve::Nurbs(_)) || k.abs() < 0.02 || crate::budget::env_on!("BZK_NO_ACROSS_WALL") {
        return None;
    }
    let onto = |q: P3| madd(q, d, -dot(sub(q, pl.o), pl.z) / k);
    Some(c.moved(&Motion { pt: &onto, dir: &|v| v }))
}

/// A plane across an extruded circle or ellipse: the profile moved along its direction into the plane.
fn across_rulings(p: &Surface, s: &Surface) -> Option<Curve> {
    let (Surface::Plane(pl), Surface::Extrusion(c, d)) = (p, s) else { return None };
    let (ax, a, b) = match &**c {
        Curve::Circle { ax, r } => (ax, *r, *r),
        Curve::Ellipse { ax, a, b } => (ax, *a, *b),
        _ => return None,
    };
    let k = dot(pl.z, *d);
    if k.abs() < 0.02 * len(*d) || crate::budget::env_on!("BZK_NO_ACROSS") {
        return None;
    }
    let onto = |v: P3| sub(v, mul(*d, dot(v, pl.z) / k));
    let o = add(pl.o, onto(sub(ax.o, pl.o)));
    // Two conjugate half diameters; the axes are where they are square to each other.
    let (u, v) = (onto(mul(ax.x, a)), onto(mul(ax.y, b)));
    let t = 0.5 * (2.0 * dot(u, v)).atan2(dot(u, u) - dot(v, v));
    let (x, y) = (add(mul(u, t.cos()), mul(v, t.sin())), sub(mul(v, t.cos()), mul(u, t.sin())));
    let (x, y) = if len(x) >= len(y) { (x, y) } else { (y, mul(x, -1.0)) };
    let (la, lb) = (len(x), len(y));
    if !(lb > 1e-9 * la) {
        return None;
    }
    let ax = Ax::new(o, unit(cross(x, y)), Some(mul(x, 1.0 / la)));
    Some(if la - lb < 1e-12 * la { Curve::Circle { ax, r: la } } else { Curve::Ellipse { ax, a: la, b: lb } })
}

/// Parallel cylinders that cross at a shallow angle: two lines, as long as these are far enough apart to be told from
/// the one along which the cylinders would touch, and known well enough from the coordinates.
fn shallow_cylinders(sa: &Surface, sb: &Surface, eps: f64) -> Option<Vec<Curve>> {
    let (Surface::Cyl(a, r1), Surface::Cyl(b, r2)) = (sa, sb) else { return None };
    if len(cross(a.z, b.z)) > 1e-12 || crate::budget::env_on!("BZK_NO_SHALLOW_CYL") {
        return None;
    }
    let q = sub(b.o, a.o);
    let q = sub(q, mul(a.z, dot(q, a.z)));
    let d = len(q);
    let (over, under) = (r1 + r2 - d, d - (r1 - r2).abs());
    if !(over > 0.0 && under > 0.0 && d > 1e2 * eps) {
        return None;
    }
    let n = mul(q, 1.0 / d);
    let x = 0.5 * (d + (r1 - r2) * (r1 + r2) / d);
    let y = ((r1 - x) * (r1 + x)).max(0.0).sqrt();
    // The coordinates' rounding, as far as it moves the lines sideways.
    let known = 1e-14 * (len(a.o) + len(b.o) + r1 + r2) * r1.max(*r2) / y;
    if !(y > 1e3 * eps && known < 0.1 * eps) {
        return None;
    }
    let m = cross(a.z, n);
    let f = add(a.o, mul(n, x));
    Some(vec![Curve::Line { p: add(f, mul(m, y)), d: a.z }, Curve::Line { p: sub(f, mul(m, y)), d: a.z }])
}

fn surfaces_meet_in<'a>(da: &FaceDomain<'a>, db: &FaceDomain<'a>, ba: (P3, P3), bb: (P3, P3), eps: f64, scale: f64) -> Result<Meet, String> {
    use Surface::*;
    let tau = 1e-9 * scale.max(1.0);
    let (sa, sb) = (da.s, db.s);
    // A plane as good as along a cylinder's axis, over the part where both are: along it.
    let c = mul(add([0, 1, 2].map(|k| ba.0[k].max(bb.0[k])), [0, 1, 2].map(|k| ba.1[k].min(bb.1[k]))), 0.5);
    let reach = dist(ba.0, ba.1).min(dist(bb.0, bb.1));
    let straight = |p: &Surface, q: &Surface| match (p, q) {
        (Plane(p), Cyl(a, _)) => {
            let k = dot(p.z, a.z);
            if k.abs() >= 1e-12 && k.abs() < 1e-3 {
                note_pair(|| format!("plane off a cylinder's axis by {k:e} over {reach}"));
            }
            (k.abs() >= 1e-12 && k.abs() * reach < 0.1 * eps).then(|| Plane(Ax::new(sub(c, mul(p.z, dot(sub(c, p.o), p.z))), unit(sub(p.z, mul(a.z, k))), Some(a.z))))
        }
        _ => None,
    };
    let (pa, pb) = (straight(sa, sb), straight(sb, sa));
    let (sa, sb) = (pa.as_ref().unwrap_or(sa), pb.as_ref().unwrap_or(sb));
    if let Some(c) = shallow_cylinders(sa, sb, eps) {
        return Ok(Meet::Curves(c));
    }
    if let Some(c) = walls_meet(sa, sb, ba, bb, eps)? {
        return Ok(Meet::Curves(c));
    }
    for (p, s) in [(sa, sb), (sb, sa)] {
        if let Some(c) = along_rulings(p, s, ba, bb, eps)? {
            return Ok(Meet::Curves(c));
        }
        if let (Some(c), true) = (across_wall(p, s), matches!(s, Extrusion(c, _) if matches!(**c, Curve::Nurbs(_))) || matches!(s, Nurbs(_))) {
            return Ok(Meet::Curves(vec![c]));
        }
        if let Some(c) = across_rulings(p, s) {
            return Ok(Meet::Curves(vec![c]));
        }
    }
    let old = PLANE_SAME.with(|x| x.replace(1e2));
    let r = ssi(sa, sb, tau);
    // Special positions (axes that cross, equal radii) met only as well as the solids are known.
    let r = match r {
        Ssi::Unsupported(w) => match ssi(sa, sb, 0.5 * eps) {
            Ssi::Curves(cs) if cs.iter().all(|c| !matches!(c, Curve::Line { .. }) && (0..16).all(|i| [sa, sb].iter().all(|s| implicit(s, c.at(TAU * i as f64 / 16.0)).is_some_and(|d| d.abs() <= eps)))) => Ssi::Curves(cs),
            _ => Ssi::Unsupported(w),
        },
        r => r,
    };
    PLANE_SAME.with(|x| x.set(old));
    let why = match r {
        Ssi::Curves(c) => return Ok(Meet::Curves(c)),
        Ssi::Unsupported(w) => w,
    };
    if [sa, sb].iter().any(|s| matches!(s, Nurbs(_) | Revolution(..))) {
        let (ta, tb) = (turned_arc(sa, scale), turned_arc(sb, scale));
        if ta.is_some() || tb.is_some() {
            let (ta, tb) = (ta.as_ref().unwrap_or(sa), tb.as_ref().unwrap_or(sb));
            if let Some(mut cs) = tube_going_on(ta, tb, eps) {
                for x in cs.iter_mut().flat_map(|c| c.pts.iter_mut()) {
                    (x.1, x.2) = (sa.invert(x.0, None), sb.invert(x.0, None));
                }
                return Ok(Meet::Branches(cs));
            }
            if let Some(c) = coaxial_torus(ta, tb, eps)? {
                return Ok(Meet::Curves(c));
            }
            if let ((Plane(p), Torus(a, rr, r)) | (Torus(a, rr, r), Plane(p)), false) = ((ta, tb), crate::budget::env_on!("BZK_NO_TURNED_CIRCLE")) {
                // Along the axis and at the widest circle: a point is all they share.
                if dot(p.z, a.z).abs() * (rr + r) <= 0.1 * eps && (dot(sub(p.o, a.o), p.z).abs() - (rr + r)).abs() <= 0.5 * eps {
                    return Ok(Meet::Curves(Vec::new()));
                }
                // Through the axis: the turned circle itself on either side.
                if dot(p.z, a.z).abs() * (rr + r) < tau && dot(sub(a.o, p.o), p.z).abs() < tau {
                    let e = unit(cross(p.z, a.z));
                    return Ok(Meet::Curves([1.0, -1.0].iter().map(|s| circle(madd(a.o, e, s * rr), p.z, Some(mul(e, *s)), *r)).collect()));
                }
            }
            match ssi(ta, tb, tau) {
                Ssi::Curves(c) => return Ok(Meet::Curves(c)),
                Ssi::Unsupported(w) => {
                    if let Some(c) = in_touching(w, ta, tb) {
                        return Ok(Meet::Curves(c));
                    }
                }
            }
        }
    }
    let touch = match (sa, sb) {
        (Plane(p), Torus(a, rr, r)) => at_equator(p, &da.d, (a, *rr, *r), &db.d, eps),
        (Torus(a, rr, r), Plane(p)) => at_equator(p, &db.d, (a, *rr, *r), &da.d, eps),
        _ => false,
    };
    if touch && !crate::budget::env_on!("BZK_NO_EQUATOR") {
        return Ok(Meet::Curves(Vec::new()));
    }
    if let Some(c) = in_touching(why, sa, sb) {
        return Ok(Meet::Curves(c));
    }
    if matches!(why, "torus against a surface of revolution" | "surfaces of revolution touching" | "surfaces of revolution nearly touching") && !crate::budget::env_on!("BZK_NO_COAX_TORUS") {
        if let Some(c) = coaxial_torus(sa, sb, eps)? {
            return Ok(Meet::Curves(c));
        }
    }
    if why.contains("coincident") || why.contains("touching") || why.contains("tangent") || why.contains("apex") || why.contains("nearly") {
        note_pair(|| format!("no section of {sa:?} within {ba:?} and {sb:?} within {bb:?}: {why}"));
        return Err(format!("overlay: {why}"));
    }
    let wpad = 8e-4 * scale;
    let pbox = |d: &FDom| d.polys.iter().flatten().fold([f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY], |b, x| [b[0].min(x[0]), b[1].min(x[1]), b[2].max(x[0]), b[3].max(x[1])]);
    let swapped = |mut cs: Vec<Comp>, swap: bool| {
        if swap {
            for x in cs.iter_mut().flat_map(|c| c.pts.iter_mut()) {
                std::mem::swap(&mut x.1, &mut x.2);
            }
        }
        Meet::Branches(cs)
    };
    let widened = |cb: [f64; 4], r: [f64; 2], full_v: bool| -> [f64; 4] {
        let (up, vp) = (wpad / r[0].max(1e-300), wpad / r[1]);
        let u = if cb[2] - cb[0] + 2.0 * up >= TAU { [cb[0], cb[0] + TAU] } else { [cb[0] - up, cb[2] + up] };
        let v = if full_v && cb[3] - cb[1] + 2.0 * vp >= TAU { [cb[1], cb[1] + TAU] } else { [cb[1] - vp, cb[3] + vp] };
        [u[0], v[0], u[1], v[1]]
    };
    if let Some(cs) = tube_going_on(sa, sb, eps) {
        return Ok(swapped(cs, matches!(sa, Torus(..))));
    }
    // By the rulings of a cylinder or cone, the thinner one first.
    let mut order: Vec<bool> = Vec::new();
    let thin = |s: &Surface| match s { Cyl(_, r) => *r, Cone(..) => 1e299, _ => f64::INFINITY };
    for swap in if thin(sb) < thin(sa) { [true, false] } else { [false, true] } {
        if matches!(if swap { sb } else { sa }, Cyl(..) | Cone(..)) {
            order.push(swap);
        }
    }
    for swap in order {
        let (rs, os, dm, ob) = if swap { (sb, sa, &db.d, ba) } else { (sa, sb, &da.d, bb) };
        if implicit(os, [0.0; 3]).is_none() || matches!(os, Torus(..)) {
            continue;
        }
        let cb = pbox(dm);
        let rmin = match rs {
            Cyl(_, r) => *r,
            Cone(_, r, al) => (r + (cb[1] - wpad) * al.sin()).abs().min((r + (cb[3] + wpad) * al.sin()).abs()),
            _ => 0.0,
        };
        let bx = if rmin > 1e-2 * scale || matches!(rs, Cyl(..)) { widened(cb, [rmin, 1.0], false) } else { pbox(dm.finest().ok_or("overlay: no parameter box")?) };
        // The frame's origin near the face: far from it the rulings' equation loses its digits.
        let wm = 0.5 * (bx[1] + bx[3]);
        let (near, off) = match if wm.abs() > 4.0 * (bx[3] - bx[1]) + 1e-3 * scale { shift_v(rs, wm) } else { None } {
            Some(s) => (s, wm),
            None => (rs.clone(), 0.0),
        };
        if let Some(mut cs) = ruled_ssi(&near, os, [bx[0], bx[1] - off, bx[2], bx[3] - off], Some(ob), tau, scale) {
            for x in cs.iter_mut().flat_map(|c| c.pts.iter_mut()) {
                x.1[1] += off;
            }
            return Ok(swapped(cs, swap));
        }
    }
    for swap in [false, true] {
        let (ts, os, dm) = if swap { (sb, sa, &db.d) } else { (sa, sb, &da.d) };
        if let Torus(_, rr, r) = ts {
            if let Some(cs) = crate::gfamily::torus_ssi(ts, os, widened(pbox(dm), [rr - r, *r], true), tau, scale) {
                return Ok(swapped(cs, swap));
            }
        }
    }
    let cover = |d: &FaceDomain| uv_box(d.s, &d.d, wpad, scale).map(|(bx, tx)| crate::gfree::FaceCover::new(d.s, bx, tx));
    let (ca, cb) = (da.wide.get_or_init(|| cover(da)), db.wide.get_or_init(|| cover(db)));
    if let (Some(ca), Some(cb)) = (ca, cb) {
        if let Some(cs) = crate::gfree::free_ssi(sa, sb, ca, cb, false, tau, scale) {
            return Ok(Meet::Branches(cs));
        }
    }
    note_pair(|| format!("no section of {sa:?} within {ba:?} and {sb:?} within {bb:?}"));
    Err(format!("overlay: {why}"))
}

/// A cylinder that goes on from a torus' tube, touching it along the circle c between them: that
/// circle in two halves, and the curve in which they meet besides, which crosses it at the top and
/// the bottom. With the tube's radius r, its middle's R and x along the cylinder from c, the points
/// off the circle are as far beyond the middle of one as they are within that of the other:
/// y = R - x² / 4R. Parameters on the cylinder first.
fn tube_going_on(sa: &Surface, sb: &Surface, eps: f64) -> Option<Vec<Comp>> {
    let (cyl, c, q, tor, a, big, r) = match (sa, sb) {
        (Surface::Cyl(c, q), Surface::Torus(a, big, r)) => (sa, c, *q, sb, a, *big, *r),
        (Surface::Torus(a, big, r), Surface::Cyl(c, q)) => (sb, c, *q, sa, a, *big, *r),
        _ => return None,
    };
    if (q - r).abs() > 0.5 * eps || dot(a.z, c.z).abs() * (big + r) > 0.1 * eps || crate::budget::env_on!("BZK_NO_TUBE_ON") {
        return None;
    }
    // The cylinder's axis: where it comes nearest the torus' axis, and how far off.
    let m = sub(madd(c.o, c.z, dot(sub(a.o, c.o), c.z)), a.o);
    let up = dot(m, a.z);
    let y = sub(m, mul(a.z, up));
    if up.abs() > 0.5 * eps || (len(y) - big).abs() > 0.5 * eps {
        return None;
    }
    let y = unit(y);
    let x = cross(y, a.z);
    let at = |u: f64, v: f64, w: f64| add(a.o, add(mul(x, u), add(mul(y, v), mul(a.z, w))));
    let n = 64;
    let mut out = Vec::new();
    for side in [1.0, -1.0] {
        for off in [false, true] {
            let mut pts: Vec<(P3, P2, P2)> = Vec::with_capacity(n + 1);
            for i in 0..=n {
                let s = 0.5 * std::f64::consts::PI * i as f64 / n as f64;
                let t = std::f64::consts::PI * s.sin().powi(2);
                // Exactly at the top and the bottom.
                let (sn, cs) = if i == n { (0.0, -1.0) } else { t.sin_cos() };
                let p = if off { at(side * (4.0 * big * r * sn).sqrt(), big - r * sn, r * cs) } else { at(0.0, big + side * r * sn, r * cs) };
                let (u, v) = match pts.last() {
                    Some(l) => (cyl.invert(p, Some(l.1)), tor.invert(p, Some(l.2))),
                    None => (cyl.invert(p, None), tor.invert(p, None)),
                };
                pts.push((p, u, v));
            }
            out.push(Comp { pts, closed: false });
        }
    }
    Some(out)
}

/// The curve in which two surfaces only touch, by why `ssi` refused them (none for a point), or
/// a very long ellipse.
fn in_touching(why: &str, sa: &Surface, sb: &Surface) -> Option<Vec<Curve>> {
    use Surface::*;
    let line = |p: P3, d: P3| Some(vec![Curve::Line { p, d }]);
    match (why, sa, sb) {
        ("plane tangent to a cylinder", Plane(p), Cyl(a, _)) | ("plane tangent to a cylinder", Cyl(a, _), Plane(p)) => return line(sub(a.o, mul(p.z, dot(sub(a.o, p.o), p.z))), a.z),
        ("parallel cylinders touching", Cyl(a, r1), Cyl(b, r2)) => {
            let q = sub(b.o, a.o);
            let n = unit(sub(q, mul(a.z, dot(q, a.z))));
            // Outside each other, else one inside the other: on the side of the smaller one's axis.
            let off = len(sub(q, mul(a.z, dot(q, a.z))));
            let k = if off > r1.max(*r2) || r1 > r2 { *r1 } else { -*r1 };
            return line(add(a.o, mul(n, k)), a.z);
        }
        ("plane tangent to a torus", Plane(p), Torus(a, rr, _)) | ("plane tangent to a torus", Torus(a, rr, _), Plane(p)) => {
            let t = dot(sub(p.o, a.o), p.z) / dot(p.z, a.z);
            return Some(vec![circle(add(a.o, mul(a.z, t)), a.z, Some(a.x), *rr)]);
        }
        ("plane tangent to a cone", Plane(p), Cone(a, r, al)) | ("plane tangent to a cone", Cone(a, r, al), Plane(p)) => {
            // The ruling furthest to the plane's side, or furthest against it.
            let (sn, cs) = al.sin_cos();
            let out = unit(sub(p.z, mul(a.z, dot(p.z, a.z))));
            let d = [1.0, -1.0].map(|k| unit(add(mul(a.z, cs), mul(out, k * sn))));
            let d = if dot(d[0], p.z).abs() < dot(d[1], p.z).abs() { d[0] } else { d[1] };
            return line(madd(madd(a.o, a.z, -r / al.tan()), d, r / sn), d);
        }
        ("plane nearly parallel to a cylinder", Plane(p), Cyl(a, r)) | ("plane nearly parallel to a cylinder", Cyl(a, r), Plane(p)) if dot(p.z, a.z).abs() > if crate::budget::env_on!("BZK_NO_LONG_ELLIPSE") { 1e-5 } else { r / 3e7 } => {
            // A very long ellipse.
            let k = dot(p.z, a.z);
            let o = add(a.o, mul(a.z, dot(sub(p.o, a.o), p.z) / k));
            let m = unit(cross(a.z, p.z));
            let x = cross(p.z, m);
            return Some(vec![Curve::Ellipse { ax: Ax { o, z: p.z, x, y: cross(p.z, x) }, a: r / k.abs(), b: *r }]);
        }
        ("plane nearly parallel to a cylinder", Plane(p), Cyl(a, r)) | ("plane nearly parallel to a cylinder", Cyl(a, r), Plane(p)) if !crate::budget::env_on!("BZK_NO_TILTED_RULING") => {
            // Next to no tilt: straight as far as a body reaches, but not along the axis.
            let d = dot(sub(a.o, p.o), p.z);
            if d.abs() > r * (1.0 + 1e-3) {
                return Some(Vec::new());
            }
            let w = (r * r - d * d).max(0.0).sqrt();
            if w > 0.05 * r {
                let m = unit(cross(a.z, p.z));
                return Some(
                    [w, -w]
                        .map(|w| {
                            let q = madd(madd(a.o, p.z, -d), m, w);
                            let l = unit(cross(p.z, sub(q, a.o)));
                            Curve::Line { p: q, d: if dot(l, a.z) < 0.0 { mul(l, -1.0) } else { l } }
                        })
                        .to_vec(),
                );
            }
        }
        ("plane tangent to a sphere" | "spheres touching" | "plane through a cone's apex", ..) => return Some(Vec::new()),
        _ => {}
    }
    None
}

/// The sphere or torus of a spline patch that is an arc turned about an axis: the blend's surface
/// where its tube reaches over the axis, which has no torus of its own in the formats.
pub(crate) fn turned_arc(s: &Surface, scale: f64) -> Option<Surface> {
    if let (Surface::Revolution(c, o, z), false) = (s, crate::budget::env_on!("BZK_NO_TURNED_CIRCLE")) {
        let Curve::Circle { ax, r } = &**c else { return None };
        let q = sub(ax.o, *o);
        let h = dot(q, *z);
        if dot(ax.z, *z).abs() * r > 1e-10 * scale || dot(q, ax.z).abs() > 1e-10 * scale {
            return None;
        }
        let big = len(sub(q, mul(*z, h)));
        let a = Ax::new(madd(*o, *z, h), *z, None);
        return Some(if big < 1e-10 * scale { Surface::Sphere(a, *r) } else { Surface::Torus(a, big, *r) });
    }
    let Surface::Nurbs(n) = s else { return None };
    if n.ku.deg != 2 || n.kv.deg != 2 || !n.rational || crate::budget::env_on!("BZK_NO_TURNED_ARC") {
        return None;
    }
    let ends = |k: &Knots| (k.k[0], k.k[k.k.len() - 1]);
    let ((u0, u1), (v0, v1)) = (ends(&n.ku), ends(&n.kv));
    // Centre and normal of the circle through three points.
    let round = |a: P3, b: P3, c: P3| -> Option<(P3, P3)> {
        let (x, y) = (sub(b, a), sub(c, a));
        let w = cross(x, y);
        let ww = dot(w, w);
        if ww < 1e-6 * dot(x, x) * dot(y, y) || ww == 0.0 {
            return None;
        }
        let o = add(a, mul(add(mul(cross(y, w), dot(x, x)), mul(cross(w, x), dot(y, y))), 0.5 / ww));
        Some((o, mul(w, 1.0 / ww.sqrt())))
    };
    for along_u in [true, false] {
        // Turned by t in 0..1, at x in 0..1 along the arc.
        let at = |t: f64, x: f64| {
            let (u, v) = if along_u { (t, x) } else { (x, t) };
            s.at(u0 + (u1 - u0) * u, v0 + (v1 - v0) * v)
        };
        // About the axis of its widest circle.
        let Some((o, z, wide)) = [0.0, 0.5, 1.0].iter().filter_map(|&x| round(at(0.0, x), at(0.5, x), at(1.0, x)).map(|(o, z)| (o, z, dist(o, at(0.0, x))))).max_by(|a, b| a.2.total_cmp(&b.2)) else { continue };
        if wide < 1e-6 * scale {
            continue;
        }
        let flat = |p: P3| {
            let d = sub(p, o);
            let h = dot(d, z);
            (len(sub(d, mul(z, h))), h)
        };
        // The arc in the half plane, as points of the plane z = 0.
        let q = [0.0, 0.5, 1.0].map(|x| { let (a, b) = flat(at(0.0, x)); [a, b, 0.0] });
        let Some((c, _)) = round(q[0], q[1], q[2]) else { continue };
        let r = dist(c, q[0]);
        let ok = (0..=6).all(|i| (0..=6).all(|j| {
            let (a, b) = flat(at(i as f64 / 6.0, j as f64 / 6.0));
            ((a - c[0]).hypot(b - c[1]) - r).abs() < 1e-10 * scale
        }));
        if !ok || c[0] < -1e-10 * scale {
            continue;
        }
        let ax = Ax::new(add(o, mul(z, c[1])), z, None);
        return Some(if c[0] < 1e-10 * scale { Surface::Sphere(ax, r) } else { Surface::Torus(ax, c[0], r) });
    }
    None
}

/// Whether a plane along a torus' axis touches it at an equator and the two faces have nothing else
/// in common: at the outer one that is all there is; from the point at the inner one two branches
/// go out to either side, which do not matter where the faces lie on different sides.
fn at_equator(p: &Ax, dp: &FDom, (a, rr, r): (&Ax, f64, f64), dt: &FDom, eps: f64) -> bool {
    if rr <= r || dot(p.z, a.z).abs() * (rr + r) > 0.1 * eps {
        return false;
    }
    let h = dot(sub(p.o, a.o), p.z);
    if (h.abs() - (rr + r)).abs() <= 0.5 * eps {
        return true;
    }
    if (h.abs() - (rr - r)).abs() > 0.5 * eps {
        return false;
    }
    let out = mul(p.z, h.signum());
    let e = unit(cross(a.z, out));
    // Along e from the point: the plane's face, and the turn of the torus' face about the axis.
    let ends = |x: &mut dyn Iterator<Item = f64>| x.fold((f64::INFINITY, f64::NEG_INFINITY), |b, x| (b.0.min(x), b.1.max(x)));
    let flat = ends(&mut dp.polys.iter().flatten().map(|q| dot(sub(add(p.o, add(mul(p.x, q[0]), mul(p.y, q[1]))), a.o), e)));
    let turn = ends(&mut dt.polys.iter().flatten().map(|q| q[0]));
    let ut = dot(out, a.y).atan2(dot(out, a.x));
    let slack = eps / (rr - r);
    let mid = 0.5 * (turn.0 + turn.1) - ut;
    let mid = mid - TAU * (mid / TAU).round();
    let half = 0.5 * (turn.1 - turn.0);
    let after = mid - half >= -slack && mid + half <= std::f64::consts::PI + slack;
    let before = mid + half <= slack && mid - half >= -std::f64::consts::PI - slack;
    (after && flat.1 <= eps) || (before && flat.0 >= -eps)
}

/// The circles in which a torus and another surface of revolution about its axis cross, where they lie on both as
/// exactly as anything does. None where the two touch.
fn rings(sa: &Surface, sb: &Surface, tau: f64) -> Option<Vec<Curve>> {
    if crate::budget::env_on!("BZK_NO_RINGS") {
        return None;
    }
    let cs = coaxial_torus(sa, sb, 1e2 * tau).ok()??;
    let on = |c: &Curve| (0..4).all(|k| [sa, sb].iter().all(|s| {
        let p = c.at(TAU * k as f64 / 4.0);
        let q = s.invert(p, None);
        dist(s.at(q[0], q[1]), p) <= 10.0 * tau
    }));
    (cs.len() != 1 && cs.iter().all(on)).then_some(cs)
}

/// The circles in which a torus meets a surface of revolution about its axis: where the outlines of
/// the two meet in a half plane through it, a line or a circle each. Where those touch, one circle.
fn coaxial_torus(sa: &Surface, sb: &Surface, eps: f64) -> Result<Option<Vec<Curve>>, String> {
    use Surface::*;
    let (ax, rr, r, other) = match (sa, sb) {
        (Torus(a, rr, r), o) | (o, Torus(a, rr, r)) => (*a, *rr, *r, o),
        // A sphere on the axis is one whose circle has its centre there.
        (Sphere(a, r), o @ (Cyl(b, _) | Cone(b, ..))) | (o @ (Cyl(b, _) | Cone(b, ..)), Sphere(a, r)) => {
            let q = sub(a.o, b.o);
            if len(sub(q, mul(b.z, dot(q, b.z)))) > 0.1 * eps {
                return Ok(None);
            }
            (Ax { o: a.o, ..*b }, 0.0, *r, o)
        }
        _ => return Ok(None),
    };
    let ax = &ax;
    // In (distance from the axis, height): the torus' circle about (rr, 0).
    let h = |p: P3| dot(sub(p, ax.o), ax.z);
    let near = |d: f64| -> Result<Option<bool>, String> {
        // Apart, touching, or crossing.
        if d.abs() <= 3.0 * eps { Ok(None) } else if d.abs() < 30.0 * eps { Err("overlay: a torus nearly touches".into()) } else { Ok(Some(d < 0.0)) }
    };
    let on = |foot: [f64; 2], along: [f64; 2], d: f64| -> Result<Vec<[f64; 2]>, String> {
        // d: how much farther than r the foot is from the torus' centre.
        let half = |at: f64| ((r - at) * (r + at)).max(0.0).sqrt();
        Ok(match near(d)? {
            None => vec![foot],
            Some(false) => vec![],
            Some(true) => [-1.0, 1.0].map(|k| { let w = k * half(r + d); [foot[0] + along[0] * w, foot[1] + along[1] * w] }).to_vec(),
        })
    };
    let ps = match other {
        Cyl(a, r2) => {
            if len(cross(a.z, ax.z)) > 1e-9 {
                return Ok(None);
            }
            on([*r2, 0.0], [0.0, 1.0], (r2 - rr).abs() - r)?
        }
        Cone(a, r2, al) => {
            // The outline runs along (sin, cos) from (r2, height of the origin).
            let (sn, cs) = al.sin_cos();
            let (d, o) = ([sn, cs * dot(a.z, ax.z).signum()], [*r2, h(a.o)]);
            let t = (rr - o[0]) * d[0] - o[1] * d[1];
            let foot = [o[0] + t * d[0], o[1] + t * d[1]];
            on(foot, d, (foot[0] - rr).hypot(foot[1]) - r)?
        }
        Sphere(..) | Torus(..) => {
            let (c, r2) = match other {
                Sphere(a, r2) => ([0.0, h(a.o)], *r2),
                Torus(a, q, r2) => ([*q, h(a.o)], *r2),
                _ => unreachable!(),
            };
            let v = [c[0] - rr, c[1]];
            let l = v[0].hypot(v[1]);
            if l <= 30.0 * eps {
                return Ok(None);
            }
            let u = [v[0] / l, v[1] / l];
            // From outside, or one within the other.
            let at = |x: f64| [rr + u[0] * x, u[1] * x];
            if near(l - r - r2)?.is_none() {
                vec![at(r)]
            } else if near(l - (r - r2).abs())?.is_none() {
                vec![at(if r > r2 { r } else { -r })]
            } else if l > r + r2 || l < (r - r2).abs() {
                vec![]
            } else {
                let x = (l * l + r * r - r2 * r2) / (2.0 * l);
                let w = ((r - x) * (r + x)).max(0.0).sqrt();
                let f = at(x);
                vec![[f[0] - u[1] * w, f[1] + u[0] * w], [f[0] + u[1] * w, f[1] - u[0] * w]]
            }
        }
        _ => return Ok(None),
    };
    if ps.iter().any(|q| q[0].abs() <= 30.0 * eps) {
        return Err("overlay: a torus meets its axis".into());
    }
    Ok(Some(ps.into_iter().filter(|q| q[0] > 0.0).map(|q| circle(madd(ax.o, ax.z, q[1]), ax.z, Some(ax.x), q[0])).collect()))
}

/// The signed distance of p from an elementary surface.
pub(crate) fn off_surface(s: &Surface, p: P3) -> Option<f64> {
    implicit(s, p)
}

/// The box of an edge, and of a face.
pub(crate) fn box_of_edge(e: &crate::gbrep::GEdge) -> Option<(P3, P3)> {
    edge_box(e)
}

pub(crate) fn box_of_face(g: &GBrep, f: usize) -> (P3, P3) {
    ray_box(g, f)
}
