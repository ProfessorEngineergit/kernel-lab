//! On a planar or linearly ruled face each Cartesian coordinate is
//! affine along a ruling. Its extrema occur on the trimmed boundary.
use bzk::gbrep::*;
use bzk::geom::*;
use std::f64::consts::{PI, TAU};

pub(super) fn analytic(g: &GBrep) -> Option<(P3, P3)> {
    if let Some((_, _, c, d)) = crate::measure::round_solid(g) {
        return Some((sub(c, d), add(c, d)));
    }
    if g.faces.is_empty()
        || !g.faces.iter().all(|f| {
            matches!(
                f.surf,
                Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Extrusion(..)
            )
        })
    {
        return None;
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut include = |p: P3| {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    };
    for v in &g.verts {
        include(v.p)
    }
    for e in &g.edges {
        let Some(c) = &e.curve else { continue };
        let (a, b) = (e.t0.min(e.t1), e.t0.max(e.t1));
        include(c.at(a));
        include(c.at(b));
        match c {
            Curve::Line { .. } => {}
            Curve::Circle { ax, r } => conic(ax, *r, *r, a, b, &mut include),
            Curve::Ellipse {
                ax,
                a: major,
                b: minor,
            } => conic(ax, *major, *minor, a, b, &mut include),
            Curve::Nurbs(n) if !n.rational && !n.periodic && n.kn.deg <= 3 => {
                let (l, r) = n.kn.domain();
                if a < l || b > r {
                    return None;
                }
                for pair in n.kn.k.windows(2) {
                    let (u, v) = (a.max(pair[0]), b.min(pair[1]));
                    if u < v {
                        include(c.at(u));
                        include(c.at(v));
                        stationary(c, u, v, &mut include);
                    }
                }
            }
            _ => return None,
        }
    }
    lo.iter()
        .chain(&hi)
        .all(|x| x.is_finite())
        .then_some((lo, hi))
}

fn conic(ax: &Ax, major: f64, minor: f64, start: f64, end: f64, include: &mut impl FnMut(P3)) {
    for k in 0..3 {
        let phase = (minor * ax.y[k]).atan2(major * ax.x[k]);
        for t in [phase, phase + PI] {
            if (t - start).rem_euclid(TAU) <= end - start {
                let (sin, cos) = t.sin_cos();
                include(madd(madd(ax.o, ax.x, major * cos), ax.y, minor * sin));
            }
        }
    }
}

// On a polynomial span through degree three the derivative is quadratic.
// Sample inside the span to avoid taking the next span's derivative at
// repeated knots. In the local variable x the samples lie at -1, 0, 1.
fn stationary(c: &Curve, u: f64, v: f64, include: &mut impl FnMut(P3)) {
    let h = (v - u) / 4.;
    let mid = u + 2. * h;
    let [l, m, r] = [mid - h, mid, mid + h].map(|t| c.d1(t).1);
    let mut root = |x: f64| {
        if x.abs() < 2. {
            include(c.at(mid + h * x))
        }
    };
    for k in 0..3 {
        let a = 0.5 * (l[k] + r[k]) - m[k];
        let b = 0.5 * (r[k] - l[k]);
        let d = b * b - 4. * a * m[k];
        if a == 0. {
            if b != 0. {
                root(-m[k] / b)
            }
        } else if d >= 0. {
            let q = -0.5 * (b + d.sqrt().copysign(b));
            root(q / a);
            if q != 0. {
                root(m[k] / q)
            }
        }
    }
}
