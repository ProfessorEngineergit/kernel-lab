//! Mirrored and scaled solids. Every surface and curve keeps its kind and its parameters, up to a
//! factor or a sign, so the parameter curves carry over exactly. A stretch that differs between
//! the axes turns round surfaces into swept ellipses or splines (see `stretched`).

use crate::gbrep::*;
use crate::geom::*;
use std::f64::consts::TAU;

type R<T> = Result<T, String>;

fn mapped_pc(pc: &PCurve, dt: f64, su: (f64, f64), sv: (f64, f64)) -> R<PCurve> {
    // t' = dt t, u' = su.0 u + su.1, v' = sv.0 v + sv.1.
    let place = |p: P2| [su.0 * p[0] + su.1, sv.0 * p[1] + sv.1];
    let way = |p: P2| [su.0 * p[0], sv.0 * p[1]];
    Ok(match pc {
        PCurve::Line { o, d } => PCurve::Line { o: place(*o), d: way([d[0] / dt, d[1] / dt]) },
        PCurve::Trig { .. } if dt != 1.0 => return Err("a wave along a scaled line".into()),
        PCurve::Trig { o, d, x, y } => PCurve::Trig { o: place(*o), d: way(*d), x: way(*x), y: way(*y) },
        PCurve::Spline { knots, poles } => PCurve::Spline { knots: knots.iter().map(|k| k * dt).collect(), poles: poles.iter().map(|p| place(*p)).collect() },
    })
}

/// How a parameter along the curve grows when the curve is scaled by k.
fn pace(c: &Curve, k: f64) -> f64 {
    if matches!(c, Curve::Line { .. }) { k } else { 1.0 }
}

/// Scaled by k about c and, with a normal, mirrored in the plane through c.
fn similar(g: &GBrep, c: P3, k: f64, mirror: Option<P3>) -> R<GBrep> {
    let n = mirror.map(unit);
    let flip = |v: P3| n.map_or(v, |n| madd(v, n, -2.0 * dot(n, v)));
    let pt = |p: P3| add(c, mul(flip(sub(p, c)), k));
    let mirrored = n.is_some();
    // The image of a frame, right-handed again by turning y or z.
    let turn_y = |a: &Ax| Ax { o: pt(a.o), z: flip(a.z), x: flip(a.x), y: cross(flip(a.z), flip(a.x)) };
    let turn_z = |a: &Ax| Ax { o: pt(a.o), z: mul(flip(a.z), if mirrored { -1.0 } else { 1.0 }), x: flip(a.x), y: flip(a.y) };
    let curve = |c: &Curve| match c {
        Curve::Circle { ax, r } => Curve::Circle { ax: turn_z(ax), r: r * k },
        Curve::Ellipse { ax, a, b } => Curve::Ellipse { ax: turn_z(ax), a: a * k, b: b * k },
        c => c.mapped(&pt, &flip),
    };
    let mut out = g.clone();
    for v in &mut out.verts {
        v.p = pt(v.p);
        v.tol *= k.max(1.0);
        if !v.p.iter().all(|x| x.is_finite()) {
            return Err("coordinate overflow".into());
        }
    }
    // Per face what becomes of u and v.
    let mut maps = Vec::with_capacity(g.faces.len());
    for f in &mut out.faces {
        f.tol *= k.max(1.0);
        // Turning y turns u round; the surface's own normal stays on its side, so the boundary
        // runs the other way. Where the parameters stay, the normal changes sides instead.
        let back = if mirrored { (-1.0, TAU) } else { (1.0, 0.0) };
        let (s, mu, mv, turned) = match &f.surf {
            Surface::Plane(a) => (Surface::Plane(turn_z(a)), (k, 0.0), (k, 0.0), false),
            Surface::Cyl(a, r) => (Surface::Cyl(turn_y(a), r * k), back, (k, 0.0), true),
            Surface::Cone(a, r, h) => (Surface::Cone(turn_y(a), r * k, *h), back, (k, 0.0), true),
            Surface::Sphere(a, r) => (Surface::Sphere(turn_y(a), r * k), back, (1.0, 0.0), true),
            Surface::Torus(a, r, q) => (Surface::Torus(turn_y(a), r * k, q * k), back, (1.0, 0.0), true),
            Surface::Extrusion(c, d) => (Surface::Extrusion(Box::new(curve(c)), flip(*d)), (pace(c, k), 0.0), (k, 0.0), false),
            // A turn about the image of the axis runs the other way round.
            Surface::Revolution(c, o, a) => (Surface::Revolution(Box::new(curve(c)), pt(*o), mul(flip(*a), if mirrored { -1.0 } else { 1.0 })), (1.0, 0.0), (pace(c, k), 0.0), false),
            Surface::Nurbs(n) => {
                let mut m = (**n).clone();
                for q in &mut m.pw {
                    let p = pt([q[0] / q[3], q[1] / q[3], q[2] / q[3]]);
                    *q = [p[0] * q[3], p[1] * q[3], p[2] * q[3], q[3]];
                }
                m.patches = PatchCache::default();
                (Surface::Nurbs(Shared::new(m)), (1.0, 0.0), (1.0, 0.0), false)
            }
        };
        f.surf = s;
        if mirrored {
            if turned {
                for w in &mut f.wires {
                    w.reverse();
                    w.iter_mut().for_each(|u| u.1 = !u.1);
                }
            } else {
                f.rev = !f.rev;
            }
        }
        maps.push((mu, mv, turned));
    }
    for e in &mut out.edges {
        e.tol *= k.max(1.0);
        let dt = e.curve.as_ref().map_or(1.0, |c| pace(c, k));
        e.curve = e.curve.as_ref().map(&curve);
        e.t0 *= dt;
        e.t1 *= dt;
        for (f, p, q) in &mut e.pcs {
            let (mu, mv, turned) = maps[*f];
            *p = mapped_pc(p, dt, mu, mv)?;
            if let Some(q) = q {
                *q = mapped_pc(q, dt, mu, mv)?;
                if turned && mirrored {
                    std::mem::swap(p, q);
                }
            }
        }
    }
    out.fix_tolerances();
    Ok(out)
}

/// The solid mirrored in the plane through o with normal n.
pub fn mirror(g: &GBrep, o: P3, n: P3) -> R<GBrep> {
    if !(len(n) > 1e-12) || !o.iter().chain(&n).all(|x| x.is_finite()) {
        return Err("mirror: no plane".into());
    }
    similar(g, o, 1.0, Some(n))
}

/// The solid scaled about c by its own factor along each axis.
pub fn scale(g: &GBrep, c: P3, by: P3) -> R<GBrep> {
    if !c.iter().all(|x| x.is_finite()) || !by.iter().all(|x| x.is_finite() && *x > 0.0) {
        return Err("scale: no factor above zero".into());
    }
    let k = by[0];
    if by.iter().all(|x| (x - k).abs() < 1e-12 * k) { similar(g, c, k, None) } else { stretched(g, c, by) }
}

fn rational(poles: &[[f64; 4]], deg: usize, knots: &[f64], mults: &[usize]) -> Curve {
    Curve::Nurbs(Shared::new(Nurbs { kn: Knots::from_mults(deg, knots, mults), pw: poles.to_vec(), rational: true, periodic: false, spans: SpanCache::default() }))
}

/// Weights and places on the unit circle of the quadratic pieces of the turn from a to b.
fn arc_poles(a: f64, b: f64) -> (Vec<[f64; 3]>, Vec<f64>, Vec<usize>) {
    let n = ((b - a) / (0.25 * TAU + 1e-9)).ceil().max(1.0) as usize;
    let h = (b - a) / n as f64;
    let w = (0.5 * h).cos();
    let mut p = vec![[a.cos(), a.sin(), 1.0]];
    for k in 0..n {
        let (m, e) = (a + h * (k as f64 + 0.5), a + h * (k + 1) as f64);
        p.push([m.cos(), m.sin(), w]);
        p.push([e.cos() , e.sin(), 1.0]);
    }
    let knots: Vec<f64> = (0..=n).map(|k| a + h * k as f64).collect();
    let mults = (0..=n).map(|k| if k == 0 || k == n { 3 } else { 2 }).collect();
    (p, knots, mults)
}

/// Stretched by different factors: planes stay planes, cylinders and swept faces become swept
/// curves, all else rational splines through the stretched control points. Edges on them are
/// found again on the new surfaces.
fn stretched(g: &GBrep, c: P3, by: P3) -> R<GBrep> {
    let dir = |v: P3| [v[0] * by[0], v[1] * by[1], v[2] * by[2]];
    let pt = |p: P3| add(c, dir(sub(p, c)));
    let pw = |q: &[f64; 4]| {
        let p = pt([q[0] / q[3], q[1] / q[3], q[2] / q[3]]);
        [p[0] * q[3], p[1] * q[3], p[2] * q[3], q[3]]
    };
    // A curve and how its parameter goes over: t' = a t + b.
    let curve = |c: &Curve| -> R<(Curve, f64, f64)> {
        Ok(match c {
            Curve::Line { p, d } => {
                let v = dir(*d);
                (Curve::Line { p: pt(*p), d: unit(v) }, len(v), 0.0)
            }
            Curve::Circle { .. } | Curve::Ellipse { .. } => {
                let (o, a, b) = crate::gcreate::conic_parts(c).ok_or("scale: no conic")?;
                let (cv, s) = crate::gcreate::conic(pt(o), dir(a), dir(b))?;
                (cv, 1.0, -s)
            }
            Curve::Nurbs(n) => {
                let mut m = (**n).clone();
                m.pw = n.pw.iter().map(pw).collect();
                m.spans = SpanCache::default();
                (Curve::Nurbs(Shared::new(m)), 1.0, 0.0)
            }
        })
    };
    let mut out = g.clone();
    let grow = by.iter().fold(1.0, |m: f64, x| m.max(*x));
    for v in &mut out.verts {
        v.p = pt(v.p);
        v.tol *= grow;
        if !v.p.iter().all(|x| x.is_finite()) {
            return Err("coordinate overflow".into());
        }
    }
    let mut shift = vec![(0.0, 0.0)];
    for e in &mut out.edges {
        e.tol *= grow;
        let mut m = (1.0, 0.0);
        if let Some(c) = &e.curve {
            let (n, a, b) = curve(c)?;
            (e.curve, m) = (Some(n), (a, b));
            e.t0 = a * e.t0 + b;
            e.t1 = a * e.t1 + b;
        }
        shift.push(m);
    }
    shift.remove(0);
    // Parameters u, v of the old surface to those of the new one.
    type To = Box<dyn Fn(P2) -> P2>;
    let mut to: Vec<Option<To>> = Vec::new();
    for (fi, f) in g.faces.iter().enumerate() {
        let polys = crate::gshell::wire_polys(g, f, f64::INFINITY);
        let (lo, hi) = polys.iter().flatten().fold(([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]), |m, q| ([m.0[0].min(q[0]), m.0[1].min(q[1])], [m.1[0].max(q[0]), m.1[1].max(q[1])]));
        let h = &mut out.faces[fi];
        h.tol *= grow;
        let (s, t): (Surface, To) = match &f.surf {
            Surface::Plane(a) => {
                let z = unit([a.z[0] / by[0], a.z[1] / by[1], a.z[2] / by[2]]);
                h.surf = Surface::Plane(Ax::new(pt(a.o), z, Some(dir(a.x))));
                to.push(None);
                continue;
            }
            Surface::Cyl(a, r) => {
                let (cv, s) = crate::gcreate::conic(pt(a.o), dir(mul(a.x, *r)), dir(mul(a.y, *r)))?;
                let d = dir(a.z);
                let k = len(d);
                (Surface::Extrusion(Box::new(cv), unit(d)), Box::new(move |q| [q[0] - s, q[1] * k]))
            }
            Surface::Extrusion(c, d) => {
                let (cv, a, b) = curve(c)?;
                let d = dir(*d);
                let k = len(d);
                (Surface::Extrusion(Box::new(cv), unit(d)), Box::new(move |q| [a * q[0] + b, q[1] * k]))
            }
            Surface::Nurbs(n) => {
                let mut m = (**n).clone();
                m.pw = n.pw.iter().map(pw).collect();
                m.patches = PatchCache::default();
                (Surface::Nurbs(Shared::new(m)), Box::new(|q| q))
            }
            s => {
                // Turned about an axis: the meridian as a rational spline, turned by arcs.
                let (ax, prof): (Ax, Curve) = match s {
                    Surface::Cone(a, r, h) => {
                        let at = |v: f64| add(a.o, add(mul(a.x, r + v * h.sin()), mul(a.z, v * h.cos())));
                        let (p, q) = (at(lo[1]), at(hi[1]));
                        (*a, Curve::Nurbs(Shared::new(Nurbs::new(1, &[p, q], None, &[lo[1], hi[1]], &[2, 2]))))
                    }
                    Surface::Sphere(a, _) | Surface::Torus(a, ..) => {
                        let (off, r) = match s { Surface::Sphere(_, r) => (0.0, *r), Surface::Torus(_, m, r) => (*m, *r), _ => unreachable!() };
                        let (p, k, m) = arc_poles(lo[1], hi[1].max(lo[1] + 1e-6));
                        let ps: Vec<[f64; 4]> = p.iter().map(|q| {
                            let (w, x) = (q[2], add(a.o, add(mul(a.x, off + r * q[0] / q[2]), mul(a.z, r * q[1] / q[2]))));
                            [x[0] * w, x[1] * w, x[2] * w, w]
                        }).collect();
                        (*a, rational(&ps, 2, &k, &m))
                    }
                    Surface::Revolution(c, o, a) => match &**c {
                        Curve::Nurbs(_) => (Ax::new(*o, *a, None), (**c).clone()),
                        _ => return Err("scale: a turned face of this kind".into()),
                    },
                    _ => unreachable!(),
                };
                let Curve::Nurbs(m) = &prof else { unreachable!() };
                let (arc, uk, um) = arc_poles(lo[0], hi[0]);
                let mut pws = Vec::with_capacity(arc.len() * m.pw.len());
                for q in &arc {
                    for x in &m.pw {
                        // The meridian's pole turned to the arc's: its distance to the axis times the pole.
                        let p = [x[0] / x[3], x[1] / x[3], x[2] / x[3]];
                        let foot = madd(ax.o, ax.z, dot(sub(p, ax.o), ax.z));
                        let e = sub(p, foot);
                        let (co, si) = (q[0] / q[2], q[1] / q[2]);
                        let y = pt(add(foot, add(mul(e, co), mul(cross(ax.z, e), si))));
                        let w = x[3] * q[2];
                        pws.push([y[0] * w, y[1] * w, y[2] * w, w]);
                    }
                }
                let n = NurbsS::new(Knots::from_mults(2, &uk, &um), m.kn.clone(), pws, true, 1e-7);
                // Not the parameters of the turn itself, so the edges are found by place.
                h.surf = Surface::Nurbs(Shared::new(n));
                to.push(Some(Box::new(|q| q)));
                continue;
            }
        };
        h.surf = s;
        to.push(Some(t));
    }
    // The edges' parameter curves on the new surfaces.
    for (ei, e) in out.edges.iter_mut().enumerate() {
        let old = &g.edges[ei];
        let (a, b) = shift[ei];
        let mut pcs = Vec::new();
        for (f, p, q) in &old.pcs {
            let Some(t) = &to[*f] else { continue };
            let surf = &out.faces[*f].surf;
            let ends = |p: &PCurve| (t(p.at(old.t0)), t(p.at(old.t1)));
            let mut again = |p: &PCurve| -> PCurve {
                let (s0, s1) = ends(p);
                let Some(c) = &e.curve else {
                    let d = e.t1 - e.t0;
                    let v = [(s1[0] - s0[0]) / d, (s1[1] - s0[1]) / d];
                    return PCurve::Line { o: [s0[0] - v[0] * e.t0, s0[1] - v[1] * e.t0], d: v };
                };
                let (pc, off) = pcurve(c, e.t0, e.t1, surf, 1e-9 * grow, Some(s0));
                e.tol = e.tol.max(1.01 * off);
                pc
            };
            let first = again(p);
            pcs.push((*f, first, q.as_ref().map(&mut again)));
        }
        let _ = (a, b);
        e.pcs = pcs.into();
    }
    out.fix_tolerances();
    crate::gcheck::check_closure(&out, crate::gcheck::Closure::Split)?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gcreate::{Profile, Seg2};

    /// A cup with a cone, a cylinder, a torus part and planes, away from the origin.
    fn cup() -> GBrep {
        let l = |a, b| Seg2::Line { a, b };
        let p = Profile {
            o: [1.0, 2.0, 3.0],
            n: [0.0, -1.0, 0.0],
            x: [1.0, 0.0, 0.0],
            loops: vec![vec![l([0.0, 0.0], [4.0, 0.0]), l([4.0, 0.0], [5.0, 3.0]), l([5.0, 3.0], [5.0, 5.0]), Seg2::Arc { a: [5.0, 5.0], m: [4.5, 5.5], b: [4.0, 5.0] }, l([4.0, 5.0], [4.0, 1.0]), l([4.0, 1.0], [0.0, 1.0]), l([0.0, 1.0], [0.0, 0.0])]],
        };
        crate::gcreate::revolve(&p, [1.0, 2.0, 3.0], [0.0, 0.0, 1.0], TAU, 0.0).unwrap()
    }

    #[test]
    fn mirrors_and_scales() {
        let g = cup();
        let a = crate::gmass::props(&g).unwrap();
        let near = |x: f64, y: f64| assert!((x - y).abs() < 1e-8 * y.abs().max(1.0), "{x} {y}");
        let n = unit([1.0, 2.0, -0.5]);
        let m = mirror(&g, [3.0, 0.0, 1.0], n).unwrap();
        let b = crate::gmass::props(&m).unwrap();
        near(b.volume, a.volume);
        near(b.area, a.area);
        let c = sub(a.centre(), [3.0, 0.0, 1.0]);
        let c = add([3.0, 0.0, 1.0], madd(c, n, -2.0 * dot(c, n)));
        (0..3).for_each(|k| near(b.centre()[k], c[k]));
        let s = scale(&g, [1.0, 1.0, 1.0], [2.5; 3]).unwrap();
        let b = crate::gmass::props(&s).unwrap();
        near(b.volume, a.volume * 2.5f64.powi(3));
        near(b.area, a.area * 6.25);
        for h in [&m, &s] {
            assert!(crate::gcheck::check_closure(h, crate::gcheck::Closure::Split).is_ok());
            assert!(crate::tess::tessellate(h, 0.01, 0.2).is_ok());
        }
    }

    #[test]
    fn stretches() {
        let g = cup();
        let v = crate::gmass::props(&g).unwrap().volume;
        let s = scale(&g, [1.0, 1.0, 1.0], [2.0, 1.0, 0.5]).unwrap();
        let w = crate::gmass::props(&s).unwrap().volume;
        assert!((w - v).abs() < 1e-6 * v, "{v} {w}");
        assert!(crate::tess::tessellate(&s, 0.01, 0.2).is_ok());
    }
}
