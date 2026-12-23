use bzk::gbrep::*;
use bzk::geom::*;

pub fn axis(n: P3) -> Result<P3, String> {
    if !len(n).is_finite() || len(n) < 1e-12 {
        return Err("invalid plane normal".into());
    }
    Ok(unit(n))
}

/// A supplied profile direction must define an in-plane axis.
pub fn profile_frame(origin: P3, normal: P3, x: P3) -> Result<Ax, String> {
    let z = axis(normal)?;
    let x = axis(sub(x, mul(z, dot(x, z))))?;
    Ok(Ax::new(origin, z, Some(x)))
}

/// Check transformed surface origins and control points as well as vertices.
pub fn rigid(src: &GBrep, motion: Motion<'_>) -> Result<GBrep, String> {
    let overflow = std::cell::Cell::new(false);
    let point = |p| {
        let q = (motion.pt)(p);
        if !q.iter().all(|v| v.is_finite()) {
            overflow.set(true);
        }
        q
    };
    let moved = src.moved(&Motion { pt: &point, dir: motion.dir });
    if overflow.get() {
        return Err("coordinate overflow".into());
    }
    Ok(moved)
}

/// Keep angles and scale lengths. For a reflection the new right-handed frame
/// has the opposite Z, so cylinder heights and planar face normals change sign.
pub fn transform(
    src: &GBrep,
    centre: P3,
    factors: P3,
    mirror: Option<P3>,
) -> Result<GBrep, String> {
    if !centre.iter().all(|v| v.is_finite()) || !factors.iter().all(|&s| s.is_finite() && s > 0.0) {
        return Err("invalid scale or centre".into());
    }
    let uniform = factors[0] == factors[1] && factors[1] == factors[2];
    let s = factors[0];
    let sign = if mirror.is_some() { -1.0 } else { 1.0 };
    let reflect = |v| mirror.map_or(v, |n| madd(v, n, -2.0 * dot(n, v)));
    let stretch = |v: P3| reflect(std::array::from_fn(|k| v[k] * factors[k]));
    let point = |p| add(centre, stretch(sub(p, centre)));
    let frame = |a: Ax| Ax::new(point(a.o), mul(reflect(a.z), sign), Some(reflect(a.x)));
    let mut g = src.clone();
    let max = factors.iter().copied().fold(0.0, f64::max);
    for v in &mut g.verts {
        v.p = point(v.p);
        v.tol *= max;
        if !v.p.iter().all(|x| x.is_finite()) {
            return Err("coordinate overflow".into());
        }
    }
    for f in &mut g.faces {
        f.tol *= max;
        match &mut f.surf {
            Surface::Plane(a) => {
                let z = std::array::from_fn(|k| a.z[k] / factors[k]);
                *a = Ax::new(point(a.o), mul(reflect(z), sign), Some(stretch(a.x)));
                f.rev ^= mirror.is_some();
            }
            Surface::Cyl(a, r) if uniform => {
                *a = frame(*a);
                *r *= s;
                if mirror.is_some() {
                    for w in &mut f.wires {
                        w.reverse();
                        for (_, fw) in w {
                            *fw = !*fw;
                        }
                    }
                }
            }
            _ => return Err("unsupported transformed surface".into()),
        }
    }
    for e in &mut g.edges {
        e.tol *= max;
        let dt = match &mut e.curve {
            Some(Curve::Line { p, d }) => {
                *p = point(*p);
                let v = stretch(*d);
                *d = unit(v);
                len(v)
            }
            Some(Curve::Circle { ax, r }) if uniform => {
                *ax = frame(*ax);
                *r *= s;
                1.0
            }
            Some(Curve::Ellipse { ax, a, b }) if uniform => {
                *ax = frame(*ax);
                *a *= s;
                *b *= s;
                1.0
            }
            _ => return Err("unsupported transformed edge".into()),
        };
        e.t0 *= dt;
        e.t1 *= dt;
        // Plane parameter curves are optional and can be reconstructed exactly.
        e.pcs
            .retain(|(f, _, _)| !matches!(g.faces[*f].surf, Surface::Plane(_)));
        for (_, first, second) in &mut e.pcs {
            if let Some(other) = second.as_mut() {
                if mirror.is_some() {
                    std::mem::swap(first, other);
                }
            }
            for pc in std::iter::once(first).chain(second.iter_mut()) {
                let height = |p: &mut P2| p[1] *= sign * s;
                match pc {
                    PCurve::Line { o, d } | PCurve::Trig { o, d, .. } => {
                        height(o);
                        height(d);
                        d[0] /= dt;
                        d[1] /= dt;
                        if let PCurve::Trig { x, y, .. } = pc {
                            if dt != 1.0 {
                                return Err("cannot rescale angular parameter".into());
                            }
                            height(x);
                            height(y);
                        }
                    }
                    PCurve::Spline { knots, poles } => {
                        for k in knots {
                            *k *= dt;
                        }
                        for p in poles {
                            height(p);
                        }
                    }
                }
            }
        }
    }
    g.fix_tolerances();
    Ok(g)
}
