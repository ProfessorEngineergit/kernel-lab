//! A circular edge between a plane and a complete cylindrical wall.
//! Trim the cylinder along its axis, move the planar boundary radially
//! and connect the two circles by a quarter torus or a cone.
use crate::gbrep::*;
use crate::geom::*;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

const TOL: f64 = 1e-7;
const BAD: &str = "blend: expected a complete circular rim";

fn line(o: P2, d: P2) -> PCurve {
    PCurve::Line { o, d }
}

/// Only accept straight extrusions. No remote face may enter the swept
/// annulus before the end of the trim.
fn clearance(
    g: &GBrep,
    edge: usize,
    cap: usize,
    n: P3,
    c: P3,
    r: f64,
    size: f64,
) -> Result<(), String> {
    let bad = "blend: another boundary reaches the rim";
    if g.shells.len() != 1 || g.solids.len() != 1 {
        return Err(bad.into());
    }
    for (i, f) in g.faces.iter().enumerate() {
        if i == cap {
            continue;
        }
        match &f.surf {
            Surface::Plane(a) if dot(a.z, n).abs() < 1e-12 => {}
            Surface::Plane(a) if len(cross(a.z, n)) < 1e-12 && dot(sub(c, a.o), n) > size + TOL => {
            }
            Surface::Cyl(a, _) if len(cross(a.z, n)) < 1e-12 => {}
            _ => return Err(bad.into()),
        }
    }
    for &(id, _) in g.faces[cap].wires.iter().flatten() {
        if id == edge {
            continue;
        }
        let e = &g.edges[id];
        let gap = match e.curve.as_ref() {
            Some(Curve::Line { .. }) => {
                let (p, q) = (g.verts[e.v0].p, g.verts[e.v1].p);
                let d = sub(q, p);
                let t = (dot(sub(c, p), d) / dot(d, d)).clamp(0.0, 1.0);
                let lo = dist(madd(p, d, t), c);
                let hi = dist(p, c).max(dist(q, c));
                (lo - r).max(r - hi)
            }
            Some(Curve::Circle { ax, r: b }) => {
                let d = dist(c, ax.o);
                (d - r - b).max((r - b).abs() - d)
            }
            _ => return Err(bad.into()),
        };
        if !(gap > size + e.tol + TOL) {
            return Err(bad.into());
        }
    }
    Ok(())
}

pub(crate) fn blend(g: &GBrep, edge: usize, size: f64, round: bool) -> Result<GBrep, String> {
    if !size.is_finite() || size <= TOL {
        return Err(BAD.into());
    }
    let old = &g.edges[edge];
    let Some(Curve::Circle { ax: circle, r }) = old.curve else {
        return Err(BAD.into());
    };
    if old.v0 != old.v1 || (old.t1 - old.t0 - TAU).abs() > 1e-10 {
        return Err(BAD.into());
    }
    let mut faces = Vec::new();
    for (i, f) in g.faces.iter().enumerate() {
        for (k, w) in f.wires.iter().enumerate() {
            if w.iter().any(|u| u.0 == edge) {
                faces.push((i, k));
            }
        }
    }
    if faces.len() != 2 {
        return Err(BAD.into());
    }
    if matches!(g.faces[faces[0].0].surf, Surface::Cyl(..)) {
        faces.swap(0, 1)
    }
    let ((cap, wire), (wall, _)) = (faces[0], faces[1]);
    let plane = &g.faces[cap];
    let side = &g.faces[wall];
    let (Surface::Plane(p), Surface::Cyl(axis, radius)) = (&plane.surf, &side.surf) else {
        return Err(BAD.into());
    };
    let n = if plane.rev { mul(p.z, -1.) } else { p.z };
    let c = circle.o;
    let v = old.v0;
    let x = unit(sub(g.verts[v].p, c));
    let frame = Ax::new(c, n, Some(x));
    if plane.wires[wire].len() != 1
        || side.wires.len() != 1
        || side.wires[0].len() != 4
        || len(cross(axis.z, n)) > 1e-12
        || len(cross(circle.z, n)) > 1e-12
        || len(cross(sub(c, axis.o), n)) > TOL
        || dot(sub(c, p.o), n).abs() > TOL
        || (radius - r).abs() > TOL
        || dist(g.verts[v].p, madd(c, frame.x, r)) > TOL
    {
        return Err(BAD.into());
    }
    let incident: Vec<_> = g
        .edges
        .iter()
        .enumerate()
        .filter(|(i, e)| *i != edge && (e.v0 == v || e.v1 == v))
        .collect();
    let &[(seam, rise)] = incident.as_slice() else {
        return Err(BAD.into());
    };
    if side.wires[0].iter().filter(|u| u.0 == seam).count() != 2 {
        return Err(BAD.into());
    }
    let Some(Curve::Line { p: start, d }) = rise.curve else {
        return Err(BAD.into());
    };
    if len(cross(n, d)) > 1e-12 {
        return Err(BAD.into());
    }
    let far = if rise.v0 == v { rise.v1 } else { rise.v0 };
    if dot(sub(c, g.verts[far].p), n) <= size + TOL {
        return Err("blend: the wall is too short".into());
    }
    let bore = side.rev;
    let end_r = if bore { r + size } else { r - size };
    if end_r <= TOL || (round && end_r <= size + TOL) {
        return Err("blend: radius reaches the axis".into());
    }
    clearance(g, edge, cap, n, c, r, size)?;

    let mut out = g.clone();
    let f = out.faces.len();
    let centre = madd(c, n, -size);
    let at_wall = madd(centre, x, r);
    let at_cap = madd(c, x, end_r);
    out.verts[v].p = at_wall;
    let t = dot(sub(at_wall, start), d);
    let rise = &mut out.edges[seam];
    if rise.v0 == v {
        rise.t0 = t
    } else {
        rise.t1 = t
    }
    if rise.t1 <= rise.t0 + TOL {
        return Err(BAD.into());
    }
    let end = out.verts.len();
    out.verts.push(GVert {
        p: at_cap,
        tol: TOL,
    });
    let (surface, rev, meridian, low, high, wall_low) = if round {
        let ax = Ax { o: centre, ..frame };
        let m = Ax::new(madd(centre, x, end_r), cross(x, n), Some(x));
        let (lo, hi) = if bore {
            (FRAC_PI_2, PI)
        } else {
            (0., FRAC_PI_2)
        };
        (
            Surface::Torus(ax, end_r, size),
            false,
            Curve::Circle { ax: m, r: size },
            lo,
            hi,
            !bore,
        )
    } else {
        let ax = Ax { o: centre, ..frame };
        let delta = sub(at_cap, at_wall);
        (
            Surface::Cone(ax, r, if bore { FRAC_PI_4 } else { -FRAC_PI_4 }),
            bore,
            Curve::Line {
                p: at_wall,
                d: unit(delta),
            },
            0.,
            len(delta),
            true,
        )
    };
    let (vw, vc) = if wall_low { (low, high) } else { (high, low) };
    let same = dot(circle.z, n) > 0.0;
    let slope = if same { 1.0 } else { -1.0 };
    let e = &mut out.edges[edge];
    e.curve = Some(Curve::Circle {
        ax: Ax {
            o: centre,
            ..circle
        },
        r,
    });
    e.pcs.retain(|p| p.0 == wall);
    let [(_, pc, None)] = e.pcs.as_mut_slice() else {
        return Err(BAD.into());
    };
    *pc = pc.shifted(0., -size * dot(axis.z, n));
    e.pcs.push((
        f,
        line(
            [if same { 0. } else { TAU } - slope * e.t0, vw],
            [slope, 0.],
        ),
        None,
    ));
    let rim = out.edges.len();
    out.edges.push(GEdge {
        curve: Some(Curve::Circle {
            ax: frame,
            r: end_r,
        }),
        t0: 0.,
        t1: TAU,
        v0: end,
        v1: end,
        tol: TOL,
        pcs: vec![(f, line([0., vc], [1., 0.]), None)].into(),
    });
    let fw = plane.wires[wire][0].1;
    out.faces[cap].wires[wire][0] = (rim, fw == same);
    let join = out.edges.len();
    let (v0, v1) = if wall_low { (v, end) } else { (end, v) };
    out.edges.push(GEdge {
        curve: Some(meridian),
        t0: low,
        t1: high,
        v0,
        v1,
        tol: TOL,
        pcs: vec![(f, line([TAU, 0.], [0., 1.]), Some(line([0., 0.], [0., 1.])))].into(),
    });
    let (lo, hi) = if wall_low {
        ((edge, same), (rim, false))
    } else {
        ((rim, true), (edge, !same))
    };
    out.faces.push(GFace {
        surf: surface,
        rev,
        wires: vec![vec![lo, (join, true), hi, (join, false)]].into(),
        tol: TOL,
        tag: 0,
    });
    out.shells[0].push(f);
    out.fix_tolerances();
    if out.verts[v].tol > g.verts[v].tol.max(1e-6) * 2. || out.verts[end].tol > 1e-6 {
        return Err(BAD.into());
    }
    Ok(out)
}
