mod round;
use crate::extrude::{Seg, extrude};
use bzk::gbrep::GBrep;
use bzk::geom::*;
use std::f64::consts::TAU;

/// Turning a radial rectangle sweeps an annular sector of constant height.
pub fn turn(plane: Ax, loops: Vec<Vec<Seg>>, o: P3, axis: P3, angle: f64) -> Result<GBrep, String> {
    let bad = "expected a rectangle along the revolution axis";
    if loops.len() != 1
        || dot(axis, plane.z).abs() > 1e-12
        || dot(sub(o, plane.o), plane.z).abs() > 1e-8
        || !angle.is_finite()
        || angle.abs() < 1e-9
        || angle.abs() > TAU
    {
        return Err(bad.into());
    }
    let mut radial = cross(axis, plane.z);
    let at = |q: P2| sub(add(plane.o, add(mul(plane.x, q[0]), mul(plane.y, q[1]))), o);
    if angle.abs() == TAU && loops[0].len() <= 2 {
        return round::turn(&loops[0], at, o, axis, radial);
    }
    if !(3..=4).contains(&loops[0].len()) {
        return Err(bad.into());
    }
    let mut corners = Vec::new();
    for segment in &loops[0] {
        let Seg::Line { a, b } = segment else {
            return Err(bad.into());
        };
        let (p, q) = (at(*a), at(*b));
        corners.push((
            [dot(p, radial), dot(p, axis)],
            [dot(q, radial), dot(q, axis)],
        ));
    }
    if angle.abs() == TAU {
        if let Some((frame, h, r, s)) = round::axial(&corners, o, axis, radial) {
            return crate::sections::frustum(frame, h, r, s);
        }
    }
    if corners.len() != 4 {
        return Err(bad.into());
    }
    let (lo, hi) = rectangle(corners)?;
    let (inner, outer) = if hi[0] <= 0.0 {
        radial = mul(radial, -1.0);
        (-hi[0], -lo[0])
    } else {
        (lo[0], hi[0])
    };
    if inner < 0.0 || (inner > 0.0 && inner < 1e-6) {
        return Err("profile crosses or approaches the axis".into());
    }
    let c = [0.0; 2];
    let loops = if angle.abs() == TAU {
        let mut rings = vec![vec![Seg::Circle { c, r: outer }]];
        if inner > 0.0 {
            rings.push(vec![Seg::Circle { c, r: inner }]);
        }
        rings
    } else {
        let (sin, cos) = angle.sin_cos();
        if outer * (1.0 - cos).hypot(sin) < 1e-6 {
            return Err("sector ends too close".into());
        }
        let end = |r| [r * cos, r * sin];
        let ccw = angle > 0.0;
        let mut wire = vec![
            Seg::Arc {
                c,
                r: outer,
                a: [outer, 0.0],
                b: end(outer),
                ccw,
            },
            Seg::Line {
                a: end(outer),
                b: end(inner),
            },
        ];
        if inner > 0.0 {
            wire.push(Seg::Arc {
                c,
                r: inner,
                a: end(inner),
                b: [inner, 0.0],
                ccw: !ccw,
            });
        }
        wire.push(Seg::Line {
            a: [inner, 0.0],
            b: [outer, 0.0],
        });
        vec![wire]
    };
    extrude(madd(o, axis, lo[1]), axis, radial, hi[1] - lo[1], loops)
}

fn rectangle(corners: Vec<(P2, P2)>) -> Result<(P2, P2), String> {
    let bad = "expected four sides of a rectangle";
    if corners.len() != 4 {
        return Err(bad.into());
    }
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for (p, q) in &corners {
        for v in [p, q] {
            for k in 0..2 {
                lo[k] = lo[k].min(v[k]);
                hi[k] = hi[k].max(v[k]);
            }
        }
    }
    let corner = |p: P2| -> Result<u8, String> {
        let mut id = 0;
        for k in 0..2 {
            if hi[k] - lo[k] < 1e-6 {
                return Err(bad.into());
            }
            if (p[k] - hi[k]).abs() < 1e-9 {
                id |= 1 << k
            } else if (p[k] - lo[k]).abs() > 1e-9 {
                return Err(bad.into());
            }
        }
        Ok(id)
    };
    let mut sides = 0u16;
    for (p, q) in corners {
        let (a, b) = (corner(p)?, corner(q)?);
        if !matches!(a ^ b, 1 | 2) {
            return Err(bad.into());
        }
        sides |= 1 << (4 * a.min(b) + a.max(b));
    }
    if sides.count_ones() != 4 {
        return Err(bad.into());
    }
    Ok((lo, hi))
}

/// As in wrap.ts, the sides are parallel to the projection direction.
/// Their coordinates across the cylinder are fixed at the original wall.
pub fn wrap(
    w: super::measure::Wall,
    frame: Ax,
    loops: Vec<Vec<Seg>>,
    d: f64,
) -> Result<GBrep, String> {
    let bad = "expected an axial rectangle beside the cylindrical wall";
    let [path] = loops.as_slice() else {
        return Err(bad.into());
    };
    let r = w.radius;
    let distance = dot(sub(frame.o, w.origin), frame.z);
    if !d.is_finite()
        || d.abs() <= 1e-6
        || dot(w.axis, frame.z).abs() > 1e-12
        || distance.abs() <= r
        || distance.abs() + 1. <= r + d
    {
        return Err(bad.into());
    }
    let outward = mul(frame.z, distance.signum());
    let side = cross(w.axis, outward);
    let local = |p: P2| {
        let q = sub(madd(madd(frame.o, frame.x, p[0]), frame.y, p[1]), w.origin);
        [dot(q, side), dot(q, w.axis)]
    };
    let mut corners = Vec::new();
    for seg in path {
        let Seg::Line { a, b } = seg else {
            return Err(bad.into());
        };
        corners.push((local(*a), local(*b)))
    }
    let (lo, hi) = rectangle(corners)?;
    let half = lo[0].abs().max(hi[0].abs());
    if half >= 0.98 * TAU * r / 4. || hi[1] <= 0. || lo[1] >= w.height {
        return Err(bad.into());
    }
    let (inner, outer) = (r.min(r + d), r.max(r + d));
    let (a, b) = (r * (lo[0] / r).sin(), r * (hi[0] / r).sin());
    if inner <= a.abs().max(b.abs()) + 1e-6 {
        return Err(bad.into());
    }
    let p = |rad: f64, t: f64| [(rad * rad - t * t).sqrt(), t];
    let (q, s, u, v) = (p(outer, a), p(outer, b), p(inner, b), p(inner, a));
    let c = [0.; 2];
    let profile = vec![
        Seg::Arc {
            c,
            r: outer,
            a: q,
            b: s,
            ccw: true,
        },
        Seg::Line { a: s, b: u },
        Seg::Arc {
            c,
            r: inner,
            a: u,
            b: v,
            ccw: false,
        },
        Seg::Line { a: v, b: q },
    ];
    extrude(
        madd(w.origin, w.axis, lo[1]),
        w.axis,
        outward,
        hi[1] - lo[1],
        vec![profile],
    )
}
