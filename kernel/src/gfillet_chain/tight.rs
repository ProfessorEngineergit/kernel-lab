//! Blends as large as a rounded corner they go round, or larger.
//!
//! In each half plane through the corner's axis the section stays what it is elsewhere. As large as
//! the corner: the contact with the flat face shrinks to a point on the axis. The ball stands still
//! there and leaves a piece of a sphere, the chamfer a cone with its tip.
//!
//! Larger: the section reaches the axis before the flat face, and the blend round the corner ends in
//! a tip there. Above it the blends of the two neighbours meet, in a crease from the point where
//! their contact lines meet down to the tip.

use super::*;

#[derive(Clone, Copy, PartialEq, Debug)]
pub(super) enum Fit {
    Free,
    /// The contact with the flat face (side given) is one point.
    Tip(usize),
    /// The section reaches the axis before the flat face (side given).
    Over(usize),
}

impl Fit {
    pub(super) fn side(self) -> Option<usize> {
        match self {
            Fit::Free => None,
            Fit::Tip(t) | Fit::Over(t) => Some(t),
        }
    }
}

/// The crease over a corner: its edge, from the contact lines' meeting point (its vertex) down to the
/// tip (its vertex), and the lengths along the two neighbours where it starts.
pub(super) struct Crease {
    pub(super) e: usize,
    pub(super) top: usize,
    pub(super) at: [f64; 2],
}

/// The sphere for a piece that lies in the direction x, its seam and poles away from it.
pub(super) fn ball(c: P3, x: P3, r: f64) -> Surface {
    let z = unit(cross(x, if x[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }));
    Surface::Sphere(Ax { o: c, z, x, y: cross(z, x) }, r)
}

const WIDE: &str = "blend: the ball does not fit round a curved edge";

impl Ctx {
    /// How the blend fits round a segment.
    pub(super) fn fits(&self, s: &Seg) -> Fit {
        if let Some(t) = s.tip {
            return Fit::Tip(t);
        }
        if let Some(o) = &s.over {
            return Fit::Over(o.side);
        }
        let Path::Arc { ax, r } = &s.path else { return Fit::Free };
        if s.sweep.is_some() || !spindles() {
            return Fit::Free;
        }
        let flat = (0..2).find(|&i| matches!(&self.g.faces[s.f[i]].surf, Surface::Plane(a) if len(cross(a.z, ax.z)) < 1e-9));
        let Some(t) = flat else { return Fit::Free };
        // Radius of the contact with the flat face about the axis.
        let c = r + s.contact(t)[0];
        if c.abs() < 10.0 * self.tol {
            Fit::Tip(t)
        } else if c < -1e-5 * s.size {
            Fit::Over(t)
        } else {
            Fit::Free
        }
    }

    /// Position across the blend of its tip on the corner's axis.
    pub(super) fn tip(&self, s: &Seg, t: usize) -> R<f64> {
        let Path::Arc { r, .. } = &s.path else { return Err(WIDE.into()) };
        let f = |x: f64| r + s.on_blend(if t == 0 { 1.0 - x } else { x })[0];
        let x = over::root(&f, 0.0, 1.0, 1.0).ok_or(WIDE)?;
        Ok(if t == 0 { 1.0 - x } else { x })
    }

    /// The blend's face round the corner from the tip on, turned or not, parameters near its middle, and
    /// the line of parameters that is the tip, as the run goes.
    pub(super) fn tipped(&self, s: &Seg, fit: Fit) -> R<(Surface, bool, P2, Option<PCurve>)> {
        if let (Some(t), Some(w)) = (s.tip, &s.sweep) {
            let c = w.mid[0].ok_or(WIDE)?;
            let l = &w.lines[1 - t];
            let x = unit(add(unit(sub(w.ends[0][t], c)), unit(sub(l.at(0.5), c))));
            return Ok((ball(c, x, s.size), false, [0.0; 2], None));
        }
        if let (Some(o), Some(w)) = (&s.over, &s.sweep) {
            let mid = [0.5 * (w.t[0] + w.t[1]), 0.5];
            return Ok((w.surf.clone(), w.rev, mid, Some(PCurve::Line { o: [w.t[0], o.side as f64], d: [w.t[1] - w.t[0], 0.0] })));
        }
        let (t, Path::Arc { ax, r }) = (fit.side().ok_or(WIDE)?, &s.path) else { return Err(WIDE.into()) };
        let o = 1 - t;
        if !s.fillet {
            // Seen from the contact with the round face; the seam opposite the arc's middle.
            let (a, b) = (s.contact(t), s.contact(o));
            let am = 0.5 * s.len / r;
            let x = mul(add(mul(ax.x, am.cos()), mul(ax.y, am.sin())), -1.0);
            let up = if b[1] > a[1] { 1.0 } else { -1.0 };
            if (b[1] - a[1]).abs() < 1e-6 * s.size {
                return Err("blend: a chamfer of a curved edge flat across the axis".into());
            }
            let ang = (up * (b[0] - a[0])).atan2(up * (b[1] - a[1]));
            let surf = Surface::Cone(Ax { o: madd(ax.o, ax.z, b[1]), z: ax.z, x, y: cross(ax.z, x) }, r + b[0], ang);
            let v = -(r + b[0]) / ang.sin();
            let uv = [PI, 0.5 * v];
            let p = surf.at(uv[0], uv[1]);
            let rev = dot(surf.normal(uv[0], uv[1]), sub(s.point(0.5 * s.len, [0.0; 2]), p)) < 0.0;
            return Ok((surf, rev, uv, Some(PCurve::Line { o: [PI - am, v], d: [2.0 * am, 0.0] })));
        }
        if fit == Fit::Tip(t) {
            let c = s.point(0.5 * s.len, s.c);
            let x = unit(sub(s.point(0.5 * s.len, [0.0; 2]), c));
            return Ok((ball(c, x, s.size), false, [0.0; 2], None));
        }
        let f = self.tip(s, t)?;
        let (surf, rev, uv) = s.revolved(if t == 0 { [f, 1.0] } else { [0.0, f] });
        Ok((surf, rev, uv, Some(PCurve::Line { o: [0.0, t as f64], d: [2.0 * uv[0], 0.0] })))
    }

    /// The crease between the neighbours p and q of a corner m, down to the tip (vertex `tip`).
    pub(super) fn over_corner(&mut self, [p, m, q]: [&Seg; 3], surfs: [&Surface; 2], t: usize, tip: usize) -> R<Crease> {
        if p.sweep.is_some() || q.sweep.is_some() || p.f[t] != m.f[t] || q.f[t] != m.f[t] || p.mitre[1] || q.mitre[0] {
            return Err(WIDE.into());
        }
        let at = [self.contacts_meet(p, 1, t, q, t)?, self.contacts_meet(q, 0, t, p, t)?];
        let pt = p.point(at[0], p.contact(t));
        if at[0] > p.len || at[1] < 0.0 || dist(pt, q.point(at[1], q.contact(t))) > 10.0 * self.tol {
            return Err(WIDE.into());
        }
        let pa = self.g.verts[tip].p;
        let (curve, dev) = self.crease([p, q], surfs, t, pt, pa)?;
        let top = self.vert(pt, 0.0);
        let e = self.edge(curve, top, tip);
        self.g.edges[e].tol = self.tol.max(1.5 * dev);
        Ok(Crease { e, top, at })
    }
}
