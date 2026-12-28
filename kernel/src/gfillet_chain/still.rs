//! A blend between two rounds of its own size.
//!
//! The rim of a flat face was rounded before, then an upright edge comes in with the same radius. Where
//! the two rounds meet, the edge between them runs out on the flat face; the ball, as large as they
//! are, has only one place there, where their axes cross. It leaves a piece of a sphere with three
//! corners: the contacts at the joint with the upright blend and the point where the edge runs out.
//!
//! Where only one of the two sides was rounded, the edge goes over that round obliquely, from the
//! upright edge into the rim's sharp part. There too the ball stands still: on the flat side it has
//! one contact, on the round an arc.

use super::*;
use crate::gfillet_sweep::Sweep;

fn on() -> bool {
    !crate::budget::env_on!("BZK_NO_BLEND_STILL")
}

/// The blend of such a segment, or None.
pub(super) fn sweep(g: &GBrep, s: &Seg, tol: f64) -> Option<Sweep> {
    let end = s.fade.filter(|_| on() && s.fillet && s.taper.is_none())?;
    let r = s.size;
    let ax = s.f.map(|f| match &g.faces[f].surf {
        Surface::Cyl(ax, q) if (q - r).abs() < tol && !g.faces[f].rev => Some(*ax),
        _ => None,
    });
    let [Some(a), Some(b)] = ax else { return None };
    // The axes cross at the ball's centre.
    let z = cross(a.z, b.z);
    let l = dot(z, z);
    if l < 1e-6 {
        return None;
    }
    let w = sub(b.o, a.o);
    let c = madd(a.o, a.z, dot(cross(w, b.z), z) / l);
    if (dot(w, z) / l.sqrt()).abs() > tol {
        return None;
    }
    let pole = g.verts[s.v[end]].p;
    let up = mul(sub(pole, c), 1.0 / r);
    let n = [0, 1].map(|i| out_n(g, s.f[i], g.verts[s.v[1 - end]].p));
    let [Some(m), Some(n)] = n else { return None };
    // Square to the flat face, so that the joint lies across the upright blend.
    if (len(up) - 1.0).abs() * r > tol || [m, n].iter().any(|n| dot(*n, up).abs() * r > tol) {
        return None;
    }
    let (sum, cos) = (add(m, n), dot(m, n));
    if cos < -0.99 || cos > 1.0 - 1e-9 {
        return None;
    }
    // Rational quarter circles up to the pole, round it an arc.
    let half = (0.5 * (1.0 + cos)).sqrt();
    let ring = [(m, 1.0), (mul(sum, 1.0 / (1.0 + cos)), half), (n, 1.0)];
    let q = std::f64::consts::FRAC_1_SQRT_2;
    let mut rows = [(1.0, 0.0, 1.0), (1.0, 1.0, q), (0.0, 1.0, 1.0)];
    if end == 0 {
        rows.reverse();
    }
    let at = |(x, y, _): (f64, f64, f64), d: P3| madd(madd(c, d, r * x), up, r * y);
    let pw: Vec<[f64; 4]> = rows.iter().flat_map(|&k| ring.map(|(d, w)| crate::gfillet_sweep::hom(at(k, d), w * k.2))).collect();
    let k = || Knots::from_mults(2, &[0.0, 1.0], &[3, 3]);
    let surf = Surface::Nurbs(Shared::new(NurbsS::new(k(), k(), pw, true, tol)));
    let line = |d: P3| Curve::Nurbs(Shared::new(Nurbs::new(2, &rows.map(|k| at(k, d)), Some(&rows.map(|k| k.2)), &[0.0, 1.0], &[3, 3])));
    let lines = [line(m), line(n)];
    let ends = [0.0, 1.0].map(|t| [lines[0].at(t), lines[1].at(t)]);
    let rev = dot(surf.normal(0.5, 0.5), sub(surf.at(0.5, 0.5), c)) < 0.0;
    Some(Sweep { lines, t: [0.0, 1.0], lt: [[0.0, 1.0]; 2], cut: [None, None], also: Default::default(), surf, rev, ends, mid: [Some(c); 2], off: 0.0 })
}

/// The blend of an oblique edge between a flat face and a round of the blend's size, or None.
pub(super) fn flat(g: &GBrep, s: &Seg, h: &Host, tol: f64) -> Option<Sweep> {
    if !on() || !s.fillet || s.taper.is_some() || (h.r - s.size).abs() > tol || h.side < 0.0 {
        return None;
    }
    let (r, ax) = (s.size, &h.cax);
    let l = dot(ax.z, h.n);
    if l.abs() < 1e-3 {
        return None;
    }
    let c = madd(ax.o, ax.z, (-r - dot(sub(ax.o, h.pax.o), h.n)) / l);
    let n = [0, 1].map(|k| out_n(g, s.f[1 - h.plane], g.verts[s.v[k]].p));
    let [Some(m), Some(n)] = n else { return None };
    let cos = dot(m, n);
    if cos < -0.99 || cos > 1.0 - 1e-9 {
        return None;
    }
    let half = (0.5 * (1.0 + cos)).sqrt();
    let on = |d: P3| madd(c, d, r);
    let arc = Curve::Nurbs(Shared::new(Nurbs::new(2, &[on(m), on(mul(add(m, n), 1.0 / (1.0 + cos))), on(n)], Some(&[1.0, half, 1.0]), &[0.0, 1.0], &[3, 3])));
    let p = on(h.n);
    let point = Curve::Line { p, d: [0.0; 3] };
    let x = add(h.n, unit(add(m, n)));
    let surf = super::tight::ball(c, unit(x), r);
    let (lines, ends) = if h.plane == 0 { ([point, arc], [[p, on(m)], [p, on(n)]]) } else { ([arc, point], [[on(m), p], [on(n), p]]) };
    Some(Sweep { lines, t: [0.0, 1.0], lt: [[0.0, 1.0]; 2], cut: [None, None], also: Default::default(), surf, rev: false, ends, mid: [Some(c); 2], off: 0.0 })
}

/// Whether p may lie in what such a blend takes away: over its piece of the sphere, between that and the
/// edge. None: another blend.
pub(super) fn holds(g: &GBrep, s: &Seg, p: P3) -> Option<bool> {
    let w = s.sweep.as_ref().filter(|_| s.still)?;
    let c = w.mid[0]?;
    let mut d: Vec<P3> = Vec::new();
    for q in w.ends.iter().flatten() {
        let q = mul(sub(*q, c), 1.0 / s.size);
        if d.iter().all(|x| dist(*x, q) > 1e-6) {
            d.push(q);
        }
    }
    let [x, y, z] = d[..] else { return None };
    let q = sub(p, c);
    let m = 0.02 * s.size;
    let ed = &g.edges[s.e];
    let e = ed.curve.as_ref()?;
    let far = (0..=16).map(|k| dist(e.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0), c)).fold(s.size, f64::max);
    let l = len(q);
    let side = |a: P3, b: P3, o: P3| { let n = unit(cross(a, b)); dot(n, q) * dot(n, o).signum() > -m };
    Some(l > s.size - m && l < far + m && side(x, y, z) && side(y, z, x) && side(z, x, y))
}
