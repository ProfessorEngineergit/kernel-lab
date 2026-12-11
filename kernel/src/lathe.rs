//! Solids of revolution (a full turn): a region in the (r, h) half-plane, r ≥ 0, turned about an
//! axis. Booleans of solids on one axis line are 2D booleans of their regions. Every face is one
//! profile segment turned: a plane (annulus or disc), cylinder, cone, sphere or torus whose
//! parameter domain is a rectangle, so its parameter lines are known exactly.

use crate::cbrep::{CEdge, CFace, Curve, Surf};
use crate::geom2::{self, Region, Rule, Seg, P2};
use crate::poly::{add, cross, dot, mul, sub, unit, Solid, P3};
use crate::prism::{Prism, Slab};
use std::f64::consts::TAU;

#[derive(Clone, Debug)]
pub struct Lathe {
    /// Axis point and unit direction; x: the meridian where u = 0.
    pub o: P3,
    pub a: P3,
    pub x: P3,
    /// In (r, h).
    pub r: Region,
    /// A plain sphere about o (may take any axis through o).
    pub sphere: bool,
}

fn map_region(r: &Region, f: &dyn Fn(P2) -> P2, scale: f64, flip: bool) -> Region {
    r.iter()
        .map(|sh| {
            sh.iter()
                .map(|l| {
                    let m: Vec<Seg> = l
                        .iter()
                        .map(|s| match *s {
                            Seg::Line { a, b } => Seg::Line { a: f(a), b: f(b) },
                            Seg::Arc { c, r, a, b, ccw } => {
                                let fa = f(a);
                                Seg::Arc { c: f(c), r: r * scale, a: fa, b: if a == b { fa } else { f(b) }, ccw: ccw != flip }
                            }
                        })
                        .collect();
                    if flip { m.iter().rev().map(|s| s.rev()).collect() } else { m }
                })
                .collect()
        })
        .collect()
}

fn perp(a: P3) -> P3 {
    let helper = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    unit(cross(helper, a))
}

impl Lathe {
    pub fn new(o: P3, a: P3, x: P3, r: Region) -> Lathe {
        let a = unit(a);
        let x = unit(sub(x, mul(a, dot(x, a))));
        Lathe { o, a, x, r, sphere: false }
    }

    pub fn sphere(c: P3, radius: f64, axis: P3) -> Lathe {
        let a = unit(axis);
        let r = vec![vec![vec![
            Seg::Arc { c: [0.0, 0.0], r: radius, a: [0.0, -radius], b: [0.0, radius], ccw: true },
            Seg::Line { a: [0.0, radius], b: [0.0, -radius] },
        ]]];
        Lathe { o: c, a, x: perp(a), r, sphere: true }
    }

    fn radius(&self) -> f64 {
        let Some(Seg::Arc { r, .. }) = self.r.first().and_then(|s| s.first()).and_then(|l| l.first()) else { return 0.0 };
        *r
    }

    fn p3(&self, q: P2) -> P3 { add(self.o, add(mul(self.x, q[0]), mul(self.a, q[1]))) }

    pub fn size(&self) -> f64 {
        let mut m: f64 = 0.0;
        for g in self.r.iter().flatten().flatten() {
            m = m.max(g.a()[0].abs()).max(g.a()[1].abs());
            if let Seg::Arc { c, r, .. } = g {
                m = m.max(c[0].abs() + r).max(c[1].abs() + r);
            }
        }
        m + dot(self.o, self.o).sqrt()
    }

    pub fn max_r(&self) -> f64 {
        let mut m: f64 = 0.0;
        for g in self.r.iter().flatten().flatten() {
            m = m.max(g.a()[0]).max(g.b()[0]);
            if let Seg::Arc { c, r, .. } = g {
                m = m.max(c[0] + r);
            }
        }
        m
    }

    pub fn moved(&self, f: impl Fn(P3) -> P3, lin: impl Fn(P3) -> P3) -> Lathe { Lathe { o: f(self.o), a: lin(self.a), x: lin(self.x), r: self.r.clone(), sphere: self.sphere } }

    pub fn mirrored(&self, p: P3, n: P3) -> Lathe {
        let refl = |v: P3| sub(v, mul(n, 2.0 * dot(v, n)));
        Lathe { o: sub(self.o, mul(n, 2.0 * dot(sub(self.o, p), n))), a: refl(self.a), x: refl(self.x), r: self.r.clone(), sphere: self.sphere }
    }

    pub fn scaled(&self, c: P3, f: f64) -> Option<Lathe> {
        if f <= 0.0 {
            return None;
        }
        let g = |q: P2| [q[0] * f, q[1] * f];
        Some(Lathe { o: add(c, mul(sub(self.o, c), f)), a: self.a, x: self.x, r: map_region(&self.r, &g, f, false), sphere: self.sphere })
    }

    fn tol(&self, other: &Lathe) -> f64 { (1e-9 * self.size().max(other.size())).max(5e-8) }

    /// This solid in `other`'s frame, if they share the axis line.
    pub fn in_frame_of(&self, other: &Lathe) -> Option<Lathe> {
        let tol = self.tol(other);
        let c = cross(self.a, other.a);
        if dot(c, c) > 1e-24 {
            if self.sphere && dist_to_axis(self.o, other) <= tol {
                return Lathe::sphere(self.o, self.radius(), other.a).in_frame_of(other);
            }
            return None;
        }
        let d = sub(self.o, other.o);
        let h0 = dot(d, other.a);
        if len(sub(d, mul(other.a, h0))) > tol {
            return None;
        }
        let s = if dot(self.a, other.a) > 0.0 { 1.0 } else { -1.0 };
        let f = move |q: P2| [q[0], h0 + s * q[1]];
        Some(Lathe { o: other.o, a: other.a, x: other.x, r: map_region(&self.r, &f, 1.0, s < 0.0), sphere: false })
    }

    pub fn boolean(&self, b: &Lathe, rule: Rule) -> Result<Option<Lathe>, String> {
        // Find a common axis: b on ours, or (a sphere) ours on b's, or two spheres on the line
        // through their centres.
        let (a, bb) = if let Some(bb) = b.in_frame_of(self) {
            (self.clone(), bb)
        } else if let Some(aa) = self.in_frame_of(b).filter(|_| self.sphere) {
            (aa, b.clone())
        } else if self.sphere && b.sphere {
            let ax = sub(b.o, self.o);
            let a2 = Lathe::sphere(self.o, self.radius(), ax);
            let Some(bb) = Lathe::sphere(b.o, b.radius(), ax).in_frame_of(&a2) else { return Ok(None) };
            (a2, bb)
        } else {
            return Ok(None);
        };
        let r = geom2::boolean(&a.r, &bb.r, rule)?;
        Ok(Some(Lathe { o: a.o, a: a.a, x: a.x, r, sphere: false }))
    }

    /// Split by the plane through p with unit normal n, if it is across the axis.
    pub fn split(&self, p: P3, n: P3) -> Result<Option<(Lathe, Lathe)>, String> {
        let c = dot(n, self.a);
        if (c.abs() - 1.0).abs() > 1e-12 {
            return Ok(None);
        }
        let w = dot(sub(p, self.o), self.a);
        let big = 4.0 * self.size() + 10.0;
        let half = |lo: f64, hi: f64| -> Region {
            let pts = [[0.0, lo], [big, lo], [big, hi], [0.0, hi]];
            vec![vec![(0..4).map(|i| Seg::Line { a: pts[i], b: pts[(i + 1) % 4] }).collect()]]
        };
        let below = geom2::boolean(&self.r, &half(-big, w), Rule::Intersect)?;
        let above = geom2::boolean(&self.r, &half(w, big), Rule::Intersect)?;
        let mk = |r: Region| Lathe { o: self.o, a: self.a, x: self.x, r, sphere: false };
        Ok(Some(if c > 0.0 { (mk(below), mk(above)) } else { (mk(above), mk(below)) }))
    }

    /// A prism made of discs and rings about one centre, as a solid of revolution.
    pub fn from_prism(p: &Prism) -> Result<Option<Lathe>, String> {
        let mut centre: Option<P2> = None;
        let mut rects: Vec<Vec<Seg>> = Vec::new();
        for s in &p.slabs {
            for sh in &s.r {
                let mut radii = Vec::new();
                for l in sh {
                    let [Seg::Arc { c, r, a, b, .. }] = l.as_slice() else { return Ok(None) };
                    if a != b {
                        return Ok(None);
                    }
                    match centre {
                        None => centre = Some(*c),
                        Some(k) => {
                            if ((k[0] - c[0]).powi(2) + (k[1] - c[1]).powi(2)).sqrt() > 1e-9 * (1.0 + r) {
                                return Ok(None);
                            }
                        }
                    }
                    radii.push(*r);
                }
                let rout = radii[0];
                let rin = radii[1..].iter().copied().fold(0.0, f64::max);
                if radii.len() > 2 {
                    return Ok(None);
                }
                let pts = [[rin, s.z0], [rout, s.z0], [rout, s.z1], [rin, s.z1]];
                rects.push((0..4).map(|i| Seg::Line { a: pts[i], b: pts[(i + 1) % 4] }).collect());
            }
        }
        let Some(c) = centre else { return Ok(None) };
        let region = geom2::boolean(&vec![rects[..1].to_vec()], &rects[1..].iter().map(|l| vec![l.clone()]).collect(), Rule::Union)?;
        let o = add(p.o, add(mul(p.x, c[0]), mul(p.y, c[1])));
        Ok(Some(Lathe { o, a: p.z, x: p.x, r: region, sphere: false }))
    }

    /// As a prism along the axis, if every profile segment is along or across the axis.
    pub fn to_prism(&self) -> Option<Prism> {
        let mut hs: Vec<f64> = Vec::new();
        for g in self.r.iter().flatten().flatten() {
            let Seg::Line { a, b } = *g else { return None };
            if a[0] != b[0] && a[1] != b[1] {
                return None;
            }
            hs.push(a[1]);
        }
        hs.sort_by(|a, b| a.total_cmp(b));
        hs.dedup();
        let mut slabs = Vec::new();
        for w in hs.windows(2) {
            let m = 0.5 * (w[0] + w[1]);
            let mut rs: Vec<f64> = self.r.iter().flatten().flatten().filter_map(|g| {
                let (a, b) = (g.a(), g.b());
                (a[0] == b[0] && a[1].min(b[1]) < m && m < a[1].max(b[1])).then_some(a[0])
            }).collect();
            rs.sort_by(|a, b| a.total_cmp(b));
            let mut region: Region = Vec::new();
            for pr in rs.chunks(2) {
                if pr.len() < 2 {
                    return None;
                }
                let circle = |r: f64, ccw: bool| Seg::Arc { c: [0.0, 0.0], r, a: [r, 0.0], b: [r, 0.0], ccw };
                let mut sh = vec![vec![circle(pr[1], true)]];
                if pr[0] > 0.0 {
                    sh.push(vec![circle(pr[0], false)]);
                }
                region.push(sh);
            }
            if !region.is_empty() {
                slabs.push(Slab { z0: w[0], z1: w[1], r: region });
            }
        }
        let y = cross(self.a, self.x);
        Some(Prism { o: self.o, x: self.x, y, z: self.a, slabs })
    }

    /// A planar solid that, within radius `rmax` of this axis, is a stack of full discs (its faces
    /// are across the axis or farther than rmax from it), as a solid of revolution of radius
    /// 2·rmax + 1. Valid for intersecting with, or cutting from, a solid within rmax.
    pub fn from_poly_within(s: &Solid, frame: &Lathe, rmax: f64) -> Result<Option<Lathe>, String> {
        let mut ws = Vec::new();
        for f in &s.faces {
            let c = dot(f.n, frame.a);
            if (c.abs() - 1.0).abs() < 1e-12 {
                if let Some(p) = f.loops.first().and_then(|l| l.first()) {
                    ws.push(dot(sub(*p, frame.o), frame.a));
                }
                continue;
            }
            // The face's plane must stay outside the cylinder of radius rmax.
            let dist = (dot(f.n, frame.o) + f.d).abs();
            if c.abs() > 1e-12 || dist <= rmax * (1.0 + 1e-9) {
                return Ok(None);
            }
        }
        ws.sort_by(|a, b| a.total_cmp(b));
        ws.dedup_by(|a, b| (*a - *b).abs() <= 1e-12 * (1.0 + a.abs()));
        let big = 2.0 * rmax + 1.0;
        let mut rects: Vec<Vec<Loop2>> = Vec::new();
        for w in ws.windows(2) {
            let m = 0.5 * (w[0] + w[1]);
            let p = add(frame.o, mul(frame.a, m));
            if inside_poly(s, p) {
                let pts = [[0.0, w[0]], [big, w[0]], [big, w[1]], [0.0, w[1]]];
                rects.push(vec![(0..4).map(|i| Seg::Line { a: pts[i], b: pts[(i + 1) % 4] }).collect()]);
            }
        }
        if rects.is_empty() {
            return Ok(Some(Lathe { o: frame.o, a: frame.a, x: frame.x, r: vec![], sphere: false }));
        }
        let region = geom2::boolean(&rects[..1].to_vec(), &rects[1..].to_vec(), Rule::Union)?;
        Ok(Some(Lathe { o: frame.o, a: frame.a, x: frame.x, r: region, sphere: false }))
    }

    pub fn faces(&self) -> Result<Vec<CFace>, String> {
        let tol = (1e-9 * self.size()).max(5e-8);
        let a = self.a;
        let y = cross(a, self.x);
        let mut out = Vec::new();
        for g in self.r.iter().flatten().flatten() {
            let (pa, pb) = (g.a(), g.b());
            if pa[0].abs() <= tol && pb[0].abs() <= tol && !g.is_arc() {
                continue; // on the axis
            }
            if let Seg::Line { .. } = g {
                if (pa[1] - pb[1]).abs() <= tol {
                    // Annulus or disc across the axis.
                    let n = if pb[0] > pa[0] { mul(a, -1.0) } else { a };
                    let h = pa[1];
                    let (rout, rin) = (pa[0].max(pb[0]), pa[0].min(pb[0]));
                    let circ = |r: f64, nn: P3| CEdge { a: self.p3([r, h]), b: self.p3([r, h]), curve: Curve::Circle { c: self.p3([0.0, h]), n: nn, r, full: true }, uv: None };
                    let mut loops = vec![vec![circ(rout, n)]];
                    if rin > tol {
                        loops.push(vec![circ(rin, mul(n, -1.0))]);
                    }
                    out.push(CFace { surf: Surf::Plane { n, d: -dot(n, self.p3([0.0, h])) }, loops });
                    continue;
                }
            }
            // A turned face: surface, the v of each end, the seam curve.
            let (surf, va, vb, seam_a, seam_rev) = match *g {
                Seg::Line { a: p, b: q } => {
                    let (dr, dh) = (q[0] - p[0], q[1] - p[1]);
                    let z = if dh > 0.0 { a } else { mul(a, -1.0) };
                    let seam = Curve::Line;
                    if dr.abs() <= tol {
                        let s = if dh > 0.0 { 1.0 } else { -1.0 };
                        (Surf::Elem { kind: 2, o: self.o, z, x: self.x, y, p0: p[0], p1: 0.0 }, s * p[1], s * q[1], seam, seam)
                    } else {
                        let l = (dr * dr + dh * dh).sqrt();
                        let semi = dr.atan2(dh.abs());
                        (Surf::Elem { kind: 3, o: self.p3([0.0, p[1]]), z, x: self.x, y, p0: p[0], p1: semi }, 0.0, l, seam, seam)
                    }
                }
                Seg::Arc { c, r, a: p, b: q, ccw } => {
                    let z = if ccw { a } else { mul(a, -1.0) };
                    let s = if ccw { 1.0 } else { -1.0 };
                    let n_m = if ccw { cross(self.x, a) } else { cross(a, self.x) };
                    let full = p == q;
                    let seam = Curve::Circle { c: self.p3(c), n: n_m, r, full };
                    let seam_rev = Curve::Circle { c: self.p3(c), n: mul(n_m, -1.0), r, full };
                    let phi = |w: P2| (w[1] - c[1]).atan2(w[0] - c[0]);
                    let va = s * phi(p);
                    let vb = va + geom2::sweep(c, p, q, ccw);
                    if c[0].abs() <= tol {
                        (Surf::Elem { kind: 4, o: self.p3([0.0, c[1]]), z, x: self.x, y, p0: r, p1: 0.0 }, va, vb, seam, seam_rev)
                    } else {
                        (Surf::Elem { kind: 5, o: self.p3([0.0, c[1]]), z, x: self.x, y, p0: c[0], p1: r }, va, vb, seam, seam_rev)
                    }
                }
            };
            let (a3, b3) = (self.p3(pa), self.p3(pb));
            let ring = |w: P2, nn: P3, uv: ([f64; 2], [f64; 2])| -> CEdge {
                let p = self.p3(w);
                if w[0].abs() <= tol {
                    CEdge { a: p, b: p, curve: Curve::Degenerate, uv: Some(uv) }
                } else {
                    CEdge { a: p, b: p, curve: Curve::Circle { c: self.p3([0.0, w[1]]), n: nn, r: w[0], full: true }, uv: Some(uv) }
                }
            };
            let bottom = ring(pa, a, ([0.0, va], [1.0, 0.0]));
            let right = CEdge { a: a3, b: b3, curve: seam_a, uv: Some(([TAU, va], [0.0, 1.0])) };
            let top = ring(pb, mul(a, -1.0), ([TAU, vb], [-1.0, 0.0]));
            let left = CEdge { a: b3, b: a3, curve: seam_rev, uv: Some(([0.0, vb], [0.0, -1.0])) };
            out.push(CFace { surf, loops: vec![vec![bottom, right, top, left]] });
        }
        Ok(out)
    }
}

type Loop2 = Vec<Seg>;

fn len(a: P3) -> f64 { dot(a, a).sqrt() }

fn dist_to_axis(p: P3, l: &Lathe) -> f64 {
    let d = sub(p, l.o);
    len(sub(d, mul(l.a, dot(d, l.a))))
}

/// Point in a planar solid (ray parity along a slightly skew direction).
fn inside_poly(s: &Solid, p: P3) -> bool {
    let dir = unit([0.5773502691896258, 0.5773502691896257, 0.5773502691896259 + 1e-3]);
    let mut count = 0;
    for f in &s.faces {
        let den = dot(f.n, dir);
        if den.abs() < 1e-15 {
            continue;
        }
        let t = -(dot(f.n, p) + f.d) / den;
        if t <= 0.0 {
            continue;
        }
        let q = add(p, mul(dir, t));
        // Even-odd over the face's loops, projected on its plane.
        let u = perp(f.n);
        let v = cross(f.n, u);
        let q2 = [dot(q, u), dot(q, v)];
        let mut inside = false;
        for l in &f.loops {
            let mut j = l.len() - 1;
            for i in 0..l.len() {
                let (a, b) = ([dot(l[i], u), dot(l[i], v)], [dot(l[j], u), dot(l[j], v)]);
                if (a[1] > q2[1]) != (b[1] > q2[1]) && q2[0] < (b[0] - a[0]) * (q2[1] - a[1]) / (b[1] - a[1]) + a[0] {
                    inside = !inside;
                }
                j = i;
            }
        }
        if inside {
            count += 1;
        }
    }
    count % 2 == 1
}
