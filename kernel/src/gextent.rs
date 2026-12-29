//! The box round a solid, a face or an edge: from the extreme points of the exact curves and
//! surfaces, not from a mesh.

use crate::gbrep::*;
use crate::geom::*;
use crate::gxsect::FaceDomain;
use std::f64::consts::{PI, TAU};

#[derive(Clone, Copy, Debug)]
pub struct Extent {
    pub lo: P3,
    pub hi: P3,
}

impl Extent {
    pub fn empty() -> Extent { Extent { lo: [f64::INFINITY; 3], hi: [f64::NEG_INFINITY; 3] } }
    pub fn put(&mut self, p: P3) {
        for k in 0..3 {
            self.lo[k] = self.lo[k].min(p[k]);
            self.hi[k] = self.hi[k].max(p[k]);
        }
    }
    pub fn full(&self) -> bool { self.lo.iter().chain(&self.hi).all(|x| x.is_finite()) }
    /// How far apart two boxes are at least.
    pub fn gap(&self, b: &Extent) -> f64 {
        len(std::array::from_fn(|k| (self.lo[k] - b.hi[k]).max(b.lo[k] - self.hi[k]).max(0.0)))
    }
    /// Whether p would make the box larger.
    fn beyond(&self, p: P3) -> bool { (0..3).any(|k| p[k] < self.lo[k] || p[k] > self.hi[k]) }

    /// Whether a curve or surface with these poles lies in the box already: it never leaves their hull while no weight is
    /// negative.
    fn holds(&self, pw: &[[f64; 4]]) -> bool {
        pw.iter().all(|p| p[3] > 0.0 && !self.beyond([p[0] / p[3], p[1] / p[3], p[2] / p[3]]))
    }

    pub fn edge(&mut self, g: &GBrep, e: usize) {
        let ed = &g.edges[e];
        self.put(g.verts[ed.v0].p);
        self.put(g.verts[ed.v1].p);
        let Some(c) = &ed.curve else { return };
        let (a, b) = (ed.t0.min(ed.t1), ed.t0.max(ed.t1));
        self.put(c.at(a));
        self.put(c.at(b));
        let round = match c {
            Curve::Line { .. } => return,
            Curve::Circle { ax, r } => Some((ax, *r, *r)),
            Curve::Ellipse { ax, a, b } => Some((ax, *a, *b)),
            Curve::Nurbs(_) => None,
        };
        if let Some((ax, m, n)) = round {
            for k in 0..3 {
                let s = (n * ax.y[k]).atan2(m * ax.x[k]);
                for t in [s, s + PI] {
                    let t = a + (t - a).rem_euclid(TAU);
                    if t <= b {
                        self.put(c.at(t));
                    }
                }
            }
            return;
        }
        // Where a coordinate stops growing, between samples in every span.
        let Curve::Nurbs(n) = c else { return };
        if self.holds(&n.pw) {
            return;
        }
        let mut ks: Vec<f64> = n.kn.distinct().0.into_iter().filter(|&k| k > a && k < b).collect();
        ks.insert(0, a);
        ks.push(b);
        const N: usize = 8;
        for w in ks.windows(2) {
            let at = |i: usize| w[0] + (w[1] - w[0]) * (i as f64 / N as f64).clamp(1e-9, 1.0 - 1e-9);
            for i in 0..N {
                let (l, h) = (at(i), at(i + 1));
                let (p, q) = (c.d1(l), c.d1(h));
                self.put(p.0);
                self.put(q.0);
                for k in (0..3).filter(|&k| p.1[k] * q.1[k] < 0.0) {
                    let (mut l, mut h) = (l, h);
                    for _ in 0..50 {
                        let m = 0.5 * (l + h);
                        if c.d1(m).1[k] * p.1[k] > 0.0 { l = m } else { h = m }
                    }
                    self.put(c.at(0.5 * (l + h)));
                }
            }
        }
    }

    pub fn face(&mut self, g: &GBrep, f: usize) {
        for &(e, _) in g.faces[f].wires.iter().flatten() {
            self.edge(g, e);
        }
        self.inside(g, f, &Default::default());
    }

    /// The extreme points inside a face. Flat and straight-lined faces have none.
    /// `size` is that of the whole body, worked out once for all its faces.
    fn inside(&mut self, g: &GBrep, f: usize, size: &std::cell::OnceCell<f64>) {
        let s = &g.faces[f].surf;
        if matches!(s, Surface::Nurbs(n) if self.holds(&n.pw)) {
            return;
        }
        let mut at: Vec<P3> = Vec::new();
        match s {
            Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Extrusion(..) => return,
            Surface::Sphere(a, r) => {
                for k in 0..3 {
                    for r in [*r, -r] {
                        let mut p = a.o;
                        p[k] += r;
                        at.push(p);
                    }
                }
            }
            Surface::Torus(a, m, r) => {
                for k in 0..3 {
                    let e: P3 = std::array::from_fn(|i| f64::from(i == k));
                    let flat = sub(e, mul(a.z, a.z[k]));
                    // Straight across the axis every direction reaches as far: any will do.
                    let d = if len(flat) > 1e-12 { unit(flat) } else { a.x };
                    for d in [d, mul(d, -1.0)] {
                        let c = madd(a.o, d, *m);
                        at.extend([madd(c, e, *r), madd(c, e, -r)]);
                    }
                }
            }
            Surface::Nurbs(_) | Surface::Revolution(..) => {
                let polys = crate::gshell::wire_polys(g, &g.faces[f], f64::INFINITY);
                let (lo, hi) = polys.iter().flatten().fold(([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]), |m, q| ([m.0[0].min(q[0]), m.0[1].min(q[1])], [m.1[0].max(q[0]), m.1[1].max(q[1])]));
                if !(hi[0] > lo[0] && hi[1] > lo[1]) {
                    return;
                }
                let n = |k: usize| match s {
                    Surface::Nurbs(n) => (4 * (if k == 0 { &n.ku } else { &n.kv }).distinct().0.len()).clamp(12, 96),
                    _ => 32,
                };
                let n = [n(0), n(1)];
                let uv = |i: usize, j: usize| [lo[0] + (hi[0] - lo[0]) * i as f64 / n[0] as f64, lo[1] + (hi[1] - lo[1]) * j as f64 / n[1] as f64];
                let grid: Vec<P3> = (0..=n[0]).flat_map(|i| (0..=n[1]).map(move |j| (i, j))).map(|(i, j)| { let q = uv(i, j); s.at(q[0], q[1]) }).collect();
                let step = [(hi[0] - lo[0]) / n[0] as f64, (hi[1] - lo[1]) / n[1] as f64];
                for k in 0..3 {
                    for sg in [1.0, -1.0] {
                        for i in 0..=n[0] {
                            for j in 0..=n[1] {
                                let h = |i: usize, j: usize| sg * grid[i * (n[1] + 1) + j][k];
                                let here = h(i, j);
                                let top = (i.max(1) - 1..=(i + 1).min(n[0])).all(|a| (j.max(1) - 1..=(j + 1).min(n[1])).all(|b| h(a, b) <= here));
                                if top {
                                    at.push(climb(s, uv(i, j), step, k, sg, lo, hi));
                                }
                            }
                        }
                    }
                }
            }
        }
        at.retain(|p| self.beyond(*p));
        if at.is_empty() {
            return;
        }
        let whole = matches!(s, Surface::Sphere(..) | Surface::Torus(..)) && g.faces[f].wires.iter().flatten().all(|&(e, _)| g.edges[e].curve.is_none() || g.faces[f].wires.iter().flatten().filter(|u| u.0 == e).count() == 2);
        let size = *size.get_or_init(|| { let (lo, hi) = crate::gprim::bbox(g); dist(lo, hi) });
        let scale = size.max(match s { Surface::Sphere(_, r) => 2.0 * r, Surface::Torus(_, m, r) => 2.0 * (m + r), _ => 0.0 });
        let dom = if whole { None } else { FaceDomain::new(g, f, scale) };
        for p in at {
            // Too near the boundary to tell: the boundary's own extreme point is as good.
            if whole || dom.as_ref().and_then(|d| d.holds(p)).is_some_and(|x| x.0) {
                self.put(p);
            }
        }
    }
}

/// Uphill in one coordinate from a grid point, by halving steps.
fn climb(s: &Surface, mut q: P2, step: P2, k: usize, sg: f64, lo: P2, hi: P2) -> P3 {
    let h = |q: P2| sg * s.at(q[0], q[1])[k];
    let mut best = h(q);
    let mut d = step;
    for _ in 0..60 {
        // The top of the parabola through three points, each way in turn.
        let mut moved = false;
        for a in 0..2 {
            let mut e = [0.0; 2];
            e[a] = d[a];
            let at = |t: f64| [(q[0] + t * e[0]).clamp(lo[0], hi[0]), (q[1] + t * e[1]).clamp(lo[1], hi[1])];
            let (l, r) = (h(at(-1.0)), h(at(1.0)));
            let den = l - 2.0 * best + r;
            let t = if den < 0.0 { (0.5 * (l - r) / den).clamp(-1.0, 1.0) } else if r > l { 1.0 } else { -1.0 };
            let v = h(at(t));
            if v > best {
                moved |= v > best + 1e-15 * best.abs();
                (q, best) = (at(t), v);
            }
        }
        if !moved {
            d = [0.35 * d[0], 0.35 * d[1]];
            if d[0].abs() < 1e-9 * step[0].abs() {
                break;
            }
        }
    }
    s.at(q[0], q[1])
}

/// The box round the whole solid.
pub fn bounds(g: &GBrep) -> Extent {
    let mut b = Extent::empty();
    // The corners first: most of what follows then lies inside already and costs nothing.
    g.edges.iter().for_each(|e| [e.v0, e.v1].into_iter().for_each(|v| b.put(g.verts[v].p)));
    (0..g.edges.len()).for_each(|e| b.edge(g, e));
    let size = Default::default();
    (0..g.faces.len()).for_each(|f| b.inside(g, f, &size));
    b
}

/// A box a solid of a body surely lies in, quickly: from whole circles and from poles.
pub fn loose_bounds(g: &GBrep, solid: usize) -> Extent {
    let mut b = Extent::empty();
    let round = |b: &mut Extent, o: P3, r: f64| [o.map(|x| x - r), o.map(|x| x + r)].into_iter().for_each(|p| b.put(p));
    let hull = |b: &mut Extent, pw: &[[f64; 4]]| {
        for p in pw {
            // With a weight that is not positive the curve may leave its poles.
            let q = if p[3] > 0.0 { [p[0] / p[3], p[1] / p[3], p[2] / p[3]] } else { [f64::INFINITY; 3] };
            b.put(q);
            if p[3] <= 0.0 { b.put([f64::NEG_INFINITY; 3]); }
        }
    };
    for f in g.solids[solid].iter().flat_map(|&s| &g.shells[s]).map(|&f| &g.faces[f]) {
        for &(e, _) in f.wires.iter().flatten() {
            let e = &g.edges[e];
            [e.v0, e.v1].into_iter().for_each(|v| b.put(g.verts[v].p));
            match &e.curve {
                Some(Curve::Circle { ax, r }) => round(&mut b, ax.o, *r),
                Some(Curve::Ellipse { ax, a, .. }) => round(&mut b, ax.o, *a),
                Some(Curve::Nurbs(n)) => hull(&mut b, &n.pw),
                Some(Curve::Line { .. }) | None => {}
            }
        }
        match &f.surf {
            // Bounded by their edges.
            Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Extrusion(..) => {}
            Surface::Sphere(ax, r) => round(&mut b, ax.o, *r),
            Surface::Torus(ax, m, r) => round(&mut b, ax.o, m + r),
            Surface::Nurbs(n) => hull(&mut b, &n.pw),
            Surface::Revolution(..) => return Extent { lo: [f64::NEG_INFINITY; 3], hi: [f64::INFINITY; 3] },
        }
    }
    b
}

/// The length of an edge.
pub fn edge_length(e: &GEdge) -> f64 {
    let Some(c) = &e.curve else { return 0.0 };
    match c {
        Curve::Line { .. } => (e.t1 - e.t0).abs(),
        Curve::Circle { r, .. } => r * (e.t1 - e.t0).abs(),
        _ => crate::gmass::arc_length(c, e.t0, e.t1),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_boxes() {
        let near = |b: Extent, lo: P3, hi: P3| assert!(dist(b.lo, lo) < 1e-9 && dist(b.hi, hi) < 1e-9, "{:?} {:?}", b.lo, b.hi);
        near(bounds(&crate::gprim::sphere_brep([1.0, 2.0, 3.0], unit([1.0, 1.0, 0.0]), [0.0, 0.0, 1.0], 2.0)), [-1.0, 0.0, 1.0], [3.0, 4.0, 5.0]);
        near(bounds(&crate::gprim::torus_brep(Ax::new([0.0; 3], [0.0, 0.0, 1.0], None), 5.0, 1.0)), [-6.0, -6.0, -1.0], [6.0, 6.0, 1.0]);
        let s = 0.5f64.sqrt();
        let h = 5.0 * s + 1.0;
        near(bounds(&crate::gprim::torus_brep(Ax::new([0.0; 3], [s, 0.0, s], None), 5.0, 1.0)), [-h, -6.0, -h], [h, 6.0, h]);
    }
}
