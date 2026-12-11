//! Prismatic solids: a stack of slabs [z0, z1] × 2D region (lines and arcs) in a frame. Booleans of
//! prisms that share an axis direction reduce to 2D booleans per slab, with exact arcs. Most
//! sketch-and-extrude parts (plates, pockets, holes, bosses along one axis) live here.

use crate::cbrep::{CEdge, CFace, Curve, Surf};
use crate::geom2::{self, Region, Rule, Seg, P2};
use crate::poly::{add, cross, dot, mul, sub, unit, Face, Solid, P3};

#[derive(Clone, Debug)]
pub struct Slab {
    pub z0: f64,
    pub z1: f64,
    pub r: Region,
}

#[derive(Clone, Debug)]
pub struct Prism {
    pub o: P3,
    pub x: P3,
    pub y: P3,
    pub z: P3,
    /// Sorted, non-overlapping.
    pub slabs: Vec<Slab>,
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
                                let (fa, fb) = (f(a), f(b));
                                Seg::Arc { c: f(c), r: r * scale, a: fa, b: if a == b { fa } else { fb }, ccw: ccw != flip }
                            }
                        })
                        .collect();
                    if flip {
                        m.iter().rev().map(|s| s.rev()).collect()
                    } else {
                        m
                    }
                })
                .collect()
        })
        .collect()
}

fn seg_eq(p: &Seg, q: &Seg, tol: f64) -> bool {
    let d = |a: P2, b: P2| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt() <= tol;
    match (*p, *q) {
        (Seg::Line { a, b }, Seg::Line { a: c, b: e }) => d(a, c) && d(b, e),
        (Seg::Arc { c, r, a, b, ccw }, Seg::Arc { c: c2, r: r2, a: a2, b: b2, ccw: k2 }) => ccw == k2 && d(c, c2) && (r - r2).abs() <= tol && d(a, a2) && d(b, b2),
        _ => false,
    }
}

impl Prism {
    pub fn new(o: P3, x: P3, z: P3, r: Region, z0: f64, z1: f64) -> Prism {
        let z = unit(z);
        let x = unit(sub(x, mul(z, dot(x, z))));
        let y = cross(z, x);
        let (z0, z1) = (z0.min(z1), z0.max(z1));
        Prism { o, x, y, z, slabs: if r.is_empty() { vec![] } else { vec![Slab { z0, z1, r }] } }
    }

    pub fn has_arcs(&self) -> bool { self.slabs.iter().any(|s| s.r.iter().flatten().flatten().any(|g| g.is_arc())) }

    fn p3(&self, q: P2, w: f64) -> P3 { add(self.o, add(add(mul(self.x, q[0]), mul(self.y, q[1])), mul(self.z, w))) }

    fn size(&self) -> f64 {
        let mut m: f64 = 0.0;
        for s in &self.slabs {
            m = m.max(s.z0.abs()).max(s.z1.abs());
            for g in s.r.iter().flatten().flatten() {
                m = m.max(g.a()[0].abs()).max(g.a()[1].abs());
            }
        }
        m + dot(self.o, self.o).sqrt()
    }

    /// Rigid motion: `f` maps points, `lin` maps directions.
    pub fn moved(&self, f: impl Fn(P3) -> P3, lin: impl Fn(P3) -> P3) -> Prism {
        Prism { o: f(self.o), x: lin(self.x), y: lin(self.y), z: lin(self.z), slabs: self.slabs.clone() }
    }

    /// Mirror image in the plane through p with unit normal n.
    pub fn mirrored(&self, p: P3, n: P3) -> Prism {
        let refl = |v: P3| sub(v, mul(n, 2.0 * dot(v, n)));
        let o = sub(self.o, mul(n, 2.0 * dot(sub(self.o, p), n)));
        // The reflected frame is left-handed; flip z (and the slab heights) to fix it.
        let slabs = self.slabs.iter().rev().map(|s| Slab { z0: -s.z1, z1: -s.z0, r: s.r.clone() }).collect();
        Prism { o, x: refl(self.x), y: refl(self.y), z: mul(refl(self.z), -1.0), slabs }
    }

    pub fn scaled(&self, c: P3, f: f64) -> Option<Prism> {
        if f <= 0.0 {
            return None;
        }
        let o = add(c, mul(sub(self.o, c), f));
        let g = |q: P2| [q[0] * f, q[1] * f];
        let slabs = self.slabs.iter().map(|s| Slab { z0: s.z0 * f, z1: s.z1 * f, r: map_region(&s.r, &g, f, false) }).collect();
        Some(Prism { o, x: self.x, y: self.y, z: self.z, slabs })
    }

    /// This prism expressed in `other`'s frame, if the axes are parallel.
    pub fn in_frame_of(&self, other: &Prism) -> Option<Prism> {
        let c = cross(self.z, other.z);
        if dot(c, c) > 1e-24 {
            return None;
        }
        if self.o == other.o && self.x == other.x && self.y == other.y && self.z == other.z {
            return Some(self.clone());
        }
        let s = if dot(self.z, other.z) > 0.0 { 1.0 } else { -1.0 };
        let d = sub(self.o, other.o);
        let (u0, v0, w0) = (dot(d, other.x), dot(d, other.y), dot(d, other.z));
        let (xx, yx, xy, yy) = (dot(self.x, other.x), dot(self.y, other.x), dot(self.x, other.y), dot(self.y, other.y));
        let f = move |q: P2| [u0 + q[0] * xx + q[1] * yx, v0 + q[0] * xy + q[1] * yy];
        let flip = s < 0.0;
        let mut slabs: Vec<Slab> = self
            .slabs
            .iter()
            .map(|sl| {
                let (z0, z1) = if s > 0.0 { (w0 + sl.z0, w0 + sl.z1) } else { (w0 - sl.z1, w0 - sl.z0) };
                Slab { z0, z1, r: map_region(&sl.r, &f, 1.0, flip) }
            })
            .collect();
        slabs.sort_by(|a, b| a.z0.total_cmp(&b.z0));
        Some(Prism { o: other.o, x: other.x, y: other.y, z: other.z, slabs })
    }

    pub fn boolean(&self, b: &Prism, rule: Rule) -> Result<Option<Prism>, String> { self.boolean_many(std::slice::from_ref(b), rule) }

    /// self (rule) (union of tools), in one 2D boolean per slab.
    pub fn boolean_many(&self, tools: &[Prism], rule: Rule) -> Result<Option<Prism>, String> {
        let mut bs = Vec::with_capacity(tools.len());
        for t in tools {
            match t.in_frame_of(self) {
                Some(b) => bs.push(b),
                None => return Ok(None),
            }
        }
        let size = bs.iter().map(|b| b.size()).fold(self.size(), f64::max);
        let tol = (1e-9 * size).max(5e-8);
        let mut zs: Vec<f64> = self.slabs.iter().chain(bs.iter().flat_map(|b| b.slabs.iter())).flat_map(|s| [s.z0, s.z1]).collect();
        zs.sort_by(|a, b| a.total_cmp(b));
        let mut levels: Vec<f64> = Vec::new();
        for z in zs {
            if levels.last().map_or(true, |&l| z - l > tol) {
                levels.push(z);
            }
        }
        let snap = |z: f64| {
            let i = levels.partition_point(|&l| l < z - tol);
            levels[i.min(levels.len() - 1)]
        };
        let sa: Vec<(f64, f64, &Region)> = self.slabs.iter().map(|s| (snap(s.z0), snap(s.z1), &s.r)).collect();
        let sb: Vec<Vec<(f64, f64, &Region)>> = bs.iter().map(|b| b.slabs.iter().map(|s| (snap(s.z0), snap(s.z1), &s.r)).collect()).collect();
        let empty: Region = vec![];
        let at = |v: &[(f64, f64, &Region)], m: f64| -> usize { v.iter().position(|s| s.0 <= m && m < s.1).unwrap_or(usize::MAX) };
        let mut slabs = Vec::new();
        for w in levels.windows(2) {
            let m = 0.5 * (w[0] + w[1]);
            let ia = at(&sa, m);
            let ra = if ia == usize::MAX { &empty } else { sa[ia].2 };
            let mut rb: Region = Vec::new();
            for v in &sb {
                let ib = at(v, m);
                if ib != usize::MAX {
                    rb.extend(v[ib].2.iter().cloned());
                }
            }
            let r = geom2::boolean(ra, &rb, rule)?;
            if !r.is_empty() {
                slabs.push(Slab { z0: w[0], z1: w[1], r });
            }
        }
        Ok(Some(Prism { o: self.o, x: self.x, y: self.y, z: self.z, slabs }))
    }

    /// Splits by the plane through p with unit normal n: (below, above), or None if the plane is
    /// neither across nor along the axis.
    pub fn split(&self, p: P3, n: P3) -> Result<Option<(Prism, Prism)>, String> {
        let nz = dot(n, self.z);
        let empty = || Prism { o: self.o, x: self.x, y: self.y, z: self.z, slabs: vec![] };
        if (nz.abs() - 1.0).abs() < 1e-12 {
            let w = dot(sub(p, self.o), self.z);
            let (mut lo, mut hi) = (empty(), empty());
            for s in &self.slabs {
                if s.z1 <= w {
                    lo.slabs.push(s.clone());
                } else if s.z0 >= w {
                    hi.slabs.push(s.clone());
                } else {
                    lo.slabs.push(Slab { z0: s.z0, z1: w, r: s.r.clone() });
                    hi.slabs.push(Slab { z0: w, z1: s.z1, r: s.r.clone() });
                }
            }
            return Ok(Some(if nz > 0.0 { (lo, hi) } else { (hi, lo) }));
        }
        if nz.abs() > 1e-12 {
            return Ok(None);
        }
        let d = sub(p, self.o);
        let q = [dot(d, self.x), dot(d, self.y)];
        let m = [dot(n, self.x), dot(n, self.y)];
        let t = [-m[1], m[0]];
        let big = 4.0 * self.size() + 10.0;
        let half = |s: f64| -> Region {
            let c = |a: f64, b: f64| [q[0] + t[0] * a + m[0] * b * s, q[1] + t[1] * a + m[1] * b * s];
            let pts = [c(-big, 0.0), c(big, 0.0), c(big, big), c(-big, big)];
            let mut l: Vec<Seg> = (0..4).map(|i| Seg::Line { a: pts[i], b: pts[(i + 1) % 4] }).collect();
            if geom2::loop_area(&l) < 0.0 {
                l = l.iter().rev().map(|g| g.rev()).collect();
            }
            vec![vec![l]]
        };
        let (hb, ha) = (half(-1.0), half(1.0));
        let (mut lo, mut hi) = (empty(), empty());
        for s in &self.slabs {
            let rl = geom2::boolean(&s.r, &hb, Rule::Intersect)?;
            let rh = geom2::boolean(&s.r, &ha, Rule::Intersect)?;
            if !rl.is_empty() {
                lo.slabs.push(Slab { z0: s.z0, z1: s.z1, r: rl });
            }
            if !rh.is_empty() {
                hi.slabs.push(Slab { z0: s.z0, z1: s.z1, r: rh });
            }
        }
        Ok(Some((lo, hi)))
    }

    fn edge(&self, s: &Seg, w: f64) -> CEdge {
        match *s {
            Seg::Line { a, b } => CEdge { a: self.p3(a, w), b: self.p3(b, w), curve: Curve::Line, uv: None },
            Seg::Arc { c, r, a, b, ccw } => CEdge {
                a: self.p3(a, w),
                b: self.p3(b, w),
                curve: Curve::Circle { c: self.p3(c, w), n: if ccw { self.z } else { mul(self.z, -1.0) }, r, full: a == b },
                uv: None,
            },
        }
    }

    fn cap(&self, r: &Region, w: f64, up: bool, out: &mut Vec<CFace>) {
        let n = if up { self.z } else { mul(self.z, -1.0) };
        let d = -dot(n, self.p3([0.0, 0.0], w));
        for sh in r {
            let loops = sh
                .iter()
                .map(|l| {
                    if up {
                        l.iter().map(|s| self.edge(s, w)).collect()
                    } else {
                        l.iter().rev().map(|s| self.edge(&s.rev(), w)).collect()
                    }
                })
                .collect();
            out.push(CFace { surf: Surf::Plane { n, d }, loops });
        }
    }

    fn wall(&self, s: &Seg, z0: f64, z1: f64, out: &mut Vec<CFace>) {
        let bottom = self.edge(s, z0);
        let top = self.edge(&s.rev(), z1);
        let up = CEdge { a: bottom.b, b: top.a, curve: Curve::Line, uv: None };
        let down = CEdge { a: top.b, b: bottom.a, curve: Curve::Line, uv: None };
        let surf = match *s {
            Seg::Line { .. } => {
                let n = unit(cross(sub(bottom.b, bottom.a), self.z));
                Surf::Plane { n, d: -dot(n, bottom.a) }
            }
            Seg::Arc { c, r, a, b, ccw } => {
                let start = if ccw { a } else { b };
                let xr = unit(sub(self.p3(start, 0.0), self.p3(c, 0.0)));
                Surf::Cyl { o: self.p3(c, 0.0), a: self.z, r, xref: xr, span: geom2::sweep(c, a, b, ccw), outward: ccw }
            }
        };
        out.push(CFace { surf, loops: vec![vec![bottom, up, top, down]] });
    }

    /// The faces of the solid (caps between differing slabs, walls merged up through equal edges).
    pub fn faces(&self) -> Result<Vec<CFace>, String> {
        let tol = (1e-9 * self.size()).max(5e-8);
        let mut out = Vec::new();
        let mut merged: Vec<Slab> = Vec::new();
        for s in &self.slabs {
            if let Some(last) = merged.last_mut() {
                if (last.z1 - s.z0).abs() <= tol {
                    let top = geom2::boolean(&last.r, &s.r, Rule::Difference)?;
                    let bot = geom2::boolean(&s.r, &last.r, Rule::Difference)?;
                    if top.is_empty() && bot.is_empty() {
                        last.z1 = s.z1;
                        continue;
                    }
                    self.cap(&top, s.z0, true, &mut out);
                    self.cap(&bot, s.z0, false, &mut out);
                    merged.push(s.clone());
                    continue;
                }
                self.cap(&last.r.clone(), last.z1, true, &mut out);
            }
            self.cap(&s.r, s.z0, false, &mut out);
            merged.push(s.clone());
        }
        if let Some(last) = merged.last() {
            self.cap(&last.r, last.z1, true, &mut out);
        }
        // Walls, extended through slabs where the same segment continues.
        let mut walls: Vec<(Seg, f64, f64)> = Vec::new();
        let mut active: Vec<usize> = Vec::new();
        for s in &merged {
            let mut next = Vec::new();
            for g in s.r.iter().flatten().flatten() {
                let hit = active.iter().copied().find(|&i| (walls[i].2 - s.z0).abs() <= tol && seg_eq(&walls[i].0, g, tol));
                match hit {
                    Some(i) => {
                        walls[i].2 = s.z1;
                        next.push(i);
                    }
                    None => {
                        walls.push((*g, s.z0, s.z1));
                        next.push(walls.len() - 1);
                    }
                }
            }
            active = next;
        }
        for (g, z0, z1) in &walls {
            self.wall(g, *z0, *z1, &mut out);
        }
        Ok(out)
    }

    /// As planar faces (only without arcs).
    pub fn to_poly(&self) -> Result<Solid, String> {
        let mut faces = Vec::new();
        for f in self.faces()? {
            let Surf::Plane { n, d } = f.surf else { return Err("arcs".into()) };
            faces.push(Face { n, d, loops: f.loops.iter().map(|l| l.iter().map(|e| e.a).collect()).collect() });
        }
        Ok(Solid { faces })
    }

    /// A planar solid as a prism along `frame`'s axis, if all its faces are across or along it.
    pub fn from_poly(s: &Solid, frame: &Prism) -> Result<Option<Prism>, String> {
        let z = frame.z;
        let mut ws: Vec<f64> = Vec::new();
        for f in &s.faces {
            let c = dot(f.n, z);
            if (c.abs() - 1.0).abs() < 1e-12 {
                if let Some(p) = f.loops.first().and_then(|l| l.first()) {
                    ws.push(dot(sub(*p, frame.o), z));
                }
            } else if c.abs() > 1e-12 {
                return Ok(None);
            }
        }
        ws.sort_by(|a, b| a.total_cmp(b));
        let (lo, hi) = s.bbox();
        let tol = (1e-9 * (0..3).map(|k| (hi[k] - lo[k]).abs()).fold(0.0, f64::max)).max(5e-8);
        ws.dedup_by(|a, b| (*a - *b).abs() <= tol);
        let mut p = Prism { o: frame.o, x: frame.x, y: frame.y, z, slabs: vec![] };
        for w in ws.windows(2) {
            let m = 0.5 * (w[0] + w[1]);
            let plane_o = add(frame.o, mul(z, m));
            let polys = crate::poly::section_at(s, z, -dot(z, plane_o), plane_o, frame.x, frame.y);
            let r = geom2::from_polygons(&polys)?;
            if !r.is_empty() {
                p.slabs.push(Slab { z0: w[0], z1: w[1], r });
            }
        }
        Ok(Some(p))
    }
}
