//! B-rep with planar and cylindrical faces, line and circle edges: assembly from a soup of faces
//! (weld vertices, split edges at T-junctions, pair half-edges around each edge, group shells) and
//! output as OCCT BREP text with parameter curves on the cylinders.

use crate::fxhash::FxMap;
use crate::poly::{add, cross, dot, mul, sub, unit, P3};
use std::f64::consts::TAU;
use std::fmt::Write;

#[derive(Clone, Copy, Debug)]
pub enum Curve {
    Line,
    /// Circle about c with unit normal n; the edge runs counter-clockwise about n from a to b.
    Circle { c: P3, n: P3, r: f64, full: bool },
    /// A pole: a point where a face's boundary runs along a parameter line (needs `uv`).
    Degenerate,
}

/// Parameter line of an edge use on its face: origin and direction (unit speed in the edge's
/// own parameter, from a to b).
pub type Uv = ([f64; 2], [f64; 2]);

#[derive(Clone, Copy, Debug)]
pub struct CEdge {
    pub a: P3,
    pub b: P3,
    pub curve: Curve,
    /// Parameter line on the face's surface, given by builders that know it (surfaces of
    /// revolution); computed otherwise.
    pub uv: Option<Uv>,
}

#[derive(Clone, Copy, Debug)]
pub enum Surf {
    /// Outward unit normal n; plane n·x + d = 0.
    Plane { n: P3, d: f64 },
    /// Axis through o along unit a, radius r. The face spans angles [0, span] counter-clockwise
    /// about a from xref. outward: the solid's outward normal points away from the axis.
    Cyl { o: P3, a: P3, r: f64, xref: P3, span: f64, outward: bool },
    /// OCCT elementary surface with its frame (o, z, x, y): kind 2 cylinder (p0 = radius),
    /// 3 cone (p0 = radius at o, p1 = semi-angle), 4 sphere (p0), 5 torus (p0 major, p1 minor).
    /// Its edges carry their parameter lines.
    Elem { kind: u8, o: P3, z: P3, x: P3, y: P3, p0: f64, p1: f64 },
}

impl Surf {
    fn eval(&self, u: f64, v: f64) -> P3 {
        let Surf::Elem { kind, o, z, x, y, p0, p1 } = *self else { unreachable!() };
        let e = add(mul(x, u.cos()), mul(y, u.sin()));
        match kind {
            2 => add(o, add(mul(e, p0), mul(z, v))),
            3 => add(o, add(mul(e, p0 + v * p1.sin()), mul(z, v * p1.cos()))),
            4 => add(o, add(mul(e, p0 * v.cos()), mul(z, p0 * v.sin()))),
            _ => add(o, add(mul(e, p0 + p1 * v.cos()), mul(z, p1 * v.sin()))),
        }
    }
    /// Outward normal at p (the surface's own orientation: du × dv).
    fn normal(&self, p: P3) -> P3 {
        match *self {
            Surf::Plane { n, .. } => n,
            Surf::Cyl { o, a, outward, .. } => {
                let q = sub(p, o);
                let rd = unit(sub(q, mul(a, dot(q, a))));
                if outward { rd } else { mul(rd, -1.0) }
            }
            Surf::Elem { kind, o, z, x, y, p0, p1 } => {
                let q = sub(p, o);
                let (h, rho) = (dot(q, z), len(sub(q, mul(z, dot(q, z)))));
                let u = dot(q, y).atan2(dot(q, x));
                let v = match kind {
                    2 => h,
                    3 => h / p1.cos(),
                    4 => (h / p0).clamp(-1.0, 1.0).asin(),
                    _ => h.atan2(rho - p0),
                };
                let d = 1e-6;
                let du = sub(self.eval(u + d, v), self.eval(u - d, v));
                let dv = sub(self.eval(u, v + d), self.eval(u, v - d));
                unit(cross(du, dv))
            }
        }
    }
}

/// A face: loops counter-clockwise about the outward normal, outer loop first.
#[derive(Clone, Debug)]
pub struct CFace {
    pub surf: Surf,
    pub loops: Vec<Vec<CEdge>>,
}

#[derive(Clone, Copy, Debug)]
struct Group {
    s: u32,
    e: u32,
    /// Canonical geometry: lines from s to e; circles counter-clockwise about n from s to e.
    curve: Curve,
    mid: P3,
}

pub struct CBrep {
    pub verts: Vec<P3>,
    groups: Vec<Group>,
    pub faces: Vec<(Surf, Vec<Vec<(usize, bool)>>)>,
    pub shells: Vec<Vec<usize>>,
    /// Given parameter lines per face, loop, use.
    uvs: Vec<Vec<Vec<Option<Uv>>>>,
}

fn canon(n: P3) -> (P3, bool) {
    for k in 0..3 {
        if n[k].abs() > 1e-9 {
            return if n[k] > 0.0 { (n, false) } else { (mul(n, -1.0), true) };
        }
    }
    (n, false)
}

/// Angle of p about n from the unit vector x (⟂ n), in [0, 2π).
fn angle_about(c: P3, n: P3, x: P3, p: P3) -> f64 {
    let q = sub(p, c);
    let y = cross(n, x);
    dot(q, y).atan2(dot(q, x)).rem_euclid(TAU)
}

fn len(a: P3) -> f64 { dot(a, a).sqrt() }

struct HalfEdge {
    va: u32,
    vb: u32,
    curve: Curve,
    uv: Option<Uv>,
}

fn circle_mid(verts: &[P3], h: &HalfEdge) -> (P3, f64) {
    let Curve::Circle { c, n, r, full } = h.curve else { unreachable!() };
    let a = verts[h.va as usize];
    let xa = unit(sub(a, c));
    let sw = if full { TAU } else { angle_about(c, n, xa, verts[h.vb as usize]) };
    let ya = cross(n, xa);
    (add(c, add(mul(xa, r * (sw / 2.0).cos()), mul(ya, r * (sw / 2.0).sin()))), sw)
}

pub fn assemble(faces: &[CFace]) -> Result<CBrep, String> {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for f in faces {
        for l in &f.loops {
            for e in l {
                for p in [e.a, e.b] {
                    for k in 0..3 {
                        lo[k] = lo[k].min(p[k]);
                        hi[k] = hi[k].max(p[k]);
                    }
                }
            }
        }
    }
    let size = (0..3).map(|k| hi[k] - lo[k]).fold(0.0, f64::max).max(1e-300);
    let tol = (1e-9 * size).max(5e-8);
    // Weld.
    let cell = tol * 4.0;
    let ckey = |p: P3| ((p[0] / cell).floor() as i64, (p[1] / cell).floor() as i64, (p[2] / cell).floor() as i64);
    let mut grid: FxMap<(i64, i64, i64), Vec<u32>> = FxMap::default();
    let mut verts: Vec<P3> = Vec::new();
    let mut weld = |p: P3, verts: &mut Vec<P3>| -> u32 {
        let (x, y, z) = ckey(p);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(v) = grid.get(&(x + dx, y + dy, z + dz)) {
                        for &i in v {
                            let d = sub(p, verts[i as usize]);
                            if dot(d, d) <= tol * tol {
                                return i;
                            }
                        }
                    }
                }
            }
        }
        let i = verts.len() as u32;
        verts.push(p);
        grid.entry((x, y, z)).or_default().push(i);
        i
    };
    let mut fl: Vec<(Surf, Vec<Vec<HalfEdge>>)> = Vec::with_capacity(faces.len());
    for f in faces {
        let mut loops = Vec::new();
        for l in &f.loops {
            let mut hl = Vec::new();
            for e in l {
                let va = weld(e.a, &mut verts);
                let vb = weld(e.b, &mut verts);
                let keep = match e.curve {
                    Curve::Line => va != vb,
                    Curve::Circle { full, .. } => full || va != vb,
                    Curve::Degenerate => true,
                };
                if keep {
                    hl.push(HalfEdge { va, vb, curve: e.curve, uv: e.uv });
                }
            }
            if !hl.is_empty() {
                loops.push(hl);
            }
        }
        if !loops.is_empty() {
            fl.push((f.surf, loops));
        }
    }
    // T-junctions.
    let mut by: [Vec<u32>; 3] = [(0..verts.len() as u32).collect(), Vec::new(), Vec::new()];
    by[1] = by[0].clone();
    by[2] = by[0].clone();
    for k in 0..3 {
        by[k].sort_by(|&i, &j| verts[i as usize][k].total_cmp(&verts[j as usize][k]));
    }
    let keys: [Vec<f64>; 3] = std::array::from_fn(|k| by[k].iter().map(|&i| verts[i as usize][k]).collect());
    let range = |k: usize, lo: f64, hi: f64| -> &[u32] {
        let s0 = keys[k].partition_point(|&x| x < lo);
        let s1 = keys[k].partition_point(|&x| x <= hi);
        &by[k][s0..s1]
    };
    let mut hits: Vec<(f64, u32)> = Vec::new();
    for (_, loops) in fl.iter_mut() {
        for l in loops.iter_mut() {
            let mut out = Vec::with_capacity(l.len());
            for h in l.iter() {
                hits.clear();
                let pa = verts[h.va as usize];
                let pb = verts[h.vb as usize];
                match h.curve {
                    Curve::Degenerate => {}
                    Curve::Line => {
                        let ab = sub(pb, pa);
                        let len2 = dot(ab, ab);
                        let k = (0..3).min_by(|&i, &j| ab[i].abs().total_cmp(&ab[j].abs())).unwrap();
                        for &v in range(k, pa[k].min(pb[k]) - 2.0 * tol, pa[k].max(pb[k]) + 2.0 * tol) {
                            if v == h.va || v == h.vb {
                                continue;
                            }
                            let ap = sub(verts[v as usize], pa);
                            let t = dot(ap, ab) / len2;
                            if t <= 0.0 || t >= 1.0 {
                                continue;
                            }
                            let perp = sub(ap, mul(ab, t));
                            if dot(perp, perp) <= tol * tol * 4.0 {
                                hits.push((t, v));
                            }
                        }
                    }
                    Curve::Circle { c, n, r, full } => {
                        let xa = unit(sub(pa, c));
                        let sw = if full { TAU } else { angle_about(c, n, xa, pb) };
                        let ext = |k: usize| r * (1.0 - n[k] * n[k]).max(0.0).sqrt();
                        let k = (0..3).min_by(|&i, &j| ext(i).total_cmp(&ext(j))).unwrap();
                        let eps = 2.0 * tol / r;
                        for &v in range(k, c[k] - ext(k) - 2.0 * tol, c[k] + ext(k) + 2.0 * tol) {
                            if v == h.va || v == h.vb {
                                continue;
                            }
                            let q = sub(verts[v as usize], c);
                            let hgt = dot(q, n);
                            if hgt.abs() > 2.0 * tol {
                                continue;
                            }
                            let rad = len(sub(q, mul(n, hgt)));
                            if (rad - r).abs() > 2.0 * tol {
                                continue;
                            }
                            let phi = angle_about(c, n, xa, verts[v as usize]);
                            if phi > eps && phi < sw - eps {
                                hits.push((phi, v));
                            }
                        }
                    }
                }
                if hits.is_empty() {
                    out.push(HalfEdge { va: h.va, vb: h.vb, curve: h.curve, uv: h.uv });
                    continue;
                }
                hits.sort_by(|p, q| p.0.total_cmp(&q.0));
                hits.dedup_by_key(|x| x.1);
                let sub_curve = match h.curve {
                    Curve::Circle { c, n, r, .. } => Curve::Circle { c, n, r, full: false },
                    c => c,
                };
                let mut prev = h.va;
                for &(_, v) in hits.iter() {
                    out.push(HalfEdge { va: prev, vb: v, curve: sub_curve, uv: None });
                    prev = v;
                }
                out.push(HalfEdge { va: prev, vb: h.vb, curve: sub_curve, uv: None });
            }
            *l = out;
        }
    }
    // Group half-edges into edges.
    let mut groups: Vec<Group> = Vec::new();
    let mut uses: Vec<Vec<(usize, bool)>> = Vec::new();
    let mut index: FxMap<(u32, u32, u8), Vec<usize>> = FxMap::default();
    let mut floops: Vec<Vec<Vec<(usize, bool)>>> = Vec::with_capacity(fl.len());
    let mut fuvs: Vec<Vec<Vec<Option<Uv>>>> = Vec::with_capacity(fl.len());
    for (fi, (_, loops)) in fl.iter().enumerate() {
        let mut fls = Vec::new();
        let mut fus = Vec::new();
        for l in loops {
            let mut out = Vec::with_capacity(l.len());
            fus.push(l.iter().map(|h| h.uv).collect::<Vec<_>>());
            for h in l {
                if let Curve::Degenerate = h.curve {
                    groups.push(Group { s: h.va, e: h.vb, curve: Curve::Degenerate, mid: verts[h.va as usize] });
                    uses.push(vec![(fi, true)]);
                    out.push((groups.len() - 1, true));
                    continue;
                }
                let (key, fwd, curve, mid) = match h.curve {
                    Curve::Degenerate => unreachable!(),
                    Curve::Line => {
                        let (s, e) = if h.va < h.vb { (h.va, h.vb) } else { (h.vb, h.va) };
                        ((s, e, 0u8), h.va < h.vb, Curve::Line, mul(add(verts[h.va as usize], verts[h.vb as usize]), 0.5))
                    }
                    Curve::Circle { c, n, r, full } => {
                        let (m, _) = circle_mid(&verts, h);
                        let (cn, flipped) = canon(n);
                        let (s, e) = if flipped { (h.vb, h.va) } else { (h.va, h.vb) };
                        ((s, e, 1u8), !flipped, Curve::Circle { c, n: cn, r, full }, m)
                    }
                };
                let cand = index.entry(key).or_default();
                let found = cand.iter().copied().find(|&g| {
                    let gr = &groups[g];
                    let d = sub(gr.mid, mid);
                    let same_r = match (gr.curve, curve) {
                        (Curve::Circle { r: r1, .. }, Curve::Circle { r: r2, .. }) => (r1 - r2).abs() <= 4.0 * tol,
                        _ => true,
                    };
                    same_r && dot(d, d) <= 100.0 * tol * tol
                });
                let g = match found {
                    Some(g) => g,
                    None => {
                        groups.push(Group { s: key.0, e: key.1, curve, mid });
                        uses.push(Vec::new());
                        cand.push(groups.len() - 1);
                        groups.len() - 1
                    }
                };
                uses[g].push((fi, fwd));
                out.push((g, fwd));
            }
            fls.push(out);
        }
        floops.push(fls);
        fuvs.push(fus);
    }
    // Pair around each edge; union faces into shells.
    let mut parent: Vec<usize> = (0..fl.len()).collect();
    fn find(p: &mut Vec<usize>, mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    for (g, us) in uses.iter().enumerate() {
        let gr = groups[g];
        if let Curve::Degenerate = gr.curve {
            continue;
        }
        let fwd = us.iter().filter(|u| u.1).count();
        if fwd * 2 != us.len() {
            return Err(format!("open edge {:?} -> {:?} ({} uses, {} forward)", verts[gr.s as usize], verts[gr.e as usize], us.len(), fwd));
        }
        if us.len() == 2 {
            let (x, y) = (find(&mut parent, us[0].0), find(&mut parent, us[1].0));
            parent[x] = y;
            continue;
        }
        let m = gr.mid;
        let e = match gr.curve {
            Curve::Line | Curve::Degenerate => unit(sub(verts[gr.e as usize], verts[gr.s as usize])),
            Curve::Circle { c, n, .. } => unit(cross(n, sub(m, c))),
        };
        let helper = if e[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let x0 = unit(cross(helper, e));
        let y0 = cross(e, x0);
        let normal_at = |s: &Surf| -> P3 { s.normal(m) };
        let mut ang: Vec<(f64, usize, bool)> = us
            .iter()
            .map(|&(fi, f)| {
                let n = normal_at(&fl[fi].0);
                let w = cross(n, if f { e } else { mul(e, -1.0) });
                (dot(w, y0).atan2(dot(w, x0)), fi, f)
            })
            .collect();
        ang.sort_by(|p, q| p.0.partial_cmp(&q.0).unwrap().then(q.2.cmp(&p.2)));
        let k = ang.len();
        for i in 0..k {
            if !ang[i].2 {
                let j = (i + 1) % k;
                if !ang[j].2 {
                    return Err(format!("non-manifold edge {:?} -> {:?}", verts[gr.s as usize], verts[gr.e as usize]));
                }
                let (x, y) = (find(&mut parent, ang[i].1), find(&mut parent, ang[j].1));
                parent[x] = y;
            }
        }
    }
    let mut shells: FxMap<usize, Vec<usize>> = FxMap::default();
    for i in 0..fl.len() {
        let r = find(&mut parent, i);
        shells.entry(r).or_default().push(i);
    }
    let mut shells: Vec<Vec<usize>> = shells.into_values().collect();
    shells.sort();
    let faces = fl.into_iter().zip(floops).map(|((s, _), l)| (s, l)).collect();
    Ok(CBrep { verts, groups, faces, shells, uvs: fuvs })
}

/// Frame of a cylindrical face: origin, Z (± axis, so that the surface normal is outward), X, Y.
fn cyl_frame(s: &Surf) -> (P3, P3, P3, P3, P3) {
    let Surf::Cyl { o, a, xref, outward, .. } = *s else { unreachable!() };
    let z = if outward { a } else { mul(a, -1.0) };
    (o, a, z, xref, cross(a, xref))
}

impl CBrep {
    fn edge_param(&self, g: &Group) -> (P3, P3, f64) {
        let s = self.verts[g.s as usize];
        match g.curve {
            Curve::Line => {
                let d = sub(self.verts[g.e as usize], s);
                let l = len(d);
                (s, mul(d, 1.0 / l), l)
            }
            Curve::Circle { c, n, full, .. } => {
                let x = unit(sub(s, c));
                let sw = if full { TAU } else { angle_about(c, n, x, self.verts[g.e as usize]) };
                (s, x, sw)
            }
            Curve::Degenerate => (s, [0.0; 3], TAU),
        }
    }

    /// Parameter line (origin, direction) of edge group g on cylindrical face surface s; for a
    /// vertical line, `u_hint` picks the side (0 or span) where it is ambiguous (seams).
    fn pcurve(&self, g: &Group, s: &Surf, u_hint: Option<f64>) -> ([f64; 2], [f64; 2]) {
        let Surf::Cyl { span, .. } = *s else { unreachable!() };
        let (o, a, z, x, y) = cyl_frame(s);
        let uv = |p: P3| {
            let q = sub(p, o);
            (dot(q, y).atan2(dot(q, x)).rem_euclid(TAU), dot(q, z))
        };
        let (st, dir, sw) = self.edge_param(g);
        match g.curve {
            Curve::Line => {
                let (mut u, v) = uv(st);
                if let Some(h) = u_hint {
                    u = h;
                } else if u > span + 1e-7 {
                    u -= TAU;
                    if u < -1e-7 {
                        u = 0.0;
                    }
                }
                ([u, v], [0.0, dot(dir, z)])
            }
            Curve::Degenerate => ([0.0, 0.0], [1.0, 0.0]),
            Curve::Circle { c, n, .. } => {
                let du = if dot(n, a) > 0.0 { 1.0 } else { -1.0 };
                let (mut u, _) = uv(st);
                let v = dot(sub(c, o), z);
                if du > 0.0 && u + sw > span + 1e-7 {
                    u -= TAU;
                }
                if du < 0.0 && u - sw < -1e-7 {
                    u += TAU;
                }
                ([u, v], [du, 0.0])
            }
        }
    }

    /// Whether more than two faces of one shell meet in some edge.
    pub fn shares_edges(&self) -> bool {
        let mut uses = vec![(0, usize::MAX); self.groups.len()];
        self.shells.iter().enumerate().any(|(i, sh)| {
            sh.iter().flat_map(|&f| self.faces[f].1.iter().flatten()).any(|x| {
                let u = &mut uses[x.0];
                *u = if u.1 == i { (u.0 + 1, i) } else { (1, i) };
                u.0 > 2
            })
        })
    }

    /// The same solid as a general B-rep, its shells sorted into solids and voids there.
    pub fn to_general(&self) -> Result<crate::gbrep::GBrep, String> {
        use crate::gbrep::{GBrep, GEdge, GFace, GVert};
        use crate::geom::{Ax, Curve as C3, PCurve, Surface};
        const TOL: f64 = 1e-7;
        let mut g = GBrep::default();
        for p in &self.verts {
            g.verts.push(GVert { p: *p, tol: TOL });
        }
        for gr in &self.groups {
            let (st, dir, plen) = self.edge_param(gr);
            let curve = match gr.curve {
                Curve::Line => Some(C3::Line { p: st, d: dir }),
                Curve::Circle { c, n, r, .. } => Some(C3::Circle { ax: Ax { o: c, z: n, x: dir, y: cross(n, dir) }, r }),
                Curve::Degenerate => None,
            };
            g.edges.push(GEdge { curve, t0: 0.0, t1: plen, v0: gr.s as usize, v1: gr.e as usize, tol: TOL, pcs: Vec::new().into() });
        }
        for (fi, (surf, loops)) in self.faces.iter().enumerate() {
            // The frame as given can be left-handed (its normal then points as the solid's does):
            // mirrored in u to a right-handed one, the face reversed.
            let (sf, mirror) = match *surf {
                Surf::Plane { n, d } => {
                    let helper = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
                    (Surface::Plane(Ax::new(mul(n, -d), n, Some(unit(cross(helper, n))))), false)
                }
                Surf::Cyl { .. } | Surf::Elem { .. } => {
                    let (kind, o, z, x, y, p0, p1) = match *surf {
                        Surf::Elem { kind, o, z, x, y, p0, p1 } => (kind, o, z, x, y, p0, p1),
                        Surf::Cyl { r, .. } => {
                            let (o, _, z, x, y) = cyl_frame(surf);
                            (2, o, z, x, y, r, 0.0)
                        }
                        Surf::Plane { .. } => unreachable!(),
                    };
                    let left = dot(cross(z, x), y) < 0.0;
                    let ax = Ax { o, z, x, y: if left { mul(y, -1.0) } else { y } };
                    let sf = match kind {
                        2 => Surface::Cyl(ax, p0),
                        3 => Surface::Cone(ax, p0, p1),
                        4 => Surface::Sphere(ax, p0),
                        _ => Surface::Torus(ax, p0, p1),
                    };
                    (sf, left)
                }
            };
            let turn = |(o, d): Uv| -> PCurve {
                if mirror { PCurve::Line { o: [TAU - o[0], o[1]], d: [-d[0], d[1]] } } else { PCurve::Line { o, d } }
            };
            // Parameter lines in the edge's direction, per edge and direction of use.
            let mut lines: Vec<(usize, bool, PCurve)> = Vec::new();
            if !matches!(surf, Surf::Plane { .. }) {
                for (li, l) in loops.iter().enumerate() {
                    for (k, &(e, f)) in l.iter().enumerate() {
                        let gr = &self.groups[e];
                        let (_, _, plen) = self.edge_param(gr);
                        let uv = match surf {
                            Surf::Elem { .. } => {
                                let (o, d) = self.uvs[fi][li].get(k).copied().flatten().ok_or("an edge without its parameter line")?;
                                if f { (o, d) } else { ([o[0] + plen * d[0], o[1] + plen * d[1]], [-d[0], -d[1]]) }
                            }
                            _ if l.iter().filter(|x| x.0 == e).count() == 2 => {
                                // A seam: on the side where the edge before it ends.
                                let (pg, pf) = l[(k + l.len() - 1) % l.len()];
                                let (o, d) = self.pcurve(&self.groups[pg], surf, None);
                                let u = o[0] + if pf { d[0] * self.edge_param(&self.groups[pg]).2 } else { 0.0 };
                                self.pcurve(gr, surf, Some(if (u - TAU).abs() < u.abs() { TAU } else { 0.0 }))
                            }
                            _ => self.pcurve(gr, surf, None),
                        };
                        lines.push((e, f != mirror, turn(uv)));
                    }
                }
            }
            for i in 0..lines.len() {
                let (e, f, pc) = lines[i].clone();
                match lines.iter().find(|x| x.0 == e && x.1 != f) {
                    None => g.edges[e].pcs.push((fi, pc, None)),
                    Some(o) if f => g.edges[e].pcs.push((fi, pc, Some(o.2.clone()))),
                    Some(_) => {}
                }
            }
            let wires = loops
                .iter()
                .map(|l| if mirror { l.iter().rev().map(|&(e, f)| (e, !f)).collect() } else { l.clone() })
                .collect();
            g.faces.push(GFace { surf: sf, rev: mirror, wires, tol: TOL, tag: 0 });
        }
        // An edge joins two faces: where parts of the solid touch along one, each has its own.
        crate::gbool::split_touching_edges(&mut g)?;
        // The same for vertices.
        let second = g.second_fans();
        g.split_fans(second);
        let (lo, hi) = crate::gprim::bbox(&g);
        crate::gbool::assemble_touching(&mut g, 1e-3 * len(sub(hi, lo)))?;
        Ok(g)
    }

    /// OCCT BREP text ("CASCADE Topology V1").
    pub fn to_occt(&self) -> String {
        let mut shell_of = vec![0usize; self.faces.len()];
        for (si, sh) in self.shells.iter().enumerate() {
            for &f in sh {
                shell_of[f] = si;
            }
        }
        // Edge instances per (group, shell), with the faces using them.
        let mut inst: FxMap<(usize, usize), usize> = FxMap::default();
        let mut edges: Vec<(usize, Vec<usize>)> = Vec::new();
        for (fi, (_, loops)) in self.faces.iter().enumerate() {
            for l in loops {
                for &(g, _) in l {
                    let id = *inst.entry((g, shell_of[fi])).or_insert_with(|| {
                        edges.push((g, Vec::new()));
                        edges.len() - 1
                    });
                    if !edges[id].1.contains(&fi) {
                        edges[id].1.push(fi);
                    }
                }
            }
        }
        // Seam sides: for a group used twice by one face, the u of each use from the previous
        // edge's end in the loop.
        let mut seam_u: FxMap<(usize, usize, bool), f64> = FxMap::default();
        for (fi, (surf, loops)) in self.faces.iter().enumerate() {
            if !matches!(surf, Surf::Cyl { .. }) {
                continue;
            }
            for l in loops {
                for i in 0..l.len() {
                    let (g, f) = l[i];
                    if l.iter().filter(|x| x.0 == g).count() < 2 {
                        continue;
                    }
                    let (pg, pf) = l[(i + l.len() - 1) % l.len()];
                    let gr = &self.groups[pg];
                    let (o2, d2) = self.pcurve(gr, surf, None);
                    let (_, _, plen) = self.edge_param(gr);
                    let t = if pf { plen } else { 0.0 };
                    let u = o2[0] + d2[0] * t;
                    let u = if (u - TAU).abs() < (u - 0.0).abs() { TAU } else { 0.0 };
                    seam_u.insert((fi, g, f), u);
                }
            }
        }
        let nv = self.verts.len();
        let ne = edges.len();
        let nw: usize = self.faces.iter().map(|f| f.1.len()).sum();
        let nf = self.faces.len();
        let ns = self.shells.len();
        let total = nv + ne + nw + nf + 2 * ns + 1;
        let vref = |i: usize| total - i;
        let eref = |i: usize| total - (nv + i);
        let wbase = nv + ne;
        let fbase = wbase + nw;
        let sbase = fbase + nf;
        let mut c2d = String::new();
        let mut n2d = 0;
        let mut c3d = String::new();
        let mut edge_txt = String::new();
        // Given parameter lines: per (face, group), the uses (forward flag, line in the use's
        // direction).
        let mut given: FxMap<(usize, usize), Vec<(bool, Uv)>> = FxMap::default();
        for (fi, (_, loops)) in self.faces.iter().enumerate() {
            for (li, l) in loops.iter().enumerate() {
                for (k, &(g, f)) in l.iter().enumerate() {
                    if let Some(uv) = self.uvs[fi][li].get(k).copied().flatten() {
                        given.entry((fi, g)).or_default().push((f, uv));
                    }
                }
            }
        }
        let mut n3d = 0;
        for (g, fs) in edges.iter() {
            let gr = &self.groups[*g];
            let (st, dir, plen) = self.edge_param(gr);
            let degenerate = matches!(gr.curve, Curve::Degenerate);
            match gr.curve {
                Curve::Line => {
                    let _ = writeln!(c3d, "1 {:e} {:e} {:e} {:e} {:e} {:e}", st[0], st[1], st[2], dir[0], dir[1], dir[2]);
                }
                Curve::Circle { c, n, r, .. } => {
                    let y = cross(n, dir);
                    let _ = writeln!(
                        c3d,
                        "2 {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e}",
                        c[0], c[1], c[2], n[0], n[1], n[2], dir[0], dir[1], dir[2], y[0], y[1], y[2], r
                    );
                }
                Curve::Degenerate => {}
            }
            if degenerate {
                let _ = write!(edge_txt, "Ed\n 1e-07 1 1 1\n");
            } else {
                n3d += 1;
                let _ = write!(edge_txt, "Ed\n 1e-07 1 1 0\n1  {} 0 0 {:e}\n", n3d, plen);
            }
            for &fi in fs {
                let surf = &self.faces[fi].0;
                let mut line2 = |o: [f64; 2], d: [f64; 2]| -> usize {
                    let _ = writeln!(c2d, "1 {:e} {:e} {:e} {:e}", o[0], o[1], d[0], d[1]);
                    n2d += 1;
                    n2d
                };
                // In the canonical direction of the edge.
                let canon_uv = |f: bool, (o, d): Uv| -> Uv { if f { (o, d) } else { ([o[0] + plen * d[0], o[1] + plen * d[1]], [-d[0], -d[1]]) } };
                match surf {
                    Surf::Plane { .. } => {}
                    Surf::Elem { .. } => {
                        let us = given.get(&(fi, *g)).cloned().unwrap_or_default();
                        match us.len() {
                            0 => {}
                            1 => {
                                let (o, d) = canon_uv(us[0].0, us[0].1);
                                let p = line2(o, d);
                                let _ = write!(edge_txt, "2  {} {} 0 0 {:e}\n", p, fi + 1, plen);
                            }
                            _ => {
                                let fw = us.iter().find(|u| u.0).copied().unwrap_or(us[0]);
                                let rv = us.iter().find(|u| !u.0).copied().unwrap_or(us[1]);
                                let (o1, d1) = canon_uv(fw.0, fw.1);
                                let (o2, d2) = canon_uv(rv.0, rv.1);
                                let (p1, p2) = (line2(o1, d1), line2(o2, d2));
                                let _ = write!(edge_txt, "3  {} {} CN {} 0 0 {:e}\n", p1, p2, fi + 1, plen);
                            }
                        }
                    }
                    Surf::Cyl { .. } => {
                        if let (Some(&uf), Some(&ur)) = (seam_u.get(&(fi, *g, true)), seam_u.get(&(fi, *g, false))) {
                            let (o1, d1) = self.pcurve(gr, surf, Some(uf));
                            let (o2, d2) = self.pcurve(gr, surf, Some(ur));
                            let (p1, p2) = (line2(o1, d1), line2(o2, d2));
                            let _ = write!(edge_txt, "3  {} {} CN {} 0 0 {:e}\n", p1, p2, fi + 1, plen);
                        } else {
                            let (o1, d1) = self.pcurve(gr, surf, None);
                            let p1 = line2(o1, d1);
                            let _ = write!(edge_txt, "2  {} {} 0 0 {:e}\n", p1, fi + 1, plen);
                        }
                    }
                }
            }
            let _ = write!(edge_txt, "0\n\n0101000\n+{} 0 -{} 0 *\n", vref(gr.s as usize), vref(gr.e as usize));
        }
        let mut s = String::new();
        s.push_str("CASCADE Topology V1, (c) Matra-Datavision\nLocations 0\n");
        let _ = write!(s, "Curve2ds {}\n{}", n2d, c2d);
        let _ = write!(s, "Curves {}\n{}", n3d, c3d);
        s.push_str("Polygon3D 0\nPolygonOnTriangulations 0\n");
        let _ = writeln!(s, "Surfaces {}", nf);
        for (surf, _) in &self.faces {
            match *surf {
                Surf::Plane { n, d } => {
                    let o = mul(n, -d);
                    let helper = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
                    let x = unit(cross(helper, n));
                    let y = cross(n, x);
                    let _ = writeln!(s, "1 {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e}", o[0], o[1], o[2], n[0], n[1], n[2], x[0], x[1], x[2], y[0], y[1], y[2]);
                }
                Surf::Elem { kind, o, z, x, y, p0, p1 } => {
                    let _ = write!(s, "{} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e}", kind, o[0], o[1], o[2], z[0], z[1], z[2], x[0], x[1], x[2], y[0], y[1], y[2], p0);
                    if kind == 3 || kind == 5 {
                        let _ = write!(s, " {:e}", p1);
                    }
                    s.push('\n');
                }
                Surf::Cyl { r, .. } => {
                    let (o, _, z, x, y) = cyl_frame(surf);
                    let _ = writeln!(s, "2 {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e}", o[0], o[1], o[2], z[0], z[1], z[2], x[0], x[1], x[2], y[0], y[1], y[2], r);
                }
            }
        }
        s.push_str("Triangulations 0\n\n");
        let _ = writeln!(s, "TShapes {}", total);
        for p in &self.verts {
            let _ = write!(s, "Ve\n1e-07\n{:e} {:e} {:e}\n0 0\n\n0101101\n*\n", p[0], p[1], p[2]);
        }
        s.push_str(&edge_txt);
        let mut wire_refs: Vec<Vec<usize>> = Vec::new();
        let mut wi = 0;
        for (fi, (_, loops)) in self.faces.iter().enumerate() {
            let mut refs = Vec::new();
            for l in loops {
                s.push_str("Wi\n\n0101100\n");
                for &(g, f) in l {
                    let e = inst[&(g, shell_of[fi])];
                    let _ = write!(s, "{}{} 0 ", if f { '+' } else { '-' }, eref(e));
                }
                s.push_str("*\n");
                refs.push(total - (wbase + wi));
                wi += 1;
            }
            wire_refs.push(refs);
        }
        for (fi, _) in self.faces.iter().enumerate() {
            let _ = write!(s, "Fa\n0  1e-07 {} 0\n\n0111000\n", fi + 1);
            for r in &wire_refs[fi] {
                let _ = write!(s, "+{} 0 ", r);
            }
            s.push_str("*\n");
        }
        for sh in &self.shells {
            s.push_str("Sh\n\n0101100\n");
            for &fi in sh {
                let _ = write!(s, "+{} 0 ", total - (fbase + fi));
            }
            s.push_str("*\n");
        }
        for (i, _) in self.shells.iter().enumerate() {
            let _ = write!(s, "So\n\n1100000\n+{} 0 *\n", total - (sbase + i));
        }
        s.push_str("Co\n\n1100000\n");
        for i in 0..ns {
            let _ = write!(s, "+{} 0 ", total - (sbase + ns + i));
        }
        s.push_str("*\n\n+1 0\n");
        s
    }
}
