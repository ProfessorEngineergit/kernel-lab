//! Booleans of general B-reps (DESIGN.md, "Booleans on general B-reps").
//!
//! Topology comes from the two display meshes: crossings of mesh edges with triangles of the
//! other mesh are decided with exact orientation predicates, so they chain into closed loops.
//! Geometry is then computed exactly from the surfaces: vertices where an edge of one solid
//! pierces a face of the other, intersection edges between them (cubic Hermite in 3D with
//! parameter curves on both faces), and faces rebuilt from kept pieces of their old wires and the
//! new edges. Anything the mesh cannot decide (an exact zero, a coincident face, a Newton step
//! that does not converge, a result that is not a closed manifold) is reported as unsupported.

mod aligned;
mod contact;
pub(crate) mod overlay;
pub(crate) use overlay::{assemble_touching, corners_where_touching, near_curve, same_surface, split_touching_edges, touches_itself};
use crate::fxhash::FxMap;
use crate::gbrep::*;
use crate::geom::*;
use crate::tess::{face_box, tessellate_labeled, Mesh};
use robust::{orient2d, orient3d, Coord, Coord3D};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum BoolOp {
    Fuse,
    Cut,
    Common,
}

type R<T> = Result<T, String>;

fn c3(p: P3) -> Coord3D<f64> {
    Coord3D { x: p[0], y: p[1], z: p[2] }
}
fn o2(a: P2, b: P2, c: P2) -> f64 {
    orient2d(Coord { x: a[0], y: a[1] }, Coord { x: b[0], y: b[1] }, Coord { x: c[0], y: c[1] })
}

/// Whether the closed polygons (a face's wires in UV) cross: two of their segments, other than
/// neighbours sharing an end, intersect properly. A sweep over x.
pub(crate) fn polys_cross(polys: &[&Vec<P2>]) -> bool {
    !poly_crossings(polys, true).is_empty()
}

/// Whether two sides of the wires' polygons (n points per curve) that show no crossing come so
/// near each other that the curves between the points may cross: nearer than the points' second
/// differences, eight times what a smooth curve strays from its chord.
fn may_cross_between(polys: &[&Vec<P2>], n: usize) -> bool {
    // Segment, stray, polygon, index; n of them for each curve, in order.
    let mut segs: Vec<(P2, P2, f64, usize, usize)> = Vec::with_capacity(polys.iter().map(|p| p.len()).sum());
    for (w, p) in polys.iter().enumerate() {
        let m = p.len();
        let second = |i: usize| -> f64 {
            // About point i of its curve (the last point of a curve is the next one's first).
            let (a, b, c) = (p[i - 1], p[i], p[(i + 1) % m]);
            (a[0] - 2.0 * b[0] + c[0]).hypot(a[1] - 2.0 * b[1] + c[1])
        };
        for u in 0..m / n {
            let mut l = second(u * n + 1);
            for j in 0..n {
                let k = u * n + j;
                let r = if j == 0 || j + 1 == n { l } else { second(k + 1) };
                segs.push((p[k], p[(k + 1) % m], l.max(r), w, k));
                l = r;
            }
        }
    }
    let to_seg = |a: P2, b: P2, q: P2| -> f64 {
        let (d, e) = ([b[0] - a[0], b[1] - a[1]], [q[0] - a[0], q[1] - a[1]]);
        let dd = d[0] * d[0] + d[1] * d[1];
        let t = if dd > 0.0 { ((d[0] * e[0] + d[1] * e[1]) / dd).clamp(0.0, 1.0) } else { 0.0 };
        (e[0] - d[0] * t).hypot(e[1] - d[1] * t)
    };
    type Bx = (P2, P2);
    let of = |s: &(P2, P2, f64, usize, usize)| -> Bx { (std::array::from_fn(|k| s.0[k].min(s.1[k]) - s.2), std::array::from_fn(|k| s.0[k].max(s.1[k]) + s.2)) };
    let meet = |a: &Bx, b: &Bx| (0..2).all(|k| a.0[k] <= b.1[k] && b.0[k] <= a.1[k]);
    let bs: Vec<Bx> = segs.iter().map(of).collect();
    let mut curves: Vec<(usize, Bx)> = (0..segs.len() / n)
        .map(|c| (c * n, bs[c * n + 1..(c + 1) * n].iter().fold(bs[c * n], |a, b| (std::array::from_fn(|k| a.0[k].min(b.0[k])), std::array::from_fn(|k| a.1[k].max(b.1[k]))))))
        .collect();
    curves.sort_by(|a, b| a.1.0[0].total_cmp(&b.1.0[0]));
    let mut mine: Vec<usize> = Vec::new();
    for (i, a) in curves.iter().enumerate() {
        for b in curves[i + 1..].iter().take_while(|b| b.1.0[0] <= a.1.1[0]).filter(|b| meet(&a.1, &b.1)) {
            mine.clear();
            mine.extend((a.0..a.0 + n).filter(|&x| meet(&bs[x], &b.1)));
            for y in (b.0..b.0 + n).filter(|&y| !mine.is_empty() && meet(&bs[y], &a.1)) {
                let t = segs[y];
                for &x in mine.iter().filter(|&&x| meet(&bs[x], &bs[y])) {
                    let s = segs[x];
                    let m = polys[s.3].len();
                    // Not neighbours: next to a shared corner they are near each other anyway.
                    if s.3 == t.3 && ((s.4 + 1) % m == t.4 || (t.4 + 1) % m == s.4) {
                        continue;
                    }
                    if to_seg(s.0, s.1, t.0).min(to_seg(s.0, s.1, t.1)).min(to_seg(t.0, t.1, s.0)).min(to_seg(t.0, t.1, s.1)) < s.2 + t.2 {
                        return true;
                    }
                }
            }
        }
    }
    false
}

fn contact_tol_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_CONTACT_TOL").is_none())
}

/// Where wires (lists of curves, each over [0, 1]) cross themselves or each other: their
/// polygons, refined only at the segments that cross until no crossing is left (it was the
/// chords') or one stays on segments of 1e-9 of the wires' extent.
fn refined_crossing(wires: &[&Vec<usize>], at: impl Fn(usize, f64) -> P2) -> Option<P2> {
    // Per wire its points (curve, parameter, place); the segment after point k ends at point k + 1.
    let mut pts: Vec<Vec<(usize, f64, P2)>> = wires.iter().map(|w| w.iter().flat_map(|&u| (0..64).map(move |k| (u, k as f64 / 64.0))).map(|(u, x)| (u, x, at(u, x))).collect()).collect();
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for q in pts.iter().flatten() {
        for k in 0..2 {
            lo[k] = lo[k].min(q.2[k]);
            hi[k] = hi[k].max(q.2[k]);
        }
    }
    let small = 1e-9 * (hi[0] - lo[0]).max(hi[1] - lo[1]);
    let gap = |a: P2, b: P2| (a[0] - b[0]).hypot(a[1] - b[1]);
    let mut last = None;
    for _ in 0..16 {
        let segs: Vec<(usize, usize)> = pts.iter().enumerate().flat_map(|(w, p)| (0..p.len()).map(move |k| (w, k))).collect();
        let ends = |i: usize| -> (P2, P2) {
            let (w, k) = segs[i];
            (pts[w][k].2, pts[w][(k + 1) % pts[w].len()].2)
        };
        let ss: Vec<(P2, P2)> = (0..segs.len()).map(ends).collect();
        let xs = seg_crossings(&ss, false);
        let &(q, _, _) = xs.first()?;
        last = Some(q);
        let mut cut: Vec<Vec<bool>> = pts.iter().map(|p| vec![false; p.len()]).collect();
        for &(q, i, j) in &xs {
            if gap(ss[i].0, ss[i].1) < small && gap(ss[j].0, ss[j].1) < small {
                return Some(q);
            }
            for i in [i, j] {
                cut[segs[i].0][segs[i].1] = true;
            }
        }
        for (p, c) in pts.iter_mut().zip(&cut) {
            let old = std::mem::take(p);
            for (k, &(u, x, q)) in old.iter().enumerate() {
                p.push((u, x, q));
                if c[k] {
                    let x1 = match old.get(k + 1) { Some(n) if n.1 > x => n.1, _ => 1.0 };
                    p.extend((1..8).map(|i| { let y = x + (x1 - x) * i as f64 / 8.0; (u, y, at(u, y)) }));
                }
            }
        }
    }
    last
}

/// Points where segments of the polygons cross (only the first when `first`).
fn poly_crossings(polys: &[&Vec<P2>], first: bool) -> Vec<P2> {
    let mut segs: Vec<(P2, P2)> = Vec::new();
    for p in polys {
        for k in 0..p.len() {
            let (a, b) = (p[k], p[(k + 1) % p.len()]);
            if a != b {
                segs.push((a, b));
            }
        }
    }
    seg_crossings(&segs, first).into_iter().map(|x| x.0).collect()
}

/// Whether two segments share an end.
fn joined(s: &(P2, P2), t: &(P2, P2)) -> bool {
    s.0 == t.0 || s.0 == t.1 || s.1 == t.0 || s.1 == t.1
}

/// Whether any segments cross. Segments that follow each other without turning back form a run,
/// which cannot cross itself; runs are compared by their boxes first.
fn runs_cross(segs: &[(P2, P2)]) -> bool {
    type Bx = (P2, P2);
    let of = |s: &(P2, P2)| -> Bx { ([s.0[0].min(s.1[0]), s.0[1].min(s.1[1])], [s.0[0].max(s.1[0]), s.0[1].max(s.1[1])]) };
    let meet = |a: &Bx, b: &Bx| a.0[0] <= b.1[0] && b.0[0] <= a.1[0] && a.0[1] <= b.1[1] && b.0[1] <= a.1[1];
    let bs: Vec<Bx> = segs.iter().map(of).collect();
    let mut runs: Vec<(usize, usize, Bx)> = Vec::new();
    let mut k = 0;
    while k < segs.len() {
        let d = [segs[k].1[0] - segs[k].0[0], segs[k].1[1] - segs[k].0[1]];
        let (mut e, mut b) = (k + 1, bs[k]);
        while e < segs.len() && e - k < 24 && segs[e].0 == segs[e - 1].1 && (segs[e].1[0] - segs[e].0[0]) * d[0] + (segs[e].1[1] - segs[e].0[1]) * d[1] > 0.0 {
            b = ([b.0[0].min(bs[e].0[0]), b.0[1].min(bs[e].0[1])], [b.1[0].max(bs[e].1[0]), b.1[1].max(bs[e].1[1])]);
            e += 1;
        }
        runs.push((k, e, b));
        k = e;
    }
    runs.sort_by(|a, b| a.2.0[0].total_cmp(&b.2.0[0]));
    let mut mine: Vec<usize> = Vec::new();
    for (i, a) in runs.iter().enumerate() {
        for b in runs[i + 1..].iter().take_while(|b| b.2.0[0] <= a.2.1[0]).filter(|b| meet(&a.2, &b.2)) {
            mine.clear();
            mine.extend((a.0..a.1).filter(|&x| meet(&bs[x], &b.2)));
            if mine.is_empty() {
                continue;
            }
            for y in (b.0..b.1).filter(|&y| meet(&bs[y], &a.2)) {
                let t = &segs[y];
                for &x in mine.iter().filter(|&&x| meet(&bs[x], &bs[y])) {
                    let s = &segs[x];
                    if !joined(s, t) && o2(s.0, s.1, t.0) * o2(s.0, s.1, t.1) < 0.0 && o2(t.0, t.1, s.0) * o2(t.0, t.1, s.1) < 0.0 {
                        return true;
                    }
                }
            }
        }
    }
    false
}

/// Where segments cross, with the two segments (only the first when `first`).
fn seg_crossings(segs: &[(P2, P2)], first: bool) -> Vec<(P2, usize, usize)> {
    // Nearly always there are none, which runs of segments show much sooner.
    if !runs_cross(segs) {
        return Vec::new();
    }
    let mut found = Vec::new();
    let mut order: Vec<usize> = (0..segs.len()).collect();
    let lox = |s: &(P2, P2)| s.0[0].min(s.1[0]);
    let hix = |s: &(P2, P2)| s.0[0].max(s.1[0]);
    order.sort_by(|&i, &j| lox(&segs[i]).partial_cmp(&lox(&segs[j])).unwrap_or(std::cmp::Ordering::Equal));
    let mut active: Vec<usize> = Vec::new();
    for &i in &order {
        let s = segs[i];
        let x = lox(&s);
        active.retain(|&j| hix(&segs[j]) >= x);
        let (ylo, yhi) = (s.0[1].min(s.1[1]), s.0[1].max(s.1[1]));
        for &j in &active {
            let t = segs[j];
            if t.0[1].max(t.1[1]) < ylo || t.0[1].min(t.1[1]) > yhi {
                continue;
            }
            if joined(&s, &t) {
                continue;
            }
            let (d1, d2) = (o2(s.0, s.1, t.0), o2(s.0, s.1, t.1));
            let (d3, d4) = (o2(t.0, t.1, s.0), o2(t.0, t.1, s.1));
            if d1 * d2 < 0.0 && d3 * d4 < 0.0 {
                let f = d1 / (d1 - d2);
                found.push(([t.0[0] + (t.1[0] - t.0[0]) * f, t.0[1] + (t.1[1] - t.0[1]) * f], i, j));
                if first {
                    return found;
                }
            }
        }
        active.push(i);
    }
    found
}

/// Whether two of a face's wires (given as their edges) come within their tolerances of each
/// other: closest samples, then alternating projections onto the two edges' curves.
fn wires_touch(g: &GBrep, wires: &[Vec<usize>], scale: f64) -> bool {
    const N: usize = 32;
    let samples: Vec<Vec<(usize, f64, P3)>> = wires
        .iter()
        .map(|w| {
            let mut v = Vec::new();
            for &e in w {
                let ed = &g.edges[e];
                if let Some(c) = &ed.curve {
                    for k in 0..=N {
                        let t = ed.t0 + (ed.t1 - ed.t0) * k as f64 / N as f64;
                        v.push((e, t, c.at(t)));
                    }
                }
            }
            v
        })
        .collect();
    let verts_of = |w: &Vec<usize>| -> Vec<usize> { w.iter().flat_map(|&e| [g.edges[e].v0, g.edges[e].v1]).collect() };
    let spacing = |v: &[(usize, f64, P3)]| v.windows(2).filter(|w| w[0].0 == w[1].0).map(|w| dist(w[0].2, w[1].2)).fold(0.0, f64::max);
    let bx = |v: &[(usize, f64, P3)]| {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for x in v {
            for k in 0..3 {
                lo[k] = lo[k].min(x.2[k]);
                hi[k] = hi[k].max(x.2[k]);
            }
        }
        (lo, hi)
    };
    let gap2 = |a: &(P3, P3), b: &(P3, P3)| -> f64 { (0..3).map(|k| (a.0[k] - b.1[k]).max(b.0[k] - a.1[k]).max(0.0).powi(2)).sum() };
    let whole: Vec<((P3, P3), f64)> = samples.iter().map(|v| (bx(v), spacing(v))).collect();
    let verts: Vec<Vec<usize>> = wires.iter().map(verts_of).collect();
    // Samples in runs of one edge, with their boxes.
    let runs_of = |b: &[(usize, f64, P3)]| -> Vec<(usize, usize, (P3, P3))> {
        let mut runs = Vec::new();
        let mut k0 = 0;
        while k0 < b.len() {
            let mut k1 = k0 + 1;
            while k1 < b.len() && b[k1].0 == b[k0].0 && k1 - k0 < 64 {
                k1 += 1;
            }
            runs.push((k0, k1, bx(&b[k0..k1])));
            k0 = k1;
        }
        runs
    };
    let runs: Vec<_> = samples.iter().map(|v| runs_of(v)).collect();
    for i in 0..wires.len() {
        for j in i + 1..wires.len() {
            // Sample boxes farther apart than the samples' spacing: no pair comes near (leaving
            // samples out only shrinks both).
            if gap2(&whole[i].0, &whole[j].0).sqrt() > whole[i].1.max(whole[j].1) {
                continue;
            }
            // Where two boundaries meet in a common vertex they do touch, which is as it should be
            // (whether the solid does too is seen at the vertex): left out are the vertex and
            // half a sample step from it.
            let common: Vec<usize> = verts[i].iter().copied().filter(|v| verts[j].contains(v)).collect();
            let clip = |v: &Vec<(usize, f64, P3)>| -> Vec<(usize, f64, P3)> {
                v.iter().filter(|x| {
                    let e = &g.edges[x.0];
                    !((x.1 == e.t0 && common.contains(&e.v0)) || (x.1 == e.t1 && common.contains(&e.v1)))
                }).copied().collect()
            };
            let clipped = (!common.is_empty()).then(|| (clip(&samples[i]), clip(&samples[j])));
            let (a, b) = clipped.as_ref().map_or((&samples[i], &samples[j]), |c| (&c.0, &c.1));
            if a.is_empty() || b.is_empty() {
                continue;
            }
            let reach = spacing(a).max(spacing(b));
            // The closest sample pair, if no farther apart than `reach`: runs of samples whose
            // boxes are no closer than the best pair so far are skipped.
            let own = clipped.as_ref().map(|c| (runs_of(&c.0), runs_of(&c.1)));
            let (ra, rb) = own.as_ref().map_or((&runs[i], &runs[j]), |c| (&c.0, &c.1));
            let mut best = (f64::INFINITY, 0, 0);
            let mut lim = reach.next_up();
            for (a0, a1, abx) in ra {
                let near: Vec<&(usize, usize, (P3, P3))> = rb.iter().filter(|r| gap2(abx, &r.2).sqrt() < lim).collect();
                if near.is_empty() {
                    continue;
                }
                for ia in *a0..*a1 {
                    let x = a[ia].2;
                    for &&(k0, k1, r) in &near {
                        if gap2(&(x, x), &r).sqrt() >= lim {
                            continue;
                        }
                        for ib in k0..k1 {
                            let d = dist(x, b[ib].2);
                            if d < lim {
                                lim = d;
                                best = (d, ia, ib);
                            }
                        }
                    }
                }
            }
            if best.0 > reach {
                continue;
            }
            let (ea, mut ta, _) = a[best.1];
            let (eb, mut tb, _) = b[best.2];
            let (ga, gb) = (&g.edges[ea], &g.edges[eb]);
            let (ca, cb) = (ga.curve.as_ref().unwrap(), gb.curve.as_ref().unwrap());
            let clamp = |t: f64, e: &GEdge| {
                let h = 0.5 * (e.t1 - e.t0) / N as f64;
                let x = if common.contains(&e.v0) { e.t0 + h } else { e.t0 };
                let y = if common.contains(&e.v1) { e.t1 - h } else { e.t1 };
                t.clamp(x.min(y), x.max(y))
            };
            // Distance from a point of edge a to edge b, minimised over a bracket of samples
            // around the closest pair (ternary search: also converges where the curves touch
            // tangentially, which alternating projections do only very slowly).
            let to_b = |t: f64, hint: f64| -> (f64, f64) {
                let p = ca.at(t);
                let u = clamp(cb.project(p, Some(hint)), gb);
                (dist(p, cb.at(u)), u)
            };
            let step = (ga.t1 - ga.t0).abs() / N as f64;
            let (mut lo, mut hi) = (clamp(ta - 1.5 * step, ga), clamp(ta + 1.5 * step, ga));
            for _ in 0..100 {
                let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                let (d1, u1) = to_b(m1, tb);
                let (d2, u2) = to_b(m2, tb);
                if d1 < d2 {
                    hi = m2;
                    tb = u1;
                } else {
                    lo = m1;
                    tb = u2;
                }
            }
            ta = 0.5 * (lo + hi);
            let (d, u) = to_b(ta, tb);
            tb = u;
            let _ = tb;
            if crate::budget::debug_on() {
                eprintln!("wires {i} {j}: sampled {:e} exact {d:e} at {:?}", best.0, ca.at(ta));
            }
            if d < 10.0 * (ga.tol + gb.tol) + 1e-9 * scale {
                return true;
            }
        }
    }
    false
}

fn o3(a: P3, b: P3, c: P3, d: P3) -> f64 {
    orient3d(c3(a), c3(b), c3(c), c3(d))
}

/// A mesh with its edge-to-triangle adjacency.
struct Side<'a> {
    b: &'a GBrep,
    m: Mesh,
    /// Per ray direction of inside_tris, the triangles by cells of their projection (on demand).
    rays: [std::cell::OnceCell<RayGrid>; 4],
}

/// Triangles projected along a direction onto a 2D grid: the triangles a ray along that
/// direction from a point can hit are among those of the point's cell.
struct RayGrid {
    tris: Vec<[P3; 3]>,
    ex: P3,
    ey: P3,
    lo: [f64; 2],
    cell: f64,
    n: [usize; 2],
    start: Vec<u32>,
    items: Vec<u32>,
}

const RAY_DIRS: [[f64; 3]; 4] = [[0.5773, 0.5774, 0.5776], [-0.31, 0.83, 0.46], [0.71, -0.12, -0.69], [0.09, -0.97, 0.21]];

impl RayGrid {
    fn new(tris: Vec<[P3; 3]>, d: P3) -> RayGrid {
        let h = if d[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let ex = unit(cross(d, h));
        let ey = cross(d, ex);
        let pr = |p: P3| [dot(p, ex), dot(p, ey)];
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        let mut bbs: Vec<[f64; 4]> = Vec::with_capacity(tris.len());
        for t in &tris {
            let q = t.map(pr);
            let b = [q[0][0].min(q[1][0]).min(q[2][0]), q[0][1].min(q[1][1]).min(q[2][1]), q[0][0].max(q[1][0]).max(q[2][0]), q[0][1].max(q[1][1]).max(q[2][1])];
            lo = [lo[0].min(b[0]), lo[1].min(b[1])];
            hi = [hi[0].max(b[2]), hi[1].max(b[3])];
            bbs.push(b);
        }
        let w = (hi[0] - lo[0]).max(hi[1] - lo[1]).max(1e-300);
        let k = ((tris.len() as f64).sqrt().ceil() as usize).clamp(1, 1024);
        let cell = w / k as f64 * (1.0 + 1e-9);
        let n = [(((hi[0] - lo[0]) / cell) as usize + 1).min(1024), (((hi[1] - lo[1]) / cell) as usize + 1).min(1024)];
        // Boxes widened well beyond the hit test's tolerances.
        let pad = 1e-6 * w;
        let range = |b: &[f64; 4]| {
            let c = |x: f64, o: f64, m: usize| (((x - o) / cell).floor().max(0.0) as usize).min(m - 1);
            (c(b[0] - pad, lo[0], n[0]), c(b[1] - pad, lo[1], n[1]), c(b[2] + pad, lo[0], n[0]), c(b[3] + pad, lo[1], n[1]))
        };
        let mut count = vec![0u32; n[0] * n[1] + 1];
        for b in &bbs {
            let (i0, j0, i1, j1) = range(b);
            for j in j0..=j1 {
                for i in i0..=i1 {
                    count[j * n[0] + i + 1] += 1;
                }
            }
        }
        for k in 1..count.len() {
            count[k] += count[k - 1];
        }
        let start = count.clone();
        let mut fill = count;
        let mut items = vec![0u32; *start.last().unwrap() as usize];
        for (t, b) in bbs.iter().enumerate() {
            let (i0, j0, i1, j1) = range(b);
            for j in j0..=j1 {
                for i in i0..=i1 {
                    let c = j * n[0] + i;
                    items[fill[c] as usize] = t as u32;
                    fill[c] += 1;
                }
            }
        }
        RayGrid { tris, ex, ey, lo, cell, n, start, items }
    }
    /// The triangles whose projection can hold that of p (none for a point off the grid).
    fn cand(&self, p: P3) -> &[u32] {
        let q = [dot(p, self.ex), dot(p, self.ey)];
        let (x, y) = ((q[0] - self.lo[0]) / self.cell, (q[1] - self.lo[1]) / self.cell);
        // Off the grid by more than the padding: no triangle's projection holds the point.
        let w = self.cell * 1e-3;
        if !(x >= -w && y >= -w) || x >= self.n[0] as f64 + w || y >= self.n[1] as f64 + w {
            return &[];
        }
        let (i, j) = ((x.max(0.0) as usize).min(self.n[0] - 1), (y.max(0.0) as usize).min(self.n[1] - 1));
        let c = j * self.n[0] + i;
        &self.items[self.start[c] as usize..self.start[c + 1] as usize]
    }
}

fn side<'a>(b: &'a GBrep, defl: f64, ang: f64, maxlen: f64, region: Option<&[(P3, P3)]>) -> R<Side<'a>> {
    let m = tessellate_labeled(b, defl, ang, maxlen, region)?;
    let mut count: FxMap<(u32, u32), u32> = FxMap::default();
    for t in 0..m.idx.len() / 3 {
        for k in 0..3 {
            let (a, c) = (m.idx[3 * t + k], m.idx[3 * t + (k + 1) % 3]);
            *count.entry((a.min(c), a.max(c))).or_insert(0) += 1;
        }
    }
    if count.values().any(|&n| n != 2) {
        return Err("boolean: input mesh is not a closed manifold".into());
    }
    Ok(Side { b, m, rays: Default::default() })
}

impl Side<'_> {
    fn tri(&self, t: u32) -> [P3; 3] {
        let i = 3 * t as usize;
        [self.m.pos[self.m.idx[i] as usize], self.m.pos[self.m.idx[i + 1] as usize], self.m.pos[self.m.idx[i + 2] as usize]]
    }
    /// Parameters on the triangle's face of a point in (or on) the triangle.
    fn uv_in(&self, t: u32, p: P3) -> P2 {
        let [a, b, c] = self.tri(t);
        let n = cross(sub(b, a), sub(c, a));
        let nn = dot(n, n);
        let l1 = dot(cross(sub(c, b), sub(p, b)), n) / nn;
        let l2 = dot(cross(sub(a, c), sub(p, c)), n) / nn;
        let l3 = 1.0 - l1 - l2;
        let w = self.m.tri_uv[t as usize];
        [l1 * w[0][0] + l2 * w[1][0] + l3 * w[2][0], l1 * w[0][1] + l2 * w[1][1] + l3 * w[2][1]]
    }
}

/// Crossing of segment pq with triangle abc: None when they miss, the parameter along pq when
/// they cross, an error when the exact predicates hit zero where it matters.
fn seg_tri(p: P3, q: P3, a: P3, b: P3, c: P3, eps: f64) -> R<Option<f64>> {
    let sp = o3(a, b, c, p);
    let sq = o3(a, b, c, q);
    if (sp > 0.0 && sq > 0.0) || (sp < 0.0 && sq < 0.0) {
        return Ok(None);
    }
    let t1 = o3(p, q, a, b);
    let t2 = o3(p, q, b, c);
    let t3 = o3(p, q, c, a);
    let pos = t1 > 0.0 || t2 > 0.0 || t3 > 0.0;
    let neg = t1 < 0.0 || t2 < 0.0 || t3 < 0.0;
    if pos && neg {
        return Ok(None);
    }
    if sp != 0.0 && sq != 0.0 && t1 != 0.0 && t2 != 0.0 && t3 != 0.0 {
        // An end within eps of the triangle's plane: coincident in all but rounding (a face
        // and a plane through it, say); the exact topology of such a contact is not the mesh's.
        let n = len(cross(sub(b, a), sub(c, a)));
        if sp.abs() < eps * n || sq.abs() < eps * n {
            if std::env::var("BZK_DEBUG_DEG").is_ok() {
                eprintln!("deg near: p {:?} q {:?} tri {:?} {:?} {:?} sp/n {:e} sq/n {:e}", p, q, a, b, c, sp / n, sq / n);
            }
            return Err("boolean: degenerate mesh contact (touching or coincident geometry)".into());
        }
        return Ok(Some(sp / (sp - sq)));
    }
    if std::env::var("BZK_DEBUG_DEG").is_ok() {
        eprintln!("deg exact: p {:?} q {:?} tri {:?} {:?} {:?} sp {:e} sq {:e} t {:e} {:e} {:e}", p, q, a, b, c, sp, sq, t1, t2, t3);
    }
    Err("boolean: degenerate mesh contact (touching or coincident geometry)".into())
}

/// A crossing point: which side's mesh edge (0: edge of A in a triangle of B, 1: the reverse),
/// the mesh edge, the triangle.
type Key = (u8, u32, u32, u32);

struct Seg {
    k: [usize; 2],
    ta: u32,
    tb: u32,
}

struct Pt {
    key: Key,
    p: P3,
    links: Vec<usize>,
}

/// All crossing points and the segments joining them.
fn intersect_meshes(a: &Side, b: &Side) -> R<(Vec<Pt>, Vec<Seg>)> {
    let nta = a.m.idx.len() / 3;
    let ntb = b.m.idx.len() / 3;
    let bbox = |s: &Side, t: u32| {
        let q = s.tri(t);
        let mut lo = q[0];
        let mut hi = q[0];
        for p in &q[1..] {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        (lo, hi)
    };
    let ba: Vec<(P3, P3)> = (0..nta as u32).map(|t| bbox(a, t)).collect();
    let bb: Vec<(P3, P3)> = (0..ntb as u32).map(|t| bbox(b, t)).collect();
    // Uniform grid over the overlap of the two boxes, cells about the mean triangle size.
    let total = |v: &[(P3, P3)]| v.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), (l, h)| ([lo[0].min(l[0]), lo[1].min(l[1]), lo[2].min(l[2])], [hi[0].max(h[0]), hi[1].max(h[1]), hi[2].max(h[2])]));
    let (la, ha) = total(&ba);
    let (lb, hb) = total(&bb);
    let diag = len(sub(ha, la)).max(len(sub(hb, lb)));
    let eps = 1e-9 * diag;
    let lo = [la[0].max(lb[0]), la[1].max(lb[1]), la[2].max(lb[2])];
    let hi = [ha[0].min(hb[0]), ha[1].min(hb[1]), ha[2].min(hb[2])];
    if (0..3).any(|k| lo[k] > hi[k]) {
        return Ok((Vec::new(), Vec::new()));
    }
    let outside = |l: &P3, h: &P3| (0..3).any(|k| h[k] < lo[k] || l[k] > hi[k]);
    let tree = crate::bvh::Bvh::new(&ba, |t| !outside(&ba[t].0, &ba[t].1));
    let mut pts: Vec<Pt> = Vec::new();
    let mut ids: FxMap<Key, usize> = FxMap::default();
    let mut segs: Vec<Seg> = Vec::new();
    let mut cand: Vec<u32> = Vec::new();
    for tb in 0..ntb as u32 {
        let (l, h) = bb[tb as usize];
        if outside(&l, &h) {
            continue;
        }
        cand.clear();
        tree.query(l, h, &mut cand);
        // In order, as the sorted list was (crossing ids depend on it).
        cand.sort_unstable();
        let qb = b.tri(tb);
        let ib = [b.m.idx[3 * tb as usize], b.m.idx[3 * tb as usize + 1], b.m.idx[3 * tb as usize + 2]];
        for &ta in &cand {
            let (la2, ha2) = ba[ta as usize];
            if (0..3).any(|k| la2[k] > h[k] || ha2[k] < l[k]) {
                continue;
            }
            let qa = a.tri(ta);
            let ia = [a.m.idx[3 * ta as usize], a.m.idx[3 * ta as usize + 1], a.m.idx[3 * ta as usize + 2]];
            let mut found: [usize; 2] = [usize::MAX; 2];
            let mut nf = 0;
            let mut add = |key: Key, p: P3, nf: &mut usize, found: &mut [usize; 2]| -> R<()> {
                let id = *ids.entry(key).or_insert_with(|| {
                    pts.push(Pt { key, p, links: Vec::new() });
                    pts.len() - 1
                });
                if *nf >= 2 {
                    return Err("boolean: more than two crossings in a triangle pair".into());
                }
                found[*nf] = id;
                *nf += 1;
                Ok(())
            };
            for k in 0..3 {
                let (i0, i1) = (ia[k], ia[(k + 1) % 3]);
                let (p, q) = if i0 < i1 { (qa[k], qa[(k + 1) % 3]) } else { (qa[(k + 1) % 3], qa[k]) };
                if let Some(s) = seg_tri(p, q, qb[0], qb[1], qb[2], eps)? {
                    add((0, i0.min(i1), i0.max(i1), tb), add3(p, mul(sub(q, p), s)), &mut nf, &mut found)?;
                }
            }
            for k in 0..3 {
                let (i0, i1) = (ib[k], ib[(k + 1) % 3]);
                let (p, q) = if i0 < i1 { (qb[k], qb[(k + 1) % 3]) } else { (qb[(k + 1) % 3], qb[k]) };
                if let Some(s) = seg_tri(p, q, qa[0], qa[1], qa[2], eps)? {
                    add((1, i0.min(i1), i0.max(i1), ta), add3(p, mul(sub(q, p), s)), &mut nf, &mut found)?;
                }
            }
            match nf {
                0 => {}
                2 => {
                    let si = segs.len();
                    segs.push(Seg { k: found, ta, tb });
                    pts[found[0]].links.push(si);
                    pts[found[1]].links.push(si);
                }
                _ => return Err("boolean: one crossing in a triangle pair".into()),
            }
        }
    }
    if pts.iter().any(|p| p.links.len() != 2) {
        return Err("boolean: crossing loops do not close".into());
    }
    Ok((pts, segs))
}

fn add3(a: P3, b: P3) -> P3 {
    add(a, b)
}

/// What a loop point is in B-rep terms.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Ev {
    /// Inside a face of A and a face of B.
    None,
    /// Edge of A through a face of B.
    EdgeA(usize),
    /// Edge of B through a face of A.
    EdgeB(usize),
}

fn event(a: &Side, b: &Side, key: Key) -> R<Ev> {
    let m = if key.0 == 0 { &a.m } else { &b.m };
    match m.seg_edge.get(&(key.1, key.2)) {
        None => Ok(Ev::None),
        Some(&(e, _, _)) if e == u32::MAX => Err("boolean: mesh segment on two edges".into()),
        Some(&(e, _, _)) => Ok(if key.0 == 0 { Ev::EdgeA(e as usize) } else { Ev::EdgeB(e as usize) }),
    }
}

// ------------------------------------------------------------------ exact refinement

fn solve3(m: [[f64; 3]; 3], r: P3) -> Option<P3> {
    let det = dot(m[0], cross(m[1], m[2]));
    // Columns given as rows of the transpose: m[i] is column i.
    if det.abs() < 1e-300 {
        return None;
    }
    let x = dot(r, cross(m[1], m[2])) / det;
    let y = dot(m[0], cross(r, m[2])) / det;
    let z = dot(m[0], cross(m[1], r)) / det;
    Some([x, y, z])
}

pub(crate) fn solve4(mut a: [[f64; 4]; 4], mut b: [f64; 4]) -> Option<[f64; 4]> {
    for c in 0..4 {
        let mut piv = c;
        for r in c + 1..4 {
            if a[r][c].abs() > a[piv][c].abs() {
                piv = r;
            }
        }
        if a[piv][c].abs() < 1e-300 {
            return None;
        }
        a.swap(c, piv);
        b.swap(c, piv);
        for r in c + 1..4 {
            let f = a[r][c] / a[c][c];
            for k in c..4 {
                a[r][k] -= f * a[c][k];
            }
            b[r] -= f * b[c];
        }
    }
    let mut x = [0.0; 4];
    for c in (0..4).rev() {
        let mut s = b[c];
        for k in c + 1..4 {
            s -= a[c][k] * x[k];
        }
        x[c] = s / a[c][c];
    }
    Some(x)
}

/// Point where curve c meets surface s, near (t, uv): (t, uv, point).
fn curve_surface(c: &Curve, s: &Surface, mut t: f64, mut uv: P2, scale: f64) -> Option<(f64, P2, P3)> {
    let dbg = crate::budget::debug_on();
    for it in 0..40 {
        let (p, d) = c.d1(t);
        let (q, su, sv) = s.d1(uv[0], uv[1]);
        let r = sub(q, p);
        if dbg && it > 30 {
            eprintln!("curve_surface it {it}: t {t} uv {uv:?} |r| {:e}", len(r));
        }
        // d·dt - su·du - sv·dv = q - p
        let Some(x) = solve3([d, mul(su, -1.0), mul(sv, -1.0)], r) else {
            if dbg {
                eprintln!("curve_surface singular at t {t} uv {uv:?} |r| {:e} d {d:?} su {su:?} sv {sv:?}", len(r));
            }
            return None;
        };
        t += x[0];
        uv = [uv[0] + x[1], uv[1] + x[2]];
        let step = len(mul(d, x[0]));
        if step < 1e-13 * scale.max(1.0) {
            let p = c.at(t);
            let q = s.at(uv[0], uv[1]);
            return if dist(p, q) < 1e-9 * scale.max(1.0) { Some((t, uv, p)) } else { None };
        }
        // Large parameter values (lines with a far origin) limit how small a step can get:
        // a converged residual is enough once the steps stop shrinking.
        if len(r) < 1e-11 * scale.max(1.0) && it > 8 {
            let p = c.at(t);
            let q = s.at(uv[0], uv[1]);
            if dist(p, q) < 1e-9 * scale.max(1.0) {
                return Some((t, uv, p));
            }
        }
    }
    None
}

/// Point where curve c meets surface s for t between ta and tb, found by bracketing the signed
/// distance to s (foot points chained from uv) when Newton from the mesh estimate fails. None
/// unless the distance changes sign exactly once there, clearly.
fn curve_surface_bracket(c: &Curve, s: &Surface, ta: f64, tb: f64, uv: P2, scale: f64) -> Option<(f64, P2, P3)> {
    let tol = 1e-9 * scale.max(1.0);
    let g = |t: f64, h: P2| -> Option<(f64, P2)> {
        let p = c.at(t);
        let uv = s.invert(p, Some(h));
        let q = s.at(uv[0], uv[1]);
        let n = s.normal(uv[0], uv[1]);
        let l = len(n);
        if !(l > 0.0) {
            return None;
        }
        let n = mul(n, 1.0 / l);
        let r = sub(p, q);
        let d = dot(r, n);
        // A foot point that is not one (the projection failed): no signed distance.
        if len(sub(r, mul(n, d))) > 1e-6 * scale.max(1.0) + 1e-3 * d.abs() {
            return None;
        }
        Some((d, uv))
    };
    const N: usize = 32;
    // Chained from the middle (nearest the estimate) outwards.
    let tm = 0.5 * (ta + tb);
    let Some((gm, hm)) = g(tm, uv) else {
        if crate::budget::debug_on() { eprintln!("bracket: no foot point at the middle"); }
        return None;
    };
    let mut vals: Vec<(f64, f64, P2)> = vec![(tm, gm, hm)];
    for dir in [-1.0, 1.0] {
        let mut h = hm;
        for k in 1..=N / 2 {
            let t = tm + dir * (tb - ta) * 0.5 * k as f64 / (N / 2) as f64;
            let (v, u) = g(t, h)?;
            h = u;
            vals.push((t, v, u));
        }
    }
    vals.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
    if crate::budget::debug_on() {
        eprintln!("bracket [{ta}, {tb}]: {:?}", vals.iter().map(|x| format!("{:.3e}", x.1)).collect::<Vec<_>>());
    }
    let mut br = None;
    for w in vals.windows(2) {
        if w[0].1.abs() < tol || (w[0].1 > 0.0) != (w[1].1 > 0.0) {
            if br.is_some() {
                return None;
            }
            br = Some((w[0], w[1]));
        }
    }
    let ((mut t0, mut g0, _), (mut t1, _, mut h)) = br?;
    for _ in 0..80 {
        let tm = 0.5 * (t0 + t1);
        let (v, u) = g(tm, h)?;
        h = u;
        if (v > 0.0) == (g0 > 0.0) {
            t0 = tm;
            g0 = v;
        } else {
            t1 = tm;
        }
        if (t1 - t0).abs() < 1e-15 * (ta.abs() + tb.abs()).max(1e-300) {
            break;
        }
    }
    let t = 0.5 * (t0 + t1);
    let (t, uv, p) = curve_surface(c, s, t, h, scale).unwrap_or_else(|| (t, h, c.at(t)));
    if dist(p, s.at(uv[0], uv[1])) > tol || t < ta.min(tb) || t > ta.max(tb) {
        return None;
    }
    Some((t, uv, p))
}

/// Intersection point of two surfaces on the plane through g across direction n.
pub(crate) fn surf_surf(sa: &Surface, sb: &Surface, mut ua: P2, mut ub: P2, g: P3, n: P3, scale: f64) -> Option<(P2, P2, P3)> {
    for it in 0..40 {
        let (pa, au, av) = sa.d1(ua[0], ua[1]);
        let (pb, bu, bv) = sb.d1(ub[0], ub[1]);
        let r = sub(pb, pa);
        let m = [
            [au[0], av[0], -bu[0], -bv[0]],
            [au[1], av[1], -bu[1], -bv[1]],
            [au[2], av[2], -bu[2], -bv[2]],
            [dot(au, n), dot(av, n), 0.0, 0.0],
        ];
        let x = solve4(m, [r[0], r[1], r[2], -dot(sub(pa, g), n)]);
        if crate::budget::env_on!("BZK_DEBUG_SS") {
            eprintln!("ss it {it}: r {:e} plane {:e} x {x:?} ua {ua:?} ub {ub:?}", len(r), dot(sub(pa, g), n));
        }
        let x = x?;
        ua = [ua[0] + x[0], ua[1] + x[1]];
        ub = [ub[0] + x[2], ub[1] + x[3]];
        let step = len(add(mul(au, x[0]), mul(av, x[1]))) + len(add(mul(bu, x[2]), mul(bv, x[3])));
        // Far from the origin of its parameters (a surface swept from 2e5 away) a point is no better
        // than the rounding of those: no step gets smaller than that.
        let round = 4.0 * f64::EPSILON * (ua[0].abs() * len(au) + ua[1].abs() * len(av) + ub[0].abs() * len(bu) + ub[1].abs() * len(bv));
        let least = (1e-13 * scale.max(1.0)).max(round.min(1e-10 * scale.max(1.0)));
        if step < least || (it > 8 && len(r) < 1e-11 * scale.max(1.0) && dot(sub(pa, g), n).abs() < 1e-11 * scale.max(1.0)) {
            let pa = sa.at(ua[0], ua[1]);
            let pb = sb.at(ub[0], ub[1]);
            if dist(pa, pb) < 1e-9 * scale.max(1.0) {
                return Some((ua, ub, mul(add(pa, pb), 0.5)));
            }
            if step < least {
                return None;
            }
        }
    }
    None
}

/// Unit normal of the material side (outward) of a face at uv.
pub(crate) fn out_normal(f: &GFace, uv: P2) -> P3 {
    let n = unit(f.surf.normal(uv[0], uv[1]));
    if f.rev { mul(n, -1.0) } else { n }
}

/// Derivative of the parameters along a 3D direction d on surface s at uv (least squares).
pub(crate) fn duv(s: &Surface, uv: P2, d: P3) -> P2 {
    let (_, su, sv) = s.d1(uv[0], uv[1]);
    let (a, b, c) = (dot(su, su), dot(su, sv), dot(sv, sv));
    let (r1, r2) = (dot(su, d), dot(sv, d));
    let det = a * c - b * b;
    if det.abs() < 1e-300 {
        return [0.0, 0.0];
    }
    [(r1 * c - r2 * b) / det, (a * r2 - b * r1) / det]
}

/// Exact sample on an intersection edge.
#[derive(Clone, Copy, Debug)]
pub(crate) struct XS {
    pub(crate) p: P3,
    pub(crate) ua: P2,
    pub(crate) ub: P2,
    /// Unit tangent along the edge's direction.
    pub(crate) d: P3,
}

pub(crate) fn hermite3(p0: P3, d0: P3, p1: P3, d1: P3, h: f64, s: f64) -> P3 {
    let (s2, s3) = (s * s, s * s * s);
    let h00 = 2.0 * s3 - 3.0 * s2 + 1.0;
    let h10 = s3 - 2.0 * s2 + s;
    let h01 = -2.0 * s3 + 3.0 * s2;
    let h11 = s3 - s2;
    add(add(mul(p0, h00), mul(d0, h10 * h)), add(mul(p1, h01), mul(d1, h11 * h)))
}

pub(crate) fn hermite2(p0: P2, d0: P2, p1: P2, d1: P2, h: f64, s: f64) -> P2 {
    let a = hermite3([p0[0], p0[1], 0.0], [d0[0], d0[1], 0.0], [p1[0], p1[1], 0.0], [d1[0], d1[1], 0.0], h, s);
    [a[0], a[1]]
}

/// A face's trimmed domain: its wires as parameter polygons, and their 3D points.
struct Domain {
    polys: Vec<Vec<P2>>,
    pts: Vec<Vec<P3>>,
}

fn domain(g: &GBrep, f: usize, defl: f64) -> Domain {
    let face = &g.faces[f];
    let mut polys = Vec::new();
    let mut pts = Vec::new();
    for w in &face.wires {
        let mut poly = Vec::new();
        let mut p3 = Vec::new();
        for &(e, fw) in w {
            let ed = &g.edges[e];
            let pc = ed.pcs.iter().find(|x| x.0 == f).map(|x| if !fw && x.2.is_some() { x.2.as_ref().unwrap() } else { &x.1 });
            let uv_at = |s: f64| -> Option<P2> {
                let t = if fw { ed.t0 + (ed.t1 - ed.t0) * s } else { ed.t1 - (ed.t1 - ed.t0) * s };
                match (&face.surf, pc) {
                    (Surface::Plane(ax), _) => ed.curve.as_ref().map(|c| local2(ax, c.at(t))),
                    (_, Some(pc)) => Some(pc.at(t)),
                    _ => None,
                }
            };
            // Adaptive samples: the boundary polygon stays within defl/2 of the edge in 3D.
            let n0 = 8;
            let mut ss: Vec<(f64, P2, P3)> = Vec::new();
            for k in 0..=n0 {
                let s = k as f64 / n0 as f64;
                if let Some(uv) = uv_at(s) {
                    ss.push((s, uv, face.surf.at(uv[0], uv[1])));
                }
            }
            if ss.len() == n0 + 1 {
                let mut out = vec![ss[0]];
                let mut stack: Vec<((f64, P2, P3), (f64, P2, P3), u32)> = ss.windows(2).rev().map(|w| (w[0], w[1], 0)).collect();
                while let Some((a, b, d)) = stack.pop() {
                    let sm = 0.5 * (a.0 + b.0);
                    let um = uv_at(sm).unwrap();
                    let pm = face.surf.at(um[0], um[1]);
                    let mid = mul(add(a.2, b.2), 0.5);
                    if d < 12 && dist(pm, mid) > 0.5 * defl {
                        let m = (sm, um, pm);
                        stack.push((m, b, d + 1));
                        stack.push((a, m, d + 1));
                    } else {
                        out.push(b);
                    }
                }
                out.pop();
                for (_, uv, p) in out {
                    poly.push(uv);
                    p3.push(p);
                }
            }
        }
        if poly.len() > 2 {
            polys.push(poly);
            pts.push(p3);
        }
    }
    Domain { polys, pts }
}

impl Domain {
    /// Every sample inside the face, or within `near` of its boundary.
    fn holds(&self, ys: &[XS], first: bool, near: f64) -> bool {
        ys.iter().all(|y| {
            let uv = if first { y.ua } else { y.ub };
            let mut inside = false;
            for poly in &self.polys {
                if point_in_poly(poly, uv) {
                    inside = !inside;
                }
            }
            inside
                || self.pts.iter().any(|w| {
                    (0..w.len()).any(|k| {
                        let (a, b) = (w[k], w[(k + 1) % w.len()]);
                        let ab = sub(b, a);
                        let l2 = dot(ab, ab);
                        let t = if l2 > 0.0 { (dot(sub(y.p, a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
                        dist(y.p, add(a, mul(ab, t))) < near
                    })
                })
        })
    }
}

fn dist_polyline(p: P3, ys: &[XS]) -> f64 {
    let mut best = f64::INFINITY;
    for w in ys.windows(2) {
        let (a, b) = (w[0].p, w[1].p);
        let ab = sub(b, a);
        let l2 = dot(ab, ab);
        let t = if l2 > 0.0 { (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
        best = best.min(dist(p, add(a, mul(ab, t))));
    }
    best
}

/// Where a traced intersection passes close to a corner of face f (of solid g), the mesh may have
/// missed it crossing the face's edges there: solve exactly whether an edge of f at that corner
/// meets the other surface near the curve, other than at the curve's own ends.
fn check_corners(g: &GBrep, f: usize, other: &Surface, odom: &Domain, ofirst: bool, ys: &[XS], defl: f64, scale: f64) -> R<()> {
    let near = 5.0 * defl;
    let ends = [ys[0].p, ys[ys.len() - 1].p];
    for &(e, _) in g.faces[f].wires.iter().flatten() {
        let ed = &g.edges[e];
        let Some(c) = &ed.curve else { continue };
        for (v, tv) in [(ed.v0, ed.t0), (ed.v1, ed.t1)] {
            let vp = g.verts[v].p;
            if dist_polyline(vp, ys) > near {
                continue;
            }
            // Start from the curve point nearest the vertex.
            let mut q = ys[0];
            for y in ys {
                if dist(y.p, vp) < dist(q.p, vp) {
                    q = *y;
                }
            }
            let uv0 = near_uv(other, other.invert(vp, Some(q.ub)), q.ub);
            if let Some((t, ouv, p)) = curve_surface(c, other, tv, uv0, scale) {
                let (lo, hi) = (ed.t0.min(ed.t1), ed.t0.max(ed.t1));
                let inside = t > lo + 1e-9 * (hi - lo) && t < hi - 1e-9 * (hi - lo);
                let known = ends.iter().any(|x| dist(*x, p) < 1e-6 * scale.max(1.0));
                // Only a crossing inside the other face is an event the mesh missed.
                let x = XS { p, ua: ouv, ub: ouv, d: [0.0; 3] };
                if inside && !known && dist_polyline(p, ys) < near && odom.holds(&[x], ofirst, 0.0) {
                    if crate::budget::debug_on() {
                        eprintln!("corner: face {f} (side {}) edge {e} vertex {v} at {vp:?}: crossing {p:?} t {t} in [{lo}, {hi}]; vertex to curve {:e}, crossing to curve {:e}, defl {defl:e}; curve ends {:?} {:?}", if ofirst { 1 } else { 0 }, dist_polyline(vp, ys), dist_polyline(p, ys), ends[0], ends[1]);
                    }
                    note_spot(p);
                    return Err("boolean: an intersection passes a corner the mesh did not resolve".into());
                }
            }
        }
    }
    Ok(())
}

/// Unit tangent of the intersection of two surfaces at a point (unoriented).
pub(crate) fn xtangent(fa: &Surface, fb: &Surface, ua: P2, ub: P2) -> Option<P3> {
    let n = cross(unit(fa.normal(ua[0], ua[1])), unit(fb.normal(ub[0], ub[1])));
    if len(n) < 1e-6 { None } else { Some(unit(n)) }
}

/// Traces the intersection of two surfaces from `start` (tangent oriented) to `end` (or back to
/// the start for a closed curve): predictor along the tangent, Newton on the plane across it,
/// steps halved where the tangent turns by more than 0.2 rad.
fn march(fa: &Surface, fb: &Surface, start: XS, end: Option<XS>, hmax: f64, max_len: f64, scale: f64) -> R<Vec<XS>> {
    let mut out = vec![start];
    let mut h = hmax;
    let mut travelled = 0.0;
    loop {
        let x = *out.last().unwrap();
        // Arrival: the target lies within the next step, ahead along the tangent.
        // A loop that crosses one edge once (a seam) starts and ends at the same point: like a
        // closed curve, it must first leave it.
        let away = travelled > 2.0 * hmax.min(max_len / 8.0);
        let target = match end {
            Some(e) if dist(e.p, start.p) > 1e-9 * scale.max(1.0) || away => Some(e),
            Some(_) => None,
            None if away => Some(start),
            None => None,
        };
        if let Some(e) = target {
            let c = sub(e.p, x.p);
            let cl = len(c);
            if cl <= 1.2 * h && (cl < 1e-12 * scale.max(1.0) || dot(c, x.d) > 0.9 * cl) {
                let mut e = e;
                let t = xtangent(fa, fb, e.ua, e.ub).ok_or("boolean: surfaces tangent at an intersection point")?;
                e.d = if dot(t, x.d) < 0.0 { mul(t, -1.0) } else { t };
                if cl < 1e-9 * scale.max(1.0) {
                    out.pop();
                    if out.is_empty() {
                        if crate::budget::debug_on() {
                            eprintln!("zero-length run at {:?}", e.p);
                        }
                        return Err("boolean: intersection edge of zero length".into());
                    }
                }
                out.push(e);
                return Ok(out);
            }
        }
        if travelled > max_len {
            if crate::budget::debug_on() {
                let best = out.iter().map(|y| end.map_or(dist(y.p, start.p), |e| dist(y.p, e.p))).fold(f64::INFINITY, f64::min);
                eprintln!("march: start {:?} end {:?} travelled {travelled} max {max_len} steps {} closest {best} h {h}", start.p, end.map(|e| e.p), out.len());
                for y in &out {
                    eprintln!("   {:?} d {:?} ua {:?} ub {:?}", y.p, y.d, y.ua, y.ub);
                }
                if let Some(e) = end {
                    eprintln!("   end ua {:?} ub {:?}", e.ua, e.ub);
                }
            }
            return Err("boolean: tracing the intersection did not reach its end".into());
        }
        let g = add(x.p, mul(x.d, h));
        let (da, db) = (duv(fa, x.ua, x.d), duv(fb, x.ub, x.d));
        let ga = [x.ua[0] + da[0] * h, x.ua[1] + da[1] * h];
        let gb = [x.ub[0] + db[0] * h, x.ub[1] + db[1] * h];
        let ok = surf_surf(fa, fb, ga, gb, g, x.d, scale).and_then(|(ua, ub, p)| {
            let c = sub(p, x.p);
            let cl = len(c);
            let t = xtangent(fa, fb, ua, ub)?;
            let t = if dot(t, x.d) < 0.0 { mul(t, -1.0) } else { t };
            let turn = dot(t, x.d).clamp(-1.0, 1.0).acos();
            // The chord must agree with the tangents at both ends (else the step jumped to
            // another part of the curve).
            if cl < 0.3 * h || cl > 1.5 * h || dot(c, x.d) <= 0.95 * cl || dot(c, t) <= 0.95 * cl || turn > 0.2 {
                return None;
            }
            Some((XS { p, ua, ub, d: t }, cl, turn))
        });
        match ok {
            Some((y, cl, turn)) => {
                // A step that passes its target (longer than planned, or the target slightly
                // off the tangent) arrives there instead of overshooting.
                if let Some(e) = target {
                    let c = sub(y.p, x.p);
                    let s = dot(sub(e.p, x.p), c) / dot(c, c).max(1e-300);
                    let q = add(x.p, mul(c, s.clamp(0.0, 1.0)));
                    if s > 0.0 && s <= 1.0 && dist(q, e.p) < 0.25 * cl {
                        let mut e = e;
                        let t = xtangent(fa, fb, e.ua, e.ub).ok_or("boolean: surfaces tangent at an intersection point")?;
                        e.d = if dot(t, x.d) < 0.0 { mul(t, -1.0) } else { t };
                        out.push(e);
                        return Ok(out);
                    }
                }
                out.push(y);
                travelled += cl;
                if turn < 0.05 {
                    h = (h * 1.5).min(hmax);
                }
            }
            None => {
                h *= 0.5;
                if h < 1e-7 * scale.max(1.0) {
                    return Err("boolean: tracing the intersection stalls (tangent surfaces?)".into());
                }
            }
        }
    }
}

pub(crate) struct XEdge {
    pub(crate) curve: Curve,
    pub(crate) t1: f64,
    pub(crate) pa: PCurve,
    pub(crate) pb: PCurve,
    pub(crate) dev: f64,
}

thread_local! {
    /// Set while an edge is built whose samples close in on a vertex on purpose: none is dropped.
    static KEEP_SAMPLES: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The parameters of samples on a surface that goes on past its border: where a projection stopped at the
/// border, those beyond it, on the same turn as the sample before.
fn past_border(f: &Surface, xs: &mut [XS], of: fn(&mut XS) -> &mut P2, scale: f64) {
    if !matches!(f, Surface::Nurbs(_) | Surface::Extrusion(..) | Surface::Revolution(..)) {
        return;
    }
    let mut changed = false;
    for x in xs.iter_mut() {
        let (p, q) = (x.p, of(x));
        let far = dist(f.at(q[0], q[1]), p);
        if !(far > 1e-6 * scale) {
            continue;
        }
        let mut uv = *q;
        for _ in 0..20 {
            let (s, a, b) = f.d1(uv[0], uv[1]);
            let w = sub(p, s);
            let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
            let det = aa * bb - ab * ab;
            if !(det > 1e-12 * aa * bb) {
                break;
            }
            let (wa, wb) = (dot(w, a), dot(w, b));
            let d = [(wa * bb - wb * ab) / det, (wb * aa - wa * ab) / det];
            uv = [uv[0] + d[0], uv[1] + d[1]];
            if len(add(mul(a, d[0]), mul(b, d[1]))) < 1e-12 * scale {
                break;
            }
        }
        if dist(f.at(uv[0], uv[1]), p) < 1e-3 * far {
            *q = uv;
            changed = true;
        }
    }
    if !changed {
        return;
    }
    for (k, w) in [f.uperiod(), f.vperiod()].into_iter().enumerate() {
        let Some(w) = w else { continue };
        for i in 1..xs.len() {
            let before = of(&mut xs[i - 1])[k];
            let x = &mut of(&mut xs[i])[k];
            *x += w * ((before - *x) / w).round();
        }
    }
}

/// The intersection edge through exact samples (first and last fixed), refined until the 3D
/// curve and both parameter curves stay within `tol` of the true intersection.
pub(crate) fn build_edge(fa: &Surface, fb: &Surface, mut xs: Vec<XS>, tol: f64, scale: f64) -> R<XEdge> {
    let tangent = |ua: P2, ub: P2, dir: P3| -> P3 {
        let n = cross(fa.normal(ua[0], ua[1]), fb.normal(ub[0], ub[1]));
        let l = len(n);
        if l < 1e-9 {
            return dir;
        }
        let n = mul(n, 1.0 / l);
        if dot(n, dir) < 0.0 { mul(n, -1.0) } else { n }
    };
    let params = |xs: &[XS]| -> Vec<f64> {
        let mut t = vec![0.0];
        for w in xs.windows(2) {
            t.push(t.last().unwrap() + dist(w[0].p, w[1].p));
        }
        t
    };
    if !crate::budget::env_on!("BZK_NO_PAST_BORDER") {
        for (f, of) in [(fa, (|x| &mut x.ua) as fn(&mut XS) -> &mut P2), (fb, |x| &mut x.ub)] {
            past_border(f, &mut xs, of, scale);
        }
    }
    // Interior samples onto both surfaces at full precision (the exact section's samples are
    // good to its tolerance only, which can exceed the fit tolerance: refinement next to such a
    // sample would then never converge). The ends are vertices and stay.
    // An interior sample right next to an end (an end crossing from an input edge can lie off
    // the exact curve by that edge's tolerance, beside the curve's own sample): dropped, else
    // the end piece is degenerate and its midpoint cannot be put on both surfaces.
    if crate::gxsect::near_end_on() {
        while xs.len() > 2 && dist(xs[0].p, xs[1].p) < 0.25 * dist(xs[1].p, xs[2].p) && dist(xs[0].p, xs[1].p) < tol.max(1e-6 * scale) {
            xs.remove(1);
        }
        while xs.len() > 2 {
            let k = xs.len();
            if dist(xs[k - 1].p, xs[k - 2].p) < 0.25 * dist(xs[k - 2].p, xs[k - 3].p) && dist(xs[k - 1].p, xs[k - 2].p) < tol.max(1e-6 * scale) {
                xs.remove(k - 2);
            } else {
                break;
            }
        }
    }
    let n_in = xs.len();
    // Dense samples (over 64: the exact section samples at its own step) are thinned first: a sample is
    // dropped where the cubic Hermite piece between the kept neighbours passes it within half
    // the fit tolerance. The refinement below still checks every piece against the surfaces.
    if xs.len() > 64 && !KEEP_SAMPLES.with(|k| k.get()) && !crate::budget::env_on!("BZK_NOTHIN") {
        let mut cum = vec![0.0];
        for w in xs.windows(2) {
            cum.push(cum.last().unwrap() + dist(w[0].p, w[1].p));
        }
        let fits = |i: usize, j: usize| -> bool {
            let h = cum[j] - cum[i];
            if !(h > 0.0) {
                return false;
            }
            let (a, b) = (&xs[i], &xs[j]);
            // The 3D piece and both parameter pieces (through their surfaces) pass every
            // dropped sample.
            let (da0, da1, db0, db1) = (duv(fa, a.ua, a.d), duv(fa, b.ua, b.d), duv(fb, a.ub, a.d), duv(fb, b.ub, b.d));
            (i + 1..j).all(|k| {
                let sk = (cum[k] - cum[i]) / h;
                let qa = hermite2(a.ua, da0, b.ua, da1, h, sk);
                let qb = hermite2(a.ub, db0, b.ub, db1, h, sk);
                dist(hermite3(a.p, a.d, b.p, b.d, h, sk), xs[k].p) <= 0.5 * tol
                    && dist(fa.at(qa[0], qa[1]), xs[k].p) <= 0.5 * tol
                    && dist(fb.at(qb[0], qb[1]), xs[k].p) <= 0.5 * tol
            })
        };
        let mut keep = vec![0usize];
        let mut i = 0;
        let n = xs.len();
        while i < n - 1 {
            let mut j = i + 1;
            while j + 1 < n && fits(i, j + 1) {
                j += 1;
            }
            keep.push(j);
            i = j;
        }
        if keep.len() < n {
            xs = keep.iter().map(|&k| xs[k]).collect();
        }
    }
    if !crate::budget::env_on!("BZK_NOPOLISH") {
        let n = xs.len();
        for k in 1..n.saturating_sub(1) {
            let x = xs[k];
            if let Some((ua, ub, p)) = surf_surf(fa, fb, x.ua, x.ub, x.p, x.d, scale) {
                if dist(p, x.p) < 1e-5 * scale.max(1.0) {
                    xs[k] = XS { p, ua, ub, d: tangent(ua, ub, x.d) };
                }
            }
        }
    }
    // How far each end lies off the exact curve (it is an edge's end, off by that edge's
    // tolerance): the end pieces cannot come closer than that, however short they are made.
    let end_off = |x: &XS| -> f64 {
        if !end_off_on() || !EXACT_MODE.with(|m| m.get()) {
            return 0.0;
        }
        let d = surf_surf(fa, fb, x.ua, x.ub, x.p, x.d, scale).map_or(0.0, |r| dist(r.2, x.p));
        if d <= 1e-6 * scale { d } else { 0.0 }
    };
    let (off0, off1) = (end_off(&xs[0]), end_off(&xs[xs.len() - 1]));
    // An end on an edge that runs a little beyond the natural border of its own spline surface
    // (a file's edge off its face): the exact curve goes on past that border. There the
    // parameter curve stays on the border, off by no more than the end itself.
    let border = |f: &Surface, uv: P2| -> P2 {
        let d = f.domain();
        [uv[0].clamp(d.0[0], d.0[1]), uv[1].clamp(d.1[0], d.1[1])]
    };
    let lim = |f: &Surface, of: &dyn Fn(&XS) -> P2| -> f64 {
        if !end_off_on() || !EXACT_MODE.with(|m| m.get()) || !matches!(f, Surface::Nurbs(_)) {
            return 0.0;
        }
        [&xs[0], &xs[xs.len() - 1]].iter().map(|x| dist({ let q = of(x); f.at(q[0], q[1]) }, x.p)).filter(|&d| d > tol && d <= 2e-5 * scale).fold(0.0, f64::max)
    };
    let (la, lb) = (1.5 * lim(fa, &|x| x.ua), 1.5 * lim(fb, &|x| x.ub));
    let outside = |f: &Surface, uv: P2| border(f, uv) != uv;
    let on_border = |f: &Surface, uv: P2| {
        let d = f.domain();
        uv[0] <= d.0[0] || uv[0] >= d.0[1] || uv[1] <= d.1[0] || uv[1] >= d.1[1]
    };
    if la > 0.0 || lb > 0.0 {
        for x in xs.iter_mut() {
            if la > 0.0 {
                x.ua = border(fa, x.ua);
            }
            if lb > 0.0 {
                x.ub = border(fb, x.ub);
            }
        }
    }
    let mut refit = vec![false; xs.len()];
    for _round in 0..16 {
        crate::budget::check("boolean")?;
        let ts = params(&xs);
        let mut ins: Vec<(usize, XS)> = Vec::new();
        let mut retry = false;
        for i in 0..xs.len() - 1 {
            let h = ts[i + 1] - ts[i];
            let (a, b) = (&xs[i], &xs[i + 1]);
            let g = hermite3(a.p, a.d, b.p, b.d, h, 0.5);
            let ga = hermite2(a.ua, duv(fa, a.ua, a.d), b.ua, duv(fa, b.ua, b.d), h, 0.5);
            let gb = hermite2(a.ub, duv(fb, a.ub, a.d), b.ub, duv(fb, b.ub, b.d), h, 0.5);
            let mut dir = unit(sub(b.p, a.p));
            // The cut through the piece's middle: across the curve. A chord far from the curve's
            // tangents (an end off the exact curve by its edge's tolerance, on a short piece)
            // would cut along it instead: the mean tangent then.
            let tm = add(a.d, b.d);
            if mid_tangent_on() && EXACT_MODE.with(|m| m.get()) && (i == 0 || i + 2 == xs.len()) && len(tm) > 1e-9 && dot(dir, unit(tm)) < 0.9 {
                if crate::budget::env_on!("BZK_DEBUG_MT") {
                    eprintln!("mid tangent: h {h:e} scale {scale:e} tol {tol:e} dot {:.3} ad.bd {:.3}", dot(dir, unit(tm)), dot(a.d, b.d));
                }
                dir = unit(tm);
            }
            let Some((ua, ub, p)) = surf_surf(fa, fb, ga, gb, g, dir, scale) else {
                // At an end where the surfaces touch but for a rounding of the file they need not meet at
                // all: the piece as it is, where it keeps within the tolerance of both.
                let keeps = |s: f64| {
                    let q = hermite3(a.p, a.d, b.p, b.d, h, s);
                    let qa = hermite2(a.ua, duv(fa, a.ua, a.d), b.ua, duv(fa, b.ua, b.d), h, s);
                    let qb = hermite2(a.ub, duv(fb, a.ub, a.d), b.ub, duv(fb, b.ub, b.d), h, s);
                    dist(fa.at(qa[0], qa[1]), q).max(dist(fb.at(qb[0], qb[1]), q)) <= tol
                };
                if (i == 0 || i + 2 == xs.len()) && (1..8).all(|k| keeps(k as f64 / 8.0)) && !crate::budget::env_on!("BZK_NO_TOUCH_END") {
                    continue;
                }
                if crate::budget::debug_on() {
                    eprintln!("lost: piece {i}/{} h {h:e} a {:?} {:?} {:?} b {:?} {:?} {:?} fa {fa:?} fb {fb:?}", xs.len(), a.p, a.ua, a.ub, b.p, b.ua, b.ub);
                }
                return Err("boolean: intersection curve lost between samples".into());
            };
            // Within `la`/`lb` where the piece runs along the border (above).
            let (mut ea, mut eb) = (dist(fa.at(ga[0], ga[1]), p), dist(fb.at(gb[0], gb[1]), p));
            let (mut ua, mut ub) = (ua, ub);
            if la > 0.0 && ea <= la && (outside(fa, ua) || on_border(fa, a.ua) || on_border(fa, b.ua)) {
                ea = 0.0;
                ua = border(fa, ua);
            }
            if lb > 0.0 && eb <= lb && (outside(fb, ub) || on_border(fb, a.ub) || on_border(fb, b.ub)) {
                eb = 0.0;
                ub = border(fb, ub);
            }
            let err = dist(g, p).max(ea).max(eb);
            if crate::budget::env_on!("BZK_EDGESTAT2") && _round < 3 && i % 50 == 0 {
                eprintln!("  round {_round} piece {i}/{} h {h:.3e} err3d {:.2e} erra {:.2e} errb {:.2e} angle {:.2e}", xs.len(), dist(g, p), dist(fa.at(ga[0], ga[1]), p), dist(fb.at(gb[0], gb[1]), p), len(cross(unit(fa.normal(ua[0], ua[1])), unit(fb.normal(ub[0], ub[1])))));
            }
            let mut ptol = tol;
            if i == 0 {
                ptol = ptol.max(2.0 * off0);
            }
            if i + 2 == xs.len() {
                ptol = ptol.max(2.0 * off1);
            }
            if err > ptol {
                if h < 1e-7 * scale.max(1.0) && !refit[i] && !crate::budget::env_on!("BZK_NOREFIT") {
                    // Near-tangent surfaces make the normals' cross product a poor tangent at
                    // a sample: take the tangents of this piece's ends from neighbouring samples
                    // (once), then keep refining.
                    for k in [i, i + 1] {
                        let a = xs[k.saturating_sub(1)].p;
                        let b = xs[(k + 1).min(xs.len() - 1)].p;
                        let c = sub(b, a);
                        if len(c) > 0.0 {
                            xs[k].d = unit(c);
                        }
                    }
                    refit[i] = true;
                    retry = true;
                    continue;
                }
                if h < 1e-7 * scale.max(1.0) && err < 1e-6 * scale.max(1.0) {
                    // Converged as far as the parametrisations allow here (domain ends, far
                    // origins): keep the piece; the edge tolerance takes the measured deviation.
                    continue;
                }
                if h < 1e-7 * scale.max(1.0) {
                    if crate::budget::debug_on() {
                        eprintln!("no convergence (ends off {off0:e} {off1:e}, tol {tol:e}) at piece {i} of {}: h {h:e} err {err:e} (3d {:e} a {:e} b {:e}) ua {:?}->{:?} ub {:?}->{:?} surfs {:?} {:?}", xs.len(), dist(g, p), dist(fa.at(ga[0], ga[1]), p), dist(fb.at(gb[0], gb[1]), p), xs[i].ua, xs[i + 1].ua, xs[i].ub, xs[i + 1].ub, std::mem::discriminant(fa), std::mem::discriminant(fb));
                        for (k, x) in xs.iter().enumerate().skip(i.saturating_sub(12)).take(16) {
                            eprintln!("  {k} p {:?} d {:?} ua {:?} ub {:?} da {:?} db {:?} off {:e}", x.p, x.d, x.ua, x.ub, duv(fa, x.ua, x.d), duv(fb, x.ub, x.d), dist(fb.at(x.ub[0], x.ub[1]), x.p));
                        }
                    }
                    return Err("boolean: intersection curve does not converge (tangent surfaces?)".into());
                }
                ins.push((i + 1, XS { p, ua, ub, d: tangent(ua, ub, dir) }));
            }
        }
        if ins.is_empty() && !retry {
            break;
        }
        if xs.len() + ins.len() > 20000 {
            return Err("boolean: intersection curve needs too many pieces".into());
        }
        for (k, (i, x)) in ins.into_iter().enumerate() {
            xs.insert(i + k, x);
            refit.insert(i + k, false);
        }
    }
    Ok(edge_through(fa, fb, &xs, n_in))
}

/// The edge through samples with their tangents, as cubic pieces, with its largest distance from
/// both surfaces.
pub(crate) fn edge_through(fa: &Surface, fb: &Surface, xs: &[XS], n_in: usize) -> XEdge {
    let mut ts = vec![0.0];
    for w in xs.windows(2) {
        ts.push(ts.last().unwrap() + dist(w[0].p, w[1].p));
    }
    let n = xs.len() - 1;
    if crate::budget::env_on!("BZK_EDGESTAT") {
        eprintln!("build_edge: {n_in} samples in, {n} pieces, length {:.4}, surfaces {:?} / {:?}", ts[n], std::mem::discriminant(fa), std::mem::discriminant(fb));
    }
    // Bezier poles of the pieces, then the C1 B-spline with double interior knots.
    let mut p3: Vec<P3> = vec![xs[0].p];
    let mut pa: Vec<P2> = vec![xs[0].ua];
    let mut pb: Vec<P2> = vec![xs[0].ub];
    let mut dev: f64 = 0.0;
    for i in 0..n {
        let h = ts[i + 1] - ts[i];
        let (a, b) = (&xs[i], &xs[i + 1]);
        let (da, db) = (duv(fa, a.ua, a.d), duv(fa, b.ua, b.d));
        let (ea, eb) = (duv(fb, a.ub, a.d), duv(fb, b.ub, b.d));
        p3.push(add(a.p, mul(a.d, h / 3.0)));
        p3.push(sub(b.p, mul(b.d, h / 3.0)));
        p3.push(b.p);
        pa.push([a.ua[0] + da[0] * h / 3.0, a.ua[1] + da[1] * h / 3.0]);
        pa.push([b.ua[0] - db[0] * h / 3.0, b.ua[1] - db[1] * h / 3.0]);
        pa.push(b.ua);
        pb.push([a.ub[0] + ea[0] * h / 3.0, a.ub[1] + ea[1] * h / 3.0]);
        pb.push([b.ub[0] - eb[0] * h / 3.0, b.ub[1] - eb[1] * h / 3.0]);
        pb.push(b.ub);
        // Deviation of the 3D curve from both surfaces' parameter curves at a few points.
        for k in 1..16 {
            let s = k as f64 / 16.0;
            let c = hermite3(a.p, a.d, b.p, b.d, h, s);
            let qa = hermite2(a.ua, da, b.ua, db, h, s);
            let qb = hermite2(a.ub, ea, b.ub, eb, h, s);
            dev = dev.max(dist(c, fa.at(qa[0], qa[1]))).max(dist(c, fb.at(qb[0], qb[1])));
        }
    }
    if crate::budget::env_on!("BZK_EDGESTAT") && dev > 1e-6 {
        eprintln!("build_edge dev {dev:e}: {n_in} samples in, {n} pieces, surfaces {:?} / {:?}", std::mem::discriminant(fa), std::mem::discriminant(fb));
    }
    let mut bp: Vec<P3> = vec![p3[0]];
    for k in 0..n {
        bp.push(p3[3 * k + 1]);
        bp.push(p3[3 * k + 2]);
    }
    bp.push(p3[3 * n]);
    let mults: Vec<usize> = (0..=n).map(|i| if i == 0 || i == n { 4 } else { 2 }).collect();
    let curve = Curve::Nurbs(Shared::new(Nurbs::new(3, &bp, None, &ts, &mults)));
    XEdge { curve, t1: ts[n], pa: PCurve::Spline { knots: ts.clone().into(), poles: pa.into() }, pb: PCurve::Spline { knots: ts.into(), poles: pb.into() }, dev }
}

// ------------------------------------------------------------------ point in solid

/// Ray parity of point p against a closed mesh (retries other directions near degeneracies).
fn inside_mesh(s: &Side, p: P3) -> R<bool> {
    if !ray_grid() {
        let tris: Vec<[P3; 3]> = (0..s.m.idx.len() as u32 / 3).map(|t| s.tri(t)).collect();
        return inside_tris(&tris, p);
    }
    let all = || -> Vec<[P3; 3]> { (0..s.m.idx.len() as u32 / 3).map(|t| s.tri(t)).collect() };
    'dir: for (k, d) in RAY_DIRS.iter().enumerate() {
        let d = unit(*d);
        let g = s.rays[k].get_or_init(|| RayGrid::new(all(), d));
        let mut n = 0;
        for &t in g.cand(p) {
            match ray_hit(&g.tris[t as usize], p, d) {
                Hit::No => {}
                Hit::Yes => n += 1,
                Hit::Edge => continue 'dir,
            }
        }
        return Ok(n % 2 == 1);
    }
    Err("boolean: point classification is ambiguous".into())
}

/// Distance from p to the triangle t.
pub(crate) fn point_tri_dist(p: P3, t: &[P3; 3]) -> f64 {
    let [a, b, c] = *t;
    let (ab, ac, ap) = (sub(b, a), sub(c, a), sub(p, a));
    let n = cross(ab, ac);
    let nn = dot(n, n);
    if nn > 0.0 {
        // Inside the prism over the triangle: the distance to its plane.
        let w = dot(cross(ab, ap), n) / nn;
        let v = dot(cross(ap, ac), n) / nn;
        if v >= 0.0 && w >= 0.0 && v + w <= 1.0 {
            return dot(ap, n).abs() / nn.sqrt();
        }
    }
    let seg = |x: P3, y: P3| {
        let xy = sub(y, x);
        let l2 = dot(xy, xy);
        let s = if l2 > 0.0 { (dot(sub(p, x), xy) / l2).clamp(0.0, 1.0) } else { 0.0 };
        dist(p, add(x, mul(xy, s)))
    };
    seg(a, b).min(seg(b, c)).min(seg(c, a))
}

fn coarse_shells() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_COARSE_SHELLS").is_none())
}

fn ray_grid() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_RAY_GRID").is_none())
}

enum Hit {
    No,
    Yes,
    Edge,
}

/// The ray from p along unit d against one triangle: the test of inside_tris.
fn ray_hit(t: &[P3; 3], p: P3, d: P3) -> Hit {
    let [a, b, c] = *t;
    let e1 = sub(b, a);
    let e2 = sub(c, a);
    let h = cross(d, e2);
    let det = dot(e1, h);
    let sc = len(e1) * len(e2);
    if det.abs() < 1e-12 * sc {
        return Hit::No;
    }
    let f = 1.0 / det;
    let sv = sub(p, a);
    let u = f * dot(sv, h);
    let q = cross(sv, e1);
    let v = f * dot(d, q);
    let w = f * dot(e2, q);
    let eps = 1e-9;
    if w < -eps * sc.sqrt() || u < -eps || v < -eps || u + v > 1.0 + eps {
        return Hit::No;
    }
    if u < eps || v < eps || u + v > 1.0 - eps || w.abs() < eps * sc.sqrt() {
        return Hit::Edge;
    }
    Hit::Yes
}

fn inside_tris(tris: &[[P3; 3]], p: P3) -> R<bool> {
    let dirs = RAY_DIRS;
    'dir: for d in dirs {
        let d = unit(d);
        let mut n = 0;
        for &[a, b, c] in tris {
            let e1 = sub(b, a);
            let e2 = sub(c, a);
            let h = cross(d, e2);
            let det = dot(e1, h);
            let sc = len(e1) * len(e2);
            if det.abs() < 1e-12 * sc {
                continue;
            }
            let f = 1.0 / det;
            let sv = sub(p, a);
            let u = f * dot(sv, h);
            let q = cross(sv, e1);
            let v = f * dot(d, q);
            let w = f * dot(e2, q);
            let eps = 1e-9;
            if w < -eps * sc.sqrt() || u < -eps || v < -eps || u + v > 1.0 + eps {
                continue;
            }
            if u < eps || v < eps || u + v > 1.0 - eps || w.abs() < eps * sc.sqrt() {
                continue 'dir;
            }
            n += 1;
        }
        return Ok(n % 2 == 1);
    }
    Err("boolean: point classification is ambiguous".into())
}

// ------------------------------------------------------------------ the operation

/// One loop run between events, on one face pair.
struct Run {
    fa: usize,
    fb: usize,
    /// Loop points: (point index, uv hint on fa, uv hint on fb).
    pts: Vec<(usize, P2, P2)>,
    closed: bool,
}

/// An event vertex: in the result, and where it lies on its edge.
struct EvV {
    v: usize,
    p: P3,
    /// Solid of the edge (0: A, 1: B), edge, parameter, uv on the other solid's face, that face.
    side: u8,
    edge: usize,
    t: f64,
    face: usize,
    uv: P2,
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum St {
    Unknown,
    In,
    Out,
    /// On the other solid's boundary (a vertex in a contact plane).
    On,
}

// The boolean, first on a mesh of 1/1000 of the parts' size; where the mesh's topology and the
// exact geometry disagree (an intersection passing a vertex closer than the mesh resolves), again
// on finer meshes.
thread_local! {
    static SPOT: std::cell::Cell<Option<P3>> = const { std::cell::Cell::new(None) };
}

/// The place where the mesh path just failed for want of mesh resolution.
fn note_spot(p: P3) {
    SPOT.with(|c| c.set(Some(p)));
}

/// The parts' size: the larger diagonal of their vertices' boxes.
/// Where a face lies against the other solid next to an edge in a contact plane.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Loc {
    In,
    Out,
    /// On a face of the other solid, outward normals alike or opposite.
    Same,
    Opp,
}

/// Whether solid s keeps a face where it lies at l (s = 1 is the tool of a cut): a face on a
/// face of the other solid with the same outward normal is kept once (from a), with opposite
/// normals only by a cut (from a).
fn keeps(s: usize, op: BoolOp, l: Loc) -> bool {
    matches!(
        (op, s, l),
        (BoolOp::Fuse, 0, Loc::Out | Loc::Same) | (BoolOp::Fuse, 1, Loc::Out) | (BoolOp::Common, 0, Loc::In | Loc::Same) | (BoolOp::Common, 1, Loc::In) | (BoolOp::Cut, 0, Loc::Out | Loc::Opp) | (BoolOp::Cut, 1, Loc::In)
    )
}

/// At p on edge e of g (tangent t along the edge's curve), the direction into face f of g (used
/// forward or not), and f's outward normal there.
fn into_face(g: &GBrep, f: usize, p: P3, t: P3, fw: bool) -> (P3, P3) {
    let fc = &g.faces[f];
    let uv = fc.surf.invert(p, None);
    let n = unit(fc.surf.normal(uv[0], uv[1]));
    let tu = if fw { t } else { mul(t, -1.0) };
    (unit(cross(n, tu)), out_normal(fc, uv))
}

/// The farthest a face's boundary gets from the plane through p with normal n (signed).
fn farthest_off(g: &GBrep, f: usize, p: P3, n: P3) -> f64 {
    let mut x: f64 = 0.0;
    for &(e, _) in g.faces[f].wires.iter().flatten() {
        let ed = &g.edges[e];
        let Some(c) = &ed.curve else { continue };
        for i in 0..=16 {
            let y = dot(sub(c.at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / 16.0), p), n);
            if y.abs() > x.abs() {
                x = y;
            }
        }
    }
    x
}

/// The direction w into a curved face at p and its outward normal nf there, both turned a little
/// to the side the face bends to where it is tangent to one of the contact planes (normals
/// `planes`) it only runs out into: the section found such a face on one side of the plane.
fn bent(g: &GBrep, f: usize, p: P3, w: P3, nf: P3, planes: &[P3]) -> (P3, P3) {
    if matches!(g.faces[f].surf, Surface::Plane(_)) {
        return (w, nf);
    }
    for &n in planes {
        if dot(w, n).abs() < 1e-6 && len(cross(nf, n)) < 1e-6 {
            let x = farthest_off(g, f, p, n);
            let w2 = unit(add(w, mul(n, 0.01 * x.signum())));
            return (w2, unit(sub(nf, mul(w2, dot(nf, w2)))));
        }
    }
    (w, nf)
}

/// Where the solid g lies at the point p of its edge (tangent t along the edge's curve; inc:
/// the two faces of g there, each with the direction it uses the edge), seen in the direction v
/// across the edge from a face with outward normal nf: on one of the two faces (v along it:
/// with normals alike or opposite), else inside or outside g's wedge there.
fn wedge_loc(g: &GBrep, inc: &[(usize, bool)], p: P3, t: P3, v: P3, nf: P3, planes: &[P3]) -> R<Loc> {
    if inc.len() != 2 {
        return Err("boolean: an edge in contact not used by two faces".into());
    }
    let fs: Vec<(P3, P3)> = inc
        .iter()
        .map(|&(f, fw)| {
            let (w, n) = into_face(g, f, p, t, fw);
            bent(g, f, p, w, n, planes)
        })
        .collect();
    for &(w, n) in &fs {
        let c = dot(v, w);
        if c > 1.0 - 1e-9 {
            return Ok(if dot(nf, n) > 0.0 { Loc::Same } else { Loc::Opp });
        }
        if c > 1.0 - 1e-6 {
            return Err("boolean: a face nearly along a face of the other solid".into());
        }
    }
    let ((w1, n1), (_, n2)) = (fs[0], fs[1]);
    let (d1, d2, cv) = (dot(v, n1), dot(v, n2), dot(w1, n2));
    let neg = |x: f64| x < -1e-9;
    if (d1.abs() > 1e-12 && d1.abs() < 1e-6) || (d2.abs() > 1e-12 && d2.abs() < 1e-6) {
        return Err("boolean: a face nearly along a face of the other solid".into());
    }
    let inside = if cv.abs() < 1e-9 {
        // A flat edge (both faces on one surface there): the side of either.
        neg(d1)
    } else if cv < 0.0 {
        neg(d1) && neg(d2)
    } else {
        neg(d1) || neg(d2)
    };
    Ok(if inside { Loc::In } else { Loc::Out })
}

fn boolean_scale(a: &GBrep, b: &GBrep) -> f64 {
    let size = |g: &GBrep| { let (lo, hi) = crate::gprim::bbox(g); dist(lo, hi) };
    size(a).max(size(b)).max(1e-9)
}

thread_local! {
    static LEVEL_LOG: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

fn local_refine() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_SPOTS").is_some())
}

/// Each output face names its operand (0 or 1) and the face index in it.
pub type BooleanResult = (GBrep, Vec<(usize, usize)>);

pub fn boolean_with_origins(a: &GBrep, b: &GBrep, op: BoolOp) -> R<BooleanResult> {
    boolean_with_ops(a, b, &[op], false).map(|mut v| v.remove(0))
}

thread_local! {
    /// While the attempts run on solids whose edges were made exact.
    static TRUED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

thread_local! {
    static ONLY_CONTACT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The boolean with a tool whose faces lie on those of a and touch them (a blend's body): straight the
/// way made for that, `overlay.rs`.
pub(crate) fn boolean_in_contact(a: &GBrep, b: &GBrep, op: BoolOp) -> R<GBrep> {
    let old = ONLY_CONTACT.with(|x| x.replace(true));
    let r = boolean(a, b, op);
    ONLY_CONTACT.with(|x| x.set(old));
    r
}

pub fn boolean(a: &GBrep, b: &GBrep, op: BoolOp) -> R<GBrep> {
    let contact = ONLY_CONTACT.with(|x| x.get());
    crate::gbool_memory::once(a, b, op, contact, || boolean_with(a, b, op, false))
}

/// As `boolean`; with `jitter`, a degenerate mesh contact is retried once at a resolution that
/// shares no sample positions with the first (for tools that are all meshed at that resolution,
/// such as many cylinders cut at once; a coarse planar tool keeps its mesh and gains nothing).
pub fn boolean_with(a: &GBrep, b: &GBrep, op: BoolOp, jitter: bool) -> R<GBrep> {
    boolean_with_ops(a, b, &[op], jitter).map(|mut v| v.remove(0).0)
}

/// Two booleans of the same pair (the two halves of a split, say) from one section.
pub fn boolean_pair(a: &GBrep, b: &GBrep, ops: [BoolOp; 2]) -> R<(GBrep, GBrep)> {
    let mut v = boolean_with_ops(a, b, &ops, false)?;
    let y = v.pop().unwrap();
    let x = v.pop().unwrap();
    if matches!(ops, [BoolOp::Common, BoolOp::Cut] | [BoolOp::Cut, BoolOp::Common]) {
        crate::gcheck::check_partition(a, [&x.0, &y.0])?;
    } else {
        for part in [&x.0, &y.0] {
            crate::gcheck::check_closure(part, crate::gcheck::Closure::Split)?;
        }
    }
    Ok((x.0, y.0))
}

fn boolean_with_ops(a: &GBrep, b: &GBrep, op: &[BoolOp], jitter: bool) -> R<Vec<BooleanResult>> {
    // A coordinate that is no number compares as far from everything.
    if [a, b].iter().any(|g| g.verts.iter().any(|v| !v.p.iter().all(|x| x.is_finite()))) {
        return Err("boolean: a vertex without finite coordinates".into());
    }
    if a.faces.is_empty() || b.faces.is_empty() {
        return Err("boolean: one of the bodies is empty".into());
    }
    let _budget = crate::budget::guard();
    // (Where the time is up already, none of the ways below is begun.)
    crate::budget::check("boolean")?;
    let mut tried = false;
    let r = boolean_attempts(a, b, op, jitter, &mut tried).or_else(|e| if tried { Err(e) } else { freeform_attempt(a, b, op).ok_or(e) });
    // Parts lined up with each other meet in lines of both meshes where nothing touches: before
    // that is a refusal, another resolution is asked.
    let r = r.or_else(|e| if !jitter && e.contains("degenerate mesh contact") { boolean_attempts(a, b, op, true, &mut true) } else { Err(e) });
    let r = r.or_else(|e| match op {
        [BoolOp::Fuse] if !crate::budget::env_on!("BZK_NO_SEWN") => crate::gcreate::sewn(a, b).map(|x| vec![x]).ok_or(e),
        [BoolOp::Cut] if !crate::budget::env_on!("BZK_NO_CARVED") => crate::gcreate::carved(a, b).map(|x| vec![x]).ok_or(e),
        _ => Err(e),
    })?;
    Ok(r.into_iter().map(|(g, from)| crate::gunify::over_seams(g, from)).collect())
}

/// The freeform section before the first mesh level, which fails more often where freeform faces
/// meet and costs as much (BZK_NO_FREE_FIRST: after it).
fn free_first() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_FREE_FIRST").is_none())
}

/// The exact section once more with freeform faces traced by contours and enclosure: slower than
/// the coarsest mesh, but it resolves what a mesh cannot, and faster than the finer ones.
fn freeform_attempt(a: &GBrep, b: &GBrep, op: &[BoolOp]) -> Option<Vec<BooleanResult>> {
    let free = |g: &GBrep| g.faces.iter().any(|f| matches!(f.surf, Surface::Nurbs(_) | Surface::Extrusion(..) | Surface::Revolution(..)));
    if crate::budget::env_on!("BZK_NO_FREE_LAST") || crate::budget::env_on!("BZK_NOEXACT") || !(free(a) || free(b)) {
        return None;
    }
    let t0 = std::time::Instant::now();
    let old = EXACT_MODE.with(|m| m.replace(true));
    let r = crate::gxsect::with_freeform(|| {
        crate::gxsect::refused_at_edge();
        boolean_ops(a, b, op, 1e-3, true).or_else(|e| seams_elsewhere(a, b, op).ok_or(e))
    });
    EXACT_MODE.with(|m| m.set(old));
    if crate::budget::debug_on() || crate::budget::env_on!("BZK_TIME") {
        eprintln!("boolean exact with freeform faces: {} in {:.2} ms", r.as_ref().err().map_or("done", |x| x), t0.elapsed().as_secs_f64() * 1e3);
    }
    r.ok()
}

/// After a section refused at an edge in a special position: again with the seams of round parts
/// turned out of the way. A thread starts in the plane its shank's seam lies in.
fn seams_elsewhere(a: &GBrep, b: &GBrep, op: &[BoolOp]) -> Option<Vec<BooleanResult>> {
    if !crate::gxsect::refused_at_edge() || crate::budget::env_on!("BZK_NO_RESEAM") {
        return None;
    }
    let (ta, tb) = (crate::gseam::turned(a, 0.7, b), crate::gseam::turned(b, 1.1, a));
    if ta.is_none() && tb.is_none() {
        return None;
    }
    boolean_ops(ta.as_ref().unwrap_or(a), tb.as_ref().unwrap_or(b), op, 1e-3, true).ok()
}

/// Whether two edges of a solid lie in one place: parts of it touch there.
fn doubled_edges(g: &GBrep) -> bool {
    let mut m: Vec<(P3, usize)> = g.edges.iter().enumerate().filter_map(|(i, e)| e.curve.as_ref().map(|c| (c.at(0.5 * (e.t0 + e.t1)), i))).collect();
    m.sort_unstable_by(|x, y| x.0[0].total_cmp(&y.0[0]));
    let near = |p: P3, q: P3, tol: f64| dist(p, q) <= tol;
    (0..m.len()).any(|i| {
        m[i + 1..].iter().take_while(|y| y.0[0] - m[i].0[0] <= 1e-7).any(|y| {
            let (d, e) = (&g.edges[m[i].1], &g.edges[y.1]);
            let [p, q, r, s] = [d.v0, d.v1, e.v0, e.v1].map(|v| g.verts[v].p);
            near(m[i].0, y.0, 1e-7) && ((near(p, r, 1e-7) && near(q, s, 1e-7)) || (near(p, s, 1e-7) && near(q, r, 1e-7)))
        })
    })
}

pub(crate) const EMPTY: &str = "boolean: empty result";

/// A second opinion on a section that leaves nothing: points just under the faces of the one solid
/// lie in the other (cut), or none does either way (common).
fn truly_empty(a: &GBrep, b: &GBrep, op: &[BoolOp]) -> bool {
    let scale = boolean_scale(a, b);
    let within = |g: &GBrep, other: &GBrep| -> Option<bool> {
        let (of, to) = (crate::gxsect::RayClass::new(g, scale)?, crate::gxsect::RayClass::new(other, scale)?);
        let Ok(m) = crate::tess::tessellate(g, 2e-3 * scale, 0.5) else {
            // Too coarse a boundary may cross itself on its face: places on the edges, then, which are clear of the other solid.
            let (mut all, mut sure) = (None, 0);
            let curves: Vec<_> = g.edges.iter().filter_map(|e| e.curve.as_ref().map(|c| (c, e.t0, e.t1))).collect();
            for (c, t0, t1) in curves.iter().step_by(curves.len().div_ceil(48).max(1)) {
                let p = c.at(t0 + (t1 - t0) * 0.43);
                let Some(y) = to.inside(p) else { continue };
                let around = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].into_iter().flat_map(|d| [madd(p, d, 4e-4 * scale), madd(p, d, -4e-4 * scale)]);
                if around.into_iter().any(|q| to.inside(q) != Some(y)) {
                    continue;
                }
                if all.is_some_and(|z| z != y) {
                    return None;
                }
                all = Some(y);
                sure += 1;
            }
            return all.filter(|_| sure >= 3);
        };
        let n = m.idx.len() / 3;
        let (mut all, mut sure) = (None, 0);
        let step = n.div_ceil(24).max(1);
        // Thin parts have their inside closer to the surface; a few more places where many did not tell.
        let depths: &[f64] = if crate::budget::env_on!("BZK_NO_THIN_EMPTY") { &[4e-3] } else { &[4e-3, 4e-4, 4e-5] };
        for (t, k) in (0..n).step_by(step).flat_map(|t| depths.iter().map(move |&k| (t, k))) {
            let [p, q, r] = [0, 1, 2].map(|k| m.pos[m.idx[3 * t + k] as usize]);
            let u = cross(sub(q, p), sub(r, p));
            if len(u) < 1e-9 * scale * scale {
                continue;
            }
            let x = add(mul(add(add(p, q), r), 1.0 / 3.0), mul(u, -k * scale / len(u)));
            if of.inside(x) != Some(true) {
                continue;
            }
            let Some(y) = to.inside(x) else { continue };
            if all.is_some_and(|z| z != y) {
                if crate::budget::debug_on() {
                    eprintln!("empty? {x:?} ({k} deep) is {}", if y { "within" } else { "outside" });
                }
                return None;
            }
            all = Some(y);
            sure += 1;
        }
        if crate::budget::debug_on() {
            eprintln!("empty? {sure} points tell {all:?}");
        }
        all.filter(|_| sure >= 3)
    };
    match op {
        [BoolOp::Cut] => {
            within(a, b) == Some(true)
                && matches!((crate::gmass::volume(a), crate::gmass::volume(b)), (Some(x), Some(y)) if x <= y * (1.0 + 1e-6))
        }
        [BoolOp::Common] => within(a, b) == Some(false) && within(b, a) == Some(false),
        _ => false,
    }
}

fn boolean_attempts(a: &GBrep, b: &GBrep, op: &[BoolOp], jitter: bool, freeform_tried: &mut bool) -> R<Vec<BooleanResult>> {
    let _budget = crate::budget::guard();
    if let Some(results) = aligned::overlap(a, b, op) {
        return Ok(results);
    }
    if matches!(op, [BoolOp::Fuse]) {
        if let Some(result) = contact::separate_fuse(a, b) {
            return Ok(vec![result]);
        }
    }
    let with_contact_for = |free: bool, ms: u64| {
        let _part = free.then(|| crate::budget::part(ms));
        let t0 = std::time::Instant::now();
        EXACT_MODE.with(|m| m.set(true));
        let r = overlay::boolean(a, b, op, boolean_scale(a, b), free);
        EXACT_MODE.with(|m| m.set(false));
        if crate::budget::debug_on() || crate::budget::env_on!("BZK_TIME") {
            eprintln!("boolean overlay: {} in {:.2} ms", r.as_ref().err().map_or("done", |x| x), t0.elapsed().as_secs_f64() * 1e3);
        }
        r
    };
    let with_contact = |free: bool| with_contact_for(free, 4000);
    // Only that one knows of solids that touch themselves along an edge.
    if ONLY_CONTACT.with(|x| x.get()) || doubled_edges(a) || doubled_edges(b) {
        return with_contact(true);
    }
    // First the exact section (no mesh), where the faces meet along lines, circles and ellipses.
    if !crate::budget::env_on!("BZK_NOEXACT") {
        let t0 = std::time::Instant::now();
        EXACT_MODE.with(|m| m.set(true));
        let r = boolean_ops(a, b, op, 1e-3, true)
            .or_else(|e| contact::retry(a, b, op).ok_or(e))
            .or_else(|e| seams_elsewhere(a, b, op).ok_or(e));
        EXACT_MODE.with(|m| m.set(false));
        if crate::budget::env_on!("BZK_TIME") {
            eprintln!("bool exact: {} in {:.2} ms", if r.is_ok() { "done" } else { "failed" }, t0.elapsed().as_secs_f64() * 1e3);
        }
        // A cut that only just reaches another face leaves a boundary that touches itself: a
        // corner belongs there, which the other way makes.
        let scale = boolean_scale(a, b);
        let r = r.and_then(|g| {
            if !g.iter().any(|x| touches_itself(&x.0, scale)) || touches_itself(a, scale) || touches_itself(b, scale) {
                return Ok(g);
            }
            with_contact(true)
        });
        match r {
            Ok(g) => return Ok(g),
            Err(e) => {
                if crate::budget::debug_on() {
                    eprintln!("boolean exact: {e}");
                }
                if e == EMPTY && truly_empty(a, b, op) {
                    return Ok(vec![Default::default()]);
                }
                if crate::budget::env_on!("BZK_EXACT_ONLY") {
                    return Err(e);
                }
            }
        }
    }
    // Then with contact as the ordinary case.
    let first = with_contact(false);
    // Where freeform faces kept it from that: last of all, as it takes its time there.
    let at_pole = matches!(&first, Err(e) if e.contains("at a pole"));
    let free_left = matches!(&first, Err(e) if e.contains("not elementary"));
    let tried = std::cell::Cell::new(false);
    let or_contact = |e: String| {
        if !free_left || tried.get() {
            return Err(e);
        }
        with_contact(true).or_else(|x| if x == EMPTY && truly_empty(a, b, op) { Ok(vec![Default::default()]) } else { Err(e) })
    };
    match first {
        Ok(r) => return Ok(r),
        Err(e) if e == EMPTY && truly_empty(a, b, op) => return Ok(vec![Default::default()]),
        _ => {}
    }
    // On two sides of a plane: nothing in common.
    if op.iter().all(|o| *o != BoolOp::Fuse) && !crate::budget::env_on!("BZK_NO_SIDES") && contact::sides_of_a_plane(a, b, 1e-7 + 1e-9 * boolean_scale(a, b)) {
        return Ok(op.iter().map(|o| if *o == BoolOp::Cut { (a.clone(), (0..a.faces.len()).map(|f| (0, f)).collect()) } else { Default::default() }).collect());
    }
    // At the pole of a sphere's patch: the same on another axis.
    if at_pole {
        let (ta, tb) = (crate::gpole::elsewhere(a), crate::gpole::elsewhere(b));
        if ta.is_some() || tb.is_some() {
            if let Ok(r) = boolean_attempts(ta.as_ref().unwrap_or(a), tb.as_ref().unwrap_or(b), op, jitter, &mut true) {
                return Ok(r);
            }
        }
    }
    // Edges written more coarsely than contact can be told from crossing: made exact from their faces, and again.
    if TRUED.with(|x| x.get()) {
        if free_left && !crate::budget::env_on!("BZK_NO_TRUED_FREE") {
            if let Some(r) = freeform_attempt(a, b, op) {
                return Ok(r);
            }
            match with_contact_for(true, 1500) {
                Ok(r) => return Ok(r),
                Err(e) if e == EMPTY && truly_empty(a, b, op) => return Ok(vec![Default::default()]),
                _ => {}
            }
        }
        return Err("boolean: no exact section".into());
    }
    let (ta, tb) = (crate::gtrue::trued(a), crate::gtrue::trued(b));
    if ta.is_some() || tb.is_some() {
        TRUED.with(|x| x.set(true));
        let r = boolean_attempts(ta.as_ref().unwrap_or(a), tb.as_ref().unwrap_or(b), op, jitter, &mut true);
        TRUED.with(|x| x.set(false));
        if let Ok(r) = r {
            return Ok(r);
        }
    }
    if !*freeform_tried && free_first() {
        *freeform_tried = true;
        if let Some(r) = freeform_attempt(a, b, op) {
            return Ok(r);
        }
    }
    // With contact before any mesh, which takes far longer and fails where the solids only touch.
    if free_left && !crate::budget::env_on!("BZK_CONTACT_LAST") {
        match with_contact_for(true, 400) {
            Ok(r) => return Ok(r),
            Err(e) if e == EMPTY && truly_empty(a, b, op) => return Ok(vec![Default::default()]),
            Err(e) => tried.set(!e.contains("time budget")),
        }
    }
    let mut last = String::new();
    let mut jittered = !jitter;
    let mut rels = vec![1e-3, 2.5e-4, 6.25e-5];
    if let Some(r0) = std::env::var("BZK_REL0").ok().and_then(|x| x.parse::<f64>().ok()) {
        rels = vec![r0, r0 / 4.0, r0 / 16.0];
    }
    if let Some(n) = std::env::var("BZK_LEVELS").ok().and_then(|x| x.parse::<usize>().ok()) {
        rels.truncate(n.max(1));
    }
    if crate::budget::env_on!("BZK_LEVEL_LOG") {
        LEVEL_LOG.with(|l| l.set(true));
    }
    let mut i = 0;
    while i < rels.len() {
        crate::budget::check("boolean")?;
        if i == 1 && !*freeform_tried && free_early() {
            *freeform_tried = true;
            if let Some(r) = freeform_attempt(a, b, op) {
                return Ok(r);
            }
        }
        let rel = rels[i];
        i += 1;
        let t0 = std::time::Instant::now();
        SPOT.with(|c| c.set(None));
        let mut r = boolean_ops(a, b, op, rel, false);
        if crate::budget::env_on!("BZK_TIME") {
            match &r { Ok(_) => eprintln!("bool rel {rel}: done in {:.2} ms", t0.elapsed().as_secs_f64() * 1e3), Err(e) => eprintln!("bool rel {rel}: failed in {:.2} ms: {e}", t0.elapsed().as_secs_f64() * 1e3) }
        }
        // A failure for want of resolution at one place: the same level again with the meshes
        // refined there (16 times finer in deflection, as the finest level), a few places at most,
        // before the whole mesh goes finer.
        if local_refine() && i == 1 {
            let scale = boolean_scale(a, b);
            let d = rel * scale;
            // One try: where it works it works at once; repeated tries mostly cost time.
            if let (Err(e0), Some(p)) = (&r, SPOT.with(|c| c.take())) {
                let e0 = e0.clone();
                let spots = [crate::tess::Spot { c: p, r: 100.0 * d, h: 3.0 * d, d: d / 16.0 }];
                let t1 = std::time::Instant::now();
                let r2 = crate::tess::with_spots(&spots, || boolean_ops(a, b, op, rel, false));
                if crate::budget::env_on!("BZK_TIME") {
                    match &r2 { Ok(_) => eprintln!("bool rel {rel} with a spot: done in {:.2} ms", t1.elapsed().as_secs_f64() * 1e3), Err(e) => eprintln!("bool rel {rel} with a spot: failed in {:.2} ms: {e}", t1.elapsed().as_secs_f64() * 1e3) }
                }
                // A failure keeps the first error: the levels go on from it as before.
                r = if r2.is_ok() { r2 } else { Err(e0) };
            }
        }
        if LEVEL_LOG.with(|l| l.get()) {
            eprintln!("level {i} rel {rel}: {} in {:.2} ms", if r.is_ok() { "done" } else { "failed" }, t0.elapsed().as_secs_f64() * 1e3);
        }
        match r {
            Ok(g) => return Ok(g),
            Err(e) => {
                // A mesh vertex exactly on the other mesh (curves in a common plane, say) is a
                // matter of where the samples fall: once, another resolution that shares no
                // sample positions with the first.
                if e.contains("degenerate mesh contact") && !jittered {
                    jittered = true;
                    rels = vec![rel * 0.8173];
                    i = 0;
                    last = e;
                    continue;
                }
                // Not a question of resolution: refuse at once.
                if e.contains("degenerate mesh contact") || e.contains("not handled") || e.contains("no parameter curve") || e.contains("boundaries of a rebuilt face touch") {
                    return or_contact(e);
                }
                if crate::budget::debug_on() {
                    eprintln!("boolean at {rel}: {e}");
                }
                last = e;
            }
        }
    }
    or_contact(last)
}

/// The boolean of a and b for each of ops: the section and the face pieces once, then each
/// result's selection and assembly.
fn boolean_ops(a: &GBrep, b: &GBrep, ops: &[BoolOp], rel: f64, exact: bool) -> R<Vec<BooleanResult>> {
    // Mesh resolution relative to the parts' size.
    let scale = boolean_scale(a, b);
    if crate::budget::debug_on() {
        for (si, g) in [a, b].iter().enumerate() {
            let mut n = vec![0; g.edges.len()];
            for f in &g.faces {
                for &(e, _) in f.wires.iter().flatten() {
                    n[e] += 1;
                }
            }
            for (e, k) in n.iter().enumerate() {
                if *k != 2 && g.edges[e].curve.is_some() {
                    eprintln!("input {si}: edge {e} used {k} times, v {} {} t {} {} curve {:?}", g.edges[e].v0, g.edges[e].v1, g.edges[e].t0, g.edges[e].t1, g.edges[e].curve);
                    for (e2, ed) in g.edges.iter().enumerate() {
                        if e2 != e && (ed.v0 == g.edges[e].v0 || ed.v1 == g.edges[e].v0) {
                            let fs: Vec<usize> = (0..g.faces.len()).filter(|&f| g.faces[f].wires.iter().flatten().any(|x| x.0 == e2)).collect();
                            eprintln!("   edge {e2} at that vertex: v {} {} t {} {} faces {fs:?} curve {:?}", ed.v0, ed.v1, ed.t0, ed.t1, ed.curve);
                        }
                    }
                }
            }
        }
    }
    let defl = rel * scale;
    // Dense meshes only where the other solid is: faces away from it take no part in the
    // intersection (their mesh still closes the solid for the ray tests).
    // Every intersection point lies on a face of each solid, so a face needs the fine mesh only
    // where it meets the box of a face of the other solid (12 separate holes: 12 small regions,
    // not the box round all of them).
    let grown = |g: &GBrep| -> Option<Vec<(P3, P3)>> {
        let m = 0.02 * scale + 10.0 * defl;
        let mut v = Vec::with_capacity(g.faces.len());
        for fi in 0..g.faces.len() {
            let (l, h) = face_box(g, fi);
            if !l.iter().chain(h.iter()).all(|x| x.is_finite()) {
                return None;
            }
            v.push((l.map(|x| x - m), h.map(|x| x + m)));
        }
        Some(v)
    };
    let tm = crate::budget::env_on!("BZK_TIME");
    let t0 = std::time::Instant::now();
    let lap = |what: &str| if tm { eprintln!("bool rel {rel}: {what} at {:.2} ms", t0.elapsed().as_secs_f64() * 1e3) };
    // Result under construction.
    let mut out = GBrep::default();
    let vmap: [Vec<Option<usize>>; 2] = [vec![None; a.verts.len()], vec![None; b.verts.len()]];
    // Event vertices, keyed by loop point (by event, from the exact section).
    let mut evv: FxMap<usize, EvV> = FxMap::default();
    let tol = 1e-7_f64.max(1e-10 * scale);
    struct Arc {
        e: usize,
        fa: usize,
        fb: usize,
        pa: PCurve,
        pb: PCurve,
    }
    let mut arcs: Vec<Arc> = Vec::new();
    // Origins (solid, index) of result edges and faces, for diagnostics.
    let mut eorig: Vec<(usize, usize)> = Vec::new();
    let mut forig: Vec<(usize, usize)> = Vec::new();
    // The two solids' meshes: made by the mesh-based section, else only if a vertex needs a
    // point test.
    let mut msides: [Option<Side>; 2] = [None, None];
    let mut rays: [Option<Option<crate::gxsect::RayClass>>; 2] = [None, None];
    let xs = if exact { crate::gxsect::section(a, b, scale) } else { None };
    let touches = if xs.is_some() { crate::gxsect::take_touches() } else { Vec::new() };
    let copl = if xs.is_some() { crate::gxsect::take_copl() } else { None };
    if exact && xs.is_none() {
        return Err("boolean: no exact section".into());
    }
    // Boundaries that do not meet: the solids are apart or one holds the other.
    if let (Some((xevs, xarcs)), true) = (&xs, apart_on()) {
        if xevs.is_empty() && xarcs.is_empty() && touches.is_empty() && copl.is_none() {
            return apart(a, b, ops, scale);
        }
    }
    if let Some((xevs, xarcs)) = xs {
        lap("exact section");
        for (k, x) in xevs.iter().enumerate() {
            out.verts.push(GVert { p: x.p, tol });
            evv.insert(k, EvV { v: out.verts.len() - 1, p: x.p, side: x.side, edge: x.edge, t: x.t, face: x.face, uv: x.uv });
        }
        for x in &xarcs {
            let (v0, v1) = match x.ends {
                Some((k0, k1)) => (evv[&k0].v, evv[&k1].v),
                None => {
                    let p0 = match &x.samples { Some(xs) => xs[0].p, None => x.curve.at(x.t0) };
                    out.verts.push(GVert { p: p0, tol });
                    (out.verts.len() - 1, out.verts.len() - 1)
                }
            };
            if let Some(xs) = &x.samples {
                let xe = build_edge(&a.faces[x.fa].surf, &b.faces[x.fb].surf, xs.clone(), tol, scale)?;
                out.edges.push(GEdge { curve: Some(xe.curve), t0: 0.0, t1: xe.t1, v0, v1, tol: (1.5 * xe.dev).max(tol), pcs: Vec::new().into() });
                eorig.push((9, 0));
                arcs.push(Arc { e: out.edges.len() - 1, fa: x.fa, fb: x.fb, pa: xe.pa, pb: xe.pb });
                continue;
            }
            let (pa, da) = pcurve(&x.curve, x.t0, x.t1, &a.faces[x.fa].surf, tol, Some(x.hint.0));
            let (pb, db) = pcurve(&x.curve, x.t0, x.t1, &b.faces[x.fb].surf, tol, Some(x.hint.1));
            out.edges.push(GEdge { curve: Some(x.curve.clone()), t0: x.t0, t1: x.t1, v0, v1, tol: (1.5 * da.max(db)).max(tol), pcs: Vec::new().into() });
            eorig.push((9, 0));
            arcs.push(Arc { e: out.edges.len() - 1, fa: x.fa, fb: x.fb, pa, pb });
        }
    } else {
    // Extrusions of a closed spline (offsets of full circles or ellipses): the mesh path gave
    // wrong results on them (746); refused there until it handles them.
    let periodic_spline = |g: &GBrep| g.faces.iter().any(|f| matches!(&f.surf, Surface::Extrusion(c, _) if matches!(&**c, Curve::Nurbs(n) if n.periodic)));
    if periodic_spline(a) || periodic_spline(b) {
        return Err("boolean: an extrusion of a closed spline on the mesh path".into());
    }
    let (ra, rb) = (grown(b), grown(a));
    let sa = side(a, defl, 0.25, 50.0 * defl, ra.as_deref())?;
    lap("mesh a");
    let sb = side(b, defl, 0.25, 50.0 * defl, rb.as_deref())?;
    lap("mesh b");
    let xr = intersect_meshes(&sa, &sb);
    lap("mesh x mesh");
    let (pts, segs) = xr?;
    if pts.is_empty() {
        return Err("boolean: no intersection (containment and disjoint parts not handled yet)".into());
    }
    let evs: Vec<Ev> = pts.iter().map(|p| event(&sa, &sb, p.key)).collect::<R<_>>()?;
    // Walk the loops into runs between events.
    let mut seg_used = vec![false; segs.len()];
    let mut runs: Vec<Run> = Vec::new();
    let hints = |s: &Seg, pi: usize| -> (P2, P2) { (sa.uv_in(s.ta, pts[pi].p), sb.uv_in(s.tb, pts[pi].p)) };
    for s0 in 0..segs.len() {
        if seg_used[s0] {
            continue;
        }
        // Collect the loop as (point, segment to next point).
        let mut lp: Vec<(usize, usize)> = Vec::new();
        let (mut cur, mut sg) = (segs[s0].k[0], s0);
        loop {
            seg_used[sg] = true;
            lp.push((cur, sg));
            let nxt = if segs[sg].k[0] == cur { segs[sg].k[1] } else { segs[sg].k[0] };
            let ls = &pts[nxt].links;
            let nsg = if ls[0] == sg { ls[1] } else { ls[0] };
            cur = nxt;
            if nsg == s0 && cur == segs[s0].k[0] {
                break;
            }
            sg = nsg;
            if seg_used[sg] {
                return Err("boolean: loop walk revisits a segment".into());
            }
        }
        // Rotate so the loop starts at an event, if it has one.
        let first_ev = lp.iter().position(|&(p, _)| evs[p] != Ev::None);
        let n = lp.len();
        let start = first_ev.unwrap_or(0);
        let mut run: Option<Run> = None;
        for k in 0..=n {
            let (p, sgi) = lp[(start + k) % n];
            let at_end = k == n;
            if let Some(r) = run.as_mut() {
                // Close the current run at p (hints from the segment that led here).
                let prev_seg = lp[(start + k + n - 1) % n].1;
                let (ha, hb) = hints(&segs[prev_seg], p);
                r.pts.push((p, ha, hb));
                if evs[p] != Ev::None || at_end {
                    if at_end && first_ev.is_none() {
                        r.closed = true;
                    }
                    runs.push(run.take().unwrap());
                }
            }
            if at_end {
                break;
            }
            let s = &segs[sgi];
            let (fa, fb) = (sa.m.tri_face[s.ta as usize] as usize, sb.m.tri_face[s.tb as usize] as usize);
            match run.as_mut() {
                None => {
                    let (ha, hb) = hints(s, p);
                    run = Some(Run { fa, fb, pts: vec![(p, ha, hb)], closed: false });
                }
                Some(r) => {
                    if r.fa != fa || r.fb != fb {
                        return Err("boolean: loop changes faces without crossing an edge".into());
                    }
                }
            }
        }
    }

    for (pi, pt) in pts.iter().enumerate() {
        let (sd, e) = match evs[pi] {
            Ev::None => continue,
            Ev::EdgeA(e) => (0u8, e),
            Ev::EdgeB(e) => (1u8, e),
        };
        let (own, other, tri) = if sd == 0 { (&sa, &sb, pt.key.3) } else { (&sb, &sa, pt.key.3) };
        let ed = &own.b.edges[e];
        let c = ed.curve.as_ref().ok_or("boolean: crossing at a degenerate edge")?;
        let &(_, t0, t1) = own.m.seg_edge.get(&(pt.key.1, pt.key.2)).unwrap();
        let (p0, p1) = (own.m.pos[pt.key.1 as usize], own.m.pos[pt.key.2 as usize]);
        let s = dist(p0, pt.p) / dist(p0, p1).max(1e-300);
        let tg = t0 + (t1 - t0) * s;
        let face = other.m.tri_face[tri as usize] as usize;
        let uvg = other.uv_in(tri, pt.p);
        let osurf = &other.b.faces[face].surf;
        let near = |x: &(f64, P2, P3)| (x.0 - tg).abs() <= 2.0 * (t1 - t0).abs() + 1e-9;
        // Newton from the mesh estimate; where it fails or wanders off, the one sign change of
        // the distance within two mesh segments of the estimate.
        let (t, uv, p) = match curve_surface(c, osurf, tg, uvg, scale).filter(near) {
            Some(x) => x,
            None => {
                let w = 2.0 * (t1 - t0).abs();
                let (elo, ehi) = (ed.t0.min(ed.t1), ed.t0.max(ed.t1));
                curve_surface_bracket(c, osurf, (tg - w).max(elo), (tg + w).min(ehi), uvg, scale).ok_or_else(|| {
                    if crate::budget::debug_on() {
                        eprintln!("xconv side {} edge {} curve {:?} t {}..{} tg {} seg {} face {} surf {:?} uvg {:?} p {:?}", sd, e, std::mem::discriminant(c), ed.t0, ed.t1, tg, (t1 - t0).abs(), face, std::mem::discriminant(osurf), uvg, pt.p);
                    }
                    note_spot(pt.p);
                    "boolean: edge-face crossing does not converge"
                })?
            }
        };
        // The crossing must lie on the edge itself, not on its curve beyond a vertex (the mesh
        // then put it on the wrong side of that vertex).
        let (lo, hi) = (ed.t0.min(ed.t1), ed.t0.max(ed.t1));
        if t < lo - 1e-9 * (hi - lo) || t > hi + 1e-9 * (hi - lo) {
            note_spot(pt.p);
            return Err("boolean: an edge-face crossing lies beyond the edge's end (crossing near a vertex)".into());
        }
        if (t - tg).abs() > 2.0 * (t1 - t0).abs() + 1e-9 {
            note_spot(pt.p);
            return Err("boolean: edge-face crossing moved away from its mesh estimate".into());
        }
        if crate::budget::debug_on() {
            eprintln!("event side {sd} edge {e} face {face}: mesh {:?} exact {:?} moved {:e} t {tg} -> {t} (segment {t0} {t1})", pt.p, p, dist(pt.p, p));
        }
        // The meshes lie within their deflection of the surfaces: a crossing several deflections
        // from the meshes' says the meshes do not show the geometry there.
        if crate::budget::env_on!("BZK_DEBUG_EVFAR") {
            eprintln!("evfar {:.3}", dist(pt.p, p) / defl);
        }
        if ev_far_on() && dist(pt.p, p) > 2.0 * defl {
            note_spot(pt.p);
            return Err("boolean: edge-face crossing far from its mesh estimate".into());
        }
        out.verts.push(GVert { p, tol });
        evv.insert(pi, EvV { v: out.verts.len() - 1, p, side: sd, edge: e, t, face, uv });
    }

    // Exact intersection edges.
    let mut doms: [FxMap<usize, Domain>; 2] = [FxMap::default(), FxMap::default()];
    for r in &runs {
        let (fa, fb) = (&a.faces[r.fa], &b.faces[r.fb]);
        let m = r.pts.len();
        // End samples: events are fixed points; a closed loop starts at its first sample.
        let endpoint = |k: usize| -> R<XS> {
            let (pi, ha, hb) = r.pts[k];
            Ok(match evv.get(&pi) {
                Some(ev) => {
                    // uv on the edge's own face from its parameter curve.
                    let (ua, ub) = if ev.side == 0 { (pc_uv(a, ev.edge, r.fa, ev.t, ha)?, near_uv(&fb.surf, ev.uv, hb)) } else { (near_uv(&fa.surf, ev.uv, ha), pc_uv(b, ev.edge, r.fb, ev.t, hb)?) };
                    XS { p: ev.p, ua, ub, d: [0.0; 3] }
                }
                None => {
                    let dir = unit(sub(pts[r.pts[k + 1].0].p, pts[pi].p));
                    let (ua, ub, p) = surf_surf(&fa.surf, &fb.surf, ha, hb, pts[pi].p, dir, scale).ok_or("boolean: intersection point does not converge")?;
                    XS { p, ua, ub, d: [0.0; 3] }
                }
            })
        };
        let mut start = endpoint(0)?;
        let end = if r.closed { None } else { Some(endpoint(m - 1)?) };
        // Starting direction: toward the first mesh point well away from the start.
        // A run shorter than a few deflections says nothing about direction beyond its end
        // events, which are exact: aim at the end.
        let poly_len: f64 = r.pts.windows(2).map(|w| dist(pts[w[0].0].p, pts[w[1].0].p)).sum();
        let short_end = match &end {
            Some(e) if poly_len < 4.0 * defl && dist(e.p, start.p) > 1e3 * tol => Some(e.p),
            _ => None,
        };
        let far = short_end.unwrap_or_else(|| r.pts.iter().skip(1).map(|x| pts[x.0].p).find(|q| dist(*q, start.p) > 10.0 * defl).unwrap_or(pts[r.pts[1].0].p));
        let t0 = xtangent(&fa.surf, &fb.surf, start.ua, start.ub).ok_or("boolean: surfaces tangent at an intersection point")?;
        start.d = if dot(t0, sub(far, start.p)) < 0.0 { mul(t0, -1.0) } else { t0 };
        // The exact tangent should point along the mesh's curve. Where the surfaces meet at a
        // shallow angle, or the run turns near its start, the mesh's direction there is poor: an
        // open run then tries both ways and keeps the trace that reaches its end and stays near
        // every mesh point of the run. A closed run that disagrees is refused.
        // The mesh's curve lies up to about defl / sin(angle) beside the exact one: its direction is
        // read from a point far enough away for that to matter little.
        let sn0 = len(cross(unit(fa.surf.normal(start.ua[0], start.ua[1])), unit(fb.surf.normal(start.ub[0], start.ub[1]))));
        let reach = if shallow_on() { (2.0 * defl).max((4.0 * defl / sn0.max(1e-3)).min(0.25 * poly_len)) } else { 2.0 * defl };
        let near_pt = short_end.unwrap_or_else(|| r.pts.iter().skip(1).map(|x| pts[x.0].p).find(|q| dist(*q, start.p) > reach).unwrap_or(far));
        let agree = dot(start.d, unit(sub(near_pt, start.p)));
        let poly: f64 = r.pts.windows(2).map(|w| dist(pts[w[0].0].p, pts[w[1].0].p)).sum();
        let hmax = (0.02 * scale).min(0.25 * poly).max(10.0 * tol);
        let dbg_run = |e: &str| {
            if crate::budget::debug_on() {
                eprintln!("run {} {} ({e}) mesh points:", r.fa, r.fb);
                for &(pi, ha, hb) in &r.pts {
                    eprintln!("   {:?} ha {ha:?} hb {hb:?}", pts[pi].p);
                }
            }
        };
        let ys = if agree >= 0.7 {
            match march(&fa.surf, &fb.surf, start, end, hmax, 3.0 * poly + 20.0 * defl, scale) {
                Ok(y) => y,
                Err(e) => {
                    dbg_run(&e);
                    return Err(e);
                }
            }
        } else {
            let sn = len(cross(unit(fa.surf.normal(start.ua[0], start.ua[1])), unit(fb.surf.normal(start.ub[0], start.ub[1]))));
            if crate::budget::debug_on() {
                let ev = evv.get(&r.pts[0].0).map(|e| (e.side, e.edge, e.face));
                eprintln!("branch: run {} {} start {:?} event {ev:?} tangent {:?} to mesh {:?} dot {agree:.3}; |na x nb| {sn:.3e}; run {} pts, poly {poly:.3e}, defl {defl:e}", r.fa, r.fb, start.p, start.d, unit(sub(near_pt, start.p)), r.pts.len());
            }
            // Near tangency (the surfaces' normals within ~9 degrees) the mesh cannot say where
            // the curve runs: refused.
            let sn_min = if branch_low_on() { 0.03 } else { 0.15 };
            if end.is_none() || sn < sn_min || crate::budget::env_on!("BZK_NOBRANCH2") {
                note_spot(start.p);
                return Err("boolean: an intersection starts at a branch point".into());
            }
            // Accepted only if exactly one way fits: its length within a factor 1.5 of the
            // mesh's, and every mesh point near it (the mesh's error grows as the surfaces' angle
            // shrinks; never more than a fifth of the run).
            let near = (4.0 * defl / sn).min(0.2 * poly).max(2.0 * defl);
            let mut fits = Vec::new();
            for d in [start.d, mul(start.d, -1.0)] {
                let st = XS { d, ..start };
                let my = march(&fa.surf, &fb.surf, st, end, hmax, 3.0 * poly + 20.0 * defl, scale);
                if crate::budget::debug_on() {
                    match &my {
                        Ok(y) => eprintln!("branch try: len {:.3e} poly {poly:.3e} far {:.3e} near {near:.3e}", y.windows(2).map(|w| dist(w[0].p, w[1].p)).sum::<f64>(), r.pts.iter().map(|x| dist_polyline(pts[x.0].p, y)).fold(0.0, f64::max)),
                        Err(e) => eprintln!("branch try: {e}"),
                    }
                }
                if let Ok(y) = my {
                    let l: f64 = y.windows(2).map(|w| dist(w[0].p, w[1].p)).sum();
                    // Below sin 0.15 (opt-in) the trace must follow the mesh closely: length
                    // within 5 %, every mesh point within half the distance.
                    let low = sn < 0.15;
                    let len_ok = if low { (l - poly).abs() < 0.05 * poly + 4.0 * defl } else { l < 1.5 * poly + 4.0 * defl && l > poly / 1.5 - 4.0 * defl };
                    let nr = if low { 0.5 * near } else { near };
                    if len_ok && r.pts.iter().all(|x| dist_polyline(pts[x.0].p, &y) < nr) {
                        fits.push(y);
                    }
                }
            }
            // Both ways fit when both traces are the same curve (a tangent that barely leans
            // either way): then either will do.
            if fits.len() == 2 && fits[0].iter().all(|x| dist_polyline(x.p, &fits[1]) < 2.0 * defl) && fits[1].iter().all(|x| dist_polyline(x.p, &fits[0]) < 2.0 * defl) {
                fits.pop();
            }
            if fits.len() != 1 {
                note_spot(start.p);
                return Err("boolean: an intersection starts at a branch point".into());
            }
            fits.pop().unwrap()
        };
        if crate::budget::env_on!("BZK_DEBUG3") {
            eprintln!("run faces {} {} closed {}: {} mesh points, {} traced", r.fa, r.fb, r.closed, m, ys.len());
        }
        doms[0].entry(r.fa).or_insert_with(|| domain(a, r.fa, defl));
        doms[1].entry(r.fb).or_insert_with(|| domain(b, r.fb, defl));
        let (da, db) = (&doms[0][&r.fa], &doms[1][&r.fb]);
        if !da.holds(&ys, true, 5.0 * defl) || !db.holds(&ys, false, 5.0 * defl) {
            if crate::budget::debug_on() {
                for (dm, first, f) in [(da, true, r.fa), (db, false, r.fb)] {
                    for y in &ys {
                        if !dm.holds(std::slice::from_ref(y), first, 5.0 * defl) {
                            let dmin = dm.pts.iter().flat_map(|w| w.iter()).map(|q| dist(*q, y.p)).fold(f64::INFINITY, f64::min);
                            eprintln!("leaves face {f} (side {}) at {:?} uv {:?}; nearest boundary sample {dmin:e}; defl {defl:e}", if first { 0 } else { 1 }, y.p, if first { y.ua } else { y.ub });
                            eprintln!("  run start {:?} end {:?} traced {} first {:?} last {:?}", ys[0].p, ys[ys.len() - 1].p, ys.len(), ys.get(1).map(|x| x.p), ys.get(ys.len().saturating_sub(2)).map(|x| x.p));
                            eprintln!("  mesh pts {:?}", r.pts.iter().map(|x| pts[x.0].p).collect::<Vec<_>>());
                            break;
                        }
                    }
                }
            }
            return Err("boolean: an intersection leaves its face (mesh and exact topology differ)".into());
        }
        check_corners(a, r.fa, &fb.surf, db, false, &ys, defl, scale)?;
        check_corners(b, r.fb, &fa.surf, da, true, &ys, defl, scale)?;
        let xe = build_edge(&fa.surf, &fb.surf, ys, tol, scale)?;
        let (v0, v1) = if r.closed {
            out.verts.push(GVert { p: xe.curve.at(0.0), tol });
            (out.verts.len() - 1, out.verts.len() - 1)
        } else {
            (evv[&r.pts[0].0].v, evv[&r.pts[m - 1].0].v)
        };
        out.edges.push(GEdge { curve: Some(xe.curve), t0: 0.0, t1: xe.t1, v0, v1, tol: (1.5 * xe.dev).max(tol), pcs: Vec::new().into() });
        eorig.push((9, 0));
        arcs.push(Arc { e: out.edges.len() - 1, fa: r.fa, fb: r.fb, pa: xe.pa, pb: xe.pb });
    }

    msides = [Some(sa), Some(sb)];
    }
    lap("events and traces");
    let (out0, eorig0, arcs0) = (out, eorig, arcs);
    let vmap0 = vmap;
    let mut results: Vec<BooleanResult> = Vec::with_capacity(ops.len());
    for &op in ops {
    forig.clear();
    // Input vertices made in the result, per operation (each result has its own vertices).
    let mut vmap = vmap0.clone();
    let mut out = out0.clone();
    let mut eorig = eorig0.clone();
    let arcs = &arcs0;
    // Edge pieces and their state against the other solid.
    let keep_out = [op != BoolOp::Common, op == BoolOp::Fuse];
    let solids = [a, b];
    // Per solid, per edge: (t, vertex, state before, state after) sorted by t.
    let mut cuts: [Vec<Vec<(f64, usize, St, St)>>; 2] = [vec![Vec::new(); a.edges.len()], vec![Vec::new(); b.edges.len()]];
    for ev in evv.values() {
        if ev.side >= 2 {
            // A crossing of two section curves (on no edge), or of two boundaries in a contact
            // plane (made with the contact pieces).
            continue;
        }
        let s = ev.side as usize;
        if copl.as_ref().is_some_and(|cp| cp.contact[s][ev.edge]) {
            // An edge in contact comes in pieces, cut at its crossings already.
            continue;
        }
        let own = solids[s];
        let other = solids[1 - s];
        let (_, d) = own.edges[ev.edge].curve.as_ref().unwrap().d1(ev.t);
        let n = out_normal(&other.faces[ev.face], ev.uv);
        let x = dot(unit(d), n);
        if x.abs() < 1e-9 {
            return Err("boolean: edge tangent to a face".into());
        }
        let (bf, af) = if x > 0.0 { (St::In, St::Out) } else { (St::Out, St::In) };
        cuts[s][ev.edge].push((ev.t, ev.v, bf, af));
    }
    let mut vst: [Vec<St>; 2] = [vec![St::Unknown; a.verts.len()], vec![St::Unknown; b.verts.len()]];
    // Edges on the other solid's face in a contact plane, and their ends: on its boundary.
    let mut one: [Vec<bool>; 2] = [vec![false; a.edges.len()], vec![false; b.edges.len()]];
    if let Some(cp) = &copl {
        for s in 0..2 {
            for e in 0..solids[s].edges.len() {
                if !cp.contact[s][e] {
                    continue;
                }
                one[s][e] = true;
                let ed = &solids[s].edges[e];
                let pc = &cp.pieces[s][e];
                if pc[0].inface.is_some() || pc[0].along.is_some() {
                    vst[s][ed.v0] = St::On;
                }
                if pc[pc.len() - 1].inface.is_some() || pc[pc.len() - 1].along.is_some() {
                    vst[s][ed.v1] = St::On;
                }
            }
        }
        // Vertices at contact points: on the other solid's boundary.
        for x in &cp.cv {
            for s in 0..2 {
                if let Some(v) = x.v[s] {
                    vst[s][v] = St::On;
                }
            }
        }
    }
    for s in 0..2 {
        for (e, c) in cuts[s].iter_mut().enumerate() {
            if c.is_empty() {
                continue;
            }
            c.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
            for w in c.windows(2) {
                if w[0].3 != w[1].2 {
                    if crate::budget::debug_on() {
                        eprintln!("crossings of side {s} edge {e}: {:?}", evv.values().filter(|x| x.side as usize == s && x.edge == e).map(|x| (x.t, x.face, x.p)).collect::<Vec<_>>());
                    }
                    return Err("boolean: edge crossings do not alternate".into());
                }
            }
            let ed = &solids[s].edges[e];
            let (first, last) = (c[0].2, c.last().unwrap().3);
            for (v, st) in [(ed.v0, first), (ed.v1, last)] {
                if vst[s][v] == St::On {
                    continue;
                }
                if vst[s][v] != St::Unknown && vst[s][v] != st {
                    return Err("boolean: vertex state conflicts".into());
                }
                vst[s][v] = st;
            }
        }
        // Edges without crossings carry their vertices' state; components without any crossing
        // are classified by a ray against the other mesh.
        loop {
            let mut changed = true;
            while changed {
                changed = false;
                for (e, ed) in solids[s].edges.iter().enumerate() {
                    if !cuts[s][e].is_empty() {
                        continue;
                    }
                    let (x, y) = (vst[s][ed.v0], vst[s][ed.v1]);
                    if one[s][e] || x == St::On || y == St::On {
                        continue;
                    }
                    if x != St::Unknown && y != St::Unknown && x != y {
                        return Err("boolean: an uncut edge has ends on both sides".into());
                    }
                    if x == St::Unknown && y != St::Unknown {
                        vst[s][ed.v0] = y;
                        changed = true;
                    } else if y == St::Unknown && x != St::Unknown {
                        vst[s][ed.v1] = x;
                        changed = true;
                    }
                }
            }
            match vst[s].iter().position(|&x| x == St::Unknown) {
                None => break,
                Some(v) => {
                    let used = solids[s].edges.iter().any(|e| e.v0 == v || e.v1 == v);
                    // Exactly by rays where the other solid allows it, else on its mesh (made
                    // once, on demand).
                    if used && rays[1 - s].is_none() {
                        rays[1 - s] = Some(crate::gxsect::RayClass::new(solids[1 - s], scale));
                    }
                    if let Some(inside) = rays[1 - s].as_ref().and_then(|r| r.as_ref()).and_then(|r| r.inside(solids[s].verts[v].p)) {
                        vst[s][v] = if inside { St::In } else { St::Out };
                        continue;
                    }
                    if used && msides[1 - s].is_none() {
                        msides[1 - s] = Some(side(solids[1 - s], defl, 0.25, 50.0 * defl, None)?);
                    }
                    vst[s][v] = if !used { St::Out } else if inside_mesh(msides[1 - s].as_ref().unwrap(), solids[s].verts[v].p)? { St::In } else { St::Out };
                }
            }
        }
    }
    // Uncut edges with an end on the other solid's boundary (not themselves on it): the state
    // of the other end, else of the edge's middle.
    let mut est: [Vec<St>; 2] = [vec![St::Unknown; a.edges.len()], vec![St::Unknown; b.edges.len()]];
    if copl.is_some() {
        for s in 0..2 {
            for (e, ed) in solids[s].edges.iter().enumerate() {
                if one[s][e] || !cuts[s][e].is_empty() {
                    continue;
                }
                let (x, y) = (vst[s][ed.v0], vst[s][ed.v1]);
                if x != St::On && y != St::On {
                    continue;
                }
                est[s][e] = if x != St::On { x } else if y != St::On { y } else {
                    let c = ed.curve.as_ref().ok_or("boolean: a degenerate edge in contact")?;
                    let p = c.at(0.5 * (ed.t0 + ed.t1));
                    if rays[1 - s].is_none() {
                        rays[1 - s] = Some(crate::gxsect::RayClass::new(solids[1 - s], scale));
                    }
                    match rays[1 - s].as_ref().and_then(|r| r.as_ref()).and_then(|r| r.inside(p)) {
                        Some(true) => St::In,
                        Some(false) => St::Out,
                        None => return Err("boolean: an edge next to a contact not classified".into()),
                    }
                };
                if est[s][e] == St::Unknown {
                    return Err("boolean: an edge next to a contact not classified".into());
                }
            }
        }
    }
    // Result edges for kept pieces: per solid, per edge, the pieces (t0, t1, result edge).
    let mut pieces: [Vec<Vec<(f64, f64, Option<usize>)>>; 2] = [vec![Vec::new(); a.edges.len()], vec![Vec::new(); b.edges.len()]];
    // Contact pieces: vertices at the crossings (the section's event there, if a curve ends
    // there), and the state of each piece outside the other solid's faces.
    let mut xv: Vec<usize> = Vec::new();
    let mut cpst: [Vec<Vec<St>>; 2] = [Vec::new(), Vec::new()];
    if let Some(cp) = &copl {
        // A contact point is one vertex of the result: the section's event there, else the
        // input vertex of a (or of b) there, else a new one.
        for x in &cp.cv {
            let v = match (x.ev, x.v) {
                (Some(k), _) => evv[&k].v,
                (None, [Some(va), _]) => *vmap[0][va].get_or_insert_with(|| {
                    out.verts.push(a.verts[va].clone());
                    out.verts.len() - 1
                }),
                (None, [None, Some(vb)]) => *vmap[1][vb].get_or_insert_with(|| {
                    out.verts.push(b.verts[vb].clone());
                    out.verts.len() - 1
                }),
                (None, [None, None]) => {
                    out.verts.push(GVert { p: x.p, tol });
                    out.verts.len() - 1
                }
            };
            for s in 0..2 {
                if let Some(w) = x.v[s] {
                    if vmap[s][w].is_some_and(|y| y != v) {
                        return Err("boolean: a contact point made twice".into());
                    }
                    vmap[s][w] = Some(v);
                }
            }
            xv.push(v);
            // The plane a curve ends on can lie off the vertex: an edge leaving the plane there
            // crosses the curve up to off / sin(angle) from it. The vertex covers that.
            if contact_tol_on() {
                for s in 0..2 {
                    let Some(w) = x.v[s] else { continue };
                    for &(so, eo, _) in x.on.iter().filter(|o| o.0 == s) {
                        for &k in &cp.edge_pl[so][eo] {
                            let (po, n) = cp.planes[k];
                            let off = dot(sub(solids[s].verts[w].p, po), n).abs();
                            if off <= 0.5 * tol {
                                continue;
                            }
                            let mut sn = 1.0f64;
                            for ed in solids[s].edges.iter().filter(|e| e.v0 == w || e.v1 == w) {
                                let Some(c) = &ed.curve else { continue };
                                let x = dot(unit(c.d1(if ed.v0 == w { ed.t0 } else { ed.t1 }).1), n).abs();
                                if x > 1e-3 {
                                    sn = sn.min(x);
                                }
                            }
                            out.verts[v].tol = out.verts[v].tol.max(1.5 * off / sn.max(0.05));
                        }
                    }
                }
            }
        }
        for s in 0..2 {
            cpst[s] = vec![Vec::new(); solids[s].edges.len()];
            for e in 0..solids[s].edges.len() {
                if !cp.contact[s][e] {
                    continue;
                }
                let c = solids[s].edges[e].curve.as_ref().ok_or("boolean: a degenerate edge in contact")?;
                for pc in &cp.pieces[s][e] {
                    let st = if pc.inface.is_some() || pc.along.is_some() {
                        St::On
                    } else {
                        if rays[1 - s].is_none() {
                            rays[1 - s] = Some(crate::gxsect::RayClass::new(solids[1 - s], scale));
                        }
                        // Any inner point decides; the next one where rays do not.
                        let rc = rays[1 - s].as_ref().and_then(|r| r.as_ref());
                        match rc.and_then(|r| [0.5, 0.37, 0.71, 0.19, 0.86].iter().find_map(|w| r.inside(c.at(pc.t0 + w * (pc.t1 - pc.t0))))) {
                            Some(true) => St::In,
                            Some(false) => St::Out,
                            None => {
                                if crate::budget::debug_on() {
                                    let kinds: Vec<_> = solids[1 - s].faces.iter().filter(|f| !matches!(f.surf, Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Sphere(..))).map(|f| std::mem::discriminant(&f.surf)).collect();
                                    eprintln!("unclassified piece: solid {s} edge {e} [{} {}] {:?} .. {:?} ends {:?} {:?} rays {} other faces {} non-quadric {}", pc.t0, pc.t1, c.at(pc.t0), c.at(pc.t1), pc.x0, pc.x1, rays[1 - s].as_ref().is_some_and(|r| r.is_some()), solids[1 - s].faces.len(), kinds.len());
                                }
                                return Err("boolean: a piece in a contact plane not classified".into());
                            }
                        }
                    };
                    cpst[s][e].push(st);
                }
            }
        }
    }
    for s in 0..2 {
        let want = if keep_out[s] { St::Out } else { St::In };
        for (e, ed) in solids[s].edges.iter().enumerate() {
            if one[s][e] {
                // Every piece made, each face of either solid deciding whether it uses it.
                let cp = copl.as_ref().unwrap();
                for pc in &cp.pieces[s][e] {
                    // Along a piece of a: that piece's edge.
                    if let (1, Some((ea, ja))) = (s, pc.along) {
                        let id = pieces[0][ea][ja].2.ok_or("boolean: a piece along another without its edge")?;
                        pieces[s][e].push((pc.t0, pc.t1, Some(id)));
                        continue;
                    }
                    let mut map_v = |x: Option<usize>, own: usize| -> usize {
                        match x {
                            Some(i) => xv[i],
                            None => *vmap[s][own].get_or_insert_with(|| {
                                out.verts.push(solids[s].verts[own].clone());
                                out.verts.len() - 1
                            }),
                        }
                    };
                    let (rv0, rv1) = (map_v(pc.x0, ed.v0), map_v(pc.x1, ed.v1));
                    // The two solids' planes agree within the contact tolerance only: the edge
                    // carries what it lies off the other solid's face or edge.
                    let mut etol = ed.tol;
                    if let (Some(c), true) = (ed.curve.as_ref(), contact_tol_on()) {
                        let ps = [0.0, 0.5, 1.0].map(|x| c.at(pc.t0 + x * (pc.t1 - pc.t0)));
                        let off = match (pc.inface, pc.along) {
                            (Some(g), _) => ps.iter().map(|p| match &solids[1 - s].faces[g].surf { Surface::Plane(ax) => dot(sub(*p, ax.o), ax.z).abs(), _ => 0.0 }).fold(0.0, f64::max),
                            (None, Some((eo, _))) => solids[1 - s].edges[eo].curve.as_ref().map_or(0.0, |co| {
                                let (x, y) = (solids[1 - s].edges[eo].t0, solids[1 - s].edges[eo].t1);
                                ps.iter().map(|p| dist(co.at(crate::gxsect::param_near(co, *p, x, y)), *p)).fold(0.0, f64::max)
                            }),
                            _ => 0.0,
                        };
                        // Beside noise only.
                        if off > 0.5 * tol {
                            etol = etol.max(1.5 * off);
                            for v in [rv0, rv1] {
                                out.verts[v].tol = out.verts[v].tol.max(etol);
                            }
                        }
                    }
                    out.edges.push(GEdge { curve: ed.curve.clone(), t0: pc.t0, t1: pc.t1, v0: rv0, v1: rv1, tol: etol, pcs: Vec::new().into() });
                    eorig.push((s, e));
                    pieces[s][e].push((pc.t0, pc.t1, Some(out.edges.len() - 1)));
                }
                continue;
            }
            let c = &cuts[s][e];
            let mut bounds: Vec<(f64, Option<usize>, St)> = Vec::new();
            // (start parameter, start vertex or None for the edge's own, state of the piece)
            bounds.push((ed.t0, None, if !c.is_empty() { c[0].2 } else if est[s][e] != St::Unknown { est[s][e] } else { vst[s][ed.v0] }));
            for x in c {
                bounds.push((x.0, Some(x.1), x.3));
            }
            for k in 0..bounds.len() {
                let (t0, v0, st) = bounds[k];
                let (t1, v1) = if k + 1 < bounds.len() { (bounds[k + 1].0, bounds[k + 1].1) } else { (ed.t1, None) };
                let mut map_v = |v: Option<usize>, own: usize| -> usize {
                    match v {
                        Some(x) => x,
                        None => *vmap[s][own].get_or_insert_with(|| {
                            out.verts.push(solids[s].verts[own].clone());
                            out.verts.len() - 1
                        }),
                    }
                };
                let id = if st == want {
                    let (rv0, rv1) = (map_v(v0, ed.v0), map_v(v1, ed.v1));
                    out.edges.push(GEdge { curve: ed.curve.clone(), t0, t1, v0: rv0, v1: rv1, tol: ed.tol, pcs: Vec::new().into() });
                    eorig.push((s, e));
                    Some(out.edges.len() - 1)
                } else {
                    None
                };
                pieces[s][e].push((t0, t1, id));
            }
        }
    }

    lap("edge pieces");
    // A new vertex is where its edges meet: its tolerance covers how far their ends lie from it
    // (an event merged from two crossings, or a curve whose end was solved to a looser
    // accuracy). Bounded by a millionth of the size: a larger gap is not one vertex.
    let mut is_ev = vec![false; out.verts.len()];
    for x in evv.values() {
        is_ev[x.v] = true;
    }
    for e in 0..out.edges.len() {
        let Some(c) = out.edges[e].curve.as_ref() else { continue };
        let (t0, t1, v0, v1) = (out.edges[e].t0, out.edges[e].t1, out.edges[e].v0, out.edges[e].v1);
        for (t, v) in [(t0, v0), (t1, v1)] {
            if !is_ev[v] {
                continue;
            }
            let g = dist(c.at(t), out.verts[v].p);
            if g > out.verts[v].tol && g < 1e-6 * scale {
                out.verts[v].tol = 1.01 * g;
            }
        }
    }
    // Faces: kept pieces of the old wires plus the new edges, chained in parameter space.
    let dummy = PCurve::Line { o: [0.0, 0.0], d: [0.0, 0.0] };
    let g_of = |s: usize| solids[s];
    // Faces of each edge (with the direction they use it), for edges in contact.
    let mut incid: [Vec<Vec<(usize, bool)>>; 2] = [Vec::new(), Vec::new()];
    if copl.is_some() {
        for s in 0..2 {
            incid[s] = vec![Vec::new(); solids[s].edges.len()];
            for (f, fc) in solids[s].faces.iter().enumerate() {
                for &(e, fw) in fc.wires.iter().flatten() {
                    incid[s][e].push((f, fw));
                }
            }
        }
    }
    for s in 0..2 {
        let g = solids[s];
        let other = solids[1 - s];
        let flip = s == 1 && op == BoolOp::Cut;
        for (fi, f) in g.faces.iter().enumerate() {
            let plane = if let Surface::Plane(ax) = &f.surf { Some(*ax) } else { None };
            // A face no intersection curve touches, all of whose edges are kept whole, is the
            // input face unchanged: its wires carry over edge for edge (no chaining, and no
            // boundary checks: the input face passed them).
            let in_contact = copl.as_ref().is_some_and(|cp| f.wires.iter().flatten().any(|&(e, _)| one[s][e]) || cp.pieces[1 - s].iter().flatten().any(|pc| pc.inface == Some(fi)));
            if !in_contact
                && !arcs.iter().any(|x| if s == 0 { x.fa == fi } else { x.fb == fi })
                && f.wires.iter().flatten().all(|&(e, _)| matches!(pieces[s][e].as_slice(), [(_, _, Some(_))]))
            {
                let nf = out.faces.len();
                let mut ws: Vec<Vec<(usize, bool)>> = Vec::new();
                for w in &f.wires {
                    let mut wv = Vec::new();
                    for &(e, fw) in w {
                        let id = pieces[s][e][0].2.unwrap();
                        wv.push((id, fw));
                        if plane.is_none() && !out.edges[id].pcs.iter().any(|x| x.0 == nf) {
                            let (_, p1, p2) = g.edges[e].pcs.iter().find(|x| x.0 == fi).ok_or("boolean: edge without parameter curve on its face")?.clone();
                            out.edges[id].pcs.push((nf, p1, p2));
                        }
                    }
                    ws.push(wv);
                }
                out.faces.push(GFace { surf: f.surf.clone(), rev: f.rev ^ flip, wires: ws.into(), tol: f.tol, tag: f.tag });
                if crate::budget::debug2_on() {
                    eprintln!("solid {s} face {fi} -> result face {nf} (unchanged)");
                }
                forig.push((s, fi));
                continue;
            }
            let mut uses: Vec<Use> = Vec::new();
            for w in &f.wires {
                for &(e, fw) in w {
                    let ed = &g.edges[e];
                    let (p1, p2) = match plane {
                        Some(_) => (dummy.clone(), None),
                        None => {
                            let (_, p1, p2) = ed.pcs.iter().find(|x| x.0 == fi).ok_or("boolean: edge without parameter curve on its face")?.clone();
                            (p1, p2)
                        }
                    };
                    let pcu = if !fw && p2.is_some() { p2.clone().unwrap() } else { p1.clone() };
                    // An edge in a contact plane: each piece used where this face is kept on
                    // its side of it (on the other solid's face: by the side the face leaves
                    // the plane to, or alike or opposite when in the plane itself).
                    let mut skip: Vec<bool> = Vec::new();
                    if one[s][e] {
                        let cp = copl.as_ref().unwrap();
                        let c = ed.curve.as_ref().ok_or("boolean: a degenerate edge in contact")?;
                        for (j, pc) in cp.pieces[s][e].iter().enumerate() {
                            let loc = match pc.inface {
                                None if pc.along.is_some() => {
                                    // Along an edge of the other solid: by its wedge there.
                                    let (eo, _) = pc.along.unwrap();
                                    let (p, d) = c.d1(0.5 * (pc.t0 + pc.t1));
                                    let (w, nf) = into_face(g_of(s), fi, p, unit(d), fw);
                                    let co = other.edges[eo].curve.as_ref().ok_or("boolean: a degenerate edge in contact")?;
                                    let (_, dob) = co.d1(crate::gxsect::param_near(co, p, other.edges[eo].t0, other.edges[eo].t1));
                                    let ns = |o: usize, e: usize| -> Vec<P3> { cp.edge_pl[o][e].iter().map(|&k| cp.planes[k].1).collect() };
                                    let (w, nf) = bent(g_of(s), fi, p, w, nf, &ns(s, e));
                                    wedge_loc(other, &incid[1 - s][eo], p, unit(dob), w, nf, &ns(1 - s, eo))?
                                }
                                None => if cpst[s][e][j] == St::In { Loc::In } else { Loc::Out },
                                Some(g) => {
                                    let (p, d) = c.d1(0.5 * (pc.t0 + pc.t1));
                                    let fo = &other.faces[g];
                                    let ng = out_normal(fo, fo.surf.invert(p, None));
                                    if cp.face_pl[s][fi].is_some() {
                                        let nf = out_normal(f, f.surf.invert(p, None));
                                        if dot(nf, ng) > 0.0 { Loc::Same } else { Loc::Opp }
                                    } else {
                                        let (w, _) = into_face(g_of(s), fi, p, unit(d), fw);
                                        let mut x = dot(w, ng);
                                        if x.abs() < 1e-6 {
                                            // Tangent there (a blend): the section found the face
                                            // on one side of the plane, which its boundary's
                                            // farthest point tells.
                                            x = farthest_off(solids[s], fi, p, ng);
                                            if x.abs() < 1e-5 * scale {
                                                return Err("boolean: a face tangent to a contact plane".into());
                                            }
                                        }
                                        if x < 0.0 { Loc::In } else { Loc::Out }
                                    }
                                }
                            };
                            skip.push(!keeps(s, op, loc));
                        }
                    }
                    for (j, &(t0, t1, id)) in pieces[s][e].iter().enumerate() {
                        let Some(id) = id else { continue };
                        if skip.get(j).copied().unwrap_or(false) {
                            continue;
                        }
                        let re = &out.edges[id];
                        // b's piece along a's: a's edge, in a's direction.
                        if s == 1 && one[s][e] && copl.as_ref().unwrap().pieces[s][e][j].along.is_some() {
                            let c = re.curve.as_ref().ok_or("boolean: degenerate edge on a plane")?;
                            let cb = ed.curve.as_ref().ok_or("boolean: degenerate edge on a plane")?;
                            let tm = 0.5 * (re.t0 + re.t1);
                            let (pm, da) = c.d1(tm);
                            let (_, db) = cb.d1(crate::gxsect::param_near(cb, pm, t0, t1));
                            let fw2 = if dot(da, db) > 0.0 { fw } else { !fw };
                            let (pc, a0, a1) = match plane {
                                Some(ax) => (dummy.clone(), local2(&ax, c.at(re.t0)), local2(&ax, c.at(re.t1))),
                                None if p2.is_some() => return Err("boolean: an edge along another on a curved face".into()),
                                None => {
                                    // On a curved face: a's edge there, beside b's own parameters.
                                    let hint = pcu.at(if dot(da, db) > 0.0 { t0 } else { t1 });
                                    let start = f.surf.invert(c.at(re.t0), Some(hint));
                                    let (pc, dev) = pcurve(c, re.t0, re.t1, &f.surf, 1e-9 * scale, Some(start));
                                    let near = (0..=4).all(|i| {
                                        let t = re.t0 + (re.t1 - re.t0) * i as f64 / 4.0;
                                        let q = pcu.at(crate::gxsect::param_near(cb, c.at(t), t0, t1));
                                        let q = f.surf.at(q[0], q[1]);
                                        let w = pc.at(t);
                                        dist(f.surf.at(w[0], w[1]), q) < 1e-6 * scale + ed.tol + re.tol
                                    });
                                    if !near || !(dev < 1e-6 * scale + ed.tol) {
                                        return Err("boolean: an edge along another on a curved face".into());
                                    }
                                    let (x, y) = (pc.at(re.t0), pc.at(re.t1));
                                    (pc, x, y)
                                }
                            };
                            let (v0, v1, uv0, uv1) = if fw2 { (re.v0, re.v1, a0, a1) } else { (re.v1, re.v0, a1, a0) };
                            uses.push(Use { e: id, fw: fw2, pc, pc2: None, v0, v1, uv0, uv1 });
                            continue;
                        }
                        let (a0, a1) = match plane {
                            Some(ax) => {
                                let c = re.curve.as_ref().ok_or("boolean: degenerate edge on a plane")?;
                                (local2(&ax, c.at(t0)), local2(&ax, c.at(t1)))
                            }
                            None => (pcu.at(t0), pcu.at(t1)),
                        };
                        let (v0, v1, uv0, uv1) = if fw { (re.v0, re.v1, a0, a1) } else { (re.v1, re.v0, a1, a0) };
                        uses.push(Use { e: id, fw, pc: p1.clone(), pc2: p2.clone(), v0, v1, uv0, uv1 });
                    }
                }
            }
            for arc in arcs.iter().filter(|x| if s == 0 { x.fa == fi } else { x.fb == fi }) {
                let re = &out.edges[arc.e];
                let pc = if plane.is_some() { dummy.clone() } else if s == 0 { arc.pa.clone() } else { arc.pb.clone() };
                let (fo, uo) = if s == 0 { (&other.faces[arc.fb], arc.pb.clone()) } else { (&other.faces[arc.fa], arc.pa.clone()) };
                let tm = 0.5 * (re.t0 + re.t1);
                let (_, d) = re.curve.as_ref().unwrap().d1(tm);
                let uvm = if s == 0 { arc.pa.at(tm) } else { arc.pb.at(tm) };
                let ns = unit(f.surf.normal(uvm[0], uvm[1]));
                let no = out_normal(fo, uo.at(tm));
                let dd = if keep_out[s] { cross(no, ns) } else { cross(ns, no) };
                let x = dot(dd, unit(d));
                if x.abs() < 1e-6 * len(dd).max(1e-300) {
                    return Err("boolean: faces tangent at an intersection edge".into());
                }
                let fw = x > 0.0;
                let (a0, a1) = match plane {
                    Some(ax) => {
                        let c = re.curve.as_ref().unwrap();
                        (local2(&ax, c.at(re.t0)), local2(&ax, c.at(re.t1)))
                    }
                    None => (pc.at(re.t0), pc.at(re.t1)),
                };
                let (v0, v1, uv0, uv1) = if fw { (re.v0, re.v1, a0, a1) } else { (re.v1, re.v0, a1, a0) };
                uses.push(Use { e: arc.e, fw, pc, pc2: None, v0, v1, uv0, uv1 });
            }
            // Edges of the other solid on this face in a contact plane: used where this face is
            // kept on one side of them only, that side on the left.
            if let (Some(cp), Some(k)) = (copl.as_ref(), copl.as_ref().and_then(|cp| cp.face_pl[s][fi])) {
                let o = 1 - s;
                for e2 in 0..other.edges.len() {
                    if !cp.contact[o][e2] {
                        continue;
                    }
                    for (j, pc) in cp.pieces[o][e2].iter().enumerate() {
                        if pc.inface != Some(fi) {
                            continue;
                        }
                        let Some(ax) = plane else { return Err("boolean: a contact face that is not a plane".into()) };
                        let c = other.edges[e2].curve.as_ref().ok_or("boolean: a degenerate edge in contact")?;
                        let (p, d) = c.d1(0.5 * (pc.t0 + pc.t1));
                        let t = unit(d);
                        let nf = out_normal(f, f.surf.invert(p, None));
                        let lv = unit(cross(unit(f.surf.normal(0.0, 0.0)), t));
                        let kl = keeps(s, op, wedge_loc(other, &incid[o][e2], p, t, lv, nf, &[cp.planes[k].1])?);
                        let kr = keeps(s, op, wedge_loc(other, &incid[o][e2], p, t, mul(lv, -1.0), nf, &[cp.planes[k].1])?);
                        if kl == kr {
                            continue;
                        }
                        let id = pieces[o][e2][j].2.ok_or("boolean: an edge in contact without a result edge")?;
                        let re = &out.edges[id];
                        let (a0, a1) = (local2(&ax, c.at(re.t0)), local2(&ax, c.at(re.t1)));
                        let fw = kl;
                        let (v0, v1, uv0, uv1) = if fw { (re.v0, re.v1, a0, a1) } else { (re.v1, re.v0, a1, a0) };
                        uses.push(Use { e: id, fw, pc: dummy.clone(), pc2: None, v0, v1, uv0, uv1 });
                    }
                }
            }
            if uses.is_empty() {
                continue;
            }
            for nf in faces_from_uses(&mut out, &f.surf, f.rev ^ flip, f.tol, &uses, scale)? {
                out.faces[nf].tag = f.tag;
                if crate::budget::debug2_on() {
                    eprintln!("solid {s} face {fi} -> result face {nf}");
                }
                forig.push((s, fi));
            }
        }
    }

    if let Ok(q) = std::env::var("BZK_DEBUG_NEAR") {
        let q: Vec<f64> = q.split(',').map(|x| x.parse().unwrap()).collect();
        let c = [q[0], q[1], q[2]];
        for (e, ed) in out.edges.iter().enumerate() {
            if dist(out.verts[ed.v0].p, c) < q[3] || dist(out.verts[ed.v1].p, c) < q[3] {
                let fs: Vec<(usize, (usize, usize))> = out.faces.iter().enumerate().filter(|f| f.1.wires.iter().flatten().any(|x| x.0 == e)).map(|f| (f.0, forig[f.0])).collect();
                let tg = ed.curve.as_ref().map(|c| (unit(c.d1(ed.t0).1), unit(c.d1(ed.t1).1)));
                eprintln!("near edge {e}: v {} {} arc {:?} orig {:?} faces {fs:?} tangents {tg:?}", ed.v0, ed.v1, arcs.iter().find(|x| x.e == e).map(|x| (x.fa, x.fb)), eorig[e]);
            }
        }
    }
    if crate::budget::debug_on() {
        let mut uses_of: Vec<Vec<usize>> = vec![Vec::new(); out.edges.len()];
        for (fi, f) in out.faces.iter().enumerate() {
            for &(e, _) in f.wires.iter().flatten() {
                uses_of[e].push(fi);
            }
        }
        for (e, u) in uses_of.iter().enumerate() {
            if u.len() != if out.edges[e].curve.is_none() { 1 } else { 2 } {
                let ed = &out.edges[e];
                let arc = arcs.iter().find(|x| x.e == e);
                eprintln!("edge {e} used by {u:?}: v {} {} t {} {} arc {:?} p0 {:?} p1 {:?}", ed.v0, ed.v1, ed.t0, ed.t1, arc.map(|x| (x.fa, x.fb)), out.verts[ed.v0].p, out.verts[ed.v1].p);
                for (fi, f) in out.faces.iter().enumerate().filter(|x| u.contains(&x.0)) {
                    eprintln!("  face {fi} from {:?} wires {:?}", forig[fi], f.wires);
                }
                let (so, eo) = eorig[e];
                if so < 2 {
                    let g = solids[so];
                    for (fi, f) in g.faces.iter().enumerate() {
                        if f.wires.iter().flatten().any(|x| x.0 == eo) {
                            let outs: Vec<usize> = (0..forig.len()).filter(|&k| forig[k] == (so, fi)).collect();
                            let na = arcs.iter().filter(|x| if so == 0 { x.fa == fi } else { x.fb == fi }).count();
                            eprintln!("  original edge {eo} of solid {so} in face {fi} ({:?}): result faces {outs:?}, {na} arcs, cuts {:?}", std::mem::discriminant(&f.surf), cuts[so][eo]);
                        }
                    }
                }
            }
        }
    }
    lap("faces");
    // Edges in contact that no face uses (both sides kept or both dropped): left out.
    if copl.is_some() {
        let mut used = vec![false; out.edges.len()];
        for f in &out.faces {
            for &(e, _) in f.wires.iter().flatten() {
                used[e] = true;
            }
        }
        if used.iter().any(|x| !x) {
            let mut map = vec![usize::MAX; out.edges.len()];
            let mut edges = Vec::new();
            let mut eo = Vec::new();
            for (e, ed) in out.edges.iter().enumerate() {
                if used[e] {
                    map[e] = edges.len();
                    edges.push(ed.clone());
                    eo.push(eorig.get(e).copied().unwrap_or((9, 0)));
                }
            }
            for f in &mut out.faces {
                for w in &mut f.wires {
                    for x in w.iter_mut() {
                        x.0 = map[x.0];
                    }
                }
            }
            out.edges = edges;
            eorig = eo;
        }
        if out.faces.is_empty() {
            return Err(EMPTY.into());
        }
    }
    // Faces that touched along a line (no curve between them): a result keeping both there
    // would be two parts joined along that line.
    if !touches.is_empty() {
        if forig.len() != out.faces.len() {
            return Err("boolean: face origins lost".into());
        }
        for &(fa, fb, p) in &touches {
            let kept = |s: usize, f: usize| -> Option<bool> {
                let mut any = false;
                for fi in 0..out.faces.len() {
                    if forig[fi] == (s, f) {
                        match crate::gxsect::face_holds(&out, fi, p, scale) {
                            Some(true) => any = true,
                            Some(false) => {}
                            None => return None,
                        }
                    }
                }
                Some(any)
            };
            match (kept(0, fa), kept(1, fb)) {
                (Some(false), _) | (_, Some(false)) => {}
                _ => return Err("boolean: faces touching along a line both kept".into()),
            }
        }
    }
    if cusp_check() {
        let all = crate::budget::env_on!("BZK_CUSP_ALL");
        let is_new: Vec<bool> = (0..out.edges.len()).map(|e| all || eorig.get(e).map_or(false, |x| x.0 == 9)).collect();
        cusps(&out, &is_new)?;
    }
    FREE_PTS.with(|f| *f.borrow_mut() = evv.values().filter(|x| x.side == 2).map(|x| x.p).collect());
    let asm = assemble(&mut out, defl);
    FREE_PTS.with(|f| f.borrow_mut().clear());
    asm?;
    lap("assemble");
    out.fix_tolerances();
    // Self-check: no face from A crosses one from B (a missed or misplaced section curve).
    // A crossing on a coarse mesh is looked at again on finer ones; one that stays is refused.
    if self_check_on() && (!exact || !self_check_mesh_only()) && forig.len() == out.faces.len() {
        let mut d = 2e-3 * scale;
        let mut crossed = true;
        for _ in 0..3 {
            if !crate::gcheck::operand_faces_cross(&out, &forig, d).map_err(|e| format!("boolean: self-check: {e}"))? {
                crossed = false;
                break;
            }
            d *= 0.25;
        }
        if crossed {
            return Err("boolean: result faces cross each other (self-check)".into());
        }
        lap("self-check");
    }
    if forig.len() != out.faces.len() {
        return Err("boolean: missing face origin".into());
    }
    results.push((out, std::mem::take(&mut forig)));
    }
    Ok(results)
}

fn self_check_mesh_only() -> bool {
    std::env::var("BZK_SELF_CHECK").map_or(false, |v| v == "mesh")
}

fn self_check_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_SELF_CHECK").is_some())
}

pub(crate) fn local2(ax: &Ax, p: P3) -> P2 {
    let q = ax.local(p);
    [q[0], q[1]]
}

pub(crate) fn d2(a: P2, b: P2) -> f64 {
    (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)
}

fn point_in_poly(poly: &[P2], p: P2) -> bool {
    let mut inside = false;
    let n = poly.len();
    let mut j = n - 1;
    for i in 0..n {
        let (a, b) = (poly[i], poly[j]);
        if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0] {
            inside = !inside;
        }
        j = i;
    }
    inside
}

/// uv of an edge's parameter curve on a face at t (the seam's curve nearer the hint).
fn pc_uv(g: &GBrep, e: usize, f: usize, t: f64, hint: P2) -> R<P2> {
    if let Surface::Plane(ax) = &g.faces[f].surf {
        return Ok(local2(ax, g.edges[e].curve.as_ref().ok_or("boolean: degenerate edge on a plane")?.at(t)));
    }
    let (_, p1, p2) = g.edges[e].pcs.iter().find(|x| x.0 == f).ok_or("boolean: edge has no parameter curve on the face")?;
    let a = p1.at(t);
    Ok(match p2 {
        Some(p2) => {
            let b = p2.at(t);
            if d2(b, hint) < d2(a, hint) { b } else { a }
        }
        None => a,
    })
}

/// Periodic parameters moved by whole periods toward the hint.
fn near_uv(s: &Surface, uv: P2, hint: P2) -> P2 {
    let mut r = uv;
    if let Some(p) = s.uperiod() {
        r[0] += p * ((hint[0] - r[0]) / p).round();
    }
    if let Some(p) = s.vperiod() {
        r[1] += p * ((hint[1] - r[1]) / p).round();
    }
    r
}

// ------------------------------------------------------------------ shared assembly

/// One use of a result edge in a face being built: the edge, its direction, its parameter
/// curves on the face (dummies on planes), its vertices and parameters in use order.
#[derive(Clone)]
pub(crate) struct Use {
    pub e: usize,
    pub fw: bool,
    pub pc: PCurve,
    pub pc2: Option<PCurve>,
    pub v0: usize,
    pub v1: usize,
    pub uv0: P2,
    pub uv1: P2,
}

/// uv of a use at fraction s of the way along it.
fn use_at(out: &GBrep, us: &Use, plane: Option<Ax>, s: f64) -> P2 {
    let re = &out.edges[us.e];
    let t = if us.fw { re.t0 + (re.t1 - re.t0) * s } else { re.t1 - (re.t1 - re.t0) * s };
    match plane {
        Some(ax) => local2(&ax, re.curve.as_ref().unwrap().at(t)),
        None => {
            let pc = if !us.fw && us.pc2.is_some() { us.pc2.as_ref().unwrap() } else { &us.pc };
            pc.at(t)
        }
    }
}

/// The parameter curve of a use without its loops, and the tolerance the edge then needs. None: it
/// has none. An error where they are larger than a few times the edge's tolerance.
fn unlooped(out: &GBrep, u: &Use, surf: &Surface) -> R<Option<(PCurve, f64)>> {
    const N: usize = 128;
    let e = &out.edges[u.e];
    let mut p: Vec<P2> = (0..=N).map(|k| use_at(out, u, None, k as f64 / N as f64)).collect();
    // A loop turns back somewhere.
    if !p.windows(3).any(|x| (x[1][0] - x[0][0]) * (x[2][0] - x[1][0]) + (x[1][1] - x[0][1]) * (x[2][1] - x[1][1]) < 0.0) {
        return Ok(None);
    }
    let widest = |p: &[P2]| {
        let segs: Vec<(P2, P2)> = p.windows(2).map(|x| (x[0], x[1])).collect();
        seg_crossings(&segs, false).into_iter().map(|x| (x.1.min(x.2), x.1.max(x.2))).max_by_key(|x| x.1 - x.0)
    };
    let mut cut = false;
    while let Some((lo, hi)) = widest(&p) {
        // Straight from the start of the first segment to the end of the second.
        let (a, b) = (p[lo], p[hi + 1]);
        if a == b || hi + 1 - lo > N / 2 {
            return Err("boolean: an imprecise edge loops on its face".into());
        }
        for k in lo + 1..=hi {
            let f = (k - lo) as f64 / (hi + 1 - lo) as f64;
            p[k] = [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f];
        }
        cut = true;
    }
    if !cut {
        return Ok(None);
    }
    if !u.fw {
        p.reverse();
    }
    // Pieces with the slopes of their neighbours, flat enough to stay between the samples.
    let slope = |k: usize| -> P2 {
        if k == 0 || k == N {
            let (a, b) = if k == 0 { (0, 1) } else { (N - 1, N) };
            return [p[b][0] - p[a][0], p[b][1] - p[a][1]];
        }
        std::array::from_fn(|d| {
            let (x, y) = (p[k][d] - p[k - 1][d], p[k + 1][d] - p[k][d]);
            if x * y <= 0.0 { 0.0 } else { 2.0 * x * y / (x + y) }
        })
    };
    let mut poles = vec![p[0]];
    for k in 0..N {
        let (a, b) = (slope(k), slope(k + 1));
        poles.push([p[k][0] + a[0] / 3.0, p[k][1] + a[1] / 3.0]);
        poles.push([p[k + 1][0] - b[0] / 3.0, p[k + 1][1] - b[1] / 3.0]);
        poles.push(p[k + 1]);
    }
    let pc = PCurve::Spline { knots: (0..=N).map(|k| e.t0 + (e.t1 - e.t0) * k as f64 / N as f64).collect(), poles: poles.into() };
    let c = e.curve.as_ref().ok_or("boolean: a degenerate edge loops on its face")?;
    let off = (0..=4 * N).map(|k| e.t0 + (e.t1 - e.t0) * k as f64 / (4 * N) as f64).map(|t| { let q = pc.at(t); dist(surf.at(q[0], q[1]), c.at(t)) }).fold(0.0, f64::max);
    if crate::budget::debug_on() {
        eprintln!("edge {} (tol {:.1e}): loops cut out, off by {off:.1e}", u.e, e.tol);
    }
    if off > 8.0 * e.tol {
        return Err("boolean: an imprecise edge loops on its face".into());
    }
    Ok(Some((pc, 1.5 * off)))
}

/// Tolerance of a vertex in which two boundaries of a face touch.
const PINCH_TOL: f64 = 3e-7;

/// Chains the uses of one face into closed wires (each next use starts at the vertex the last
/// one ended at, nearest in uv; where several start at the same place, the one turning most to
/// the right, so regions that touch at a vertex stay separate faces), then makes one face per
/// outer wire (counter-clockwise in uv) with the holes inside it. Returns the new faces.
pub(crate) fn faces_from_uses(out: &mut GBrep, surf: &Surface, rev: bool, ftol: f64, uses: &[Use], scale: f64) -> R<Vec<usize>> {
    faces_from_uses_of(out, surf, rev, ftol, uses, scale, &|_| false)
}

/// The same where some boundaries are ones the face came with, told by their edges in the result: such
/// a one may be thinner than its edges are known to or cross itself, and is no worse for this.
pub(crate) fn faces_from_uses_of(out: &mut GBrep, surf: &Surface, rev: bool, ftol: f64, uses: &[Use], scale: f64, came: &dyn Fn(&[usize]) -> bool) -> R<Vec<usize>> {
    let plane = if let Surface::Plane(ax) = surf { Some(*ax) } else { None };
    let mut uses_own: Vec<Use> = uses.to_vec();
    let uses: &mut Vec<Use> = &mut uses_own;
    let mut done = vec![false; uses.len()];
    let mut wires: Vec<Vec<usize>> = Vec::new();
    for s0 in 0..uses.len() {
        if done[s0] {
            continue;
        }
        let mut w = vec![s0];
        done[s0] = true;
        let mut cur = s0;
        loop {
            let (v, uv) = (uses[cur].v1, uses[cur].uv1);
            let mut cands: Vec<(f64, usize)> = Vec::new();
            for j in 0..uses.len() {
                if uses[j].v0 != v || (done[j] && j != s0) {
                    continue;
                }
                cands.push((d2(uses[j].uv0, uv), j));
            }
            if cands.is_empty() {
                if crate::budget::debug_on() {
                    eprintln!("open boundary on {surf:?}: from vertex {v}");
                    for (j, us) in uses.iter().enumerate() {
                        let re = &out.edges[us.e];
                        eprintln!("  use {j} done {} edge {} v {}->{} {:?} -> {:?} {:?}", done[j], us.e, us.v0, us.v1, out.verts[us.v0].p, out.verts[us.v1].p, re.curve.as_ref().map(std::mem::discriminant));
                    }
                }
                return Err("boolean: a face boundary does not close".into());
            }
            if cands.iter().any(|c| c.0.is_nan()) {
                return Err("boolean: an edge without a place on its face".into());
            }
            cands.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut j = cands[0].1;
            // On a plane every edge end at the vertex is at the same place, within its tolerance
            // (elsewhere the vertex can have several places, a period apart: the same place but
            // for rounding, more of it where surfaces touch).
            let same = if plane.is_some() && plane_near_on() { (4.0 * out.verts[v].tol).powi(2) } else { 1e-14 };
            let near: Vec<usize> = cands.iter().filter(|c| c.0 <= (4.0 * cands[0].0 + 1e-24).max(same)).map(|c| c.1).collect();
            if near.len() > 1 {
                // Clockwise angle from the way back along the current use to each candidate.
                let back = {
                    let q = use_at(out, &uses[cur], plane, 0.999);
                    [q[0] - uv[0], q[1] - uv[1]]
                };
                let mut best = (f64::INFINITY, j);
                for &k in &near {
                    let q = use_at(out, &uses[k], plane, 0.001);
                    let d = [q[0] - uses[k].uv0[0], q[1] - uses[k].uv0[1]];
                    let cw = (-(back[0] * d[1] - back[1] * d[0])).atan2(back[0] * d[0] + back[1] * d[1]);
                    // Back along the same edge's other copy (the face touched there by others): last.
                    let twin = uses[k].v1 == uses[cur].v0 && d2(use_at(out, &uses[k], plane, 0.5), use_at(out, &uses[cur], plane, 0.5)) < 1e-14;
                    let cw = if twin { std::f64::consts::TAU } else if cw <= 0.0 { cw + std::f64::consts::TAU } else { cw };
                    if cw < best.0 {
                        best = (cw, k);
                    }
                }
                j = best.1;
            }
            if j == s0 {
                break;
            }
            if done[j] {
                return Err("boolean: a face boundary does not close".into());
            }
            // The next use's curves in another period of the surface (an edge's stored curve
            // and a new one placed apart): moved by whole periods to start where this one ends.
            // (Not a seam's use: its two curves are a period apart by design.)
            if period_chain_on() && plane.is_none() && uses[j].pc2.is_none() {
                let mut sh = [0.0f64; 2];
                for (d, per) in [(0usize, surf.uperiod()), (1, surf.vperiod())] {
                    if let Some(per) = per {
                        let diff = uv[d] - uses[j].uv0[d];
                        let k = (diff / per).round();
                        if k != 0.0 && (diff - k * per).abs() < 1e-6 * per {
                            sh[d] = k * per;
                        }
                    }
                }
                if sh != [0.0, 0.0] {
                    let u = &mut uses[j];
                    u.pc = u.pc.shifted(sh[0], sh[1]);
                    u.pc2 = u.pc2.as_ref().map(|p| p.shifted(sh[0], sh[1]));
                    u.uv0 = [u.uv0[0] + sh[0], u.uv0[1] + sh[1]];
                    u.uv1 = [u.uv1[0] + sh[0], u.uv1[1] + sh[1]];
                }
            }
            done[j] = true;
            w.push(j);
            cur = j;
        }
        wires.push(w);
    }
    // A hole that touches the boundary round it in a vertex came out as one wire with it: a wire
    // of its own. The vertex has to cover the place where the two run off each other.
    let mut k = 0;
    while k < wires.len() && !crate::budget::env_on!("BZK_NO_PINCH") {
        let w = &wires[k];
        let n = w.len();
        let pinch = (0..n).flat_map(|i| (i + 1..n).map(move |j| (i, j))).find(|&(i, j)| {
            let (a, b) = (&uses[w[i]], &uses[w[j]]);
            a.v0 == b.v0 && d2(a.uv0, b.uv0) <= if plane.is_some() { (4.0 * out.verts[a.v0].tol).powi(2) } else { 1e-12 }
        });
        if let Some((i, j)) = pinch {
            let v = &mut out.verts[uses[w[i]].v0];
            v.tol = v.tol.max(PINCH_TOL);
            let one = w[i..j].to_vec();
            let rest: Vec<usize> = w[j..].iter().chain(&w[..i]).copied().collect();
            wires[k] = one;
            wires.push(rest);
        } else {
            k += 1;
        }
    }
    // Outer wires (counter-clockwise in uv) and holes.
    let area_of = |w: &Vec<usize>| -> (f64, Vec<P2>) {
        let mut poly: Vec<P2> = Vec::new();
        for &u in w {
            for k in 0..16 {
                poly.push(use_at(out, &uses[u], plane, k as f64 / 16.0));
            }
        }
        let mut ar = 0.0;
        for k in 0..poly.len() {
            let (p, q) = (poly[k], poly[(k + 1) % poly.len()]);
            ar += p[0] * q[1] - q[0] * p[1];
        }
        (0.5 * ar, poly)
    };
    let info: Vec<(f64, Vec<P2>)> = wires.iter().map(area_of).collect();
    if crate::budget::debug2_on() {
        eprintln!("face {:?}: {} wires", surf, wires.len());
        for (wi, w) in wires.iter().enumerate() {
            eprintln!("  wire {wi} area {:.6e}", info[wi].0);
            for &u in w {
                let us = &uses[u];
                eprintln!("    e{} fw {} v {}->{} uv {:?} -> {:?}", us.e, us.fw, us.v0, us.v1, us.uv0, us.uv1);
            }
        }
    }
    // Where one use ends and the next starts, both must reach their vertex in the face's
    // parameters: a larger gap leaves a spur that can cross the boundary.
    for w in &wires {
        for i in 0..w.len() {
            let (u, v) = (&uses[w[i]], &uses[w[(i + 1) % w.len()]]);
            let (p, q) = (use_at(out, u, plane, 1.0), use_at(out, v, plane, 0.0));
            let d = match plane { Some(_) => ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2)).sqrt(), None => dist(surf.at(p[0], p[1]), surf.at(q[0], q[1])) };
            let t = out.verts[u.v1].tol.max(out.edges[u.e].tol).max(out.edges[v.e].tol);
            if d > 2.0 * t + 1e-9 * scale {
                if crate::budget::debug_on() {
                    let end3 = |us: &Use, s: f64| { let re = &out.edges[us.e]; let t = if us.fw { re.t0 + (re.t1 - re.t0) * s } else { re.t1 - (re.t1 - re.t0) * s }; re.curve.as_ref().map(|c| c.at(t)) };
                    let vp = out.verts[u.v1].p;
                    eprintln!("misses vertex: surf {:?} e{}->e{} v{} d {d:e} tol {t:e} 3d gaps {:?} {:?}", std::mem::discriminant(surf), u.e, v.e, u.v1, end3(u, 1.0).map(|x| dist(x, vp)), end3(v, 0.0).map(|x| dist(x, vp)));
                }
                return Err("boolean: a face boundary misses a vertex".into());
            }
        }
    }
    // On a periodic surface the steps between uses may jump by a period (same 3D point). A wire
    // whose jumps do not cancel runs round the surface (a loop round a cylinder or a torus's
    // tube): it bounds no face alone, and a band between two such loops needs a seam edge.
    // Refused (BRepCheck finds such a wire not closed).
    if plane.is_none() && wrap_check() {
        for w in &wires {
            let mut net = [0.0f64; 2];
            let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
            for i in 0..w.len() {
                let (u, v) = (&uses[w[i]], &uses[w[(i + 1) % w.len()]]);
                let (p, q) = (use_at(out, u, plane, 1.0), use_at(out, v, plane, 0.0));
                for k in 0..2 {
                    net[k] += q[k] - p[k];
                    lo[k] = lo[k].min(p[k]).min(q[k]);
                    hi[k] = hi[k].max(p[k]).max(q[k]);
                }
            }
            // A period jump is as large as the wire's extent in that direction (it spans the
            // period); gaps within tolerance are tiny against both.
            if (0..2).any(|k| net[k].abs() > 0.5 * (hi[k] - lo[k]) && net[k].abs() > 1e-6) {
                if crate::budget::debug_on() {
                    eprintln!("wrapping wire: surf {:?} net uv jump {net:?} over {lo:?}..{hi:?}", std::mem::discriminant(surf));
                }
                return Err("boolean: a face boundary runs round a periodic surface".into());
            }
        }
    }
    // One circle in two parts is neither thin nor crosses itself.
    let round = |out: &GBrep, w: &Vec<usize>| match w.iter().map(|&u| &out.edges[uses[u].e]).collect::<Vec<_>>()[..] {
        [GEdge { curve: Some(Curve::Circle { ax: a, r }), t0, t1, .. }, GEdge { curve: Some(Curve::Circle { ax: b, r: q }), t0: s0, t1: s1, .. }] => {
            a.o == b.o && r == q && len(cross(a.z, b.z)) < 1e-12 && (t1 - t0 + s1 - s0 - std::f64::consts::TAU).abs() < 1e-9
        }
        _ => false,
    };
    let came: Vec<bool> = wires.iter().map(|w| came(&w.iter().map(|&u| uses[u].e).collect::<Vec<_>>())).collect();
    let rounds: Vec<bool> = wires.iter().zip(&came).map(|(w, came)| *came || plane.is_some() && round(out, w)).collect();
    // A boundary of two edges with the same ends no farther apart than a few times their
    // tolerance: a sliver within the input's accuracy, whose edges may cross each other.
    for (w, round) in wires.iter().zip(&rounds) {
        if w.len() != 2 || *round {
            continue;
        }
        let (ea, eb) = (&out.edges[uses[w[0]].e], &out.edges[uses[w[1]].e]);
        let (Some(ca), Some(cb)) = (&ea.curve, &eb.curve) else { continue };
        let pb: Vec<P3> = (0..=64).map(|k| cb.at(eb.t0 + (eb.t1 - eb.t0) * k as f64 / 64.0)).collect();
        let mut wid = 0.0f64;
        for k in 1..16 {
            let p = ca.at(ea.t0 + (ea.t1 - ea.t0) * k as f64 / 16.0);
            wid = wid.max(pb.iter().map(|&q| dist(p, q)).fold(f64::INFINITY, f64::min));
        }
        if wid < 10.0 * ea.tol.max(eb.tol) {
            if crate::budget::debug_on() {
                eprintln!("sliver {wid:e} wide on {surf:?}: edges with tolerance {:e} and {:e}, {:?} from {:?} to {:?}, {:?}", ea.tol, eb.tol, ca, ca.at(ea.t0), ca.at(ea.t1), cb);
            }
            return Err("boolean: a sliver face within its edges' tolerance".into());
        }
    }
    // The parameter curve of a short piece of an imprecise edge may loop, which bounds nothing:
    // the loops are cut out of it.
    if plane.is_none() && !crate::budget::env_on!("BZK_NO_LOOP_CHECK") {
        for i in wires.iter().flatten().copied() {
            let e = &out.edges[uses[i].e];
            if e.tol < 1e-5 || matches!(e.curve, Some(Curve::Line { .. }) | None) {
                continue;
            }
            if let Some((pc, tol)) = unlooped(out, &uses[i], surf)? {
                let u = &mut uses[i];
                if !u.fw && u.pc2.is_some() { u.pc2 = Some(pc) } else { u.pc = pc }
                let e = &mut out.edges[u.e];
                e.tol = e.tol.max(tol);
                let (v0, v1, tol) = (e.v0, e.v1, e.tol);
                for v in [v0, v1] {
                    out.verts[v].tol = out.verts[v].tol.max(tol);
                }
            }
        }
    }
    // Two edges between the same vertices can leave them nearly tangent to each other and
    // cross close to one, between the 16 samples per edge of the check below: a finer look near
    // the ends. (Only there: longer boundaries of imprecise input often cross themselves near a
    // vertex within a few times their edges' tolerance, as the input faces already did, and
    // BRepCheck accepts them.)
    let mut ss: Vec<f64> = (0..64).map(|k| k as f64 / 64.0).collect();
    ss.extend((7..16).flat_map(|j| [0.5f64.powi(j), 1.0 - 0.5f64.powi(j)]));
    ss.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let at3 = |q: P2| match plane { Some(ax) => add(add(ax.o, mul(ax.x, q[0])), mul(ax.y, q[1])), None => surf.at(q[0], q[1]) };
    let pairs: Vec<&Vec<usize>> = wires.iter().zip(&rounds).filter(|(w, round)| w.len() == 2 && !**round).map(|x| x.0).collect();
    for w in pairs {
        let fine: Vec<P2> = w.iter().flat_map(|&u| ss.iter().map(move |&x| (u, x))).map(|(u, x)| use_at(out, &uses[u], plane, x)).collect();
        // Crossings within a vertex's tolerance of it are no crossing (as BRepCheck counts).
        // (Growing the vertex's tolerance to the edges' instead was tried: 2820 then gave an
        // invalid result.)
        for x in poly_crossings(&[&fine], false) {
            let p = at3(x);
            // Edges known only within their tolerance meet somewhere within it: a crossing that
            // close to a vertex is that vertex, which has to cover it.
            if tol_corner_on() {
                let etol: f64 = w.iter().map(|&u| out.edges[uses[u].e].tol).sum();
                let (d, v) = w.iter().map(|&u| (dist(p, out.verts[uses[u].v1].p), uses[u].v1)).fold((f64::INFINITY, 0), |a, b| if b.0 < a.0 { b } else { a });
                let long = w.iter().all(|&u| { let e = &out.edges[uses[u].e]; e.curve.as_ref().is_some_and(|c| dist(c.at(e.t0), c.at(0.5 * (e.t0 + e.t1))) > 50.0 * d) });
                // Between the vertex and the crossing the two edges run within their tolerances
                // of each other (at a small angle that stretch is longer than the tolerance).
                let near = |i: usize| -> Vec<P3> {
                    let u = &uses[w[i]];
                    let at_end = u.v1 == v;
                    let e = &out.edges[u.e];
                    let half = e.curve.as_ref().map_or(0.0, |c| dist(c.at(e.t0), c.at(0.5 * (e.t0 + e.t1))));
                    let reach = (2.0 * d / half.max(1e-300)).min(0.25);
                    (0..=64).map(|k| reach * k as f64 / 64.0).map(|x| at3(use_at(out, u, plane, if at_end { 1.0 - x } else { x }))).collect()
                };
                let (na, nb) = (near(0), near(1));
                let apart = |x: &[P3], y: &[P3]| x.iter().filter(|&&q| dist(q, out.verts[v].p) <= d).map(|&q| y.windows(2).map(|s| crate::tess::seg_point_dist(s[0], s[1], q)).fold(f64::INFINITY, f64::min)).fold(0.0, f64::max);
                let tip = apart(&na, &nb).max(apart(&nb, &na));
                if tip <= etol && d < 1e-5 * scale && long {
                    out.verts[v].tol = out.verts[v].tol.max(1.5 * d);
                }
            }
            if w.iter().all(|&u| dist(p, out.verts[uses[u].v1].p) > out.verts[uses[u].v1].tol) {
                if crate::budget::debug_on() {
                    let v: Vec<(f64, f64)> = w.iter().map(|&u| (dist(p, out.verts[uses[u].v1].p), out.verts[uses[u].v1].tol)).collect();
                    let e: Vec<_> = w.iter().map(|&u| { let e = &out.edges[uses[u].e]; (e.tol, e.curve.as_ref().map(|c| dist(c.at(e.t0), c.at(0.5 * (e.t0 + e.t1))))) }).collect();
                    eprintln!("two-edge wire crossing at {p:?}: vertices (dist, tol) {v:?}, edges (tol, half chord) {e:?}, surf {:?}, refined {:?}", std::mem::discriminant(surf), refined_crossing(&[w], |u, x| use_at(out, &uses[u], plane, x)).map(at3));
                }
                return Err("boolean: a rebuilt face's boundary crosses itself".into());
            }
        }
    }
    let outers: Vec<usize> = (0..wires.len()).filter(|&i| info[i].0 > 0.0).collect();
    if outers.is_empty() {
        return Err("boolean: a face has holes but no outer boundary".into());
    }
    let mut groups: Vec<Vec<usize>> = outers.iter().map(|&i| vec![i]).collect();
    for i in 0..wires.len() {
        if info[i].0 > 0.0 {
            continue;
        }
        // A hole that touches an outer boundary in a vertex is told by its place farthest from it.
        let touches = |o: usize| wires[i].iter().any(|&u| wires[o].iter().any(|&x| uses[x].v0 == uses[u].v0));
        let p = if outers.iter().any(|&o| touches(o)) {
            let near = |q: &P2| outers.iter().filter(|&&o| touches(o)).flat_map(|&o| info[o].1.iter()).map(|x| d2(*x, *q)).fold(f64::INFINITY, f64::min);
            info[i].1.iter().map(|q| (near(q), *q)).fold((-1.0, info[i].1[0]), |a, b| if b.0 > a.0 { b } else { a }).1
        } else {
            info[i].1[0]
        };
        let mut best: Option<(f64, usize)> = None;
        for (gi, &o) in outers.iter().enumerate() {
            if point_in_poly(&info[o].1, p) && best.map_or(true, |b| info[o].0 < b.0) {
                best = Some((info[o].0, gi));
            }
        }
        // The chords of a coarse outer polygon can cut off a hole close to a round boundary.
        if best.is_none() {
            for (gi, &o) in outers.iter().enumerate() {
                let fine: Vec<P2> = wires[o].iter().flat_map(|&u| (0..1024).map(move |k| (u, k as f64 / 1024.0))).map(|(u, x)| use_at(out, &uses[u], plane, x)).collect();
                if point_in_poly(&fine, p) && best.map_or(true, |b| info[o].0 < b.0) {
                    best = Some((info[o].0, gi));
                }
            }
        }
        let (_, gi) = best.ok_or("boolean: a hole lies in no outer boundary")?;
        groups[gi].push(i);
    }
    let mut made = Vec::new();
    for grp in groups {
        let polys: Vec<&Vec<P2>> = grp.iter().map(|&wi| &info[wi].1).collect();
        // A coarse polygon's chords can cut across a hole near a strongly curved edge: a crossing
        // counts only if 256 samples per edge use still show it.
        let sampled = grp.iter().all(|&wi| info[wi].1.len() == 16 * wires[wi].len());
        let near = || sampled && !crate::budget::env_on!("BZK_NO_STRAY_CHECK") && may_cross_between(&polys, 16);
        let crosses = (polys_cross(&polys) || near()) && {
            if refine_cross_on() {
                let ws: Vec<&Vec<usize>> = grp.iter().map(|&wi| &wires[wi]).collect();
                refined_crossing(&ws, |u, x| use_at(out, &uses[u], plane, x)).is_some()
            } else {
                true
            }
        };
        // Boundaries that meet in a vertex may cross within its tolerance.
        let even: Vec<f64> = (0..256).map(|k| k as f64 / 256.0).collect();
        // Next to a vertex in which a small arc touches a large one, chords of even length stray farther
        // than the two are apart: there ever shorter ones towards the ends.
        let graded = || {
            let mut xs = even.clone();
            xs.extend((8..256).flat_map(|k| { let x = 0.5f64.powf(k as f64 / 8.0); [x, 1.0 - x] }));
            xs.sort_by(f64::total_cmp);
            xs.dedup();
            xs
        };
        let crosses = crosses && [false, true].into_iter().take(if crate::budget::env_on!("BZK_NO_GRADED_CHECK") { 1 } else { 2 }).all(|closer| {
            let at = if closer { graded() } else { even.clone() };
            let fine: Vec<Vec<P2>> = grp.iter().map(|&wi| wires[wi].iter().flat_map(|&u| at.iter().map(move |&x| (u, x))).map(|(u, x)| use_at(out, &uses[u], plane, x)).collect()).collect();
            let xs = poly_crossings(&fine.iter().collect::<Vec<_>>(), false);
            // Where boundaries touch in a vertex at next to no angle they part beyond its tolerance: it has to cover that.
            for x in xs.iter().filter(|_| !crate::budget::env_on!("BZK_NO_PINCH_GROW")) {
                let p = match plane { Some(ax) => add(add(ax.o, mul(ax.x, x[0])), mul(ax.y, x[1])), None => surf.at(x[0], x[1]) };
                let v = grp.iter().flat_map(|&wi| wires[wi].iter()).map(|&u| uses[u].v1).filter(|&v| closer || out.verts[v].tol >= PINCH_TOL).min_by(|&a, &b| dist(p, out.verts[a].p).total_cmp(&dist(p, out.verts[b].p)));
                if let Some(v) = v {
                    let d = dist(p, out.verts[v].p);
                    // Farther off too, where all that far the two are the same within what edges are known by.
                    let same = || {
                        let us = grp.iter().flat_map(|&wi| wires[wi].iter().copied()).filter(|&u| uses[u].v0 == v || uses[u].v1 == v);
                        let on = |q: P2| match plane { Some(ax) => add(add(ax.o, mul(ax.x, q[0])), mul(ax.y, q[1])), None => surf.at(q[0], q[1]) };
                        // Each from the vertex on, the points as far as the crossing.
                        let near: Vec<Vec<P3>> = us.map(|u| {
                            let turned = uses[u].v0 != v;
                            at.iter().map(|&x| on(use_at(out, &uses[u], plane, if turned { 1.0 - x } else { x }))).take_while(|q| dist(*q, out.verts[v].p) <= 1.5 * d).collect::<Vec<_>>()
                        }).filter(|c| c.len() > 1 && c.windows(2).any(|s| crate::tess::seg_point_dist(s[0], s[1], p) <= 1e-7)).collect();
                        let off = |a: &[P3], b: &[P3]| a.iter().filter(|q| dist(**q, out.verts[v].p) <= d).map(|&q| b.windows(2).map(|s| crate::tess::seg_point_dist(s[0], s[1], q)).fold(f64::INFINITY, f64::min)).fold(0.0, f64::max);
                        near.len() == 2 && off(&near[0], &near[1]).max(off(&near[1], &near[0])) <= 1e-7
                    };
                    if out.verts[v].tol >= PINCH_TOL && d <= 10.0 * PINCH_TOL || closer && d <= 1e-4 && same() {
                        out.verts[v].tol = out.verts[v].tol.max(1.5 * d);
                    }
                }
            }
            xs.is_empty() || xs.into_iter().any(|x| {
                let p = match plane { Some(ax) => add(add(ax.o, mul(ax.x, x[0])), mul(ax.y, x[1])), None => surf.at(x[0], x[1]) };
                !grp.iter().flat_map(|&wi| wires[wi].iter()).any(|&u| dist(p, out.verts[uses[u].v1].p) <= out.verts[uses[u].v1].tol)
            })
        });
        // A boundary the face came with that crosses itself counts only where it crosses another.
        let crosses = crosses && (!grp.iter().any(|&wi| came[wi]) || {
            let fine: Vec<(bool, Vec<P2>)> = grp.iter().map(|&wi| (came[wi], wires[wi].iter().flat_map(|&u| even.iter().map(move |&x| (u, x))).map(|(u, x)| use_at(out, &uses[u], plane, x)).collect())).collect();
            let alone: Vec<usize> = fine.iter().map(|(_, p)| poly_crossings(&[p], false).len()).collect();
            (0..fine.len()).any(|i| !fine[i].0 && alone[i] > 0 || (0..i).any(|j| poly_crossings(&[&fine[i].1, &fine[j].1], false).len() > alone[i] + alone[j]))
        });
        if crosses {
            if crate::budget::debug_on() {
                let refs: Vec<&Vec<P2>> = polys.clone();
                for x in poly_crossings(&refs, false) {
                    let p = match plane { Some(ax) => add(add(ax.o, mul(ax.x, x[0])), mul(ax.y, x[1])), None => surf.at(x[0], x[1]) };
                    let dv = grp.iter().flat_map(|&wi| wires[wi].iter()).map(|&u| (dist(p, out.verts[uses[u].v1].p), out.verts[uses[u].v1].tol)).fold((f64::INFINITY, 0.0), |a, b| if b.0 < a.0 { b } else { a });
                    eprintln!("coarse wire crossing at {p:?} uv {x:?}: nearest vertex {:e} (tol {:e}); {} wires, surf {:?}", dv.0, dv.1, grp.len(), std::mem::discriminant(surf));
                    for &wi in &grp {
                        for &u in &wires[wi] {
                            let ed = &out.edges[uses[u].e];
                            if let Some(c) = &ed.curve {
                                let d = (0..=200).map(|k| dist(p, c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 200.0))).fold(f64::INFINITY, f64::min);
                                if d < 0.05 {
                                    let dd = (0..=20000).map(|k| dist(p, c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 20000.0))).fold(f64::INFINITY, f64::min);
                                    eprintln!("   wire {wi} edge {} kind {:?} dist {d:e} fine {dd:e} ends {:?} {:?}", uses[u].e, std::mem::discriminant(c), c.at(ed.t0), c.at(ed.t1));
                                }
                            }
                        }
                    }
                }
            }
            if crate::budget::debug_on() {
                let fine: Vec<Vec<P2>> = grp.iter().map(|&wi| wires[wi].iter().flat_map(|&u| (0..256).map(move |k| (u, k as f64 / 256.0))).map(|(u, x)| use_at(out, &uses[u], plane, x)).collect()).collect();
                let refs: Vec<&Vec<P2>> = fine.iter().collect();
                for x in poly_crossings(&refs, false) {
                    let p = match plane { Some(ax) => add(add(ax.o, mul(ax.x, x[0])), mul(ax.y, x[1])), None => surf.at(x[0], x[1]) };
                    eprintln!("refined crossing at {p:?} uv {x:?}");
                    for &wi in &grp {
                        for &u in &wires[wi] {
                            let du = (0..=2000).map(|k| { let q = use_at(out, &uses[u], plane, k as f64 / 2000.0); ((q[0] - x[0]).powi(2) + (q[1] - x[1]).powi(2)).sqrt() }).fold(f64::INFINITY, f64::min);
                            if crate::budget::env_on!("BZK_DEBUG_USES") {
                                let (a0, a1) = (use_at(out, &uses[u], plane, 0.0), use_at(out, &uses[u], plane, 1.0));
                                eprintln!("    use {u} edge {} uv {a0:?} -> {a1:?} min uv dist {du:e}", uses[u].e);
                            }
                            if du < 1e-2 {
                                let ed = &out.edges[uses[u].e];
                                let d3 = ed.curve.as_ref().map(|c| (0..=20000).map(|k| dist(p, c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 20000.0))).fold(f64::INFINITY, f64::min));
                                eprintln!("    use of edge {} uv dist {du:e} 3d dist {d3:?} curve {:?}", uses[u].e, ed.curve.as_ref().map(std::mem::discriminant));
                            }
                        }
                    }
                }
            }
            return Err("boolean: a rebuilt face's boundary crosses itself".into());
        }
        if fine_wire() {
            // The same test on 128 samples per edge use; crossings within a vertex's
            // tolerance of a vertex of the face are where edges meet.
            let at3 = |q: P2| match plane { Some(ax) => add(add(ax.o, mul(ax.x, q[0])), mul(ax.y, q[1])), None => surf.at(q[0], q[1]) };
            let fine: Vec<Vec<P2>> = grp.iter().map(|&wi| wires[wi].iter().flat_map(|&u| (0..128).map(move |k| (u, k as f64 / 128.0))).map(|(u, x)| use_at(out, &uses[u], plane, x)).collect()).collect();
            let refs: Vec<&Vec<P2>> = fine.iter().collect();
            for x in poly_crossings(&refs, false) {
                let p = at3(x);
                let near = grp.iter().flat_map(|&wi| wires[wi].iter()).any(|&u| dist(p, out.verts[uses[u].v1].p) <= out.verts[uses[u].v1].tol.max(1e-9 * scale));
                if !near {
                    if crate::budget::debug_on() {
                        let dv = grp.iter().flat_map(|&wi| wires[wi].iter()).map(|&u| dist(p, out.verts[uses[u].v1].p)).fold(f64::INFINITY, f64::min);
                        eprintln!("fine wire crossing at {p:?}, {dv:e} from the nearest vertex");
                    }
                    return Err("boolean: a rebuilt face's boundary crosses itself (fine)".into());
                }
            }
        }
        if grp.len() > 1 && wires_touch(out, &grp.iter().map(|&wi| wires[wi].iter().map(|&u| uses[u].e).collect()).collect::<Vec<Vec<usize>>>(), scale) {
            return Err("boolean: two boundaries of a rebuilt face touch".into());
        }
        let nf = out.faces.len();
        let mut ws: Vec<Vec<(usize, bool)>> = Vec::new();
        for &wi in &grp {
            let mut wv = Vec::new();
            for &u in &wires[wi] {
                let us = &uses[u];
                wv.push((us.e, us.fw));
                let re = &mut out.edges[us.e];
                if plane.is_none() && !re.pcs.iter().any(|x| x.0 == nf) {
                    re.pcs.push((nf, us.pc.clone(), us.pc2.clone()));
                }
            }
            ws.push(wv);
        }
        out.faces.push(GFace { surf: surf.clone(), rev, wires: ws.into(), tol: ftol, tag: 0 });
        made.push(nf);
    }
    Ok(made)
}

/// Shells (faces connected through shared edges, every edge used exactly twice) and solids
/// (shells of positive volume, each with the shells of negative volume inside it).
// Off: a coarser sign mesh (8 starting samples per B-spline edge) no longer fails on the
// broken level-1 result of 4058 intersect-turned (a face of five intersection edges of
// tolerance up to 3e-3 whose wire crosses itself), which the full labelled mesh happened to
// refuse; the result then went through invalid (results.md, r40).
/// Solids from shells of known exact volume: each shell of positive volume with the voids whose
/// smallest surrounding shell it is. None where rays do not settle one.
fn hosts_by_rays(out: &GBrep, vs: &[f64], scale: f64) -> Option<Vec<Vec<usize>>> {
    let hosts: Vec<usize> = (0..vs.len()).filter(|&c| vs[c] > 0.0).collect();
    let mut solids: Vec<Vec<usize>> = hosts.iter().map(|&c| vec![c]).collect();
    let parts: Vec<GBrep> = hosts.iter().map(|&c| shell_part(out, c)).collect();
    let rays: Vec<_> = parts.iter().map(|g| crate::gxsect::RayClass::new(g, scale)).collect::<Option<_>>()?;
    for c in (0..vs.len()).filter(|&c| vs[c] < 0.0) {
        let mut pts: Vec<usize> = out.shells[c].iter().flat_map(|&f| out.faces[f].wires.iter().flatten()).map(|&(e, _)| out.edges[e].v0).collect();
        pts.sort_unstable();
        pts.dedup();
        let mut host: Option<usize> = None;
        for (i, rc) in rays.iter().enumerate() {
            // The whole void is on one side of the shell: any vertex the rays settle tells.
            let ins = pts.iter().take(8).find_map(|&v| rc.inside_rays(out.verts[v].p))?;
            if ins && host.map_or(true, |h| vs[hosts[i]] < vs[hosts[h]]) {
                host = Some(i);
            }
        }
        solids[host?].push(c);
    }
    Some(solids)
}

/// One shell alone as a B-rep, its faces renumbered.
fn shell_part(out: &GBrep, c: usize) -> GBrep {
    let mut new_of = vec![usize::MAX; out.faces.len()];
    let mut faces = Vec::new();
    for &f in &out.shells[c] {
        new_of[f] = faces.len();
        faces.push(out.faces[f].clone());
    }
    let mut edges = out.edges.clone();
    for e in edges.iter_mut() {
        e.pcs.retain(|x| new_of[x.0] != usize::MAX);
        for x in e.pcs.iter_mut() {
            x.0 = new_of[x.0];
        }
    }
    let n = faces.len();
    GBrep { verts: out.verts.clone(), edges, faces, shells: vec![(0..n).collect()], solids: vec![vec![0]] }
}

fn tol_corner_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_TOL_CORNER").is_none())
}

fn end_off_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_END_OFF").is_none())
}

fn free_early() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_FREE_LATE").is_none())
}

fn ray_sign_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_RAY_SIGN").is_none())
}

fn void_sign_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_VOID_SIGN").is_none())
}

fn period_chain_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_PERIOD_CHAIN").is_none())
}

fn refine_cross_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_REFINE_CROSS").is_none())
}

fn fine_wire() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_FINE_WIRE").is_some())
}

fn branch_low_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_NO_BRANCH_LOW").is_none())
}

fn shallow_on() -> bool {
    static G: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var_os("BZK_SHALLOW").is_some())
}

fn ev_far_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_EV_FAR").is_some())
}

thread_local! {
    /// Points where two section curves cross (surfaces tangent there): the result's parts may
    /// touch at them (two solids meeting at a point), each with its own vertex.
    static FREE_PTS: std::cell::RefCell<Vec<P3>> = const { std::cell::RefCell::new(Vec::new()) };
}

fn plane_near_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_PLANE_NEAR").is_none())
}

fn vertex_fan_check() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_VERTEX_FAN").is_none())
}

// Off: zero-angle corners occur in valid inputs (tangent arcs) and refused 27 passing cases in
// r45 when checked at every corner; at corners with intersection edges only it caught nothing.
fn cusp_check() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_CUSP").is_some())
}

// Off: in r49 it refused 10 valid results (chords of edges leaving a corner nearly tangent, and
// pcurve ends a little off their vertex within tolerance) and caught no wrong one with the
// default settings; confirming on the curves and sparing crossings near a vertex then also spared
// the one wrong result it had caught (4058 split with BZK_FREEFORM).
/// Off by default: the dev-set cases it was meant for (results agreeing with OCCT 7.9 whose
/// BRepMesh mesh folds) have wedges of 1-3 degrees, not zero; a threshold there would refuse
/// valid thin wedges, which turned copies make everywhere.
fn exact_sign_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_EXACT_SIGN").is_none())
}

fn closed2d_check() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_CLOSED2D").is_none())
}

fn wrap_check() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_WRAP").is_none())
}

fn fold_check() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_FOLD").is_some())
}

fn pc_check() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_PC_CHECK").is_none())
}

thread_local! {
    /// Set while the exact section's boolean runs (its edge ends lie within twice their input
    /// edge's tolerance of the curves).
    static EXACT_MODE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

fn mid_tangent_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_MID_TANGENT").is_none())
}

fn apart_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_APART").is_none())
}

/// Two solids whose boundaries do not meet (the exact section found no crossing, curve or
/// touch): each is wholly inside or wholly outside the other, settled by ray tests at several
/// of its vertices, which must agree (a vertex on the other boundary gives no answer and the
/// operation is refused). One solid of one shell each.
fn apart(a: &GBrep, b: &GBrep, ops: &[BoolOp], scale: f64) -> R<Vec<BooleanResult>> {
    if a.solids.len() != 1 || b.solids.len() != 1 || a.solids[0].len() != 1 || b.solids[0].len() != 1 {
        return apart_shells(a, b, ops, scale);
    }
    let within = |g: &GBrep, other: &GBrep| -> R<bool> {
        let rc = crate::gxsect::RayClass::new(other, scale).ok_or("boolean: apart solids not classified")?;
        let n = g.verts.len();
        let picks: Vec<usize> = if n <= 4 { (0..n).collect() } else { vec![0, n / 3, 2 * n / 3, n - 1] };
        let mut ans = None;
        for i in picks {
            let r = rc.inside(g.verts[i].p).ok_or("boolean: apart solids not classified")?;
            if ans.is_some_and(|x| x != r) {
                return Err("boolean: apart solids classified both ways".into());
            }
            ans = Some(r);
        }
        ans.ok_or_else(|| "boolean: apart solids not classified".into())
    };
    let (a_in_b, b_in_a) = (within(a, b)?, within(b, a)?);
    if a_in_b && b_in_a {
        return Err("boolean: apart solids each inside the other".into());
    }
    let empty = GBrep::default();
    let with_void = |outer: &GBrep, inner: &GBrep| {
        let mut g = crate::gprim::merge(outer, inner);
        let nf = outer.faces.len();
        for f in nf..g.faces.len() {
            g.faces[f].rev = !g.faces[f].rev;
        }
        let s1 = outer.shells.len();
        g.solids = vec![vec![0, s1]];
        g
    };
    let left = || (0..a.faces.len()).map(|f| (0, f));
    let right = || (0..b.faces.len()).map(|f| (1, f));
    let both = || left().chain(right()).collect();
    Ok(ops
        .iter()
        .map(|op| match (op, a_in_b, b_in_a) {
            (BoolOp::Fuse, false, false) => (crate::gprim::merge(a, b), both()),
            (BoolOp::Fuse, true, _) => (b.clone(), right().collect()),
            (BoolOp::Fuse, _, true) => (a.clone(), left().collect()),
            (BoolOp::Cut, false, false) => (a.clone(), left().collect()),
            (BoolOp::Cut, true, _) => (empty.clone(), Vec::new()),
            (BoolOp::Cut, _, true) => (with_void(a, b), both()),
            (BoolOp::Common, false, false) => (empty.clone(), Vec::new()),
            (BoolOp::Common, true, _) => (a.clone(), left().collect()),
            (BoolOp::Common, _, true) => (b.clone(), right().collect()),
        })
        .collect())
}

/// The same for solids of several shells (cavities, several bodies): each shell of one is wholly
/// inside or outside the other, and a result is bounded by the shells the operation keeps.
fn apart_shells(a: &GBrep, b: &GBrep, ops: &[BoolOp], scale: f64) -> R<Vec<BooleanResult>> {
    let within = |g: &GBrep, other: &GBrep| -> R<Vec<bool>> {
        let rc = crate::gxsect::RayClass::new(other, scale).ok_or("boolean: apart solids not classified")?;
        g.shells.iter().map(|sh| {
            let mut vs: Vec<usize> = sh.iter().flat_map(|&f| g.faces[f].wires.iter().flatten()).map(|u| g.edges[u.0].v0).collect();
            vs.sort_unstable();
            vs.dedup();
            let n = vs.len();
            let picks: Vec<usize> = if n <= 4 { (0..n).collect() } else { vec![0, n / 3, 2 * n / 3, n - 1] };
            let mut ans = None;
            for i in picks {
                let r = rc.inside(g.verts[vs[i]].p).ok_or("boolean: apart solids not classified")?;
                if ans.is_some_and(|x| x != r) {
                    return Err("boolean: apart solids classified both ways".into());
                }
                ans = Some(r);
            }
            ans.ok_or_else(|| "boolean: apart solids not classified".into())
        }).collect()
    };
    let (ia, ib) = (within(a, b)?, within(b, a)?);
    let (na, nb) = (a.faces.len(), b.faces.len());
    ops.iter().map(|op| {
        let ka: Vec<bool> = ia.iter().map(|&i| i == (*op == BoolOp::Common)).collect();
        let kb: Vec<bool> = ib.iter().map(|&i| i == (*op != BoolOp::Fuse)).collect();
        let (all_a, none_a) = (ka.iter().all(|&k| k), !ka.contains(&true));
        let (all_b, none_b) = (kb.iter().all(|&k| k), !kb.contains(&true));
        let left = (0..na).map(|f| (0, f));
        let right = (0..nb).map(|f| (1, f));
        // Whole solids as they are.
        if none_a && none_b {
            return Ok((GBrep::default(), Vec::new()));
        }
        if all_a && none_b {
            return Ok((a.clone(), left.collect()));
        }
        if none_a && all_b && *op != BoolOp::Cut {
            return Ok((b.clone(), right.collect()));
        }
        // Else the kept shells, grouped into solids anew.
        let mut g = crate::gprim::merge(a, b);
        let mut keep = vec![false; na + nb];
        for (sh, _) in a.shells.iter().zip(&ka).filter(|x| *x.1) {
            sh.iter().for_each(|&f| keep[f] = true);
        }
        for (sh, _) in b.shells.iter().zip(&kb).filter(|x| *x.1) {
            sh.iter().for_each(|&f| keep[na + f] = true);
        }
        if *op == BoolOp::Cut {
            g.faces[na..].iter_mut().for_each(|f| f.rev = !f.rev);
        }
        let mut to = vec![usize::MAX; na + nb];
        let mut from = Vec::new();
        for f in (0..na + nb).filter(|&f| keep[f]) {
            to[f] = from.len();
            from.push(if f < na { (0, f) } else { (1, f - na) });
        }
        let mut k = 0;
        g.faces.retain(|_| { k += 1; keep[k - 1] });
        for e in &mut g.edges {
            e.pcs.retain(|pc| keep[pc.0]);
            e.pcs.iter_mut().for_each(|pc| pc.0 = to[pc.0]);
        }
        crate::gfillet::compact(&mut g);
        assemble(&mut g, 1e-3 * scale)?;
        Ok((g, from))
    }).collect()
}

fn wire_check() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_WIRE_CHECK").is_some())
}

/// The first face whose wires, sampled in its parameters, cross (two segments meeting inside
/// both, not merely touching): segments of one use next to each other, and the last and first
/// segments of consecutive uses in a wire (they meet at the shared vertex), are not compared.
pub(crate) fn crossing_wire(out: &GBrep) -> Option<usize> {
    // A segment: chord ends, use id, index in its use, and the parameter interval it samples
    // (t at its first and second end) with its parameter curve.
    type Seg<'a> = (P2, P2, usize, usize, f64, f64, &'a PCurve);
    let cr = |o: P2, a: P2, b: P2| (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
    let proper = |a0: P2, a1: P2, b0: P2, b1: P2| -> bool {
        let (d1, d2) = (cr(a0, a1, b0), cr(a0, a1, b1));
        let (d3, d4) = (cr(b0, b1, a0), cr(b0, b1, a1));
        let la = (a1[0] - a0[0]).hypot(a1[1] - a0[1]);
        let lb = (b1[0] - b0[0]).hypot(b1[1] - b0[1]);
        let eps = 1e-9 * la * lb;
        ((d1 > eps && d2 < -eps) || (d1 < -eps && d2 > eps)) && ((d3 > eps && d4 < -eps) || (d3 < -eps && d4 > eps))
    };
    // A chord crossing is confirmed on the curves: both pieces are cut finer and the crossing
    // must persist between sub-chords, down to pieces far shorter than the sampling (chords of
    // two curves leaving a corner nearly tangent cross where the curves do not).
    fn confirm(a: (f64, f64, &PCurve), b: (f64, f64, &PCurve), depth: u32, proper: &dyn Fn(P2, P2, P2, P2) -> bool) -> Option<P2> {
        let k = 4;
        let pa: Vec<(f64, P2)> = (0..=k).map(|i| {
            let t = a.0 + (a.1 - a.0) * i as f64 / k as f64;
            (t, a.2.at(t))
        }).collect();
        let pb: Vec<(f64, P2)> = (0..=k).map(|i| {
            let t = b.0 + (b.1 - b.0) * i as f64 / k as f64;
            (t, b.2.at(t))
        }).collect();
        for i in 0..k {
            for j in 0..k {
                if !proper(pa[i].1, pa[i + 1].1, pb[j].1, pb[j + 1].1) {
                    continue;
                }
                if depth == 0 {
                    // The crossing of the two sub-chords.
                    let (p, r) = (pa[i].1, [pa[i + 1].1[0] - pa[i].1[0], pa[i + 1].1[1] - pa[i].1[1]]);
                    let (q, sv) = (pb[j].1, [pb[j + 1].1[0] - pb[j].1[0], pb[j + 1].1[1] - pb[j].1[1]]);
                    let den = r[0] * sv[1] - r[1] * sv[0];
                    let t = ((q[0] - p[0]) * sv[1] - (q[1] - p[1]) * sv[0]) / den;
                    return Some([p[0] + r[0] * t, p[1] + r[1] * t]);
                }
                if let Some(x) = confirm((pa[i].0, pa[i + 1].0, a.2), (pb[j].0, pb[j + 1].0, b.2), depth - 1, proper) {
                    return Some(x);
                }
            }
        }
        None
    }
    'face: for (fi, f) in out.faces.iter().enumerate() {
        let mut segs: Vec<Seg> = Vec::new();
        let mut nseg: Vec<usize> = Vec::new();
        let mut prev: Vec<usize> = Vec::new();
        let mut next: Vec<usize> = Vec::new();
        let mut uid = 0usize;
        let mut ue: Vec<usize> = Vec::new();
        for w in &f.wires {
            let base = uid;
            let m = w.len();
            for (k, &(e, fw)) in w.iter().enumerate() {
                let ed = &out.edges[e];
                let Some(pc) = ed.pcs.iter().find(|x| x.0 == fi) else { continue 'face };
                let c = if fw { &pc.1 } else { pc.2.as_ref().unwrap_or(&pc.1) };
                let n = match c {
                    PCurve::Line { .. } => 1,
                    PCurve::Trig { o: _, d, .. } => 32 * (1.0 + (ed.t1 - ed.t0).abs() * (1.0 + d[0].abs() + d[1].abs())).ceil() as usize,
                    PCurve::Spline { knots, .. } => 8 * (knots.len() - 1).max(1),
                };
                let mut ts: Vec<f64> = (0..=n).map(|i| ed.t0 + (ed.t1 - ed.t0) * i as f64 / n as f64).collect();
                if !fw {
                    ts.reverse();
                }
                let pts: Vec<P2> = ts.iter().map(|&t| c.at(t)).collect();
                for i in 0..n {
                    segs.push((pts[i], pts[i + 1], uid, i, ts[i], ts[i + 1], c));
                }
                nseg.push(n);
                ue.push(e);
                prev.push(base + (k + m - 1) % m);
                next.push(base + (k + 1) % m);
                uid += 1;
            }
        }
        if segs.len() < 3 {
            continue;
        }
        // A crossing within tolerance of an end of either edge is the tolerated gap or overlap
        // where two edges meet at a vertex, not a crossing of the boundary.
        let at_vertex = |x: P2, ua: usize, ub: usize| -> bool {
            let p = f.surf.at(x[0], x[1]);
            [ue[ua], ue[ub]].iter().any(|&e| {
                let ed = &out.edges[e];
                [ed.v0, ed.v1].iter().any(|&v| dist(p, out.verts[v].p) <= 2.0 * out.verts[v].tol.max(ed.tol))
            })
        };
        let lo = |s: &Seg| s.0[0].min(s.1[0]);
        segs.sort_by(|a, b| lo(a).partial_cmp(&lo(b)).unwrap_or(std::cmp::Ordering::Equal));
        let skip = |a: &Seg, b: &Seg| -> bool {
            if a.2 == b.2 {
                return a.3.abs_diff(b.3) <= 1;
            }
            let ends = |x: &Seg, y: &Seg| next[x.2] == y.2 && x.3 + 1 == nseg[x.2] && y.3 == 0;
            ends(a, b) || ends(b, a) || (prev[a.2] == b.2 && next[a.2] == b.2 && (a.3 == 0 || a.3 + 1 == nseg[a.2]))
        };
        for i in 0..segs.len() {
            let a = segs[i];
            let ahi = a.0[0].max(a.1[0]);
            let (aylo, ayhi) = (a.0[1].min(a.1[1]), a.0[1].max(a.1[1]));
            for b in segs[i + 1..].iter() {
                if lo(b) > ahi {
                    break;
                }
                if b.0[1].min(b.1[1]) > ayhi || b.0[1].max(b.1[1]) < aylo || skip(&a, b) {
                    continue;
                }
                if !proper(a.0, a.1, b.0, b.1) {
                    continue;
                }
                let Some(x) = confirm((a.4, a.5, a.6), (b.4, b.5, b.6), 5, &proper) else { continue };
                if at_vertex(x, a.2, b.2) {
                    if crate::budget::env_on!("BZK_DEBUG_WIRE") {
                        let p = f.surf.at(x[0], x[1]);
                        let d: Vec<(f64, f64)> = [ue[a.2], ue[b.2]].iter().flat_map(|&e| {
                            let ed = &out.edges[e];
                            [ed.v0, ed.v1].map(|v| (dist(p, out.verts[v].p), out.verts[v].tol))
                        }).collect();
                        eprintln!("crossing at a vertex, face {fi} uses {} {}: {d:?}", a.2, b.2);
                    }
                    continue;
                }
                {
                    if crate::budget::env_on!("BZK_DEBUG_WIRE") {
                        eprintln!("crossing face {fi} {:?} uses {} {} (of {}) segs {} {} of {} {}: a {:?} {:?} b {:?} {:?}", std::mem::discriminant(&f.surf), a.2, b.2, uid, a.3, b.3, nseg[a.2], nseg[b.2], a.0, a.1, b.0, b.1);
                    }
                    return Some(fi);
                }
            }
        }
    }
    None
}

fn sliver_check() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_SLIVER").is_some())
}

fn shell_touch_check() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_SHELL_TOUCH").is_none())
}

fn sign_display() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_SIGN_COARSE").is_some())
}

/// A cusp at a corner with an intersection edge: consecutive edges of a wire leaving their vertex in the same direction (a
/// corner of zero angle, as where an intersection curve runs off tangent to another at an
/// event). Valid, but its two edges stay closer than any mesh resolves near the vertex.
pub(crate) fn cusps(out: &GBrep, is_new: &[bool]) -> R<()> {
    {
        for f in &out.faces {
            for w in &f.wires {
                let n = w.len();
                if n < 2 {
                    continue;
                }
                for i in 0..n {
                    let (e0, f0) = w[i];
                    let (e1, f1) = w[(i + 1) % n];
                    let (a, b) = (&out.edges[e0], &out.edges[e1]);
                    let (Some(ca), Some(cb)) = (&a.curve, &b.curve) else { continue };
                    if e0 == e1 || !(is_new.get(e0).copied().unwrap_or(false) || is_new.get(e1).copied().unwrap_or(false)) {
                        continue;
                    }
                    // Direction of travel into the vertex along e0, and out of it along e1.
                    let tin = if f0 { ca.d1(a.t1).1 } else { mul(ca.d1(a.t0).1, -1.0) };
                    let tout = if f1 { cb.d1(b.t0).1 } else { mul(cb.d1(b.t1).1, -1.0) };
                    let (li, lo) = (len(tin), len(tout));
                    if li < 1e-12 || lo < 1e-12 {
                        continue;
                    }
                    if dot(tin, tout) / (li * lo) < -0.99996 {
                        if crate::budget::debug_on() {
                            eprintln!("cusp: edges {e0} {e1} new {:?} {:?} at {:?}", is_new.get(e0), is_new.get(e1), out.verts[if f0 { a.v1 } else { a.v0 }].p);
                        }
                        return Err("boolean: a face corner of zero angle".into());
                    }
                }
            }
        }
    }
    Ok(())
}

pub(crate) fn assemble(out: &mut GBrep, defl: f64) -> R<()> {
    let mut uses_of: Vec<Vec<usize>> = vec![Vec::new(); out.edges.len()];
    let mut fwd = vec![0i32; out.edges.len()];
    for (fi, f) in out.faces.iter().enumerate() {
        for w in &f.wires {
            for &(e, fw) in w {
                uses_of[e].push(fi);
                // Wires run counter-clockwise about the surface normal: about the face normal
                // when the face is reversed they run the other way.
                fwd[e] += if fw != f.rev { 1 } else { -1 };
            }
        }
    }
    for (e, u) in uses_of.iter().enumerate() {
        // Degenerate edges (poles, apexes) are used once, all others twice, once each way (the
        // faces on either side are oriented alike).
        if u.len() != if out.edges[e].curve.is_none() { 1 } else { 2 } {
            return Err(format!("boolean: result edge used {} times", u.len()));
        }
        if u.len() == 2 && fwd[e] != 0 {
            return Err("boolean: result faces disagree in orientation along an edge".into());
        }
    }
    // Every parameter curve within its edge's tolerance of the edge's curve (sampled).
    if pc_check() {
        let (lo, hi) = out.verts.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(l, h), v| (std::array::from_fn(|k| l[k].min(v.p[k])), std::array::from_fn(|k| h[k].max(v.p[k]))));
        // Between the samples an edge's tolerance was measured at it can lie a little farther
        // from its face: the tolerance then covers that too.
        let most = if out.verts.is_empty() || crate::budget::env_on!("BZK_NO_WIDER_TOL") { 0.0 } else { (1e-7 * dist(lo, hi)).min(1e-6).max(1e-8 * dist(lo, hi)) };
        let mut wider: Vec<(usize, f64)> = Vec::new();
        for (e, ed) in out.edges.iter().enumerate() {
            let Some(c) = &ed.curve else { continue };
            for (fi, p1, p2) in &ed.pcs {
                let sf = &out.faces[*fi].surf;
                for pc in std::iter::once(p1).chain(p2.iter()) {
                    let mut dev: f64 = 0.0;
                    // (Not where a fitted curve has its knots: it is exact there.)
                    let n = if matches!(pc, PCurve::Spline { .. }) { 29 } else { 16 };
                    for k in 0..=n {
                        let t = ed.t0 + (ed.t1 - ed.t0) * k as f64 / n as f64;
                        let uv = pc.at(t);
                        dev = dev.max(dist(c.at(t), sf.at(uv[0], uv[1])));
                    }
                    // (Also where the edges of both solids became one, whose curves differ a little.)
                    if dev > 0.9 * ed.tol && (dev <= most || dev <= 2.0 * ed.tol) {
                        wider.push((e, 1.2 * dev));
                    } else if dev > 2.0 * ed.tol {
                        if crate::budget::debug_on() {
                            eprintln!("pcurve off: edge {e} face {fi} dev {dev:e} tol {:e} curve {c:?}", ed.tol);
                        }
                        return Err("boolean: a parameter curve leaves its edge".into());
                    }
                }
            }
        }
        for (e, t) in wider {
            if crate::budget::debug_on() {
                eprintln!("edge {e} lies {:e} from a face, tolerance {:e}", t / 1.2, out.edges[e].tol);
            }
            let ed = &mut out.edges[e];
            ed.tol = ed.tol.max(t);
            for v in [ed.v0, ed.v1] {
                out.verts[v].tol = out.verts[v].tol.max(t);
            }
        }
    }
    // No fold: along an edge between two faces the outward normals are never opposite (the
    // faces would close a zero-angle wedge, a cusp of solid or of space, a degenerate solid
    // that a mesh of it folds over). Smooth tangent edges (equal normals) are fine.
    if fold_check() {
        for (e, ed) in out.edges.iter().enumerate() {
            let Some(c) = &ed.curve else { continue };
            let fs = &uses_of[e];
            if fs.len() != 2 || fs[0] == fs[1] {
                continue;
            }
            let (fa, fb) = (&out.faces[fs[0]], &out.faces[fs[1]]);
            let uv_on = |f: &GFace, fi: usize, t: f64, p: P3| -> P2 {
                match ed.pcs.iter().find(|x| x.0 == fi) {
                    Some(x) => x.1.at(t),
                    None => f.surf.invert(p, None),
                }
            };
            for k in 1..8 {
                let t = ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0;
                let p = c.at(t);
                let na = out_normal(fa, uv_on(fa, fs[0], t, p));
                let nb = out_normal(fb, uv_on(fb, fs[1], t, p));
                if !(na.iter().chain(nb.iter()).all(|x| x.is_finite())) {
                    continue;
                }
                if crate::budget::env_on!("BZK_DEBUG_FOLD") && dot(na, nb) < 0.0 {
                    eprintln!("fold? edge {e} dot {:.9} at {p:?}", dot(na, nb));
                }
                if dot(na, nb) < -1.0 + 1e-6 {
                    if crate::budget::debug_on() {
                        eprintln!("fold: edge {e} at {p:?}, normals {na:?} {nb:?}");
                    }
                    return Err("boolean: two faces fold onto each other along an edge".into());
                }
            }
        }
    }
    // Every wire closed in its face's parameters with the parameter curves as stored (and
    // written): where one use ends and the next starts, the two curves meet in (u, v), not only
    // in space (a jump by a period there is a wire BRepCheck finds not closed).
    if closed2d_check() {
        for (fi, f) in out.faces.iter().enumerate() {
            if matches!(f.surf, Surface::Plane(_)) {
                continue;
            }
            for w in &f.wires {
                let end_uv = |e: usize, fw: bool, at_end: bool| -> Option<P2> {
                    let ed = &out.edges[e];
                    let x = ed.pcs.iter().find(|x| x.0 == fi)?;
                    let pc = if fw { &x.1 } else { x.2.as_ref().unwrap_or(&x.1) };
                    let t = if fw == at_end { ed.t1 } else { ed.t0 };
                    Some(pc.at(t))
                };
                for i in 0..w.len() {
                    let (a, b) = (w[i], w[(i + 1) % w.len()]);
                    let (Some(p), Some(q)) = (end_uv(a.0, a.1, true), end_uv(b.0, b.1, false)) else { continue };
                    let (_, su, sv) = f.surf.d1(p[0], p[1]);
                    let gap = (q[0] - p[0]).abs() * len(su) + (q[1] - p[1]).abs() * len(sv);
                    let ed = &out.edges[a.0];
                    let v = if a.1 { ed.v1 } else { ed.v0 };
                    let t = out.verts[v].tol.max(ed.tol).max(out.edges[b.0].tol);
                    if gap > 4.0 * t + 1e-9 {
                        if crate::budget::debug_on() {
                            eprintln!("open wire in face {fi} ({:?}): edge {} ends at {p:?}, edge {} starts at {q:?}, gap {gap:e} tol {t:e}", std::mem::discriminant(&f.surf), a.0, b.0);
                        }
                        return Err("boolean: a face's wire does not close in its parameters".into());
                    }
                }
            }
        }
    }
    // No face's boundary crosses itself in its parameters (sampled parameter curves; two uses
    // meeting at a vertex are not compared at their segments there).
    if wire_check() {
        if let Some(fi) = crossing_wire(out) {
            if crate::budget::debug_on() {
                eprintln!("crossing wire in face {fi}: {:?}", out.faces[fi].surf);
            }
            return Err("boolean: a face's boundary crosses itself".into());
        }
    }
    // Every vertex a manifold one: the faces round it form one fan (the corners of the faces'
    // wires there link its edge ends into a single cycle). Two fans meeting at a point (parts
    // touching at a vertex) are refused.
    if vertex_fan_check() {
        // Edge ends at a crossing point whose fan is not the vertex's first: moved to a copy of
        // the vertex, one per fan.
        let second = out.second_fans();
        for &(_, _, v, _) in &second {
            let p = out.verts[v].p;
            // (Parts on the two sides of a plane may meet in a point of it.)
            let between = crate::gxsect::PARTED.with(|x| x.get()).is_some_and(|(o, n)| dot(sub(p, o), n).abs() < 2.0 * out.verts[v].tol + 1e-9);
            if !between && !FREE_PTS.with(|f| f.borrow().iter().any(|q| dist(*q, p) <= out.verts[v].tol + 1e-12)) {
                return Err("boolean: parts of the result touch at a vertex".into());
            }
        }
        out.split_fans(second);
    }
    // A sliver: two edges of one face with the same ends running closer than 1e-4 of the
    // size everywhere (a face thinner than any mesh of it resolves). Refused.
    if sliver_check() {
        let size = { let (lo, hi) = crate::gprim::bbox(&out); dist(lo, hi) };
        let pts = |e: usize, n: usize| -> Vec<P3> {
            let ed = &out.edges[e];
            match &ed.curve {
                Some(c) => (0..=n).map(|i| c.at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / n as f64)).collect(),
                None => Vec::new(),
            }
        };
        for f in &out.faces {
            let es: Vec<usize> = f.wires.iter().flatten().map(|x| x.0).collect();
            for i in 0..es.len() {
                for j in i + 1..es.len() {
                    let (a, b) = (&out.edges[es[i]], &out.edges[es[j]]);
                    if es[i] == es[j] || a.curve.is_none() || b.curve.is_none() {
                        continue;
                    }
                    if !((a.v0 == b.v0 && a.v1 == b.v1) || (a.v0 == b.v1 && a.v1 == b.v0)) || a.v0 == a.v1 {
                        continue;
                    }
                    let pb = pts(es[j], 64);
                    if crate::budget::debug_on() {
                        let dmax = pts(es[i], 8)[1..8].iter().map(|p| pb.iter().map(|q| dist(*p, *q)).fold(f64::INFINITY, f64::min)).fold(0.0, f64::max);
                        eprintln!("same-end edges {} {}: max gap ~{dmax} size {size}", es[i], es[j]);
                    }
                    let near = pts(es[i], 8)[1..8].iter().all(|p| {
                        pb.windows(2).any(|w| {
                            let ab = sub(w[1], w[0]);
                            let l2 = dot(ab, ab);
                            let t = if l2 > 0.0 { (dot(sub(*p, w[0]), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
                            dist(*p, add(w[0], mul(ab, t))) < 1e-4 * size
                        })
                    });
                    if near {
                        return Err("boolean: a sliver face between two nearly coincident edges".into());
                    }
                }
            }
        }
    }
    out.shells.clear();
    out.solids.clear();
    let mut comp = vec![usize::MAX; out.faces.len()];
    for f0 in 0..out.faces.len() {
        if comp[f0] != usize::MAX {
            continue;
        }
        let c = out.shells.len();
        let mut stack = vec![f0];
        comp[f0] = c;
        let mut shell = Vec::new();
        while let Some(f) = stack.pop() {
            shell.push(f);
            for w in &out.faces[f].wires {
                for &(e, _) in w {
                    for &g in &uses_of[e] {
                        if comp[g] == usize::MAX {
                            comp[g] = c;
                            stack.push(g);
                        }
                    }
                }
            }
        }
        out.shells.push(shell);
    }
    if out.faces.is_empty() {
        return Err(EMPTY.into());
    }
    if out.shells.len() == 1 {
        out.solids.push(vec![0]);
        return Ok(());
    }
    let ns = out.shells.len();
    // Shells must not touch: a vertex of one at a vertex of another (within their tolerances)
    // marks a contact (as where a cavity meets the outer skin along an edge), which no
    // manifold solid has.
    if shell_touch_check() {
        let mut owner: Vec<usize> = vec![usize::MAX; out.verts.len()];
        for (c, sh) in out.shells.iter().enumerate() {
            for &f in sh {
                for w in &out.faces[f].wires {
                    for &(e, _) in w {
                        let ed = &out.edges[e];
                        owner[ed.v0] = c;
                        owner[ed.v1] = c;
                    }
                }
            }
        }
        let vs: Vec<usize> = (0..out.verts.len()).filter(|&v| owner[v] != usize::MAX).collect();
        if let Ok(q) = std::env::var("BZK_DEBUG_NEAR") {
            let q: Vec<f64> = q.split(',').map(|x| x.parse().unwrap()).collect();
            for &v in &vs {
                let d = dist(out.verts[v].p, [q[0], q[1], q[2]]);
                if d < q[3] {
                    eprintln!("near: vert {v} shell {} p {:?} tol {} d {d}", owner[v], out.verts[v].p, out.verts[v].tol);
                }
            }
            for (c, sh) in out.shells.iter().enumerate() {
                eprintln!("near: shell {c} faces {}", sh.len());
            }
        }
        let size = {
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for &v in &vs {
                for k in 0..3 {
                    lo[k] = lo[k].min(out.verts[v].p[k]);
                    hi[k] = hi[k].max(out.verts[v].p[k]);
                }
            }
            dist(lo, hi)
        };
        let mut sorted = vs.clone();
        sorted.sort_by(|&a, &b| out.verts[a].p[0].partial_cmp(&out.verts[b].p[0]).unwrap());
        let maxtol = vs.iter().map(|&v| out.verts[v].tol).fold(0.0, f64::max);
        let reach = 2.0 * maxtol + 1e-7 * size;
        for i in 0..sorted.len() {
            let a = sorted[i];
            for &b in &sorted[i + 1..] {
                if out.verts[b].p[0] - out.verts[a].p[0] > reach {
                    break;
                }
                if owner[a] != owner[b] && dist(out.verts[a].p, out.verts[b].p) <= out.verts[a].tol + out.verts[b].tol + 1e-7 * size {
                    let (pa, pb) = (out.verts[a].p, out.verts[b].p);
                    let free = FREE_PTS.with(|f| f.borrow().iter().any(|q| dist(*q, pa) <= 1e-9 * size.max(1.0) && dist(*q, pb) <= 1e-9 * size.max(1.0)));
                    if free {
                        continue;
                    }
                    return Err("boolean: two shells of the result touch".into());
                }
            }
        }
    }
    // The signs of the shells' volumes, from a mesh: first one four times coarser, which decides
    // where each volume clearly exceeds that mesh's error (within 4 defl of the faces, so 4 defl
    // times the area; with half that again as margin) and no shell is a void (a void's point
    // test needs the fine mesh).
    let shell_vols = |d: f64| -> R<(Vec<f64>, Vec<f64>, Vec<Vec<[P3; 3]>>)> {
        let m = tessellate_labeled(out, d, 0.5, f64::INFINITY, None)?;
        let mut vol = vec![0.0; ns];
        let mut area = vec![0.0; ns];
        let mut tris: Vec<Vec<[P3; 3]>> = vec![Vec::new(); ns];
        for t in 0..m.idx.len() / 3 {
            let c = comp[m.tri_face[t] as usize];
            let q = [m.pos[m.idx[3 * t] as usize], m.pos[m.idx[3 * t + 1] as usize], m.pos[m.idx[3 * t + 2] as usize]];
            vol[c] += dot(q[0], cross(q[1], q[2])) / 6.0;
            area[c] += 0.5 * len(cross(sub(q[1], q[0]), sub(q[2], q[0])));
            tris[c].push(q);
        }
        Ok((vol, area, tris))
    };
    // Shell by shell, first at a deflection set by the size alone, then four times finer, down
    // to four times the level's: a shell whose volume clearly exceeds that mesh's error is
    // settled (a mesh of only the shells not yet settled). Only when all are, with no void, is
    // this used; else the level's meshes below decide as before.
    let size = { let (lo, hi) = crate::gprim::bbox(&out); dist(lo, hi) };
    // Exact signs: the shells' volumes from boundary integrals (gmass), where every face is
    // analytic and every shell's volume is clear of the sum's rounding.
    let mut by_rays = false;
    let exact_signs = if exact_sign_on() {
        let mut vs = Vec::with_capacity(ns);
        for c in 0..ns {
            let mut sum = 0.0;
            let mut abs = 0.0;
            let mut ok = true;
            for &fi in &out.shells[c] {
                match crate::gmass::face_term(out, fi) {
                    Some(t) => {
                        sum += t;
                        abs += t.abs();
                    }
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            // A face without a boundary integral: the shell's orientation by rays.
            if !ok && ray_sign_on() && EXACT_MODE.with(|m| m.get()) {
                let part = shell_part(out, c);
                if let Some(o) = crate::gxsect::RayClass::new(&part, size).and_then(|r| r.outward()) {
                    by_rays = true;
                    vs.push(if o { 1.0 } else { -1.0 });
                    continue;
                }
            }
            if !ok || !(sum > 1e-6 * abs || (void_sign_on() && sum < -1e-6 * abs)) {
                if crate::budget::env_on!("BZK_TIME") {
                    eprintln!("exact signs: shell {c} of {ns}: {} sum {sum:e} abs {abs:e}", if ok { "unclear or negative" } else { "a face not analytic" });
                }
                vs.clear();
                break;
            }
            vs.push(sum / 3.0);
        }
        if by_rays && vs.len() == ns {
            // No volumes then; of shells around each other the inner one has the smaller box,
            // which is all the sizes are used for.
            for (c, v) in vs.iter_mut().enumerate() {
                let mut lo = [f64::INFINITY; 3];
                let mut hi = [f64::NEG_INFINITY; 3];
                for &(e, _) in out.shells[c].iter().flat_map(|&f| out.faces[f].wires.iter().flatten()) {
                    let ed = &out.edges[e];
                    for k in 0..=8 {
                        let q = ed.curve.as_ref().map_or(out.verts[ed.v0].p, |c| c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0));
                        for i in 0..3 {
                            lo[i] = lo[i].min(q[i]);
                            hi[i] = hi[i].max(q[i]);
                        }
                    }
                }
                *v = v.signum() * dist(lo, hi);
            }
        }
        if vs.len() == ns { Some(vs) } else { None }
    } else {
        None
    };
    // Voids by exact signs: the shells around each by ray parity on the exact faces, no mesh.
    if let Some(vs) = exact_signs.as_ref().filter(|vs| vs.iter().any(|&v| v < 0.0)) {
        if let Some(solids) = hosts_by_rays(out, vs, size) {
            out.solids = solids;
            return Ok(());
        }
    }
    // Points of the voids by exact signs: only the shells around them are meshed then, until each
    // of these points is clear of their meshes.
    let voids: Vec<P3> = match &exact_signs {
        Some(vs) => (0..ns).filter(|&c| vs[c] < 0.0).map(|c| out.verts[out.edges[out.faces[out.shells[c][0]].wires[0][0].0].v0].p).collect(),
        None => Vec::new(),
    };
    let early = if exact_signs.is_some() && voids.is_empty() {
        exact_signs.map(|vs| (vs, Vec::<f64>::new(), vec![Vec::new(); ns]))
    } else if coarse_shells() {
        let mut left: Vec<usize> = (0..ns).filter(|&c| exact_signs.as_ref().map_or(true, |vs| vs[c] > 0.0)).collect();
        let mut vol = exact_signs.clone().unwrap_or_else(|| vec![0.0; ns]);
        let mut tris: Vec<Vec<[P3; 3]>> = vec![Vec::new(); ns];
        let mut used = vec![0.0; ns];
        let mut d = 2e-3 * size;
        let mut last = false;
        while !left.is_empty() && !last {
            // The last mesh is the level's own: there every sign is taken, as below.
            if d <= 4.0 * defl {
                d = defl;
                last = true;
            }
            let mut sub_b = GBrep { verts: out.verts.clone(), edges: out.edges.clone(), faces: Vec::new(), shells: Vec::new(), solids: Vec::new() };
            let mut owner: Vec<usize> = Vec::new();
            // Parameter curves are keyed by face index: renumber them for the sub-B-rep.
            let mut new_of = vec![usize::MAX; out.faces.len()];
            for &c in &left {
                for &f in &out.shells[c] {
                    new_of[f] = sub_b.faces.len();
                    sub_b.faces.push(out.faces[f].clone());
                    owner.push(c);
                }
            }
            for e in sub_b.edges.iter_mut() {
                e.pcs.retain(|x| new_of[x.0] != usize::MAX);
                for x in e.pcs.iter_mut() {
                    x.0 = new_of[x.0];
                }
            }
            let tq = std::time::Instant::now();
            // The display mesh is cheaper; where it fails (a boundary crossing itself at this
            // coarse sampling), the labelled one, which resamples such faces.
            // The labelled mesh, as before: its failure on a broken result face is a check (a
            // display mesh let 4058 intersect-turned through invalid). B-spline edges start
            // from 8 samples instead of 64: only this mesh's deflection matters here.
            let mm = if sign_display() {
                crate::tess::with_nurbs_start(8, || tessellate_labeled(&sub_b, d, 0.5, f64::INFINITY, None))
            } else {
                tessellate_labeled(&sub_b, d, 0.5, f64::INFINITY, None)
            };
            let Ok(m) = mm else { break };
            if crate::budget::env_on!("BZK_TIME") {
                eprintln!("shell signs at {d:e}: {} shells {} faces {} triangles {:.2} ms", left.len(), sub_b.faces.len(), m.idx.len() / 3, tq.elapsed().as_secs_f64() * 1e3);
            }
            let mut v = vec![0.0; ns];
            let mut a = vec![0.0; ns];
            let mut ts: Vec<Vec<[P3; 3]>> = vec![Vec::new(); ns];
            for t in 0..m.idx.len() / 3 {
                let c = owner[m.tri_face[t] as usize];
                let q = [m.pos[m.idx[3 * t] as usize], m.pos[m.idx[3 * t + 1] as usize], m.pos[m.idx[3 * t + 2] as usize]];
                v[c] += dot(q[0], cross(q[1], q[2])) / 6.0;
                a[c] += 0.5 * len(cross(sub(q[1], q[0]), sub(q[2], q[0])));
                ts[c].push(q);
            }
            left.retain(|&c| {
                let clear = if exact_signs.is_some() { voids.iter().all(|&p| ts[c].iter().all(|t| point_tri_dist(p, t) > 2.0 * d)) } else { v[c].abs() > 1.5 * a[c] * d };
                if last || clear {
                    if exact_signs.is_none() {
                        vol[c] = v[c];
                    }
                    used[c] = d;
                    tris[c] = std::mem::take(&mut ts[c]);
                    false
                } else {
                    true
                }
            });
            d *= 0.25;
        }
        // A void's point test on these meshes holds where the point is farther from each
        // possible host's mesh than twice its deflection (the faces lie within it).
        let voids_ok = left.is_empty()
            && (0..ns).filter(|&c| vol[c] < 0.0).all(|c| {
                let f = out.shells[c][0];
                let p = out.verts[out.edges[out.faces[f].wires[0][0].0].v0].p;
                (0..ns).filter(|&h| vol[h] > 0.0).all(|h| tris[h].iter().all(|t| point_tri_dist(p, t) > 2.0 * used[h]))
            });
        if voids_ok { Some((vol, Vec::<f64>::new(), tris)) } else { None }
    } else {
        None
    };
    if crate::budget::env_on!("BZK_TIME") {
        eprintln!("assemble: {ns} shells, early sign {}", early.is_some());
    }
    let coarse = early.or_else(|| shell_vols(4.0 * defl).ok().filter(|(v, a, _)| (0..ns).all(|c| v[c] > 6.0 * a[c] * defl)));
    let (vol, _, tris) = match coarse {
        Some(x) => x,
        None => shell_vols(defl)?,
    };
    let mut solid_of = vec![usize::MAX; ns];
    for c in 0..ns {
        if vol[c] > 0.0 {
            solid_of[c] = out.solids.len();
            out.solids.push(vec![c]);
        }
    }
    for c in 0..ns {
        if vol[c] > 0.0 {
            continue;
        }
        // A point of the void: a vertex of its first face's first edge.
        let f = out.shells[c][0];
        let p = out.verts[out.edges[out.faces[f].wires[0][0].0].v0].p;
        let mut host: Option<(f64, usize)> = None;
        for d in 0..ns {
            if vol[d] > 0.0 && inside_tris(&tris[d], p)? && host.map_or(true, |h| vol[d] < h.0) {
                host = Some((vol[d], d));
            }
        }
        let (_, d) = host.ok_or("boolean: a void shell lies in no solid")?;
        out.solids[solid_of[d]].push(c);
    }
    if out.solids.is_empty() {
        return Err("boolean: no shell of positive volume".into());
    }
    Ok(())
}
