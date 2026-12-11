//! Polyhedral solids as face lists, and booleans by 2D overlay of each face with the other solid's
//! cross-section in that face's plane (shifted a hair to each side to sort out coplanar contact).

use i_overlay::core::fill_rule::FillRule;
use i_overlay::core::overlay_rule::OverlayRule;
use i_overlay::float::scale::FixedScaleFloatOverlay;

thread_local! {
    /// The snapping grid of the current boolean: one scale for every face of it, set from the size
    /// of both operands so coordinates fit 32-bit integers (fast, also in WebAssembly).
    static GRID_SCALE: std::cell::Cell<f64> = const { std::cell::Cell::new(1e6) };
}

fn ov(a: &Vec<Vec<P2>>, b: &Vec<Vec<P2>>, rule: OverlayRule) -> Vec<Vec<Vec<P2>>> {
    let scale = GRID_SCALE.with(|g| g.get());
    a.overlay_with_fixed_scale_as::<i64>(b, rule, FillRule::EvenOdd, scale).unwrap_or_default()
}

pub type P3 = [f64; 3];
type P2 = [f64; 2];

#[inline]
pub fn sub(a: P3, b: P3) -> P3 { [a[0] - b[0], a[1] - b[1], a[2] - b[2]] }
#[inline]
pub fn add(a: P3, b: P3) -> P3 { [a[0] + b[0], a[1] + b[1], a[2] + b[2]] }
#[inline]
pub fn mul(a: P3, s: f64) -> P3 { [a[0] * s, a[1] * s, a[2] * s] }
#[inline]
pub fn dot(a: P3, b: P3) -> f64 { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] }
#[inline]
pub fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
#[inline]
pub fn unit(a: P3) -> P3 { mul(a, 1.0 / dot(a, a).sqrt()) }

/// A planar face: outward unit normal `n`, plane n·x + d = 0, loops (first outer, CCW about n).
#[derive(Clone, Debug)]
pub struct Face {
    pub n: P3,
    pub d: f64,
    pub loops: Vec<Vec<P3>>,
}

#[derive(Clone, Debug, Default)]
pub struct Solid {
    pub faces: Vec<Face>,
}

/// An orthonormal frame on a plane.
#[derive(Clone, Copy)]
struct Frame {
    o: P3,
    u: P3,
    v: P3,
}

impl Frame {
    fn of(n: P3, d: f64) -> Frame {
        let helper = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let u = unit(cross(helper, n));
        let v = cross(n, u);
        Frame { o: mul(n, -d), u, v }
    }
    fn to2(&self, p: P3) -> P2 {
        let q = sub(p, self.o);
        [dot(q, self.u), dot(q, self.v)]
    }
    fn to3(&self, q: P2) -> P3 { add(self.o, add(mul(self.u, q[0]), mul(self.v, q[1]))) }
}

impl Face {
    pub fn from_loops(loops: Vec<Vec<P3>>) -> Face {
        // Newell normal of the outer loop.
        let l = &loops[0];
        let mut n = [0.0; 3];
        for i in 0..l.len() {
            let a = l[i];
            let b = l[(i + 1) % l.len()];
            n[0] += (a[1] - b[1]) * (a[2] + b[2]);
            n[1] += (a[2] - b[2]) * (a[0] + b[0]);
            n[2] += (a[0] - b[0]) * (a[1] + b[1]);
        }
        let n = unit(n);
        let mut c = [0.0; 3];
        for p in l {
            c = add(c, *p);
        }
        c = mul(c, 1.0 / l.len() as f64);
        Face { n, d: -dot(n, c), loops }
    }
}

impl Solid {
    pub fn bbox(&self) -> (P3, P3) {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for f in &self.faces {
            for l in &f.loops {
                for p in l {
                    for k in 0..3 {
                        lo[k] = lo[k].min(p[k]);
                        hi[k] = hi[k].max(p[k]);
                    }
                }
            }
        }
        (lo, hi)
    }

    pub fn boxed(a: P3, b: P3) -> Solid {
        let (x0, y0, z0) = (a[0].min(b[0]), a[1].min(b[1]), a[2].min(b[2]));
        let (x1, y1, z1) = (a[0].max(b[0]), a[1].max(b[1]), a[2].max(b[2]));
        let base = vec![[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0]];
        extrude(&[base], [0.0, 0.0, z1 - z0])
    }

    pub fn map(&self, f: impl Fn(P3) -> P3, flip: bool) -> Solid {
        Solid {
            faces: self
                .faces
                .iter()
                .map(|fc| {
                    let loops: Vec<Vec<P3>> = fc
                        .loops
                        .iter()
                        .map(|l| {
                            let mut m: Vec<P3> = l.iter().map(|p| f(*p)).collect();
                            if flip {
                                m.reverse();
                            }
                            m
                        })
                        .collect();
                    Face::from_loops(loops)
                })
                .collect(),
        }
    }

    pub fn reversed(&self) -> Solid {
        Solid {
            faces: self
                .faces
                .iter()
                .map(|f| Face {
                    n: mul(f.n, -1.0),
                    d: -f.d,
                    loops: f.loops.iter().map(|l| l.iter().rev().cloned().collect()).collect(),
                })
                .collect(),
        }
    }
}

/// Extrudes planar loops (outer CCW about the direction, holes CW) along `dir`.
pub fn extrude(loops: &[Vec<P3>], dir: P3) -> Solid {
    let mut faces = Vec::new();
    // Orient: outer loop must be CCW about dir.
    let probe = Face::from_loops(vec![loops[0].clone()]);
    let flip = dot(probe.n, dir) < 0.0;
    let loops: Vec<Vec<P3>> = loops
        .iter()
        .map(|l| if flip { l.iter().rev().cloned().collect() } else { l.clone() })
        .collect();
    let top: Vec<Vec<P3>> = loops.iter().map(|l| l.iter().map(|p| add(*p, dir)).collect()).collect();
    let bottom: Vec<Vec<P3>> = loops.iter().map(|l| l.iter().rev().cloned().collect()).collect();
    faces.push(Face::from_loops(bottom));
    faces.push(Face::from_loops(top));
    for l in &loops {
        for i in 0..l.len() {
            let a = l[i];
            let b = l[(i + 1) % l.len()];
            faces.push(Face::from_loops(vec![vec![a, b, add(b, dir), add(a, dir)]]));
        }
    }
    Solid { faces }
}

/// Cross-section of `s` by the plane n·x + d = 0, as closed polylines in `fr` coordinates.
/// A vertex exactly on the plane counts as on the positive side, the same way from every face,
/// so the pieces from neighbouring faces meet exactly.
fn section(s: &Solid, n: P3, d: f64, fr: &Frame) -> Vec<Vec<P2>> {
    let mut segs: Vec<(P3, P3)> = Vec::new();
    let edge_point = |a: P3, b: P3, sa: f64, sb: f64| -> P3 {
        // Canonical order so both faces sharing the edge get the same bits.
        let (a, b, sa, sb) = if a < b { (a, b, sa, sb) } else { (b, a, sb, sa) };
        let t = sa / (sa - sb);
        add(a, mul(sub(b, a), t))
    };
    for f in &s.faces {
        // Parallel faces give no crossing line (contact is handled by the shifted planes).
        let dir = cross(n, f.n);
        if dot(dir, dir) < 1e-24 {
            continue;
        }
        let mut pts: Vec<(f64, P3)> = Vec::new();
        for l in &f.loops {
            for i in 0..l.len() {
                let a = l[i];
                let b = l[(i + 1) % l.len()];
                let sa = dot(n, a) + d;
                let sb = dot(n, b) + d;
                if (sa >= 0.0) != (sb >= 0.0) {
                    let p = edge_point(a, b, sa, sb);
                    pts.push((dot(p, dir), p));
                }
            }
        }
        pts.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
        for c in pts.chunks(2) {
            if c.len() == 2 {
                segs.push((c[0].1, c[1].1));
            }
        }
    }
    // Chain segments into loops by exact endpoint equality.
    let key = |p: P3| (p[0].to_bits(), p[1].to_bits(), p[2].to_bits());
    let mut adj: crate::fxhash::FxMap<(u64, u64, u64), Vec<usize>> = Default::default();
    for (i, (a, b)) in segs.iter().enumerate() {
        adj.entry(key(*a)).or_default().push(i);
        adj.entry(key(*b)).or_default().push(i);
    }
    let mut used = vec![false; segs.len()];
    let mut out = Vec::new();
    for start in 0..segs.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let mut poly = vec![fr.to2(segs[start].0)];
        let mut cur = segs[start].1;
        loop {
            poly.push(fr.to2(cur));
            let next = adj.get(&key(cur)).and_then(|v| v.iter().find(|&&j| !used[j]).copied());
            match next {
                Some(j) => {
                    used[j] = true;
                    cur = if key(segs[j].0) == key(cur) { segs[j].1 } else { segs[j].0 };
                }
                None => break,
            }
        }
        poly.pop();
        if poly.len() >= 3 {
            out.push(poly);
        }
    }
    out
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Op {
    Fuse,
    Cut,
    Common,
}

/// Region of face `f` kept against solid `other`.
/// `rule`: which region relative to the other solid's sections `inn` (just behind f) and `out`
/// (just in front of f): see `boolean`.
#[derive(Clone, Copy)]
enum Keep {
    NotOut,    // f − S_out      (fuse, A side)
    In,        // f ∩ S_in       (common, A side)
    NotIn,     // f − S_in       (cut, A side)
    Neither,   // f − (S_in ∪ S_out)   (fuse, B side)
    Both,      // f ∩ S_in ∩ S_out     (common/cut, B side)
}

fn clip_face(f: &Face, other: &Solid, keep: Keep, delta: f64, obox: &(P3, P3)) -> Vec<Face> {
    // A face away from the other solid's box is wholly outside it.
    let (olo, ohi) = obox;
    let mut away = false;
    for k in 0..3 {
        let (mut a, mut b) = (f64::INFINITY, f64::NEG_INFINITY);
        for p in &f.loops[0] {
            a = a.min(p[k]);
            b = b.max(p[k]);
        }
        if a > ohi[k] + 2.0 * delta || b < olo[k] - 2.0 * delta {
            away = true;
        }
    }
    if away {
        return match keep {
            Keep::NotOut | Keep::NotIn | Keep::Neither => vec![f.clone()],
            Keep::In | Keep::Both => vec![],
        };
    }
    let fr = Frame::of(f.n, f.d);
    let subj: Vec<Vec<P2>> = f.loops.iter().map(|l| l.iter().map(|p| fr.to2(*p)).collect()).collect();
    // Quick reject: plane misses the other solid's box (inflated by delta).
    let (lo, hi) = obox;
    let mut smin = f64::INFINITY;
    let mut smax = f64::NEG_INFINITY;
    for i in 0..8 {
        let c = [if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] }];
        let s = dot(f.n, c) + f.d;
        smin = smin.min(s);
        smax = smax.max(s);
    }
    let misses = smin > 2.0 * delta || smax < -2.0 * delta;
    let (s_in, s_out) = if misses {
        (vec![], vec![])
    } else {
        (section(other, f.n, f.d + delta, &fr), section(other, f.n, f.d - delta, &fr))
    };
    let region: Vec<Vec<Vec<P2>>> = match keep {
        Keep::NotOut => overlay(&subj, &s_out, OverlayRule::Difference),
        Keep::In => overlay(&subj, &s_in, OverlayRule::Intersect),
        Keep::NotIn => overlay(&subj, &s_in, OverlayRule::Difference),
        Keep::Neither => {
            let u = union2(&s_in, &s_out);
            overlay(&subj, &u, OverlayRule::Difference)
        }
        Keep::Both => {
            let i = inter2(&s_in, &s_out);
            overlay(&subj, &i, OverlayRule::Intersect)
        }
    };
    region
        .into_iter()
        .map(|shape| {
            let loops: Vec<Vec<P3>> = shape.into_iter().map(|c| c.into_iter().map(|q| fr.to3(q)).collect()).collect();
            Face { n: f.n, d: f.d, loops }
        })
        .collect()
}

fn flatten(s: &[Vec<Vec<P2>>]) -> Vec<Vec<P2>> { s.iter().flat_map(|x| x.iter().cloned()).collect() }

fn union2(a: &[Vec<P2>], b: &[Vec<P2>]) -> Vec<Vec<P2>> {
    if a.is_empty() { return b.to_vec(); }
    if b.is_empty() { return a.to_vec(); }
    flatten(&ov(&a.to_vec(), &b.to_vec(), OverlayRule::Union))
}
fn inter2(a: &[Vec<P2>], b: &[Vec<P2>]) -> Vec<Vec<P2>> {
    if a.is_empty() || b.is_empty() { return vec![]; }
    flatten(&ov(&a.to_vec(), &b.to_vec(), OverlayRule::Intersect))
}

fn overlay(subj: &[Vec<P2>], clip: &[Vec<P2>], rule: OverlayRule) -> Vec<Vec<Vec<P2>>> {
    if clip.is_empty() {
        return match rule {
            OverlayRule::Intersect => vec![],
            _ => ov(&subj.to_vec(), &Vec::new(), OverlayRule::Subject),
        };
    }
    ov(&subj.to_vec(), &clip.to_vec(), rule)
}

/// A op B as faces (not yet a B-rep; see brep::assemble).
pub fn boolean(a: &Solid, b: &Solid, op: Op) -> Vec<Face> {
    let ba = a.bbox();
    let bb = b.bbox();
    let size = (0..3).map(|k| (ba.1[k] - ba.0[k]).max(bb.1[k] - bb.0[k]).abs()).fold(0.0, f64::max);
    let delta = 1e-12 * size.max(1.0) * 0.7310585786300049;
    // Coordinates in a face frame stay within ~2 x the extent of both operands from the origin.
    let reach = (0..3).map(|k| ba.0[k].abs().max(ba.1[k].abs()).max(bb.0[k].abs()).max(bb.1[k].abs())).fold(size, f64::max);
    let _ = reach;
    let scale = 1e8; // 10 nm grid, 64-bit coordinates (a 32-bit grid lost 1e-7 mm: results.md)
    GRID_SCALE.with(|g| g.set(scale));
    let (ka, kb, flip_b) = match op {
        Op::Fuse => (Keep::NotOut, Keep::Neither, false),
        Op::Common => (Keep::In, Keep::Both, false),
        Op::Cut => (Keep::NotIn, Keep::Both, true),
    };
    let mut out = Vec::new();
    for f in &a.faces {
        out.extend(clip_face(f, b, ka, delta, &bb));
    }
    for f in &b.faces {
        for g in clip_face(f, a, kb, delta, &ba) {
            if flip_b {
                out.push(Face { n: mul(g.n, -1.0), d: -g.d, loops: g.loops.into_iter().map(|l| l.into_iter().rev().collect()).collect() });
            } else {
                out.push(g);
            }
        }
    }
    out
}

/// Cross-section of a solid by the plane n·x + d = 0, as 2D polygons in the frame (o, u, v).
pub fn section_at(s: &Solid, n: P3, d: f64, o: P3, u: P3, v: P3) -> Vec<Vec<P2>> { section(s, n, d, &Frame { o, u, v }) }
