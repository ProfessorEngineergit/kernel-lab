//! Small pieces of a leaning outline that shrink to nothing on the way: a rounded or cut corner between
//! two lines gets smaller about one point, its wall ends there in a tip, and above it the two lines'
//! walls meet in a sharp corner. The body is built with sharp corners from the start, and the
//! corner's wall put in up to the tip.

use super::build::*;
use super::seg::*;
use super::{Outline, TOL};
use crate::gbrep::*;
use crate::geom::*;

type R<T> = Result<T, String>;

/// A corner that closes: the loop and the piece, where the lines meet, and the shift and the point at which
/// it does, seen from above.
pub(super) struct Closing {
    l: usize,
    k: usize,
    corner: P3,
    pub at: f64,
    tip: P3,
}

/// The first corner of an outline moved by the shift s that closes on the way.
pub(super) fn first(o: &Outline, s: f64) -> Option<Closing> {
    let z = o.ax.z;
    let mut best: Option<Closing> = None;
    for (l, w) in o.loops().enumerate() {
        let n = w.len();
        for k in 0..n {
            let (p, q) = (&w[(k + n - 1) % n], &w[(k + 1) % n]);
            // Three pieces have to be left.
            if n < 4 || !p.is_line() || !q.is_line() {
                continue;
            }
            let (c, a, b) = (&w[k], w[k].a(), w[k].b());
            let (d, e) = (p.tangents().1, q.tangents().0);
            let sn = dot(cross(d, e), z);
            if sn.abs() < 1e-3 {
                continue;
            }
            // The lines meet beyond p's end and before q's start.
            let x = dot(cross(sub(b, a), e), z) / sn;
            let y = dot(cross(sub(b, a), d), z) / sn;
            if !(x > TOL && y < -TOL) {
                continue;
            }
            let (at, tip) = match &c.c {
                Curve::Circle { ax, r } => {
                    let turn = dot(ax.z, z).signum();
                    let (f, g) = c.tangents();
                    if len(cross(d, f)) > 1e-7 || len(cross(e, g)) > 1e-7 || dot(d, f) < 0.0 || dot(e, g) < 0.0 {
                        continue;
                    }
                    (turn * r, ax.o)
                }
                Curve::Line { d: f, .. } => {
                    let left = |d: P3| cross(z, d);
                    let way = |a: P3, b: P3| mul(add(left(a), left(b)), 1.0 / (1.0 + dot(a, b)));
                    let (v, w) = (way(d, *f), way(*f, e));
                    let shrinks = dot(sub(v, w), *f);
                    if shrinks.abs() < 1e-9 {
                        continue;
                    }
                    let at = dist(a, b) / shrinks;
                    (at, madd(a, v, at))
                }
                _ => continue,
            };
            if at * s > 0.0 && at.abs() < s.abs() && best.as_ref().is_none_or(|x| at.abs() < x.at.abs()) {
                best = Some(Closing { l, k, corner: madd(a, d, x), at, tip });
            }
        }
    }
    best
}

impl Closing {
    fn piece<'a>(&self, o: &'a Outline) -> &'a Piece {
        &o.loops().nth(self.l).unwrap()[self.k]
    }

    /// The outline with a sharp corner in its place.
    pub fn sharp(&self, o: &Outline) -> Outline {
        let mut out = o.clone();
        let w = out.shapes.iter_mut().flatten().nth(self.l).unwrap();
        let n = w.len();
        let (i, j) = ((self.k + n - 1) % n, (self.k + 1) % n);
        w[i] = Piece::line(w[i].a(), self.corner);
        w[j] = Piece::line(self.corner, w[j].b());
        w.remove(self.k);
        out
    }

    /// What the corner's wall changes in the volume, `h` the height for which the outline moves by s: the part
    /// between it and the sharp corner is a cone, or a pyramid, over its section at the start.
    pub fn volume(&self, o: &Outline, h: f64, s: f64) -> f64 {
        let (c, z) = (self.piece(o), o.ax.z);
        let (a, b) = (sub(c.a(), self.corner), sub(c.b(), self.corner));
        let bow = match &c.c {
            Curve::Circle { ax, r } => {
                let t = (c.t1 - c.t0) * dot(ax.z, z).signum();
                0.5 * r * r * (t - t.sin())
            }
            _ => 0.0,
        };
        (0.5 * dot(cross(a, b), z) + bow) * self.at / s * h / 3.0
    }

    /// Puts the wall into the solid made of the outline with the sharp corner.
    pub fn put(&self, g: &mut GBrep, o: &Outline, h: f64, s: f64) -> R<()> {
        const NOT: &str = "taper: a corner that closes on the way does not fit";
        let (c, z) = (self.piece(o), o.ax.z);
        let up = self.at / s * h;
        let tip = madd(self.tip, z, up);
        let v = g.verts.iter().position(|x| dist(x.p, self.corner) < TOL).ok_or(NOT)?;
        let at: Vec<usize> = (0..g.edges.len()).filter(|&e| g.edges[e].v0 == v || g.edges[e].v1 == v).collect();
        let [_, _, _] = at[..] else { return Err(NOT.into()) };
        let other = |e: usize| g.verts[if g.edges[e].v0 == v { g.edges[e].v1 } else { g.edges[e].v0 }].p;
        let high = |e: usize| dot(sub(other(e), self.corner), z);
        let post = *at.iter().find(|&&e| high(e) > TOL).ok_or(NOT)?;
        let low: Vec<usize> = at.iter().copied().filter(|&e| e != post).collect();
        let place = |e: usize, p: P3| match &g.edges[e].curve {
            Some(Curve::Line { p: o, d }) => {
                let t = dot(sub(p, *o), *d);
                let ed = &g.edges[e];
                (dist(madd(*o, *d, t), p) < 10.0 * TOL && t > ed.t0 + TOL && t < ed.t1 - TOL).then_some(t)
            }
            _ => None,
        };
        // Which of the two lines each end of the piece lies on.
        let (pa, pb) = (c.a(), c.b());
        let (ea, ta) = low.iter().find_map(|&e| Some((e, place(e, pa)?))).ok_or(NOT)?;
        let (eb, tb) = low.iter().find_map(|&e| Some((e, place(e, pb)?))).ok_or(NOT)?;
        let tp = place(post, tip).ok_or(NOT)?;
        if ea == eb {
            return Err(NOT.into());
        }
        let nv = g.verts.len();
        let (va, vb) = (nv, nv + 1);
        g.verts.extend([pa, pb].map(|p| GVert { p, tol: TOL }));
        // The sharp corner's vertex goes up to the tip.
        g.verts[v].p = tip;
        for (e, t, to) in [(ea, ta, va), (eb, tb, vb), (post, tp, v)] {
            let ed = &mut g.edges[e];
            if ed.v0 == v {
                (ed.v0, ed.t0) = (to, t);
            } else {
                (ed.v1, ed.t1) = (to, t);
            }
        }
        let f = g.faces.len();
        let edge = |p: Piece, v0: usize, v1: usize, pc: Option<PCurve>| GEdge { curve: Some(p.c), t0: p.t0, t1: p.t1, v0, v1, tol: TOL, pcs: pc.into_iter().map(|x| (f, x, None)).collect() };
        let ne = g.edges.len();
        let (foot, left, right) = (ne, ne + 1, ne + 2);
        let out;
        let surf = match &c.c {
            Curve::Circle { ax, r } => {
                let turn = dot(ax.z, z).signum();
                let half = -(s / h).atan();
                let (dv, l) = (turn / half.cos(), dist(pa, tip));
                let surf = Surface::Cone(*ax, *r, half);
                g.edges.push(edge(c.clone(), va, vb, Some(iso_v(0.0, 1.0, 0.0))));
                g.edges.push(edge(Piece::line(pa, tip), va, v, Some(iso_u(c.t0, 0.0, dv * up / l))));
                g.edges.push(edge(Piece::line(pb, tip), vb, v, Some(iso_u(c.t1, 0.0, dv * up / l))));
                g.edges.push(GEdge { curve: None, t0: c.t0, t1: c.t1, v0: v, v1: v, tol: TOL, pcs: vec![(f, iso_v(0.0, 1.0, dv * up), None)].into() });
                // Away from the material, which lies to the left.
                out = mul(cross(z, c.c.d1(0.5 * (c.t0 + c.t1)).1), -1.0);
                surf
            }
            _ => {
                out = mul(cross(z, sub(pb, pa)), -1.0);
                g.edges.push(edge(c.clone(), va, vb, None));
                g.edges.push(edge(Piece::line(pa, tip), va, v, None));
                g.edges.push(edge(Piece::line(pb, tip), vb, v, None));
                let mut n = unit(cross(sub(pb, pa), sub(tip, pa)));
                if dot(n, out) < 0.0 {
                    n = mul(n, -1.0);
                }
                plane(pa, n, sub(pb, pa)).surf
            }
        };
        let uv = match &surf {
            Surface::Cone(..) => [0.5 * (c.t0 + c.t1), 0.0],
            _ => [0.0; 2],
        };
        let rev = dot(surf.normal(uv[0], uv[1]), out) < 0.0;
        // Between the two edges that parted at the corner every face gets the new one.
        let mut ways = [None; 3];
        for (i, (new, x, y)) in [(foot, ea, eb), (left, ea, post), (right, eb, post)].into_iter().enumerate() {
            for q in &mut g.faces {
                let turned = q.rev;
                for w in &mut q.wires {
                    let n = w.len();
                    let Some(j) = (0..n).find(|&j| [(x, y), (y, x)].contains(&(w[j].0, w[(j + 1) % n].0))) else { continue };
                    // Where the first of the two ends the new one starts.
                    let ed = &g.edges[w[j].0];
                    let from = if w[j].1 { ed.v1 } else { ed.v0 };
                    let fw = from == g.edges[new].v0;
                    if !fw && from != g.edges[new].v1 || ways[i].is_some() {
                        return Err(NOT.into());
                    }
                    w.insert(j + 1, (new, fw));
                    ways[i] = Some(fw != turned);
                    break;
                }
            }
        }
        let [Some(a), Some(b), Some(d)] = ways else { return Err(NOT.into()) };
        // The new face runs through them the other way: along the foot, up one side, down the other.
        let on = |x: bool| !x != rev;
        if on(a) == on(b) || on(a) != on(d) {
            return Err(NOT.into());
        }
        let peak = matches!(surf, Surface::Cone(..)).then_some((ne + 3, false));
        let wire: Vec<(usize, bool)> = [Some((foot, true)), Some((right, true)), peak, Some((left, false))].into_iter().flatten().collect();
        let wire = if on(a) { wire } else { wire.into_iter().rev().map(|(e, w)| (e, !w)).collect() };
        let shell = g.shells.iter().position(|s| s.iter().any(|&q| g.faces[q].wires.iter().flatten().any(|u| u.0 == ea))).ok_or(NOT)?;
        g.faces.push(GFace { surf, rev, wires: vec![wire].into(), tol: TOL, tag: 0 });
        g.shells[shell].push(f);
        Ok(())
    }
}
