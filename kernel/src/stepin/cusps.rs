//! Neighbours in a loop that leave their vertex the same way and cross once more beside it: up to
//! there they are one line within the file's error, and the loop's sliver between them lies the
//! wrong way round. The line becomes one edge, between the faces on the other sides of the two.
use super::*;

pub(super) fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_CUSP_ZIP").is_none())
}

/// How far the file's curves may be apart up to such a crossing.
const WIDEST: f64 = 2e-3;

/// A curve run from one of its ends to the other.
struct Ray<'a> {
    c: &'a Curve,
    t: f64,
    dt: f64,
}

impl Ray<'_> {
    fn new(ed: &GEdge, end: bool) -> Option<Ray<'_>> {
        let c = ed.curve.as_ref()?;
        Some(if end { Ray { c, t: ed.t1, dt: ed.t0 - ed.t1 } } else { Ray { c, t: ed.t0, dt: ed.t1 - ed.t0 } })
    }
    fn at(&self, x: f64) -> P3 {
        self.c.at(self.t + self.dt * x)
    }
    fn dir(&self, x: f64) -> P3 {
        mul(self.c.d1(self.t + self.dt * x).1, self.dt.signum())
    }
}

fn same_way(a: &Ray, b: &Ray) -> bool {
    let (da, db) = (a.dir(0.0), b.dir(0.0));
    let l = len(da) * len(db);
    l > 0.0 && dot(da, db) > 0.99 * l
}

/// The last place where two curves from a common start cross near it: the parts of the whole way on
/// both. `n`: normal of the face there.
fn crossing(a: &Ray, b: &Ray, n: P3) -> Option<(f64, f64)> {
    // The point of b nearest a's at x, and how far to the left of b that lies.
    let side = |x: f64, near: f64| -> (f64, f64) {
        let p = a.at(x);
        let y = (b.c.project(p, Some(b.t + b.dt * near)) - b.t) / b.dt;
        let d = sub(p, b.at(y));
        (y, len(d) * dot(cross(b.dir(y), d), n).signum())
    };
    // Growing steps: the crossing may lie anywhere between the resolution and half the curve.
    let mut last: Option<(f64, f64, f64)> = None;
    let mut found = None;
    let (mut x, mut y) = (1e-5, 0.0f64);
    while x < 0.5 {
        let g;
        (y, g) = side(x, y.max(0.0));
        if y > 0.9 || !(g.abs() <= WIDEST) {
            break;
        }
        // (The curves miss their vertex by the file's error: one may start behind the other.)
        if y > 0.0 && g.abs() > 1e-9 {
            if let Some((x0, y0, g0)) = last {
                if (g0 > 0.0) != (g > 0.0) {
                    found = Some((x0, x, y0, g0 > 0.0));
                }
            }
            last = Some((x, y, g));
        }
        x *= 1.1;
    }
    let (mut lo, mut hi, near, left) = found?;
    for _ in 0..50 {
        let m = 0.5 * (lo + hi);
        if (side(m, near).1 > 0.0) == left { lo = m } else { hi = m }
    }
    Some((hi, side(hi, near).0))
}

/// The widest gap between a curve up to part x of its way and the straight line there.
fn sagitta(a: &Ray, x: f64) -> f64 {
    let p = a.at(0.0);
    let d = sub(a.at(x), p);
    let l = len(d);
    (1..8).map(|i| len(cross(sub(a.at(x * i as f64 / 8.0), p), d)) / l).fold(0.0, f64::max)
}

impl Imp<'_> {
    /// Edges that have shrunk to less than their vertices are sure of leave their loops, and the two
    /// vertices are one.
    pub(super) fn drop_specks(&mut self) {
        for e in 0..self.b.edges.len() {
            let ed = &self.b.edges[e];
            let Some(c) = &ed.curve else { continue };
            let (v0, v1) = (ed.v0, ed.v1);
            let p = self.b.verts[v0].p;
            let near = |q: P3| dist(q, p) <= 1e-7;
            if v0 == v1 || !near(self.b.verts[v1].p) || !(0..=8).all(|i| near(c.at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / 8.0))) {
                continue;
            }
            if self.b.faces.iter().flat_map(|f| &f.wires).any(|w| w.len() < 3 && w.iter().any(|u| u.0 == e)) {
                continue;
            }
            self.join_vertices(v0, v1);
            self.b.faces.iter_mut().flat_map(|f| &mut f.wires).for_each(|w| w.retain(|u| u.0 != e));
        }
    }

    pub(super) fn zip_cusps(&mut self) {
        for fi in 0..self.b.faces.len() {
            for wi in 0..self.b.faces[fi].wires.len() {
                let mut i = 0;
                while i < self.b.faces[fi].wires[wi].len() {
                    if !self.zip_cusp(fi, wi, i) {
                        i += 1;
                    }
                }
            }
        }
    }

    fn uses(&self, e: usize) -> Vec<usize> {
        let mut out = Vec::new();
        for (fi, f) in self.b.faces.iter().enumerate() {
            out.extend(f.wires.iter().flatten().filter(|u| u.0 == e).map(|_| fi));
        }
        out
    }

    /// The use at place i of the loop and the one before it.
    fn zip_cusp(&mut self, fi: usize, wi: usize, i: usize) -> bool {
        let w = &self.b.faces[fi].wires[wi];
        if w.len() < 3 {
            return false;
        }
        let ((e0, f0), (e1, f1)) = (w[(i + w.len() - 1) % w.len()], w[i]);
        if e0 == e1 {
            return false;
        }
        let (a, b) = (&self.b.edges[e0], &self.b.edges[e1]);
        let (Some(ra), Some(rb)) = (Ray::new(a, f0), Ray::new(b, !f1)) else { return false };
        let v = if f1 { b.v0 } else { b.v1 };
        if !same_way(&ra, &rb) || a.v0 == a.v1 || b.v0 == b.v1 || v != (if f0 { a.v1 } else { a.v0 }) {
            return false;
        }
        let surf = &self.b.faces[fi].surf;
        let uv = surf.invert(ra.at(0.01), None);
        let (_, su, sv) = surf.d1(uv[0], uv[1]);
        let Some((xa, xb)) = crossing(&ra, &rb, cross(su, sv)) else { return false };
        // The vertex covers it, or both edges do if they are straight as far as they are sure.
        let p = ra.at(xa);
        if dist(p, self.b.verts[v].p) <= self.b.verts[v].tol.max(a.tol).max(b.tol) || (sagitta(&ra, xa) <= a.tol && sagitta(&rb, xb) <= b.tol) {
            return false;
        }
        let (ta, tb) = (ra.t + ra.dt * xa, rb.t + rb.dt * xb);
        // The faces on the other sides: two, and others than this.
        let other = |me: &Self, e: usize| -> Option<usize> {
            match me.uses(e)[..] {
                [x, y] if x != y => Some(if x == fi { y } else { x }),
                _ => None,
            }
        };
        let (fa, fb) = (other(self, e0), other(self, e1));
        if std::env::var_os("BZK_DEBUG").is_some() {
            eprintln!("cusp: face {fi} edges {e0} {e1} cross {:e} from their vertex; beside them {fa:?} {fb:?}", dist(p, self.b.verts[v].p));
        }
        let (Some(fa), Some(fb)) = (fa, fb) else { return false };
        if fa == fb {
            return false;
        }
        // The stretch, as the first edge has it, on the second one's other face.
        let (cb, mid) = (self.b.edges[e1].clone(), rb.t + 0.5 * rb.dt * xb);
        let ca = a.curve.clone().unwrap();
        let (t0, t1) = (ra.t.min(ta), ra.t.max(ta));
        let sb = &self.b.faces[fb].surf;
        let old = cb.pcs.iter().find(|x| x.0 == fb).map(|x| x.1.at(mid));
        let (pc, dev) = rim::fit(&ca, t0, t1, sb, self.tol, old);
        if !(dev <= 1.5 * WIDEST) {
            return false;
        }
        let pc = match old {
            Some(q) => {
                let at = pc.at(0.5 * (t0 + t1));
                let by = |d: f64, per: Option<f64>| per.map_or(0.0, |p| p * (d / p).round());
                pc.shifted(by(q[0] - at[0], sb.uperiod()), by(q[1] - at[1], sb.vperiod()))
            }
            None => pc,
        };
        self.b.verts.push(GVert { p, tol: 1e-7 });
        let x = self.b.verts.len() - 1;
        let sa = self.part(e0, ta, x, !f0);
        let sb = self.part(e1, tb, x, f1);
        // Both stretches meet in the vertex and leave this loop; the first takes the second's place.
        for w in &mut self.b.faces[fi].wires {
            w.retain(|u| u.0 != sa && u.0 != sb);
        }
        let from = |ed: &GEdge| ed.v0 == v;
        let same = from(&self.b.edges[sa]) == from(&self.b.edges[sb]);
        for u in self.b.faces[fb].wires.iter_mut().flatten().filter(|u| u.0 == sb) {
            *u = (sa, u.1 == same);
        }
        let tol = self.b.edges[sb].tol;
        let ed = &mut self.b.edges[sa];
        ed.tol = ed.tol.max(tol).max(1.5 * dev);
        ed.pcs.retain(|x| x.0 != fi);
        ed.pcs.push((fb, pc, None));
        true
    }

    /// Splits an edge at t, in vertex x, and returns the part at its first end or at its last; the
    /// rest keeps the number.
    fn part(&mut self, e: usize, t: f64, x: usize, first: bool) -> usize {
        let n = self.b.edges.len();
        let mut cut = self.b.edges[e].clone();
        let ed = &mut self.b.edges[e];
        if first {
            (cut.t1, cut.v1) = (t, x);
            (ed.t0, ed.v0) = (t, x);
        } else {
            (cut.t0, cut.v0) = (t, x);
            (ed.t1, ed.v1) = (t, x);
        }
        self.b.edges.push(cut);
        for w in self.b.faces.iter_mut().flat_map(|f| &mut f.wires) {
            if let Some(k) = w.iter().position(|u| u.0 == e) {
                // (Forwards the first part comes first.)
                let fw = w[k].1;
                w.insert(if first == fw { k } else { k + 1 }, (n, fw));
            }
        }
        n
    }
}
