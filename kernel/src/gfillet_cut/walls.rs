//! Walls that stand on a face beside the blended edge, within the blend's reach, and go on to the
//! face's border: a rib, a step, the root of a larger boss. What the blend takes away ends at them, as
//! if they went on downwards: the solid under their foot stays.
//!
//! The walls' surfaces divide the body. Beside each foot edge one side of it lies under the wall and
//! one under the free face, which tells the pieces that stay in the solid from those taken away.

use super::*;
use crate::gfill::{cut_to, Side};

/// The faces that stand on those beside the edge: the foot edge, the face it lies in, the wall.
pub(super) type Walls = Vec<(usize, usize, usize)>;

pub(super) fn on() -> bool {
    !crate::budget::env_on!("BZK_NO_BLEND_WALLS")
}

/// The wall at an edge in the way of a convex blend, if it is one.
pub(super) fn wall(g: &GBrep, f: usize, e: usize) -> Option<(usize, usize, usize)> {
    if !on() || crate::gfillet::inner_edge(g, e) != Some(true) || crate::gfillet::smooth_edge(g, e) {
        return None;
    }
    let mut us = (0..g.faces.len()).filter(|&w| w != f && g.faces[w].wires.iter().flatten().any(|u| u.0 == e));
    let w = us.next()?;
    matches!(g.faces[w].surf, Surface::Plane(_) | Surface::Cyl(..) | Surface::Cone(..) | Surface::Sphere(..)).then_some((e, f, w))
}

/// The body without what lies under the walls.
pub(super) fn keep(body: GBrep, g: &GBrep, walls: &Walls, size: f64, run: Option<&Along>) -> R<GBrep> {
    let (lo, hi) = whole(&body);
    let (c, reach) = (mul(add(lo, hi), 0.5), dist(lo, hi));
    // Points a little into the body at both sides of the foot edges: whether the wall is above.
    let eps = 1e-3 * size;
    // (With the place each belongs to, and whether it is the nearer one of two there.)
    let mut probes: Vec<(P3, bool, usize, bool)> = Vec::new();
    let mut place = 0;
    let mut sides: Vec<Side> = Vec::new();
    for &(e, f, w) in walls {
        let ed = &g.edges[e];
        let cu = ed.curve.as_ref().ok_or("a wall at a pole")?;
        // (A long edge may reach under the blend with a short part of it only.)
        let long = (0..16).map(|k| dist(cu.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0), cu.at(ed.t0 + (ed.t1 - ed.t0) * (k + 1) as f64 / 16.0))).sum::<f64>();
        let n = ((32.0 * long / size).ceil() as usize).clamp(64, 4096);
        let ends = if ed.v0 == ed.v1 { vec![] } else { vec![cu.at(ed.t0), cu.at(ed.t1)] };
        let near_ends = (1..=8).flat_map(|k| { let x = 0.5f64.powi(k) / n as f64; [x, 1.0 - x] });
        for x in (1..n).map(|k| k as f64 / n as f64).chain(near_ends) {
            let p = cu.at(ed.t0 + (ed.t1 - ed.t0) * x);
            if (0..3).any(|i| p[i] < lo[i] - size || p[i] > hi[i] + size) {
                continue;
            }
            let (Some(nf), Some(nw)) = (crate::gfillet_chain::out_n(g, f, p), crate::gfillet_chain::out_n(g, w, p)) else { return Err("a wall without a normal".into()) };
            // Along the face, away from the wall.
            let m = sub(nw, mul(nf, dot(nw, nf)));
            if !(len(m) > 0.05) {
                return Err("a wall that hardly stands up".into());
            }
            // (The blend begins with no depth.)
            place += 1;
            for (eps, nearer) in [(eps, false), (0.1 * eps, true)] {
                // (Beside a corner the next wall is as near.)
                if ends.iter().any(|&o| dist(o, p) < 10.0 * eps) {
                    continue;
                }
                let q = madd(p, nf, -eps);
                probes.push((madd(q, unit(m), eps), false, place, nearer));
                probes.push((madd(q, unit(m), -eps), true, place, nearer));
            }
        }
        let p = cu.at(0.5 * (ed.t0 + ed.t1));
        let n = crate::gfillet_chain::out_n(g, w, p).ok_or("a wall without a normal")?;
        if !sides.iter().any(|s| crate::gunify::same(s.surf, &g.faces[w].surf, p, reach)) {
            sides.push(Side { face: usize::MAX, surf: &g.faces[w].surf, p, n, convex: None });
        }
    }
    if sides.len() > 8 {
        return Err("many walls beside the edge".into());
    }
    let mut parts = vec![body.clone()];
    for s in &sides {
        let mut next = Vec::new();
        for p in parts {
            let two = [true, false].map(|behind| cut_to(&p, s, behind, c, reach));
            match two {
                [Ok(a), Ok(b)] => next.extend(crate::gfill::pieces(&a).into_iter().chain(crate::gfill::pieces(&b))),
                // All of it on one side.
                [Err(a), Err(b)] => return Err(format!("a wall beside the edge: {a}, {b}")),
                [Ok(a), Err(_)] | [Err(_), Ok(a)] => {
                    let (x, y) = (measure(&a), measure(&p));
                    if !matches!((x, y), (Some(x), Some(y)) if (x - y).abs() < 1e-3 * y) {
                        return Err("a wall that does not divide the blend".into());
                    }
                    next.push(p);
                }
            }
        }
        parts = next;
    }
    // Only what is in the body at all can be in a piece of it: thousands of points along long walls, asked once.
    if parts.len() > 1 && !crate::budget::env_on!("BZK_NO_PROBES_ONCE") {
        let cls = crate::gxsect::RayClass::new(&body, reach).ok_or("a piece beside a wall")?;
        let (lo, hi) = whole(&body);
        let n = probes.len();
        // (The nearer one of two only where the other is outside.)
        let mut found = [0; 2];
        probes.retain(|x| {
            if x.3 && found[x.1 as usize] == x.2 {
                return false;
            }
            let hit = (0..3).all(|k| x.0[k] >= lo[k] - eps && x.0[k] <= hi[k] + eps);
            let at = if hit { cls.inside(x.0) } else { Some(false) };
            if at == Some(true) {
                found[x.1 as usize] = x.2;
            }
            at != Some(false)
        });
        note(|| format!("points beside the walls: {} of {n} in the blend, {} pieces", probes.len(), parts.len()));
    }
    let mut out = body;
    let mut any = false;
    let mut rest = Vec::new();
    for mut p in parts {
        let cls = crate::gxsect::RayClass::new(&p, reach).ok_or("a piece beside a wall")?;
        let (lo, hi) = whole(&p);
        let near = |q: P3| (0..3).all(|k| q[k] >= lo[k] - eps && q[k] <= hi[k] + eps);
        // (A point is in one piece only, and one of a kind is enough.)
        let (mut under, mut free) = (false, false);
        probes.retain(|x| {
            if (if x.1 { under } else { free }) || !near(x.0) || cls.inside(x.0) != Some(true) {
                return true;
            }
            if x.1 { under = true } else { free = true }
            false
        });
        // On the far side of what the walls belong to: the run ends before it.
        let beyond = run.is_some_and(|r| r.off(&p) && !r.points(eps).iter().any(|q| near(*q) && cls.inside(*q) == Some(true)));
        note(|| format!("a piece between walls: under {under}, free {free}, beyond {beyond}, of {:?} from {lo:?} to {hi:?}", measure(&p)));
        if under && free {
            return Err("a wall over a part of the blend".into());
        }
        if under || beyond {
            drop(cls);
            p.faces.iter_mut().for_each(|f| f.tag = WALL);
            out = crate::gbool::boolean_in_contact(&out, &p, BoolOp::Cut)?;
            any = true;
        } else {
            drop(cls);
            rest.push(p);
        }
    }
    if any {
        return Ok(out);
    }
    // The blend just reaches an edge that a wall stands on (a step rounded by its whole height): there is
    // nothing to keep, as long as only one piece of the body is in the solid at all.
    let none = || Err("no wall over the blend".to_string());
    if crate::budget::env_on!("BZK_NO_JUST_REACHED") {
        return none();
    }
    let Some(v) = measure(g) else { return none() };
    let mut within = 0;
    for p in rest {
        let r = crate::gbool::boolean_in_contact(g, &p, BoolOp::Cut)?;
        within += usize::from(!measure(&r).is_some_and(|x| (x - v).abs() < 1e-9 * v));
    }
    note(|| format!("just reached: {within} pieces in the solid"));
    if within <= 1 { Ok(out) } else { none() }
}

/// The edges of a solid that a blend of this size goes along.
pub(super) struct Along<'a> {
    pub g: &'a GBrep,
    pub edges: &'a [usize],
    pub size: f64,
}

impl Along<'_> {
    /// Whether some of the body lies farther from the edges than their blend reaches.
    pub(super) fn off(&self, b: &GBrep) -> bool {
        let far = |p: P3| {
            self.edges.iter().all(|&e| {
                let ed = &self.g.edges[e];
                ed.curve.as_ref().is_none_or(|c| {
                    let t = c.project(p, None);
                    let t = if let Some(w) = c.period() { t + w * ((0.5 * (ed.t0 + ed.t1) - t) / w).round() } else { t };
                    [t.clamp(ed.t0.min(ed.t1), ed.t0.max(ed.t1)), ed.t0, ed.t1].iter().all(|&t| dist(c.at(t), p) > 4.0 * self.size)
                })
            })
        };
        b.edges.iter().any(|ed| ed.curve.as_ref().is_some_and(|c| (0..=8).any(|k| far(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0)))))
    }

    /// Points just under the edges, in the solid.
    fn points(&self, eps: f64) -> Vec<P3> {
        let mut r = Vec::new();
        for &e in self.edges {
            let ed = &self.g.edges[e];
            let Some(c) = &ed.curve else { continue };
            let fs: Vec<usize> = (0..self.g.faces.len()).filter(|&f| self.g.faces[f].wires.iter().flatten().any(|u| u.0 == e)).collect();
            for k in 1..16 {
                let p = c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0);
                let ns: Vec<P3> = fs.iter().filter_map(|&f| crate::gfillet_chain::out_n(self.g, f, p)).collect();
                if let [a, b] = ns[..] {
                    r.push(madd(p, unit(add(a, b)), -eps));
                }
            }
        }
        r
    }
}

/// What encloses all of a body, its round faces too.
fn whole(b: &GBrep) -> (P3, P3) {
    (0..b.faces.len()).map(|f| crate::gxsect::box_of_face(b, f)).fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), (a, b)| {
        (std::array::from_fn(|k| lo[k].min(a[k])), std::array::from_fn(|k| hi[k].max(b[k])))
    })
}
