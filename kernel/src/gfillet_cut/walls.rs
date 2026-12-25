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
pub(super) fn keep(body: GBrep, g: &GBrep, walls: &Walls, size: f64) -> R<GBrep> {
    let (lo, hi) = whole(&body);
    let (c, reach) = (mul(add(lo, hi), 0.5), dist(lo, hi));
    // Points a little into the body at both sides of the foot edges: whether the wall is above.
    let eps = 1e-3 * size;
    let mut probes: Vec<(P3, bool)> = Vec::new();
    let mut sides: Vec<Side> = Vec::new();
    for &(e, f, w) in walls {
        let ed = &g.edges[e];
        let cu = ed.curve.as_ref().ok_or("a wall at a pole")?;
        for k in 1..64 {
            let p = cu.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 64.0);
            let (Some(nf), Some(nw)) = (crate::gfillet_chain::out_n(g, f, p), crate::gfillet_chain::out_n(g, w, p)) else { return Err("a wall without a normal".into()) };
            // Along the face, away from the wall.
            let m = sub(nw, mul(nf, dot(nw, nf)));
            if !(len(m) > 0.05) {
                return Err("a wall that hardly stands up".into());
            }
            let q = madd(p, nf, -eps);
            probes.push((madd(q, unit(m), eps), false));
            probes.push((madd(q, unit(m), -eps), true));
        }
        let p = cu.at(0.5 * (ed.t0 + ed.t1));
        let n = crate::gfillet_chain::out_n(g, w, p).ok_or("a wall without a normal")?;
        if !sides.iter().any(|s| crate::gunify::same(s.surf, &g.faces[w].surf, p, reach)) {
            sides.push(Side { surf: &g.faces[w].surf, p, n, convex: None });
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
    let mut out = body;
    let mut any = false;
    for mut p in parts {
        let cls = crate::gxsect::RayClass::new(&p, reach).ok_or("a piece beside a wall")?;
        let (lo, hi) = whole(&p);
        let near = |q: P3| (0..3).all(|k| q[k] >= lo[k] - eps && q[k] <= hi[k] + eps);
        let at: Vec<bool> = probes.iter().filter(|x| near(x.0) && cls.inside(x.0) == Some(true)).map(|x| x.1).collect();
        let (under, free) = (at.iter().any(|x| *x), at.iter().any(|x| !x));
        note(|| format!("a piece between walls: under {under}, free {free}, of {:?} from {lo:?} to {hi:?}", measure(&p)));
        match (under, free) {
            (true, false) => {
                drop(cls);
                p.faces.iter_mut().for_each(|f| f.tag = WALL);
                out = crate::gbool::boolean_in_contact(&out, &p, BoolOp::Cut)?;
                any = true;
            }
            (true, true) => return Err("a wall over a part of the blend".into()),
            _ => {}
        }
    }
    if any { Ok(out) } else { Err("no wall over the blend".into()) }
}

/// What encloses all of a body, its round faces too.
fn whole(b: &GBrep) -> (P3, P3) {
    (0..b.faces.len()).map(|f| crate::gxsect::box_of_face(b, f)).fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), (a, b)| {
        (std::array::from_fn(|k| lo[k].min(a[k])), std::array::from_fn(|k| hi[k].max(b[k])))
    })
}
