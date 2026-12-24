//! One piece of a round taken away, where the round goes on smoothly on both sides of it.
//!
//! The faces beside the gap do not close it: the two that the round went over into meet again in an
//! edge, but the round's next pieces have to go on until they run out at that edge. So the whole
//! round is taken away first, and the pieces that stay are cut anew (`gfillet_cut.rs`), going on
//! beyond their ends as they do there.
use crate::{gbrep::*, geom::*};

type R<T> = Result<T, String>;

/// Where a round's face ends towards the next piece: a circle of its radius that the ball touches.
fn across(g: &GBrep, f: usize, e: usize) -> Option<f64> {
    let ed = &g.edges[e];
    let Some(Curve::Circle { ax, r }) = &ed.curve else { return None };
    let s = &g.faces[f].surf;
    [0.2, 0.5, 0.8].iter().all(|x| {
        let p = ed.curve.as_ref().unwrap().at(ed.t0 + (ed.t1 - ed.t0) * x);
        let q = s.invert(p, None);
        len(cross(unit(s.normal(q[0], q[1])), mul(sub(p, ax.o), 1.0 / r))) < 1e-5
    }).then_some(*r)
}

fn radius(g: &GBrep, f: usize) -> Option<f64> {
    match &g.faces[f].surf {
        Surface::Cyl(_, r) | Surface::Torus(_, _, r) => Some(*r),
        Surface::Nurbs(_) => g.faces[f].wires.iter().flatten().filter_map(|u| across(g, f, u.0)).min_by(f64::total_cmp),
        _ => None,
    }
}

/// The solid without the one round face f.
pub(crate) fn remove(g: &GBrep, f: usize) -> R<GBrep> {
    const NOT: &str = "face edit: no piece of a round";
    let r = radius(g, f).ok_or(NOT)?;
    let size = { let (lo, hi) = crate::gprim::bbox(g); dist(lo, hi) };
    let ef = crate::gshell::edge_faces(g);
    let same = |f: usize, e: usize| across(g, f, e).is_some_and(|q| (q - r).abs() < 1e-6 * r.max(1.0));
    // The whole round, and the middle of each piece: from its side edges.
    let mut chain = vec![f];
    let mut k = 0;
    while k < chain.len() {
        let c = chain[k];
        let [w] = &g.faces[c].wires[..] else { return Err(NOT.into()) };
        for &(e, _) in w {
            for &(o, _) in &ef[e] {
                if o != c && !chain.contains(&o) && same(c, e) && same(o, e) && g.faces[o].rev == g.faces[c].rev && radius(g, o).is_some_and(|q| (q - r).abs() < 1e-6 * r.max(1.0)) {
                    chain.push(o);
                }
            }
        }
        k += 1;
    }
    if chain.len() < 2 {
        return Err(NOT.into());
    }
    // The ball's centre halfway along each piece, and the two faces it goes over into.
    let mut pieces = Vec::new();
    for &c in &chain {
        let sides: Vec<usize> = g.faces[c].wires[0].iter().map(|u| u.0).filter(|&e| !same(c, e)).collect();
        let &[a, b] = &sides[..] else { return Err(NOT.into()) };
        let beside = |e: usize| ef[e].iter().map(|u| u.0).find(|x| !chain.contains(x));
        let (Some(fa), Some(fb)) = (beside(a), beside(b)) else { return Err(NOT.into()) };
        let mid = crate::gfillet::mark(g, a).ok_or(NOT)?.0;
        pieces.push((mid, [g.faces[fa].surf.clone(), g.faces[fb].surf.clone()]));
    }
    let h = crate::gedit::remove(g, &chain)?;
    // The edge that each piece rounded: on both faces' surfaces, nearest to the piece.
    let found = pieces.iter().map(|(mid, s)| {
        let off = |p: P3| s.iter().map(|s| crate::gshell::sdist(s, p).map_or(f64::INFINITY, f64::abs)).fold(0.0, f64::max);
        let far = |ed: &GEdge| {
            let c = ed.curve.as_ref()?;
            if [0.13, 0.5, 0.87].iter().any(|x| off(c.at(ed.t0 + (ed.t1 - ed.t0) * x)) > 1e-6 * size.max(1.0)) {
                return None;
            }
            Some(crate::gbool::near_curve(c, ed.t0, ed.t1, *mid).0)
        };
        (0..h.edges.len()).filter_map(|e| Some((far(&h.edges[e])?, e))).min_by(|a, b| a.0.total_cmp(&b.0)).map(|x| x.1).ok_or_else(|| NOT.to_string())
    }).collect::<R<Vec<usize>>>()?;
    let gone = found[0];
    let stay: Vec<usize> = found[1..].iter().copied().filter(|&e| e != gone).collect();
    if stay.len() + 1 != found.len() {
        return Err(NOT.into());
    }
    let middle = crate::gfillet::mark(&h, gone).ok_or(NOT)?.0;
    let inner = crate::gfillet::inner_edge(&h, gone).ok_or(NOT)?;
    let x = crate::gfillet_chain::ending_before(vec![middle], || crate::gfillet_cut::bodies(&h, &stay, r, inner))?;
    // Between the solid as it was and the one without any of the round.
    let v = |g: &GBrep| crate::gmass::volume(g).ok_or("face edit: a volume that is not known");
    let (was, now, all) = (v(g)?, v(&x)?, v(&h)?);
    if (now - was) * (all - now) <= 0.0 || x.solids.len() != g.solids.len() || x.faces.len() + 1 != g.faces.len() {
        return Err("face edit: a piece of a round does not come off".into());
    }
    Ok(x)
}
