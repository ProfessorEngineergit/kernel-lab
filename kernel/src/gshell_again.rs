//! A shell of a solid whose rounds go over corners narrower than they are: each of them ends there in a tip, on
//! a face that has no smooth offset. The wall behind a ball's round is the round of a ball smaller (behind
//! a hollow round: larger) by the thickness, though. So the rounds are taken away, the plain solid is
//! hollowed, and its edges are rounded again outside and inside.
use crate::{gbrep::*, geom::*, gfillet};
use std::cell::Cell;

type R<T> = Result<T, String>;

thread_local! {
    static INSIDE: Cell<bool> = const { Cell::new(false) };
}

/// A round taken away: a point beside it and the two faces it went over into.
struct Taken {
    mid: P3,
    between: [usize; 2],
}

/// The rounds of one radius, by their faces, that such corners belong to; None where the solid has none. `mitred`: those
/// that meet in a concave edge instead, with what meets them in an edge of its own.
fn rounds(g: &GBrep, open: &[usize], ef: &[Vec<(usize, bool)>], mitred: bool) -> Option<(f64, Vec<usize>, Vec<Taken>)> {
    let spline = |f: usize| matches!(g.faces[f].surf, Surface::Nurbs(_)) && g.faces[f].wires.len() == 1;
    // With a corner in its boundary where parameters meet in a point.
    let corner = |f: usize| spline(f) && g.faces[f].wires[0].iter().any(|u| g.edges[u.0].curve.is_none());
    let radius = |f: usize| match g.faces[f].surf {
        Surface::Cyl(_, r) | Surface::Torus(_, _, r) => Some(r),
        _ => None,
    };
    // What goes round a leaning corner leaves the rounds beside it at a slight angle.
    let smooth = |e: usize, a: usize, b: usize| {
        let Some((p, _)) = gfillet::mark(g, e) else { return false };
        let n = |f: usize| crate::gfillet_chain::out_n(g, f, p);
        matches!((n(a), n(b)), (Some(x), Some(y)) if dot(x, y) > if corner(a) || corner(b) { 0.99 } else { 1.0 - 5e-9 })
    };
    let next = |f: usize| -> Vec<(usize, usize)> {
        g.faces[f].wires.iter().flatten().flat_map(|u| ef[u.0].iter().map(|x| (u.0, x.0))).filter(|x| x.1 != f && smooth(x.0, f, x.1)).collect()
    };
    let alike = |a: usize, b: usize| matches!((radius(a), radius(b)), (Some(x), Some(y)) if (x - y).abs() < 1e-7 * x);
    let first = if mitred {
        (0..g.edges.len()).find_map(|e| match ef[e][..] {
            [(a, _), (b, _)] if a != b && alike(a, b) => bent(g, e, &ef[e]).then_some(a),
            _ => None,
        })?
    } else {
        (0..g.faces.len()).find(|&f| corner(f) && !open.contains(&f))?
    };
    let mut sizes: Vec<f64> = if mitred { radius(first).into_iter().collect() } else { next(first).iter().filter_map(|x| radius(x.1)).collect() };
    sizes.sort_by(|a, b| b.total_cmp(a));
    let r = *sizes.first()?;
    let same = |f: usize| corner(f) || radius(f).is_some_and(|q| (q - r).abs() < 1e-7 * r);
    let mut all = vec![first];
    let mut taken = Vec::new();
    let mut k = 0;
    while k < all.len() {
        let f = all[k];
        k += 1;
        let by = next(f);
        let mut sides: Vec<usize> = by.iter().map(|x| x.1).filter(|&q| !same(q)).collect();
        sides.sort_unstable();
        sides.dedup();
        for (_, q) in &by {
            if same(*q) && !all.contains(q) {
                all.push(*q);
            }
        }
        if mitred {
            for x in g.faces[f].wires.iter().flatten().flat_map(|u| &ef[u.0]) {
                if !all.contains(&x.0) && alike(f, x.0) {
                    all.push(x.0);
                }
            }
        }
        if corner(f) {
            continue;
        }
        let &[a, b] = &sides[..] else { return None };
        let e = by.iter().find(|x| x.1 == a)?.0;
        taken.push(Taken { mid: gfillet::mark(g, e)?.0, between: [a, b] });
    }
    (!taken.is_empty() && all.iter().all(|f| !open.contains(f)) && taken.iter().all(|t| t.between.iter().all(|f| !all.contains(f)))).then_some((r, all, taken))
}

/// Whether the edge is a concave one that is no line.
fn bent(g: &GBrep, e: usize, uses: &[(usize, bool)]) -> bool {
    let ed = &g.edges[e];
    ed.curve.as_ref().is_some_and(|c| !matches!(c, Curve::Line { .. }) && crate::gshell::kind_of(g, ed, c, uses) == crate::gshell::Kind::Concave)
}

/// The shell of such a solid, or None where it is no such. `mitred`: of one whose rounds meet in a concave edge
/// that turns tighter than the wall is thick. What keeps the thickness from that edge has no smooth side, so
/// the walls go on there until they meet, and the wall is thicker in the corner.
pub(crate) fn shell(g: &GBrep, open: &[usize], t: f64, mitred: bool) -> Option<R<GBrep>> {
    if INSIDE.with(Cell::get) || crate::budget::env_on!("BZK_NO_SHELL_AGAIN") {
        return None;
    }
    let ef = crate::gshell::edge_faces(g);
    let (r, all, taken) = rounds(g, open, &ef, mitred)?;
    INSIDE.with(|x| x.set(true));
    let x = build(g, open, t, &ef, r, &all, &taken, mitred);
    INSIDE.with(|x| x.set(false));
    if let (Err(e), true) = (&x, crate::budget::env_on!("BZK_DEBUG_SHELL")) {
        eprintln!("rounds again: {e}");
    }
    Some(x)
}

/// The shell s of h without the round walls behind the concave straight edges that end between two others.
fn unpiped(s: &GBrep, h: &GBrep, hf: &[Vec<(usize, bool)>], t: f64, size: f64) -> R<GBrep> {
    let mut pipes = Vec::new();
    for (e, ed) in h.edges.iter().enumerate() {
        let Some(c @ Curve::Line { d, .. }) = &ed.curve else { continue };
        if hf[e].len() != 2 || crate::gshell::kind_of(h, ed, c, &hf[e]) != crate::gshell::Kind::Concave {
            continue;
        }
        let p = c.at(0.5 * (ed.t0 + ed.t1));
        pipes.extend((0..s.faces.len()).filter(|&f| matches!(&s.faces[f].surf, Surface::Cyl(a, r)
            if s.faces[f].tag == 0 && (r - t).abs() < 1e-7 * size && len(cross(a.z, unit(*d))) < 1e-9 && len(cross(sub(p, a.o), a.z)) < 1e-7 * size)));
    }
    if pipes.is_empty() {
        return Err("shell: no wall round a concave edge".into());
    }
    crate::gedit::remove(s, &pipes)
}

fn build(g: &GBrep, open: &[usize], t: f64, ef: &[Vec<(usize, bool)>], r: f64, all: &[usize], taken: &[Taken], mitred: bool) -> R<GBrep> {
    const LOST: &str = "shell: a round without its edge";
    let size = { let (lo, hi) = crate::gprim::bbox(g); dist(lo, hi) };
    let mut h = g.clone();
    h.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let h = crate::gedit::remove(&h, all)?;
    let at = |f: usize| (0..h.faces.len()).find(|&k| h.faces[k].tag as usize == f + 1).ok_or(LOST);
    let on = open.iter().map(|&f| at(f)).collect::<Result<Vec<_>, _>>()?;
    // The edges that were rounded, and where each lies inside.
    let hf = crate::gshell::edge_faces(&h);
    let (mut out, mut inn) = (Vec::new(), Vec::new());
    let mut hollow = None;
    let mut seen = Vec::new();
    for x in taken {
        let [a, b] = [at(x.between[0])?, at(x.between[1])?];
        let e = (0..h.edges.len())
            .filter(|&e| matches!(hf[e][..], [(p, _), (q, _)] if p == a && q == b || p == b && q == a))
            .filter_map(|e| { let ed = &h.edges[e]; Some((crate::gbool::near_curve(ed.curve.as_ref()?, ed.t0, ed.t1, x.mid).0, e)) })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .ok_or(LOST)?.1;
        if seen.contains(&e) {
            continue;
        }
        seen.push(e);
        let (p, d) = gfillet::mark(&h, e).ok_or(LOST)?;
        let inner = gfillet::inner_edge(&h, e).ok_or(LOST)?;
        if *hollow.get_or_insert(inner) != inner {
            return Err("shell: rounds inwards and outwards in one".into());
        }
        let n = |f: usize| crate::gfillet_chain::out_n(&h, f, p).ok_or(LOST);
        let (n, m) = (n(a)?, n(b)?);
        out.push((p, d));
        inn.push((madd(p, add(n, m), -t / (1.0 + dot(n, m))), d));
    }
    let within = if hollow == Some(true) { r + t } else { r - t };
    let mut s = crate::gshell::shell(&h, &on, t)?;
    if mitred {
        s = unpiped(&s, &h, &hf, t, size)?;
    }
    // First the side that gains, so that the wall is never thinner than it will be.
    let mut both = [(&inn, within), (&out, r)];
    if hollow == Some(true) {
        both.reverse();
    }
    for (marks, r) in both {
        // A ball no larger than the wall leaves a sharp edge behind it.
        if r <= 1e-6 * size {
            continue;
        }
        let mut es = marks.iter().map(|&k| gfillet::find_mark(&s, k)).collect::<Option<Vec<_>>>().ok_or(LOST)?;
        es.sort_unstable();
        es.dedup();
        s = gfillet::blend(&s, &es, r, true)?;
    }
    // Outside it is the solid as it was.
    for (e, ed) in g.edges.iter().enumerate() {
        let Some(c) = &ed.curve else { continue };
        if ef[e].is_empty() || ef[e].iter().all(|x| open.contains(&x.0)) {
            continue;
        }
        let tol = (1e-7 * size).max(2.0 * ed.tol);
        for x in [0.25, 0.5, 0.75] {
            let p = c.at(ed.t0 + (ed.t1 - ed.t0) * x);
            if !s.edges.iter().any(|q| q.curve.as_ref().is_some_and(|c| crate::gbool::near_curve(c, q.t0, q.t1, p).0 < tol)) {
                return Err("shell: a round does not come back as it was".into());
            }
        }
    }
    crate::gshell_check::sound(&s, g)?;
    s.faces.iter_mut().for_each(|f| f.tag = (f.tag as usize).checked_sub(1).and_then(|k| g.faces.get(k)).map_or(0, |f| f.tag));
    Ok(s)
}
