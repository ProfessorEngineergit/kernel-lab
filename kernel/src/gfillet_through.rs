//! Bevels that go straight on where the edge fades out. Where a round runs along the foot of a corner, the
//! corner's edge goes on down over the round, ever blunter, until it is none. A bevel of one width cannot follow
//! it to that end. The flat bevel of the straight part can go on through the round, though, until it leaves the
//! solid, as a cutter would.
use crate::gbool::{BoolOp, boolean};
use crate::gbrep::*;
use crate::geom::*;
use crate::gfillet_chain::{Second, onward, out_n, wide};
use crate::gshell::{Kind, edge_faces, kind_of};

type R<T> = Result<T, String>;

/// A straight edge between flat faces with what it goes on in, as a wedge to cut off: its three corners and how far it goes.
struct Wedge {
    at: [P3; 3],
    along: P3,
}

/// The solid with the edges bevelled that way (`first` from the edge on the face given with it, or on both); None
/// where one of them is no such edge.
pub(crate) fn bevel(g: &GBrep, edges: &[(usize, Option<usize>)], first: f64, second: Option<Second>) -> Option<R<GBrep>> {
    if crate::budget::env_on!("BZK_NO_BLEND_THROUGH") {
        return None;
    }
    let ef = edge_faces(g);
    let mut done: Vec<usize> = Vec::new();
    let mut wedges = Vec::new();
    for &(e, on) in edges {
        if done.contains(&e) {
            continue;
        }
        let run = wide(|| onward(g, &[e]));
        wedges.push(wedge(g, &ef, &run, (e, on), first, second)?);
        done.extend(run);
    }
    // Those that meet in a corner are not done one after the other.
    let ends = |e: usize| [g.edges[e].v0, g.edges[e].v1];
    let mut at: Vec<usize> = done.iter().flat_map(|&e| ends(e)).collect();
    let (all, inner) = (at.len(), done.len() - wedges.len());
    at.sort_unstable();
    at.dedup();
    if at.len() != all - inner {
        return None;
    }
    Some(wedges.iter().try_fold(g.clone(), |s, w| {
        let mut tool = cut(w)?;
        tool.faces.iter_mut().for_each(|f| f.tag = 0);
        let r = boolean(&s, &tool, BoolOp::Cut)?;
        if r.solids.len() != s.solids.len() {
            return Err("blend: a bevel would divide the solid".into());
        }
        Ok(r)
    }))
}

fn cut(w: &Wedge) -> R<GBrep> {
    let [a, b, c] = w.at;
    let n = unit(w.along);
    let x = unit(sub(b, a));
    let y = cross(n, x);
    let p = |q: P3| [dot(sub(q, a), x), dot(sub(q, a), y)];
    let mut q = [p(a), p(b), p(c)];
    if (q[1][0] - q[0][0]) * (q[2][1] - q[0][1]) - (q[1][1] - q[0][1]) * (q[2][0] - q[0][0]) < 0.0 {
        q.swap(1, 2);
    }
    let l = (0..3).map(|k| crate::gcreate::Seg2::Line { a: q[k], b: q[(k + 1) % 3] }).collect();
    crate::gcreate::extrude(&crate::gcreate::Profile { o: a, n, x, loops: vec![l] }, len(w.along))
}

/// Whether the edge, from the end at v on, turns ever blunter until its faces go over into each other at its other end.
fn fades(g: &GBrep, ef: &[Vec<(usize, bool)>], e: usize, v: usize) -> bool {
    let ed = &g.edges[e];
    let (Some(c), &[(a, _), (b, _)]) = (&ed.curve, &ef[e][..]) else { return false };
    let along = |k: usize| if ed.v0 == v { ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0 } else { ed.t1 + (ed.t0 - ed.t1) * k as f64 / 8.0 };
    let bend: Vec<Option<f64>> = (0..=8).map(|k| Some(dot(out_n(g, a, c.at(along(k)))?, out_n(g, b, c.at(along(k)))?))).collect();
    // The normals close up on each other all the way.
    bend.iter().all(Option::is_some) && bend.windows(2).all(|w| w[1] > w[0]) && bend[8].is_some_and(|x| x > 1.0 - 1e-6)
}

fn wedge(g: &GBrep, ef: &[Vec<(usize, bool)>], run: &[usize], (pick, on): (usize, Option<usize>), first: f64, second: Option<Second>) -> Option<Wedge> {
    // One straight edge; what it goes on in lies at its ends and bends away.
    let mut straight = run.iter().copied().filter(|&e| matches!(g.edges[e].curve, Some(Curve::Line { .. })));
    let (e, None) = (straight.next()?, straight.next()) else { return None };
    if run.len() < 2 {
        return None;
    }
    let ed = &g.edges[e];
    let c = ed.curve.as_ref()?;
    let &[(fa, _), (fb, _)] = &ef[e][..] else { return None };
    if fa == fb || kind_of(g, ed, c, &ef[e]) != Kind::Convex || ![fa, fb].iter().all(|&f| matches!(g.faces[f].surf, Surface::Plane(_))) {
        return None;
    }
    // The face the first width is meant on, also where the edge was picked farther on.
    let fa_first = match on {
        None => true,
        Some(f) if f == fa => true,
        Some(f) if f == fb => false,
        Some(f) => {
            let p = crate::gfillet::mark(g, pick)?.0;
            let n = out_n(g, f, p)?;
            dot(n, out_n(g, fa, p)?) > dot(n, out_n(g, fb, p)?)
        }
    };
    let (fa, fb) = if fa_first { (fa, fb) } else { (fb, fa) };
    let (p, q) = (c.at(ed.t0), c.at(ed.t1));
    let d = unit(sub(q, p));
    let (na, nb) = (out_n(g, fa, p)?, out_n(g, fb, p)?);
    // Into each face, away from the edge.
    let into = |n: P3, other: P3| unit(sub(mul(n, dot(n, other)), other));
    let (a, b) = (into(na, nb), into(nb, na));
    let other = match second {
        None => first,
        Some(Second::Leg(l)) => l,
        Some(Second::Angle(x)) => {
            let rest = std::f64::consts::PI - dot(a, b).clamp(-1.0, 1.0).acos() - x;
            if rest <= 1e-6 {
                return None;
            }
            first * x.sin() / rest.sin()
        }
    };
    let corners = [p, madd(p, a, first), madd(p, b, other)];
    // How far past each end it goes.
    let past = |v: usize, out: P3| -> Option<f64> {
        let o = g.verts[v].p;
        let next: Vec<usize> = run.iter().copied().filter(|&x| x != e && [g.edges[x].v0, g.edges[x].v1].contains(&v)).collect();
        if next.is_empty() {
            // Up to the flat face there, which nothing stands on.
            let mut last = (0..g.edges.len()).filter(|&x| x != e && [g.edges[x].v0, g.edges[x].v1].contains(&v));
            let (x, y) = (last.next()?, last.next()?);
            let cap = ef[x].iter().map(|u| u.0).find(|f| ef[y].iter().any(|u| u.0 == *f) && *f != fa && *f != fb)?;
            let whole = |x: usize| g.edges[x].curve.as_ref().is_some_and(|c| kind_of(g, &g.edges[x], c, &ef[x]) == Kind::Convex);
            let Surface::Plane(ax) = &g.faces[cap].surf else { return None };
            return (last.next().is_none() && whole(x) && whole(y) && len(cross(ax.z, d)) < 1e-9).then_some(0.0);
        }
        if !next.iter().all(|&x| fades(g, ef, x, v)) {
            return None;
        }
        // Through the rounds: as far as the edge goes on, and out.
        let mut far = 0.0f64;
        for &x in run.iter().filter(|&&x| x != e) {
            let ed = &g.edges[x];
            let c = ed.curve.as_ref()?;
            for k in 0..=16 {
                far = far.max(dot(sub(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0), o), out));
            }
        }
        (far > 0.0).then_some(far)
    };
    let (lo, hi) = (past(ed.v0, mul(d, -1.0))?, past(ed.v1, d)?);
    let start = |x: P3| madd(x, d, -lo);
    Some(Wedge { at: corners.map(start), along: mul(d, dist(p, q) + lo + hi) })
}

/// The same where such edges meet others at their far ends: the solid is divided across their straight parts, the
/// ends that fade out are bevelled straight on and the rest by `blend`, and the two are put together again.
pub(crate) fn divided(g: &GBrep, edges: &[usize], size: f64, blend: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> Option<R<GBrep>> {
    if crate::budget::env_on!("BZK_NO_BLEND_THROUGH") || g.solids.len() != 1 {
        return None;
    }
    let ef = edge_faces(g);
    let ends = |e: usize| [g.edges[e].v0, g.edges[e].v1].map(|v| g.verts[v].p);
    // The straight parts that go on in a fading edge at one end, and the others.
    let (mut fade, mut rest, mut done): (Vec<[P3; 2]>, Vec<usize>, Vec<usize>) = Default::default();
    for &e in edges {
        if done.contains(&e) {
            continue;
        }
        let run = wide(|| onward(g, &[e]));
        let straight: Vec<usize> = run.iter().copied().filter(|&x| matches!(g.edges[x].curve, Some(Curve::Line { .. }))).collect();
        match straight[..] {
            [s] if run.len() == 2 => {
                let far = run.iter().copied().find(|&x| x != s)?;
                let shared = |v: usize| [g.edges[far].v0, g.edges[far].v1].contains(&v);
                let [a, b] = ends(s);
                let (v, ends) = match (shared(g.edges[s].v0), shared(g.edges[s].v1)) {
                    (true, false) => (g.edges[s].v0, [a, b]),
                    (false, true) => (g.edges[s].v1, [b, a]),
                    _ => return None,
                };
                if fades(g, &ef, far, v) { fade.push(ends) } else { rest.extend(&run) }
            }
            _ => rest.extend(&run),
        }
        done.extend(run);
    }
    let &[a, b] = fade.first()?;
    let up = unit(sub(b, a));
    let h = |p: P3| dot(sub(p, a), up);
    // Across all of them at once, below all others.
    if fade.iter().any(|x| len(cross(sub(x[1], x[0]), up)) > 1e-9 * dist(x[0], x[1]) || h(x[1]) <= h(x[0])) {
        return None;
    }
    let lo = fade.iter().map(|x| h(x[0])).fold(f64::NEG_INFINITY, f64::max);
    let hi = fade.iter().map(|x| h(x[1])).fold(f64::INFINITY, f64::min);
    let lowest = rest.iter().filter_map(|&e| Some((e, g.edges[e].curve.as_ref()?))).flat_map(|(e, c)| {
        let ed = &g.edges[e];
        (0..=16).map(move |k| h(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0)))
    });
    let hi = lowest.fold(hi, f64::min);
    if hi - lo < 1e-3 * size {
        return None;
    }
    let at = lo + 0.5 * (hi - lo);
    Some((|| {
        let mut m = g.clone();
        m.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
        let (below, above) = crate::gsplit::split_plane(&m, madd(a, up, at), up)?;
        if below.solids.len() != 1 || above.solids.len() != 1 {
            return Err("blend: the solid falls apart there".into());
        }
        let find = |part: &GBrep, y: f64| -> R<Vec<usize>> {
            fade.iter().map(|x| crate::gfillet::find_mark(part, (madd(x[0], up, y - h(x[0])), up)).ok_or_else(|| "blend: an edge is lost".to_string())).collect()
        };
        let low = find(&below, 0.5 * (lo + at))?;
        let mut high = find(&above, 0.5 * (at + hi))?;
        for &e in &rest {
            let m = crate::gfillet::mark(g, e).and_then(|m| crate::gfillet::find_mark(&above, m));
            high.push(m.ok_or("blend: an edge is lost")?);
        }
        let low: Vec<(usize, Option<usize>)> = low.into_iter().map(|e| (e, None)).collect();
        let low = bevel(&below, &low, size, None).ok_or("blend: it does not go straight on")??;
        let r = boolean(&blend(&above, &high)?, &low, BoolOp::Fuse)?;
        if r.solids.len() != 1 {
            return Err("blend: a piece comes off".into());
        }
        let (mut r, _) = crate::gunify::unify_where(&r, &|a, b| r.faces[a].tag == r.faces[b].tag);
        r.faces.iter_mut().for_each(|f| f.tag = (f.tag as usize).checked_sub(1).map_or(0, |k| g.faces[k].tag));
        Ok(r)
    })())
}
