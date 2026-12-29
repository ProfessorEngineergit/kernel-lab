//! One piece of a round taken away, where the round goes on smoothly on both sides of it.
//!
//! The faces beside the gap do not close it: the two that the round went over into meet again in an
//! edge, but the round's next pieces have to go on until they run out at that edge. So the whole
//! round is taken away first, and the pieces that stay are cut anew (`gfillet_cut.rs`), going on
//! beyond their ends as they do there.
use crate::{gbrep::*, geom::*};

type R<T> = Result<T, String>;

/// Radii this close, for their size, are one: what is read off a spline is not exact.
const LIKE: f64 = 2e-4;

/// How far such a spline may leave the plane of its circle, for its radius.
const SIDEWAYS: f64 = 4e-3;

/// The circle a spline follows, as files have the ends of rounds between free-form pieces: about a middle in
/// its plane, within a ten-thousandth of its radius. Sideways more: where two faces go over smoothly into each
/// other, points well off the circle are still on both.
fn circle_of(c: &Curve, t0: f64, t1: f64) -> Option<(P3, f64)> {
    let p: [P3; 7] = std::array::from_fn(|k| c.at(t0 + (t1 - t0) * k as f64 / 6.0));
    let (a, b) = (sub(p[3], p[0]), sub(p[6], p[0]));
    let n = cross(a, b);
    let nn = dot(n, n);
    if !(nn > 1e-12 * dot(a, a) * dot(b, b)) {
        return None;
    }
    let o = add(p[0], mul(add(mul(cross(b, n), -dot(a, a)), mul(cross(a, n), dot(b, b))), -0.5 / nn));
    let r = dist(o, p[0]);
    p.iter().all(|&q| (dist(q, o) - r).abs() < 1e-4 * r && dot(sub(q, o), n).abs() < SIDEWAYS * r * nn.sqrt()).then_some((o, r))
}

/// Where a round's face ends towards the next piece: a circle of its radius that the ball touches.
fn across(g: &GBrep, f: usize, e: usize) -> Option<f64> {
    let ed = &g.edges[e];
    let near = |x: &Curve| if crate::budget::env_on!("BZK_NO_NEAR_CIRCLE") { None } else { circle_of(x, ed.t0, ed.t1) };
    let Some(Curve::Circle { ax, r }) = &ed.curve else {
        let c @ Curve::Nurbs(_) = ed.curve.as_ref()? else { return None };
        let (o, r) = near(c)?;
        let s = &g.faces[f].surf;
        // A cylinder's own radius is the exact one.
        let r = match s { Surface::Cyl(_, x) if (x - r).abs() < 1e-3 * r => *x, _ => r };
        return [0.2, 0.5, 0.8].iter().all(|x| {
            let p = c.at(ed.t0 + (ed.t1 - ed.t0) * x);
            let q = s.invert(p, None);
            len(cross(unit(s.normal(q[0], q[1])), mul(sub(p, o), 1.0 / r))) < SIDEWAYS
        }).then_some(r);
    };
    let s = &g.faces[f].surf;
    // (Around a ring's own axis go its sides, which the ball touches as well where the radii are the same.)
    if let Surface::Torus(t, ..) = s {
        if dot(t.z, ax.z).abs() > 1e-6 && !crate::budget::env_on!("BZK_NO_RING_SIDES") {
            return None;
        }
    }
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

/// The radius of a round that rounds an outer edge.
pub(crate) fn outward(g: &GBrep, f: usize) -> Option<f64> {
    let face = &g.faces[f];
    match &face.surf {
        Surface::Cyl(_, r) | Surface::Sphere(_, r) | Surface::Torus(_, _, r) => (!face.rev).then_some(*r),
        Surface::Nurbs(_) => {
            let r = radius(g, f)?;
            face.wires.iter().flatten().filter(|u| across(g, f, u.0).is_some()).all(|u| {
                let ed = &g.edges[u.0];
                let Some(c @ Curve::Circle { ax, .. }) = &ed.curve else { return false };
                let p = c.at(0.5 * (ed.t0 + ed.t1));
                dot(crate::gshell::n_out(face, p, None), sub(p, ax.o)) > 0.0
            }).then_some(r)
        }
        _ => None,
    }
}

/// The solid without the one round face f.
pub(crate) fn remove(g: &GBrep, f: usize) -> R<GBrep> {
    const NOT: &str = "face edit: no piece of a round";
    let r = radius(g, f).ok_or(NOT)?;
    let size = { let (lo, hi) = crate::gprim::bbox(g); dist(lo, hi) };
    let ef = crate::gshell::edge_faces(g);
    let same = |f: usize, e: usize| across(g, f, e).is_some_and(|q| (q - r).abs() < LIKE * r.max(1.0));
    // The whole round, and the middle of each piece: from its side edges.
    let mut chain = vec![f];
    let mut k = 0;
    while k < chain.len() {
        let c = chain[k];
        let [w] = &g.faces[c].wires[..] else { return Err(NOT.into()) };
        for &(e, _) in w {
            for &(o, _) in &ef[e] {
                if o != c && !chain.contains(&o) && same(c, e) && same(o, e) && g.faces[o].rev == g.faces[c].rev && radius(g, o).is_some_and(|q| (q - r).abs() < LIKE * r.max(1.0)) {
                    chain.push(o);
                }
            }
        }
        k += 1;
    }
    if std::env::var_os("BZK_DEBUG_EDIT").is_some() {
        eprintln!("round of radius {r}: pieces {chain:?}");
        for &(e, _) in g.faces[f].wires.iter().flatten() {
            let ed = &g.edges[e];
            let kind = ed.curve.as_ref().map(|c| format!("{c:?}").chars().take(110).collect::<String>());
            eprintln!("  edge {e} beside {:?}: across {:?}, {kind:?}", ef[e].iter().map(|u| (u.0, radius(g, u.0), across(g, u.0, e), g.faces[u.0].rev)).collect::<Vec<_>>(), across(g, f, e));
        }
    }
    if chain.len() < 2 {
        return Err(NOT.into());
    }
    // The ball's centre halfway along each piece, and the two faces it goes over into.
    let mut pieces = Vec::new();
    for &c in &chain {
        let mut sides: Vec<usize> = g.faces[c].wires[0].iter().map(|u| u.0).filter(|&e| !same(c, e)).collect();
        // Where the round ends its last piece has an edge there too, but does not go over into what is behind it.
        if sides.len() > 2 {
            sides.retain(|&e| matches!(ef[e][..], [(a, _), (b, _)] if smooth(g, e, a, b)));
        }
        let &[a, b] = &sides[..] else {
            if std::env::var_os("BZK_DEBUG_EDIT").is_some() {
                eprintln!("  piece {c} lies between {sides:?}");
            }
            return Err(NOT.into());
        };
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
    let v = |g: &GBrep| crate::gmass::volume(g).or_else(|| crate::gmass::props(g).map(|p| p.volume)).ok_or("face edit: a volume that is not known");
    let (was, now, all) = (v(g)?, v(&x)?, v(&h)?);
    if (now - was) * (all - now) <= 0.0 || x.solids.len() != g.solids.len() || x.faces.len() + 1 != g.faces.len() {
        return Err("face edit: a piece of a round does not come off".into());
    }
    Ok(x)
}

/// A round that was taken away: its face, its radius, the middle of a side edge, the faces it lay between, and how
/// far from that side edge its new edge is looked for.
struct Taken {
    face: usize,
    r: f64,
    mid: P3,
    between: [usize; 2],
    reach: f64,
    /// Whether it lies on another round that is taken away too.
    over: bool,
    /// One of several between the same sides, of which one is made of more faces: not all need have an edge.
    one_of: bool,
}

/// The faces on the two sides of a round whose sides are made of several faces: each on one with each on the
/// other, and the middle of the side edge there. `on`: its side edges with what is behind them. None where it
/// has other than two sides.
fn pairs(g: &GBrep, f: usize, on: &[(usize, usize)]) -> Option<Vec<(P3, [usize; 2])>> {
    if crate::budget::env_on!("BZK_NO_MANY_SIDED") {
        return None;
    }
    // How far around the round each edge lies.
    let surf = &g.faces[f].surf;
    let mut last: Option<P2> = None;
    let mut turn = Vec::new();
    for &(e, _) in on {
        let uv = surf.invert(crate::gfillet::mark(g, e)?.0, last);
        last = Some(uv);
        turn.push(match surf {
            Surface::Cyl(..) => uv[0],
            Surface::Torus(..) => uv[1],
            _ => return None,
        });
    }
    let (lo, hi) = turn.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |x, &t| (x.0.min(t), x.1.max(t)));
    // Each edge at one side or the other, none between.
    if turn.iter().any(|t| (t - lo).min(hi - t) > 0.1 * (hi - lo)) {
        return None;
    }
    let side = |far: bool| -> Vec<(usize, usize)> { on.iter().zip(&turn).filter(|x| (*x.1 - lo > hi - *x.1) == far).map(|x| *x.0).collect() };
    let (a, b) = (side(false), side(true));
    let mut out: Vec<(P3, [usize; 2])> = Vec::new();
    for &(e, p) in &a {
        for &(o, q) in &b {
            if p == q {
                return None;
            }
            if out.iter().all(|x| x.1 != [p, q]) {
                out.push((crate::gfillet::mark(g, if a.len() > b.len() { e } else { o })?.0, [p, q]));
            }
        }
    }
    Some(out)
}

/// Whether a round lies in an inner corner.
fn inward(g: &GBrep, t: &Taken) -> Option<bool> {
    let sides: Vec<(usize, usize)> = t.between.iter().filter_map(|&b| {
        Some((g.faces[t.face].wires.iter().flatten().map(|u| u.0).find(|&e| g.faces[b].wires.iter().flatten().any(|u| u.0 == e) && smooth(g, e, t.face, b))?, b))
    }).collect();
    hollow(g, t.face, &sides)
}

/// The same for a round with these side edges and what is behind them.
fn hollow(g: &GBrep, f: usize, sides: &[(usize, usize)]) -> Option<bool> {
    let &(first, b) = sides.first()?;
    let &(other, _) = sides.iter().find(|x| x.1 != b)?;
    let at = |e: usize| crate::gfillet::mark(g, e).and_then(|x| Some((x.0, crate::gfillet_chain::out_n(g, f, x.0)?)));
    let ((p, m), (q, n)) = (at(first)?, at(other)?);
    let x = dot(sub(p, q), sub(m, n));
    (x.abs() > 1e-9 * dist(p, q)).then_some(x < 0.0)
}

/// Half the square of the angle under which two faces go over into each other: 0.03 degrees.
const SMOOTH: f64 = 1.4e-7;

/// Faces that go over into each other as well as files have it.
fn smooth(g: &GBrep, e: usize, a: usize, b: usize) -> bool {
    let Some((p, _)) = crate::gfillet::mark(g, e) else { return false };
    let n = |f: usize| crate::gfillet_chain::out_n(g, f, p);
    matches!((n(a), n(b)), (Some(x), Some(y)) if dot(x, y) > 1.0 - SMOOTH)
}

/// The rounds the given faces go over into, and all that these go over into in turn, as far as each lies between
/// two faces; and the corners between rounds. None where one of the faces goes over smoothly into anything else.
/// `mitred`: also the rounds of the same size that meet these in an edge at a corner.
fn beside(g: &GBrep, faces: &[usize], mitred: bool) -> Option<(Vec<usize>, Vec<Taken>)> { runs(g, faces, false, mitred) }

/// The same, or the rounds that the given faces are themselves (`own`), with all they go over into.
fn runs(g: &GBrep, faces: &[usize], own: bool, mitred: bool) -> Option<(Vec<usize>, Vec<Taken>)> {
    let ef = crate::gshell::edge_faces(g);
    let next: Vec<Vec<(usize, usize)>> = {
        let mut next = vec![Vec::new(); g.faces.len()];
        for (e, fs) in ef.iter().enumerate() {
            if let &[(a, _), (b, _)] = fs.as_slice() {
                if a != b && smooth(g, e, a, b) {
                    next[a].push((e, b));
                    next[b].push((e, a));
                }
            }
        }
        next
    };
    // The side edges of a face that is a round: those that are no circle the ball touches.
    let sides = |f: usize| -> Option<(f64, Vec<(usize, usize)>)> {
        let r = radius(g, f)?;
        let [w] = &g.faces[f].wires[..] else { return None };
        let mut out = Vec::new();
        for &(e, _) in w {
            if across(g, f, e).is_some_and(|q| (q - r).abs() < LIKE * r.max(1.0)) {
                continue;
            }
            // Also an end at a wall, which is no smooth edge.
            if let Some(&(_, q)) = next[f].iter().find(|x| x.0 == e) {
                out.push((e, q));
            }
        }
        Some((r, out))
    };
    let ball = |f: usize| matches!(g.faces[f].surf, Surface::Sphere(..)) && g.faces[f].wires.len() == 1;
    let mut all: Vec<usize> = Vec::new();
    let mut taken = Vec::new();
    // (What a round lies on is none: beside a round only those that run over it.)
    let begins = |f: usize, q: usize| radius(g, f).is_none() || radius(g, q).is_some() && sides(q).is_some_and(|x| x.1.iter().any(|y| y.1 == f));
    let mut todo: Vec<usize> = if own { faces.to_vec() } else { faces.iter().flat_map(|&f| next[f].iter().map(move |x| (f, x.1))).filter(|&(f, q)| !faces.contains(&q) && begins(f, q)).map(|x| x.1).collect() };
    let mut corners: Vec<usize> = Vec::new();
    while let Some(f) = todo.pop().or_else(|| corners.pop()) {
        if all.contains(&f) || !own && faces.contains(&f) {
            continue;
        }
        if ball(f) {
            all.push(f);
            todo.extend(next[f].iter().map(|x| x.1));
            continue;
        }
        let Some((r, on)) = sides(f) else {
            if crate::budget::env_on!("BZK_DEBUG_EDIT") { eprintln!("rounds beside: face {f} is none: {}", format!("{:?}", g.faces[f].surf).chars().take(150).collect::<String>()) }
            return None;
        };
        let mut between: Vec<usize> = on.iter().map(|x| x.1).collect();
        between.sort_unstable();
        between.dedup();
        let many = if between.len() > 2 { pairs(g, f, &on) } else { None };
        if let Some(pairs) = many {
            taken.extend(pairs.into_iter().map(|(mid, between)| Taken { face: f, r, mid, between, reach: f64::INFINITY, over: false, one_of: true }));
            all.push(f);
            todo.extend(next[f].iter().map(|x| x.1).filter(|q| !between.contains(q)));
            continue;
        }
        let &[a, b] = &between[..] else {
            if crate::budget::env_on!("BZK_DEBUG_EDIT") { eprintln!("rounds beside: face {f} lies between {between:?}: {}", format!("{:?}", g.faces[f].surf).chars().take(150).collect::<String>()) }
            return None;
        };
        let mid = crate::gfillet::mark(g, on[0].0)?.0;
        taken.push(Taken { face: f, r, mid, between: [a, b], reach: f64::INFINITY, over: false, one_of: false });
        all.push(f);
        if mitred {
            for &(e, _) in g.faces[f].wires.iter().flatten() {
                for &(q, _) in &ef[e] {
                    let round = || radius(g, q).is_some_and(|x| (x - r).abs() < LIKE * r.max(1.0)) && g.faces[q].rev == g.faces[f].rev;
                    if q != f && !all.contains(&q) && !faces.contains(&q) && next[f].iter().all(|x| x.1 != q) && round() {
                        let mut two: Vec<usize> = sides(q).map_or(Vec::new(), |x| x.1.iter().map(|y| y.1).collect());
                        two.sort_unstable();
                        two.dedup();
                        // (Between two faces, one of which this one goes over into as well.)
                        if two.len() == 2 && two.iter().any(|x| between.contains(x)) {
                            corners.push(q);
                        }
                    }
                }
            }
        }
        // On along the run, and to the rounds of the same size that end in its corners.
        todo.extend(next[f].iter().map(|x| x.1).filter(|q| !between.contains(q)));
    }
    // A round that lies on another one (the rim of a plate at its round corners) comes back with the
    // run it belongs to, once that other one is there.
    for t in &mut taken {
        t.over = t.between.iter().any(|f| all.contains(f));
    }
    let over = !crate::budget::env_on!("BZK_NO_ROUNDS_OVER") || taken.iter().all(|t| !t.over);
    (taken.iter().any(|t| !t.over) && over).then_some((all, taken))
}

/// Faces moved as `edit` does it, the rounds beside them made again: taken away first, and put with their
/// radius on the edges there are afterwards. None where the faces do not go over into rounds.
pub(crate) fn with_rounds(g: &GBrep, faces: &[usize], edit: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> Option<R<GBrep>> {
    if crate::budget::env_on!("BZK_NO_ROUNDS_AGAIN") {
        return None;
    }
    if let Some(Ok(x)) = layered(g, faces, edit, 0) {
        return Some(Ok(x));
    }
    let (all, taken) = beside(g, faces, false)?;
    // Rounds that meet these at a corner are cut anew with them: a block with several round edges.
    if !crate::budget::env_on!("BZK_NO_MITRED_AGAIN") {
        if let Some((more, with)) = beside(g, faces, true).filter(|x| x.0.len() > all.len()) {
            if let Ok(x) = put_again(g, faces, more, with, edit) {
                return Some(Ok(x));
            }
        }
    }
    Some(put_again(g, faces, all, taken, edit))
}

/// The same layer by layer: the rounds that lie on others were made after them, so they are taken away before them
/// and put back after them. None where no round is beside the faces.
fn layered(g: &GBrep, faces: &[usize], edit: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>, depth: usize) -> Option<R<GBrep>> {
    if crate::budget::env_on!("BZK_NO_LAYERS") {
        return None;
    }
    if depth > 8 {
        return Some(Err("face edit: many layers of rounds".into()));
    }
    let (all, taken) = match top_layer(g, faces) {
        Layer::None => return None,
        Layer::Unclear(s) => {
            if crate::budget::env_on!("BZK_DEBUG_EDIT") { eprintln!("rounds in layers: {s}") }
            return Some(Err("face edit: rounds in no clear order".into()));
        }
        Layer::Top(all, taken) => (all, taken),
    };
    Some(put_again(g, faces, all, taken, &|h, on| layered(h, on, edit, depth + 1).unwrap_or_else(|| edit(h, on))))
}

enum Layer {
    None,
    Unclear(String),
    Top(Vec<usize>, Vec<Taken>),
}

/// Of the rounds beside the faces, and those that lie on them in turn, the run on which no other one lies.
fn top_layer(g: &GBrep, faces: &[usize]) -> Layer {
    let ef = crate::gshell::edge_faces(g);
    let mut known: Vec<Option<Option<(f64, Vec<(usize, usize)>)>>> = vec![None; g.faces.len()];
    // A round: its radius and its side edges with what is behind them. A ball has none.
    let mut round = |f: usize| -> Option<(f64, Vec<(usize, usize)>)> {
        known[f].get_or_insert_with(|| {
            let [w] = &g.faces[f].wires[..] else { return None };
            if let Surface::Sphere(_, r) = &g.faces[f].surf {
                return Some((*r, Vec::new()));
            }
            let r = radius(g, f)?;
            let mut out = Vec::new();
            for &(e, _) in w {
                let &[(a, _), (b, _)] = ef[e].as_slice() else { continue };
                let q = if a == f { b } else { a };
                if q != f && across(g, f, e).is_none_or(|x| (x - r).abs() >= LIKE * r.max(1.0)) && smooth(g, e, f, q) {
                    out.push((e, q));
                }
            }
            (!out.is_empty()).then_some((r, out))
        }).clone()
    };
    let beside = |f: usize| -> Vec<(usize, usize)> {
        g.faces[f].wires.iter().flatten().flat_map(|u| ef[u.0].iter().map(move |q| (u.0, q.0))).filter(|x| x.1 != f).collect()
    };
    let behind = |x: &(f64, Vec<(usize, usize)>)| -> Vec<usize> {
        let mut v: Vec<usize> = x.1.iter().map(|y| y.1).collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    let mut todo: Vec<usize> = Vec::new();
    for &f in faces {
        for (_, q) in beside(f) {
            if !faces.contains(&q) && !todo.contains(&q) && round(q).is_some_and(|x| behind(&x).contains(&f)) {
                todo.push(q);
            }
        }
    }
    if todo.is_empty() {
        return Layer::None;
    }
    // Runs: pieces that go on into each other across, over balls, and round corners.
    let mut runs: Vec<(f64, Vec<usize>)> = Vec::new();
    // Which lies on which.
    let mut on: Vec<(usize, usize)> = Vec::new();
    while let Some(f) = todo.pop() {
        if runs.iter().any(|x| x.1.contains(&f)) {
            continue;
        }
        let Some((r, _)) = round(f) else { continue };
        let mut run = vec![f];
        let mut k = 0;
        while k < run.len() {
            let c = run[k];
            k += 1;
            let mine = round(c).map_or(Vec::new(), |x| behind(&x));
            for (e, q) in beside(c) {
                if run.contains(&q) || faces.contains(&q) {
                    continue;
                }
                let Some(x) = round(q).filter(|x| (x.0 - r).abs() < LIKE * r.max(1.0)) else { continue };
                let theirs = behind(&x);
                if mine.contains(&q) || theirs.contains(&c) {
                    continue;
                }
                // (A hollow one does not go on in one that bulges.)
                if let (Some(a), Some(b)) = (round(c).and_then(|x| hollow(g, c, &x.1)), hollow(g, q, &x.1)) {
                    if a != b {
                        continue;
                    }
                }
                let ball = theirs.is_empty() || mine.is_empty();
                if smooth(g, e, c, q) || !ball && mine.iter().any(|m| theirs.contains(m)) {
                    run.push(q);
                }
            }
        }
        if runs.len() > 40 || run.len() > 200 {
            return Layer::Unclear("very many".into());
        }
        let me = runs.len();
        for &c in &run {
            for (_, q) in beside(c) {
                if !run.contains(&q) && !faces.contains(&q) && round(q).is_some_and(|x| behind(&x).contains(&c)) {
                    on.push((q, me));
                    todo.push(q);
                }
            }
        }
        runs.push((r, run));
    }
    let of = |f: usize| runs.iter().position(|x| x.1.contains(&f));
    let mut why = String::new();
    'run: for (k, (r, run)) in runs.iter().enumerate() {
        // (Two that lie on each other: the one between two faces only came last.)
        let two = |k: usize, round: &mut dyn FnMut(usize) -> Option<(f64, Vec<(usize, usize)>)>| runs[k].1.iter().all(|&f| round(f).is_some_and(|x| x.1.is_empty() || behind(&x).len() == 2));
        if !two(k, &mut round) {
            why += &format!("{run:?} not between two; ");
            continue;
        }
        if let Some(x) = on.iter().find(|x| x.1 == k && of(x.0).is_some_and(|o| o != k && two(o, &mut round))) {
            why += &format!("{run:?} under {}; ", x.0);
            continue;
        }
        let mut taken = Vec::new();
        for &f in run {
            let Some((_, sides)) = round(f) else { continue 'run };
            let &[a, b] = behind(&(0.0, sides.clone())).as_slice() else { continue };
            let Some((mid, _)) = crate::gfillet::mark(g, sides[0].0) else { continue 'run };
            taken.push(Taken { face: f, r: *r, mid, between: [a, b], reach: f64::INFINITY, over: false, one_of: false });
        }
        if taken.is_empty() {
            continue;
        }
        return Layer::Top(run.clone(), taken);
    }
    Layer::Unclear(why)
}

/// Rounds pulled outwards by d (inwards below zero): what they are is their radius, so that is what changes, until
/// the middle of each has gone that far; all that hang together and have one size go along. None where the
/// faces are no rounds of one size.
pub(crate) fn resized(g: &GBrep, faces: &[usize], d: f64) -> Option<R<GBrep>> {
    if crate::budget::env_on!("BZK_NO_ROUND_RESIZE") {
        return None;
    }
    let (all, mut taken) = runs(g, faces, true, false)?;
    let ef = crate::gshell::edge_faces(g);
    // The ball at a corner stands for the rounds that meet there.
    let own: Vec<usize> = faces.iter().map(|&f| {
        let Surface::Sphere(_, r) = g.faces[f].surf else { return taken.iter().position(|t| t.face == f) };
        let near: Vec<usize> = g.faces[f].wires.iter().flatten().flat_map(|u| ef[u.0].iter().map(|x| x.0)).collect();
        taken.iter().position(|t| near.contains(&t.face) && (t.r - r).abs() < LIKE * r.max(1.0))
    }).collect::<Option<_>>()?;
    let r = taken[*own.first()?].r;
    let alike = |x: f64| (x - r).abs() < LIKE * r.max(1.0);
    if !own.iter().all(|&k| alike(taken[k].r)) {
        return None;
    }
    // Half of how far a round turns, and whether outwards: by its normals at the two sides.
    let turn = |t: &Taken| {
        let side = |b: usize| {
            let e = g.faces[t.face].wires.iter().flatten().map(|u| u.0).find(|&e| ef[e].iter().any(|x| x.0 == b) && smooth(g, e, t.face, b))?;
            let p = crate::gfillet::mark(g, e)?.0;
            Some((p, crate::gfillet_chain::out_n(g, t.face, p)?))
        };
        let ((p, m), (q, n)) = (side(t.between[0])?, side(t.between[1])?);
        Some((0.5 * dot(m, n).clamp(-1.0, 1.0).acos(), dot(sub(p, q), sub(m, n)) > 0.0))
    };
    let (half, convex) = turn(&taken[own[0]])?;
    // Half a turn and more has no corner under it: the end of a slot.
    if !(half > 1e-3 && half < 1.4) {
        return None;
    }
    // Its edge is this far from its sides. (On curved walls not quite.)
    for t in &mut taken {
        t.reach = 2.0 * t.r * turn(t)?.0.min(1.4).tan();
    }
    // The middle of the round is this many radii off the corner.
    let k = corner_of(g, faces[0]).unwrap_or(1.0 / half.cos()) - 1.0;
    let new = if convex { r - d / k } else { r + d / k };
    if !(new > 1e-6 * r) {
        return Some(Err(format!("face edit: this round is gone when it is pulled by more than {:.4}", r * k)));
    }
    taken.iter_mut().filter(|t| alike(t.r)).for_each(|t| t.r = new);
    Some(put_again(g, &[], all, taken, &|h, _| Ok(h.clone())).and_then(|x| {
        // Outwards is more, inwards is less.
        let v = |g: &GBrep| crate::gmass::volume(g).or_else(|| crate::gmass::props(g).map(|p| p.volume));
        match (v(g), v(&x)) {
            (Some(a), Some(b)) if (b - a) * d > 0.0 => Ok(x),
            _ => Err("face edit: the round does not take this radius".into()),
        }
    }))
}

/// How far the corner that a ball rounds lies from the ball's middle, in radii: where the planes meet that touch
/// the ball where its rounds end.
fn corner_of(g: &GBrep, f: usize) -> Option<f64> {
    let Surface::Sphere(ax, _) = &g.faces[f].surf else { return None };
    let mut n: Vec<P3> = Vec::new();
    for &(e, fwd) in g.faces[f].wires.iter().flatten() {
        let ed = &g.edges[e];
        let m = unit(sub(g.verts[if fwd { ed.v0 } else { ed.v1 }].p, ax.o));
        let new = match &n[..] {
            [] => true,
            [a] => len(cross(*a, m)) > 0.05,
            [a, b, ..] => n.len() == 2 && dot(cross(*a, *b), m).abs() > 0.05,
        };
        if new {
            n.push(m);
        }
    }
    let &[a, b, c] = &n[..] else { return None };
    let x = mul(add(cross(a, b), add(cross(b, c), cross(c, a))), 1.0 / dot(cross(a, b), c));
    Some(len(x))
}

/// The solid without these rounds; its faces carry the number they had, from one, as their mark.
fn without(g: &GBrep, all: &[usize], taken: &[Taken]) -> R<GBrep> {
    let mut h = g.clone();
    h.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    // Those that lie on others first, which leaves plain edges for both.
    let below: Vec<usize> = taken.iter().filter(|t| t.over).flat_map(|t| t.between).filter(|f| all.contains(f)).collect();
    let by_turns = || -> R<GBrep> {
        let x = crate::gedit::remove_alone(&h, &all.iter().copied().filter(|f| !below.contains(f)).collect::<Vec<_>>())?;
        crate::gedit::remove_alone(&x, &(0..x.faces.len()).filter(|&k| below.iter().any(|&f| x.faces[k].tag as usize == f + 1)).collect::<Vec<_>>())
    };
    if below.is_empty() { crate::gedit::remove_alone(&h, all) } else { by_turns().or_else(|_| crate::gedit::remove_alone(&h, all)) }
}

/// The solid without the runs of rounds that these faces are pieces of. None where one is no round, or where
/// they are whole runs already.
pub(crate) fn whole_runs(g: &GBrep, faces: &[usize]) -> Option<GBrep> {
    let (all, taken) = runs(g, faces, true, false)?;
    if all.len() <= faces.len() {
        return None;
    }
    let mut r = without(g, &all, &taken).ok()?;
    r.faces.iter_mut().for_each(|f| f.tag = (f.tag as usize).checked_sub(1).and_then(|k| g.faces.get(k)).map_or(0, |x| x.tag));
    Some(r)
}

/// Whether the moved wall of this round goes over straight into what ends the face across: it lies in one plane
/// with a face that has an edge with that.
fn flush(m: &GBrep, ef: &[Vec<(usize, bool)>], t: &Taken, moved: &[usize]) -> bool {
    let of = |f: usize| (0..m.faces.len()).filter(move |&k| m.faces[k].tag as usize == f + 1);
    let [a, b] = t.between;
    let (wall, across) = match (moved.contains(&a), moved.contains(&b)) {
        (true, false) => (a, b),
        (false, true) => (b, a),
        _ => return false,
    };
    let Some(Surface::Plane(w)) = of(wall).next().map(|k| &m.faces[k].surf) else { return false };
    of(across).flat_map(|k| m.faces[k].wires.iter().flatten()).flat_map(|u| &ef[u.0]).any(|&(q, _)| {
        matches!(&m.faces[q].surf, Surface::Plane(x) if len(cross(x.z, w.z)) < 1e-9 && dot(sub(x.o, w.o), w.z).abs() < 1e-6) && m.faces[q].tag as usize != across + 1
    })
}

/// The rounds taken away, the faces moved, and the rounds put on the edges there are then.
fn put_again(g: &GBrep, faces: &[usize], all: Vec<usize>, mut taken: Vec<Taken>, edit: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> R<GBrep> {
    let say = |s: String| if crate::budget::env_on!("BZK_DEBUG_EDIT") { eprintln!("rounds again: {s}") };
    say(format!("{} faces taken away, {} rounds", all.len(), taken.len()));
    let mut run = || -> R<GBrep> {
        let h = without(g, &all, &taken)?;
        let on: Vec<usize> = faces
            .iter()
            .map(|&f| (0..h.faces.len()).find(|&k| h.faces[k].tag as usize == f + 1))
            .collect::<Option<_>>()
            .ok_or("face edit: a face that went with its rounds")?;
        let m = edit(&h, &on)?;
        // The edges between the two faces of each round, the nearest to where it was.
        let ef = crate::gshell::edge_faces(&m);
        let edge_of = |m: &GBrep, ef: &[Vec<(usize, bool)>], t: &Taken| -> Option<usize> {
            let was = inward(g, t);
            let is = |f: usize, k: usize| m.faces[f].tag as usize == t.between[k] + 1;
            (0..m.edges.len())
                .filter(|&e| matches!(ef[e][..], [(a, _), (b, _)] if is(a, 0) && is(b, 1) || is(a, 1) && is(b, 0)))
                .filter(|&e| was.is_none() || crate::gfillet::inner_edge(m, e).is_none_or(|x| Some(x) == was))
                .filter_map(|e| { let ed = &m.edges[e]; Some((crate::gbool::near_curve(ed.curve.as_ref()?, ed.t0, ed.t1, t.mid).0, e)) })
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .filter(|x| x.0 <= t.reach)
                .map(|x| x.1)
        };
        let mut edges: Vec<(f64, usize)> = Vec::new();
        // A round goes with a wall that the move uses up.
        let there = |f: usize| m.faces.iter().any(|x| x.tag as usize == f + 1);
        let mut met: Vec<(usize, usize)> = Vec::new();
        if faces.is_empty() && !taken.iter().filter(|t| !t.over).all(|t| t.between.iter().all(|&f| there(f))) {
            return Err("face edit: without its round a wall is gone".into());
        }
        for t in taken.iter().filter(|t| !t.over).filter(|t| t.between.iter().all(|&f| there(f))) {
            let Some(e) = edge_of(&m, &ef, t) else {
                // A wall that came to lie flush with what stood across it has no edge there any more.
                if flush(&m, &ef, t, faces) && !crate::budget::env_on!("BZK_NO_ROUND_FLUSH") {
                    say(format!("no edge for the round of face {}", t.face));
                    continue;
                }
                if t.one_of {
                    continue;
                }
                return Err("face edit: a round without its edge".into());
            };
            met.extend(t.between.map(|b| (t.face, b)));
            if !edges.iter().any(|x| x.1 == e) {
                edges.push((t.r, e));
            }
        }
        // Of several faces on a side each has its edge.
        if taken.iter().filter(|t| t.one_of && !t.over).flat_map(|t| t.between.map(|b| (t.face, b))).any(|x| there(x.1) && !met.contains(&x)) {
            return Err("face edit: a round without its edge".into());
        }
        // All of one size at once; of several, the larger first, or else the other way round.
        let mut sizes: Vec<f64> = Vec::new();
        for x in &edges {
            if !sizes.iter().any(|r| (r - x.0).abs() < LIKE * r.max(1.0)) {
                sizes.push(x.0);
            }
        }
        sizes.sort_by(|a, b| b.total_cmp(a));
        say(format!("edges {:?}", edges.iter().map(|x| (x.0, m.edges[x.1].v0, m.edges[x.1].v1)).collect::<Vec<_>>()));
        let put = |sizes: &[f64]| -> R<GBrep> {
            let mut x = m.clone();
            for r in sizes {
                let marks: Vec<_> = edges.iter().filter(|e| (e.0 - r).abs() < LIKE * r.max(1.0)).filter_map(|e| crate::gfillet::mark(&m, e.1)).collect();
                let mut es: Vec<usize> = marks.iter().map(|&k| crate::gfillet::find_mark(&x, k)).collect::<Option<_>>().ok_or("face edit: an edge that a larger round took")?;
                es.sort_unstable();
                es.dedup();
                x = crate::gfillet::blend(&x, &es, *r, true)?;
            }
            Ok(x)
        };
        let mut x = put(&sizes).or_else(|e| {
            if sizes.len() < 2 {
                return Err(e);
            }
            sizes.reverse();
            put(&sizes)
        })?;
        if x.solids.len() != g.solids.len() {
            return Err("face edit: the rounds do not come back".into());
        }
        // (Where none is to come back, what they lay on is gone.)
        if !edges.is_empty() && taken.iter().any(|t| t.over) && x.faces.len() != g.faces.len() {
            return Err("face edit: not all rounds come back".into());
        }
        // The new rounds carry the marks of those they stand for.
        let ef = crate::gshell::edge_faces(&x);
        taken.sort_by_key(|t| t.face);
        let mut new: Vec<Option<usize>> = (0..x.faces.len())
            .map(|f| {
                if x.faces[f].tag > 0 && x.faces[f].tag as usize <= g.faces.len() {
                    return Some(x.faces[f].tag as usize - 1);
                }
                let by: Vec<u32> = x.faces[f].wires.iter().flatten().flat_map(|u| ef[u.0].iter().map(|q| x.faces[q.0].tag)).collect();
                let p = x.faces[f].wires.iter().flatten().find_map(|u| crate::gfillet::mark(&x, u.0))?.0;
                taken.iter().filter(|t| !t.over).filter(|t| t.between.iter().all(|b| by.contains(&(*b as u32 + 1)))).min_by(|a, b| dist(a.mid, p).total_cmp(&dist(b.mid, p))).map(|t| t.face)
            })
            .collect();
        // Those on other rounds, now that these are known.
        for f in (0..x.faces.len()).filter(|&f| new[f].is_none()).collect::<Vec<_>>() {
            let by: Vec<Option<usize>> = x.faces[f].wires.iter().flatten().flat_map(|u| ef[u.0].iter().map(|q| new[q.0])).collect();
            let Some((p, _)) = x.faces[f].wires.iter().flatten().find_map(|u| crate::gfillet::mark(&x, u.0)) else { continue };
            new[f] = taken.iter().filter(|t| t.over && t.between.iter().all(|&b| by.contains(&Some(b)))).min_by(|a, b| dist(a.mid, p).total_cmp(&dist(b.mid, p))).map(|t| t.face);
        }
        for (f, k) in new.into_iter().enumerate() {
            x.faces[f].tag = k.map_or(0, |k| g.faces[k].tag);
        }
        Ok(x)
    };
    let r = run();
    if let Err(e) = &r {
        say(e.clone());
    }
    r
}
