//! Edits of single faces of a general B-rep: moving faces along their normal, giving walls a
//! draft, and taking faces away, with the faces around them extended or cut back to fit.
//!
//! An edit gives the selected faces new surfaces (or removes them and closes the gap) and keeps
//! everything else: the other surfaces, and how faces, edges and corners are connected. So only
//! the corners and edges beside the edited faces are solved again. A corner between unchanged
//! faces slides along the edge they share until it meets the moved face; any other corner is
//! where its surfaces meet. An edge is the section of its two surfaces between its new corners.
//!
//! Where the edit would need another arrangement (an edge shrinks to nothing or turns round,
//! wires of a face meet, a moved face runs into another part of the solid) it is refused.

use crate::gbrep::*;
use crate::geom::*;
use crate::gshell::{Con, Kind, aligned, circles_clear, edge_faces, kind_of, n_out, offset_surface, poly_in, sdist, solve_point, wire_polys, wires_clear};
use crate::gshell_free::free;
use crate::gshell_meet::{Meets, meet};
use std::f64::consts::TAU;

mod cells;
mod layer;

type R<T> = Result<T, String>;

pub enum Edit {
    /// Along the outward normal; negative cuts back.
    Offset(f64),
    /// Unit pull direction, height of the neutral plane along it, angle in radians: walls lean
    /// in along the pull for positive angles.
    Draft(P3, f64, f64),
    /// Each face onto a surface of its own, near enough for its neighbours to follow, with the
    /// rigid motion (rows of turn and shift) that takes it there where there is one.
    Onto(Vec<(Surface, Option<Rigid>)>),
}

/// Three rows: a turn, then a shift.
pub type Rigid = [f64; 12];

fn turned(m: &Rigid, v: P3) -> P3 {
    std::array::from_fn(|i| m[4 * i] * v[0] + m[4 * i + 1] * v[1] + m[4 * i + 2] * v[2])
}

fn carried(m: &Rigid, p: P3) -> P3 {
    let q = turned(m, p);
    std::array::from_fn(|i| q[i] + m[4 * i + 3])
}

/// A curve moved rigidly.
fn carried_curve(m: &Rigid, c: &Curve) -> Curve {
    c.moved(&Motion { pt: &|p| carried(m, p), dir: &|d| turned(m, d) })
}

fn no<T>(what: &str) -> R<T> {
    Err(format!("face edit: {what}"))
}

fn debug(what: impl Fn() -> String) {
    if std::env::var_os("BZK_DEBUG_EDIT").is_some() {
        eprintln!("{}", what());
    }
}

struct Size {
    scale: f64,
    tol: f64,
}

fn size(g: &GBrep) -> Size {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    let mut grow = |p: P3| {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    };
    for e in &g.edges {
        let Some(c) = &e.curve else { continue };
        (0..=8).for_each(|k| grow(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 8.0)));
    }
    let scale = dist(lo, hi);
    Size { scale, tol: (1e-9 * scale).max(1e-7) }
}

/// The solid without vertices and edges no face uses.
fn clean(g: &GBrep) -> GBrep {
    let mut c = g.clone();
    crate::gfillet::compact(&mut c);
    c
}

/// How spline faces and edges go on past their ends.
#[derive(Clone, Copy, PartialEq)]
enum Past {
    /// Their last polynomial piece goes on.
    Piece,
    /// Straight on, along the tangents at the end.
    Tangent,
}

/// The end of a spline with poles p goes on straight by l in the parameter.
fn straight_end(kn: &Knots, p: &[[f64; 4]], l: f64) -> Option<(Knots, Vec<[f64; 4]>)> {
    let (d, n) = (kn.deg, kn.n());
    let end = kn.k[n];
    if d == 0 || !(l > 0.0) || kn.k[n..].iter().any(|x| *x != end) || kn.k[n - 1] >= end || (p[n - 1][3] - p[n - 2][3]).abs() > 1e-12 * p[n - 1][3].abs() {
        return None;
    }
    let mut k = kn.k[..n + d].to_vec();
    k.extend(vec![end + l; d + 1]);
    let mut q = p.to_vec();
    q.extend((1..=d).map(|j| std::array::from_fn(|c| p[n - 1][c] + (p[n - 1][c] - p[n - 2][c]) * l / (end - kn.k[n - 1]) * j as f64)));
    Some((Knots { deg: d, k }, q))
}

/// Both ends straight on by the length `by`, at the pace of the slowest line of poles.
fn straight_on(kn: &Knots, lines: &[Vec<[f64; 4]>], by: f64) -> (Knots, Vec<Vec<[f64; 4]>>) {
    let turned = |kn: &Knots, ls: &[Vec<[f64; 4]>]| {
        (Knots { deg: kn.deg, k: kn.k.iter().rev().map(|x| -x).collect() }, ls.iter().map(|l| l.iter().rev().copied().collect()).collect::<Vec<Vec<[f64; 4]>>>())
    };
    let (mut k, mut ls) = (kn.clone(), lines.to_vec());
    for _ in 0..2 {
        let (n, d) = (k.n(), k.deg as f64);
        let pace = ls.iter().map(|l| d * len([0, 1, 2].map(|c| l[n - 1][c] / l[n - 1][3] - l[n - 2][c] / l[n - 2][3])) / (k.k[n] - k.k[n - 1])).fold(f64::INFINITY, f64::min);
        let (a, b) = k.domain();
        let l = if pace > 0.0 { (by / pace).min(b - a) } else { 0.0 };
        if let Some(r) = ls.iter().map(|x| straight_end(&k, x, l)).collect::<Option<Vec<_>>>() {
            k = r[0].0.clone();
            ls = r.into_iter().map(|x| x.1).collect();
        }
        (k, ls) = turned(&k, &ls);
    }
    (k, ls)
}

fn longer_curve(c: &Curve, by: f64, past: Past) -> Curve {
    let Curve::Nurbs(n) = c else { return c.clone() };
    let (a, b) = n.kn.domain();
    if past == Past::Piece || c.period().is_some() || dist(c.at(a), c.at(b)) < 1e-9 * by {
        return crate::gextend::curve(c, by);
    }
    let (kn, mut l) = straight_on(&n.kn, std::slice::from_ref(&n.pw), by);
    Curve::Nurbs(Shared::new(Nurbs { kn, pw: l.remove(0), rational: n.rational, periodic: false, spans: SpanCache::default() }))
}

fn longer_surface(s: &Surface, by: f64, past: Past) -> Surface {
    match s {
        Surface::Extrusion(c, d) => Surface::Extrusion(Box::new(longer_curve(c, by, past)), *d),
        Surface::Revolution(c, o, a) => Surface::Revolution(Box::new(longer_curve(c, by, past)), *o, *a),
        Surface::Nurbs(n) if past == Past::Tangent => {
            let mut n = (**n).clone();
            if !n.vclosed {
                let rows: Vec<Vec<[f64; 4]>> = n.pw.chunks(n.kv.n()).map(|r| r.to_vec()).collect();
                let (k, rows) = straight_on(&n.kv, &rows, by);
                (n.kv, n.pw) = (k, rows.concat());
            }
            if !n.uclosed {
                let nv = n.kv.n();
                let cols: Vec<Vec<[f64; 4]>> = (0..nv).map(|j| n.pw.iter().skip(j).step_by(nv).copied().collect()).collect();
                let (k, cols) = straight_on(&n.ku, &cols, by);
                n.pw = (0..k.n() * nv).map(|x| cols[x % nv][x / nv]).collect();
                n.ku = k;
            }
            n.patches = PatchCache::default();
            Surface::Nurbs(Shared::new(n))
        }
        s => crate::gextend::surface(s, by),
    }
}

/// Moves the given faces as `edit` says; their neighbours follow.
///
/// A face pushed or tilted that goes over smoothly into others takes these along where it cannot
/// move by itself (the wall of a plate with round corners, a face in two pieces).
pub fn edit(g: &GBrep, faces: &[usize], edit: Edit) -> R<GBrep> { edit_with(g, faces, edit, How { chain: true, step: true, rounds: true }) }

/// The ways an edit may take beside moving the faces themselves.
#[derive(Clone, Copy)]
struct How {
    /// With the faces that go on smoothly from them.
    chain: bool,
    /// With a wall between where a neighbour stays.
    step: bool,
    /// With the rounds beside them taken away and made again.
    rounds: bool,
}

/// `chain`: whether all that hangs together smoothly may come along; `step`: whether a flat face may leave a step
/// towards what it goes over into smoothly.
fn edit_with(g: &GBrep, faces: &[usize], edit: Edit, how: How) -> R<GBrep> {
    let _budget = crate::budget::guard();
    let by = if let &Edit::Offset(d) = &edit { Some(d) } else { None };
    edit_ways(g, faces, edit, how).inspect(|r| far(g, r, faces)).and_then(crate::gnarrow::unfolded).and_then(|r| welded(g, r, faces, by)).map_err(|e| if e.starts_with("two bound") { format!("face edit: {e}") } else { e })
}

/// Welded where it touches itself. Where flat faces come to lie flush with others, so that a face between them
/// has nothing left in between (a boss as wide as its plate, a rib up to the next one): by blocks put on or cut off.
fn welded(g: &GBrep, r: GBrep, faces: &[usize], by: Option<f64>) -> R<GBrep> {
    crate::gtouch::welded(g, r).or_else(|e| {
        let Some(d) = by.filter(|_| !crate::budget::env_on!("BZK_NO_FLUSH")) else { return Err(e) };
        by_slabs(g, faces, d).map_err(|x| {
            debug(|| format!("flush: {x}"));
            e
        })
    })
}

/// Flat faces one after the other, each by its block.
fn by_slabs(g: &GBrep, faces: &[usize], d: f64) -> R<GBrep> {
    let mut h = g.clone();
    h.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let mut most = 0.0;
    for &f in faces {
        let k = h.faces.iter().position(|x| x.tag as usize == f + 1).ok_or("a face is gone")?;
        most += (d * crate::gmass::face_props(&h, k).ok_or("a face without an area")?.area).abs();
        h = by_slab(&h, k, d, false).ok_or("a face that does not stand square to those beside it")??;
    }
    let volume = |g: &GBrep| crate::gmass::volume(g).or_else(|| crate::gmass::props(g).map(|p| p.volume)).ok_or("no volume");
    let by = (volume(&h)? - volume(g)?) * d.signum();
    if !(by > 0.0 && by <= most * (1.0 + 1e-9)) {
        return Err("not what the blocks hold".into());
    }
    h.faces.iter_mut().for_each(|f| f.tag = (f.tag as usize).checked_sub(1).and_then(|k| g.faces.get(k)).map_or(0, |x| x.tag));
    Ok(h)
}

/// The faces pulled outwards by d (pushed in below zero), as someone does it by hand: a round changes its radius
/// and the walls beside it stay, and rounds beside a pulled face go along with it as they are (a plate with a
/// rounded hole gets thicker, the hole stays as wide), where `Edit::Offset` offsets all that hangs together smoothly.
pub fn pull(g: &GBrep, faces: &[usize], d: f64) -> R<GBrep> {
    let _budget = crate::budget::guard();
    if let Some(x) = crate::gunround::resized(g, faces, d) {
        return x.and_then(|r| crate::gtouch::welded(g, r));
    }
    let volume = |g: &GBrep| crate::gmass::volume(g).or_else(|| crate::gmass::props(g).map(|p| p.volume));
    let done = |r: R<GBrep>| {
        let r = r.and_then(crate::gnarrow::unfolded).and_then(|r| welded(g, r, faces, Some(d))).ok()?;
        // Outwards is more, inwards is less.
        matches!((volume(g), volume(&r)), (Some(a), Some(b)) if (b - a) * d > 0.0).then_some(r)
    };
    // Where the faces do not move without the rounds beside them, there is no need to try that again below.
    let moves = std::cell::Cell::new(true);
    let along = if crate::budget::env_on!("BZK_NO_ROUNDS_ALONG") {
        None
    } else {
        let r = crate::gunround::with_rounds(g, faces, &|h, on| {
            let r = by_itself(h, on, &Edit::Offset(d));
            moves.set(r.is_ok());
            r.and_then(|r| welded(h, r, on, Some(d)))
        });
        moves.set(moves.get() && !matches!(&r, Some(Err(_))) || r.is_none());
        r
    };
    if let Some(r) = along.and_then(done) {
        return Ok(r);
    }
    if crate::budget::env_on!("BZK_NO_RING") {
        return edit(g, faces, Edit::Offset(d));
    }
    // Walls all round a slot move together, the rounds at its rim go along.
    let round = ring(g, faces);
    if let Some(r) = round.as_ref().and_then(|w| crate::gunround::with_rounds(g, w, &|h, on| by_itself(h, on, &Edit::Offset(d)).and_then(|r| welded(h, r, on, Some(d))))).and_then(done) {
        return Ok(r);
    }
    // What hangs together smoothly comes along only as far as it is one row of walls: over a round rim it
    // would be the face the wall ends on as well.
    let all = smooth_chain(g, faces);
    let flat = |f: usize| matches!(g.faces[f].surf, Surface::Plane(_) | Surface::Cyl(..) | Surface::Torus(..) | Surface::Sphere(..));
    let row = all.len() == faces.len() || !(faces.iter().all(|&f| matches!(g.faces[f].surf, Surface::Plane(_))) && all.iter().any(|&f| !faces.contains(&f) && corner_round(g, f)) && !crate::budget::env_on!("BZK_NO_CORNER_STAYS")) && (!all.iter().all(|&f| flat(f)) || axes(g, &all).iter().any(|&a| wall_chain(g, faces, a).len() == all.len()));
    debug(|| format!("chain, a row {row}: {}", all.iter().map(|&f| format!("{f}{}{:.90}", if corner_round(g, f) { " CORNER " } else { " " }, format!("{:?}", g.faces[f].surf))).collect::<Vec<_>>().join("\n   ")));
    edit_with(g, faces, Edit::Offset(d), How { chain: row, step: !crate::budget::env_on!("BZK_NO_PULL_STEP"), rounds: moves.get() }).or_else(|e| {
        let w = round.or_else(|| row.then_some(all)).unwrap_or_else(|| faces.to_vec());
        let Some((h, on)) = swallowed(g, &w, faces, d) else { return Err(e) };
        debug(|| format!("without the faces used up: {} of {} left", h.faces.len(), g.faces.len()));
        pull(&h, &on, d).map_err(|_| e)
    }).or_else(|e| layer::layer(g, faces, d).map_err(|x| {
        debug(|| format!("as a layer: {x}"));
        e
    }))
}

/// The solid without the faces beside these walls that go wholly when the walls are pushed in by d (the chamfer
/// of a hole made wider than it), and which faces the picked ones are then. None where there are none.
fn swallowed(g: &GBrep, walls: &[usize], faces: &[usize], d: f64) -> Option<(GBrep, Vec<usize>)> {
    if !(d < 0.0) || crate::budget::env_on!("BZK_NO_SWALLOWED") {
        return None;
    }
    let ef = edge_faces(g);
    let mut gone: Vec<usize> = Vec::new();
    for &w in walls {
        for &(e, _) in g.faces[w].wires.iter().flatten() {
            for &(q, _) in &ef[e] {
                if walls.contains(&q) || gone.contains(&q) {
                    continue;
                }
                // (A round goes along with the wall.)
                if let (Some(c), &[x, y]) = (&g.edges[e].curve, ef[e].as_slice()) {
                    if kind_of(g, &g.edges[e], c, &[x, y]) == Kind::Tangent {
                        continue;
                    }
                }
                // How deep it lies under the wall, at its edges.
                let near = g.faces[q].wires.iter().flatten().all(|u| {
                    let ed = &g.edges[u.0];
                    let Some(c) = &ed.curve else { return true };
                    (0..=8).all(|k| {
                        let p = c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0);
                        sdist(&g.faces[w].surf, p).is_some_and(|x| {
                            let x = if g.faces[w].rev { -x } else { x };
                            x < 1e-7 && x > d * (1.0 + 1e-9)
                        })
                    })
                });
                if near {
                    gone.push(q);
                }
            }
        }
    }
    if gone.is_empty() {
        return None;
    }
    let mut h = g.clone();
    h.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let mut h = remove_alone(&h, &gone).ok()?;
    let on = faces.iter().map(|&f| h.faces.iter().position(|x| x.tag as usize == f + 1)).collect::<Option<Vec<_>>>()?;
    h.faces.iter_mut().for_each(|f| f.tag = (f.tag as usize).checked_sub(1).and_then(|k| g.faces.get(k)).map_or(0, |x| x.tag));
    (h.faces.len() < g.faces.len()).then_some((h, on))
}

/// Whether a face is a round between two flat walls that would meet at a corner: one of them pulled does not move
/// the other.
fn corner_round(g: &GBrep, f: usize) -> bool {
    let Surface::Cyl(..) = &g.faces[f].surf else { return false };
    let ef = edge_faces(g);
    let mut n: Vec<P3> = Vec::new();
    for &(e, _) in g.faces[f].wires.iter().flatten() {
        let (Some(c), &[x, y]) = (&g.edges[e].curve, ef[e].as_slice()) else { continue };
        let q = if x.0 == f { y.0 } else { x.0 };
        if let (true, Surface::Plane(a)) = (q != f && kind_of(g, &g.edges[e], c, &[x, y]) == Kind::Tangent, &g.faces[q].surf) {
            n.push(mul(unit(cross(a.x, a.y)), if g.faces[q].rev { -1.0 } else { 1.0 }));
        }
    }
    n.iter().any(|a| n.iter().any(|b| dot(*a, *b).abs() < 0.98))
}

/// The axes of the cylinders among these faces.
fn axes(g: &GBrep, faces: &[usize]) -> Vec<P3> {
    let mut a: Vec<P3> = Vec::new();
    for &f in faces {
        if let Surface::Cyl(x, _) = &g.faces[f].surf {
            if a.iter().all(|y| dot(*y, x.z).abs() < 1.0 - 1e-12) {
                a.push(x.z);
            }
        }
    }
    a
}

/// The walls all round a slot, hole or boss that these faces are some of: each goes over smoothly into one at
/// either side, and some turn by half a circle, so that no corner is under them.
pub(crate) fn ring(g: &GBrep, faces: &[usize]) -> Option<Vec<usize>> {
    let ef = edge_faces(g);
    let near: Vec<usize> = smooth_chain(g, faces);
    axes(g, &near).into_iter().map(|a| wall_chain(g, faces, a)).find(|w| {
        let beside = |f: usize| g.faces[f].wires.iter().flatten().filter(|u| {
            let x = &ef[u.0];
            matches!(x[..], [(a, _), (b, _)] if a != b && w.contains(&a) && w.contains(&b))
                && g.edges[u.0].curve.as_ref().is_some_and(|c| kind_of(g, &g.edges[u.0], c, &[x[0], x[1]]) == Kind::Tangent)
        }).count();
        let half = |f: usize| matches!(&g.faces[f].surf, Surface::Cyl(x, _) if {
            // Half a turn: the normals at its two sides are opposite.
            let n: Vec<P3> = g.faces[f].wires.iter().flatten().filter_map(|u| { let e = &g.edges[u.0]; let c = e.curve.as_ref()?; let (p, q) = (c.at(e.t0), c.at(e.t1)); let t = sub(q, p); (dot(t, x.z).abs() > (1.0 - 1e-9) * len(t)).then(|| { let v = sub(p, x.o); sub(v, mul(x.z, dot(v, x.z))) }) }).collect();
            n.len() == 2 && dot(n[0], n[1]) < -0.98 * len(n[0]) * len(n[1])
        });
        w.len() > faces.len() && w.iter().all(|&f| beside(f) >= 2) && w.iter().any(|&f| half(f))
    })
}

/// Names the edges that went though they are neither at the faces, nor at one beside them, nor at one
/// beside those (to look for faults with).
fn far(g: &GBrep, r: &GBrep, faces: &[usize]) {
    if !crate::budget::env_on!("BZK_CHECK_FAR") {
        return;
    }
    let mut on: Vec<usize> = smooth_chain(g, faces);
    let vs = |f: usize| g.faces[f].wires.iter().flatten().flat_map(|u| [g.edges[u.0].v0, g.edges[u.0].v1]).collect::<Vec<_>>();
    for _ in 0..2 {
        let at: Vec<usize> = on.iter().flat_map(|&f| vs(f)).collect();
        on = (0..g.faces.len()).filter(|&f| vs(f).iter().any(|v| at.contains(v))).collect();
    }
    let free: Vec<usize> = on.iter().flat_map(|&f| g.faces[f].wires.iter().flatten().map(|u| u.0)).collect();
    for e in crate::gfillet::gone(g, r, &|e, _| free.contains(&e)) {
        let ed = &g.edges[e];
        eprintln!("changed far from the face: edge {e} at {:?}", ed.curve.as_ref().map(|c| c.at(0.5 * (ed.t0 + ed.t1))));
    }
}

fn edit_ways(g: &GBrep, faces: &[usize], edit: Edit, how: How) -> R<GBrep> {
    for &f in faces.iter().filter(|&&f| f < g.faces.len()) {
        debug(|| {
            let ef = edge_faces(g);
            let mut t = format!("face {f} rev {} {:?}", g.faces[f].rev, g.faces[f].surf);
            for &(e, fw) in g.faces[f].wires.iter().flatten() {
                let ed = &g.edges[e];
                for &(q, _) in ef[e].iter().filter(|x| x.0 != f) {
                    let kind = ed.curve.as_ref().map(|c| kind_of(g, ed, c, &[ef[e][0], ef[e][1]]) == Kind::Tangent);
                    t += &format!("\n   edge {e} {fw} {:?} -> {:?} smooth {kind:?} face {q}: {:?}", g.verts[ed.v0].p, g.verts[ed.v1].p, g.faces[q].surf);
                }
            }
            t
        });
    }
    let done = with_neighbours(g, faces, &edit, how);
    // A flat face that goes over smoothly into one that cannot come along leaves a step there.
    match (done, &edit, faces) {
        (Err(e), &Edit::Offset(d), &[f]) if how.step && !crate::budget::env_on!("BZK_NO_STEP") => match by_slab(g, f, d, true) {
            Some(Ok(h)) => Ok(h),
            Some(Err(x)) => {
                debug(|| format!("with a step: {x}"));
                Err(e)
            }
            None => Err(e),
        },
        (r, ..) => r,
    }
}

/// The edit by the faces alone, or with those that go on smoothly from them.
fn with_neighbours(g: &GBrep, faces: &[usize], edit: &Edit, how: How) -> R<GBrep> {
    let e = match by_itself(g, faces, edit) {
        Err(e) => e,
        ok => return ok,
    };
    // Last of all with the rounds beside them made again; a face put elsewhere does so at once, since
    // whoever moves it names the faces that come along.
    let on = |faces: &[usize]| match crate::gunround::with_rounds(g, faces, &|h, on| by_itself(h, on, edit)) {
        Some(Ok(h)) => Some(h),
        _ => None,
    };
    let again = |e: String| {
        // Walls that go over smoothly into each other lean together, as they do without the rounds.
        let walls = if let &Edit::Draft(pull, ..) = edit { wall_chain(g, faces, pull) } else { Vec::new() };
        if walls.len() > faces.len() && !crate::budget::env_on!("BZK_NO_WALL_CHAIN") {
            if let Some(h) = on(&walls) {
                return Ok(h);
            }
        }
        if how.rounds { on(faces).ok_or(e) } else { Err(e) }
    };
    if !how.chain || matches!(edit, Edit::Onto(_)) || crate::budget::env_on!("BZK_NO_CHAIN_MOVE") {
        return again(e);
    }
    let all = smooth_chain(g, faces);
    if all.len() == faces.len() {
        return again(e);
    }
    let x = match alone(g, &all, edit) {
        Err(x) => x,
        ok => return ok,
    };
    debug(|| format!("with {} smooth neighbours: {x}", all.len() - faces.len()));
    if let &Edit::Offset(d) = edit {
        match without_rounds(g, &all, d) {
            Some(Ok(h)) => return Ok(h),
            Some(Err(x)) => debug(|| format!("without the rounds used up: {x}")),
            None => {}
        }
    }
    again(e)
}

/// Nothing but the faces themselves moved.
fn by_itself(g: &GBrep, faces: &[usize], edit: &Edit) -> R<GBrep> {
    let e = match alone(g, faces, edit) {
        Err(e) => e,
        ok => return ok,
    };
    if let (&Edit::Offset(d), &[f]) = (edit, faces) {
        match by_slab(g, f, d, false).or_else(|| by_ring(g, f, d)) {
            Some(Ok(h)) => return Ok(h),
            Some(Err(x)) => debug(|| format!("by a body of its own: {x}")),
            None => {}
        }
    }
    if let &[f] = faces {
        // The last way of all: a refusal must not take long.
        let _part = crate::budget::part(2000);
        match target(g, f, edit).and_then(|to| cells::put(g, f, &to, false)) {
            Some(Ok(h)) => return Ok(h),
            Some(Err(x)) => debug(|| format!("by cells: {x}")),
            None => {}
        }
    }
    Err(e)
}

/// Where the edit puts a flat face: that plane, its normal out of the solid.
fn target(g: &GBrep, f: usize, edit: &Edit) -> Option<Ax> {
    let face = g.faces.get(f)?;
    let Surface::Plane(_) = &face.surf else { return None };
    let p = on_face(g, face).ok()?;
    let n = n_out(face, p, None);
    let s = match edit {
        &Edit::Offset(d) => return Some(Ax::new(madd(p, n, d), n, None)),
        &Edit::Draft(z, h, a) => leaning(&face.surf, p, n, z, h, a).ok()?,
        Edit::Onto(to) => to.first()?.0.clone(),
    };
    let Surface::Plane(a) = s else { return None };
    Some(Ax::new(a.o, if dot(a.z, n) > 0.0 { a.z } else { mul(a.z, -1.0) }, None))
}

/// A flat face whose neighbours all stand square to it, pushed by d: a slab on the face put on or
/// cut off. Edges may go then, and other parts of the solid be run into. With `step`, neighbours into
/// which it goes over smoothly stay as they are, with a wall between.
fn by_slab(g: &GBrep, f: usize, d: f64, step: bool) -> Option<R<GBrep>> {
    let face = &g.faces[f];
    let Surface::Plane(ax) = &face.surf else { return None };
    if crate::budget::env_on!("BZK_NO_SLAB") {
        return None;
    }
    let n = if face.rev { mul(ax.z, -1.0) } else { ax.z };
    let sz = size(g);
    let ef = edge_faces(g);
    // The neighbours, each with an edge towards it.
    let mut sides: Vec<(usize, usize)> = Vec::new();
    for &(e, _) in face.wires.iter().flatten() {
        let ed = &g.edges[e];
        let c = ed.curve.as_ref()?;
        let &[(a, _), (b, _)] = ef[e].as_slice() else { return None };
        let q = if a == f { b } else { a };
        let square = (0..=4).all(|i| {
            let p = c.at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / 4.0);
            [0.5, 1.0].iter().all(|k| sdist(&g.faces[q].surf, madd(p, n, k * d)).is_some_and(|x| x.abs() <= 1e-9 * sz.scale))
        });
        if q == f {
            return None;
        }
        if square {
            sides.push((e, q));
        } else if !step || kind_of(g, ed, c, &[ef[e][0], ef[e][1]]) != Kind::Tangent {
            return None;
        }
    }
    let run = || -> R<GBrep> {
        let mut slab = crate::gcreate::extrude_face(g, f, d)?;
        // Each face of the slab goes on from one of the solid's.
        for k in 0..slab.faces.len() {
            let p = on_face(&slab, &slab.faces[k])?;
            let up = dot(sub(p, ax.o), n);
            let flat = matches!(&slab.faces[k].surf, Surface::Plane(a) if len(cross(a.z, n)) < 1e-9);
            slab.faces[k].tag = if flat {
                f as u32 + 1
            } else {
                let foot = madd(p, n, -up);
                let off = |e: usize| {
                    let ed = &g.edges[e];
                    (0..=32).map(|i| dist(foot, ed.curve.as_ref().unwrap().at(ed.t0 + (ed.t1 - ed.t0) * i as f64 / 32.0))).fold(f64::INFINITY, f64::min)
                };
                let near = sides.iter().filter(|s| sdist(&g.faces[s.1].surf, p).is_some_and(|x| x.abs() <= 1e-7 * sz.scale)).min_by(|a, b| off(a.0).total_cmp(&off(b.0)));
                near.map_or(0, |s| s.1 as u32 + 1)
            };
        }
        with_body(g, slab, d > 0.0, &sz)
    };
    Some(run())
}

/// The solid with a body put on or cut off, whose faces are marked by the number (from 1) of the
/// face each goes on from. Faces that go on in one surface are joined, and keep the solid's marks.
fn with_body(g: &GBrep, body: GBrep, on: bool, sz: &Size) -> R<GBrep> {
    let mut h = g.clone();
    h.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let op = if on { crate::gbool::BoolOp::Fuse } else { crate::gbool::BoolOp::Cut };
    let mut h = crate::gbool::boolean(&h, &body, op)?;
    if h.faces.is_empty() {
        return no("nothing would be left");
    }
    let tags: Vec<u32> = h.faces.iter().map(|f| f.tag).collect();
    h = crate::gunify::unify_where(&h, &|a, b| tags[a] > 0 && tags[a] == tags[b]).0;
    crate::gunify::edges(&mut h, sz.scale);
    for f in &mut h.faces {
        f.tag = if f.tag == 0 { 0 } else { g.faces[f.tag as usize - 1].tag };
    }
    Ok(h)
}

/// A whole cylinder between two flat faces across it (a hole, a pin), its radius changed: the ring
/// between the two radii put on or cut off. It may then run into other parts of the solid.
fn by_ring(g: &GBrep, f: usize, d: f64) -> Option<R<GBrep>> {
    let face = &g.faces[f];
    let Surface::Cyl(ax, r) = &face.surf else { return None };
    if crate::budget::env_on!("BZK_NO_RING") {
        return None;
    }
    let sz = size(g);
    let ef = edge_faces(g);
    // The rims: heights along the axis and the faces there. The rest are seams.
    let mut rims: Vec<(f64, usize)> = Vec::new();
    for w in &face.wires {
        for &(e, _) in w {
            let ed = &g.edges[e];
            let c = ed.curve.as_ref()?;
            let &[(a, _), (b, _)] = ef[e].as_slice() else { return None };
            if a == b {
                continue;
            }
            let q = if a == f { b } else { a };
            let whole = matches!(c, Curve::Circle { .. }) && ed.v0 == ed.v1;
            let across = matches!(&g.faces[q].surf, Surface::Plane(p) if len(cross(p.z, ax.z)) < 1e-9);
            if !whole || !across {
                return None;
            }
            rims.push((dot(sub(c.at(ed.t0), ax.o), ax.z), q));
        }
    }
    rims.sort_by(|a, b| a.0.total_cmp(&b.0));
    let &[(lo, below), (hi, above)] = rims.as_slice() else { return None };
    let r1 = if face.rev { r - d } else { r + d };
    let run = || -> R<GBrep> {
        if r1 < 1e-6 * sz.scale || hi - lo < 1e-6 * sz.scale {
            return no("a face shrinks to nothing");
        }
        let circle = |r: f64| vec![crate::gcreate::Seg2::Circle { c: [0.0; 2], r }];
        let p = crate::gcreate::Profile { o: madd(ax.o, ax.z, lo), n: ax.z, x: ax.x, loops: vec![circle(r.max(r1)), circle(r.min(r1))] };
        let mut ring = crate::gcreate::extrude(&p, hi - lo)?;
        for k in 0..ring.faces.len() {
            let at = dot(sub(on_face(&ring, &ring.faces[k])?, ax.o), ax.z);
            ring.faces[k].tag = 1 + match &ring.faces[k].surf {
                Surface::Plane(_) => if at < 0.5 * (lo + hi) { below } else { above },
                _ => f,
            } as u32;
        }
        let h = with_body(g, ring, d > 0.0, &sz)?;
        // The wall must still be there: a hole wider than the solid is none.
        let wall = |q: &crate::gbrep::GFace| matches!(&q.surf, Surface::Cyl(a, x) if (x - r1).abs() < 1e-7 * sz.scale
            && len(cross(a.z, ax.z)) < 1e-9 && len(cross(sub(a.o, ax.o), ax.z)) < 1e-7 * sz.scale);
        if !h.faces.iter().any(wall) {
            return no("the face would be gone");
        }
        Ok(h)
    };
    Some(run())
}

/// The faces moved by d where some of them are rounds that this uses up: the edges below them
/// are sharp then.
fn without_rounds(g: &GBrep, faces: &[usize], d: f64) -> Option<R<GBrep>> {
    if crate::budget::env_on!("BZK_NO_ROUNDS_USED_UP") {
        return None;
    }
    let least = 1e-6 * size(g).scale;
    let used_up = |&f: &usize| {
        let face = &g.faces[f];
        let Ok(p) = on_face(g, face) else { return false };
        // The centre of the round beside p.
        let (o, r) = match &face.surf {
            Surface::Cyl(ax, r) => (madd(ax.o, ax.z, dot(sub(p, ax.o), ax.z)), *r),
            Surface::Sphere(ax, r) => (ax.o, *r),
            Surface::Torus(ax, big, r) => {
                let v = sub(p, ax.o);
                let out = sub(v, mul(ax.z, dot(v, ax.z)));
                (madd(ax.o, unit(out), *big), *r)
            }
            _ => return false,
        };
        let convex = dot(n_out(face, p, None), sub(p, o)) > 0.0;
        r + if convex { d } else { -d } < least
    };
    let (gone, stay): (Vec<usize>, Vec<usize>) = faces.iter().partition(|f| used_up(f));
    if gone.is_empty() || stay.is_empty() {
        return None;
    }
    // Which faces are which afterwards: by a number in place of their mark.
    let mut h = g.clone();
    h.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let back = |mut h: GBrep| {
        for f in &mut h.faces {
            f.tag = if f.tag == 0 { 0 } else { g.faces[f.tag as usize - 1].tag };
        }
        h
    };
    Some(remove(&h, &gone).and_then(|h| {
        let on: Vec<usize> = (0..h.faces.len()).filter(|&k| h.faces[k].tag > 0 && stay.contains(&(h.faces[k].tag as usize - 1))).collect();
        alone(&h, &on, &Edit::Offset(d)).map(back)
    }))
}

/// The faces, all of them walls along this direction, with the walls that go over smoothly into them.
/// None where one is no such wall.
fn wall_chain(g: &GBrep, faces: &[usize], along: P3) -> Vec<usize> {
    let wall = |f: usize| match &g.faces[f].surf {
        Surface::Plane(f) => dot(f.z, along).abs() < 1e-9,
        Surface::Cyl(f, _) => (dot(f.z, along).abs() - 1.0).abs() < 1e-12,
        Surface::Extrusion(_, d) => (dot(*d, along).abs() - dot(*d, *d).sqrt()).abs() < 1e-12 * dot(*d, *d).sqrt(),
        _ => false,
    };
    if faces.iter().any(|&f| !wall(f)) { Vec::new() } else { chain_of(g, faces, &wall) }
}

/// The faces and all that go over smoothly into them, one after another.
fn smooth_chain(g: &GBrep, faces: &[usize]) -> Vec<usize> { chain_of(g, faces, &|_| true) }

fn chain_of(g: &GBrep, faces: &[usize], of: &dyn Fn(usize) -> bool) -> Vec<usize> {
    let ef = edge_faces(g);
    let mut next: Vec<Vec<usize>> = vec![Vec::new(); g.faces.len()];
    for (ed, fs) in g.edges.iter().zip(&ef) {
        if let (Some(c), &[(a, da), (b, db)]) = (&ed.curve, fs.as_slice()) {
            if a != b && kind_of(g, ed, c, &[(a, da), (b, db)]) == Kind::Tangent {
                next[a].push(b);
                next[b].push(a);
            }
        }
    }
    let mut all = faces.to_vec();
    let mut k = 0;
    while k < all.len() {
        for &f in &next[all[k]] {
            if !all.contains(&f) && of(f) {
                all.push(f);
            }
        }
        k += 1;
    }
    all
}

fn alone(g: &GBrep, faces: &[usize], edit: &Edit) -> R<GBrep> {
    let e = match edited(g, faces, edit, Past::Piece) {
        Err(e) => e,
        ok => return ok,
    };
    // A cubic piece that goes on can turn back soon; the tangents do not.
    let splines = |f: &GFace| matches!(f.surf, Surface::Nurbs(_) | Surface::Extrusion(..) | Surface::Revolution(..));
    if !retrace() || !g.faces.iter().any(splines) {
        return Err(e);
    }
    edited(g, faces, edit, Past::Tangent).map_err(|x| {
        debug(|| format!("straight on: {x}"));
        e
    })
}

fn edited(g: &GBrep, faces: &[usize], edit: &Edit, past: Past) -> R<GBrep> {
    if faces.is_empty() || faces.iter().any(|&f| f >= g.faces.len()) {
        return no("no such face");
    }
    let mut g = clean(g);
    let sz = size(&g);
    straighten(&mut g, faces, &sz);
    let g = &g;
    let mut surfs: Vec<Surface> = g.faces.iter().map(|f| f.surf.clone()).collect();
    let mut shift = vec![0.0; g.faces.len()];
    let mut rigid: Vec<Option<Rigid>> = vec![None; g.faces.len()];
    for (k, &fi) in faces.iter().enumerate() {
        let f = &g.faces[fi];
        let p = on_face(g, f)?;
        let n = n_out(f, p, None);
        surfs[fi] = match edit {
            &Edit::Offset(d) => {
                shift[fi] = d;
                if sdist(&f.surf, p).is_none() {
                    return no("a face of this kind cannot be moved yet");
                }
                let span = if matches!(f.surf, Surface::Extrusion(..)) || free(&f.surf) {
                    let (lo, hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
                    wire_polys(g, f, f64::INFINITY).iter().flatten().fold((lo, hi), |m, q| ([m.0[0].min(q[0]), m.0[1].min(q[1])], [m.1[0].max(q[0]), m.1[1].max(q[1])]))
                } else {
                    ([0.0; 2], [0.0; 2])
                };
                offset_surface(&f.surf, p, n, d, 1e-7 * sz.scale, span, 1e-10 * sz.scale).map_err(|e| e.replace("shell:", "face edit:"))?
            }
            &Edit::Draft(z, h, a) => leaning(&f.surf, p, n, z, h, a)?,
            Edit::Onto(to) => {
                let (s, by) = to.get(k).ok_or("face edit: a face without a place to go")?;
                rigid[fi] = *by;
                let uv = s.invert(p, None);
                shift[fi] = dot(sub(s.at(uv[0], uv[1]), p), n);
                s.clone()
            }
        };
    }
    // Faces and edges beside the moved ones may have to go on past their ends.
    let mut h = g.clone();
    let by = match edit {
        Edit::Offset(d) => 4.0 * d.abs(),
        Edit::Draft(.., a) => sz.scale * a.tan().abs(),
        // How far the faces' corners have to go.
        Edit::Onto(_) => faces.iter().flat_map(|&f| g.faces[f].wires.iter().flatten().map(move |u| (f, u.0))).fold(sz.tol, |m, (f, e)| {
            let p = g.verts[g.edges[e].v0].p;
            let uv = surfs[f].invert(p, None);
            m.max(4.0 * dist(p, surfs[f].at(uv[0], uv[1])))
        }),
    };
    let mut near = vec![false; g.verts.len()];
    for &(e, _) in faces.iter().flat_map(|&f| g.faces[f].wires.iter().flatten()) {
        near[g.edges[e].v0] = true;
        near[g.edges[e].v1] = true;
    }
    for (fi, f) in g.faces.iter().enumerate() {
        let splines = matches!(f.surf, Surface::Nurbs(_) | Surface::Extrusion(..) | Surface::Revolution(..));
        if splines && !faces.contains(&fi) && f.wires.iter().flatten().any(|&(e, _)| near[g.edges[e].v0] || near[g.edges[e].v1]) {
            surfs[fi] = longer_surface(&f.surf, by, past);
            h.faces[fi].surf = surfs[fi].clone();
        }
    }
    let longer: Vec<Option<Curve>> = g
        .edges
        .iter()
        .map(|e| match &e.curve {
            Some(c @ Curve::Nurbs(_)) if near[e.v0] != near[e.v1] || near[e.v0] && e.v0 != e.v1 => Some(longer_curve(c, by, past)),
            _ => None,
        })
        .collect();
    let (set, fresh, turned) = part(&mut h, &surfs, faces, &shift, &longer, &sz)?;
    let mut was: Vec<usize> = (0..g.faces.len()).collect();
    for m in turned {
        was.push(m);
        surfs.push(surfs[m].clone());
        shift.push(0.0);
        rigid.push(None);
    }
    let h = refit(h, &surfs, faces, &shift, &rigid, &longer, &set, &fresh, &sz)?;
    let grows = if let &Edit::Offset(d) = edit { d } else { 0.0 };
    sound(g, h, &was, grows, &sz)
}

/// Spline edges at the corners of the faces that are straight lines, written as such.
fn straighten(g: &mut GBrep, faces: &[usize], sz: &Size) {
    let mut near = vec![false; g.verts.len()];
    for &(e, _) in faces.iter().flat_map(|&f| g.faces[f].wires.iter().flatten()) {
        near[g.edges[e].v0] = true;
        near[g.edges[e].v1] = true;
    }
    for ed in &mut g.edges {
        let Some(c @ Curve::Nurbs(_)) = &ed.curve else { continue };
        let (p, q) = (c.at(ed.t0), c.at(ed.t1));
        let l = dist(p, q);
        if !(near[ed.v0] || near[ed.v1]) || l < 10.0 * sz.tol {
            continue;
        }
        let d = mul(sub(q, p), 1.0 / l);
        let mut last = 0.0;
        let straight = (1..=32).all(|k| {
            let w = sub(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0), p);
            let s = dot(w, d);
            let ok = s > last && len(sub(w, mul(d, s))) <= 0.1 * sz.tol;
            last = s;
            ok
        });
        if !straight {
            continue;
        }
        let line = Curve::Line { p, d };
        for (f, pc, pc2) in &mut ed.pcs {
            let a = pc.at(ed.t0);
            let np = pcurve(&line, 0.0, l, &g.faces[*f].surf, 1e-9 * sz.scale, Some(a)).0;
            if let Some(p2) = pc2 {
                let b = p2.at(ed.t0);
                *p2 = np.shifted(b[0] - a[0], b[1] - a[1]);
            }
            *pc = np;
        }
        (ed.curve, ed.t0, ed.t1) = (Some(line), 0.0, l);
    }
}

/// Where an unchanged edge that ends at a corner meets the moved face: its parameter, the place,
/// and whether the edge gets shorter.
fn meets(h: &GBrep, e: usize, end: usize, longer: &[Option<Curve>], on: [&Surface; 2], s: &Surface, sz: &Size) -> Option<(P3, bool)> {
    let ed = &h.edges[e];
    let c = longer.get(e).and_then(|c| c.as_ref()).or(ed.curve.as_ref())?;
    let (t0, other) = if end == 0 { (ed.t0, ed.t1) } else { (ed.t1, ed.t0) };
    let Some(t) = slide(c, t0, s, sz) else {
        debug(|| format!("edge {e} from {:?} at {t0} meets nothing in {:?}: {:?}", c.at(t0), c.domain(), (0..=12).map(|k| { let (a, b) = c.domain(); c.at(a + (b - a) * k as f64 / 12.0) }).collect::<Vec<_>>()));
        return None;
    };
    let mut p = c.at(t);
    if matches!(c, Curve::Nurbs(_)) {
        // The spline is only near its faces.
        debug(|| format!("spline edge {e} from {:?} at {t0} to {p:?} at {t}, domain {:?}, old range {} {}", c.at(t0), c.domain(), ed.t0, ed.t1));
        p = solve_point(&[Con::Surf(on[0]), Con::Surf(on[1]), Con::Surf(s)], p, sz.scale).filter(|r| r.1 > 1e-8)?.0;
    }
    Some((p, (t - t0) * (other - t0) > 0.0))
}

/// Where more than three faces meet in a corner of a moved face and the edges between the others
/// no longer meet it in one place, the corner comes apart. If the moved face cuts those edges
/// off, each ends in a corner of its own, with an edge of the moved face between one and the
/// next. If it moves away from them they still meet where they did, and an edge between the moved
/// face's two neighbours goes on from there: along the common surface where both are parts of one,
/// and where the two meet in a line that never reaches the moved face, the face between them
/// goes on past the corner, looking the other way. Returns the new corners' places, the new edges, and
/// for every new face the one it goes on from.
fn part(h: &mut GBrep, surfs: &[Surface], changed: &[usize], shift: &[f64], longer: &[Option<Curve>], sz: &Size) -> R<(Vec<(usize, P3)>, Vec<usize>, Vec<usize>)> {
    let mut set = Vec::new();
    let mut new: Vec<(usize, [usize; 2])> = Vec::new();
    let mut turned: Vec<usize> = Vec::new();
    let cs = crate::gshell_joins::corners(h);
    for (v, here) in cs.iter().enumerate() {
        let at: Vec<usize> = (0..here.len()).filter(|&k| changed.contains(&here[k].0)).collect();
        if at.len() != 1 || here.len() < 4 || here.iter().any(|c| h.edges[c.1.0].curve.is_none()) {
            continue;
        }
        // The other corners in order, from the edge that leaves the moved face's.
        let first = here[at[0]];
        let mut fan = vec![first];
        while fan.len() < here.len() {
            let last = fan.last().unwrap().2;
            let Some(n) = here.iter().find(|c| c.1 == last) else { break };
            if fan.iter().any(|c| c.1 == n.1) {
                break;
            }
            fan.push(*n);
        }
        if fan.len() != here.len() {
            continue;
        }
        let face = first.0;
        let near = 4.0 * sz.tol.max(h.verts[v].tol.min(1e-4 * sz.scale));
        let ks = 1..fan.len() - 1;
        let hits: Vec<Option<(P3, bool)>> = ks.clone().map(|k| meets(h, fan[k].2.0, fan[k].2.1, longer, [&surfs[fan[k].0], &surfs[fan[k + 1].0]], &surfs[face], sz)).collect();
        if let Some(Some((p, _))) = hits.first() {
            if hits.iter().all(|x| x.is_some_and(|x| dist(x.0, *p) <= near)) {
                continue;
            }
        }
        let p = h.verts[v].p;
        let old = h.verts[v].clone();
        let edge = |h: &mut GBrep, a: usize, b: usize, beside: [(usize, (usize, usize)); 2]| {
            let (p, q) = (h.verts[a].p, h.verts[b].p);
            // Its first parameters on each curved face, near those of an edge of the face there.
            let pcs = beside
                .iter()
                .filter(|x| !matches!(surfs[x.0], Surface::Plane(_)))
                .map(|&(f, (e, i))| {
                    let ed = &h.edges[e];
                    let near = ed.pcs.iter().find(|x| x.0 == f).map(|x| x.1.at(if i == 0 { ed.t0 } else { ed.t1 }));
                    (f, PCurve::Line { o: surfs[f].invert(p, near), d: [0.0; 2] }, None)
                })
                .collect();
            h.edges.push(GEdge { curve: Some(Curve::Line { p, d: unit(sub(q, p)) }), t0: 0.0, t1: dist(p, q), v0: a, v1: b, tol: sz.tol, pcs });
            h.edges.len() - 1
        };
        let end_at = |h: &mut GBrep, e: (usize, usize), v: usize| if e.1 == 0 { h.edges[e.0].v0 = v } else { h.edges[e.0].v1 = v };
        if hits.iter().all(|x| x.is_some_and(|x| x.1)) {
            // Corners along the moved face, one after another; neighbours in one place are one.
            let mut vs: Vec<usize> = Vec::new();
            for x in &hits {
                let q = x.unwrap().0;
                if vs.last().is_none_or(|&w| dist(h.verts[w].p, q) > near) {
                    h.verts.push(GVert { p: q, tol: sz.tol.max(old.tol.min(sz.tol * 10.0)) });
                    set.push((h.verts.len() - 1, q));
                }
                vs.push(h.verts.len() - 1);
            }
            for (k, &w) in ks.clone().zip(&vs) {
                end_at(h, fan[k].2, w);
            }
            end_at(h, first.2, vs[0]);
            end_at(h, first.1, *vs.last().unwrap());
            for k in 1..vs.len() {
                if vs[k] != vs[k - 1] {
                    new.push((edge(h, vs[k - 1], vs[k], [(face, first.2), (fan[k + 1].0, fan[k + 1].1)]), [face, fan[k + 1].0]));
                }
            }
        } else if hits.iter().all(|x| x.is_none_or(|x| !x.1)) {
            let (a, b) = (fan[1], fan[fan.len() - 1]);
            if a.0 == b.0 {
                debug(|| format!("corner v{v} {p:?} comes apart: {hits:?}, one face twice"));
                return no("a corner comes apart");
            }
            let start = madd(p, n_out(&h.faces[face], p, None), shift[face]);
            let (na, nm) = (n_out(&h.faces[a.0], p, None), n_out(&h.faces[face], p, None));
            let one = one_surface() && dot(na, n_out(&h.faces[b.0], p, None)) > 1.0 - 1e-9 && same(&surfs[a.0], &surfs[b.0]) && len(cross(na, nm)) > 1e-3;
            let cons = if one {
                // Any line of the surface would do: the steepest.
                [Con::Surf(&surfs[a.0]), Con::Plane(p, unit(cross(na, nm))), Con::Surf(&surfs[face])]
            } else {
                [Con::Surf(&surfs[a.0]), Con::Surf(&surfs[b.0]), Con::Surf(&surfs[face])]
            };
            let hit = [start, p].into_iter().find_map(|x| solve_point(&cons, x, sz.scale).filter(|r| r.1 > 1e-8));
            if let (None, 4, [Some((p1, _)), Some((p2, _))], true) = (hit, fan.len(), hits.as_slice(), one_surface()) {
                let m = fan[2].0;
                let flat = [a.0, b.0, m, face].iter().all(|&f| matches!(surfs[f], Surface::Plane(_)));
                let up = cross(sub(*p1, p), sub(*p2, p));
                if flat && dist(*p1, *p2) > near && len(up) > 1e-6 * dist(*p1, p) * dist(*p2, p) {
                    let w = [*p1, *p2].map(|q| {
                        h.verts.push(GVert { p: q, tol: sz.tol });
                        set.push((h.verts.len() - 1, q));
                        h.verts.len() - 1
                    });
                    end_at(h, first.2, w[0]);
                    end_at(h, first.1, w[1]);
                    let side = [edge(h, v, w[0], [(a.0, a.2), (m, a.2)]), edge(h, v, w[1], [(b.0, b.1), (m, b.1)])];
                    let foot = edge(h, w[0], w[1], [(face, first.2), (m, a.2)]);
                    new.extend([(side[0], [a.0, a.0]), (side[1], [b.0, b.0]), (foot, [face, face])]);
                    let mut f = h.faces[m].clone();
                    f.rev = !f.rev;
                    f.wires = vec![vec![(side[0], true), (foot, true), (side[1], false)]].into();
                    let Surface::Plane(ax) = &surfs[m] else { unreachable!() };
                    if dot(up, ax.z) < 0.0 {
                        f.wires = vec![vec![(side[1], true), (foot, false), (side[0], false)]].into();
                    }
                    let shell = h.shells.iter_mut().find(|s| s.contains(&m)).ok_or("face edit: a face without a shell")?;
                    shell.push(h.faces.len());
                    h.faces.push(f);
                    turned.push(m);
                    continue;
                }
            }
            let Some((q, _)) = hit else {
                debug(|| format!("corner v{v} {p:?} comes apart: {hits:?}, no corner for {:?} {:?} {:?}", surfs[a.0], surfs[b.0], surfs[face]));
                return no("a corner comes apart");
            };
            if dist(q, p) <= near {
                return no("a corner comes apart");
            }
            h.verts.push(GVert { p: q, tol: sz.tol });
            let w = h.verts.len() - 1;
            set.push((w, q));
            end_at(h, first.2, w);
            end_at(h, first.1, w);
            new.push((edge(h, v, w, [(a.0, a.2), (b.0, b.1)]), [a.0, b.0]));
        } else {
            debug(|| format!("corner v{v} {p:?} comes apart: {hits:?}"));
            return no("a corner comes apart");
        }
    }
    mend(h, &new)?;
    // The new faces lie on the right side of their edges.
    let uses = edge_faces(h);
    let wrong = |&(e, _): &(usize, [usize; 2])| match uses[e][..] {
        [(a, x), (b, y)] => (x ^ h.faces[a].rev) == (y ^ h.faces[b].rev),
        _ => true,
    };
    if !turned.is_empty() && new.iter().any(wrong) {
        return no("a corner comes apart");
    }
    Ok((set, new.into_iter().map(|x| x.0).collect(), turned))
}

/// Puts new edges, each with its two faces, into those faces' wires where these have a gap.
fn mend(h: &mut GBrep, new: &[(usize, [usize; 2])]) -> R<()> {
    let ends = |h: &GBrep, (e, fw): (usize, bool)| if fw { (h.edges[e].v0, h.edges[e].v1) } else { (h.edges[e].v1, h.edges[e].v0) };
    let mut faces: Vec<usize> = new.iter().flat_map(|x| x.1).collect();
    faces.sort_unstable();
    faces.dedup();
    for f in faces {
        let mut left: Vec<usize> = new.iter().filter(|x| x.1.contains(&f)).map(|x| x.0).collect();
        // Edges of a new face are in its own wire already.
        for w in 0..h.faces[f].wires.len() {
            let old = h.faces[f].wires[w].clone();
            let mut wire = Vec::with_capacity(old.len() + left.len());
            for (k, &u) in old.iter().enumerate() {
                wire.push(u);
                let (mut at, to) = (ends(h, u).1, ends(h, old[(k + 1) % old.len()]).0);
                while at != to {
                    let Some(i) = left.iter().position(|&e| h.edges[e].v0 == at || h.edges[e].v1 == at) else { return no("a corner comes apart") };
                    let e = left.remove(i);
                    let fw = h.edges[e].v0 == at;
                    wire.push((e, fw));
                    at = ends(h, (e, fw)).1;
                }
            }
            h.faces[f].wires[w] = wire;
        }
        if !left.is_empty() {
            return no("a corner comes apart");
        }
    }
    Ok(())
}

/// A point of the face, on its boundary.
fn on_face(g: &GBrep, f: &GFace) -> R<P3> {
    let Some(&(e, _)) = f.wires.iter().flatten().find(|&&(e, _)| g.edges[e].curve.is_some()) else {
        return no("a face without edges");
    };
    let ed = &g.edges[e];
    let p = ed.curve.as_ref().unwrap().at(0.5 * (ed.t0 + ed.t1));
    let uv = f.surf.invert(p, None);
    Ok(f.surf.at(uv[0], uv[1]))
}

/// The wall turned about its line (or circle) in the neutral plane.
fn leaning(s: &Surface, p: P3, n: P3, z: P3, h: f64, angle: f64) -> R<Surface> {
    if (len(z) - 1.0).abs() > 1e-9 || !(angle.abs() < 0.24 * TAU) {
        return no("not a draft");
    }
    match s {
        Surface::Plane(a) => {
            // Its normal turned towards the pull, about the line it has in the neutral plane.
            let across = sub(n, mul(z, dot(n, z)));
            let w = len(across);
            if w < 1e-9 {
                return no("draft of a face across the pull");
            }
            let lean = dot(n, z).atan2(w) + angle;
            if lean.abs() > 0.249 * TAU {
                return no("draft past the pull's plane");
            }
            let flat = mul(across, 1.0 / w);
            // Down the wall to the neutral plane.
            let down = sub(z, mul(n, dot(z, n)));
            let o = madd(p, down, (h - dot(p, z)) / dot(down, z));
            let m = add(mul(flat, lean.cos()), mul(z, lean.sin()));
            let m = if dot(n, a.z) >= 0.0 { m } else { mul(m, -1.0) };
            let right = dot(cross(a.x, a.y), a.z) > 0.0;
            let b = Ax::new(o, m, Some(a.x));
            Ok(Surface::Plane(if right { b } else { Ax { y: mul(b.y, -1.0), ..b } }))
        }
        Surface::Cyl(a, r) if len(cross(a.z, z)) < 1e-9 => {
            let up = dot(a.z, z).signum();
            let o = madd(a.o, a.z, up * (h - dot(a.o, z)));
            let outward = dot(n, sub(p, a.o)) > 0.0;
            Ok(Surface::Cone(Ax { o, ..*a }, *r, if outward { -up * angle } else { up * angle }))
        }
        // A cone leans further, about the circle it has in the neutral plane.
        Surface::Cone(a, r, by) if len(cross(a.z, z)) < 1e-9 => {
            let along = dot(a.z, z).signum() * (h - dot(a.o, z));
            let there = r + along * by.tan();
            if there <= 0.0 {
                return no("draft about a plane past the tip");
            }
            let outward = dot(n, sub(p, a.o)) - dot(n, a.z) * dot(sub(p, a.o), a.z) > 0.0;
            let by = by - angle * dot(a.z, z).signum() * if outward { 1.0 } else { -1.0 };
            if by.abs() > 0.249 * TAU {
                return no("draft past the pull's plane");
            }
            Ok(Surface::Cone(Ax { o: madd(a.o, a.z, along), ..*a }, there, by))
        }
        _ => no("draft of a face of this kind"),
    }
}

/// Where the curve, followed from t0, meets the surface.
fn slide(c: &Curve, t0: f64, s: &Surface, sz: &Size) -> Option<f64> {
    let speed = len(c.d1(t0).1).max(1e-300);
    let h = 1e-6 * sz.scale / speed;
    let mut t = t0;
    let (lo, hi) = c.domain();
    if c.period().is_none() && lo.is_finite() && nearest() {
        // A spline can cross several times, and Newton steps leap to any of them: from the nearest one.
        let f0 = sdist(s, c.at(t0))?;
        if f0.abs() > 1e-10 * sz.scale {
            let d = 0.005 * (hi - lo);
            let over = |t: f64| (lo..=hi).contains(&t) && sdist(s, c.at(t)).is_some_and(|f| f * f0 <= 0.0);
            let k = (1..=200).find(|&k| over(t0 - k as f64 * d) || over(t0 + k as f64 * d))? as f64;
            let way = if over(t0 + k * d) { d } else { -d };
            let (mut a, mut b) = (t0 + (k - 1.0) * way, t0 + k * way);
            for _ in 0..20 {
                let m = 0.5 * (a + b);
                if sdist(s, c.at(m))? * f0 > 0.0 { a = m } else { b = m }
            }
            t = 0.5 * (a + b);
        }
    }
    for _ in 0..60 {
        let f = sdist(s, c.at(t))?;
        let df = (sdist(s, c.at(t + h))? - sdist(s, c.at(t - h))?) / (2.0 * h);
        if !(df.abs() > 1e-4 * speed) {
            return None;
        }
        // A step of an eighth of a turn at most, so as not to leap to the other crossing.
        let most = c.period().map_or(f64::INFINITY, |p| p / 8.0);
        let dt = (f / df).clamp(-most, most);
        t -= dt;
        if dt.abs() * speed < 1e-13 * sz.scale {
            break;
        }
    }
    (sdist(s, c.at(t))?.abs() <= 1e-10 * sz.scale).then_some(t)
}

/// The half plane beside the axis of a surface of revolution that p lies in, as (point, normal).
fn meridian(s: &Surface, p: P3) -> Option<(P3, P3)> {
    let a = match s {
        Surface::Cyl(a, _) | Surface::Cone(a, ..) | Surface::Sphere(a, _) | Surface::Torus(a, ..) => a,
        _ => return None,
    };
    let w = sub(p, a.o);
    let n = cross(a.z, w);
    (len(n) > 1e-9 * len(w).max(1e-300)).then(|| (a.o, unit(n)))
}

/// The edge between two faces that run smoothly into each other and move out alike: the old one
/// moved straight out, where that is a line or a circle on both.
fn smooth(old: &GBrep, f: [usize; 2], s: [&Surface; 2], d: [f64; 2], c: &Curve, ed: &GEdge, tol: f64) -> Option<Curve> {
    if (d[0] - d[1]).abs() > tol {
        return None;
    }
    let at = |k: usize| {
        let p = c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0);
        let n = f.map(|f| n_out(&old.faces[f], p, None));
        (len(cross(n[0], n[1])) < 1e-6 && dot(n[0], n[1]) > 0.0).then(|| madd(p, n[0], d[0]))
    };
    let ps = (0..=8).map(at).collect::<Option<Vec<P3>>>()?;
    let r = match c {
        Curve::Line { d, .. } => Curve::Line { p: ps[0], d: *d },
        Curve::Circle { ax, .. } => {
            let h = dot(sub(ps[0], ax.o), ax.z);
            let o = madd(ax.o, ax.z, h);
            Curve::Circle { ax: Ax { o, ..*ax }, r: dist(ps[0], o) }
        }
        _ => return None,
    };
    let on = |p: P3| {
        let miss = match &r {
            Curve::Line { p: o, d } => len(cross(sub(p, *o), *d)),
            Curve::Circle { ax, r } => { let q = ax.local(p); (q[0].hypot(q[1]) - r).hypot(q[2]) }
            _ => f64::INFINITY,
        };
        miss <= tol && s.iter().all(|s| sdist(s, p).is_some_and(|x| x.abs() <= tol))
    };
    ps.iter().all(|&p| on(p)).then_some(r)
}

/// `h` has the solid's connections after the edit and, for its corners and edges, the old places;
/// `surfs` its new surfaces. Solves the corners and edges beside the faces `changed` again, and
/// those at the corners `set` (with their new places) and the edges `fresh`. `shift` is how far
/// each face moved along its normal, `rigid` the motion of those that moved as they are. Returns the solid and which faces it touched.
fn refit(mut h: GBrep, surfs: &[Surface], changed: &[usize], shift: &[f64], rigid: &[Option<Rigid>], longer: &[Option<Curve>], set: &[(usize, P3)], fresh: &[usize], sz: &Size) -> R<(GBrep, Vec<bool>)> {
    let (scale, tol) = (sz.scale, sz.tol);
    let is = |f: usize| changed.contains(&f);
    let ef = edge_faces(&h);
    let nv = h.verts.len();
    let mut vfaces: Vec<Vec<usize>> = vec![Vec::new(); nv];
    let mut vedges: Vec<Vec<usize>> = vec![Vec::new(); nv];
    for (e, ed) in h.edges.iter().enumerate() {
        for v in [ed.v0, ed.v1] {
            if !vedges[v].contains(&e) {
                vedges[v].push(e);
            }
            for &(f, _) in &ef[e] {
                if !vfaces[v].contains(&f) {
                    vfaces[v].push(f);
                }
            }
        }
    }
    // An edge that goes along with a face as it is and still lies on the other.
    let along_with = |ed: &GEdge, on: [usize; 2]| -> Option<Curve> {
        let c = ed.curve.as_ref()?;
        on.iter().filter_map(|&f| rigid[f]).map(|m| carried_curve(&m, c)).find(|c| {
            (0..=8).all(|k| on.iter().all(|&f| sdist(&surfs[f], c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0)).is_some_and(|d| d.abs() <= tol)))
        })
    };
    // A face that goes over smoothly into one that stays would no longer do so, unless it slides
    // along it.
    for (e, ed) in h.edges.iter().enumerate() {
        let &[(a, da), (b, db)] = ef[e].as_slice() else {
            if ed.curve.is_none() && ef[e].len() == 1 {
                continue;
            }
            return no("an edge not shared by two faces");
        };
        if a != b && is(a) != is(b) && !fresh.contains(&e) {
            let c = ed.curve.as_ref().ok_or("face edit: a degenerate edge")?;
            if kind_of(&h, ed, c, &[(a, da), (b, db)]) == Kind::Tangent && along_with(ed, [a, b]).is_none() {
                return no("a face tangent to one that stays");
            }
        }
    }

    // Corners.
    let mut moved: Vec<Option<P3>> = vec![None; nv];
    for v in 0..nv {
        let faces = &vfaces[v];
        let given = set.iter().find(|x| x.0 == v).map(|x| x.1);
        if given.is_some() || !faces.iter().any(|&f| is(f)) {
            moved[v] = given;
            continue;
        }
        let p = h.verts[v].p;
        if let Some(&e) = vedges[v].iter().find(|&&e| h.edges[e].curve.is_none()) {
            let f = ef[e][0].0;
            let q = match &surfs[f] {
                Surface::Cone(a, r, ang) => madd(a.o, a.z, -r / ang.tan()),
                Surface::Sphere(a, r) => madd(a.o, a.z, r * dot(sub(p, a.o), a.z).signum()),
                _ => return no("a pole of this kind"),
            };
            if faces.iter().any(|&f| sdist(&surfs[f], q).is_none_or(|d| d.abs() > tol)) {
                return no("another face at a pole");
            }
            moved[v] = Some(q);
            continue;
        }
        // With a face as it is, where that is on every other one.
        let with = faces.iter().filter_map(|&f| rigid[f]).map(|m| carried(&m, p));
        if let Some(q) = with.into_iter().find(|&q| faces.iter().all(|&f| sdist(&surfs[f], q).is_some_and(|d| d.abs() <= tol))) {
            moved[v] = Some(q);
            continue;
        }
        // Along the edges of unchanged faces that end here.
        let mut at: Vec<P3> = Vec::new();
        for &e in &vedges[v] {
            let ed = &h.edges[e];
            let Some(c) = &ed.curve else { continue };
            if ef[e].iter().any(|u| is(u.0)) || ed.v0 == ed.v1 {
                continue;
            }
            let end = usize::from(ed.v0 != v);
            let mut ts: Vec<P3> = Vec::new();
            for &f in faces.iter().filter(|&&f| is(f)) {
                let on = [ef[e][0].0, ef[e][1].0].map(|f| &surfs[f]);
                match meets(&h, e, end, longer, on, &surfs[f], sz) {
                    Some((q, _)) => ts.push(q),
                    // A spline may end before it; then the surfaces tell.
                    None if matches!(c, Curve::Nurbs(_)) => {}
                    None => {
                        debug(|| format!("corner v{v} {p:?} edge {e} {c:?} face {f} {:?} -> {:?}, others {:?}", h.faces[f].surf, surfs[f], faces.iter().map(|&f| (f, is(f))).collect::<Vec<_>>()));
                        return no("a moved face misses an edge that ends on it");
                    }
                }
            }
            if ts.iter().any(|t| dist(*t, ts[0]) > tol) {
                return no("moved faces part at a corner");
            }
            at.extend(ts.first());
        }
        let near = tol.max(h.verts[v].tol.min(1e-4 * scale) * 4.0);
        if let Some(&q) = at.first() {
            if at.iter().any(|x| dist(*x, q) > near) {
                debug(|| format!("corner v{v} {p:?} -> {at:?} near {near:e} edges {:?}", vedges[v].iter().map(|&e| (e, ef[e].clone(), h.edges[e].tol)).collect::<Vec<_>>()));
                return no("edges at a corner part");
            }
            let n = at.len() as f64;
            let q = mul(at.iter().fold([0.0; 3], |s, x| add(s, *x)), 1.0 / n);
            if faces.iter().any(|&f| sdist(&surfs[f], q).is_some_and(|d| d.abs() > near)) {
                debug(|| format!("corner v{v} {p:?} -> {q:?} near {near:e} faces {:?}", faces.iter().map(|&f| (f, is(f), sdist(&surfs[f], p), sdist(&surfs[f], q), format!("{:?}", surfs[f]))).collect::<Vec<_>>()));
                return no("a corner needs another edge");
            }
            moved[v] = Some(q);
            continue;
        }
        let mut cons: Vec<Con> = faces.iter().filter(|&&f| sdist(&surfs[f], p).is_some()).map(|&f| Con::Surf(&surfs[f])).collect();
        if cons.len() != faces.len() {
            return no("a corner on a face of this kind");
        }
        // A corner a seam runs from stays in the seam's plane, which goes along with a face that is
        // moved as it is; one that only divides an edge, or lies on a closed one, goes straight across it.
        let mut from = p;
        let seam = vedges[v].iter().find_map(|&e| match ef[e].as_slice() {
            &[a, b] if a.0 == b.0 => {
                from = rigid[a.0].map_or(p, |m| carried(&m, p));
                meridian(&surfs[a.0], from)
            }
            _ => None,
        });
        if let Some((o, n)) = seam {
            cons.push(Con::Plane(o, n));
        } else if faces.len() == 2 {
            let e = vedges[v][0];
            let ed = &h.edges[e];
            let t = if ed.v0 == v { ed.t0 } else { ed.t1 };
            if retrace() && faces.iter().any(|&f| free(&surfs[f])) {
                let uv = [faces[0], faces[1]].map(|f| ed.pcs.iter().find(|x| x.0 == f).map(|x| x.1.at(t)));
                let by = 4.0 * shift.iter().fold(tol, |m, d| m.max(d.abs()));
                if let Some(q) = crate::gfillet_chain::carried([&surfs[faces[0]], &surfs[faces[1]]], p, unit(ed.curve.as_ref().unwrap().d1(t).1), uv, by, scale) {
                    moved[v] = Some(q);
                    continue;
                }
            }
            cons.push(Con::Plane(p, unit(ed.curve.as_ref().unwrap().d1(t).1)));
        }
        let sum = faces.iter().filter(|&&f| shift[f] != 0.0).fold(p, |q, &f| madd(q, n_out(&h.faces[f], p, None), shift[f]));
        // Straight out with one of the moved faces, if that is on every face: no solution is nearer. (Where
        // faces run smoothly into each other their surfaces hardly fix the corner, and the solver ends
        // in one far off or in none.)
        let hit = {
            let out = |f: usize| madd(p, n_out(&h.faces[f], p, None), shift[f]);
            faces.iter().filter(|&&f| shift[f] != 0.0).map(|&f| out(f)).find(|&q| faces.iter().all(|&f| sdist(&surfs[f], q).is_some_and(|d| d.abs() <= tol))).map(|q| (q, 1.0))
        };
        let hit = hit.or_else(|| [from, p, sum].into_iter().find_map(|q| solve_point(&cons, q, scale).filter(|r| r.1 > 1e-8)));
        // Two such runs of faces crossing: the corner stays in the plane across their edge.
        let hit = hit.or_else(|| {
            let ns: Vec<P3> = faces.iter().map(|&f| n_out(&h.faces[f], p, None)).collect();
            let t = ns.iter().map(|n| cross(ns[0], *n)).find(|t| len(*t) > 1e-3).map(unit)?;
            if ns.iter().any(|n| dot(*n, t).abs() > 1e-7) {
                return None;
            }
            cons.push(Con::Plane(p, t));
            [p, sum].into_iter().find_map(|q| solve_point(&cons, q, scale).filter(|r| r.1 > 1e-8))
        });
        // Two faces that run smoothly into each other, and others across their edge: the corner stays
        // in the plane of that edge and the normal there.
        let hit = hit.or_else(|| {
            if crate::budget::env_on!("BZK_NO_EDIT_SMOOTH_CORNER") {
                return None;
            }
            vedges[v].iter().find_map(|&e| {
                let &[(a, _), (b, _)] = ef[e].as_slice() else { return None };
                let (n, m) = (n_out(&h.faces[a], p, None), n_out(&h.faces[b], p, None));
                if a == b || len(cross(n, m)) > 1e-6 || dot(n, m) < 0.0 || (shift[a] - shift[b]).abs() > 1e-12 {
                    return None;
                }
                let ed = &h.edges[e];
                let t = unit(ed.curve.as_ref()?.d1(if ed.v0 == v { ed.t0 } else { ed.t1 }).1);
                let mut c = vec![Con::Surf(&surfs[a]), Con::Plane(p, cross(t, n))];
                c.extend(faces.iter().filter(|&&f| f != a && f != b).map(|&f| Con::Surf(&surfs[f])));
                [madd(p, n, shift[a]), sum].into_iter().find_map(|q| {
                    solve_point(&c, q, scale).filter(|r| r.1 > 1e-8 && faces.iter().all(|&f| sdist(&surfs[f], r.0).is_some_and(|d| d.abs() <= tol)))
                })
            })
        });
        let Some((q, _)) = hit else {
            debug(|| {
                let on: Vec<f64> = faces.iter().map(|&f| sdist(&h.faces[f].surf, p).unwrap_or(f64::NAN)).collect();
                format!("corner v{v} {p:?} tol {:e} faces {:?} edited {:?} old distances {on:?} solved {:?}", h.verts[v].tol, faces.iter().map(|&f| format!("{:?}", surfs[f])).collect::<Vec<_>>(), faces.iter().map(|&f| is(f)).collect::<Vec<_>>(), solve_point(&cons, p, scale))
            });
            return no("a corner does not solve");
        };
        moved[v] = Some(q);
    }

    // Edges.
    let old = h.clone();
    for (f, s) in h.faces.iter_mut().zip(surfs) {
        f.surf = s.clone();
    }
    for (v, q) in moved.iter().enumerate() {
        if let Some(q) = q {
            h.verts[v].p = *q;
        }
    }
    let mut touched = vec![false; h.faces.len()];
    changed.iter().for_each(|&f| touched[f] = true);
    for e in 0..h.edges.len() {
        let ed = old.edges[e].clone();
        let mut anew = fresh.contains(&e) || ef[e].iter().any(|u| is(u.0));
        if !anew && moved[ed.v0].is_none() && moved[ed.v1].is_none() {
            continue;
        }
        ef[e].iter().for_each(|u| touched[u.0] = true);
        let ends = [h.verts[ed.v0].p, h.verts[ed.v1].p];
        let Some(c) = &ed.curve else {
            // A pole's parameters: the same angles, at the new corner.
            let f = ef[e][0].0;
            if !matches!(surfs[f], Surface::Cone(..) | Surface::Sphere(..)) {
                return no("a pole of this kind");
            }
            let v1 = if let Surface::Cone(_, r, ang) = &surfs[f] { -r / ang.sin() } else { ed.pcs[0].1.at(ed.t0)[1] };
            for (_, pc, _) in h.edges[e].pcs.iter_mut() {
                *pc = pc.shifted(0.0, v1 - pc.at(ed.t0)[1]);
            }
            continue;
        };
        if dist(ends[0], ends[1]) < 10.0 * tol && ed.v0 != ed.v1 {
            debug(|| format!("edge {e} from {:?} to {:?} shrinks", h.verts[h.edges[e].v0].p, h.verts[h.edges[e].v1].p));
            return no("an edge shrinks to nothing");
        }
        let mut given: Option<[PCurve; 2]> = None;
        // Imported corners lie on their faces as well as their tolerance says.
        let reach = (10.0 * tol).max((2.0 * ed.tol.max(old.verts[ed.v0].tol).max(old.verts[ed.v1].tol)).min(1e-4 * scale));
        let kept = if anew { None } else { along(c, [ed.t0, ed.t1], (ed.t0.min(ed.t1), ed.t0.max(ed.t1)), ends, sz)? };
        anew |= kept.is_none();
        let (nc, t0, t1, off) = if let Some((a, b)) = kept {
            (c.clone(), a, b, ed.tol)
        } else {
            let (fa, fb) = (ef[e][0].0, ef[e][1].0);
            // A spline face's seam goes on as the face does.
            let long = longer.get(e).and_then(|c| c.as_ref()).filter(|_| fa == fb && free(&surfs[fa]) && retrace());
            let on = |c: &Curve| (0..=8).all(|k| { let p = c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0); sdist(&surfs[fa], p).is_some_and(|d| d.abs() < 10.0 * tol) });
            if let Some((c, (a, b))) = long.filter(|c| on(c)).and_then(|c| along(c, [ed.t0, ed.t1], c.domain(), ends, sz).ok()?.map(|r| (c.clone(), r))) {
                (c, a, b, ed.tol)
            } else if fa == fb {
                let c = seam_curve(&surfs[fa], &ed, fa, ends)?;
                let (a, b) = between(&c, ends, ed.v0 == ed.v1)?;
                (c, a, b, tol)
            } else if let Some((c, l)) = straight(&surfs[fa], ends, tol).filter(|_| one_surface() && fresh.contains(&e) && same(&surfs[fa], &surfs[fb])) {
                (c, 0.0, l, tol)
            } else if let Some(c) = along_with(&ed, [fa, fb]) {
                let (a, b) = between(&c, ends, ed.v0 == ed.v1)?;
                (c, a, b, tol)
            } else if let Some(c) = smooth(&old, [fa, fb], [&surfs[fa], &surfs[fb]], [shift[fa], shift[fb]], c, &ed, tol) {
                let (a, b) = between(&c, ends, ed.v0 == ed.v1)?;
                (c, a, b, tol)
            } else if let Some((c, l)) = straight(&surfs[fa], ends, tol).filter(|_| {
                // Still smooth along a line, as a leaning wall and its round corner are.
                let was = matches!(c, Curve::Line { .. }) && kind_of(&old, &ed, c, &[(fa, ef[e][0].1), (fb, ef[e][1].1)]) == Kind::Tangent;
                was && straight(&surfs[fb], ends, tol).is_some() && {
                    let n = [fa, fb].map(|f| { let q = surfs[f].invert(ends[0], None); unit(surfs[f].normal(q[0], q[1])) });
                    len(cross(n[0], n[1])) < 1e-6
                }
            }) {
                (c, 0.0, l, tol)
            } else if let Some((a, b)) = goes_on(&old, &ed, c, [(fa, ef[e][0].1), (fb, ef[e][1].1)], [&surfs[fa], &surfs[fb]], ends, sz) {
                (c.clone(), a, b, ed.tol)
            } else if let Some(c) = section(&surfs[fa], &surfs[fb], c, &ed, ends, reach, sz)? {
                let (a, b) = between(&c, ends, ed.v0 == ed.v1)?;
                // An arc that shrank past nothing would come out as the rest of its circle.
                if let (Some(p), Some(o)) = (c.period(), &ed.curve) {
                    if way(&c, a, b) > way(o, ed.t0, ed.t1) + 0.5 * way(&c, 0.0, p) && ed.v0 != ed.v1 {
                        return no("an edge turns round");
                    }
                }
                (c, a, b, tol)
            } else {
                let moved = crate::gshell::moved_section(&old, e, [fa, fb], [&surfs[fa], &surfs[fb]], [shift[fa], shift[fb]], ends, tol, scale)
                    .map_err(|x| x.replace("shell:", "face edit:").replace("offset", "result"));
                match moved {
                    Ok((c, t1, pcs, dev)) => {
                        given = Some(pcs);
                        (c, 0.0, t1, tol.max(1.1 * dev))
                    }
                    // Long edges of spline faces take more points than that has.
                    Err(x) if retrace() => {
                        let long = longer.get(e).and_then(|c| c.as_ref()).unwrap_or(c);
                        let by = 4.0 * shift.iter().fold(tol, |m, d| m.max(d.abs()));
                        let near = |x: f64| [fa, fb].map(|f| ed.pcs.iter().find(|p| p.0 == f).map(|p| p.1.at(x)));
                        let (c, t0, t1) = crate::gfillet_chain::traced([&surfs[fa], &surfs[fb]], long, [ed.t0, ed.t1], &near, ends, by, tol, scale).map_err(|y| {
                            debug(|| format!("edge {e} between faces {fa} and {fb}: {y}"));
                            x
                        })?;
                        let fit = [fa, fb].map(|f| {
                            let near = ed.pcs.iter().find(|x| x.0 == f).map(|x| x.1.at(ed.t0));
                            pcurve(&c, t0, t1, &surfs[f], 1e-9 * scale, Some(surfs[f].invert(ends[0], near)))
                        });
                        let dev = fit[0].1.max(fit[1].1);
                        if !(dev <= 10.0 * tol) {
                            debug(|| format!("edge {e} traced, off by {:e} and {:e}", fit[0].1, fit[1].1));
                            return no("a moved edge is off its faces");
                        }
                        given = Some(fit.map(|x| x.0));
                        (c, t0, t1, tol.max(1.1 * dev))
                    }
                    Err(x) => return Err(x),
                }
            }
        };
        let ne = &mut h.edges[e];
        // A flat face needs no parameter curves; one that is no longer flat does.
        for &(f, _) in &ef[e] {
            if matches!(old.faces[f].surf, Surface::Plane(_)) && !matches!(surfs[f], Surface::Plane(_)) && !ne.pcs.iter().any(|x| x.0 == f) {
                let near = surfs[f].invert(ends[0], None);
                ne.pcs.push((f, pcurve(&nc, t0, t1, &surfs[f], 1e-9 * scale, Some(near)).0, None));
            }
        }
        let mut fitted = 0.0f64;
        for (fi, pc, pc2) in ne.pcs.iter_mut() {
            let start = pc.at(ed.t0);
            if let Some(g) = &given {
                let k = if ef[e][0].0 == *fi { 0 } else { 1 };
                *pc = g[k].clone();
                continue;
            }
            let (np, d) = pcurve(&nc, t0, t1, &surfs[*fi], 1e-9 * scale, Some(start));
            // The fit is measured at some places only.
            if d <= 10.0 * tol {
                fitted = fitted.max(1.5 * d);
            }
            if let Some(p2) = pc2 {
                let a = p2.at(ed.t0);
                *p2 = np.shifted(a[0] - start[0], a[1] - start[1]);
            }
            *pc = np;
        }
        (ne.curve, ne.t0, ne.t1, ne.tol) = (Some(nc), t0, t1, if anew { off } else { ne.tol }.max(fitted));
        let ends_off = [(ed.v0, t0), (ed.v1, t1)].map(|(v, t)| (v, 1.1 * dist(h.verts[v].p, h.edges[e].curve.as_ref().unwrap().at(t)) + h.edges[e].tol));
        for (v, d) in ends_off {
            h.verts[v].tol = h.verts[v].tol.max(d);
        }
    }
    // (Edges that turned change the angle between them at a pole.)
    crate::gtrue::poles_follow(&mut h, &|f| touched[f], 1.5);
    h.fix_tolerances();
    Ok((h, touched))
}

/// Spline edges cut where they first meet a moved face (off: BZK_NO_EDIT_NEAREST).
fn nearest() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_EDIT_NEAREST").is_none())
}

/// The straight line between two points of a surface, and its length, where it lies on the surface.
fn straight(s: &Surface, ends: [P3; 2], tol: f64) -> Option<(Curve, f64)> {
    let d = sub(ends[1], ends[0]);
    let on = (0..=8).all(|k| sdist(s, madd(ends[0], d, k as f64 / 8.0)).is_some_and(|x| x.abs() <= tol));
    (on && len(d) > tol).then(|| (Curve::Line { p: ends[0], d: unit(d) }, len(d)))
}

/// Corners between two parts of one surface, and faces that turn over in a corner (off:
/// BZK_NO_EDIT_CORNERS).
fn one_surface() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_EDIT_CORNERS").is_none())
}

/// Moved edges traced point by point where the usual fit fails (off: BZK_NO_EDIT_TRACE).
fn retrace() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BZK_NO_EDIT_TRACE").is_none())
}

/// The range between the new ends of an edge that keeps its curve; None where the curve ends
/// before it.
fn along(c: &Curve, t: [f64; 2], (lo, hi): (f64, f64), ends: [P3; 2], sz: &Size) -> R<Option<(f64, f64)>> {
    let (a, b) = (c.project(ends[0], Some(t[0])), c.project(ends[1], Some(t[1])));
    if let (Curve::Nurbs(_), None) = (c, c.period()) {
        // It does not go on past the range's ends.
        if [a, b].iter().any(|x| *x < lo || *x > hi) || dist(c.at(a), ends[0]) > 10.0 * sz.tol || dist(c.at(b), ends[1]) > 10.0 * sz.tol {
            return Ok(None);
        }
    }
    if (b - a) * (t[1] - t[0]) <= 0.0 || c.period().is_some_and(|p| (b - a).abs() > p * (1.0 + 1e-9)) {
        return no("an edge turns round");
    }
    Ok(Some((a, b)))
}

/// The range of a curve that runs from one end to the other in its own direction.
fn between(c: &Curve, ends: [P3; 2], closed: bool) -> R<(f64, f64)> {
    let a = c.project(ends[0], None);
    let Some(p) = c.period() else {
        let (lo, hi) = c.domain();
        if closed && [lo, hi].iter().all(|&t| dist(c.at(t), ends[0]) < 1e-6 * (1.0 + len(ends[0]))) {
            return Ok((lo, hi));
        }
        let b = c.project(ends[1], None);
        return if b > a { Ok((a, b)) } else { no("an edge turns round") };
    };
    if closed {
        return Ok((a, a + p));
    }
    let b = c.project(ends[1], None);
    let b = a + (b - a).rem_euclid(p);
    if b - a < 1e-9 * p {
        debug(|| format!("nothing left between {ends:?} of {c:?}"));
        return no("an edge shrinks to nothing");
    }
    Ok((a, b))
}

/// About how long the curve is from a to b.
fn way(c: &Curve, a: f64, b: f64) -> f64 {
    let at = |k: usize| c.at(a + (b - a) * k as f64 / 32.0);
    (0..32).map(|k| dist(at(k), at(k + 1))).sum()
}

fn backward(c: Curve) -> Curve {
    match c {
        Curve::Line { p, d } => Curve::Line { p, d: mul(d, -1.0) },
        Curve::Circle { ax, r } => Curve::Circle { ax: Ax { z: mul(ax.z, -1.0), y: mul(ax.y, -1.0), ..ax }, r },
        Curve::Ellipse { ax, a, b } => Curve::Ellipse { ax: Ax { z: mul(ax.z, -1.0), y: mul(ax.y, -1.0), ..ax }, a, b },
        Curve::Nurbs(_) => crate::convert::reversed(&c),
    }
}

/// Direction in which the old edge runs, at parameter t.
fn heading(c: &Curve, ed: &GEdge, t: f64) -> P3 {
    mul(unit(c.d1(t).1), (ed.t1 - ed.t0).signum())
}

/// Where the new ends lie on a spline along which two faces go over into each other, past its old ends
/// perhaps: they have no other curve in common than the one they came with.
fn goes_on(g: &GBrep, ed: &GEdge, c: &Curve, of: [(usize, bool); 2], on: [&Surface; 2], ends: [P3; 2], sz: &Size) -> Option<(f64, f64)> {
    if !matches!(c, Curve::Nurbs(_)) || crate::budget::env_on!("BZK_NO_GOES_ON") || kind_of(g, ed, c, &of) != Kind::Tangent {
        return None;
    }
    let (a, b) = along(c, [ed.t0, ed.t1], c.domain(), ends, sz).ok()??;
    let near = (10.0 * sz.tol).max(1.5 * ed.tol);
    (0..=16).all(|k| { let p = c.at(a + (b - a) * k as f64 / 16.0); on.iter().all(|s| sdist(s, p).is_some_and(|d| d.abs() <= near)) }).then_some((a, b))
}

/// The whole curve in which the two surfaces meet that carries the edge from one end to the
/// other, running the way the old edge did. None where it has no closed form.
fn section(sa: &Surface, sb: &Surface, c: &Curve, ed: &GEdge, ends: [P3; 2], reach: f64, sz: &Size) -> R<Option<Curve>> {
    let Meets::Curves(cs) = meet(sa, sb, 1e-9 * sz.scale) else { return Ok(None) };
    let on = |x: &Curve, p: P3| dist(x.at(x.project(p, None)), p);
    // The two may cross in more than one curve with both ends on them: the one nearest the old.
    let mid = c.at(0.5 * (ed.t0 + ed.t1));
    let best = cs
        .into_iter()
        .filter(|x| ends.iter().all(|p| on(x, *p) <= reach))
        .min_by(|x, y| on(x, mid).total_cmp(&on(y, mid)));
    let Some(x) = best else {
        if [sa, sb].iter().any(|s| matches!(s, Surface::Extrusion(..))) {
            return Ok(None);
        }
        debug(|| format!("no edge {sa:?} with {sb:?} from {:?} to {:?}, curves {:?}, was {c:?}", ends[0], ends[1], match meet(sa, sb, 1e-9 * sz.scale) { Meets::Curves(c) => c, _ => vec![] }));
        return no("the faces no longer meet along an edge");
    };
    let run = if matches!(x, Curve::Line { .. }) { heading(c, ed, 0.5 * (ed.t0 + ed.t1)) } else { heading(c, ed, ed.t0) };
    // (All the way round, the edge before may be only one piece of it and start elsewhere: judged where that is.)
    let round = ed.v0 == ed.v1 && !matches!(x, Curve::Line { .. }) && !crate::budget::env_on!("BZK_NO_ROUND_WAY");
    let way = if round {
        let t = 0.5 * (ed.t0 + ed.t1);
        dot(unit(x.d1(x.project(c.at(t), None)).1), heading(c, ed, t))
    } else {
        dot(unit(x.d1(x.project(ends[0], None)).1), run)
    };
    if way.abs() < 0.2 {
        return no("an edge turns");
    }
    Ok(Some(if way > 0.0 { x } else { backward(x) }))
}

/// A seam of the changed surface through the edge's new ends.
fn seam_curve(s: &Surface, ed: &GEdge, f: usize, ends: [P3; 2]) -> R<Curve> {
    let pc = &ed.pcs.iter().find(|x| x.0 == f).ok_or("face edit: a seam without parameters")?.1;
    let (a, b) = (pc.at(ed.t0), pc.at(ed.t1));
    let up = (b[1] - a[1]).abs() > (b[0] - a[0]).abs();
    let forth = if up { b[1] > a[1] } else { b[0] > a[0] };
    let q = s.invert(ends[0], Some(a));
    let round = |ax: &Ax| add(mul(ax.x, q[0].cos()), mul(ax.y, q[0].sin()));
    let x = match (s, up) {
        (Surface::Cyl(..) | Surface::Cone(..), true) => return Ok(Curve::Line { p: ends[0], d: unit(sub(ends[1], ends[0])) }).and_then(|c| same_way(c, ed)),
        (Surface::Sphere(ax, r), true) => Curve::Circle { ax: Ax { o: ax.o, x: round(ax), y: ax.z, z: cross(round(ax), ax.z) }, r: *r },
        (Surface::Torus(ax, big, r), true) => Curve::Circle { ax: Ax { o: madd(ax.o, round(ax), *big), x: round(ax), y: ax.z, z: cross(round(ax), ax.z) }, r: *r },
        (Surface::Torus(ax, big, r), false) => Curve::Circle { ax: Ax { o: madd(ax.o, ax.z, r * q[1].sin()), ..*ax }, r: big + r * q[1].cos() },
        _ => return no("a seam of this kind"),
    };
    Ok(if forth { x } else { backward(x) })
}

fn same_way(c: Curve, ed: &GEdge) -> R<Curve> {
    let old = ed.curve.as_ref().unwrap();
    if dot(c.d1(0.0).1, heading(old, ed, 0.5 * (ed.t0 + ed.t1))) < 0.5 { no("a seam turns round") } else { Ok(c) }
}

fn area(p: &[P2]) -> f64 {
    (0..p.len()).map(|k| (p[k], p[(k + 1) % p.len()])).map(|(u, v)| 0.5 * (u[0] * v[1] - v[0] * u[1])).sum()
}

/// Which wire of the face is its outer one, and how that turns: the one round the most area.
fn outer(polys: &[Vec<P2>]) -> (usize, f64) {
    let a: Vec<f64> = polys.iter().map(|p| area(p)).collect();
    let k = (0..a.len()).max_by(|&i, &j| a[i].abs().total_cmp(&a[j].abs())).unwrap_or(0);
    (k, a.get(k).copied().unwrap_or(0.0))
}

/// Whether the holes lie inside the outer wire and turn against it.
fn nested(polys: &[Vec<P2>]) -> bool {
    let (k, a) = outer(polys);
    polys.iter().enumerate().all(|(i, p)| i == k || area(p) * a < 0.0 && poly_in(&polys[k], p[0]))
}

/// What the edited solid must be: the wires of every touched face clear of each other and turned
/// as before, holes inside, no face through another, hollows inside, and a volume that changed
/// the way it should. `was` gives each face's number in the solid before.
fn sound(g: &GBrep, (h, touched): (GBrep, Vec<bool>), was: &[usize], grows: f64, sz: &Size) -> R<GBrep> {
    let dev = 1e-3 * sz.scale;
    for (fi, f) in h.faces.iter().enumerate().filter(|x| touched[x.0]) {
        let old = &g.faces[was[fi]];
        let before = aligned(&old.surf, wire_polys(g, old, dev));
        let after = aligned(&f.surf, wire_polys(&h, f, dev));
        if !wires_clear(&after) || !circles_clear(&h, f, &after, sz.tol) {
            return no("wires of a face would meet");
        }
        if outer(&before).1 * outer(&after).1 <= 0.0 || nested(&before) && !nested(&after) {
            return no("a face would turn");
        }
    }
    // Edges that no longer run into their corners: the corner's tolerance hides that.
    let loose = 1e3 * g.verts.iter().fold(sz.tol, |m, v| m.max(v.tol));
    if h.verts.iter().any(|v| v.tol > loose) && !crate::budget::env_on!("BZK_NO_LOOSE_CORNER") {
        debug(|| {
            let mut t = String::new();
            for (k, v) in h.verts.iter().enumerate().filter(|x| x.1.tol > loose) {
                t += &format!("corner {k} at {:?} tolerance {:.2e}:", v.p, v.tol);
                for (i, e) in h.edges.iter().enumerate().filter(|x| x.1.v0 == k || x.1.v1 == k) {
                    t += &format!("\n   edge {i} ends {:?} {:?}, {:?}", e.curve.as_ref().map(|c| c.at(e.t0)), e.curve.as_ref().map(|c| c.at(e.t1)), e.curve);
                }
            }
            t
        });
        debug(|| format!("a corner known to {:.2e} only, {loose:.2e} at most", h.verts.iter().map(|v| v.tol).fold(0.0, f64::max)));
        return no("an edge ends beside its corner");
    }
    // The edited faces and their neighbours against all others and among each other.
    let (mine, rest): (Vec<usize>, Vec<usize>) = (0..h.faces.len()).partition(|&f| touched[f]);
    let mut pairs = crate::gcheck::near_pairs(&h, &mine, &rest, sz.tol);
    pairs.extend(crate::gcheck::near_pairs(&h, &mine, &mine, sz.tol).into_iter().filter(|x| x.0 < x.1));
    if crate::gcheck::pairs_cross(&h, &pairs, dev)? {
        return no("a face would run into another part of the solid");
    }
    hollows(&h, sz)?;
    if let (Some(a), Some(b)) = (crate::gmass::volume(g), crate::gmass::volume(&h)) {
        if !(b > 0.0) || grows != 0.0 && !((b - a) * grows > 0.0) {
            return no("the volume would not change the right way");
        }
    }
    Ok(h)
}

fn same(a: &Surface, b: &Surface) -> bool {
    a.is(b)
}

/// Every hollow of a solid lies inside its outer shell and outside the other hollows. Returns the
/// place of the outer shell in each solid.
fn hollows(h: &GBrep, sz: &Size) -> R<Vec<usize>> {
    let mut outer = vec![0; h.solids.len()];
    for (si, solid) in h.solids.iter().enumerate().filter(|s| s.1.len() > 1) {
        let part = |s: usize| {
            let mut one = h.clone();
            one.faces = h.shells[s].iter().map(|&f| h.faces[f].clone()).collect();
            let place = |f: usize| h.shells[s].iter().position(|&x| x == f);
            for e in &mut one.edges {
                e.pcs = e.pcs.iter().filter_map(|x| Some((place(x.0)?, x.1.clone(), x.2.clone()))).collect();
            }
            one.shells = vec![(0..one.faces.len()).collect()];
            one.solids = vec![vec![0]];
            clean(&one)
        };
        let parts: Vec<GBrep> = solid.iter().map(|&s| part(s)).collect();
        let vol: Vec<f64> = parts.iter().map(|p| crate::gmass::volume(p).ok_or("face edit: a hollow of unknown size".to_string())).collect::<R<_>>()?;
        if vol.iter().filter(|v| **v > 0.0).count() != 1 {
            return no("a hollow would turn");
        }
        outer[si] = vol.iter().position(|v| *v > 0.0).unwrap();
        for (i, a) in parts.iter().enumerate() {
            let rays = crate::gxsect::RayClass::new(a, sz.scale).ok_or("face edit: a hollow cannot be checked")?;
            for b in parts.iter().enumerate().filter(|x| x.0 != i && vol[x.0] < 0.0).map(|x| x.1) {
                let p = b.verts.first().ok_or("face edit: a hollow without corners")?.p;
                if rays.inside(p) != Some(vol[i] > 0.0) {
                    return no("a hollow would come out of the solid");
                }
            }
        }
    }
    Ok(outer)
}

/// Takes the faces away and closes the gap with the faces around it.
pub fn remove(g: &GBrep, faces: &[usize]) -> R<GBrep> {
    let _budget = crate::budget::guard();
    remove_done(g, faces, |g, faces| remove_ways(g, faces).or_else(|e| remove_with_rounds(g, faces).ok_or(e)))
}

/// The same without taking rounds beside the faces along: what these are taken away with themselves.
pub(crate) fn remove_alone(g: &GBrep, faces: &[usize]) -> R<GBrep> { remove_done(g, faces, remove_ways) }

fn remove_done(g: &GBrep, faces: &[usize], by: impl Fn(&GBrep, &[usize]) -> R<GBrep>) -> R<GBrep> {
    by(g, faces).inspect(|r| far(g, r, faces)).and_then(crate::gnarrow::unfolded).and_then(|r| crate::gtouch::welded(g, r)).map_err(|e| if e.starts_with("two bound") { format!("face edit: {e}") } else { e })
}

fn remove_ways(g: &GBrep, faces: &[usize]) -> R<GBrep> {
    let said = |what: &str, x: &str| {
        if std::env::var_os("BZK_DEBUG_EDIT").is_some() {
            eprintln!("{what}: {x}");
        }
    };
    // What is left of a thin wall without its outer face is the hollow behind it, inside out.
    let signed = |b: &GBrep| {
        crate::gmass::volume(b).or_else(|| {
            let (lo, hi) = crate::gprim::bbox(b);
            crate::gmass::signed_estimate(b, mul(add(lo, hi), 0.5))
        })
    };
    let turned = |r: &GBrep| !crate::budget::env_on!("BZK_NO_TURNED_CHECK") && signed(r).is_some_and(|v| !(v > 0.0)) && signed(g).is_none_or(|v| v > 0.0);
    let e = match remove_plain(g, faces) {
        Ok(r) if turned(&r) => return no("the solid would turn inside out"),
        Ok(r) => return Ok(r),
        Err(e) => e,
    };
    if let (&[f], false) = (faces, crate::budget::env_on!("BZK_NO_UNROUND")) {
        match crate::gunround::remove(g, f) {
            Ok(r) => return Ok(r),
            Err(x) => said("one piece of a round", &x),
        }
    }
    if !faces.is_empty() && faces.iter().all(|&f| f < g.faces.len()) && !crate::budget::env_on!("BZK_NO_CAVITY") {
        match crate::gcavity::remove(g, faces) {
            Ok(r) => return Ok(r),
            Err(x) => said("a cavity", &x),
        }
    }
    if !faces.is_empty() && faces.iter().all(|&f| f < g.faces.len()) && !crate::budget::env_on!("BZK_NO_CELL") {
        match crate::gfill::remove(g, faces) {
            Ok(r) => return Ok(r),
            Err(x) => said("a cell", &x),
        }
    }
    Err(e)
}

/// The solid without these faces, their rounds taken off first: the wall of a hole with a round rim, or of a
/// pocket that is round everywhere, stands between others only then. Those whose walls are both left come back.
fn remove_with_rounds(g: &GBrep, faces: &[usize]) -> Option<GBrep> {
    if crate::budget::env_on!("BZK_NO_REMOVE_WITH_ROUNDS") {
        return None;
    }
    let alone = crate::gunround::with_rounds(g, faces, &|h, on| remove_ways(h, on));
    // A piece of a run of rounds that has no end of its own: the whole run.
    if let Some(Ok(r)) = alone {
        return Some(r);
    }
    crate::gunround::whole_runs(g, faces).or_else(|| crate::gunround::with_rounds(g, &ring(g, faces)?, &|h, on| remove_ways(h, on))?.ok())
}

pub(crate) fn remove_plain(g: &GBrep, faces: &[usize]) -> R<GBrep> {
    if faces.is_empty() || faces.iter().any(|&f| f >= g.faces.len()) {
        return no("no such face");
    }
    let mut g = clean(g);
    let sz = size(&g);
    let mut left: Vec<usize> = faces.to_vec();
    left.sort_unstable();
    left.dedup();
    // A face that is a piece of the surface beside it leaves by joining the rest of it.
    if !crate::budget::env_on!("BZK_NO_JOIN_REMOVED") {
        let (h, was) = crate::gunify::unify_where(&g, &|a, b| left.contains(&a) != left.contains(&b));
        if h.faces.len() < g.faces.len() {
            // Except a piece of a bore, whose rest beside it would cover the gap as if nothing had been
            // taken away: the whole bore goes.
            let bore = |f: usize| {
                let (x, whole) = (&h.faces[f], !crate::budget::env_on!("BZK_NO_WHOLE_BORE"));
                whole && x.rev && matches!(x.surf, Surface::Cyl(..) | Surface::Cone(..)) && was[f].iter().any(|x| left.contains(x))
            };
            let rest: Vec<usize> = (0..h.faces.len()).filter(|&f| was[f].iter().all(|x| left.contains(x))).collect();
            left = if rest.is_empty() { (0..h.faces.len()).filter(|&f| bore(f)).collect() } else { rest };
            g = h;
        }
    }
    // An edge in pieces, where a blend ended against a wall, say, could not take up the change.
    if !crate::budget::env_on!("BZK_NO_JOIN_EDGES") {
        crate::gunify::edges(&mut g, sz.scale);
    }
    // One connected patch after another.
    while let Some(&first) = left.first() {
        let ef = edge_faces(&g);
        let mut patch = vec![first];
        let mut k = 0;
        while k < patch.len() {
            for &(e, _) in g.faces[patch[k]].wires.iter().flatten() {
                for &(f, _) in &ef[e] {
                    if left.contains(&f) && !patch.contains(&f) {
                        patch.push(f);
                    }
                }
            }
            k += 1;
        }
        let (h, was) = close(&g, &ef, &patch, &sz)?;
        left = left.iter().filter(|f| !patch.contains(f)).map(|f| was.iter().position(|w| w == f).unwrap()).collect();
        g = h;
    }
    if apart(&mut g) {
        // The outer shell of a solid comes first.
        for (si, k) in hollows(&g, &sz)?.into_iter().enumerate().filter(|x| x.1 > 0) {
            let (a, b) = (g.solids[si][0], g.solids[si][k]);
            g.shells.swap(a, b);
        }
    }
    Ok(g)
}

/// A bore that was the only way to a hollow leaves two closed shells: every connected piece becomes a
/// shell of its own. Says whether there were such.
fn apart(g: &mut GBrep) -> bool {
    let ef = edge_faces(g);
    let mut any = false;
    for sh in 0..g.shells.len() {
        let mut rest = std::mem::take(&mut g.shells[sh]);
        let mut pieces: Vec<Vec<usize>> = Vec::new();
        while let Some(f) = rest.pop() {
            let mut piece = vec![f];
            let mut k = 0;
            while k < piece.len() {
                for &(e, _) in g.faces[piece[k]].wires.iter().flatten() {
                    for &(o, _) in &ef[e] {
                        if let Some(i) = rest.iter().position(|&x| x == o) {
                            piece.push(rest.swap_remove(i));
                        }
                    }
                }
                k += 1;
            }
            piece.sort_unstable();
            pieces.push(piece);
        }
        let mut pieces = pieces.into_iter();
        g.shells[sh] = pieces.next().unwrap_or_default();
        for p in pieces {
            any = true;
            g.shells.push(p);
            let new = g.shells.len() - 1;
            if let Some(s) = g.solids.iter_mut().find(|s| s.contains(&sh)) {
                s.push(new);
            }
        }
    }
    any
}

/// A stretch of the gap's boundary along one kept face: the face, its wire, the edges in the
/// wire's order from corner `from` to corner `to`, and whether it is the whole wire.
#[derive(Clone, Debug)]
struct Run {
    face: usize,
    wire: usize,
    edges: Vec<(usize, bool)>,
    from: usize,
    to: usize,
    whole: bool,
}

impl Run {
    /// Its corners in the order round the gap (the wires of a reversed face run the other way).
    fn around(&self, g: &GBrep) -> (usize, usize) {
        if g.faces[self.face].rev { (self.to, self.from) } else { (self.from, self.to) }
    }
}

fn runs(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize]) -> Vec<Run> {
    let cut = |e: usize| ef[e].iter().any(|u| patch.contains(&u.0));
    let ends = |&(e, fw): &(usize, bool)| if fw { (g.edges[e].v0, g.edges[e].v1) } else { (g.edges[e].v1, g.edges[e].v0) };
    let mut out = Vec::new();
    for (face, f) in g.faces.iter().enumerate().filter(|x| !patch.contains(&x.0)) {
        for (wire, w) in f.wires.iter().enumerate() {
            if !w.iter().any(|u| cut(u.0)) {
                continue;
            }
            let Some(start) = w.iter().position(|u| !cut(u.0)) else {
                let v = ends(&w[0]).0;
                out.push(Run { face, wire, edges: w.clone(), from: v, to: v, whole: true });
                continue;
            };
            let mut now: Vec<(usize, bool)> = Vec::new();
            for k in 1..=w.len() {
                let u = w[(start + k) % w.len()];
                if cut(u.0) {
                    now.push(u);
                } else if !now.is_empty() {
                    let edges = std::mem::take(&mut now);
                    out.push(Run { face, wire, from: ends(&edges[0]).0, to: ends(edges.last().unwrap()).1, edges, whole: false });
                }
            }
        }
    }
    out
}

/// The solid without the faces of one connected patch, and each face's number before.
fn close(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    let rs = runs(g, ef, patch);
    if std::env::var_os("BZK_DEBUG_EDIT").is_some() {
        let kind = |f: usize| format!("{:?}", g.faces[f].surf).chars().take_while(|c| *c != '(').collect::<String>();
        eprintln!("patch {:?}", patch.iter().map(|&f| (f, kind(f), g.faces[f].wires.len())).collect::<Vec<_>>());
        for r in &rs {
            eprintln!("  {} f{} w{}/{} v{} -> v{} whole {} edges {:?}", kind(r.face), r.face, r.wire, g.faces[r.face].wires.len(), r.from, r.to, r.whole, r.edges.iter().map(|&(e, _)| (e, g.edges[e].v0, g.edges[e].v1)).collect::<Vec<_>>());
        }
    }
    if rs.is_empty() {
        return no("nothing would be left");
    }
    // A hole, a pocket or a boss: its boundary goes all the way round in every face it stands on.
    if rs.iter().all(|r| r.whole) {
        let ways: Vec<Option<bool>> = rs
            .iter()
            .map(|r| {
                let f = &g.faces[r.face];
                let polys = aligned(&f.surf, wire_polys(g, f, 1e-3 * sz.scale));
                (f.wires.len() > 1 && nested(&polys)).then(|| outer(&polys).0 == r.wire)
            })
            .collect();
        if ways.iter().all(|w| w.is_some()) {
            return plug(g, patch, &rs, &ways, sz);
        }
    }
    let one = match rs.len() {
        // A round between two faces that go all the way round, each with one closed run.
        2 if rs.iter().all(|r| r.from == r.to) => join(g, ef, patch, &rs, [0, 1], sz),
        2 if !crate::budget::env_on!("BZK_NO_BETWEEN") => corner_to_corner(g, patch, &rs, sz),
        3 => corner(g, patch, &rs, sz),
        4 => four(g, ef, patch, &rs, sz)
            .or_else(|x| flat_over(g, ef, patch, &rs, sz).or_else(|_| join_over(g, ef, patch, &rs, sz)).map_err(|_| x)),
        _ => join_over(g, ef, patch, &rs, sz),
    };
    if one.is_ok() || patch.len() < 2 || crate::budget::env_on!("BZK_NO_COLLAPSE") {
        return one;
    }
    let all = match tips(g, ef, patch) {
        Some(t) => collapse(&t, &edge_faces(&t), patch, sz),
        None => collapse(g, ef, patch, sz),
    };
    all.or_else(|x| {
        debug(|| format!("round by round: {x}"));
        one
    })
}

/// Where a round goes over a corner no wider than it is, its piece there runs out in a tip and the pieces
/// beside it meet in a crease from there up to the common face. For the gap they are one row all the same:
/// the solid with an edge of the common face in the tip's and the crease's place, which stands for the one
/// that comes back there (it has the other side's curve). None where the patch has no such piece.
fn tips(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize]) -> Option<GBrep> {
    if crate::budget::env_on!("BZK_NO_EDIT_TIPS") {
        return None;
    }
    let mut h = g.clone();
    let mut any = false;
    let ends = |g: &GBrep, (e, fw): (usize, bool)| if fw { (g.edges[e].v0, g.edges[e].v1) } else { (g.edges[e].v1, g.edges[e].v0) };
    let inside = |e: usize| ef[e].iter().all(|u| patch.contains(&u.0));
    for &f in patch {
        let [w] = &g.faces[f].wires[..] else { continue };
        // One side at a kept face, two cuts to the pieces beside it, and between these the tip.
        let side: Vec<usize> = (0..w.len()).filter(|&k| ef[w[k].0].iter().any(|u| !patch.contains(&u.0))).collect();
        let &[k] = &side[..] else { continue };
        let n = w.len();
        let point = |k: usize| g.edges[w[k % n].0].curve.is_none();
        let (cut1, cut0) = (w[(k + 1) % n], w[(k + n - 1) % n]);
        if !(n == 3 || n == 4 && point(k + 2)) || !inside(cut0.0) || !inside(cut1.0) || cut0.0 == cut1.0 {
            continue;
        }
        let tip = ends(g, cut1).1;
        if ends(g, cut0).0 != tip {
            continue;
        }
        let other = |e: usize| ef[e].iter().map(|u| u.0).find(|&x| x != f);
        let (Some(p0), Some(p1)) = (other(cut0.0), other(cut1.0)) else { continue };
        // The crease, where the tip lies below the common face.
        let crease = g.faces[p0].wires.iter().flatten().map(|u| u.0).find(|&e| {
            let ed = &g.edges[e];
            e != cut0.0 && ed.curve.is_some() && (ed.v0 == tip || ed.v1 == tip) && ef[e].iter().any(|u| u.0 == p1)
        });
        let top = crease.map_or(tip, |e| if g.edges[e].v0 == tip { g.edges[e].v1 } else { g.edges[e].v0 });
        // The common face, where its edges with the two pieces follow each other at the crease's end.
        let on = |e: usize| if ef[e].iter().any(|u| u.0 == p0) { Some(0) } else if ef[e].iter().any(|u| u.0 == p1) { Some(1) } else { None };
        let place = g.faces.iter().enumerate().filter(|x| !patch.contains(&x.0)).find_map(|(t, x)| {
            x.wires.iter().enumerate().find_map(|(wi, w)| {
                (0..w.len()).find(|&k| {
                    let (a, b) = (w[k], w[(k + 1) % w.len()]);
                    a.0 != b.0 && ends(g, a).1 == top && matches!((on(a.0), on(b.0)), (Some(x), Some(y)) if x != y)
                }).map(|k| (t, wi, k))
            })
        });
        let Some((t, wi, at)) = place else { continue };
        let (before, after) = { let w = &g.faces[t].wires[wi]; (w[at], w[(at + 1) % w.len()]) };
        // A corner of its own for each piece: `top` for p0, a new one for p1.
        let new = h.verts.len();
        h.verts.push(h.verts[top].clone());
        let from = if on(before.0) == Some(0) { after } else { before };
        let swap = |ed: &mut GEdge, was: usize, to: usize| if ed.v0 == was { ed.v0 = to } else if ed.v1 == was { ed.v1 = to };
        swap(&mut h.edges[from.0], top, new);
        swap(&mut h.edges[cut0.0], tip, top);
        swap(&mut h.edges[cut1.0], tip, new);
        let mut ed = g.edges[w[k].0].clone();
        let low = ends(g, cut0).1;
        let up = |v: usize| if v == low { top } else { new };
        (ed.v0, ed.v1) = (up(ed.v0), up(ed.v1));
        ed.pcs.clear();
        let id = h.edges.len();
        let way = |v: usize| ed.v0 == v;
        let first = if on(before.0) == Some(0) { top } else { new };
        let i = h.faces[t].wires[wi].iter().position(|u| *u == before)?;
        h.faces[t].wires[wi].insert(i + 1, (id, way(first)));
        h.faces[f].wires[0] = vec![w[k], cut1, (id, way(new)), cut0];
        h.edges.push(ed);
        if let Some(c) = crease {
            for p in [p0, p1] {
                h.faces[p].wires.iter_mut().for_each(|w| w.retain(|u| u.0 != c));
            }
        }
        any = true;
    }
    any.then_some(h)
}

/// The half plane of the seam that ends at a closed run, and the corner there.
fn seam_at(g: &GBrep, ef: &[Vec<(usize, bool)>], r: &Run) -> Option<((P3, P3), P3)> {
    let v = r.from;
    let on = g.edges.iter().enumerate().any(|(e, ed)| (ed.v0 == v || ed.v1 == v) && ef[e].len() == 2 && ef[e][0].0 == ef[e][1].0 && ef[e][0].0 == r.face);
    on.then(|| meridian(&g.faces[r.face].surf, g.verts[v].p)).flatten().map(|m| (m, g.verts[v].p))
}

/// Closes a gap between two closed runs whose faces have their seams at different places: the new
/// closed edge is divided where each of them ends. None where one corner does for both.
fn join_twice(g: &GBrep, patch: &[usize], [ra, rb]: [&Run; 2], seams: [((P3, P3), P3); 2], sz: &Size) -> R<Option<(GBrep, Vec<usize>)>> {
    if crate::budget::env_on!("BZK_NO_JOIN_TWICE") {
        return Ok(None);
    }
    let [a, b] = seams.map(|(m, p)| common(g, &[ra.face, rb.face], p, Some(m), sz));
    let (qa, qb) = (a?, b?);
    if dist(qa, qb) < 1e-4 * sz.scale {
        return Ok(None);
    }
    let (e, fw) = ra.edges[0];
    let old = &g.edges[e];
    let Some(c) = old.curve.as_ref() else { return Ok(None) };
    // The first face's run lies on one circle, and so does its image on the face.
    let line = old.pcs.iter().find(|x| x.0 == ra.face).is_none_or(|x| matches!(x.1, PCurve::Line { .. }));
    let Some(turn) = c.period().filter(|_| line) else { return Ok(None) };
    let start = if fw { old.t0 } else { old.t1 };
    let ahead = if fw { 1.0 } else { -1.0 } * (old.t1 - old.t0).signum();
    let on = ((c.project(qb, None) - start) * ahead).rem_euclid(turn);
    let mid = start + ahead * on;
    let end = start + ahead * turn;
    let mut h = g.clone();
    let mut set: Vec<(usize, P3)> = Vec::new();
    let v = [(qa, ra.from), (qb, rb.from)].map(|(q, was)| {
        let v = h.verts.len();
        h.verts.push(GVert { p: q, tol: sz.tol });
        corners_to(&mut h, &[was], v);
        set.push((v, q));
        v
    });
    // Parameters on the second face: at the ends of its run, and near any other point of it.
    let of = |&(e, _): &(usize, bool), t: f64| g.edges[e].pcs.iter().find(|x| x.0 == rb.face).map(|x| x.1.at(t));
    let ends = |u: &(usize, bool)| { let d = &g.edges[u.0]; if u.1 { (d.t0, d.t1) } else { (d.t1, d.t0) } };
    let (first, last) = (rb.edges[0], *rb.edges.last().unwrap());
    let at_b = [of(&first, ends(&first).0), of(&last, ends(&last).1)];
    let near = |q: P3| {
        let mut best = (f64::INFINITY, None);
        for u in &rb.edges {
            let d = &g.edges[u.0];
            let Some(c) = &d.curve else { continue };
            for k in 0..=32 {
                let t = d.t0 + (d.t1 - d.t0) * k as f64 / 32.0;
                let l = dist(c.at(t), q);
                if l < best.0 {
                    best = (l, of(u, t));
                }
            }
        }
        best.1
    };
    let fwb = !(fw ^ g.faces[ra.face].rev) ^ g.faces[rb.face].rev;
    // From the first seam to the second, and on to the first again, as the first face's wire goes.
    let id = h.edges.len();
    for (k, (from, to)) in [(start, mid), (mid, end)].into_iter().enumerate() {
        let mut ed = old.clone();
        let (vs, ve) = (v[k], v[1 - k]);
        (ed.v0, ed.v1, ed.t0, ed.t1) = if fw { (vs, ve, from, to) } else { (ve, vs, to, from) };
        ed.pcs.retain(|x| x.0 == ra.face);
        // The second face's wire begins at the second seam: with the second piece where it goes the same way.
        let begins = if fwb == fw { k == 1 } else { k == 0 };
        let guess = if ed.v0 == v[1] { at_b[usize::from(!begins)] } else { near(qa) };
        if let Some(uv) = guess {
            let ub = g.faces[rb.face].surf.invert(h.verts[ed.v0].p, Some(uv));
            ed.pcs.push((rb.face, PCurve::Line { o: ub, d: [0.0; 2] }, None));
        }
        h.edges.push(ed);
    }
    let order = if fwb == fw { [id + 1, id] } else { [id, id + 1] };
    for (r, new) in [(ra, [(id, fw), (id + 1, fw)]), (rb, order.map(|e| (e, fwb)))] {
        let w = &mut h.faces[r.face].wires[r.wire];
        let k = w.iter().position(|u| *u == r.edges[0]).unwrap();
        // The run may go over the wire's end.
        w.rotate_left(k);
        w.retain(|u| !r.edges.contains(u));
        w.splice(0..0, new);
    }
    finish(g, h, patch, &set, &[id, id + 1], sz).map(Some)
}

/// Closes a gap between two flat faces that meet in the line between its two corners (a slot open
/// at one end, between the top and the front).
fn corner_to_corner(g: &GBrep, patch: &[usize], rs: &[Run], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    const NOT: &str = "the faces around the gap do not close it";
    let (a, b) = (&rs[0], &rs[1]);
    let ends = (a.from, a.to);
    if a.face == b.face || a.from == a.to || ends != (b.from, b.to) && ends != (b.to, b.from) {
        return no(NOT);
    }
    let (Surface::Plane(x), Surface::Plane(y)) = (&g.faces[a.face].surf, &g.faces[b.face].surf) else { return no(NOT) };
    let (p, q) = (g.verts[a.from].p, g.verts[a.to].p);
    let long = dist(p, q);
    let on = |x: &Ax, p: P3| dot(sub(p, x.o), x.z).abs() <= sz.tol;
    if len(cross(x.z, y.z)) < 1e-6 || long < 10.0 * sz.tol || ![x, y].iter().all(|x| on(x, p) && on(x, q)) {
        return no(NOT);
    }
    let mut h = g.clone();
    let id = h.edges.len();
    h.edges.push(GEdge { curve: Some(Curve::Line { p, d: mul(sub(q, p), 1.0 / long) }), t0: 0.0, t1: long, v0: a.from, v1: a.to, ..g.edges[a.edges[0].0].clone() });
    h.edges[id].pcs.clear();
    put(&mut h, a, &[(id, true)]);
    put(&mut h, b, &[(id, b.from == a.from)]);
    finish(g, h, patch, &[], &[id], sz)
}

/// Closes a gap with four faces around it: two that face each other meet again.
fn four(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize], rs: &[Run], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    // In order round the gap: each run of a kept face goes against the patch's own.
    let mut order = vec![0];
    while order.len() < 4 {
        let at = rs[*order.last().unwrap()].around(g).0;
        let Some(n) = (0..4).find(|k| !order.contains(k) && rs[*k].around(g).1 == at) else { return no("the gap's boundary is not one loop") };
        order.push(n);
    }
    // The two faces that meet again are those the patch went over into smoothly.
    let smooth = |r: usize| {
        rs[r].edges.iter().all(|&(e, _)| {
            let ed = &g.edges[e];
            ed.curve.as_ref().is_some_and(|c| ef[e].len() == 2 && kind_of(g, ed, c, &ef[e]) == Kind::Tangent)
        })
    };
    let score = |a: usize, b: usize| usize::from(smooth(order[a])) + usize::from(smooth(order[b]));
    let (x, y) = (score(0, 2), score(1, 3));
    let pairs = if x >= y { [[0, 2], [1, 3]] } else { [[1, 3], [0, 2]] };
    let first = join(g, ef, patch, rs, pairs[0].map(|k| order[k]), sz);
    if x != y {
        return first;
    }
    // Either pair may close it: only one of them must.
    match (first, join(g, ef, patch, rs, pairs[1].map(|k| order[k]), sz)) {
        (Ok(_), Ok(_)) => no("the gap can be closed in two ways"),
        (Ok(x), Err(_)) | (Err(_), Ok(x)) => Ok(x),
        (Err(e), Err(_)) => Err(e),
    }
}

/// Closes a gap across a flat face, which it left in two: a groove right through.
fn flat_over(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize], rs: &[Run], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    const NOT: &str = "the faces around the gap do not close it";
    let alike = |a: &Run, b: &Run| {
        let (fa, fb) = (&g.faces[a.face], &g.faces[b.face]);
        let (Surface::Plane(x), Surface::Plane(y)) = (&fa.surf, &fb.surf) else { return false };
        let same = dot(x.z, y.z) * if fa.rev == fb.rev { 1.0 } else { -1.0 };
        a.face != b.face && same > 0.0 && len(cross(x.z, y.z)) < 1e-12 && dot(sub(x.o, y.o), x.z).abs() <= sz.tol
    };
    let apart = |a: &Run, b: &Run| ![b.from, b.to].contains(&a.from) && ![b.from, b.to].contains(&a.to);
    let mut found = (0..4).flat_map(|a| (a + 1..4).map(move |b| (a, b))).filter(|&(a, b)| apart(&rs[a], &rs[b]) && alike(&rs[a], &rs[b]));
    let (Some((a, b)), None) = (found.next(), found.next()) else { return no(NOT) };
    let (ra, rb) = (&rs[a], &rs[b]);
    if ef.is_empty() || g.faces[ra.face].rev != g.faces[rb.face].rev {
        return no(NOT);
    }
    let mut h = g.clone();
    let mut fresh = Vec::new();
    // The faces beside it get a straight edge there, along the flat face.
    let mut link = |h: &mut GBrep, v: usize| -> R<(usize, bool)> {
        let r = rs.iter().enumerate().find(|(k, r)| *k != a && *k != b && (r.from == v || r.to == v)).ok_or(NOT)?.1;
        let (p, q) = (g.verts[r.from].p, g.verts[r.to].p);
        let l = dist(p, q);
        if l <= sz.tol || !matches!(g.faces[r.face].surf, Surface::Plane(_)) {
            return no(NOT);
        }
        h.edges.push(GEdge { v0: r.from, v1: r.to, t0: 0.0, t1: l, curve: Some(Curve::Line { p, d: mul(sub(q, p), 1.0 / l) }), ..g.edges[r.edges[0].0].clone() });
        let id = h.edges.len() - 1;
        h.edges[id].pcs.clear();
        fresh.push(id);
        put(h, r, &[(id, true)]);
        Ok((id, r.from == v))
    };
    // Round the whole flat face: its first part, over the gap, its second part and back.
    let (over, back) = (link(&mut h, ra.from)?, link(&mut h, rb.from)?);
    let rest = |r: &Run| {
        let w = &g.faces[r.face].wires[r.wire];
        let k = w.iter().position(|u| *u == r.edges[0]).unwrap();
        (r.edges.len()..w.len()).map(|i| w[(k + i) % w.len()]).collect::<Vec<_>>()
    };
    let wire: Vec<(usize, bool)> = rest(ra).into_iter().chain([over]).chain(rest(rb)).chain([back]).collect();
    h.faces[ra.face].wires[ra.wire] = wire;
    h.faces[rb.face].wires.remove(rb.wire);
    let holes = std::mem::take(&mut h.faces[rb.face].wires);
    h.faces[ra.face].wires.extend(holes);
    let gone: Vec<usize> = patch.iter().copied().chain([rb.face]).collect();
    let (h, was) = finish(g, h, &gone, &[], &fresh, sz)?;
    Ok((h, was))
}

/// Takes away a run of rounds (or bevels), or several that meet in corners: each of them leaves
/// the edge in which the two faces beside it meet, and what lies between two of them, or at the
/// end of one, a corner.
fn collapse(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    // An edge between two faces that stay is to go on past its end, which a spline does not by itself.
    let lines = (!crate::budget::env_on!("BZK_NO_COLLAPSE_LINES")).then(|| {
        let mut h = g.clone();
        straighten(&mut h, patch, sz);
        let ends: Vec<usize> = patch.iter().flat_map(|&f| g.faces[f].wires.iter().flatten()).flat_map(|u| [g.edges[u.0].v0, g.edges[u.0].v1]).collect();
        for (e, ed) in h.edges.iter_mut().enumerate().filter(|x| x.1.v0 != x.1.v1 && ends.contains(&x.1.v0) != ends.contains(&x.1.v1)) {
            if let (Some(c @ Curve::Nurbs(_)), true) = (&ed.curve, ef[e].iter().all(|u| !patch.contains(&u.0))) {
                ed.curve = Some(longer_curve(c, 0.2 * sz.scale, Past::Tangent));
            }
        }
        h
    });
    let g = lines.as_ref().unwrap_or(g);
    let kept = |e: usize| ef[e].iter().map(|u| u.0).find(|f| !patch.contains(f));
    let smooth = |e: usize| g.edges[e].curve.as_ref().is_some_and(|c| ef[e].len() == 2 && kind_of(g, &g.edges[e], c, &ef[e]) == Kind::Tangent);
    // The two sides of each round: where it goes over into kept faces, or else what it has with them.
    let mut bands: Vec<[usize; 2]> = Vec::new();
    let mut across: Vec<usize> = Vec::new();
    for &f in patch {
        let [w] = &g.faces[f].wires[..] else { return no("a face of the gap has holes") };
        let beside: Vec<usize> = w.iter().map(|u| u.0).filter(|&e| kept(e).is_some()).collect();
        let over: Vec<usize> = beside.iter().copied().filter(|&e| smooth(e)).collect();
        let sides = if over.len() == 2 { over } else { beside };
        match sides[..] {
            [a, b] => bands.push([a, b]),
            [] => {}
            _ => return no("a face of the gap is not between two others"),
        }
        across.extend(w.iter().map(|u| u.0).filter(|e| !sides.contains(e)));
    }
    // What each corner of the gap becomes one with.
    let mut to: Vec<usize> = (0..g.verts.len()).collect();
    for &e in &across {
        let (a, b) = (to[g.edges[e].v0], to[g.edges[e].v1]);
        to.iter_mut().filter(|x| **x == b).for_each(|x| *x = a);
    }
    let mut groups: Vec<usize> = bands.iter().flatten().flat_map(|&e| [to[g.edges[e].v0], to[g.edges[e].v1]]).collect();
    groups.sort_unstable();
    groups.dedup();
    let mut h = g.clone();
    let mut set: Vec<(usize, P3)> = Vec::new();
    for &k in &groups {
        let of: Vec<usize> = (0..to.len()).filter(|&v| to[v] == k).collect();
        let here = |e: &GEdge| of.contains(&e.v0) || of.contains(&e.v1);
        let mut faces: Vec<usize> = (0..g.edges.len()).filter(|&e| here(&g.edges[e])).flat_map(|e| ef[e].iter().map(|u| u.0)).filter(|f| !patch.contains(f)).collect();
        faces.sort_unstable();
        faces.dedup();
        let mid = mul(of.iter().fold([0.0; 3], |a, &v| add(a, g.verts[v].p)), 1.0 / of.len() as f64);
        // An edge that ends here within one face, or between two that go over into each other, goes on
        // to the others; else all of them meet.
        let line = (0..g.edges.len()).find(|&e| here(&g.edges[e]) && ef[e].iter().all(|u| !patch.contains(&u.0)) && ef[e].len() == 2 && (ef[e][0].0 == ef[e][1].0 || smooth(e)));
        debug(|| format!("corner at {mid:.3?} of {of:?}: faces {faces:?}, edge {line:?}"));
        let q = match line {
            // A round that runs out to nothing ends where the others meet as they are.
            _ if of.len() == 1 && !crate::budget::env_on!("BZK_NO_RUN_OUT_END") => mid,
            None => common(g, &faces, mid, None, sz)?,
            Some(e) => {
                let ed = &g.edges[e];
                let c = ed.curve.as_ref().ok_or("face edit: a degenerate edge")?;
                let rest: Vec<usize> = faces.iter().copied().filter(|f| ef[e].iter().all(|u| u.0 != *f)).collect();
                let &[first, ..] = &rest[..] else { return no("the faces around the gap do not meet") };
                let mut t = if of.contains(&ed.v0) { ed.t0 } else { ed.t1 };
                let off = |f: usize, t: f64| sdist(&g.faces[f].surf, c.at(t));
                let step = 1e-6 * (ed.t1 - ed.t0).abs();
                for _ in 0..50 {
                    let (Some(a), Some(b), Some(d)) = (off(first, t - step), off(first, t + step), off(first, t)) else { return no("a gap beside a face of this kind") };
                    let by = d * 2.0 * step / (b - a);
                    if !by.is_finite() || by.abs() > 10.0 * (ed.t1 - ed.t0).abs() {
                        return no("the faces around the gap do not meet");
                    }
                    t -= by;
                    if by.abs() < 1e-14 * (1.0 + t.abs()) {
                        break;
                    }
                }
                if rest.iter().any(|&f| off(f, t).is_none_or(|d| d.abs() > sz.tol)) {
                    return no("the faces around the gap do not meet");
                }
                c.at(t)
            }
        };
        let v = h.verts.len();
        h.verts.push(GVert { p: q, tol: sz.tol });
        corners_to(&mut h, &of, v);
        set.push((v, q));
        // Pulled ends are new corners now; so are those of the gap.
        for x in to.iter_mut().filter(|x| **x == k) {
            *x = v;
        }
    }
    let mut fresh: Vec<usize> = Vec::new();
    for [a, b] in bands {
        let (fa, fb) = (kept(a).unwrap(), kept(b).unwrap());
        if fa == fb {
            return no("a gap between a face and itself");
        }
        let at = |h: &GBrep, f: usize, e: usize| h.faces[f].wires.iter().enumerate().find_map(|(w, x)| x.iter().position(|u| u.0 == e).map(|k| (w, k)));
        let (Some((wa, ka)), Some((wb, kb))) = (at(&h, fa, a), at(&h, fb, b)) else { return no("the gap's boundary is not one loop") };
        let (ea, eb) = (&g.edges[a], &g.edges[b]);
        let mut ed = ea.clone();
        (ed.v0, ed.v1) = (to[ea.v0], to[ea.v1]);
        if ed.v0 == ed.v1 {
            return no("the gap's boundary is not one loop");
        }
        // Where the second side starts with the new edge's first corner.
        let along = match (to[eb.v0] == ed.v0 && to[eb.v1] == ed.v1, to[eb.v0] == ed.v1 && to[eb.v1] == ed.v0) {
            (true, false) => true,
            (false, true) => false,
            _ => return no("the gap's boundary is not one loop"),
        };
        let fwa = h.faces[fa].wires[wa][ka].1;
        let fwb = !(fwa ^ g.faces[fa].rev) ^ g.faces[fb].rev;
        if (h.faces[fb].wires[wb][kb].1 == along) != fwb {
            return no("the gap's boundary is not one loop");
        }
        ed.pcs.retain(|x| x.0 == fa);
        if let Some(other) = eb.pcs.iter().find(|x| x.0 == fb) {
            let near = other.1.at(if along { eb.t0 } else { eb.t1 });
            let ub = g.faces[fb].surf.invert(h.verts[ed.v0].p, Some(near));
            ed.pcs.push((fb, PCurve::Line { o: ub, d: [0.0; 2] }, None));
        }
        let id = h.edges.len();
        h.edges.push(ed);
        h.faces[fa].wires[wa][ka] = (id, fwa);
        h.faces[fb].wires[wb][kb] = (id, fwb);
        fresh.push(id);
    }
    // At the end of a run the face there loses the edge it had with the round.
    for (_, f) in h.faces.iter_mut().enumerate().filter(|x| !patch.contains(&x.0)) {
        f.wires.iter_mut().for_each(|w| w.retain(|u| !across.contains(&u.0)));
    }
    finish(g, h, patch, &set, &fresh, sz)
}

/// Drops a patch that ends in whole wires. A face it left through a hole loses the hole. A face
/// it bounded from outside (`ways`: the floor of a counterbore, say) goes with it, but what went
/// on from there through a hole in that face now ends in the hole's place: a plug, the other way
/// up.
fn plug(g: &GBrep, patch: &[usize], rs: &[Run], ways: &[Option<bool>], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    let mut h = g.clone();
    let mut touched = vec![false; g.faces.len()];
    let mut was: Vec<usize> = (0..g.faces.len()).collect();
    for fi in 0..g.faces.len() {
        let here: Vec<usize> = (0..rs.len()).filter(|&k| rs[k].face == fi).collect();
        if here.is_empty() {
            continue;
        }
        touched[fi] = true;
        let rest: Vec<Vec<(usize, bool)>> = g.faces[fi].wires.iter().enumerate().filter(|x| !here.iter().any(|&k| rs[k].wire == x.0)).map(|x| x.1.clone()).collect();
        if !here.iter().any(|&k| ways[k] == Some(true)) {
            h.faces[fi].wires = rest.into();
            continue;
        }
        if rest.is_empty() {
            return no("nothing would be left of a face beside the gap");
        }
        // What stands on the floor of a recess instead of going on below it would then be there twice, once
        // in the filled space. (Where a boss is taken off its end goes with it, whatever is in that.)
        let inner = |u: &(usize, bool)| crate::gfillet::inner_edge(g, u.0);
        let recess = here.iter().filter(|&&k| ways[k] == Some(true)).flat_map(|&k| &rs[k].edges).find_map(inner);
        if recess == Some(true) && rest.iter().flatten().any(|u| inner(u) == Some(true)) && !crate::budget::env_on!("BZK_NO_STANDING") {
            return no("something stands on the floor of the gap");
        }
        for (k, w) in rest.into_iter().enumerate() {
            let wire: Vec<(usize, bool)> = w.iter().rev().map(|&(e, fw)| (e, !fw)).collect();
            let old = &g.faces[fi];
            let face = GFace { surf: old.surf.clone(), rev: !old.rev, wires: vec![wire].into(), tol: old.tol, tag: old.tag };
            if k == 0 {
                h.faces[fi] = face;
                continue;
            }
            let id = h.faces.len();
            for &(e, _) in &w {
                h.edges[e].pcs.iter_mut().filter(|x| x.0 == fi).for_each(|x| x.0 = id);
            }
            h.faces.push(face);
            h.shells.iter_mut().filter(|s| s.contains(&fi)).for_each(|s| s.push(id));
            touched.push(true);
            was.push(fi);
        }
    }
    let (h, kept) = without(h, patch);
    let was: Vec<usize> = kept.iter().map(|&f| was[f]).collect();
    let touched = kept.iter().map(|&f| touched[f]).collect();
    Ok((sound(g, (h, touched), &was, 0.0, sz)?, was))
}

/// The solid without the faces of the patch, and each face's number before.
fn without(mut h: GBrep, patch: &[usize]) -> (GBrep, Vec<usize>) {
    let was: Vec<usize> = (0..h.faces.len()).filter(|f| !patch.contains(f)).collect();
    let mut now = vec![usize::MAX; h.faces.len()];
    was.iter().enumerate().for_each(|(k, &f)| now[f] = k);
    h.faces = was.iter().map(|&f| h.faces[f].clone()).collect();
    for e in &mut h.edges {
        e.pcs.retain(|x| now[x.0] != usize::MAX);
        e.pcs.iter_mut().for_each(|x| x.0 = now[x.0]);
    }
    for s in &mut h.shells {
        *s = s.iter().map(|&f| now[f]).filter(|&f| f != usize::MAX).collect();
    }
    crate::gfillet::compact(&mut h);
    (h, was)
}

/// The place where the given faces meet, near p.
fn common(g: &GBrep, faces: &[usize], p: P3, seam: Option<(P3, P3)>, sz: &Size) -> R<P3> {
    let mut cons: Vec<Con> = Vec::new();
    for &f in faces {
        if sdist(&g.faces[f].surf, p).is_none() {
            return no("a gap beside a face of this kind");
        }
        cons.push(Con::Surf(&g.faces[f].surf));
    }
    if let Some((o, n)) = seam {
        cons.push(Con::Plane(o, n));
    }
    match solve_point(&cons, p, sz.scale).filter(|r| r.1 > 1e-8) {
        Some((q, _)) => Ok(q),
        None => no("the faces around the gap do not meet"),
    }
}

/// The middle of a run.
fn middle(g: &GBrep, r: &Run) -> P3 {
    let pts: Vec<P3> = r.edges.iter().filter_map(|&(e, _)| { let ed = &g.edges[e]; ed.curve.as_ref().map(|c| c.at(0.5 * (ed.t0 + ed.t1))) }).collect();
    mul(pts.iter().fold([0.0; 3], |a, p| add(a, *p)), 1.0 / pts.len().max(1) as f64)
}

/// Lets every kept edge that ended at one of the corners end at `to` instead.
fn corners_to(h: &mut GBrep, corners: &[usize], to: usize) {
    for e in &mut h.edges {
        for v in [&mut e.v0, &mut e.v1] {
            if corners.contains(v) {
                *v = to;
            }
        }
    }
}

/// Closes a gap with three faces around it in one corner.
fn corner(g: &GBrep, patch: &[usize], rs: &[Run], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    let c = mul(rs.iter().fold([0.0; 3], |a, r| add(a, middle(g, r))), 1.0 / 3.0);
    let q = common(g, &[rs[0].face, rs[1].face, rs[2].face], c, None, sz)?;
    let mut h = g.clone();
    let v = h.verts.len();
    h.verts.push(GVert { p: q, tol: sz.tol });
    // Where two of the faces only touched (the flats and the end of a chamfered nut), there is no edge
    // between them to go on: a new one runs from there to the corner.
    let on = |f: usize, e: usize| g.faces[f].wires.iter().flatten().any(|u| u.0 == e);
    let mut fresh: Vec<(usize, usize)> = Vec::new();
    let mut ends: Vec<usize> = rs.iter().flat_map(|r| [r.from, r.to]).collect();
    ends.sort_unstable();
    ends.dedup();
    for &w in ends.iter().filter(|_| !crate::budget::env_on!("BZK_NO_TOUCH_CORNER")) {
        let at: Vec<usize> = rs.iter().filter(|r| r.from == w || r.to == w).map(|r| r.face).collect();
        let &[a, b] = at.as_slice() else { continue };
        let shared = (0..g.edges.len()).any(|e| (g.edges[e].v0 == w || g.edges[e].v1 == w) && on(a, e) && on(b, e));
        let (p, long) = (g.verts[w].p, dist(g.verts[w].p, q));
        if a == b || shared || long < 10.0 * sz.tol {
            continue;
        }
        let half = mul(add(p, q), 0.5);
        if ![a, b].iter().all(|&f| [p, half].iter().all(|&x| sdist(&g.faces[f].surf, x).is_some_and(|d| d.abs() <= sz.tol))) {
            continue;
        }
        fresh.push((w, h.edges.len()));
        h.edges.push(GEdge { curve: Some(Curve::Line { p, d: mul(sub(q, p), 1.0 / long) }), t0: 0.0, t1: long, v0: w, v1: v, tol: sz.tol, pcs: Vec::new().into() });
    }
    ends.retain(|w| !fresh.iter().any(|x| x.0 == *w));
    corners_to(&mut h, &ends, v);
    let new = |w: usize| fresh.iter().find(|x| x.0 == w).map(|x| x.1);
    for r in rs {
        let way: Vec<(usize, bool)> = new(r.from).map(|e| (e, true)).into_iter().chain(new(r.to).map(|e| (e, false))).collect();
        put(&mut h, r, &way);
    }
    finish(g, h, patch, &[(v, q)], &fresh.iter().map(|x| x.1).collect::<Vec<_>>(), sz)
}

/// Closes a gap by letting the faces of two of its runs, `pair`, meet in a new edge; the faces
/// of the others are trimmed at its ends.
fn join(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize], rs: &[Run], pair: [usize; 2], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    let [ra, rb] = pair.map(|k| &rs[k]);
    if ra.face == rb.face {
        return no("a gap between a face and itself");
    }
    let mut h = g.clone();
    let nv = h.verts.len();
    let mut set: Vec<(usize, P3)> = Vec::new();
    let mut new_corner = |h: &mut GBrep, q: P3, ends: &[usize]| {
        let v = h.verts.len();
        h.verts.push(GVert { p: q, tol: sz.tol });
        corners_to(h, ends, v);
        set.push((v, q));
        v
    };
    // The new edge runs as the first face's wire did, from the corner beside the run's start.
    let mut start = rb.from;
    // Runs of faces beside the gap that go on to one of the two faces with an edge of their own
    // (which end of the first run, whether that face is the second one).
    let mut mitres: Vec<(usize, usize)> = Vec::new();
    let mut beside: Vec<&Run> = Vec::new();
    let (from, to) = if rs.len() == 2 {
        // A closed edge starts where a seam runs into it.
        let seams = [ra, rb].map(|r| seam_at(g, ef, r));
        if let [Some(a), Some(b)] = seams {
            if let Some(two) = join_twice(g, patch, [ra, rb], [a, b], sz)? {
                return Ok(two);
            }
        }
        let seam = seams.into_iter().flatten().next();
        let ((o, n), p) = match seam {
            Some(x) => x,
            None => {
                let p = g.verts[ra.from].p;
                // (The run starts at the end of its first edge where it goes against that.)
                let (e, fw) = ra.edges[0];
                let x = &g.edges[e];
                let t = if fw || crate::budget::env_on!("BZK_NO_ROUND_WAY") { x.t0 } else { x.t1 };
                ((p, unit(x.curve.as_ref().ok_or("face edit: a degenerate edge")?.d1(t).1)), p)
            }
        };
        let q = common(g, &[ra.face, rb.face], p, Some((o, n)), sz)?;
        let v = new_corner(&mut h, q, &[ra.from, rb.from]);
        (v, v)
    } else {
        // The runs beside the first one's start and its end.
        let side = |v: usize| rs.iter().enumerate().find(|(k, r)| !pair.contains(k) && (r.from == v || r.to == v)).map(|x| x.1);
        let (Some(rc), Some(rd)) = (side(ra.from), side(ra.to)) else { return no("the gap's boundary is not one loop") };
        if (rc.from, rc.to) == (rd.from, rd.to) {
            return no("the gap's boundary is not one loop");
        }
        start = if rc.from == ra.from { rc.to } else { rc.from };
        let mut at = [0, 0];
        beside = vec![rc, rd];
        for (k, r) in [rc, rd].into_iter().enumerate() {
            let ends = if k == 0 { [ra.from, rb.from, rb.to] } else { [ra.to, rb.from, rb.to] };
            match common(g, &[ra.face, rb.face, r.face], middle(g, r), None, sz) {
                Ok(q) => {
                    if let Some((over, stays)) = one_stays(g, ef, patch, [ra, rb], r, q, sz) {
                        at[k] = new_corner(&mut h, q, &[over]);
                        mitres.push((k, stays));
                        continue;
                    }
                    at[k] = new_corner(&mut h, q, &[r.from, r.to]);
                    h.faces[r.face].wires[r.wire].retain(|u| !r.edges.contains(u));
                }
                Err(why) => {
                    debug(|| format!("beside face {}: {why}; mitred", r.face));
                    let Some((q, over, stays)) = mitre(g, ef, patch, [ra, rb], r, ends[0], sz) else { return Err(why) };
                    at[k] = new_corner(&mut h, q, &[over]);
                    mitres.push((k, stays));
                }
            }
        }
        (at[0], at[1])
    };
    // The old edge beside the first face says where the new one runs.
    let (e, fw) = ra.edges[0];
    let mut ed = g.edges[e].clone();
    (ed.v0, ed.v1) = if fw { (from, to) } else { (to, from) };
    let (e2, fw2) = rb.edges[0];
    let fwb = !(fw ^ g.faces[ra.face].rev) ^ g.faces[rb.face].rev;
    // Its first corner is the start of the second face's run, or, where it goes against that, the
    // end: on a closed run the same place, but a turn apart in the parameters.
    let turned = rs.len() == 2 && !fwb;
    let (e2, fw2) = if turned { *rb.edges.last().unwrap() } else { (e2, fw2) };
    let eb = &g.edges[e2];
    // Edges carry no parameters on planes.
    ed.pcs.retain(|x| x.0 == ra.face);
    // Against the wire, a closed edge starts where the wire ends: in the parameters of its last piece.
    if let (true, false, &[.., (last, on)]) = (rs.len() == 2, fw, ra.edges.as_slice()) {
        if ra.edges.len() > 1 && !crate::budget::env_on!("BZK_NO_ROUND_WAY") {
            let x = &g.edges[last];
            if let (Some(p), Some(mine)) = (x.pcs.iter().find(|p| p.0 == ra.face), ed.pcs.first_mut()) {
                mine.1 = PCurve::Line { o: p.1.at(if on { x.t1 } else { x.t0 }), d: [0.0; 2] };
            }
        }
    }
    if let Some(other) = eb.pcs.iter().find(|x| x.0 == rb.face) {
        // The first corner's parameters on the second face, near where its run had that end.
        let same_start = if rs.len() == 2 { fwb } else { (start == rb.from) == fw };
        let near = other.1.at(if same_start == fw2 { eb.t0 } else { eb.t1 });
        let ub = g.faces[rb.face].surf.invert(h.verts[ed.v0].p, Some(near));
        ed.pcs.push((rb.face, PCurve::Line { o: ub, d: [0.0; 2] }, None));
    }
    let id = h.edges.len();
    h.edges.push(ed);
    for (r, f) in [(ra, fw), (rb, fwb)] {
        let w = &mut h.faces[r.face].wires[r.wire];
        let k = w.iter().position(|u| *u == r.edges[0]).unwrap();
        w[k] = (id, f);
        w.retain(|u| !r.edges.contains(u));
    }
    let mut fresh = vec![id];
    for (k, on) in mitres {
        // The edge the face beside the gap had with the patch now runs over the face it reaches.
        let (r, s) = (beside[k], [ra, rb][on]);
        let (e, fw) = r.edges[0];
        let mut ed = h.edges[e].clone();
        ed.pcs.retain(|x| x.0 == r.face);
        let new = h.edges.len();
        h.edges.push(ed);
        fresh.push(new);
        let w = &mut h.faces[r.face].wires[r.wire];
        let i = w.iter().position(|u| *u == r.edges[0]).unwrap();
        w[i].0 = new;
        // In the other face's wire it lies between the new edge and the corner that stays.
        let use_ = (new, !(fw ^ g.faces[r.face].rev) ^ g.faces[s.face].rev);
        let first = r.from == s.from || r.to == s.from;
        let w = &mut h.faces[s.face].wires[s.wire];
        let i = w.iter().position(|u| u.0 == id).unwrap();
        w.insert(if first { i } else { i + 1 }, use_);
    }
    debug_assert!(set.iter().all(|x| x.0 >= nv));
    finish(g, h, patch, &set, &fresh, sz)
}

/// Closes a gap like `join` where the faces that meet again, those the patch goes over into smoothly, have
/// several others between them at an end (a round of a boss that stands half on a face and half
/// beside it). The corner lies on one of these; the edges between them run on to the face they come to.
fn join_over(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize], rs: &[Run], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    const NOT: &str = "the faces around the gap do not close it";
    if crate::budget::env_on!("BZK_NO_JOIN_OVER") || rs.len() > 8 || rs.iter().any(|r| r.whole) {
        return no(NOT);
    }
    let smooth = |r: &Run| {
        r.edges.iter().all(|&(e, _)| {
            let ed = &g.edges[e];
            ed.curve.as_ref().is_some_and(|c| ef[e].len() == 2 && kind_of(g, ed, c, &ef[e]) == Kind::Tangent)
        })
    };
    let pair: Vec<usize> = (0..rs.len()).filter(|&k| smooth(&rs[k])).collect();
    let &[a, b] = &pair[..] else { return no(NOT) };
    let (ra, rb) = (&rs[a], &rs[b]);
    if ra.face == rb.face {
        return no("a gap between a face and itself");
    }
    // From each end of the first run over the others to the second, with the corners passed.
    let chain = |from: usize| -> Option<(Vec<usize>, Vec<usize>)> {
        let (mut over, mut at) = (Vec::new(), vec![from]);
        loop {
            let v = *at.last().unwrap();
            let k = (0..rs.len()).find(|k| *k != a && !over.contains(k) && (rs[*k].from == v || rs[*k].to == v))?;
            if k == b {
                return Some((over, at));
            }
            over.push(k);
            at.push(if rs[k].from == v { rs[k].to } else { rs[k].from });
        }
    };
    let (Some(ca), Some(cb)) = (chain(ra.from), chain(ra.to)) else { return no("the gap's boundary is not one loop") };
    if ca.0.is_empty() || cb.0.is_empty() || ca.0.len() + cb.0.len() + 2 != rs.len() {
        return no("the gap's boundary is not one loop");
    }
    let mut found = None;
    let mut why = String::new();
    for i in 0..ca.0.len() {
        for j in 0..cb.0.len() {
            match joined_at(g, ef, patch, rs, [ra, rb], [(&ca, i), (&cb, j)], sz) {
                Ok(_) if found.is_some() => return no("the gap can be closed in two ways"),
                Ok(x) => found = Some(x),
                Err(e) => {
                    debug(|| format!("corners on runs {i} and {j}: {e}"));
                    why = e;
                }
            }
        }
    }
    found.ok_or(why)
}

/// `join_over` with the new edge's corners on given faces of the two chains.
#[allow(clippy::type_complexity)]
fn joined_at(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize], rs: &[Run], [ra, rb]: [&Run; 2], chains: [(&(Vec<usize>, Vec<usize>), usize); 2], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    // The parameters a run has on its face at one of its ends.
    let par = |r: &Run, v: usize| -> Option<P2> {
        let ((e, fw), start) = if r.from == v { (r.edges[0], true) } else { (*r.edges.last()?, false) };
        let ed = &g.edges[e];
        ed.pcs.iter().find(|x| x.0 == r.face).map(|x| x.1.at(if fw == start { ed.t0 } else { ed.t1 }))
    };
    let mut h = g.clone();
    let mut set: Vec<(usize, P3)> = Vec::new();
    let mut fresh: Vec<usize> = Vec::new();
    let mut ends = [0; 2];
    // Pieces beside the new edge in the wires of the first and the second face, the outermost first.
    let mut pieces: [[Vec<(usize, bool)>; 2]; 2] = Default::default();
    for (side, &((over, at), on)) in chains.iter().enumerate() {
        let q = common(g, &[ra.face, rb.face, rs[over[on]].face], middle(g, &rs[over[on]]), None, sz)?;
        let mut corner = |h: &mut GBrep, q: P3| {
            h.verts.push(GVert { p: q, tol: sz.tol });
            set.push((h.verts.len() - 1, q));
            h.verts.len() - 1
        };
        let mid = corner(&mut h, q);
        ends[side] = mid;
        // Where the first (last) face has no edge with the face beside it there, the corner stays and a new edge
        // runs from it: a bevel round a corner, which has touched that face only in a point.
        let meets = |v: usize, f: usize, r: &Run| {
            (0..g.edges.len()).any(|e| (g.edges[e].v0 == v || g.edges[e].v1 == v) && ef[e].iter().any(|u| u.0 == f) && ef[e].iter().any(|u| u.0 == r.face))
        };
        let last = over.len() - 1;
        let stays = [!meets(at[0], ra.face, &rs[over[0]]), !meets(at[over.len()], rb.face, &rs[over[last]])];
        // The corners between the faces of the chain go to the first face before the new corner, to the second after it.
        let mut now = vec![usize::MAX; at.len()];
        for k in 1..over.len() {
            let to = if k <= on { ra.face } else { rb.face };
            // Usually one edge; two in line where the corner lies on an edge of a third face.
            let mut there: Option<P3> = None;
            for e in (0..g.edges.len()).filter(|&e| (g.edges[e].v0 == at[k] || g.edges[e].v1 == at[k]) && !ef[e].iter().any(|u| patch.contains(&u.0))) {
                let ed = &g.edges[e];
                let c = ed.curve.as_ref().ok_or("face edit: a degenerate edge")?;
                let Some(t) = slide(c, if ed.v0 == at[k] { ed.t0 } else { ed.t1 }, &g.faces[to].surf, sz) else { return no("the faces around the gap do not meet") };
                if there.is_some_and(|p| dist(p, c.at(t)) > sz.tol) {
                    return no("several edges at a corner of the gap");
                }
                there = Some(c.at(t));
            }
            now[k] = corner(&mut h, there.ok_or("face edit: a corner of the gap without an edge")?);
        }
        now[0] = if on == 0 { mid } else { now[1] };
        now[over.len()] = if on + 1 == over.len() { mid } else { now[over.len() - 1] };
        if stays[0] {
            now[0] = at[0];
        }
        if stays[1] {
            now[over.len()] = at[over.len()];
        }
        for k in 0..at.len() {
            corners_to(&mut h, &[at[k]], now[k]);
        }
        for (k, &o) in over.iter().enumerate() {
            let r = &rs[o];
            let along = r.from == at[k];
            // What the face keeps of its side: corners and which of the two faces it is on.
            let mut parts: Vec<([usize; 2], usize)> = Vec::new();
            if k <= on && (k > 0 || stays[0]) {
                parts.push(([now[k], if k == on { mid } else { now[k + 1] }], 0));
            }
            if k >= on && (k < last || stays[1]) {
                parts.push(([if k == on { mid } else { now[k] }, now[k + 1]], 1));
            }
            let (e, fw) = r.edges[0];
            let mut own: Vec<(usize, bool)> = Vec::new();
            for ([x, y], s) in parts {
                let course = sub(h.verts[y].p, h.verts[x].p);
                if dot(course, sub(g.verts[at[k + 1]].p, g.verts[at[k]].p)) <= 0.0 {
                    return no("the faces around the gap do not meet");
                }
                let face = [ra, rb][s];
                let mut ed = g.edges[e].clone();
                (ed.v0, ed.v1) = if along == fw { (x, y) } else { (y, x) };
                ed.pcs.retain(|p| p.0 == r.face);
                if let Some(near) = par(face, if s == 0 { at[0] } else { at[over.len()] }) {
                    let u = g.faces[face.face].surf.invert(h.verts[ed.v0].p, Some(near));
                    ed.pcs.push((face.face, PCurve::Line { o: u, d: [0.0; 2] }, None));
                }
                h.edges.push(ed);
                let id = h.edges.len() - 1;
                fresh.push(id);
                own.push((id, fw));
                pieces[s][side].push((id, !(fw ^ g.faces[r.face].rev) ^ g.faces[face.face].rev));
            }
            if !along {
                own.reverse();
            }
            put(&mut h, r, &own);
        }
        // On the second face the outermost piece is the last of the chain.
        pieces[1][side].reverse();
    }
    let (e, fw) = ra.edges[0];
    let mut ed = g.edges[e].clone();
    (ed.v0, ed.v1) = if fw { (ends[0], ends[1]) } else { (ends[1], ends[0]) };
    ed.pcs.retain(|x| x.0 == ra.face);
    let far = |side: usize| *chains[side].0.1.last().unwrap();
    if let Some(near) = par(rb, far(usize::from(!fw))) {
        let u = g.faces[rb.face].surf.invert(h.verts[ed.v0].p, Some(near));
        ed.pcs.push((rb.face, PCurve::Line { o: u, d: [0.0; 2] }, None));
    }
    h.edges.push(ed);
    let id = h.edges.len() - 1;
    fresh.push(id);
    let fwb = !(fw ^ g.faces[ra.face].rev) ^ g.faces[rb.face].rev;
    for (s, r, f) in [(0, ra, fw), (1, rb, fwb)] {
        // Which end of the new edge the run starts at.
        let first = if s == 0 || r.from == far(0) { 0 } else { 1 };
        let mut w = pieces[s][first].clone();
        w.push((id, f));
        w.extend(pieces[s][1 - first].iter().rev());
        put(&mut h, r, &w);
    }
    finish(g, h, patch, &set, &fresh, sz)
}

/// Puts other edges in a run's place.
fn put(h: &mut GBrep, r: &Run, new: &[(usize, bool)]) {
    let w = &mut h.faces[r.face].wires[r.wire];
    let Some(k) = w.iter().position(|u| *u == r.edges[0]) else { return };
    // From behind the run round to it again, so that a run over the wire's start stays in one piece.
    w.rotate_left(k);
    let rest = w.split_off(r.edges.len().min(w.len()));
    *w = new.iter().copied().chain(rest).collect();
}

/// The face of run `r` beside a gap touches one of the two faces that meet again and crosses the
/// other, a plane (a round removed where it is mitred with the next one): the three have no
/// corner of their own. The line of touch ends on the plane, and from there to the corner the
/// run already has with the plane the face meets it in an edge. Returns that end, the corner that
/// moves there and which of the two faces is the plane. `va`: the run's corner on the first face.
fn mitre(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize], pair: [&Run; 2], r: &Run, va: usize, sz: &Size) -> Option<(P3, usize, usize)> {
    if r.edges.len() != 1 || crate::budget::env_on!("BZK_NO_MITRE") {
        return None;
    }
    let vb = if r.from == va { r.to } else { r.from };
    let mut found = None;
    for (over, on) in [(va, 1), (vb, 0)] {
        let (touched, plane) = (pair[1 - on].face, pair[on].face);
        if !matches!(g.faces[plane].surf, Surface::Plane(_)) {
            continue;
        }
        // The straight edge of touch that runs into the gap.
        let line = g.edges.iter().enumerate().find_map(|(e, ed)| {
            let of: Vec<usize> = ef[e].iter().map(|u| u.0).collect();
            let c = ed.curve.as_ref()?;
            let here = (ed.v0 == over || ed.v1 == over) && of.len() == 2 && of.contains(&touched) && of.contains(&r.face) && !of.iter().any(|f| patch.contains(f));
            match c {
                Curve::Line { d, .. } if here && kind_of(g, ed, c, &ef[e]) == Kind::Tangent => Some(*d),
                _ => None,
            }
        });
        let Some(d) = line else { continue };
        let Surface::Plane(ax) = &g.faces[plane].surf else { continue };
        let (p, across) = (g.verts[over].p, dot(d, ax.z));
        if across.abs() < 1e-3 {
            continue;
        }
        let q = add(p, mul(d, dot(sub(ax.o, p), ax.z) / across));
        if dist(p, q) > sz.scale || found.is_some() {
            return None;
        }
        found = Some((q, over, on));
    }
    found
}

/// Which of a run's two corners stays because an edge that ends there does not lead to the new corner q:
/// the run's face then has an edge with the face it lies on (two grooves that met in a mitre, one of
/// them filled: the other goes on through its wall). Returns the corner that moves and that face.
fn one_stays(g: &GBrep, ef: &[Vec<(usize, bool)>], patch: &[usize], pair: [&Run; 2], r: &Run, q: P3, sz: &Size) -> Option<(usize, usize)> {
    if r.edges.len() != 1 || crate::budget::env_on!("BZK_NO_ONE_STAYS") {
        return None;
    }
    let stuck = |v: usize| {
        g.edges.iter().enumerate().any(|(e, ed)| {
            (ed.v0 == v || ed.v1 == v) && !ef[e].is_empty() && ef[e].iter().all(|u| !patch.contains(&u.0))
                && ef[e].iter().any(|u| sdist(&g.faces[u.0].surf, q).is_none_or(|d| d.abs() > 1e-6 * sz.scale))
        })
    };
    let (v, over) = match (stuck(r.from), stuck(r.to)) {
        (true, false) => (r.from, r.to),
        (false, true) => (r.to, r.from),
        _ => return None,
    };
    let on = (0..2).find(|&k| [pair[k].from, pair[k].to].contains(&v))?;
    Some((over, on))
}

/// Drops the patch, solves the edges at the new corners and checks the result.
/// The faces with their boundaries, to look at (BZK_DEBUG_EDIT).
fn show(g: &GBrep) {
    if std::env::var_os("BZK_DEBUG_EDIT_FACES").is_some() {
        for (fi, f) in g.faces.iter().enumerate() {
            eprintln!("after: face {fi} rev {} {:?}", f.rev, f.surf);
            for w in &f.wires {
                for &(e, fw) in w {
                    let ed = &g.edges[e];
                    eprintln!("   e{e} {fw} v{}-{} t {}..{} {:?} {:?}", ed.v0, ed.v1, ed.t0, ed.t1, ed.curve, ed.pcs.iter().find(|x| x.0 == fi).map(|x| (x.1.at(ed.t0), x.1.at(ed.t1), x.2.as_ref().map(|p| p.at(ed.t0)))));
                }
                eprintln!("   --");
            }
        }
    }
}

fn finish(g: &GBrep, h: GBrep, patch: &[usize], set: &[(usize, P3)], fresh: &[usize], sz: &Size) -> R<(GBrep, Vec<usize>)> {
    let mut h = h;
    // An edge from a new corner to one that is already there: the two are one, without the edge.
    for &(v, q) in set {
        let to = |e: &GEdge| if e.v0 == v { e.v1 } else { e.v0 };
        let short: Vec<usize> = (0..h.edges.len())
            .filter(|&e| {
                let ed = &h.edges[e];
                !fresh.contains(&e) && ed.curve.is_some() && (ed.v0 == v) != (ed.v1 == v) && !set.iter().any(|x| x.0 == to(ed)) && dist(h.verts[to(ed)].p, q) <= sz.tol
                    && ed.curve.as_ref().and_then(|c| c.period()).is_none_or(|p| ed.t1 - ed.t0 < 0.5 * p)
                    && h.faces.iter().enumerate().any(|(f, x)| !patch.contains(&f) && x.wires.iter().flatten().any(|u| u.0 == e))
            })
            .collect();
        for e in short {
            let w = to(&h.edges[e]);
            for x in h.faces.iter_mut().flat_map(|f| &mut f.wires) {
                x.retain(|u| u.0 != e);
            }
            corners_to(&mut h, &[w], v);
        }
    }
    // Numbers after the unused corners and edges are gone: the new ones are the last.
    let (nv, ne) = (h.verts.len(), h.edges.len());
    let (h, was) = without(h, patch);
    let set: Vec<(usize, P3)> = set.iter().map(|&(v, q)| (v + h.verts.len() - nv, q)).collect();
    let fresh: Vec<usize> = fresh.iter().map(|&e| e + h.edges.len() - ne).collect();
    if set.iter().any(|&(v, q)| h.verts.get(v).is_none_or(|x| x.p != q)) {
        return no("a corner of the gap is not used");
    }
    let surfs: Vec<Surface> = h.faces.iter().map(|f| f.surf.clone()).collect();
    let shift = vec![0.0; surfs.len()];
    let r = refit(h, &surfs, &[], &shift, &vec![None; shift.len()], &[], &set, &fresh, sz)?;
    show(&r.0);
    Ok((sound(g, r, &was, 0.0, sz)?, was))
}
