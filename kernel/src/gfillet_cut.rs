//! Blends that run over what lies beside their edge.
//!
//! The blends of `gfillet.rs` trim the two faces at an edge and need them clear of anything else as
//! far as the blend reaches. Drilled plates seldom are: a rounded border comes into a row of holes, a
//! countersink over the border. Two ways round, both exact:
//!
//! - **Fill and cut again.** A recess in the way is filled (its walls go, its rims go from the faces
//!   they lie in, turned round they are the plug), the edge blended, and the plug cut out again.
//! - **Cut with the blend's own body.** What the blend of a circular rim takes away is a ring, turned
//!   about the circle's axis. It is cut from the solid like any tool; where the rim's faces end before
//!   the ring does, there is nothing to take.
//!
//! In both the boolean meets faces on faces and surfaces tangent along an edge throughout, the
//! ordinary case of `gbool/overlay.rs`.

use crate::gbool::BoolOp;
use crate::gbrep::{GBrep, GFace};
use crate::geom::*;

type R<T> = Result<T, String>;

thread_local! {
    /// The edge (its middle) that the last blend found in its way.
    static IN_WAY: std::cell::Cell<Option<P3>> = const { std::cell::Cell::new(None) };
}

pub(crate) fn in_way(p: Option<P3>) {
    IN_WAY.with(|x| x.set(p));
}

fn on() -> bool {
    !crate::budget::env_on!("BZK_NO_BLEND_CUT")
}

/// The edges of g (all convex, or all concave: `inner`) blended although something is in the way,
/// or None. `blend` is the direct way.
pub(crate) fn over(g: &GBrep, edges: &[usize], size: f64, fillet: bool, inner: bool, blend: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> Option<GBrep> {
    if !on() {
        return None;
    }
    let way = IN_WAY.with(|x| x.take()).filter(|_| !inner);
    let r = way.ok_or_else(|| "nothing in the way".to_string()).and_then(|p| filled(g, edges, p, blend)).or_else(|e| {
        note(|| format!("filling: {e}"));
        // More than two at a corner need a patch there.
        let ends = |v: usize| edges.iter().filter(|&&e| g.edges[e].v0 == v || g.edges[e].v1 == v).count();
        if edges.iter().any(|&e| ends(g.edges[e].v0) > 2 || ends(g.edges[e].v1) > 2) {
            return Err("a corner of three blends".into());
        }
        let bodies = edges.iter().map(|&e| Body::new(g, e, size, fillet)).collect::<R<Vec<_>>>();
        // All of them so, or those of which each stands alone and does not go the direct way.
        if let Ok(b) = bodies {
            return b.iter().try_fold(g.clone(), |h, b| b.apply(&h, inner));
        }
        let mut h = g.clone();
        for m in edges.iter().filter_map(|&e| crate::gfillet::mark(g, e)) {
            let e = crate::gfillet::find_mark(&h, m).ok_or("an edge is gone after the others")?;
            h = match blend(&h, &[e]) {
                Ok(x) => x,
                Err(_) => Body::new(&h, e, size, fillet)?.apply(&h, inner)?,
            };
        }
        Ok(h)
    });
    r.map_err(|e| note(|| format!("cutting: {e}"))).ok()
}

fn note(s: impl Fn() -> String) {
    if std::env::var_os("BZK_DEBUG_BLEND").is_some() {
        eprintln!("blend over: {}", s());
    }
}

/// With the recesses in the way filled, blended, and cut out again.
fn filled(g: &GBrep, edges: &[usize], first: P3, blend: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> R<GBrep> {
    let marks: Vec<_> = edges.iter().filter_map(|&e| crate::gfillet::mark(g, e)).collect();
    let (mut h, mut plugs, mut at) = (g.clone(), Vec::new(), first);
    let mut r = loop {
        if plugs.len() == 32 {
            return Err("too much in the way".into());
        }
        let (rest, plug) = fill(&h, at)?;
        plugs.push(plug);
        h = rest;
        let es = marks.iter().map(|m| crate::gfillet::find_mark(&h, *m).ok_or_else(|| "the edge itself is in the way".to_string())).collect::<R<Vec<_>>>()?;
        in_way(None);
        match blend(&h, &es) {
            Ok(x) => break x,
            Err(e) => at = IN_WAY.with(|x| x.take()).ok_or(e)?,
        }
    };
    note(|| format!("{} recesses filled", plugs.len()));
    for p in &plugs {
        r = crate::gbool::boolean(&r, p, BoolOp::Cut)?;
    }
    Ok(r)
}

/// The solid without the recess whose edge runs through p, and the recess as a solid.
fn fill(g: &GBrep, p: P3) -> R<(GBrep, GBrep)> {
    let e = (0..g.edges.len())
        .filter_map(|e| g.edges[e].curve.as_ref().map(|c| (crate::gbool::near_curve(c, g.edges[e].t0, g.edges[e].t1, p).0, e)))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .ok_or("no edge")?
        .1;
    let mut at: Vec<Vec<usize>> = vec![Vec::new(); g.edges.len()];
    for (f, fc) in g.faces.iter().enumerate() {
        fc.wires.iter().flatten().for_each(|u| at[u.0].push(f));
    }
    // The wire of a face that the edge is in, not its outer one.
    let start = at[e].iter().find_map(|&f| {
        let w = g.faces[f].wires.iter().position(|w| w.iter().any(|u| u.0 == e))?;
        (inner(g, f, w) == Some(true)).then_some((f, w))
    });
    let start = start.ok_or("not a hole's rim")?;
    // From the rim over the walls; a further inner wire of a face is another mouth.
    let mut mouths = vec![start];
    let mut walls: Vec<usize> = Vec::new();
    let mut todo: Vec<(usize, usize)> = g.faces[start.0].wires[start.1].iter().map(|u| (u.0, start.0)).collect();
    while let Some((e, from)) = todo.pop() {
        for &f in at[e].iter().filter(|&&f| f != from) {
            if walls.contains(&f) || mouths.iter().any(|&(m, w)| m == f && g.faces[f].wires[w].iter().any(|u| u.0 == e)) {
                continue;
            }
            let w = g.faces[f].wires.iter().position(|w| w.iter().any(|u| u.0 == e)).unwrap();
            if g.faces[f].wires.len() > 1 && inner(g, f, w).ok_or("a rim that cannot be told")? {
                mouths.push((f, w));
                todo.extend(g.faces[f].wires[w].iter().map(|u| (u.0, f)));
            } else {
                walls.push(f);
                if walls.len() > 200 {
                    return Err("not a small recess".into());
                }
                todo.extend(g.faces[f].wires.iter().flatten().map(|u| (u.0, f)));
            }
        }
    }
    if mouths.iter().any(|m| walls.contains(&m.0)) {
        return Err("a recess round a face".into());
    }
    let mut rest = g.clone();
    let mut plug = GBrep { verts: g.verts.clone(), edges: g.edges.clone(), ..Default::default() };
    for &f in &walls {
        let mut w = g.faces[f].clone();
        w.rev = !w.rev;
        plug.faces.push(w);
    }
    for (k, &(f, w)) in mouths.iter().enumerate() {
        let fc = &g.faces[f];
        // Its boundary the other way round is that of a face like it.
        let lid: Vec<(usize, bool)> = fc.wires[w].iter().rev().map(|u| (u.0, !u.1)).collect();
        plug.faces.push(GFace { surf: fc.surf.clone(), rev: fc.rev, wires: vec![lid], tol: fc.tol, tag: 0 });
        plug.edges.iter_mut().for_each(|ed| {
            if let Some(i) = ed.pcs.iter().position(|x| x.0 == f) {
                let mut pc = ed.pcs[i].clone();
                pc.0 = usize::MAX - k;
                ed.pcs.push(pc);
            }
        });
    }
    // Parameter curves belong to face numbers.
    let new = |f: usize| if f > usize::MAX - mouths.len() { Some(walls.len() + (usize::MAX - f)) } else { walls.iter().position(|&w| w == f) };
    for ed in &mut plug.edges {
        ed.pcs = ed.pcs.drain(..).filter_map(|mut x| new(x.0).map(|f| { x.0 = f; x })).collect();
    }
    crate::gfillet::compact(&mut plug);
    let size = { let (lo, hi) = crate::gprim::bbox(g); dist(lo, hi) };
    crate::gbool::assemble(&mut plug, 1e-3 * size)?;
    if plug.solids.len() != 1 || !(crate::gmass::volume(&plug).unwrap_or(0.0) > 0.0) {
        return Err("something stands in the way".into());
    }
    for &(f, w) in &mouths {
        rest.faces[f].wires[w].clear();
    }
    rest.faces.iter_mut().for_each(|f| f.wires.retain(|w| !w.is_empty()));
    let left: Vec<usize> = (0..g.faces.len()).filter(|f| !walls.contains(f)).collect();
    rest.faces = left.iter().map(|&f| rest.faces[f].clone()).collect();
    for ed in &mut rest.edges {
        ed.pcs = ed.pcs.drain(..).filter_map(|mut x| left.binary_search(&x.0).ok().map(|f| { x.0 = f; x })).collect();
    }
    crate::gfillet::compact(&mut rest);
    crate::gbool::assemble(&mut rest, 1e-3 * size)?;
    Ok((rest, plug))
}

/// Whether wire w of face f bounds a hole in it. None where that is not plain.
fn inner(g: &GBrep, f: usize, w: usize) -> Option<bool> {
    let fc = &g.faces[f];
    if fc.wires.len() < 2 {
        return Some(false);
    }
    let Surface::Plane(ax) = &fc.surf else {
        // On a round wall: a wire that does not go round it and runs the other way.
        return round_inner(g, f, w);
    };
    let ps: Vec<P2> = points(g, &fc.wires[w]).into_iter().map(|p| crate::gbool::local2(ax, p)).collect();
    Some(area(&ps) < 0.0)
}

fn round_inner(g: &GBrep, f: usize, w: usize) -> Option<bool> {
    let fc = &g.faces[f];
    let mut uv = Vec::new();
    for &(e, fw) in &fc.wires[w] {
        let ed = &g.edges[e];
        let pc = ed.pcs.iter().find(|x| x.0 == f)?;
        let pc = if fw { &pc.1 } else { pc.2.as_ref().unwrap_or(&pc.1) };
        for k in 0..32 {
            let x = k as f64 / 32.0;
            let x = if fw { x } else { 1.0 - x };
            uv.push(pc.at(ed.t0 + (ed.t1 - ed.t0) * x));
        }
    }
    let gap = |a: P2, b: P2| (a[0] - b[0]).abs().max((a[1] - b[1]).abs());
    let far = uv.windows(2).map(|x| gap(x[0], x[1])).fold(0.0, f64::max);
    if gap(uv[0], *uv.last()?) > 1.5 * far + 1e-9 {
        return Some(false);
    }
    Some(area(&uv) < 0.0)
}

fn area(p: &[P2]) -> f64 {
    (0..p.len()).map(|i| (p[i], p[(i + 1) % p.len()])).map(|(a, b)| 0.5 * (a[0] * b[1] - a[1] * b[0])).sum()
}

fn points(g: &GBrep, w: &[(usize, bool)]) -> Vec<P3> {
    let mut out = Vec::new();
    for &(e, fw) in w {
        let ed = &g.edges[e];
        let Some(c) = &ed.curve else { continue };
        let n = if matches!(c, Curve::Line { .. }) { 1 } else { 32 };
        out.extend((0..n).map(|k| {
            let x = k as f64 / n as f64;
            c.at(ed.t0 + (ed.t1 - ed.t0) * if fw { x } else { 1.0 - x })
        }));
    }
    out
}

/// The marks of a body's two ends among its faces.
const CAPS: [u32; 2] = [u32::MAX, u32::MAX - 1];

/// What the blend of one edge takes away (or, at a concave edge, puts on).
enum Body {
    /// Of a full circle.
    Ring(GBrep),
    /// Of a straight edge: the section, the edge's direction and length.
    Bar { profile: crate::gcreate::Profile, along: P3, length: f64, reach: f64 },
}

impl Body {
    fn new(g: &GBrep, e: usize, size: f64, fillet: bool) -> R<Body> {
        use crate::gcreate::{Profile, Seg2};
        let ed = &g.edges[e];
        let curve = ed.curve.as_ref().ok_or("a pole")?;
        // The section's plane: through a point p of the edge, across it.
        let (p, t) = curve.d1(ed.t0);
        let t = unit(t);
        let ring = match curve {
            Curve::Circle { ax, r } if (ed.t1 - ed.t0).abs() > std::f64::consts::TAU - 1e-9 => Some((ax, *r)),
            Curve::Line { .. } => None,
            _ => return Err("neither a line nor a full circle".into()),
        };
        let fs: Vec<usize> = (0..g.faces.len()).filter(|&f| g.faces[f].wires.iter().flatten().any(|u| u.0 == e)).collect();
        let &[a, b] = fs.as_slice() else { return Err("not between two faces".into()) };
        let straight = |f: usize| match (&g.faces[f].surf, ring) {
            (Surface::Plane(b), Some((ax, _))) => len(cross(b.z, ax.z)) < 1e-9,
            (Surface::Cyl(b, _) | Surface::Cone(b, ..), Some((ax, _))) => {
                let d = sub(b.o, ax.o);
                len(cross(b.z, ax.z)) < 1e-9 && len(sub(d, mul(ax.z, dot(d, ax.z)))) < 1e-7
            }
            (Surface::Plane(_), None) => true,
            _ => false,
        };
        if !straight(a) || !straight(b) {
            return Err("a face whose outline is not straight".into());
        }
        let ns = [a, b].map(|f| crate::gfillet_chain::out_n(g, f, p));
        let [Some(na), Some(nb)] = ns else { return Err("no normal".into()) };
        // From the edge into each face: away from the side the other one faces, or, where the
        // edge is concave, towards it.
        let inner = crate::gfillet::inner_edge(g, e).ok_or("an edge of no kind")?;
        let into = |n: P3, other: P3| {
            let d = unit(cross(t, n));
            if (dot(d, other) < 0.0) != inner { d } else { mul(d, -1.0) }
        };
        let (da, db) = (into(na, nb), into(nb, na));
        let c = dot(da, db);
        if c.abs() > 1.0 - 1e-6 {
            return Err("a smooth edge".into());
        }
        let half = 0.5 * c.acos();
        let l = if fillet { size / half.tan() } else { size };
        let (qa, qb) = (madd(p, da, l), madd(p, db, l));
        let ends = [ed.v0, ed.v1].map(|v| g.verts[v].p);
        if let Some((ax, r)) = ring {
            let out = unit(sub(p, ax.o));
            if [qa, qb].iter().any(|q| dot(sub(*q, ax.o), out) <= 1e-6 * r) {
                return Err("the ring reaches its axis".into());
            }
        } else {
            // An edge that goes on smoothly takes its blend along.
            for (v, d) in [(ed.v0, mul(t, -1.0)), (ed.v1, t)] {
                for (o, od) in g.edges.iter().enumerate().filter(|(o, od)| *o != e && (od.v0 == v || od.v1 == v)) {
                    let Some(c) = &od.curve else { continue };
                    let x = if od.v0 == v { unit(c.d1(od.t0).1) } else { mul(unit(c.d1(od.t1).1), -1.0) };
                    if dot(x, d) > 0.996 {
                        return Err(format!("edge {o} goes on from the edge"));
                    }
                }
            }
        }
        // What stands on the faces as far as the body reaches would lose its footing.
        let far = 1.001 * l.max(size);
        for &f in &[a, b] {
            for &(o, _) in g.faces[f].wires.iter().flatten().filter(|u| u.0 != e) {
                let od = &g.edges[o];
                let Some(c) = &od.curve else { continue };
                let near = (0..=64).any(|k| {
                    let q = c.at(od.t0 + (od.t1 - od.t0) * k as f64 / 64.0);
                    let off = match ring {
                        Some((ax, r)) => {
                            let d = sub(q, ax.o);
                            let h = dot(d, ax.z);
                            h.hypot(len(sub(d, mul(ax.z, h))) - r)
                        }
                        None => {
                            let x = dot(sub(q, ends[0]), t).clamp(0.0, dist(ends[0], ends[1]));
                            dist(q, madd(ends[0], t, x))
                        }
                    };
                    off < far
                });
                if near && crate::gfillet::inner_edge(g, o) != Some(inner) {
                    return Err("something stands beside the edge".into());
                }
            }
        }
        // The section's frame: at a ring its axis is y.
        let (o, x, y) = match ring {
            Some((ax, _)) => (ax.o, unit(sub(p, ax.o)), ax.z),
            None => (p, da, unit(cross(t, da))),
        };
        let flat = |q: P3| [dot(sub(q, o), x), dot(sub(q, o), y)];
        let (a, b, c) = (flat(qa), flat(qb), flat(p));
        let side = if fillet {
            Seg2::Arc { a, m: flat(madd(p, unit(add(da, db)), size / half.sin() - size)), b }
        } else {
            Seg2::Line { a, b }
        };
        let profile = Profile { o, n: cross(x, y), x, loops: vec![vec![side, Seg2::Line { a: b, b: c }, Seg2::Line { a: c, b: a }]] };
        Ok(match ring {
            Some((ax, _)) => Body::Ring(crate::gcreate::revolve(&profile, ax.o, ax.z, std::f64::consts::TAU, 0.0)?),
            None => Body::Bar { profile, along: t, length: dist(ends[0], ends[1]), reach: l },
        })
    }

    /// Cut from the solid, or joined to it.
    fn apply(&self, g: &GBrep, inner: bool) -> R<GBrep> {
        let op = if inner { BoolOp::Fuse } else { BoolOp::Cut };
        let (profile, along, length, reach) = match self {
            Body::Ring(b) => return crate::gbool::boolean(g, b, op),
            Body::Bar { profile, along, length, reach } => (profile, *along, *length, *reach),
        };
        // Beyond each end until the body has left the solid (or is all within it): then nothing
        // of its end is left in the result.
        const STEPS: [f64; 5] = [0.11, 0.37, 0.83, 1.7, 3.1];
        let mut at = [0, 0];
        loop {
            let [x0, x1] = at.map(|k| STEPS[k] * reach);
            let mut p = profile.clone();
            p.o = madd(p.o, along, -x0);
            let d = length + x0 + x1;
            // The frame's normal is the edge's direction, or against it.
            let mut b = crate::gcreate::taper(&p, d * dot(p.n, along).signum(), 0.0)?;
            for f in &mut b.faces {
                if let Surface::Plane(ax) = &f.surf {
                    if len(cross(ax.z, along)) < 1e-9 {
                        let h = dot(sub(ax.o, p.o), along);
                        f.tag = CAPS[usize::from(h > 0.5 * d)];
                    }
                }
            }
            let r = crate::gbool::boolean(g, &b, op)?;
            let left = CAPS.map(|c| r.faces.iter().any(|f| f.tag == c));
            if left == [false; 2] {
                return Ok(r);
            }
            for k in 0..2 {
                at[k] += usize::from(left[k]);
                if at[k] == STEPS.len() {
                    return Err("an end within the solid".into());
                }
            }
        }
    }
}
