//! Boundaries of a face that come to touch: a round at the mouth of a pocket that reaches just as far as
//! the edge of the part, a bore moved until it touches the top. The solid is sound, but its face's
//! boundaries have to share the point, or they count as crossing. Where they touch along a stretch
//! there is no such solid.

use crate::gbrep::*;
use crate::geom::*;
use crate::fxhash::FxSet;

type R<T> = Result<T, String>;

/// Nearer than this two boundaries touch.
const NEAR: f64 = 5e-7;
/// An edge shorter than this is a corner to all around it.
const TINY: f64 = 4.0 * NEAR;

/// The solid `r`, made of `g`, with such points shared. Only new edges are looked at: what touches in
/// the solid that was given does so afterwards.
pub(crate) fn welded(g: &GBrep, r: GBrep) -> R<GBrep> {
    if crate::budget::env_on!("BZK_NO_WELD") {
        return Ok(r);
    }
    let key = |g: &GBrep, e: &GEdge| {
        let m = e.curve.as_ref().map_or([0.0; 3], |c| c.at(0.5 * (e.t0 + e.t1)));
        let n = |p: P3| p.map(|x| (x * 1e6).round() as i64);
        let (a, b) = (n(g.verts[e.v0].p), n(g.verts[e.v1].p));
        (a.min(b), a.max(b), n(m))
    };
    let old: FxSet<_> = g.edges.iter().map(|e| key(g, e)).collect();
    let mut new: Vec<bool> = r.edges.iter().map(|e| e.curve.is_some() && !old.contains(&key(&r, e))).collect();
    if !new.iter().any(|&n| n) {
        return Ok(r);
    }
    let mut out = r;
    // (Only faces with a new edge are looked at.)
    let fresh = |f: &GFace| f.wires.iter().flatten().any(|u| new[u.0]);
    let mut boxes = vec![None; out.edges.len()];
    for u in out.faces.iter().filter(|f| fresh(f)).flat_map(|f| f.wires.iter().flatten()) {
        boxes[u.0].get_or_insert_with(|| around(&out.edges[u.0]));
    }
    let boxes: Vec<(P3, P3)> = boxes.into_iter().map(|b| b.unwrap_or(([0.0; 3], [0.0; 3]))).collect();
    // Edges of no length to speak of join what lies at their ends.
    let tiny: Vec<[usize; 2]> = out.edges.iter().filter(|e| e.v0 != e.v1 && e.curve.is_some() && dist(out.verts[e.v0].p, out.verts[e.v1].p) < TINY && dist(e.curve.as_ref().unwrap().at(0.5 * (e.t0 + e.t1)), out.verts[e.v0].p) < TINY).map(|e| [e.v0, e.v1]).collect();
    let mut found = Vec::new();
    for f in out.faces.iter().filter(|f| fresh(f)) {
        let us: Vec<usize> = f.wires.iter().flatten().map(|u| u.0).filter(|&e| out.edges[e].curve.is_some()).collect();
        for (i, &a) in us.iter().enumerate() {
            for &b in &us[..i] {
                if a == b || !(new[a] || new[b]) || apart(&boxes[a], &boxes[b]) {
                    continue;
                }
                for t in touch(&out, a, b, &tiny)? {
                    found.push((a, t[0], b, t[1]));
                }
            }
        }
    }
    if found.is_empty() && round_and_touched(&out).is_empty() && falls_apart(&out, &new).is_empty() {
        return Ok(out);
    }
    if crate::budget::debug_on() || std::env::var_os("BZK_DEBUG_EDIT").is_some() || std::env::var_os("BZK_DEBUG_BLEND").is_some() {
        for x in &found {
            eprintln!("boundaries touch at {:?}", out.edges[x.0].curve.as_ref().unwrap().at(x.1));
        }
    }
    along_a_line(&out, &found)?;
    for (a, ta, b, tb) in found {
        let (v, u) = (corner(&mut out, &mut new, a, ta), corner(&mut out, &mut new, b, tb));
        join(&mut out, v, u);
    }
    halve(&mut out, &mut new);
    let again = falls_apart(&out, &new);
    for f in again {
        parted(&mut out, f)?;
    }
    crate::gfillet::compact(&mut out);
    Ok(out)
}

/// The edges that close in one vertex, in which another edge of one of their faces ends too: there the edge
/// would touch that one with both its ends.
fn round_and_touched(g: &GBrep) -> Vec<usize> {
    let mut at = vec![0usize; g.verts.len()];
    for e in &g.edges {
        at[e.v0] += 1;
        at[e.v1] += 1;
    }
    let mut out = Vec::new();
    for f in &g.faces {
        for (w, wire) in f.wires.iter().enumerate() {
            let &[(e, _)] = wire.as_slice() else { continue };
            let ed = &g.edges[e];
            if ed.v0 != ed.v1 || ed.curve.is_none() || at[ed.v0] == 2 {
                continue;
            }
            if f.wires.iter().enumerate().any(|(x, o)| x != w && o.iter().any(|u| [g.edges[u.0].v0, g.edges[u.0].v1].contains(&ed.v0))) {
                out.push(e);
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Such edges in two halves.
fn halve(g: &mut GBrep, new: &mut Vec<bool>) {
    for e in round_and_touched(g) {
        let t = 0.5 * (g.edges[e].t0 + g.edges[e].t1);
        corner(g, new, e, t);
    }
}

/// The faces whose boundary comes through one vertex twice, or two of whose boundaries meet in more than
/// one: they are several.
fn falls_apart(g: &GBrep, new: &[bool]) -> Vec<usize> {
    let mut out = Vec::new();
    for (k, f) in g.faces.iter().enumerate() {
        if !f.wires.iter().flatten().any(|u| new[u.0]) {
            continue;
        }
        let from = |u: &(usize, bool)| if u.1 { g.edges[u.0].v0 } else { g.edges[u.0].v1 };
        // (A seam's ends and a pole come up twice by right.)
        let mut seam: Vec<usize> = Vec::new();
        for w in &f.wires {
            for u in w {
                if g.edges[u.0].curve.is_none() || w.iter().filter(|x| x.0 == u.0).count() > 1 {
                    seam.extend([g.edges[u.0].v0, g.edges[u.0].v1]);
                }
            }
        }
        let vs: Vec<Vec<usize>> = f.wires.iter().map(|w| w.iter().map(from).filter(|v| !seam.contains(v)).collect()).collect();
        let twice = vs.iter().any(|v| (0..v.len()).any(|i| v[..i].contains(&v[i])));
        let both = (0..vs.len()).any(|i| (0..i).any(|j| vs[i].iter().filter(|v| vs[j].contains(v)).count() > 1));
        if twice || both {
            out.push(k);
        }
    }
    out
}

/// The face f as the pieces its boundary leaves where it touches itself.
fn parted(g: &mut GBrep, f: usize) -> R<()> {
    let face = g.faces[f].clone();
    let plane = if let Surface::Plane(ax) = &face.surf { Some(*ax) } else { None };
    let (lo, hi) = crate::gprim::bbox(g);
    let scale = len(sub(hi, lo));
    let mut uses = Vec::new();
    for &(e, fw) in face.wires.iter().flatten() {
        let ed = &g.edges[e];
        let (pc, pc2) = match (&ed.curve, plane) {
            (Some(c), Some(ax)) => (pcurve(c, ed.t0, ed.t1, &Surface::Plane(ax), 1e-9 * scale, None).0, None),
            _ => {
                let x = ed.pcs.iter().find(|x| x.0 == f).ok_or("no parameter curve")?;
                (x.1.clone(), x.2.clone())
            }
        };
        let (v0, v1, a, b) = if fw { (ed.v0, ed.v1, ed.t0, ed.t1) } else { (ed.v1, ed.v0, ed.t1, ed.t0) };
        let own = if fw { &pc } else { pc2.as_ref().unwrap_or(&pc) };
        let (uv0, uv1) = (own.at(a), own.at(b));
        uses.push(crate::gbool::Use { e, fw, pc, pc2, v0, v1, uv0, uv1 });
    }
    for e in &mut g.edges {
        e.pcs.retain(|x| x.0 != f);
    }
    let n = g.faces.len();
    let made = crate::gbool::faces_from_uses(g, &face.surf, face.rev, face.tol, &uses, scale)?;
    if made.is_empty() || made[0] != n {
        return Err("a face touches itself".into());
    }
    // The last piece in the old one's place.
    let mut last = g.faces.pop().unwrap();
    last.tag = face.tag;
    let l = g.faces.len();
    g.faces[f] = last;
    for x in g.edges.iter_mut().flat_map(|e| &mut e.pcs).filter(|x| x.0 == l) {
        x.0 = f;
    }
    for k in n..l {
        g.faces[k].tag = face.tag;
        if let Some(s) = g.shells.iter_mut().find(|s| s.contains(&f)) {
            s.push(k);
        }
    }
    Ok(())
}

/// Refuses where the two faces beside the edges touch from one such point to another: a bore moved up to
/// a wall leaves nothing between them.
fn along_a_line(g: &GBrep, found: &[(usize, f64, usize, f64)]) -> R<()> {
    if found.len() < 2 {
        return Ok(());
    }
    let ef = crate::gshell::edge_faces(g);
    let at = |x: &(usize, f64, usize, f64)| g.edges[x.0].curve.as_ref().unwrap().at(x.1);
    for (i, x) in found.iter().enumerate() {
        for y in &found[..i] {
            let m = mul(add(at(x), at(y)), 0.5);
            if dist(at(x), at(y)) < 1e2 * NEAR {
                continue;
            }
            let on = |e: usize, o: usize| ef[e].iter().map(|u| u.0).find(|&f| ef[o].iter().any(|u| u.0 == f) && crate::gshell::sdist(&g.faces[f].surf, m).is_some_and(|d| d.abs() < NEAR));
            let (p, q) = (on(x.0, y.0).zip(on(x.2, y.2)), on(x.0, y.2).zip(on(x.2, y.0)));
            if p.or(q).is_some_and(|(a, b)| a != b) {
                return Err("two boundaries of a face touch all along: nothing is left between two faces".into());
            }
        }
    }
    Ok(())
}

/// The box round an edge, by points and what the curve strays between them.
fn around(e: &GEdge) -> (P3, P3) {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    let Some(c) = &e.curve else { return (lo, hi) };
    let ps: Vec<P3> = (0..=16).map(|k| c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 16.0)).collect();
    // (A line strays nowhere; twice the bend seen over two steps is ample for the others.)
    let bend = ps.windows(3).map(|p| dist(p[1], mul(add(p[0], p[2]), 0.5))).fold(0.0, f64::max);
    for p in ps {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k] - 2.0 * bend - NEAR);
            hi[k] = hi[k].max(p[k] + 2.0 * bend + NEAR);
        }
    }
    (lo, hi)
}

fn apart(a: &(P3, P3), b: &(P3, P3)) -> bool { (0..3).any(|k| a.0[k] > b.1[k] || b.0[k] > a.1[k]) }

/// Where two edges of one face touch: the parameters on both. Not where they share a vertex already.
fn touch(g: &GBrep, a: usize, b: usize, tiny: &[[usize; 2]]) -> R<Vec<[f64; 2]>> {
    let (ea, eb) = (&g.edges[a], &g.edges[b]);
    let (ca, cb) = (ea.curve.as_ref().unwrap(), eb.curve.as_ref().unwrap());
    let to = |t: f64| crate::gbool::near_curve(cb, eb.t0, eb.t1, ca.at(t));
    const N: usize = 32;
    let at = |x: f64| ea.t0 + (ea.t1 - ea.t0) * x / N as f64;
    let ends = |e: &GEdge| [e.v0, e.v1];
    if tiny.iter().any(|t| *t == ends(ea) || *t == ends(eb)) {
        return Ok(Vec::new());
    }
    let ps: Vec<P3> = (0..=N).map(|k| ca.at(at(k as f64))).collect();
    let l = dist(ps[0], ps[1]).max(1e-300) * N as f64;
    // From one place to the next the distance changes by no more than the way between them: far from
    // the other edge most places need no look, and count as far.
    let way = 1.3 * ps.windows(2).map(|p| dist(p[0], p[1])).fold(0.0, f64::max);
    let mut ds = vec![f64::INFINITY; N + 1];
    let mut k = 0;
    while k <= N {
        ds[k] = crate::gbool::near_curve(cb, eb.t0, eb.t1, ps[k]).0;
        k += 1 + ((ds[k] - 2.0 * l / N as f64 - NEAR) / way.max(1e-300) - 1.0).clamp(0.0, N as f64) as usize;
    }
    let one = |v: usize, u: usize| v == u || tiny.iter().any(|t| *t == [v, u] || *t == [u, v]);
    let shared: Vec<P3> = ends(ea).into_iter().filter(|&v| ends(eb).iter().any(|&u| one(v, u))).map(|v| g.verts[v].p).collect();
    let by = (1e-2 * l).max(TINY);
    let mut found: Vec<[f64; 2]> = Vec::new();
    'place: for k in 0..=N {
        if k > 0 && ds[k - 1] < ds[k] || k < N && ds[k + 1] < ds[k] || ds[k] > 2.0 * l / N as f64 + NEAR {
            continue;
        }
        // At a common corner the two mostly part at once.
        if (k == 0 || k == N) && shared.iter().any(|&v| dist(v, ps[k]) < TINY) {
            let on = if k == 0 { 1.0 } else { -1.0 };
            let mut x = 0.0066 * N as f64;
            let mut parts = true;
            while parts && x < 1.5 {
                let t = at(k as f64 + on * x);
                parts = to(t).0 > 0.3 * dist(ca.at(t), ps[k]);
                x *= 1.4;
            }
            if parts {
                continue;
            }
        }
        // The least distance next to it, by thirds.
        let (mut lo, mut hi) = ((k as f64 - 1.0).max(0.0), (k as f64 + 1.0).min(N as f64));
        for _ in 0..80 {
            let (p, q) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            let (dp, dq) = (to(at(p)).0, to(at(q)).0);
            // (Too far for anything in between to touch.)
            if dp.min(dq) - (hi - lo) * way > NEAR {
                continue 'place;
            }
            if dp <= dq { hi = q } else { lo = p }
        }
        let mut t = at(0.5 * (lo + hi));
        // An end that touches as well as the place next to it is the place: how far along the two are
        // nearest is known badly.
        for e in [ea.t0, ea.t1] {
            if to(e).0 < NEAR && dist(ca.at(e), ca.at(t)) < 1e-2 * l {
                t = e;
            }
        }
        let (mut d, mut u) = to(t);
        for e in [eb.t0, eb.t1] {
            let (x, s) = crate::gbool::near_curve(ca, ea.t0, ea.t1, cb.at(e));
            if x < NEAR && dist(cb.at(e), cb.at(u)) < 1e-2 * l {
                (d, u) = (x, e);
                if t != ea.t0 && t != ea.t1 {
                    t = s;
                }
            }
        }
        let p = ca.at(t);
        if d < NEAR && shared.iter().all(|&v| dist(v, p) > by) && found.iter().all(|x| dist(ca.at(x[0]), p) > 1e-2 * l) {
            let inside = |e: &GEdge, x: f64| (x - e.t0).min(e.t1 - x) > 1e-6 * (e.t1 - e.t0);
            if inside(ea, t) && inside(eb, u) && len(cross(unit(ca.d1(t).1), unit(cb.d1(u).1))) > 1e-2 {
                return Err("two boundaries of a face cross".into());
            }
            found.push([t, u]);
        }
    }
    // Along a stretch: they are still together a good way off on one side.
    if (1..=N).any(|k| ds[k - 1] < NEAR && ds[k] < NEAR && shared.iter().all(|&v| dist(v, ca.at(at(k as f64 - 0.5))) > (0.1 * l).max(TINY))) {
        return Err("two boundaries of a face touch all along".into());
    }
    Ok(found)
}

/// The vertex of edge e at parameter t: one of its ends, or a new one that divides it.
fn corner(g: &mut GBrep, new: &mut Vec<bool>, e: usize, t: f64) -> usize {
    // (It may have been divided already: the piece that holds t.)
    let p = g.edges[e].curve.as_ref().unwrap().at(t);
    let e = if t >= g.edges[e].t0.min(g.edges[e].t1) - 1e-12 && t <= g.edges[e].t1.max(g.edges[e].t0) + 1e-12 {
        e
    } else {
        (0..g.edges.len()).filter(|&k| new[k]).filter_map(|k| g.edges[k].curve.as_ref().map(|c| (crate::gbool::near_curve(c, g.edges[k].t0, g.edges[k].t1, p).0, k))).min_by(|a, b| a.0.total_cmp(&b.0)).map_or(e, |x| x.1)
    };
    let ed = &g.edges[e];
    for v in [ed.v0, ed.v1] {
        if dist(g.verts[v].p, p) <= 2.0 * NEAR {
            return v;
        }
    }
    let v = g.verts.len();
    let mut second = ed.clone();
    g.verts.push(GVert { p, tol: ed.tol });
    (second.t0, second.v0) = (t, v);
    let first = &mut g.edges[e];
    (first.t1, first.v1) = (t, v);
    g.edges.push(second);
    new[e] = true;
    new.push(true);
    let k = g.edges.len() - 1;
    for w in g.faces.iter_mut().flat_map(|f| f.wires.iter_mut()) {
        if w.iter().any(|u| u.0 == e) {
            *w = w.iter().flat_map(|&(x, fw)| if x != e { vec![(x, fw)] } else if fw { vec![(e, true), (k, true)] } else { vec![(k, false), (e, false)] }).collect();
        }
    }
    v
}

/// Two vertices as one.
fn join(g: &mut GBrep, v: usize, u: usize) {
    if v == u {
        return;
    }
    let d = dist(g.verts[v].p, g.verts[u].p);
    g.verts[v].tol = g.verts[v].tol.max(g.verts[u].tol) + d;
    for e in &mut g.edges {
        for x in [&mut e.v0, &mut e.v1] {
            if *x == u {
                *x = v;
            }
        }
    }
}
