//! Faces taken along by a motion, their neighbours following, and walls of holes and rods made
//! wider or narrower.

use crate::combine::{op, unified};
use crate::evolve::{instead, settle, Piece, Traced};
use crate::facts::*;
use crate::store::*;
use crate::In;
use bzk::fxhash::FxSet;
use bzk::gbool::BoolOp;
use bzk::gbrep::*;
use bzk::gedit::Edit;
use bzk::geom::*;
use bzk::gprim::cylinder_brep;
use std::collections::BTreeMap;
use std::rc::Rc;

/// Moves the solids that own the given faces, all without any, and leaves the rest of the body as it is, in the same
/// order. Writes the new body, then per moved solid its place in the body and its faces, each as
/// the hash it had, the id and hash it has now and its kind of surface.
pub fn move_solids(i: &mut In, out: &mut Vec<f64>) -> R<()> {
    let g = body(i.num()?)?;
    let turned = i.count()? == 1;
    let (o, axis, angle) = if turned { (i.place()?, i.dir()?, i.num()?) } else { (i.place()?, [0.0, 0.0, 1.0], 0.0) };
    if !angle.is_finite() {
        return Err("invalid rotation".into());
    }
    let wanted: FxSet<u32> = i.list()?.into_iter().map(|h| h as u32).collect();
    let mut found = 0;
    let which: Vec<usize> = (0..g.parts.len())
        .filter(|&s| {
            let n = g.parts[s].faces.iter().filter(|f| wanted.contains(&f.tag)).count();
            found += n;
            (n > 0 || wanted.is_empty()) && !g.parts[s].solids.is_empty()
        })
        .collect();
    if found != wanted.len() {
        return Err("a face of another shape".into());
    }
    if which.is_empty() {
        return Err("no solid selected".into());
    }
    let (s, c) = angle.sin_cos();
    let turn = |v: P3| if turned { add(add(mul(v, c), mul(cross(axis, v), s)), mul(axis, dot(axis, v) * (1.0 - c))) } else { v };
    let place = |q: P3| if turned { add(o, turn(sub(q, o))) } else { add(q, o) };
    let mut parts = g.parts.clone();
    for &s in &which {
        let mut r = crate::rigid(&g.parts[s], Motion { pt: &place, dir: &turn })?;
        name_all(&mut r);
        parts[s] = Rc::new(r.into());
    }
    let new = Rc::new(Body::of(parts));
    out.extend([put(Item::Body(new.clone())), which.len() as f64]);
    let mut ids = describe_some(&new, &which).into_iter();
    for s in which {
        out.extend([s as f64, new.parts[s].faces.len() as f64]);
        for (was, f) in g.parts[s].faces.iter().zip(&new.parts[s].faces) {
            out.extend([f64::from(was.tag), ids.next().ok_or("a face without an id")?, f64::from(f.tag), surface_kind(&f.surf)]);
        }
    }
    Ok(())
}

/// Every face with something picked on it: its index, whether it is flat, whether it was picked
/// itself, its normal, points along its boundary, and points of what is picked on it. The solid's
/// first face has the number `at` in its body.
pub fn picked(g: &GBrep, at: usize, p: &Picks, out: &mut Vec<f64>) {
    let along = |e: usize| {
        let ed = &g.edges[e];
        (0..=8).map(move |k| ed.curve.as_ref().map_or(g.verts[ed.v0].p, |c| c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.0)))
    };
    for (fi, f) in g.faces.iter().enumerate() {
        let itself = p.faces.contains(&fi);
        let (mut outline, mut on) = (Vec::new(), Vec::new());
        for &(e, _) in f.wires.iter().flatten() {
            outline.extend(along(e));
            if p.edges.contains(&e) {
                on.extend(along(e));
            }
        }
        for &v in &p.verts {
            if f.wires.iter().flatten().any(|u| [g.edges[u.0].v0, g.edges[u.0].v1].contains(&v)) {
                on.push(g.verts[v].p);
            }
        }
        if !itself && on.is_empty() {
            continue;
        }
        out.extend([(at + fi) as f64, f64::from(flat(g, fi).is_some()), f64::from(itself)]);
        push3(out, flat(g, fi).unwrap_or([0.0, 0.0, 1.0]));
        for ps in [outline, on] {
            out.push(ps.len() as f64);
            ps.into_iter().for_each(|q| push3(out, q));
        }
    }
}

/// Where a face goes: moved as a whole, or ruled between two segments.
#[derive(Clone)]
enum To {
    Moved([f64; 12]),
    Ruled([P3; 4]),
}

impl To {
    fn surface(&self, s: &Surface) -> Surface {
        match self {
            To::Moved(m) => {
                let dir = |v: P3| -> P3 { std::array::from_fn(|i| m[4 * i] * v[0] + m[4 * i + 1] * v[1] + m[4 * i + 2] * v[2]) };
                s.moved(&Motion { pt: &|p| { let d = dir(p); std::array::from_fn(|i| d[i] + m[4 * i + 3]) }, dir: &dir })
            }
            To::Ruled([a, b, c, d]) => {
                // Longer and wider than the wall: its neighbours may reach past the segments.
                let past = |p: P3, q: P3| (madd(p, sub(q, p), -0.5), madd(p, sub(q, p), 1.5));
                let ((a, b), (c, d)) = (past(*a, *b), past(*c, *d));
                let ((a, mut c), (mut b, d)) = (past(a, c), past(b, d));
                // It faces the way the wall did.
                let mut n = unit(cross(sub(b, a), sub(c, a)));
                if matches!(s, Surface::Plane(old) if dot(old.z, n) < 0.0) {
                    // (a, b, c, d) to (a, c, b, d): the two directions change places.
                    (b, c, n) = (c, b, mul(n, -1.0));
                }
                if dot(sub(d, a), n).abs() < 1e-9 {
                    return Surface::Plane(Ax::new(a, n, None));
                }
                let k = Knots::from_mults(1, &[0.0, 1.0], &[2, 2]);
                let w = [a, c, b, d].map(|p| [p[0], p[1], p[2], 1.0]).to_vec();
                Surface::Nurbs(Shared::new(NurbsS::new(k.clone(), k, w, false, 1e-8)))
            }
        }
    }
}

type Moves = BTreeMap<usize, To>;

/// Runs an edit of numbered faces on each solid that has some of them. The faces' numbers are in
/// their tags, from 1.
fn on_solids(g: &GBrep, which: &[usize], run: &dyn Fn(&GBrep, &[usize]) -> R<GBrep>) -> R<GBrep> {
    let mut parts = Vec::new();
    for s in 0..g.solids.len().max(1) {
        let part = if g.solids.len() > 1 { solids(g, &[s]) } else { g.clone() };
        let here: Vec<usize> = (0..part.faces.len()).filter(|&f| which.contains(&(part.faces[f].tag as usize - 1))).collect();
        parts.push(if here.is_empty() { part } else { run(&part, &here)? });
    }
    Ok(if parts.len() == 1 { parts.pop().unwrap() } else { bzk::gprim::merge_all(&parts) })
}

fn go(g: &GBrep, m: &Moves) -> R<GBrep> {
    let which: Vec<usize> = m.keys().copied().collect();
    on_solids(g, &which, &|part, here| {
        // A face that slides in itself has nowhere to go.
        let to = here.iter().map(|&f| {
            let face = &part.faces[f];
            let to = &m[&(face.tag as usize - 1)];
            (to.surface(&face.surf), if let To::Moved(m) = to { Some(*m) } else { None })
        });
        let on = |a: &Surface, b: &Surface| matches!((a, b), (Surface::Plane(a), Surface::Plane(b)) if len(cross(a.z, b.z)) < 1e-12 && dot(sub(a.o, b.o), a.z).abs() < 1e-9);
        let (fs, to): (Vec<usize>, Vec<_>) = here.iter().copied().zip(to).filter(|(f, (s, _))| !on(&part.faces[*f].surf, s)).unzip();
        if fs.is_empty() { Ok(part.clone()) } else { bzk::gedit::edit(part, &fs, Edit::Onto(to)) }
    })
}

/// With the curved faces that run smoothly into a moved one, and into each other.
fn with_smooth(g: &GBrep, m: &Moves) -> Moves {
    let around = sides(g);
    let mut out = m.clone();
    let mut todo: Vec<usize> = m.keys().copied().collect();
    while let Some(f) = todo.pop() {
        let to = out[&f].clone();
        if matches!(to, To::Ruled(_)) {
            continue;
        }
        for &(e, _) in g.faces[f].wires.iter().flatten() {
            let p = middle(&g.edges[e], g);
            for &o in &around[e] {
                let normal = |f: usize| { let s = &g.faces[f].surf; let q = s.invert(p, None); unit(s.normal(q[0], q[1])) };
                if !out.contains_key(&o) && flat(g, o).is_none() && len(cross(normal(f), normal(o))) < 1e-6 {
                    out.insert(o, to.clone());
                    todo.push(o);
                }
            }
        }
    }
    out
}

/// The motions of a call, and the move done: with the roundings beside, without them, or with a
/// small face in the way taken off first.
pub fn move_faces(i: &mut In, out: &mut Vec<f64>) -> R<()> {
    let body = body(i.num()?)?;
    let mut m = Moves::new();
    for _ in 0..i.count()? {
        let f = i.count()?;
        if f >= body.faces() {
            return Err("no such face".into());
        }
        let to = match i.count()? {
            0 => { let mut a = [0.0; 12]; for x in &mut a { *x = i.num()? } To::Moved(a) }
            _ => To::Ruled([i.p3()?, i.p3()?, i.p3()?, i.p3()?]),
        };
        m.insert(f, to);
    }
    if m.is_empty() {
        return Err("this move changes nothing".into());
    }
    // Nearly always on one solid, and only that is looked at then.
    let near = Near::new(&body, m.keys().copied());
    let m: Moves = m.into_iter().map(|(f, to)| (f - near.at, to)).collect();
    let g = crate::general::numbered(&near.g);
    let all = with_smooth(&g, &m);
    let r = go(&g, &all).or_else(|e| if all.len() > m.len() { go(&g, &m) } else { Err(e) });
    let r = r.or_else(|e| {
        let area = |f: usize| of_face(&g, f).map_or(f64::INFINITY, |p| p.area);
        let around = sides(&g);
        let mut small: Vec<(f64, usize)> = Vec::new();
        for &f in m.keys() {
            let own = area(f);
            for o in g.faces[f].wires.iter().flatten().flat_map(|u| around[u.0].iter().copied()) {
                let a = area(o);
                if !m.contains_key(&o) && a < own && !small.iter().any(|x| x.1 == o) {
                    small.push((a, o));
                }
            }
        }
        small.sort_by(|a, b| a.0.total_cmp(&b.0));
        small.iter().take(4).find_map(|&(_, o)| go(&on_solids(&g, &[o], &|p, f| bzk::gedit::remove(p, f)).ok()?, &m).ok()).ok_or(e)
    })?;
    near.finish(out, &body, r);
    Ok(())
}

/// The solid of a body some of its faces are on, or all of the body where that is not one.
struct Near {
    g: Rc<Solid>,
    /// The number of its first face in the body.
    at: usize,
    part: Option<usize>,
}

impl Near {
    fn new(b: &Body, mut faces: impl Iterator<Item = usize>) -> Near {
        let first = faces.next().map(|f| b.part_of(f)).filter(|&s| faces.all(|f| b.part_of(f) == s));
        match first {
            Some(s) => Near { g: b.parts[s].clone(), at: b.at(s), part: Some(s) },
            None => Near { g: b.whole(), at: 0, part: None },
        }
    }
    /// Keeps the body with the result of an edit of the numbered solid in the place of what it was.
    fn finish(&self, out: &mut Vec<f64>, b: &Body, r: GBrep) {
        let new = crate::general::traced(r, self.at);
        settle(out, &[(b, true)], match self.part { Some(s) => instead(b, s, new), None => vec![new] });
    }
}

/// A round wall at another radius.
pub fn resize(i: &mut In, out: &mut Vec<f64>) -> R<()> {
    let body = body(i.num()?)?;
    let picked = picks(&body, &[i.num()?])?;
    let (&s, f) = picked.first_key_value().and_then(|(s, p)| Some((s, *p.faces.first()?))).ok_or("expected a face")?;
    let was = &body.parts[s];
    let r = i.num()?;
    let w = wall(was, f).filter(|_| r > 0.0 && r.is_finite()).ok_or("select a complete cylindrical wall and a positive radius")?;
    if (r - w.radius).abs() < 1e-7 {
        settle(out, &[(&body, true)], (0..body.parts.len()).map(Piece::Kept).collect());
        return Ok(());
    }
    let d = if w.inward { w.radius - r } else { r - w.radius };
    if let Ok(g) = bzk::gedit::edit(&crate::general::numbered(was), &[f], Edit::Offset(d)) {
        settle(out, &[(&body, true)], instead(&body, s, crate::general::traced(g, body.at(s))));
        return Ok(());
    }
    // Where the wall runs into another face: a sleeve added or taken away.
    let rod = |r: f64| cylinder_brep(w.origin, w.axis, w.radial, r, w.height);
    let sleeve = bzk::gbool::boolean(&rod(r.max(w.radius)), &cylinder_brep(madd(w.origin, w.axis, -w.height), w.axis, w.radial, r.min(w.radius), 3.0 * w.height), BoolOp::Cut)?;
    let sleeve = Body::new(sleeve);
    let kind = if w.inward == (r > w.radius) { BoolOp::Cut } else { BoolOp::Fuse };
    let mut t = unified(op(&Traced::part(&body, s, 0), &Traced::part(&sleeve, 0, 1), kind)?);
    let new: Vec<usize> = (0..t.g.faces.len())
        .filter(|&k| wall(&t.g, k).is_some_and(|x| (x.radius - r).abs() < 1e-6 && x.inward == w.inward && len(cross(x.axis, w.axis)) < 1e-6 && len(cross(sub(x.origin, w.origin), w.axis)) < 1e-6))
        .collect();
    let &[k] = new.as_slice() else { return Err("the resized wall would merge with another boundary".into()) };
    let f = body.at(s) + f;
    t.from.iter_mut().for_each(|p| p.retain(|x| *x != (0, f)));
    t.from[k] = vec![(0, f)];
    settle(out, &[(&body, true), (&sleeve, false)], instead(&body, s, Piece::Made(t)));
    Ok(())
}
