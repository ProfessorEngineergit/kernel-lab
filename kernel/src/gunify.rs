//! Faces that go on in each other, as one: neighbours on the same surface become one face, and
//! edges that go on in each other between the same two faces one edge. What a union leaves where
//! walls of its parts continue each other.

use crate::gbool::{faces_from_uses, same_surface, Use};
use crate::gbrep::*;
use crate::geom::*;
use std::f64::consts::TAU;

type R<T> = Result<T, String>;

fn find(p: &mut [usize], x: usize) -> usize {
    let mut r = x;
    while p[r] != r {
        p[r] = p[p[r]];
        r = p[r];
    }
    r
}

/// The solid with such faces and edges joined, and for every face the faces it was before. A place
/// where the joint face cannot be told is left as it is.
pub fn unify(g: &GBrep) -> (GBrep, Vec<Vec<usize>>) {
    unify_where(g, &|_, _| true)
}

/// As `unify`, joining only such pairs of faces as `pick` says.
pub(crate) fn unify_where(g: &GBrep, pick: &dyn Fn(usize, usize) -> bool) -> (GBrep, Vec<Vec<usize>>) {
    let (mut out, was) = faces(g, pick);
    let (lo, hi) = crate::gprim::bbox(g);
    edges(&mut out, dist(lo, hi));
    crate::gfillet::compact(&mut out);
    out.fix_tolerances();
    (out, was)
}

/// A groove whose bottom the seam of the round tool runs along is cut out of that tool's face in two
/// parts, one on each side of the seam: they are one face. `from` is where each face comes from.
pub(crate) fn over_seams(g: GBrep, from: Vec<(usize, usize)>) -> (GBrep, Vec<(usize, usize)>) {
    if crate::budget::env_on!("BZK_NO_OVER_SEAMS") || from.len() != g.faces.len() {
        return (g, from);
    }
    // (The parameters of a free-form face that closes on itself end at its seam. Long pieces of a
    // torus stay in two: OCCT's mesher makes flaps of one that goes over the seam.)
    let turns = |f: usize| matches!(g.faces[f].surf, Surface::Cyl(..) | Surface::Cone(..));
    // Only two halves with one edge between them, neither of which goes round to itself or to a third:
    // others touch the seam in more than one place.
    let mut first = vec![usize::MAX; g.edges.len()];
    let mut beside: Vec<Vec<usize>> = vec![Vec::new(); g.faces.len()];
    for f in (0..g.faces.len()).filter(|&f| turns(f)) {
        for &(e, _) in g.faces[f].wires.iter().flatten() {
            let a = std::mem::replace(&mut first[e], f);
            if a != usize::MAX && from[a] == from[f] {
                beside[a].push(f);
                beside[f].push(a);
            }
        }
    }
    let halves = |a: usize, b: usize| a != b && beside[a] == [b] && beside[b] == [a];
    if !(0..g.faces.len()).any(|a| beside[a].first().is_some_and(|&b| halves(a, b))) {
        return (g, from);
    }
    let (mut out, was) = faces(&g, &halves);
    if out.faces.len() == g.faces.len() {
        return (g, from);
    }
    // (Its tolerances are those of the boolean: nothing but an edge has gone.)
    crate::gfillet::compact(&mut out);
    (out, was.iter().map(|w| from[w[0]]).collect())
}

fn faces(g: &GBrep, pick: &dyn Fn(usize, usize) -> bool) -> (GBrep, Vec<Vec<usize>>) {
    let (lo, hi) = crate::gprim::bbox(g);
    let scale = dist(lo, hi);
    let mut uses = vec![Vec::new(); g.edges.len()];
    for (fi, f) in g.faces.iter().enumerate() {
        f.wires.iter().flatten().for_each(|&(e, _)| uses[e].push(fi));
    }
    let mut root: Vec<usize> = (0..g.faces.len()).collect();
    for (e, u) in uses.iter().enumerate() {
        let (&[a, b], Some(c)) = (u.as_slice(), &g.edges[e].curve) else { continue };
        if a == b || !pick(a, b) || find(&mut root, a) == find(&mut root, b) {
            continue;
        }
        let ed = &g.edges[e];
        let (fa, fb) = (&g.faces[a], &g.faces[b]);
        let p = c.at(0.5 * (ed.t0 + ed.t1));
        let out = |f: &GFace| crate::gshell::n_out(f, p, None);
        if same(&fa.surf, &fb.surf, p, scale) && dot(out(fa), out(fb)) > 0.0 {
            let (x, y) = (find(&mut root, a), find(&mut root, b));
            root[y.max(x)] = x.min(y);
        }
    }
    let mut groups: Vec<Vec<usize>> = vec![Vec::new(); g.faces.len()];
    for f in 0..g.faces.len() {
        groups[find(&mut root, f)].push(f);
    }
    groups.retain(|x| !x.is_empty());
    let mut out = g.clone();
    let mut was: Vec<Vec<usize>> = (0..g.faces.len()).map(|f| vec![f]).collect();
    let mut gone = vec![false; g.faces.len()];
    for fs in groups.iter().filter(|x| x.len() > 1) {
        match joined(&mut out, fs, scale) {
            Ok(()) => {
                was[fs[0]] = fs.clone();
                fs[1..].iter().for_each(|&f| gone[f] = true);
            }
            Err(e) => {
                if crate::budget::debug_on() {
                    eprintln!("unify: faces {fs:?} stay apart: {e}");
                }
            }
        }
    }
    // Faces that went into others leave.
    let mut place = vec![usize::MAX; out.faces.len()];
    let mut n = 0;
    for (f, g) in gone.iter().enumerate() {
        if !g {
            place[f] = n;
            n += 1;
        }
    }
    let mut k = 0;
    out.faces.retain(|_| { k += 1; !gone[k - 1] });
    was = was.into_iter().zip(&gone).filter(|x| !x.1).map(|x| x.0).collect();
    for s in &mut out.shells {
        s.retain(|&f| !gone[f]);
        s.iter_mut().for_each(|f| *f = place[*f]);
    }
    for e in &mut out.edges {
        e.pcs.retain(|x| place[x.0] != usize::MAX);
        e.pcs.iter_mut().for_each(|x| x.0 = place[x.0]);
    }
    (out, was)
}

pub(crate) fn same(a: &Surface, b: &Surface, p: P3, scale: f64) -> bool {
    use Surface::*;
    match (a, b) {
        (Nurbs(_) | Extrusion(..) | Revolution(..), Nurbs(_) | Extrusion(..) | Revolution(..)) => format!("{a:?}") == format!("{b:?}"),
        _ => same_surface(a, b, p, scale, (2e-8f64).max(1e-10 * scale)).unwrap_or(false),
    }
}

/// The faces fs of one surface as the first of them; or nothing changes (but tolerances may have grown).
fn joined(g: &mut GBrep, fs: &[usize], scale: f64) -> R<()> {
    let first = fs[0];
    let (surf, rev) = (g.faces[first].surf.clone(), g.faces[first].rev);
    let plane = if let Surface::Plane(ax) = &surf { Some(*ax) } else { None };
    // An edge between two of the faces goes; one a single face uses twice is a seam and stays.
    let mut count: Vec<(usize, usize, bool)> = Vec::new();
    for &f in fs {
        let side = g.faces[f].rev != rev;
        // The surface of another face may run the other way: its boundary then does too.
        for &(e, fw) in g.faces[f].wires.iter().flatten() {
            count.push((e, f, fw != side));
        }
    }
    let inner = |e: usize, f: usize| count.iter().any(|x| x.0 == e && x.1 != f);
    let mut uses: Vec<Use> = Vec::new();
    for &(e, f, fw) in &count {
        if inner(e, f) {
            continue;
        }
        let ed = &g.edges[e];
        let seam = count.iter().filter(|x| x.0 == e).count() == 2;
        // The curve of the use along the edge, and of the one against it where that differs.
        let (pc, pc2) = match (&ed.curve, plane) {
            (Some(c), Some(ax)) => (pcurve(c, ed.t0, ed.t1, &Surface::Plane(ax), 1e-9 * scale, None).0, None),
            (None, Some(_)) => return Err("a pole on a plane".into()),
            _ => {
                let x = ed.pcs.iter().find(|x| x.0 == f).ok_or("no parameter curve")?;
                let go = |pc: &PCurve| if f == first { Ok(pc.clone()) } else { carried(&g.faces[f].surf, &surf, pc, ed, seam, scale) };
                match &x.2 {
                    None => (go(&x.1)?, None),
                    Some(y) if g.faces[f].rev != rev => (go(y)?, Some(go(&x.1)?)),
                    Some(y) => (go(&x.1)?, Some(go(y)?)),
                }
            }
        };
        let (v0, v1) = if fw { (ed.v0, ed.v1) } else { (ed.v1, ed.v0) };
        let (a, b) = if fw { (ed.t0, ed.t1) } else { (ed.t1, ed.t0) };
        let own = if fw { &pc } else { pc2.as_ref().unwrap_or(&pc) };
        let (uv0, uv1) = (own.at(a), own.at(b));
        uses.push(Use { e, fw, pc, pc2, v0, v1, uv0, uv1 });
    }
    if uses.is_empty() {
        return Err("a surface without boundary".into());
    }
    let tol = fs.iter().map(|&f| g.faces[f].tol).fold(0.0, f64::max);
    let n = g.faces.len();
    // The chain finder reads and writes parameter curves by face number.
    let mut before = Vec::new();
    for (i, e) in g.edges.iter_mut().enumerate().filter(|x| x.1.pcs.iter().any(|x| fs.contains(&x.0))) {
        before.push((i, e.pcs.clone()));
        e.pcs.retain(|x| !fs.contains(&x.0));
    }
    let made = faces_from_uses(g, &surf, rev, tol, &uses, scale)
        .and_then(|m| if m[..] == [n] { Ok(()) } else { Err(format!("{} faces come out", m.len())) })
        .and_then(|_| if turn_apart(g, n) { Err("the parts are a turn apart".into()) } else { Ok(()) });
    if made.is_err() {
        for (e, p) in before {
            g.edges[e].pcs = p;
        }
        g.faces.truncate(n);
        return made;
    }
    let mut f = g.faces.pop().unwrap();
    f.tag = g.faces[first].tag;
    g.faces[first] = f;
    for e in &mut g.edges {
        e.pcs.iter_mut().filter(|x| x.0 == n).for_each(|x| x.0 = first);
    }
    Ok(())
}

/// Whether a boundary of the face jumps by a period in its parameters: two parts, each with a seam of its
/// own, meet a turn away from where they are the same place.
fn turn_apart(g: &GBrep, f: usize) -> bool {
    let face = &g.faces[f];
    let per = [face.surf.uperiod(), face.surf.vperiod()];
    if per == [None, None] || crate::budget::env_on!("BZK_NO_TURN_APART") {
        return false;
    }
    let ends = |&(e, fw): &(usize, bool)| {
        let ed = &g.edges[e];
        let (_, pc, pc2) = ed.pcs.iter().find(|x| x.0 == f)?;
        let pc = if fw { pc } else { pc2.as_ref().unwrap_or(pc) };
        Some(if fw { [pc.at(ed.t0), pc.at(ed.t1)] } else { [pc.at(ed.t1), pc.at(ed.t0)] })
    };
    face.wires.iter().any(|w| {
        let e: Vec<_> = w.iter().map(ends).collect();
        (0..e.len()).any(|k| match (e[k], e[(k + 1) % e.len()]) {
            (Some(a), Some(b)) => (0..2).any(|i| per[i].is_some_and(|t| (a[1][i] - b[0][i]).abs() > 0.5 * t)),
            _ => false,
        })
    })
}

/// A parameter curve of the surface a on b, the same surface in another frame.
fn carried(a: &Surface, b: &Surface, pc: &PCurve, ed: &GEdge, seam: bool, scale: f64) -> R<PCurve> {
    if format!("{a:?}") == format!("{b:?}") {
        return Ok(pc.clone());
    }
    let (q0, q1) = (pc.at(ed.t0), pc.at(ed.t1));
    let m = [0.5 * (q0[0] + q1[0]), 0.5 * (q0[1] + q1[1])];
    // How the parameters go over, told at a place on the surface near the curve.
    let at = |q: P2| b.invert(a.at(q[0], q[1]), None);
    let h = 1e-3;
    let (o, u, v) = (at(m), at([m[0] + h, m[1]]), at([m[0], m[1] + h]));
    let wrap = |x: f64, p: Option<f64>| p.map_or(x, |t| x - t * (x / t).round());
    let d = |p: P2, q: P2| [wrap(q[0] - p[0], b.uperiod()) / h, wrap(q[1] - p[1], b.vperiod()) / h];
    let (du, dv) = (d(o, u), d(o, v));
    let one = |x: f64| (x.abs() - 1.0).abs() < 1e-6;
    if !(one(du[0]) && one(dv[1]) && du[1].abs() < 1e-6 && dv[0].abs() < 1e-6) {
        return Err("the frames do not go over".into());
    }
    let (su, sv) = (du[0].signum(), dv[1].signum());
    let mut c = [o[0] - su * m[0], o[1] - sv * m[1]];
    if seam {
        // Frames whose seams are the same line.
        if let Some(t) = b.uperiod() {
            let r = wrap(c[0], Some(t));
            if r.abs() > 1e-7 {
                return Err("seams at different places".into());
            }
            // Round the other way the seam's two sides change places.
            c[0] = if su < 0.0 { t } else { 0.0 };
        }
    }
    let place = |p: P2| [su * p[0] + c[0], sv * p[1] + c[1]];
    let way = |p: P2| [su * p[0], sv * p[1]];
    let out = match pc {
        PCurve::Line { o, d } => PCurve::Line { o: place(*o), d: way(*d) },
        PCurve::Trig { o, d, x, y } => PCurve::Trig { o: place(*o), d: way(*d), x: way(*x), y: way(*y) },
        PCurve::Spline { knots, poles } => PCurve::Spline { knots: knots.clone(), poles: poles.iter().map(|p| place(*p)).collect() },
    };
    for k in 0..=4 {
        let t = ed.t0 + (ed.t1 - ed.t0) * k as f64 / 4.0;
        let (p, q) = (pc.at(t), out.at(t));
        if dist(a.at(p[0], p[1]), b.at(q[0], q[1])) > 1e-8 * scale.max(1.0) {
            return Err("the parameters do not go over".into());
        }
    }
    Ok(out)
}

/// Joins edges that go on in each other: a vertex with two edges, between the same two faces, on
/// one line or circle.
pub(crate) fn edges(g: &mut GBrep, scale: f64) {
    loop {
        let mut at: Vec<Vec<(usize, usize)>> = vec![Vec::new(); g.verts.len()];
        let mut sides = vec![Vec::new(); g.edges.len()];
        for (fi, f) in g.faces.iter().enumerate() {
            f.wires.iter().flatten().for_each(|&(e, _)| sides[e].push(fi));
        }
        for (e, ed) in g.edges.iter().enumerate().filter(|x| !sides[x.0].is_empty()) {
            at[ed.v0].push((e, 0));
            at[ed.v1].push((e, 1));
        }
        let hit = (0..at.len()).find_map(|v| {
            let &[(a, ea), (b, eb)] = at[v].as_slice() else { return None };
            let two = |x: &Vec<usize>| { let mut x = x.clone(); x.sort_unstable(); x };
            if a == b || two(&sides[a]) != two(&sides[b]) || sides[a].len() != 2 {
                return None;
            }
            run_on(g, v, (a, ea), (b, eb), scale).map(|x| (a, b, x))
        });
        let Some((a, b, (ed, same_way))) = hit else { return };
        g.edges[a] = ed;
        for f in &mut g.faces {
            for w in &mut f.wires {
                w.retain(|u| u.0 != b);
                w.iter_mut().filter(|u| u.0 == a).for_each(|u| u.1 = u.1 == same_way);
            }
        }
    }
}

/// The two edges at v as one, and whether it runs the way the first does.
fn run_on(g: &GBrep, v: usize, (a, ea): (usize, usize), (b, eb): (usize, usize), scale: f64) -> Option<(GEdge, bool)> {
    let (x, y) = (&g.edges[a], &g.edges[b]);
    let tol = (2e-8f64).max(1e-10 * scale);
    let (vx, vy) = (if ea == 0 { x.v1 } else { x.v0 }, if eb == 0 { y.v1 } else { y.v0 });
    let (c, t0, t1, v0, v1, fw) = match (x.curve.as_ref()?, y.curve.as_ref()?) {
        (Curve::Line { d, .. }, Curve::Line { d: q, .. }) => {
            let (s, e) = (g.verts[vx].p, g.verts[vy].p);
            let l = dist(s, e);
            let (m, w) = (g.verts[v].p, unit(sub(e, s)));
            if len(cross(*d, *q)) > 1e-9 || len(cross(sub(m, s), w)) > tol || !(dot(sub(m, s), w) > 0.0 && dot(sub(m, s), w) < l) {
                return None;
            }
            (Curve::Line { p: s, d: w }, 0.0, l, vx, vy, ea == 1)
        }
        (Curve::Circle { ax, r }, Curve::Circle { ax: bx, r: q }) => {
            if dist(ax.o, bx.o) > tol || (r - q).abs() > tol || len(cross(ax.z, bx.z)) * r > tol {
                return None;
            }
            // Along the first circle, from the end that stays.
            let turn = (y.t1 - y.t0).abs();
            let whole = (x.t1 - x.t0) + turn;
            if whole > TAU + 1e-9 || vx == vy && (whole - TAU).abs() > 1e-9 {
                return None;
            }
            let whole = if vx == vy { TAU } else { whole };
            let c = x.curve.clone()?;
            if ea == 1 { (c, x.t0, x.t0 + whole, vx, vy, true) } else { (c, x.t1 - whole, x.t1, vy, vx, true) }
        }
        _ => return None,
    };
    if dist(c.at(t0), g.verts[v0].p) > 10.0 * tol + g.verts[v0].tol || dist(c.at(t1), g.verts[v1].p) > 10.0 * tol + g.verts[v1].tol {
        return None;
    }
    let mut pcs = Vec::new();
    for (f, p, q) in &x.pcs {
        let s = &g.faces[*f].surf;
        // The new edge starts where the first one did, or ran backwards to.
        let t = if matches!(c, Curve::Line { .. }) { if ea == 1 { x.t0 } else { x.t1 } } else { x.t0 };
        let start = if matches!(c, Curve::Line { .. }) || ea == 1 { Some(p.at(t)) } else { None };
        let (mut pc, off) = pcurve(&c, t0, t1, s, 1e-9 * scale, start);
        if start.is_none() {
            // Placed by the end it shares with the first.
            let (e, w) = (pc.at(t1), p.at(x.t1));
            pc = pc.shifted(w[0] - e[0], w[1] - e[1]);
        }
        if off > 1e-7 * scale.max(1.0) {
            return None;
        }
        // On a seam the other curve lies whole periods away.
        let other = q.as_ref().map(|q| {
            let (d, e) = (p.at(x.t0), q.at(x.t0));
            pc.shifted(e[0] - d[0], e[1] - d[1])
        });
        pcs.push(match other {
            Some(o) if !fw && matches!(c, Curve::Line { .. }) => (*f, o, Some(pc)),
            o => (*f, pc, o),
        });
    }
    // A line may run the way the first did or back; a circle always as the first.
    let fw = if matches!(c, Curve::Line { .. }) { ea == 1 } else { true };
    // One curve for both parts: how far it is from their faces is measured anew.
    let mut tol = x.tol.max(y.tol);
    for (f, p, q) in &pcs {
        for p in std::iter::once(p).chain(q) {
            let off = (0..=29).map(|i| t0 + (t1 - t0) * i as f64 / 29.0).map(|t| { let u = p.at(t); dist(c.at(t), g.faces[*f].surf.at(u[0], u[1])) });
            let off = off.fold(0.0, f64::max);
            if off > tol {
                tol = 1.2 * off;
            }
        }
    }
    Some((GEdge { curve: Some(c), t0, t1, v0, v1, tol, pcs }, fw))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gbool::{boolean, BoolOp};
    use crate::gprim::{box_brep, cylinder_brep};

    const X: P3 = [1.0, 0.0, 0.0];
    const Y: P3 = [0.0, 1.0, 0.0];
    const Z: P3 = [0.0, 0.0, 1.0];

    #[test]
    fn walls_go_on() {
        let a = box_brep([0.0; 3], X, Y, Z, [10.0, 20.0, 5.0]);
        let b = box_brep([0.0, 0.0, 5.0], X, Y, Z, [10.0, 20.0, 7.0]);
        let j = boolean(&a, &b, BoolOp::Fuse).unwrap();
        assert_eq!(j.faces.len(), 10);
        let (u, was) = unify(&j);
        assert_eq!((u.faces.len(), u.edges.len(), u.verts.len()), (6, 12, 8));
        assert_eq!(was.iter().filter(|w| w.len() == 2).count(), 4);
        assert!((crate::gmass::volume(&u).unwrap() - 2400.0).abs() < 1e-9);
        assert!(crate::tess::tessellate(&u, 0.1, 0.3).is_ok());
    }

    #[test]
    fn a_rod_goes_on() {
        let a = cylinder_brep([0.0; 3], Z, X, 3.0, 5.0);
        let b = cylinder_brep([0.0, 0.0, 5.0], Z, X, 3.0, 2.0);
        let j = boolean(&a, &b, BoolOp::Fuse).unwrap();
        let (u, _) = unify(&j);
        assert_eq!((u.faces.len(), u.edges.len(), u.verts.len()), (3, 3, 2));
        assert!((crate::gmass::volume(&u).unwrap() - 63.0 * std::f64::consts::PI).abs() < 1e-9);
        assert!(crate::tess::tessellate(&u, 0.1, 0.3).is_ok());
    }
}
