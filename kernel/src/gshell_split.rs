//! Vertices that come apart. Three moved walls still meet in a point; four or more in general do
//! not (a facet on a corner, moved, is another size). Where all edges at the vertex are convex the
//! hollow is there what lies behind every moved wall, so its corners are the points of three walls
//! that lie behind all others. Between two corners with two walls in common runs a new edge.

use crate::geom::*;
use crate::gshell::{Con, Kind, grad, n_out, sdist, solve_point};
use crate::gshell_joins::{Cut, Ctx, EdgeEnd, Path, Plan, corners, round};

type R<T> = Result<T, String>;

/// Splits the vertices the plan has not treated whose walls no longer meet in a point.
pub(crate) fn plan(cx: &Ctx, pl: &mut Plan) -> R<()> {
    let g = cx.g;
    let mut count = vec![0; g.verts.len()];
    for ed in &g.edges {
        count[ed.v0] += 1;
        count[ed.v1] += 1;
    }
    let vs: Vec<usize> = (0..g.verts.len()).filter(|&v| count[v] >= 4 && pl.pts[v].is_none()).collect();
    if vs.is_empty() {
        return Ok(());
    }
    let cs = corners(g);
    for v in vs {
        // Every edge there convex, no face twice; else it is left to the others.
        let Ok(r) = round(&cs[v], cx.kinds) else { continue };
        let fs: Vec<usize> = r.cls.iter().flatten().copied().collect();
        let n = r.sep.len();
        if fs.len() != n || r.sep.iter().any(|e| cx.kinds[e.0] != Kind::Convex) || (0..n).any(|i| fs[..i].contains(&fs[i])) {
            continue;
        }
        let p = g.verts[v].p;
        let ns: Vec<P3> = fs.iter().map(|&f| n_out(&g.faces[f], p, None)).collect();
        let d: Vec<f64> = fs.iter().map(|f| if cx.open.contains(f) { 0.0 } else { -cx.t }).collect();
        let solve = |is: &[usize]| {
            let cons: Vec<Con> = is.iter().map(|&i| Con::Surf(&cx.surfs[fs[i]])).collect();
            let guess = is.iter().fold(p, |a, &i| madd(a, ns[i], d[i] / is.len() as f64));
            solve_point(&cons, guess, cx.scale).filter(|x| x.1 > 1e-10 && dist(x.0, p) < 20.0 * cx.t).map(|x| x.0)
        };
        if solve(&(0..n).collect::<Vec<_>>()).is_some() {
            continue;
        }
        // Whether q lies behind the moved wall i.
        let behind = |i: usize, q: P3| {
            let s = &cx.surfs[fs[i]];
            let out = dot(grad(s, madd(p, ns[i], d[i]), 1e-7 * cx.scale), ns[i]).signum();
            sdist(s, q).is_some_and(|x| out * x <= 1e-9 * cx.scale)
        };
        let mut tri: Vec<([usize; 3], P3)> = Vec::new();
        for i in 0..n {
            for j in i + 1..n {
                for k in j + 1..n {
                    let Some(q) = solve(&[i, j, k]) else { continue };
                    if (0..n).all(|l| [i, j, k].contains(&l) || behind(l, q)) {
                        tri.push(([i, j, k], q));
                    }
                }
            }
        }
        // The corners cut the polygon of the walls into triangles: n - 2 of them, every side of
        // the polygon in one, every other pair of walls in two.
        let has = |x: &[usize; 3], i: usize, j: usize| x.contains(&i) && x.contains(&j);
        let mut inner: Vec<(usize, usize, usize, usize)> = Vec::new();
        let mut ok = tri.len() == n - 2;
        for i in 0..n {
            for j in i + 1..n {
                let of: Vec<usize> = (0..tri.len()).filter(|&t| has(&tri[t].0, i, j)).collect();
                let side = j == i + 1 || (i == 0 && j == n - 1);
                match of.as_slice() {
                    [_] if side => {}
                    [] if !side => {}
                    &[a, b] if !side => inner.push((i, j, a, b)),
                    _ => ok = false,
                }
            }
        }
        if !ok || inner.len() != n - 3 {
            if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                eprintln!("split v{v}: {n} walls, corners {:?}", tri.iter().map(|t| t.0).collect::<Vec<_>>());
            }
            return Err("shell: a vertex comes apart in a way not built yet".into());
        }
        let ids: Vec<usize> = tri.iter().map(|t| pl.point(v, t.1)).collect();
        for (i, e) in r.sep.iter().enumerate() {
            let t = (0..tri.len()).find(|&t| has(&tri[t].0, i, (i + 1) % n)).unwrap();
            pl.endv[e.0][e.1] = ids[t];
        }
        let mut cuts: Vec<(usize, usize, usize)> = Vec::new();
        for &(i, j, a, b) in &inner {
            let (curve, t1) = between(cx, [fs[i], fs[j]], tri[a].1, tri[b].1)?;
            pl.cuts.push(Cut { curve, t0: 0.0, t1, v0: ids[a], v1: ids[b], insert: None });
            cuts.push((pl.cuts.len() - 1, a, b));
        }
        // Round each wall from corner to corner, between the edges to its two neighbours.
        for i in 0..n {
            let (from, to): (EdgeEnd, EdgeEnd) = (r.sep[(i + n - 1) % n], r.sep[i]);
            let end = (0..tri.len()).find(|&t| has(&tri[t].0, i, (i + 1) % n)).unwrap();
            let mut at = (0..tri.len()).find(|&t| has(&tri[t].0, i, (i + n - 1) % n)).unwrap();
            let mut run: Vec<(usize, bool)> = Vec::new();
            while at != end {
                let step = inner.iter().zip(&cuts).find(|(x, c)| (x.0 == i || x.1 == i) && (c.1 == at || c.2 == at) && !run.iter().any(|r| r.0 == c.0));
                let (_, &(c, a, b)) = step.ok_or("shell: a vertex comes apart in a way not built yet")?;
                run.push((c, a == at));
                at = if a == at { b } else { a };
            }
            if run.is_empty() {
                continue;
            }
            // In the order of the wall's corner, which `round` may have walked either way.
            let c = cs[v].iter().find(|c| c.0 == fs[i]).unwrap();
            if (c.1, c.2) == (from, to) {
                pl.paths.push(Path { f: fs[i], i: from, o: to, cuts: run });
            } else {
                let run = run.into_iter().rev().map(|(c, f)| (c, !f)).collect();
                pl.paths.push(Path { f: fs[i], i: to, o: from, cuts: run });
            }
        }
    }
    Ok(())
}

/// The edge between two moved walls from p to q, and its length in its parameter (from 0).
fn between(cx: &Ctx, f: [usize; 2], p: P3, q: P3) -> R<(Curve, f64)> {
    let l = dist(p, q);
    if !(l > 10.0 * cx.tol) {
        return Err("shell: a new edge at a vertex is too short".into());
    }
    let d = mul(sub(q, p), 1.0 / l);
    let s = f.map(|f| &cx.surfs[f]);
    if s.iter().all(|s| matches!(s, Surface::Plane(_))) {
        return Ok((Curve::Line { p, d }, l));
    }
    let n = 8;
    let mut xs = Vec::with_capacity(n + 1);
    for k in 0..=n {
        let m = madd(p, d, l * k as f64 / n as f64);
        let x = match k {
            0 => p,
            _ if k == n => q,
            _ => solve_point(&[Con::Surf(s[0]), Con::Surf(s[1]), Con::Plane(m, d)], m, cx.scale).ok_or("shell: a new edge at a vertex does not solve")?.0,
        };
        let (ua, ub) = (s[0].invert(x, None), s[1].invert(x, None));
        let w = cross(s[0].normal(ua[0], ua[1]), s[1].normal(ub[0], ub[1]));
        let w = mul(unit(w), if dot(w, d) < 0.0 { -1.0 } else { 1.0 });
        if !(dot(w, d) > 0.1) {
            return Err("shell: a new edge at a vertex turns".into());
        }
        xs.push(crate::gbool::XS { p: x, ua, ub, d: w });
    }
    let x = crate::gbool::build_edge(s[0], s[1], xs, cx.tol.min(1e-7_f64.max(1e-10 * cx.scale)), cx.scale).map_err(|e| format!("shell: {e}"))?;
    Ok((x.curve, x.t1))
}
