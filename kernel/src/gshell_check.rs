//! What a shell must be before it is handed back, whatever built it: every edge between two faces
//! that run it in opposite directions, the faces round every vertex one fan, all walls in one
//! piece, and a volume between nothing and the solid's own.

use crate::gbrep::*;
use crate::geom::*;

type R<T> = Result<T, String>;

fn root(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

/// Checks the shell `out` made of the solid `g`.
pub(crate) fn sound(out: &GBrep, g: &GBrep) -> R<()> {
    // The hole of an opened face goes on as a tube inside, held by nothing: two solids.
    if parts(out, g)?.len() > 1 { Err("shell: the walls fall into separate solids".into()) } else { Ok(()) }
}

/// The same, of walls that need not hang together: the faces of each part.
pub(crate) fn parts(out: &GBrep, g: &GBrep) -> R<Vec<Vec<usize>>> {
    // Uses of each edge: (face, forward as seen from outside).
    let mut uses: Vec<Vec<(usize, bool)>> = vec![Vec::new(); out.edges.len()];
    for (fi, f) in out.faces.iter().enumerate() {
        for w in &f.wires {
            for (k, &(e, fw)) in w.iter().enumerate() {
                uses[e].push((fi, fw ^ f.rev));
                let (n, nfw) = w[(k + 1) % w.len()];
                let (a, b) = (&out.edges[e], &out.edges[n]);
                if (if fw { a.v1 } else { a.v0 }) != (if nfw { b.v0 } else { b.v1 }) {
                    return Err("shell: a wire of the result is broken".into());
                }
            }
        }
    }
    // Each wire closes in the face's parameters too: a jump by a period there is a seam lost.
    for (fi, f) in out.faces.iter().enumerate() {
        let per = [f.surf.uperiod(), f.surf.vperiod()];
        let spline = crate::gshell_free::free(&f.surf);
        if per == [None, None] && !spline {
            continue;
        }
        let (du, dv) = f.surf.domain();
        // Where it does not repeat, a gap in the parameters of a spline (at a pole there is none in
        // space). Only for new faces: imported ones are kept as they came.
        let new = f.wires.iter().flatten().all(|u| u.0 >= g.edges.len());
        for w in &f.wires {
            let ends: Vec<Option<[P2; 2]>> = w
                .iter()
                .map(|&(e, fw)| {
                    let ed = &out.edges[e];
                    let (_, pc, pc2) = ed.pcs.iter().find(|x| x.0 == fi)?;
                    // A backward use has the second curve where there is one, also on a seam that parts
                    // two faces.
                    let pc = if fw { pc } else { pc2.as_ref().unwrap_or(pc) };
                    Some(if fw { [pc.at(ed.t0), pc.at(ed.t1)] } else { [pc.at(ed.t1), pc.at(ed.t0)] })
                })
                .collect();
            for k in 0..w.len() {
                let (Some(a), Some(b)) = (ends[k], ends[(k + 1) % w.len()]) else { continue };
                let most = |i: usize| per[i].map(|t| 0.5 * t).or((spline && new).then(|| 1e-3 * ([du, dv][i][1] - [du, dv][i][0])));
                if (0..2).any(|i| most(i).is_some_and(|t| (a[1][i] - b[0][i]).abs() > t)) {
                    if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                        eprintln!("open in f{fi} {:?}: {:?}", f.surf, w.iter().zip(&ends).collect::<Vec<_>>());
                        eprintln!("  {k}: {:e} apart in space, edges {:?} {:?}", dist(f.surf.at(a[1][0], a[1][1]), f.surf.at(b[0][0], b[0][1])), w[k], w[(k + 1) % w.len()]);
                    }
                    return Err("shell: a wire of the result is open in its face".into());
                }
            }
        }
    }
    // Every new edge lies on its faces within its tolerance, all along.
    for (e, u) in out.edges.iter().zip(&uses).skip(g.edges.len()) {
        let Some(c) = &e.curve else { continue };
        for f in u.iter().map(|u| u.0) {
            let s = &out.faces[f].surf;
            let pcs: Vec<_> = e.pcs.iter().filter(|x| x.0 == f).flat_map(|x| [Some(&x.1), x.2.as_ref()]).flatten().collect();
            for k in 0..=8 {
                let t = e.t0 + (e.t1 - e.t0) * k as f64 / 8.0;
                let p = c.at(t);
                let off = if pcs.is_empty() {
                    let q = s.invert(p, None);
                    dist(p, s.at(q[0], q[1]))
                } else {
                    pcs.iter().map(|pc| { let q = pc.at(t); dist(p, s.at(q[0], q[1])) }).fold(0.0, f64::max)
                };
                if !(off <= 1.01 * e.tol) {
                    if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                        let kind = |x: String| x.chars().take(70).collect::<String>();
                        eprintln!("edge off {off:e} of {:e} at {k}/8 on f{f} {}: {} parameter curves {}", e.tol, kind(format!("{s:?}")), kind(format!("{c:?}")), kind(format!("{:?}", pcs.first())));
                    }
                    return Err("shell: an edge of the result is off its face".into());
                }
            }
        }
    }
    let mut parent: Vec<usize> = (0..out.faces.len()).collect();
    for (e, u) in out.edges.iter().zip(&uses) {
        match u.as_slice() {
            [a, b] if a.1 != b.1 => {
                let (x, y) = (root(&mut parent, a.0), root(&mut parent, b.0));
                parent[x] = y;
            }
            [_] if e.curve.is_none() => {}
            _ => return Err("shell: an edge of the result does not join two faces".into()),
        }
    }
    let mut pieces: Vec<Vec<usize>> = vec![Vec::new(); parent.len()];
    for f in 0..parent.len() {
        pieces[root(&mut parent, f)].push(f);
    }
    pieces.retain(|p| !p.is_empty());
    // Round a vertex the faces' corners join over the edges into one fan. A corner is a use and the
    // next one in its wire; each edge end at the vertex joins the two corners it bounds.
    let mut corner: Vec<usize> = Vec::new();
    let mut ends: Vec<Vec<usize>> = vec![Vec::new(); 2 * out.edges.len()];
    let mut at: Vec<Vec<usize>> = vec![Vec::new(); out.verts.len()];
    for f in &out.faces {
        for w in &f.wires {
            for (k, &(e, fw)) in w.iter().enumerate() {
                let (n, nfw) = w[(k + 1) % w.len()];
                let c = corner.len();
                corner.push(c);
                ends[2 * e + fw as usize].push(c);
                ends[2 * n + !nfw as usize].push(c);
                let ed = &out.edges[e];
                at[if fw { ed.v1 } else { ed.v0 }].push(c);
            }
        }
    }
    // A pole's two ends are one point of the face.
    for (k, _) in out.edges.iter().enumerate().filter(|x| x.1.curve.is_none()) {
        let mut b = std::mem::take(&mut ends[2 * k + 1]);
        ends[2 * k].append(&mut b);
    }
    for e in ends.iter().filter(|e| !e.is_empty()) {
        for &x in &e[1..] {
            let (a, b) = (root(&mut corner, e[0]), root(&mut corner, x));
            corner[a] = b;
        }
    }
    for cs in at.iter().filter(|c| !c.is_empty()) {
        let r = root(&mut corner, cs[0]);
        if cs.iter().any(|&c| root(&mut corner, c) != r) {
            return Err("shell: walls of the result touch in a point".into());
        }
    }
    if !crate::budget::env_on!("BZK_NO_SHELL_TOUCH") {
        apart(out, g.edges.len())?;
    }
    // The volume in closed form, where every face has one.
    if let Some(v) = crate::gmass::volume(out) {
        if !(v > 0.0) || crate::gmass::volume(g).is_some_and(|w| !(v < w * (1.0 + 1e-9))) {
            if std::env::var_os("BZK_DEBUG_SHELL").is_some() {
                eprintln!("volume {v} of {:?}", crate::gmass::volume(g));
            }
            return Err("shell: the volume of the result is out of range".into());
        }
    }
    Ok(pieces)
}

/// No new edge of a face touches another edge of that face but in a common corner: there two walls
/// would lie on each other.
fn apart(out: &GBrep, from: usize) -> R<()> {
    let (lo, hi) = crate::gprim::bbox(out);
    let tol = 1e-8 * dist(lo, hi);
    let rails = crate::gshell_clear::rails(out, &[]);
    for f in &out.faces {
        if f.wires.iter().flatten().any(|u| u.0 >= from) {
            let polys = crate::gshell::aligned(&f.surf, crate::gshell::wire_polys(out, f, 1e5 * tol));
            if crate::gbool::polys_cross(&polys.iter().collect::<Vec<_>>()) {
                return Err("shell: a wall's boundary crosses itself".into());
            }
        }
        let mut es: Vec<usize> = f.wires.iter().flatten().map(|u| u.0).filter(|&e| rails[e].is_some()).collect();
        es.sort_unstable();
        es.dedup();
        for &a in &es {
            let (ea, ra) = (&out.edges[a], rails[a].as_ref().unwrap());
            for &b in es.iter().filter(|&&b| b != a && (a >= from || b >= from)) {
                let (eb, rb) = (&out.edges[b], rails[b].as_ref().unwrap());
                if crate::gshell_clear::apart(&ra.bx, &rb.bx, tol) {
                    continue;
                }
                let cb = eb.curve.as_ref().unwrap();
                // Between its ends: where it comes nearest.
                let next = [ea.v0, ea.v1].iter().any(|v| *v == eb.v0 || *v == eb.v1);
                let (ca, line) = (ea.curve.as_ref().unwrap(), |c: &Curve| matches!(c, Curve::Line { .. }));
                if !next && !(line(ca) && line(cb)) {
                    let n = ra.pts.len() - 1;
                    let at = |x: f64| crate::gshell_clear::nearest(eb, cb, ca.at(ea.t0 + (ea.t1 - ea.t0) * x)).0;
                    let d: Vec<f64> = ra.pts.iter().map(|&p| crate::gshell_clear::nearest(eb, cb, p).0).collect();
                    for k in (0..=n).filter(|&k| (k == 0 || d[k] <= d[k - 1]) && (k == n || d[k] <= d[k + 1]) && d[k] < dist(ra.pts[0], ra.pts[n])) {
                        let (mut l, mut h) = (k.saturating_sub(1) as f64 / n as f64, (k + 1).min(n) as f64 / n as f64);
                        for _ in 0..40 {
                            let (x, y) = (h - 0.618 * (h - l), l + 0.618 * (h - l));
                            if at(x) < at(y) { h = y } else { l = x }
                        }
                        if at(0.5 * (l + h)) < 10.0 * tol {
                            return Err("shell: walls of the result touch".into());
                        }
                    }
                }
                // Its two ends and its middle, where they are not corners of the other one.
                let n = ra.pts.len() - 1;
                for (k, v) in [(0, Some(ea.v0)), (n / 2, None), (n, Some(ea.v1))] {
                    if v.is_some_and(|v| v == eb.v0 || v == eb.v1) {
                        continue;
                    }
                    let p = ra.pts[k];
                    if !crate::gshell_clear::apart(&[p, p], &rb.bx, tol) && crate::gshell_clear::nearest(eb, cb, p).0 < tol {
                        return Err("shell: walls of the result touch".into());
                    }
                }
            }
        }
    }
    Ok(())
}
