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
        if per == [None, None] {
            continue;
        }
        for w in &f.wires {
            let ends: Vec<Option<[P2; 2]>> = w
                .iter()
                .enumerate()
                .map(|(k, &(e, fw))| {
                    let ed = &out.edges[e];
                    let (_, pc, pc2) = ed.pcs.iter().find(|x| x.0 == fi)?;
                    // The backward use of a seam has the second curve.
                    let seam = w.iter().enumerate().any(|(j, u)| j != k && u.0 == e);
                    let pc = if seam && !fw { pc2.as_ref().unwrap_or(pc) } else { pc };
                    Some(if fw { [pc.at(ed.t0), pc.at(ed.t1)] } else { [pc.at(ed.t1), pc.at(ed.t0)] })
                })
                .collect();
            for k in 0..w.len() {
                let (Some(a), Some(b)) = (ends[k], ends[(k + 1) % w.len()]) else { continue };
                if (0..2).any(|i| per[i].is_some_and(|t| (a[1][i] - b[0][i]).abs() > 0.5 * t)) {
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
            for k in 0..=12 {
                let t = e.t0 + (e.t1 - e.t0) * k as f64 / 12.0;
                let p = c.at(t);
                let off = if pcs.is_empty() {
                    let q = s.invert(p, None);
                    dist(p, s.at(q[0], q[1]))
                } else {
                    pcs.iter().map(|pc| { let q = pc.at(t); dist(p, s.at(q[0], q[1])) }).fold(0.0, f64::max)
                };
                if !(off <= 1.5 * e.tol.max(1e-7)) {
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
    let first = root(&mut parent, 0);
    if (1..parent.len()).any(|f| root(&mut parent, f) != first) {
        // The hole of an opened face goes on as a tube inside, held by nothing: two solids.
        return Err("shell: the walls fall into separate solids".into());
    }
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
    // The volume in closed form, where every face has one.
    if let Some(v) = crate::gmass::volume(out) {
        if !(v > 0.0) || crate::gmass::volume(g).is_some_and(|w| !(v < w * (1.0 + 1e-9))) {
            return Err("shell: the volume of the result is out of range".into());
        }
    }
    Ok(())
}
