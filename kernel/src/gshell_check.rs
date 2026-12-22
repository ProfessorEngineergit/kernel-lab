//! What a shell must be before it is handed back, whatever built it: every edge between two faces
//! that run it in opposite directions, the faces round every vertex one fan, all walls in one
//! piece, and a volume between nothing and the solid's own.

use crate::gbrep::*;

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
