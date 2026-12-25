//! Sews faces that each have edges of their own: ends and edges that coincide within a tolerance
//! become one, and the faces that share them a shell.

use super::*;

#[path = "../gsheet/sew.rs"]
mod sheets;
pub use sheets::sew as sew_sheets;

/// Edge uses by face, wire and place in it.
type Uses = Vec<Vec<(usize, usize, usize)>>;

fn uses(b: &GBrep, faces: &[usize]) -> Uses {
    let mut out = vec![Vec::new(); b.edges.len()];
    for &f in faces {
        for (w, wire) in b.faces[f].wires.iter().enumerate() {
            for (i, u) in wire.iter().enumerate() {
                out[u.0].push((f, w, i));
            }
        }
    }
    out
}

fn open_edges(b: &GBrep, u: &Uses) -> usize { u.iter().enumerate().filter(|(e, x)| b.edges[*e].curve.is_some() && !x.is_empty() && x.len() != 2).count() }

fn at(ed: &GEdge, x: f64) -> P3 { ed.curve.as_ref().map_or([f64::NAN; 3], |c| c.at(ed.t0 + (ed.t1 - ed.t0) * x)) }

fn length(ed: &GEdge) -> f64 { (0..16).map(|i| dist(at(ed, i as f64 / 16.0), at(ed, (i + 1) as f64 / 16.0))).sum() }

/// The parameter in the edge's stretch of its point nearest p.
fn nearest(ed: &GEdge, p: P3) -> Option<f64> {
    let c = ed.curve.as_ref()?;
    let eps = 1e-9 * (ed.t1 - ed.t0);
    let mut t = c.project(p, None);
    if let Some(q) = c.period() {
        t = ed.t0 + (t - ed.t0 + eps).rem_euclid(q) - eps;
    }
    if t < ed.t0 - eps || t > ed.t1 + eps {
        // A closed spline that has no period: its start is its end.
        let (a, b) = (dist(c.at(ed.t0), p), dist(c.at(ed.t1), p));
        t = if a < b { ed.t0 } else { ed.t1 };
    }
    Some(t.clamp(ed.t0, ed.t1))
}

/// Whether two edges between the same ends run along each other within tol: the largest distance,
/// and whether in the same direction.
fn along(e: &GEdge, f: &GEdge, tol: f64) -> Option<(f64, bool)> {
    let mut far = 0.0f64;
    let mut ts = Vec::with_capacity(7);
    for i in 1..8 {
        let p = at(e, i as f64 / 8.0);
        let t = nearest(f, p)?;
        far = far.max(dist(p, f.curve.as_ref()?.at(t)));
        if !(far <= tol) {
            return None;
        }
        ts.push(t);
    }
    if ts.windows(2).all(|w| w[1] > w[0]) {
        Some((far, true))
    } else if ts.windows(2).all(|w| w[1] < w[0]) {
        Some((far, false))
    } else {
        None
    }
}

/// Vertices within tol of each other become one, in the middle of them. Edges shorter than that
/// vanish; false where a longer one would close up.
fn weld(b: &mut GBrep, faces: &[usize], tol: f64) -> bool {
    let u = uses(b, faces);
    let mut vs: Vec<usize> = (0..b.edges.len()).filter(|&e| !u[e].is_empty()).flat_map(|e| [b.edges[e].v0, b.edges[e].v1]).collect();
    vs.sort_unstable();
    vs.dedup();
    let cell = |p: P3| p.map(|x| (x / tol).floor() as i64);
    let mut grid: FxMap<[i64; 3], Vec<usize>> = FxMap::default();
    for &v in &vs {
        grid.entry(cell(b.verts[v].p)).or_default().push(v);
    }
    let mut root: FxMap<usize, usize> = vs.iter().map(|&v| (v, v)).collect();
    fn find(r: &FxMap<usize, usize>, mut v: usize) -> usize {
        while r[&v] != v {
            v = r[&v];
        }
        v
    }
    for &v in &vs {
        let (p, c) = (b.verts[v].p, cell(b.verts[v].p));
        for k in 0..27 {
            let q = [c[0] + k % 3 - 1, c[1] + k / 3 % 3 - 1, c[2] + k / 9 - 1];
            for &w in grid.get(&q).into_iter().flatten() {
                if w > v && dist(p, b.verts[w].p) <= tol {
                    let (a, z) = (find(&root, v), find(&root, w));
                    if a != z {
                        root.insert(a.max(z), a.min(z));
                    }
                }
            }
        }
    }
    let mut groups: FxMap<usize, Vec<usize>> = FxMap::default();
    for &v in &vs {
        groups.entry(find(&root, v)).or_default().push(v);
    }
    let mut gone = vec![false; b.edges.len()];
    for (e, x) in u.iter().enumerate() {
        let ed = &b.edges[e];
        if !x.is_empty() && ed.v0 != ed.v1 && find(&root, ed.v0) == find(&root, ed.v1) {
            if length(ed) > 4.0 * tol {
                // A full circle or another closed curve becomes a ring; nothing else may close up.
                if dist(at(ed, 0.0), at(ed, 1.0)) > 4.0 * tol {
                    return false;
                }
                continue;
            }
            gone[e] = true;
        }
    }
    for (&r, g) in &groups {
        if g.len() < 2 {
            continue;
        }
        let p = mul(g.iter().fold([0.0; 3], |s, &v| add(s, b.verts[v].p)), 1.0 / g.len() as f64);
        let far = g.iter().map(|&v| dist(p, b.verts[v].p) + b.verts[v].tol).fold(0.0, f64::max);
        b.verts[r] = GVert { p, tol: far };
    }
    for (e, x) in u.iter().enumerate() {
        if !x.is_empty() {
            let (v0, v1) = (find(&root, b.edges[e].v0), find(&root, b.edges[e].v1));
            let ed = &mut b.edges[e];
            (ed.v0, ed.v1) = (v0, v1);
            if let Some(c) = &ed.curve {
                ed.tol = ed.tol.max(dist(c.at(ed.t0), b.verts[v0].p)).max(dist(c.at(ed.t1), b.verts[v1].p));
            }
        }
    }
    for &f in faces {
        for w in &mut b.faces[f].wires {
            w.retain(|x| !gone[x.0]);
        }
        if b.faces[f].wires.iter().any(Vec::is_empty) {
            return false;
        }
    }
    true
}

/// Edges used once that run along each other become one.
fn pair(b: &mut GBrep, faces: &[usize], tol: f64) {
    let u = uses(b, faces);
    let mut by: FxMap<(usize, usize), Vec<usize>> = FxMap::default();
    let ends = |ed: &GEdge| (ed.v0.min(ed.v1), ed.v0.max(ed.v1));
    for e in 0..b.edges.len() {
        if u[e].len() != 1 || b.edges[e].curve.is_none() {
            continue;
        }
        let list = by.entry(ends(&b.edges[e])).or_default();
        // The nearest of those between the same ends.
        let best = list.iter().enumerate().filter_map(|(i, &f)| along(&b.edges[e], &b.edges[f], tol).map(|x| (x.0, i, f, x.1))).min_by(|x, y| x.0.total_cmp(&y.0));
        let Some((far, i, f, same)) = best else {
            list.push(e);
            continue;
        };
        list.swap_remove(i);
        let (face, w, j) = u[e][0];
        let x = &mut b.faces[face].wires[w][j];
        *x = (f, x.1 == same);
        let t = b.edges[e].tol.max(far);
        b.edges[f].tol = b.edges[f].tol.max(t);
    }
}

/// Edges used once are divided where the end of another one lies on them.
fn divide(b: &mut GBrep, faces: &[usize], tol: f64) {
    let u = uses(b, faces);
    let free: Vec<usize> = (0..b.edges.len()).filter(|&e| u[e].len() == 1 && b.edges[e].curve.is_some()).collect();
    let mut vs: Vec<usize> = free.iter().flat_map(|&e| [b.edges[e].v0, b.edges[e].v1]).collect();
    vs.sort_unstable();
    vs.dedup();
    let mut parts: FxMap<usize, Vec<usize>> = FxMap::default();
    for &e in &free {
        let ed = b.edges[e].clone();
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for i in 0..=32 {
            let p = at(&ed, i as f64 / 32.0);
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        // What a curve can bulge out between the samples.
        let wide = tol + 0.1 * dist(lo, hi);
        let mut cuts: Vec<(f64, usize)> = Vec::new();
        for &v in &vs {
            let p = b.verts[v].p;
            if v == ed.v0 || v == ed.v1 || (0..3).any(|k| p[k] < lo[k] - wide || p[k] > hi[k] + wide) {
                continue;
            }
            let (Some(t), Some(c)) = (nearest(&ed, p), &ed.curve) else { continue };
            let q = c.at(t);
            if dist(q, p) <= tol && dist(q, b.verts[ed.v0].p) > tol && dist(q, b.verts[ed.v1].p) > tol {
                cuts.push((t, v));
            }
        }
        if cuts.is_empty() {
            continue;
        }
        cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
        let (mut t, mut v) = (ed.t0, ed.v0);
        let mut out = Vec::new();
        for (t1, v1) in cuts.into_iter().chain([(ed.t1, ed.v1)]) {
            if t1 > t {
                b.edges.push(GEdge { t0: t, t1, v0: v, v1, ..ed.clone() });
                out.push(b.edges.len() - 1);
                (t, v) = (t1, v1);
            }
        }
        parts.insert(e, out);
    }
    for &f in faces {
        for w in &mut b.faces[f].wires {
            if w.iter().any(|x| parts.contains_key(&x.0)) {
                *w = w.iter().flat_map(|&(e, fw)| match parts.get(&e) {
                    None => vec![(e, fw)],
                    Some(p) if fw => p.iter().map(|&x| (x, true)).collect(),
                    Some(p) => p.iter().rev().map(|&x| (x, false)).collect(),
                }).collect();
            }
        }
    }
}

/// The faces joined at the smallest tolerance up to `most` that leaves no edge open. Returns the
/// sets of faces that hang together.
pub(super) fn sew(b: &mut GBrep, faces: &[usize], most: f64) -> R<Vec<Vec<usize>>> {
    if open_edges(b, &uses(b, faces)) > 0 {
        let mut tol = most.min(1e-6);
        let mut left = usize::MAX;
        let best = loop {
            let mut g = b.clone();
            if !weld(&mut g, faces, tol) {
                break None;
            }
            pair(&mut g, faces, tol);
            if open_edges(&g, &uses(&g, faces)) > 0 {
                divide(&mut g, faces, tol);
                pair(&mut g, faces, tol);
            }
            left = open_edges(&g, &uses(&g, faces));
            if left == 0 {
                break Some(g);
            }
            if tol >= most {
                break None;
            }
            tol = (10.0 * tol).min(most);
        };
        *b = best.ok_or_else(|| if left == usize::MAX { "IGES: faces smaller than the tolerance".to_string() } else { format!("IGES: the surfaces do not close ({left} open edges)") })?;
    }
    // Faces round an edge belong together.
    let u = uses(b, faces);
    let mut shell: FxMap<usize, usize> = FxMap::default();
    let mut out: Vec<Vec<usize>> = Vec::new();
    for &f0 in faces {
        if shell.contains_key(&f0) {
            continue;
        }
        let mut list = vec![f0];
        shell.insert(f0, out.len());
        let mut i = 0;
        while i < list.len() {
            for &(e, _) in b.faces[list[i]].wires.iter().flatten() {
                for &(g, ..) in &u[e] {
                    if let std::collections::hash_map::Entry::Vacant(x) = shell.entry(g) {
                        x.insert(out.len());
                        list.push(g);
                    }
                }
            }
            i += 1;
        }
        out.push(list);
    }
    Ok(out)
}

/// Turns the faces of a shell so that both faces at an edge run along it in opposite directions.
/// The first keeps its side.
pub(super) fn orient(b: &mut GBrep, shell: &[usize]) -> R<()> {
    let u = uses(b, shell);
    let mut rev: FxMap<usize, bool> = FxMap::default();
    let mut list = vec![shell[0]];
    rev.insert(shell[0], b.faces[shell[0]].rev);
    let mut i = 0;
    while i < list.len() {
        let f = list[i];
        for &(e, fw) in b.faces[f].wires.iter().flatten() {
            for &(g, w, j) in &u[e] {
                let other = b.faces[g].wires[w][j].1;
                if g == f {
                    continue;
                }
                let want = (fw != rev[&f]) == other;
                match rev.get(&g) {
                    None => {
                        rev.insert(g, want);
                        list.push(g);
                    }
                    Some(&r) if r != want => return Err("IGES: faces that have no common outside".into()),
                    _ => {}
                }
            }
        }
        i += 1;
    }
    for (f, r) in rev {
        b.faces[f].rev = r;
    }
    Ok(())
}
