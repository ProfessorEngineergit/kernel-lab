//! Turns a soup of planar faces into a B-rep: weld vertices, split edges at T-junctions, pair
//! half-edges, group into shells; and writes OCCT's BREP text so the bench can check it.

use crate::poly::{dot, sub, Face, Solid, P3};
use crate::fxhash::FxMap as HashMap;
use std::fmt::Write;

pub struct Brep {
    pub verts: Vec<P3>,
    /// Faces: plane and loops of vertex indices.
    pub faces: Vec<(P3, f64, Vec<Vec<u32>>)>,
    /// Faces of each shell.
    pub shells: Vec<Vec<usize>>,
}

fn signed_area(l: &[P3], n: P3) -> f64 {
    let mut a = [0.0; 3];
    for i in 0..l.len() {
        let p = l[i];
        let q = l[(i + 1) % l.len()];
        a[0] += p[1] * q[2] - p[2] * q[1];
        a[1] += p[2] * q[0] - p[0] * q[2];
        a[2] += p[0] * q[1] - p[1] * q[0];
    }
    dot(a, n) / 2.0
}

/// Whether vertex v, in the plane of the loop with normal n, lies inside it.
fn inside(l: &[u32], v: u32, n: P3, verts: &[P3]) -> bool {
    let k = (0..3).max_by(|&i, &j| n[i].abs().total_cmp(&n[j].abs())).unwrap();
    let (x, y) = ((k + 1) % 3, (k + 2) % 3);
    let p = verts[v as usize];
    let mut c = false;
    for i in 0..l.len() {
        let (a, b) = (verts[l[i] as usize], verts[l[(i + 1) % l.len()] as usize]);
        if (a[y] > p[y]) != (b[y] > p[y]) && p[x] < a[x] + (p[y] - a[y]) / (b[y] - a[y]) * (b[x] - a[x]) {
            c = !c;
        }
    }
    c
}

pub fn assemble(faces: &[Face]) -> Result<Brep, String> {
    // Size and weld tolerance.
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for f in faces {
        for l in &f.loops {
            for p in l {
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
        }
    }
    let size = (0..3).map(|k| hi[k] - lo[k]).fold(0.0, f64::max).max(1e-300);
    let tol = (1e-9 * size).max(5e-8);
    let cell = tol * 4.0;
    let ckey = |p: P3| ((p[0] / cell).floor() as i64, (p[1] / cell).floor() as i64, (p[2] / cell).floor() as i64);
    let mut grid: HashMap<(i64, i64, i64), Vec<u32>> = HashMap::default();
    let mut verts: Vec<P3> = Vec::new();
    let mut weld = |p: P3, verts: &mut Vec<P3>| -> u32 {
        let (x, y, z) = ckey(p);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(v) = grid.get(&(x + dx, y + dy, z + dz)) {
                        for &i in v {
                            let q = verts[i as usize];
                            let d = sub(p, q);
                            if dot(d, d) <= tol * tol {
                                return i;
                            }
                        }
                    }
                }
            }
        }
        let i = verts.len() as u32;
        verts.push(p);
        grid.entry((x, y, z)).or_default().push(i);
        i
    };
    // Normalise loop orientation (outer CCW about n, holes CW) and weld.
    let mut fl: Vec<(P3, f64, Vec<Vec<u32>>)> = Vec::new();
    for f in faces {
        let mut loops: Vec<Vec<P3>> = f.loops.clone();
        if loops.is_empty() {
            continue;
        }
        // Outer = largest |area|.
        let areas: Vec<f64> = loops.iter().map(|l| signed_area(l, f.n)).collect();
        let outer = (0..loops.len()).max_by(|&i, &j| areas[i].abs().partial_cmp(&areas[j].abs()).unwrap()).unwrap();
        loops.swap(0, outer);
        let mut wl = Vec::new();
        for (i, l) in loops.iter_mut().enumerate() {
            let a = signed_area(l, f.n);
            if (i == 0) != (a > 0.0) {
                l.reverse();
            }
            let mut idx: Vec<u32> = l.iter().map(|p| weld(*p, &mut verts)).collect();
            idx.dedup();
            while idx.len() > 1 && idx.first() == idx.last() {
                idx.pop();
            }
            if idx.len() >= 3 {
                wl.push(idx);
            }
        }
        if !wl.is_empty() {
            fl.push((f.n, f.d, wl));
        }
    }
    // T-junctions: insert vertices lying on an edge's interior. Candidates come from the vertices
    // sorted along the axis in which the edge is shortest.
    let mut by: [Vec<u32>; 3] = [(0..verts.len() as u32).collect(), Vec::new(), Vec::new()];
    by[1] = by[0].clone();
    by[2] = by[0].clone();
    for k in 0..3 {
        by[k].sort_by(|&i, &j| verts[i as usize][k].total_cmp(&verts[j as usize][k]));
    }
    let keys: [Vec<f64>; 3] = std::array::from_fn(|k| by[k].iter().map(|&i| verts[i as usize][k]).collect());
    let mut hits: Vec<(f64, u32)> = Vec::new();
    for (_, _, loops) in fl.iter_mut() {
        for l in loops.iter_mut() {
            let mut out = Vec::with_capacity(l.len());
            for i in 0..l.len() {
                let a = l[i];
                let b = l[(i + 1) % l.len()];
                out.push(a);
                let pa = verts[a as usize];
                let pb = verts[b as usize];
                let ab = sub(pb, pa);
                let len2 = dot(ab, ab);
                let k = (0..3).min_by(|&i, &j| ab[i].abs().total_cmp(&ab[j].abs())).unwrap();
                let (lo, hi) = (pa[k].min(pb[k]) - 2.0 * tol, pa[k].max(pb[k]) + 2.0 * tol);
                let s0 = keys[k].partition_point(|&x| x < lo);
                let s1 = keys[k].partition_point(|&x| x <= hi);
                hits.clear();
                for &v in &by[k][s0..s1] {
                    if v == a || v == b {
                        continue;
                    }
                    let ap = sub(verts[v as usize], pa);
                    let t = dot(ap, ab) / len2;
                    if t <= 0.0 || t >= 1.0 {
                        continue;
                    }
                    let perp = sub(ap, crate::poly::mul(ab, t));
                    if dot(perp, perp) <= tol * tol * 4.0 {
                        hits.push((t, v));
                    }
                }
                hits.sort_by(|p, q| p.0.partial_cmp(&q.0).unwrap());
                hits.dedup_by_key(|h| h.1);
                out.extend(hits.iter().map(|h| h.1));
            }
            *l = out;
        }
    }
    // A boundary that comes to a vertex twice: a hole that touches the outline (or another hole)
    // there is a boundary of its own.
    let mut more = Vec::new();
    for (n, d, loops) in fl.iter_mut() {
        let twice = |l: &[u32]| (0..l.len()).flat_map(|i| (i + 1..l.len()).map(move |j| (i, j))).find(|&(i, j)| l[i] == l[j]);
        if loops.iter().all(|l| twice(l).is_none()) {
            continue;
        }
        let mut parts: Vec<(bool, Vec<u32>)> = Vec::new();
        let mut todo: Vec<(bool, Vec<u32>)> = loops.iter().enumerate().map(|(i, l)| (i == 0, l.clone())).collect();
        while let Some((outer, l)) = todo.pop() {
            match twice(&l) {
                Some((i, j)) => {
                    todo.push((outer, l[i..j].to_vec()));
                    todo.push((outer, l[j..].iter().chain(&l[..i]).copied().collect()));
                }
                None => parts.push((outer, l)),
            }
        }
        let area = |l: &[u32]| signed_area(&l.iter().map(|&v| verts[v as usize]).collect::<Vec<_>>(), *n);
        // Outlines that touch in a vertex are faces of their own, each with the holes in it.
        let (out, holes): (Vec<_>, Vec<_>) = parts.into_iter().map(|p| p.1).partition(|p| area(p) > 0.0);
        let mut made: Vec<Vec<Vec<u32>>> = out.into_iter().map(|l| vec![l]).collect();
        let fits = holes.into_iter().all(|h| {
            if made.len() > 1 {
                // By a corner of the hole that is none of the outline's.
                let k = (0..made.len()).filter(|&k| h.iter().find(|v| !made[k][0].contains(v)).is_some_and(|&v| inside(&made[k][0], v, *n, &verts))).min_by(|&i, &j| area(&made[i][0]).total_cmp(&area(&made[j][0])));
                let Some(k) = k else { return false };
                made[k].push(h);
            } else if let Some(m) = made.first_mut() {
                m.push(h);
            }
            true
        });
        if fits && !made.is_empty() {
            *loops = made.remove(0);
            more.extend(made.into_iter().map(|m| (*n, *d, m)));
        }
    }
    fl.append(&mut more);
    // Pair half-edges. Where more than two faces meet at an edge (solids touching along it), go
    // round the edge and pair each face with the next one across the material between them.
    let mut he: HashMap<(u32, u32), Vec<(usize, bool)>> = HashMap::default();
    for (fi, (_, _, loops)) in fl.iter().enumerate() {
        for l in loops {
            for i in 0..l.len() {
                let (a, b) = (l[i], l[(i + 1) % l.len()]);
                he.entry((a.min(b), a.max(b))).or_default().push((fi, a < b));
            }
        }
    }
    let mut parent: Vec<usize> = (0..fl.len()).collect();
    fn find(p: &mut Vec<usize>, mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    for (&(a, b), uses) in &he {
        let fwd = uses.iter().filter(|u| u.1).count();
        if fwd * 2 != uses.len() {
            return Err(format!("open edge {:?} -> {:?}", verts[a as usize], verts[b as usize]));
        }
        if uses.len() == 2 {
            let (x, y) = (find(&mut parent, uses[0].0), find(&mut parent, uses[1].0));
            parent[x] = y;
            continue;
        }
        let e = crate::poly::unit(sub(verts[b as usize], verts[a as usize]));
        let helper = if e[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let x0 = crate::poly::unit(crate::poly::cross(helper, e));
        let y0 = crate::poly::cross(e, x0);
        let mut ang: Vec<(f64, usize, bool)> = uses
            .iter()
            .map(|&(fi, f)| {
                let n = fl[fi].0;
                let w = crate::poly::cross(n, if f { e } else { crate::poly::mul(e, -1.0) });
                (dot(w, y0).atan2(dot(w, x0)), fi, f)
            })
            .collect();
        // Coincident faces (equal angle): the one with material behind (forward) comes first.
        ang.sort_by(|p, q| p.0.partial_cmp(&q.0).unwrap().then(q.2.cmp(&p.2)));
        let k = ang.len();
        for i in 0..k {
            if !ang[i].2 {
                let j = (i + 1) % k;
                if !ang[j].2 {
                    return Err(format!("non-manifold edge {:?} -> {:?}: {:?}", verts[a as usize], verts[b as usize], ang.iter().map(|x| (x.0, fl[x.1].0, x.2)).collect::<Vec<_>>()));
                }
                let (x, y) = (find(&mut parent, ang[i].1), find(&mut parent, ang[j].1));
                parent[x] = y;
            }
        }
    }
    let mut shells: HashMap<usize, Vec<usize>> = HashMap::default();
    for i in 0..fl.len() {
        let r = find(&mut parent, i);
        shells.entry(r).or_default().push(i);
    }
    let mut shells: Vec<Vec<usize>> = shells.into_values().collect();
    shells.sort();
    Ok(Brep { verts, faces: fl, shells })
}

impl Brep {
    /// Whether more than two faces of one shell meet in some edge.
    pub fn shares_edges(&self) -> bool {
        self.shells.iter().any(|sh| {
            let mut uses: HashMap<(u32, u32), u32> = HashMap::default();
            let edges = sh.iter().flat_map(|&f| &self.faces[f].2).flat_map(|l| (0..l.len()).map(|i| (l[i], l[(i + 1) % l.len()])));
            for (a, b) in edges {
                *uses.entry((a.min(b), a.max(b))).or_default() += 1;
            }
            uses.values().any(|&n| n > 2)
        })
    }

    /// Back to face lists, one solid per shell (void shells are not handled yet).
    pub fn solids(&self) -> Vec<Solid> {
        self.shells
            .iter()
            .map(|sh| Solid {
                faces: sh
                    .iter()
                    .map(|&fi| {
                        let (n, d, loops) = &self.faces[fi];
                        Face { n: *n, d: *d, loops: loops.iter().map(|l| l.iter().map(|&v| self.verts[v as usize]).collect()).collect() }
                    })
                    .collect(),
            })
            .collect()
    }

    /// OCCT BREP text ("CASCADE Topology V1"): vertices, line edges, planar faces, shells, solids.
    pub fn to_occt(&self) -> String {
        // Edges: one per unordered vertex pair.
        let mut shell_of = vec![0usize; self.faces.len()];
        for (si, sh) in self.shells.iter().enumerate() {
            for &f in sh {
                shell_of[f] = si;
            }
        }
        let mut edge_id: HashMap<(u32, u32, usize), usize> = HashMap::default();
        let mut edges: Vec<(u32, u32)> = Vec::new();
        for (fi, (_, _, loops)) in self.faces.iter().enumerate() {
            for l in loops {
                for i in 0..l.len() {
                    let (a, b) = (l[i], l[(i + 1) % l.len()]);
                    let k = (a.min(b), a.max(b), shell_of[fi]);
                    edge_id.entry(k).or_insert_with(|| {
                        edges.push((k.0, k.1));
                        edges.len() - 1
                    });
                }
            }
        }
        let nv = self.verts.len();
        let ne = edges.len();
        let nw: usize = self.faces.iter().map(|f| f.2.len()).sum();
        let nf = self.faces.len();
        let ns = self.shells.len();
        // TShape numbering: written in order; reference number = total - position.
        // Order: vertices, edges, wires, faces, shells, solids, compound.
        let total = nv + ne + nw + nf + 2 * ns + 1;
        let vref = |i: usize| total - i;
        let eref = |i: usize| total - (nv + i);
        let wbase = nv + ne;
        let fbase = wbase + nw;
        let sbase = fbase + nf;
        let mut s = String::new();
        s.push_str("CASCADE Topology V1, (c) Matra-Datavision\nLocations 0\nCurve2ds 0\n");
        let _ = writeln!(s, "Curves {}", ne);
        for &(a, b) in &edges {
            let p = self.verts[a as usize];
            let q = self.verts[b as usize];
            let d = sub(q, p);
            let l = dot(d, d).sqrt();
            let _ = writeln!(s, "1 {:e} {:e} {:e} {:e} {:e} {:e}", p[0], p[1], p[2], d[0] / l, d[1] / l, d[2] / l);
        }
        s.push_str("Polygon3D 0\nPolygonOnTriangulations 0\n");
        let _ = writeln!(s, "Surfaces {}", nf);
        for (n, d, _) in &self.faces {
            let o = crate::poly::mul(*n, -d);
            let helper = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
            let x = crate::poly::unit(crate::poly::cross(helper, *n));
            let y = crate::poly::cross(*n, x);
            let _ = writeln!(s, "1 {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {:e}", o[0], o[1], o[2], n[0], n[1], n[2], x[0], x[1], x[2], y[0], y[1], y[2]);
        }
        s.push_str("Triangulations 0\n\n");
        let _ = writeln!(s, "TShapes {}", total);
        for p in &self.verts {
            let _ = write!(s, "Ve\n1e-07\n{:e} {:e} {:e}\n0 0\n\n0101101\n*\n", p[0], p[1], p[2]);
        }
        for (i, &(a, b)) in edges.iter().enumerate() {
            let pa = self.verts[a as usize];
            let pb = self.verts[b as usize];
            let l = dot(sub(pb, pa), sub(pb, pa)).sqrt();
            let _ = write!(s, "Ed\n 1e-07 1 1 0\n1  {} 0 0 {:e}\n0\n\n0101000\n+{} 0 -{} 0 *\n", i + 1, l, vref(a as usize), vref(b as usize));
        }
        let mut wire_refs: Vec<Vec<usize>> = Vec::new();
        let mut wi = 0;
        for (fi, (_, _, loops)) in self.faces.iter().enumerate() {
            let mut refs = Vec::new();
            for l in loops {
                s.push_str("Wi\n\n0101100\n");
                for i in 0..l.len() {
                    let (a, b) = (l[i], l[(i + 1) % l.len()]);
                    let e = edge_id[&(a.min(b), a.max(b), shell_of[fi])];
                    let _ = write!(s, "{}{} 0 ", if a < b { '+' } else { '-' }, eref(e));
                }
                s.push_str("*\n");
                refs.push(total - (wbase + wi));
                wi += 1;
            }
            wire_refs.push(refs);
        }
        for (fi, _) in self.faces.iter().enumerate() {
            let _ = write!(s, "Fa\n0  1e-07 {} 0\n\n0111000\n", fi + 1);
            for r in &wire_refs[fi] {
                let _ = write!(s, "+{} 0 ", r);
            }
            s.push_str("*\n");
        }
        for sh in &self.shells {
            s.push_str("Sh\n\n0101100\n");
            for &fi in sh {
                let _ = write!(s, "+{} 0 ", total - (fbase + fi));
            }
            s.push_str("*\n");
        }
        for (i, _) in self.shells.iter().enumerate() {
            let _ = write!(s, "So\n\n1100000\n+{} 0 *\n", total - (sbase + i));
        }
        s.push_str("Co\n\n1100000\n");
        for i in 0..ns {
            let _ = write!(s, "+{} 0 ", total - (sbase + ns + i));
        }
        s.push_str("*\n\n+1 0\n");
        s
    }
}
