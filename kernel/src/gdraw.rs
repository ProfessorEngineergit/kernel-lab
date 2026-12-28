//! Lines for drawings: where a plane cuts a solid, and the solid seen from a direction, its edges
//! and outlines sorted into what is seen and what is behind.

use crate::bvh::Bvh;
use crate::gbrep::*;
use crate::geom::*;
use crate::tess::Mesh;

type R<T> = Result<T, String>;
pub type Lines = Vec<Vec<P3>>;

/// Points along a curve that keep within `sag` of it and turn by at most `ang` from one to the next.
pub fn along(c: &Curve, t0: f64, t1: f64, sag: f64, ang: f64) -> Vec<P3> {
    if let Curve::Line { .. } = c {
        return vec![c.at(t0), c.at(t1)];
    }
    let mut ts = vec![t0];
    if let Curve::Nurbs(n) = c {
        ts.extend(n.kn.distinct().0.into_iter().filter(|&k| k > t0.min(t1) && k < t0.max(t1)));
        if t1 < t0 {
            ts[1..].reverse();
        }
    } else {
        let n = ((t1 - t0).abs() / 1.0).ceil() as usize;
        ts.extend((1..n).map(|k| t0 + (t1 - t0) * k as f64 / n as f64));
    }
    ts.push(t1);
    let mut out = vec![c.at(t0)];
    for w in ts.windows(2) {
        let mut todo = vec![(w[0], w[1], 0)];
        while let Some((a, b, d)) = todo.pop() {
            let m = 0.5 * (a + b);
            let (p, q, x) = (c.at(a), c.at(b), c.at(m));
            let chord = sub(q, p);
            let l = len(chord);
            let off = if l > 0.0 { len(cross(sub(x, p), chord)) / l } else { dist(x, p) };
            let h = 1e-6 * (b - a);
            let turn = dot(unit(c.d1(a + h).1), unit(c.d1(b - h).1)).clamp(-1.0, 1.0).acos();
            if d < 14 && (off > sag || turn > ang) {
                todo.push((m, b, d + 1));
                todo.push((a, m, d + 1));
            } else {
                out.push(q);
            }
        }
    }
    out
}

/// The curves in which the plane through o with normal n cuts the solid. Where a face lies in
/// the plane its boundary counts as cut.
pub fn section(g: &GBrep, o: P3, n: P3, sag: f64, ang: f64) -> R<Lines> {
    let mut out = Vec::new();
    for s in 0..g.solids.len().max(1) {
        let part;
        let one = if g.solids.len() > 1 { part = solids(g, &[s]); &part } else { g };
        let b = crate::gextent::bounds(one);
        let corner = |k: usize| [[b.lo, b.hi][k & 1][0], [b.lo, b.hi][k >> 1 & 1][1], [b.lo, b.hi][k >> 2][2]];
        let r = (0..8).map(|k| dot(sub(corner(k), o), n)).fold((f64::INFINITY, f64::NEG_INFINITY), |m, x| (m.0.min(x), m.1.max(x)));
        let tol = 1e-7f64.max(1e-9 * dist(b.lo, b.hi));
        if r.0 > tol || r.1 < -tol {
            continue;
        }
        let cut = crate::gsplit::split_with_origins(one, o, n);
        match cut {
            Ok((below, above, from)) if !below.faces.is_empty() && !above.faces.is_empty() => {
                for (f, _) in below.faces.iter().zip(&from).filter(|x| x.1.is_none()) {
                    face_lines(&below, f, sag, ang, &mut out);
                }
            }
            r => {
                let flat = |f: &&GFace| matches!(&f.surf, Surface::Plane(a) if len(cross(a.z, n)) < 1e-9 && dot(sub(a.o, o), n).abs() < tol);
                let before = out.len();
                one.faces.iter().filter(flat).for_each(|f| face_lines(one, f, sag, ang, &mut out));
                if let (Err(e), true) = (r, out.len() == before) {
                    return Err(e);
                }
            }
        }
    }
    Ok(out)
}

fn face_lines(g: &GBrep, f: &GFace, sag: f64, ang: f64, out: &mut Lines) {
    for &(e, _) in f.wires.iter().flatten() {
        if let Some(c) = &g.edges[e].curve {
            out.push(along(c, g.edges[e].t0, g.edges[e].t1, sag, ang));
        }
    }
}

/// The solid seen from far along the unit direction `eye`: seen lines, then hidden ones.
pub fn view(g: &GBrep, eye: P3, sag: f64) -> R<[Lines; 2]> {
    let (lo, hi) = crate::gprim::bbox(g);
    let scale = dist(lo, hi);
    let mesh = crate::tess::tessellate_labeled(g, (1e-3 * scale).min(4.0 * sag).max(1e-4 * scale), 0.15, f64::INFINITY, None)?;
    let scene = Scene::new(g, &mesh, eye, scale);
    let mut out = [Vec::new(), Vec::new()];
    let mut sides = vec![Vec::new(); g.edges.len()];
    for (fi, f) in g.faces.iter().enumerate() {
        f.wires.iter().flatten().for_each(|&(e, _)| sides[e].push(fi));
    }
    for (e, ed) in g.edges.iter().enumerate() {
        let (Some(c), [a, b]) = (&ed.curve, sides[e].as_slice()) else { continue };
        // A seam is no line of the solid; an edge seen end-on is a point.
        if a == b || matches!(c, Curve::Line { d, .. } if len(cross(*d, eye)) < 1e-9) {
            continue;
        }
        let fs = [*a, *b];
        scene.sort(&along(c, ed.t0, ed.t1, sag, 0.2), &|p| scene.shown(p, &fs), &mut out);
    }
    for (f, line) in scene.outlines(sag) {
        scene.sort(&line, &|p| scene.shown(p, &[f]), &mut out);
    }
    Ok(out)
}

struct Scene<'a> {
    g: &'a GBrep,
    m: &'a Mesh,
    eye: P3,
    /// A frame across the view.
    x: P3,
    y: P3,
    tree: Bvh,
    scale: f64,
}

impl<'a> Scene<'a> {
    fn new(g: &'a GBrep, m: &'a Mesh, eye: P3, scale: f64) -> Scene<'a> {
        let ax = Ax::new([0.0; 3], eye, None);
        // Boxes across the view, all depths alike.
        let boxes: Vec<(P3, P3)> = m.idx.chunks(3).map(|t| {
            let p = [0, 1, 2].map(|k| m.pos[t[k] as usize]).map(|p| [dot(p, ax.x), dot(p, ax.y), dot(p, eye)]);
            (std::array::from_fn(|k| p[0][k].min(p[1][k]).min(p[2][k])), std::array::from_fn(|k| p[0][k].max(p[1][k]).max(p[2][k])))
        }).collect();
        let tree = Bvh::new(&boxes, |_| true);
        Scene { g, m, eye, x: ax.x, y: ax.y, tree, scale }
    }

    /// Whether nothing of the solid stands between p, on the faces `on`, and the viewer.
    fn shown(&self, p: P3, on: &[usize]) -> bool {
        if on.iter().any(|&f| self.behind_own(p, f, on)) {
            return false;
        }
        let q = [dot(p, self.x), dot(p, self.y), dot(p, self.eye)];
        let mut hits = Vec::new();
        self.tree.query([q[0], q[1], q[2]], [q[0], q[1], f64::INFINITY], &mut hits);
        !hits.iter().any(|&t| {
            let f = self.m.tri_face[t as usize] as usize;
            let own = on.contains(&f);
            if own && matches!(self.g.faces[f].surf, Surface::Plane(_)) {
                return false;
            }
            let c = [0, 1, 2].map(|k| self.m.pos[self.m.idx[3 * t as usize + k] as usize]);
            let u = c.map(|c| [dot(c, self.x) - q[0], dot(c, self.y) - q[1]]);
            let area = |a: P2, b: P2| a[0] * b[1] - a[1] * b[0];
            let w = [area(u[1], u[2]), area(u[2], u[0]), area(u[0], u[1])];
            let sum = w[0] + w[1] + w[2];
            // Strictly inside: a line along another face's rim is not behind that face.
            if sum == 0.0 || w.iter().any(|x| x / sum < 1e-6) {
                return false;
            }
            let h = (0..3).map(|k| w[k] / sum * dot(c[k], self.eye)).sum::<f64>() - q[2];
            h > if own { 2e-2 * self.scale } else { 2e-3 * self.scale.min(1.0).max(1e-3 * self.scale) }
        })
    }

    /// Whether the way to the viewer starts into the solid at p.
    fn behind_own(&self, p: P3, f: usize, on: &[usize]) -> bool {
        let out = |f: usize, p: P3| crate::gshell::n_out(&self.g.faces[f], p, None);
        let n = unit(out(f, p));
        let up = dot(n, self.eye);
        // On an outline the surface bends towards the viewer or away.
        let bends = || {
            let h = 1e-3 * self.scale;
            let s = &self.g.faces[f].surf;
            // The line is made of chords: from the place on the surface, not from inside it.
            let on = |q: P3| { let uv = s.invert(q, None); s.at(uv[0], uv[1]) };
            let q = madd(on(p), self.eye, h);
            dot(sub(q, on(q)), n) < -1e-3 * h
        };
        if on.len() == 1 {
            return bends();
        }
        let other = if on[0] == f { on[1] } else { on[0] };
        let m = unit(out(other, p));
        let across = dot(m, self.eye);
        // An edge along which one surface runs on into the next, seen from beside: an outline too.
        if up.abs().max(across.abs()) < 1e-6 && dot(n, m) > 1.0 - 1e-9 {
            return bends();
        }
        // Seen between two faces: outside both where they make a ridge, outside either in a valley.
        let ridge = self.ridge(p, f, n, other, m);
        const FLAT: f64 = 1e-9;
        if ridge { up.max(across) < FLAT && up.min(across) < -FLAT } else { up < -FLAT || across < -FLAT }
    }

    /// Whether the two faces make a ridge at p.
    fn ridge(&self, p: P3, f: usize, n: P3, other: usize, m: P3) -> bool {
        // Into the face, square to the edge between them.
        for &(e, fw) in self.g.faces[f].wires.iter().flatten() {
            let ed = &self.g.edges[e];
            if !self.g.faces[other].wires.iter().flatten().any(|u| u.0 == e) {
                continue;
            }
            let Some(c) = &ed.curve else { continue };
            let mid = |k: usize| ed.t0 + (ed.t1 - ed.t0) * k as f64 / 16.0;
            let k = (0..=16).min_by(|&i, &j| dist(c.at(mid(i)), p).total_cmp(&dist(c.at(mid(j)), p))).unwrap();
            let t = c.d1(mid(k)).1;
            let t = if fw != self.g.faces[f].rev { t } else { mul(t, -1.0) };
            let into = cross(n, t);
            return dot(into, m) <= 0.0;
        }
        true
    }

    /// Puts the parts of a line where they belong; a change is found by halving.
    fn sort(&self, line: &[P3], shown: &dyn Fn(P3) -> bool, out: &mut [Lines; 2]) {
        let n = line.windows(2).map(|w| dist(w[0], w[1])).sum::<f64>();
        let step = (0.01 * self.scale).min(0.125 * n).max(1e-9 * self.scale);
        // Places between the line's own points, never at its ends, where other faces begin.
        let mut run: Vec<P3> = vec![line[0]];
        let mut last: Option<(P3, bool)> = None;
        for w in line.windows(2) {
            let l = dist(w[0], w[1]);
            let k = (l / step).ceil().max(1.0) as usize;
            for i in 0..k {
                let p = madd(w[0], sub(w[1], w[0]), (i as f64 + 0.5) / k as f64);
                let s = shown(p);
                if let Some((q, was)) = last {
                    if was != s {
                        let (mut a, mut b) = (q, p);
                        for _ in 0..30 {
                            let m = mul(add(a, b), 0.5);
                            if shown(m) == was { a = m } else { b = m }
                        }
                        let m = mul(add(a, b), 0.5);
                        // A corner of the line between the two places stays in the part before.
                        if i == 0 && dist(w[0], q) < dist(m, q) {
                            run.push(w[0]);
                        }
                        run.push(m);
                        out[usize::from(!was)].push(std::mem::replace(&mut run, vec![m]));
                    }
                }
                last = Some((p, s));
            }
            run.push(w[1]);
        }
        let s = last.is_none_or(|x| x.1);
        run.dedup_by(|a, b| dist(*a, *b) < 1e-12 * self.scale);
        if run.len() > 1 {
            out[usize::from(!s)].push(run);
        }
    }

    /// Where curved faces turn away from the viewer, as lines on the exact surface.
    fn outlines(&self, sag: f64) -> Vec<(usize, Vec<P3>)> {
        let mut out = Vec::new();
        let mut from = 0;
        while from < self.m.tri_face.len() {
            let f = self.m.tri_face[from] as usize;
            let to = (from..self.m.tri_face.len()).find(|&t| self.m.tri_face[t] as usize != f).unwrap_or(self.m.tri_face.len());
            if !matches!(self.g.faces[f].surf, Surface::Plane(_)) {
                self.outline(f, from..to, sag, &mut out);
            }
            from = to;
        }
        out
    }

    fn outline(&self, f: usize, tris: std::ops::Range<usize>, sag: f64, out: &mut Vec<(usize, Vec<P3>)>) {
        let s = &self.g.faces[f].surf;
        let facing = |q: P2| {
            let n = s.normal(q[0], q[1]);
            let l = len(n);
            if l > 0.0 { dot(n, self.eye) / l } else { 0.0 }
        };
        // A crossing on every side of the triangles, found once from both.
        let mut ends: std::collections::HashMap<(u32, u32), P3> = Default::default();
        let mut segs: Vec<[(u32, u32); 2]> = Vec::new();
        // On the outline itself counts as facing away: an edge along it is a line already.
        let side = |x: f64| x > 1e-6;
        for t in tris {
            let id = [0, 1, 2].map(|k| self.m.idx[3 * t + k]);
            let uv = self.m.tri_uv[t];
            let h = uv.map(facing);
            let mut hit = Vec::new();
            for k in 0..3 {
                let l = (k + 1) % 3;
                if side(h[k]) == side(h[l]) {
                    continue;
                }
                let key = (id[k].min(id[l]), id[k].max(id[l]));
                ends.entry(key).or_insert_with(|| {
                    let (mut a, mut b) = if side(h[k]) { (uv[k], uv[l]) } else { (uv[l], uv[k]) };
                    for _ in 0..48 {
                        let m = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
                        if side(facing(m)) { a = m } else { b = m }
                    }
                    s.at(0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]))
                });
                hit.push(key);
            }
            if let [a, b] = hit[..] {
                segs.push([a, b]);
            }
        }
        let mut at: std::collections::HashMap<(u32, u32), Vec<usize>> = Default::default();
        for (i, s) in segs.iter().enumerate() {
            s.iter().for_each(|k| at.entry(*k).or_default().push(i));
        }
        let mut used = vec![false; segs.len()];
        // Open lines from their ends first, then closed ones.
        let open: Vec<usize> = (0..segs.len()).filter(|&i| segs[i].iter().any(|k| at[k].len() == 1)).chain(0..segs.len()).collect();
        for i in open {
            if used[i] {
                continue;
            }
            used[i] = true;
            let [mut a, mut b] = segs[i];
            if at[&b].len() == 1 && at[&a].len() != 1 {
                std::mem::swap(&mut a, &mut b);
            }
            let mut line = vec![ends[&a], ends[&b]];
            while let Some(&j) = at[&b].iter().find(|&&j| !used[j]) {
                used[j] = true;
                b = if segs[j][0] == b { segs[j][1] } else { segs[j][0] };
                line.push(ends[&b]);
            }
            let line = thinned(&bent(s, &line, 0.1 * sag), 0.1 * sag);
            // Along an edge of the face the outline is drawn already.
            let edge = |p: P3| self.g.faces[f].wires.iter().flatten().any(|&(e, _)| {
                let ed = &self.g.edges[e];
                ed.curve.as_ref().is_some_and(|c| match c {
                    Curve::Line { p: o, d } => len(cross(sub(p, *o), *d)) < 1e-6 * self.scale,
                    _ => false,
                }) && self.g.faces[f].wires.iter().flatten().filter(|u| u.0 == e).count() == 1
            });
            if line.len() > 1 && !line.iter().all(|p| edge(*p)) {
                out.push((f, line));
            }
        }
    }
}

/// The line with places on the surface between its points until its chords keep within d of it.
fn bent(s: &Surface, l: &[P3], d: f64) -> Vec<P3> {
    let mut out = vec![l[0]];
    for w in l.windows(2) {
        let mut todo = vec![(w[1], 0)];
        while let Some(&(b, deep)) = todo.last() {
            let a = out[out.len() - 1];
            let m = mul(add(a, b), 0.5);
            let uv = s.invert(m, None);
            let p = s.at(uv[0], uv[1]);
            let off = dist(p, m);
            if deep < 6 && off > d && off < 0.25 * dist(a, b) {
                todo.push((p, deep + 1));
                let n = todo.len();
                todo[n - 2].1 = deep + 1;
            } else {
                out.push(b);
                todo.pop();
            }
        }
    }
    out
}

/// The line without points that the ones around them stand for within d.
fn thinned(l: &[P3], d: f64) -> Vec<P3> {
    let mut keep = vec![false; l.len()];
    keep[0] = true;
    keep[l.len() - 1] = true;
    let mut todo = vec![(0, l.len() - 1)];
    while let Some((a, b)) = todo.pop() {
        let c = sub(l[b], l[a]);
        let n = len(c);
        let off = |i: usize| if n > 0.0 { len(cross(sub(l[i], l[a]), c)) / n } else { dist(l[i], l[a]) };
        if let Some(i) = (a + 1..b).max_by(|&i, &j| off(i).total_cmp(&off(j))).filter(|&i| off(i) > d) {
            keep[i] = true;
            todo.extend([(a, i), (i, b)]);
        }
    }
    l.iter().zip(keep).filter(|x| x.1).map(|x| *x.0).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gprim::*;

    fn total(l: &Lines) -> f64 { l.iter().flat_map(|l| l.windows(2)).map(|w| dist(w[0], w[1])).sum() }

    #[test]
    fn a_box_and_a_rod_seen() {
        let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
        let b = box_brep([0.0; 3], x, y, z, [10.0, 20.0, 30.0]);
        let [seen, hidden] = view(&b, unit([1.0, -1.0, 1.0]), 0.01).unwrap();
        // Three edges run into the one corner that is not seen.
        assert_eq!((seen.len(), hidden.len()), (9, 3));
        assert!((total(&hidden) - 60.0).abs() < 1e-9);
        let c = cylinder_brep([0.0; 3], z, x, 5.0, 10.0);
        let [seen, hidden] = view(&c, [0.0, -1.0, 0.0], 0.001).unwrap();
        // Two outlines, and the near halves of both rims.
        let pi = std::f64::consts::PI;
        assert!((total(&seen) - 20.0 - 10.0 * pi).abs() < 0.1, "{}", total(&seen));
        assert!((total(&hidden) - 10.0 * pi).abs() < 0.1, "{}", total(&hidden));
        let s = section(&c, [0.0, 0.0, 4.0], z, 0.001, 0.1).unwrap();
        assert!((total(&s) - 10.0 * pi).abs() < 0.02);
        assert!((total(&section(&b, [0.0; 3], z, 0.01, 0.1).unwrap()) - 60.0).abs() < 1e-9);
    }

    /// Its one vertex has no size, and the steps along a line were a part of that size: no end to them.
    #[test]
    fn a_ring_seen() {
        let t = torus_brep(Ax::new([0.0; 3], [0.0, 0.0, 1.0], None), 15.0, 4.0);
        let pi = std::f64::consts::PI;
        let [seen, hidden] = view(&t, [0.0, 0.0, 1.0], 0.001).unwrap();
        assert_eq!((seen.len(), hidden.len()), (2, 0));
        assert!((total(&seen) - 2.0 * pi * (19.0 + 11.0)).abs() < 0.01, "{}", total(&seen));
        // From the side: the rings on top and below, the outer halves of the tube, and behind them the inner halves.
        let [seen, hidden] = view(&t, [0.0, -1.0, 0.0], 0.001).unwrap();
        assert!((total(&seen) - 68.0 * pi).abs() < 1.0, "{}", total(&seen));
        assert!((total(&hidden) - 8.0 * pi).abs() < 1.0, "{}", total(&hidden));
        // A ball is one circle from everywhere.
        let [seen, hidden] = view(&sphere_brep([1.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 9.0), unit([1.0, 2.0, 3.0]), 0.001).unwrap();
        assert!((total(&seen) - 18.0 * pi).abs() < 0.05 && hidden.is_empty(), "{} {}", total(&seen), total(&hidden));
    }
}
