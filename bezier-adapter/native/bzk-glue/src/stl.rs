//! Closed STL shells. Shared vertices must coincide exactly.
//! Use facet winding, since STL normals can be zero or stale.
use bzk::gbrep::*;
use bzk::geom::*;
use std::collections::BTreeMap;

const BAD: &str = "expected closed STL shells with consistent winding";
const TOL: f64 = 1e-7;
type Tri = [usize; 3];

#[derive(Default)]
struct Soup {
    ids: BTreeMap<[u64; 3], usize>,
    points: Vec<P3>,
    triangles: Vec<Tri>,
}

impl Soup {
    fn push(&mut self, points: [P3; 3]) -> Result<(), String> {
        if !points.iter().flatten().all(|v| v.is_finite()) {
            return Err(BAD.into());
        }
        let ids = points.map(|p| {
            let key = p.map(|v| if v == 0. { 0 } else { v.to_bits() });
            *self.ids.entry(key).or_insert_with(|| {
                self.points.push(p);
                self.points.len() - 1
            })
        });
        self.triangles.push(ids);
        Ok(())
    }
}

pub(super) fn read(bytes: &[u8]) -> Result<GBrep, String> {
    let mut soup = Soup::default();
    if bytes.len() >= 84
        && (bytes.len() - 84) % 50 == 0
        && u32::from_le_bytes(bytes[80..84].try_into().unwrap()) as usize == (bytes.len() - 84) / 50
    {
        for facet in bytes[84..].chunks_exact(50) {
            let point = |i: usize| {
                std::array::from_fn(|k| {
                    let j = 12 + i * 12 + k * 4;
                    f32::from_le_bytes(facet[j..j + 4].try_into().unwrap()) as f64
                })
            };
            soup.push([point(0), point(1), point(2)])?;
        }
    } else {
        let text = std::str::from_utf8(bytes).map_err(|_| BAD)?;
        let mut lines = text.lines().map(str::trim).filter(|l| !l.is_empty());
        let header = |l: &str| {
            l.split_whitespace()
                .next()
                .unwrap_or("")
                .to_ascii_lowercase()
        };
        if header(lines.next().ok_or(BAD)?) != "solid" {
            return Err(BAD.into());
        }
        let mut facet = lines.next().ok_or(BAD)?;
        while header(facet) != "endsolid" {
            let triple = |l: &str, head: &[&str]| -> Result<P3, String> {
                let mut words = l.split_whitespace();
                for key in head {
                    if !words.next().ok_or(BAD)?.eq_ignore_ascii_case(key) {
                        return Err(BAD.into());
                    }
                }
                let mut p = [0.; 3];
                for v in &mut p {
                    *v = words.next().ok_or(BAD)?.parse().map_err(|_| BAD)?
                }
                if words.next().is_some() {
                    return Err(BAD.into());
                }
                Ok(p)
            };
            triple(facet, &["facet", "normal"])?;
            if !lines.next().ok_or(BAD)?.eq_ignore_ascii_case("outer loop") {
                return Err(BAD.into());
            }
            let mut vertex = || triple(lines.next().ok_or(BAD)?, &["vertex"]);
            soup.push([vertex()?, vertex()?, vertex()?])?;
            for end in ["endloop", "endfacet"] {
                if !lines.next().ok_or(BAD)?.eq_ignore_ascii_case(end) {
                    return Err(BAD.into());
                }
            }
            facet = lines.next().ok_or(BAD)?;
        }
        if lines.next().is_some() {
            return Err(BAD.into());
        }
    }
    sew(soup.points, soup.triangles)
}

fn sides([a, b, c]: Tri) -> [(usize, usize); 3] {
    [(a, b), (b, c), (c, a)]
}

/// Triangles that lie in one plane next to each other become one face. Every closed surface is a
/// shell: one turned inwards is a hollow of the smallest solid round it.
fn sew(points: Vec<P3>, triangles: Vec<Tri>) -> Result<GBrep, String> {
    let triangles: Vec<Tri> = triangles.into_iter().filter(|t| t[0] != t[1] && t[1] != t[2] && t[2] != t[0]).collect();
    let mut owner = BTreeMap::new();
    let mut planes = Vec::new();
    for (i, t) in triangles.iter().enumerate() {
        let [a, b, c] = t.map(|v| points[v]);
        let n = cross(sub(b, a), sub(c, a));
        for side in sides(*t) {
            if owner.insert(side, i).is_some() {
                return Err(BAD.into());
            }
        }
        planes.push((!(len(n) == 0.0)).then(|| Ax::new(a, unit(n), None)));
    }
    if triangles.len() < 4 || owner.keys().any(|&(a, b)| !owner.contains_key(&(b, a))) {
        return Err(BAD.into());
    }
    // Shells: what hangs together by edges.
    let mut shell = vec![usize::MAX; triangles.len()];
    let mut volumes: Vec<(f64, P3, P3)> = Vec::new();
    for root in 0..triangles.len() {
        if shell[root] != usize::MAX {
            continue;
        }
        let (mut v, mut lo, mut hi) = (0.0, [f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        shell[root] = volumes.len();
        let mut todo = vec![root];
        while let Some(i) = todo.pop() {
            let [a, b, c] = triangles[i].map(|k| sub(points[k], points[0]));
            v += dot(a, cross(b, c)) / 6.0;
            for k in 0..3 {
                lo[k] = lo[k].min(a[k]).min(b[k]).min(c[k]);
                hi[k] = hi[k].max(a[k]).max(b[k]).max(c[k]);
            }
            for (a, b) in sides(triangles[i]) {
                let j = owner[&(b, a)];
                if shell[j] == usize::MAX {
                    shell[j] = volumes.len();
                    todo.push(j);
                }
            }
        }
        volumes.push((v, lo, hi));
    }
    // A file wound inside out throughout.
    let turned = volumes.iter().map(|v| v.0).sum::<f64>() < 0.0;
    let mut g = GBrep { shells: vec![Vec::new(); volumes.len()], ..Default::default() };
    let mut group = vec![usize::MAX; triangles.len()];
    let mut edges = BTreeMap::new();
    for root in 0..triangles.len() {
        // A sliver without a plane of its own joins a neighbour below.
        let Some(ax) = planes[root] else { continue };
        if group[root] != usize::MAX {
            continue;
        }
        let f = g.faces.len();
        group[root] = f;
        let mut members = vec![root];
        let mut at = 0;
        while at < members.len() {
            for (a, b) in sides(triangles[members[at]]) {
                let j = owner[&(b, a)];
                let flat = planes[j].is_none_or(|p| dist(p.z, ax.z) < 1e-6) && triangles[j].iter().all(|&v| dot(sub(points[v], ax.o), ax.z).abs() < TOL * (1.0 + len(points[v])));
                if group[j] == usize::MAX && flat {
                    group[j] = f;
                    members.push(j);
                }
            }
            at += 1;
        }
        // Loops, turning at each corner through the face's own triangles.
        let mut rim: std::collections::BTreeSet<(usize, usize)> = members.iter().flat_map(|&i| sides(triangles[i])).filter(|&(a, b)| group[owner[&(b, a)]] != f).collect();
        let mut wires = Vec::new();
        while let Some(&first) = rim.iter().next() {
            let mut wire = Vec::new();
            let mut side = first;
            loop {
                rim.remove(&side);
                let (v, end) = side;
                let id = *edges.entry((v.min(end), v.max(end))).or_insert_with(|| {
                    let p = points[v];
                    let d = sub(points[end], p);
                    g.edges.push(GEdge { v0: v, v1: end, t0: 0., t1: len(d), curve: Some(Curve::Line { p, d: unit(d) }), tol: TOL, pcs: Vec::new().into() });
                    g.edges.len() - 1
                });
                wire.push((id, (g.edges[id].v0 == v) != turned));
                let next = |(a, b): (usize, usize)| {
                    let [p, q, r] = triangles[owner[&(a, b)]];
                    if (p, q) == (a, b) { (q, r) } else if (q, r) == (a, b) { (r, p) } else { (p, q) }
                };
                side = next(side);
                while !rim.contains(&side) && side != first {
                    side = next((side.1, side.0));
                }
                if side == first {
                    break;
                }
            }
            if turned {
                wire.reverse();
            }
            wires.push(wire);
        }
        g.shells[shell[root]].push(f);
        g.faces.push(GFace { tag: 0, surf: Surface::Plane(ax), rev: turned, wires: wires.into(), tol: TOL });
    }
    if group.contains(&usize::MAX) {
        return Err(BAD.into());
    }
    let out = |s: usize| (volumes[s].0 > 0.0) != turned;
    let mut solid: Vec<Vec<usize>> = Vec::new();
    let outer: Vec<usize> = (0..volumes.len()).filter(|&s| out(s)).collect();
    outer.iter().for_each(|&s| solid.push(vec![s]));
    for s in (0..volumes.len()).filter(|&s| !out(s)) {
        let (_, lo, hi) = volumes[s];
        let holds = |k: &usize| { let o = &volumes[outer[*k]]; (0..3).all(|i| o.1[i] <= lo[i] && o.2[i] >= hi[i]) };
        let k = (0..outer.len()).filter(holds).min_by(|&a, &b| volumes[outer[a]].0.abs().total_cmp(&volumes[outer[b]].0.abs())).ok_or(BAD)?;
        solid[k].push(s);
    }
    g.solids = solid;
    g.verts = points.into_iter().map(|p| GVert { p, tol: TOL }).collect();
    let g = solids(&g, &(0..g.solids.len()).collect::<Vec<_>>());
    Ok(if g.edges.len() < 20_000 { bzk::gunify::unify(&g).0 } else { g })
}
