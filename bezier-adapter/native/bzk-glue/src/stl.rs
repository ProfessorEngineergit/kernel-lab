//! Closed convex STL shells. Shared vertices must coincide exactly.
//! Use facet winding, since STL normals can be zero or stale.
use super::*;
use std::collections::BTreeMap;

const BAD: &str = "expected one closed convex STL shell with consistent winding";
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

fn sew(points: Vec<P3>, mut triangles: Vec<Tri>) -> Result<GBrep, String> {
    if triangles.len() < 4 || points.len() * 2 != triangles.len() + 4 {
        return Err(BAD.into());
    }
    let origin = points[0];
    let rel = |i: usize| sub(points[i], origin);
    let volume = triangles
        .iter()
        .map(|&[a, b, c]| dot(rel(a), cross(rel(b), rel(c))))
        .sum::<f64>();
    if !volume.is_finite() || volume == 0. {
        return Err(BAD.into());
    }
    let mut owner = BTreeMap::new();
    let mut planes = Vec::new();
    for (i, t) in triangles.iter_mut().enumerate() {
        if volume < 0. {
            t.swap(1, 2)
        }
        let [a, b, c] = t.map(|v| points[v]);
        let n = transform::axis(cross(sub(b, a), sub(c, a)))?;
        for (u, v) in sides(*t) {
            if dist(points[u], points[v]) < TOL || owner.insert((u, v), i).is_some() {
                return Err(BAD.into());
            }
        }
        planes.push(Ax::new(a, n, None));
    }
    let mut spatial = points.clone();
    let support = Support::build(&mut spatial);
    let mut g = GBrep::default();
    let mut used = vec![false; triangles.len()];
    let mut edges = BTreeMap::new();
    let mut unmatched = std::collections::BTreeSet::new();
    for (root, ax) in planes.iter().enumerate() {
        if used[root] {
            continue;
        }
        if support.outside(ax) {
            return Err(BAD.into());
        }
        let mut todo = vec![root];
        let mut rim = BTreeMap::new();
        used[root] = true;
        while let Some(i) = todo.pop() {
            for (a, b) in sides(triangles[i]) {
                let j = *owner.get(&(b, a)).ok_or(BAD)?;
                if dist(planes[j].z, ax.z) < 1e-10
                    && triangles[j]
                        .iter()
                        .all(|&v| dot(sub(points[v], ax.o), ax.z).abs() < TOL)
                {
                    if !used[j] {
                        used[j] = true;
                        todo.push(j)
                    }
                } else if rim.insert(a, b).is_some() {
                    return Err(BAD.into());
                }
            }
        }
        let start = *rim.keys().next().ok_or(BAD)?;
        let mut v = start;
        let mut wire = Vec::new();
        loop {
            let end = rim.remove(&v).ok_or(BAD)?;
            let id = *edges.entry((v.min(end), v.max(end))).or_insert_with(|| {
                let p = points[v];
                let d = sub(points[end], p);
                g.edges.push(GEdge {
                    v0: v,
                    v1: end,
                    t0: 0.,
                    t1: len(d),
                    curve: Some(Curve::Line { p, d: unit(d) }),
                    tol: TOL,
                    pcs: Vec::new(),
                });
                g.edges.len() - 1
            });
            if !unmatched.remove(&(end, v)) && !unmatched.insert((v, end)) {
                return Err(BAD.into());
            }
            wire.push((id, g.edges[id].v0 == v));
            v = end;
            if v == start {
                break;
            }
        }
        if !rim.is_empty() || wire.len() < 3 {
            return Err(BAD.into());
        }
        g.faces.push(GFace {
            surf: Surface::Plane(*ax),
            rev: false,
            wires: vec![wire],
            tol: TOL,
        });
    }
    if !unmatched.is_empty() {
        return Err(BAD.into());
    }
    g.verts = points.into_iter().map(|p| GVert { p, tol: TOL }).collect();
    let out = subset(&g, &(0..g.faces.len()).collect::<Vec<_>>());
    if out.faces.len() + out.verts.len() != out.edges.len() + 2 || out.faces.len() < 4 {
        return Err(BAD.into());
    }
    Ok(out)
}

/// Test the half-space of each face without visiting every vertex on
/// large convex meshes. Prune a box only if its furthest corner is inside.
struct Support<'a> {
    lo: P3,
    hi: P3,
    points: &'a [P3],
    children: Option<Box<[Self; 2]>>,
}
impl<'a> Support<'a> {
    fn build(points: &'a mut [P3]) -> Self {
        let mut lo = points[0];
        let mut hi = lo;
        for p in points.iter() {
            for j in 0..3 {
                lo[j] = lo[j].min(p[j]);
                hi[j] = hi[j].max(p[j]);
            }
        }
        if points.len() <= 16 {
            return Self {
                lo,
                hi,
                points,
                children: None,
            };
        }
        let size = sub(hi, lo);
        let k = (0..3).max_by(|&a, &b| size[a].total_cmp(&size[b])).unwrap();
        let mid = points.len() / 2;
        points.select_nth_unstable_by(mid, |a, b| a[k].total_cmp(&b[k]));
        let (a, b) = points.split_at_mut(mid);
        Self {
            lo,
            hi,
            points: &[],
            children: Some(Box::new([Self::build(a), Self::build(b)])),
        }
    }
    fn outside(&self, ax: &Ax) -> bool {
        let far = std::array::from_fn(|j| if ax.z[j] > 0. { self.hi[j] } else { self.lo[j] });
        if dot(sub(far, ax.o), ax.z) <= TOL {
            return false;
        }
        match &self.children {
            Some(pair) => pair.iter().any(|node| node.outside(ax)),
            None => self.points.iter().any(|&p| dot(sub(p, ax.o), ax.z) > TOL),
        }
    }
}
