//! A bounding-volume hierarchy over axis-aligned boxes, for overlap queries between meshes
//! whose triangles differ a lot in size (where a uniform grid degrades).

use crate::geom::P3;

struct Node {
    lo: P3,
    hi: P3,
    /// Leaf: first item and count; inner: left child (right is left + 1) and count 0.
    first: u32,
    count: u32,
}

pub struct Bvh {
    nodes: Vec<Node>,
    items: Vec<u32>,
}

const LEAF: usize = 4;

impl Bvh {
    /// Over the boxes whose index `keep` accepts.
    pub fn new(boxes: &[(P3, P3)], keep: impl Fn(usize) -> bool) -> Bvh {
        let mut items: Vec<u32> = (0..boxes.len() as u32).filter(|&i| keep(i as usize)).collect();
        let cen: Vec<P3> = boxes.iter().map(|(l, h)| [0.5 * (l[0] + h[0]), 0.5 * (l[1] + h[1]), 0.5 * (l[2] + h[2])]).collect();
        let mut nodes: Vec<Node> = Vec::with_capacity(2 * items.len() / LEAF + 1);
        nodes.push(Node { lo: [0.0; 3], hi: [0.0; 3], first: 0, count: 0 });
        // (node, start, end) still to build.
        let mut stack = vec![(0usize, 0usize, items.len())];
        while let Some((ni, s, e)) = stack.pop() {
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            let mut clo = [f64::INFINITY; 3];
            let mut chi = [f64::NEG_INFINITY; 3];
            for &i in &items[s..e] {
                let (l, h) = boxes[i as usize];
                let c = cen[i as usize];
                for k in 0..3 {
                    lo[k] = lo[k].min(l[k]);
                    hi[k] = hi[k].max(h[k]);
                    clo[k] = clo[k].min(c[k]);
                    chi[k] = chi[k].max(c[k]);
                }
            }
            nodes[ni].lo = lo;
            nodes[ni].hi = hi;
            let ax = (0..3).max_by(|&a, &b| (chi[a] - clo[a]).partial_cmp(&(chi[b] - clo[b])).unwrap()).unwrap();
            if e - s <= LEAF || !(chi[ax] > clo[ax]) {
                nodes[ni].first = s as u32;
                nodes[ni].count = (e - s) as u32;
                continue;
            }
            let m = (s + e) / 2;
            items[s..e].select_nth_unstable_by(m - s, |&a, &b| cen[a as usize][ax].partial_cmp(&cen[b as usize][ax]).unwrap());
            let l = nodes.len();
            nodes.push(Node { lo: [0.0; 3], hi: [0.0; 3], first: 0, count: 0 });
            nodes.push(Node { lo: [0.0; 3], hi: [0.0; 3], first: 0, count: 0 });
            nodes[ni].first = l as u32;
            stack.push((l, s, m));
            stack.push((l + 1, m, e));
        }
        Bvh { nodes, items }
    }

    /// Items whose box meets [lo, hi], appended to out (each once).
    pub fn query(&self, lo: P3, hi: P3, out: &mut Vec<u32>) {
        if self.items.is_empty() {
            return;
        }
        let mut stack: Vec<u32> = vec![0];
        while let Some(ni) = stack.pop() {
            let n = &self.nodes[ni as usize];
            if (0..3).any(|k| n.lo[k] > hi[k] || n.hi[k] < lo[k]) {
                continue;
            }
            if n.count > 0 {
                out.extend_from_slice(&self.items[n.first as usize..(n.first + n.count) as usize]);
            } else {
                stack.push(n.first);
                stack.push(n.first + 1);
            }
        }
    }
}
