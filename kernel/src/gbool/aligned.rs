//! Two axis-aligned blocks whose cross sections agree and whose ends interleave.
use super::{BoolOp, BooleanResult};
use crate::{
    gbrep::GBrep,
    geom::*,
    gprim::{bbox, box_brep},
};

const AXES: [P3; 3] = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];

struct Block {
    bounds: [P3; 2],
    sides: [[usize; 2]; 3],
}

fn block(g: &GBrep) -> Option<Block> {
    if g.verts.len() != 8
        || g.edges.len() != 12
        || g.faces.len() != 6
        || g.shells.len() != 1
        || g.solids.len() != 1
        || g.solids[0] != [0]
        || g.shells[0].len() != 6
    {
        return None;
    }
    let (lo, hi) = bbox(g);
    let bounds = [lo, hi];
    if (0..3).any(|k| !(hi[k] - lo[k] > 1e-6) || !hi[k].is_finite() || !lo[k].is_finite()) {
        return None;
    }
    let mut corners = [0usize; 8];
    let mut seen = 0u16;
    for (i, v) in g.verts.iter().enumerate() {
        for k in 0..3 {
            if v.p[k] == hi[k] {
                corners[i] |= 1 << k;
            } else if v.p[k] != lo[k] {
                return None;
            }
        }
        seen |= 1 << corners[i];
    }
    if seen != 255 {
        return None;
    }
    let mut sides = [[usize::MAX; 2]; 3];
    let mut uses = [0u8; 12];
    for &fi in &g.shells[0] {
        let face = g.faces.get(fi)?;
        let Surface::Plane(ax) = face.surf else {
            return None;
        };
        let [wire] = face.wires.as_slice() else {
            return None;
        };
        if wire.len() != 4 {
            return None;
        }
        let n = if face.rev { mul(ax.z, -1.) } else { ax.z };
        let k = AXES.iter().position(|&a| n == a || n == mul(a, -1.))?;
        let side = usize::from(n[k] > 0.);
        if ax.o[k] != bounds[side][k] || sides[k][side] != usize::MAX {
            return None;
        }
        sides[k][side] = fi;
        let mut points = [[0.; 3]; 4];
        let mut mask = 0u16;
        for (j, &(id, fw)) in wire.iter().enumerate() {
            let e = g.edges.get(id)?;
            let Some(Curve::Line { .. }) = e.curve else {
                return None;
            };
            let (a, b) = if fw { (e.v0, e.v1) } else { (e.v1, e.v0) };
            let p = g.verts.get(a)?.p;
            let q = g.verts.get(b)?.p;
            if p[k] != bounds[side][k]
                || q[k] != p[k]
                || (corners[a] ^ corners[b]).count_ones() != 1
            {
                return None;
            }
            let (next, forward) = wire[(j + 1) % 4];
            let next = g.edges.get(next)?;
            if b != if forward { next.v0 } else { next.v1 } {
                return None;
            }
            let curve = e.curve.as_ref()?;
            if !(dist(curve.at(e.t0), g.verts[e.v0].p) <= 1e-8
                && dist(curve.at(e.t1), g.verts[e.v1].p) <= 1e-8)
            {
                return None;
            }
            mask |= 1 << corners[a];
            points[j] = p;
            uses[id] |= if fw != face.rev { 1 } else { 2 };
        }
        if mask.count_ones() != 4
            || dot(
                cross(sub(points[1], points[0]), sub(points[2], points[1])),
                ax.z,
            ) <= 0.
        {
            return None;
        }
    }
    uses.iter()
        .all(|&u| u == 3)
        .then_some(Block { bounds, sides })
}

pub(super) fn overlap(a: &GBrep, b: &GBrep, ops: &[BoolOp]) -> Option<Vec<BooleanResult>> {
    let a = block(a)?;
    let b = block(b)?;
    let axis =
        (0..3).find(|&k| a.bounds[0][k] != b.bounds[0][k] || a.bounds[1][k] != b.bounds[1][k])?;
    if (0..3).any(|k| {
        k != axis && (a.bounds[0][k] != b.bounds[0][k] || a.bounds[1][k] != b.bounds[1][k])
    }) {
        return None;
    }
    let far = usize::from(b.bounds[0][axis] > a.bounds[0][axis]);
    let near = 1 - far;
    let sign = if far == 1 { 1. } else { -1. };
    let ends = [
        a.bounds[near][axis],
        b.bounds[near][axis],
        a.bounds[far][axis],
        b.bounds[far][axis],
    ];
    if ends.windows(2).any(|p| sign * (p[1] - p[0]) <= 1e-6) {
        return None;
    }
    ops.iter()
        .map(|op| {
            let (replace, source) = match op {
                BoolOp::Fuse => (far, far),
                BoolOp::Common => (near, near),
                BoolOp::Cut => (far, near),
            };
            let mut bounds = a.bounds;
            bounds[replace][axis] = b.bounds[source][axis];
            let extent = sub(bounds[1], bounds[0]);
            if !extent.iter().all(|v| v.is_finite()) || add(bounds[0], extent) != bounds[1] {
                return None;
            }
            let result = box_brep(bounds[0], AXES[0], AXES[1], AXES[2], extent);
            // box_brep emits the low and high faces along Z, Y, X in that order.
            let mut origins = Vec::with_capacity(6);
            for k in (0..3).rev() {
                for side in 0..2 {
                    origins.push(if k == axis && side == replace {
                        (1, b.sides[k][source])
                    } else {
                        (0, a.sides[k][side])
                    });
                }
            }
            Some((result, origins))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decline_near_matches_containment_and_broken_wires() {
        let make = |p, size| box_brep(p, AXES[0], AXES[1], AXES[2], size);
        let a = make([0.; 3], [10.; 3]);
        let declined = |b| assert!(overlap(&a, &b, &[BoolOp::Cut]).is_none());
        declined(make([5., 1e-10, 0.], [10.; 3]));
        declined(make([5., 0., 0.], [2., 10., 10.]));
        declined(make([10., 0., 0.], [10.; 3]));
        declined(make([10. - 1e-8, 0., 0.], [10.; 3]));
        let mut bad = make([5., 0., 0.], [10.; 3]);
        bad.faces[0].wires[0].swap(1, 2);
        declined(bad);
    }
}
