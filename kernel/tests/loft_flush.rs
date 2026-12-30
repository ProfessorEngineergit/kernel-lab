//! A piece from a square to a circle that stands on a block, flush with one of its walls or with two: the freeform
//! wall over the edge comes back to the block's plane where the block has ended.

use bzk::{
    gbool::{BoolOp, boolean},
    gcreate::{Profile, Seg2, loft},
    gmass::props,
    gprim::box_brep,
};

#[test]
fn a_transition_stands_flush_on_a_block() {
    let block = box_brep([-20., -10., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [40., 20., 20.]);
    let sketch = |z: f64, l: Vec<Seg2>| Profile { o: [0., 0., z], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![l] };
    for ruled in [true, false] {
        // In the middle, flush at a wall with the circle as wide as the square and narrower, in the corner.
        for (x, y, r) in [(0., 0., 5.), (0., 5., 5.), (0., 5., 3.), (15., 5., 5.)] {
            let p = [[-5., -5.], [5., -5.], [5., 5.], [-5., 5.]].map(|q: [f64; 2]| [x + q[0], y + q[1]]);
            let square = (0..4).map(|i| Seg2::Line { a: p[i], b: p[(i + 1) % 4] }).collect();
            let g = loft(&[sketch(20., square), sketch(35., vec![Seg2::Circle { c: [x, y], r }])], ruled).unwrap();
            let h = boolean(&block, &g, BoolOp::Fuse).unwrap_or_else(|e| panic!("{x} {y} {r} {ruled}: {e}"));
            let (v, w) = (props(&h).unwrap().volume, 16000. + props(&g).unwrap().volume);
            assert!((v / w - 1.).abs() < 1e-9, "{x} {y} {r} {ruled}: {v} is not {w}");
            assert_eq!(h.solids.len(), 1);
        }
    }
}
