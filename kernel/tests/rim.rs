use bzk::{
    gbool::{BoolOp, boolean},
    geom::{Curve, Surface},
    gfillet::blend,
    gmass::volume,
    gprim::{box_brep, cylinder_brep},
    tess::tessellate,
};
use std::f64::consts::PI;

#[test]
fn round_or_chamfer_the_rim_of_a_drilled_block() {
    let (x, y, z) = ([1., 0., 0.], [0., 1., 0.], [0., 0., 1.]);
    let block = box_brep([-5., -5., 0.], x, y, z, [10.; 3]);
    let cutter = cylinder_brep([0., 0., -1.], z, x, 2., 12.);
    let part = boolean(&block, &cutter, BoolOp::Cut).unwrap();
    let rims: Vec<_> = part
        .edges
        .iter()
        .enumerate()
        .filter_map(|(i, e)| matches!(e.curve, Some(Curve::Circle { .. })).then_some(i))
        .collect();
    assert_eq!(rims.len(), 2);
    for &edge in &rims {
        for round in [true, false] {
            let g = blend(&part, &[edge], 1., round).unwrap();
            let removed = if round {
                4. * (1. - PI / 4.) + 5. / 3. - PI / 2.
            } else {
                2. + 1. / 3.
            };
            assert!((volume(&g).unwrap() - (1000. - PI * (40. + removed))).abs() < 1e-6);
            assert!(g.faces.iter().any(|f| if round {
                matches!(f.surf, Surface::Torus(..))
            } else {
                matches!(f.surf, Surface::Cone(..))
            }));
            tessellate(&g, 0.01, 0.1).unwrap();
        }
        // As far as the block's sides: the top is left in its four corners.
        let g = blend(&part, &[edge], 3., true).unwrap();
        let n = 20000;
        let ring: f64 = (0..n).map(|k| 2. + 3. * (k as f64 + 0.5) / n as f64).map(|q| 2. * PI * q * (3. - (9. - (5. - q) * (5. - q)).sqrt()) * 3. / n as f64).sum();
        assert!((volume(&g).unwrap() - (1000. - 40. * PI - ring)).abs() < 1e-4);
    }
}
