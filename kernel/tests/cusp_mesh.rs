//! Display meshes of solids whose faces run out to a point between two edges that touch there.
use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gmass::volume,
    gprim::{box_brep, cylinder_brep},
    tess::tessellate_display,
};
use std::f64::consts::PI;

/// Half a disc of radius 50 with two half discs cut out of it that touch each other and its ends.
fn half_disc(a: f64, thick: f64, turn: f64) -> Result<GBrep, String> {
    let (s, c) = turn.sin_cos();
    let round = |x: f64, r: f64, z: f64, h: f64| cylinder_brep([x * c, x * s, z], [0., 0., 1.], [c, s, 0.], r, h);
    let below = box_brep([-60. * c + 60. * s, -60. * s - 60. * c, -1.], [c, s, 0.], [-s, c, 0.], [0., 0., 1.], [120., 60., thick + 2.]);
    let half = boolean(&round(0., 50., 0., thick), &below, BoolOp::Cut)?;
    let one = boolean(&half, &round(a - 50., a, -1., thick + 2.), BoolOp::Cut)?;
    boolean(&one, &round(a, 50. - a, -1., thick + 2.), BoolOp::Cut)
}

#[test]
fn a_face_that_runs_out_to_a_point_is_drawn() {
    let (mut made, mut drawn) = (0, 0);
    for a in [0.1, 1., 5., 8., 12., 15., 18., 20., 22., 25.] {
        for (thick, turn) in [(4., 0.), (10., 0.), (40., 0.), (10., 0.3), (40., 0.3), (40., 1.1)] {
            let g = match half_disc(a, thick, turn) {
                Ok(g) => g,
                Err(e) => {
                    println!("{a} {thick} {turn}: not made, {e}");
                    continue;
                }
            };
            made += 1;
            let want = PI / 2. * (2500. - a * a - (50. - a) * (50. - a)) * thick;
            let v = volume(&g).unwrap();
            assert!((v - want).abs() < 1e-9 * want, "{a} {thick}: {v} for {want}");
            match tessellate_display(&g, 0.1, 0.35) {
                Err(e) => println!("{a} {thick} {turn}: not drawn, {e}"),
                Ok(m) => {
                    drawn += 1;
                    let p = |i: u32| m.pos[i as usize];
                    let six: f64 = m.idx.chunks_exact(3).map(|t| {
                        let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
                        a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0])
                    }).sum();
                    assert!((six / 6. - want).abs() < 5e-2 * want, "{a} {thick}: mesh of {} for {want}", six / 6.);
                }
            }
        }
    }
    assert!(made >= 48, "{made} made");
    assert_eq!(drawn, made);
}
