//! A round at a boss's foot that runs over a hole beside it: the hole stays open.
use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    geom::{P3, dist},
    gfillet::blend,
    gmass::{props, volume},
    gprim::{box_brep, cylinder_brep},
};
use std::f64::consts::PI;

const X: P3 = [1., 0., 0.];
const Y: P3 = [0., 1., 0.];
const Z: P3 = [0., 0., 1.];

fn vol(g: &GBrep) -> f64 {
    volume(g).or_else(|| props(g).map(|p| p.volume)).unwrap()
}

#[test]
fn a_hole_beside_a_round_boss() {
    // A plate, a boss of radius 6 on it, a hole of radius 3 whose rim is 1 away from the boss.
    let (a, b, c, size) = (6., 3., 10., 2.);
    let plate = box_brep([-20., -20., 0.], X, Y, Z, [40., 40., 5.]);
    let body = boolean(&plate, &cylinder_brep([0., 0., 5.], Z, X, a, 8.), BoolOp::Fuse).unwrap();
    for depth in [7., 2.] {
        let body = boolean(&body, &cylinder_brep([c, 0., 5. - depth], Z, X, b, depth), BoolOp::Cut).unwrap();
        let at = |e: &bzk::gbrep::GEdge| {
            let c = e.curve.as_ref().unwrap();
            (0..=64).map(|k| dist(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 64.), [0., a, 5.])).fold(f64::INFINITY, f64::min)
        };
        let foot = (0..body.edges.len()).filter(|&e| body.edges[e].curve.is_some()).min_by(|&i, &j| at(&body.edges[i]).total_cmp(&at(&body.edges[j]))).unwrap();
        for fillet in [true, false] {
            let h = |d: f64| if !(0. ..size).contains(&d) { 0. } else if fillet { size - (size * size - (size - d) * (size - d)).sqrt() } else { size - d };
            // What fills the corner at the radius a + d, but for the angle that the hole takes there.
            let n = 400_000;
            let mut want = vol(&body);
            for k in 0..n {
                let d = size * (k as f64 + 0.5) / n as f64;
                let r = a + d;
                let half = ((r * r + c * c - b * b) / (2. * r * c)).clamp(-1., 1.).acos();
                want += h(d) * r * (2. * PI - 2. * half) * size / n as f64;
            }
            let got = blend(&body, &[foot], size, fillet).unwrap();
            assert!((vol(&got) - want).abs() < 1e-7 * want, "{depth} {fillet}: {} for {want}", vol(&got));
            assert_eq!(got.solids.len(), 1);
        }
    }
}
