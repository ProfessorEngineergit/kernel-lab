use bzk::{
    gbool::{BoolOp, boolean},
    geom::Surface,
    gmass::volume,
    gprim::cylinder_brep,
    gshell::shell,
};
use std::f64::consts::PI;

#[test]
fn the_offset_bore_must_stay_inside_the_outer_wall() {
    let cylinder = |x, z, r, h| cylinder_brep([x, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r, h);
    for x in [0.0, 1.0] {
        let tube = boolean(
            &cylinder(0.0, 0.0, 6.0, 10.0),
            &cylinder(x, -1.0, 2.0, 12.0),
            BoolOp::Cut,
        )
        .unwrap();
        let top = tube
            .faces
            .iter()
            .position(|f| matches!(f.surf,Surface::Plane(a) if a.o[2]==10.0))
            .unwrap();
        let limit = (6.0 - 2.0 - x) / 2.0;
        assert!(shell(&tube, &[top], limit - 0.1).is_ok());
        assert!(shell(&tube, &[top], limit).is_err());
        let t = limit + 0.1;
        let thick = shell(&tube, &[top], t);
        if x == 0.0 {
            assert!(thick.is_err());
            continue;
        }
        // The two walls have met on one side: a crescent is left, the disc less what the bore takes.
        let (a, b) = (6.0 - t, 2.0 + t);
        let (u, v) = ((x * x + a * a - b * b) / (2.0 * x), (x * x + b * b - a * a) / (2.0 * x));
        let both = a * a * (u / a).acos() + b * b * (v / b).acos() - x * (a * a - u * u).sqrt();
        let want = volume(&tube).unwrap() - (PI * a * a - both) * (10.0 - t);
        assert!((volume(&thick.unwrap()).unwrap() - want).abs() < 1e-9 * want);
    }
}
