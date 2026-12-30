//! A wall that ends at the pole of a ball and turns about it: the ball's outline at the pole turns along.
use bzk::{gbool::{BoolOp, boolean}, gedit::{Edit, edit}, geom::*, gprim::*};

#[test]
fn volume_and_mass_agree_after_a_wall_turned_at_a_pole() {
    let ball = sphere_brep([0.; 3], [0., 0., 1.], [1., 0., 0.], 15.);
    let notch = box_brep([0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [4., 4., 20.]);
    let g = boolean(&ball, &notch, BoolOp::Cut).unwrap();
    let f = g.faces.iter().position(|f| matches!(&f.surf, Surface::Plane(a) if a.z[1].abs() > 0.5 && a.o[1].abs() < 1e-9)).unwrap();
    let Surface::Plane(a) = &g.faces[f].surf else { unreachable!() };
    for angle in [-0.25, -0.1, 0.1, 0.2f64] {
        let (s, c) = angle.sin_cos();
        let t = |v: P3| [c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]];
        let to = Surface::Plane(Ax { o: t(a.o), z: t(a.z), x: t(a.x), y: t(a.y) });
        let turn = [c, -s, 0., 0., s, c, 0., 0., 0., 0., 1., 0.];
        let h = edit(&g, &[f], Edit::Onto(vec![(to, Some(turn))])).unwrap();
        let (v, m) = (bzk::gmass::volume(&h).unwrap(), bzk::gmass::props(&h).unwrap().volume);
        assert!((v / m - 1.).abs() < 1e-9, "{angle}: {v} {m}");
        // Turned into the notch it takes less away, and the other way more.
        assert!((v - bzk::gmass::volume(&g).unwrap()) * angle > 0., "{angle}: {v}");
    }
}
