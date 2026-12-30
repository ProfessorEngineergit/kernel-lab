//! A round wall that is moved and turned with one of its ends, the other end staying: the seam goes
//! along at both ends, or it would run straight through the solid.
use bzk::{gcheck::pcurves_off, gcreate::{Profile, Seg2, revolve}, gedit::{Edit, edit}, geom::*, gprim::*};

fn moved(s: &Surface, m: &[f64; 12]) -> Surface {
    let d = |v: P3| [0, 1, 2].map(|i| m[4 * i] * v[0] + m[4 * i + 1] * v[1] + m[4 * i + 2] * v[2]);
    let ax = |a: &Ax| Ax { o: add(d(a.o), [m[3], m[7], m[11]]), z: d(a.z), x: d(a.x), y: d(a.y) };
    match s {
        Surface::Plane(a) => Surface::Plane(ax(a)),
        Surface::Cyl(a, r) => Surface::Cyl(ax(a), *r),
        Surface::Cone(a, r, h) => Surface::Cone(ax(a), *r, *h),
        _ => unreachable!(),
    }
}

#[test]
fn the_seam_goes_along_with_a_turned_wall() {
    let z = [0., 0., 1.];
    let x = [1., 0., 0.];
    let p = [[0., 0.], [15., 0.], [8., 20.], [0., 20.]];
    let outline = (0..4).map(|i| Seg2::Line { a: p[i], b: p[(i + 1) % 4] }).collect();
    let cone = revolve(&Profile { o: [0.; 3], n: [0., -1., 0.], x, loops: vec![outline] }, [0.; 3], z, std::f64::consts::TAU, 0.).unwrap();
    for g in [cylinder_brep([0.; 3], z, x, 15., 20.), cone] {
        let round = g.faces.iter().position(|f| !matches!(f.surf, Surface::Plane(_))).unwrap();
        let top = g.faces.iter().position(|f| matches!(&f.surf, Surface::Plane(a) if a.o[2] > 10.)).unwrap();
        for deg in [0f64, 1., 30., 90., 150., 180., 270.] {
            for by in [[20., 1., 0.], [20., 1., 0.5], [0., 0., 0.]] {
                let (s, c) = deg.to_radians().sin_cos();
                let m = [c, -s, 0., by[0], s, c, 0., by[1], 0., 0., 1., by[2]];
                let to = [round, top].map(|f| (moved(&g.faces[f].surf, &m), Some(m)));
                let h = edit(&g, &[round, top], Edit::Onto(to.to_vec())).unwrap_or_else(|e| panic!("{deg} {by:?}: {e}"));
                assert_eq!(pcurves_off(&h, 1e-6), [], "{deg} {by:?}");
            }
        }
    }
}
