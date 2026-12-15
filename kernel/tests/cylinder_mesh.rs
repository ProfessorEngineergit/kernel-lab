use bzk::{
    geom::{cross, dist, dot, sub},
    gprim::cylinder_brep,
    tess::tessellate_labeled,
};
use std::collections::BTreeSet;

#[test]
fn long_cylinder_grid_keeps_the_seam_and_exact_face_coordinates() {
    let cylinder = cylinder_brep([0.; 3], [0., 0., 1.], [1., 0., 0.], 3., 600.);
    let m = tessellate_labeled(&cylinder, 0.05, 0.25, 3.0, None).unwrap();
    let mut directed = BTreeSet::new();
    let mut gap = 0.0_f64;
    let mut volume = 0.;
    for (i, tri) in m.idx.chunks_exact(3).enumerate() {
        let face = &cylinder.faces[m.tri_face[i] as usize];
        let [a, b, c] = [0, 1, 2].map(|j| m.pos[tri[j] as usize]);
        volume += dot(a, cross(b, c)) / 6.;
        let normal = cross(sub(b, a), sub(c, a));
        for j in 0..3 {
            let [u, v] = m.tri_uv[i][j];
            let p = m.pos[tri[j] as usize];
            gap = gap.max(dist(p, face.surf.at(u, v)));
            let alignment = dot(normal, face.surf.normal(u, v));
            assert!(if face.rev {
                alignment < 0.
            } else {
                alignment > 0.
            });
            assert!(directed.insert((tri[j], tri[(j + 1) % 3])));
        }
    }
    assert!(directed.iter().all(|&(i, j)| directed.contains(&(j, i))));
    // Angular limit 0.25 is tighter than the sag limit at radius 3.
    let sides = (std::f64::consts::TAU / 0.25).ceil();
    let area = 0.5 * sides * 9.0 * (std::f64::consts::TAU / sides).sin();
    assert!((volume - 600. * area).abs() < 1e-6);
    assert!(gap < 1e-10, "face parameters miss the cylinder by {gap}");
}

#[test]
fn display_discs_share_rims_and_keep_exact_cap_centres() {
    let cylinder = cylinder_brep([12., -8., 7.], [0., 1., 0.], [1., 0., 0.], 2., 4.);
    let m = bzk::tess::tessellate_display(&cylinder, 0.05, 0.3).unwrap();
    let mut directed = BTreeSet::new();
    let mut caps = [0; 2];
    let mut volume = 0.;
    for (i, tri) in m.idx.chunks_exact(3).enumerate() {
        let fi = m.tri_face[i] as usize;
        let f = &cylinder.faces[fi];
        let [a, b, c] = [0, 1, 2].map(|j| m.pos[tri[j] as usize]);
        volume += dot(a, cross(b, c)) / 6.;
        if fi != 0 {
            let centre = [12., -8. + 4. * (fi - 1) as f64, 7.];
            assert!([a, b, c].contains(&centre), "missing cap centre");
            caps[fi - 1] += 1;
        }
        let n = cross(sub(b, a), sub(c, a));
        for j in 0..3 {
            let [u, v] = m.tri_uv[i][j];
            assert!(dist(m.pos[tri[j] as usize], f.surf.at(u, v)) < 1e-10);
            assert!(dot(n, f.surf.normal(u, v)) > 0.);
            assert!(directed.insert((tri[j], tri[(j + 1) % 3])));
        }
    }
    assert!(directed.iter().all(|&(i, j)| directed.contains(&(j, i))));
    assert_eq!(caps[0], caps[1]);
    let sides = caps[0] as f64;
    let area = 0.5 * sides * 4. * (std::f64::consts::TAU / sides).sin();
    assert!((volume - 4. * area).abs() < 1e-8);
}
