use bzk::{
    geom::Ax,
    gprim::torus_brep,
    gsplit::split_plane,
    tess::{tessellate, tessellate_labeled},
};
use std::collections::BTreeSet;

#[test]
fn thin_ring_has_no_diagonal_shared_by_cap_and_wall() {
    let z = [0., 0., 1.];
    let ring = torus_brep(Ax::new([0.; 3], z, None), 17.5, 1.5);
    for height in [1.46, 1.49, 1.499] {
        let (_, cap) = split_plane(&ring, [0., 0., height], z).unwrap();
        for d in [0.035, 0.01] {
            for labels in [false, true] {
                let mesh = if labels {
                    tessellate_labeled(&cap, d, 0.2, f64::INFINITY, None)
                } else {
                    tessellate(&cap, d, 0.2)
                }
                .unwrap();
                let mut directed = BTreeSet::new();
                for tri in mesh.idx.chunks_exact(3) {
                    for i in 0..3 {
                        assert!(
                            directed.insert((tri[i], tri[(i + 1) % 3])),
                            "duplicate segment on slice at {height} with deflection {d}, labels {labels}"
                        );
                    }
                }
                assert!(!directed.is_empty());
                assert!(directed.iter().all(|&(i, j)| directed.contains(&(j, i))));
                if labels {
                    assert_eq!(mesh.tri_uv.len(), mesh.idx.len() / 3);
                }
            }
        }
    }
}

#[test]
fn the_trim_chord_also_fits_the_torus_in_parameter_space() {
    use bzk::{
        gbool::{BoolOp, boolean},
        geom::{Surface, cross, dist, len, sub},
        gprim::box_brep,
    };

    let z = [0., 0., 1.];
    let ring = torus_brep(Ax::new([0.; 3], z, None), 17.5, 1.5);
    // Cut just inside the inner equator where the curvatures have opposite signs.
    let tool = box_brep(
        [-15.9, -25., -25.],
        z,
        [0., 1., 0.],
        [-1., 0., 0.],
        [50., 50., 20.],
    );
    let cap = boolean(&ring, &tool, BoolOp::Common).unwrap();
    let d = 0.001;
    let mesh = tessellate_labeled(&cap, d, 0.2, f64::INFINITY, None).unwrap();
    let mut worst = 0.0_f64;
    let mut checked = 0;
    for (&(a, b), &(ei, t0, t1)) in &mesh.seg_edge {
        let edge = &cap.edges[ei as usize];
        for (fi, pc, _) in &edge.pcs {
            let surface = &cap.faces[*fi].surf;
            if !matches!(surface, Surface::Torus(..)) {
                continue;
            }
            let (u, v) = (pc.at(t0), pc.at(t1));
            let p = surface.at((u[0] + v[0]) * 0.5, (u[1] + v[1]) * 0.5);
            let (a, b) = (mesh.pos[a as usize], mesh.pos[b as usize]);
            let miss = len(cross(sub(p, a), sub(b, a))) / dist(a, b);
            worst = worst.max(miss);
            checked += 1;
        }
    }
    assert!(checked > 0);
    assert!(worst <= d, "trim midpoint misses the chord by {worst}");
}
