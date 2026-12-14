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
