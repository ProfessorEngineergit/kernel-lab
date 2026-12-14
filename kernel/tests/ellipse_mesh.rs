use bzk::{
    geom::{Curve, Surface, cross, dist, dot, len, sub, unit},
    gprim::cylinder_brep,
    tess::tessellate_labeled,
};

fn elliptical_prism() -> bzk::gbrep::GBrep {
    let z = [0., 0., 1.];
    let mut body = cylinder_brep([0.; 3], z, [1., 0., 0.], 20., 3.);
    for edge in &mut body.edges {
        if let Some(Curve::Circle { ax, r }) = edge.curve {
            edge.curve = Some(Curve::Ellipse { ax, a: r, b: 2. });
        }
    }
    let base = body.edges[0].curve.clone().unwrap();
    body.faces[0].surf = Surface::Extrusion(Box::new(base), z);
    body
}

#[test]
fn eccentric_rims_meet_both_chord_and_tangent_limits() {
    let body = elliptical_prism();

    for deflection in [0.001, 0.1] {
        let angle = 0.2;
        let mesh = tessellate_labeled(&body, deflection, angle, f64::INFINITY, None).unwrap();
        let mut sag = 0_f64;
        let mut turn = 0_f64;
        let mut length = 0.;
        for (&(a, b), &(ei, t0, t1)) in &mesh.seg_edge {
            let Some(curve @ Curve::Ellipse { .. }) = &body.edges[ei as usize].curve else {
                continue;
            };
            let (a, b) = (mesh.pos[a as usize], mesh.pos[b as usize]);
            for i in 1..8 {
                let p = curve.at(t0 + (t1 - t0) * i as f64 / 8.);
                sag = sag.max(len(cross(sub(p, a), sub(b, a))) / dist(a, b));
            }
            let tangent = |t| unit(curve.d1(t).1);
            turn = turn.max(dot(tangent(t0), tangent(t1)).clamp(-1., 1.).acos());
            length += (t1 - t0).abs();
        }
        assert!((length - 2. * std::f64::consts::TAU).abs() < 1e-10);
        assert!(sag <= deflection, "sag {sag} exceeds {deflection}");
        assert!(turn <= angle, "turn {turn} exceeds {angle}");
    }
}

#[test]
fn matching_rims_span_the_wall_without_interior_points() {
    use std::collections::BTreeSet;

    let mut body = elliptical_prism();
    for reversed in [false, true] {
        for face in &mut body.faces {
            face.rev ^= reversed;
        }
        let mesh = tessellate_labeled(&body, 0.001, 0.2, f64::INFINITY, None).unwrap();
        let rim_segments = mesh
            .seg_edge
            .values()
            .filter(|&&(ei, _, _)| {
                matches!(body.edges[ei as usize].curve, Some(Curve::Ellipse { .. }))
            })
            .count();
        let wall = mesh.tri_face.iter().filter(|&&fi| fi == 0).count();
        assert!(rim_segments > 0);
        assert_eq!(wall, rim_segments);
        assert_eq!(mesh.tri_uv.len(), mesh.idx.len() / 3);
        let mut directed = BTreeSet::new();
        for (i, tri) in mesh.idx.chunks_exact(3).enumerate() {
            let face = &body.faces[mesh.tri_face[i] as usize];
            let [a, b, c] = [0, 1, 2].map(|k| mesh.pos[tri[k] as usize]);
            let normal = cross(sub(b, a), sub(c, a));
            for k in 0..3 {
                let [u, v] = mesh.tri_uv[i][k];
                assert!(
                    dist(mesh.pos[tri[k] as usize], face.surf.at(u, v)) < 1e-10,
                    "face {} {:?} vs {:?}",
                    mesh.tri_face[i],
                    mesh.pos[tri[k] as usize],
                    face.surf.at(u, v)
                );
                let alignment = dot(normal, face.surf.normal(u, v));
                assert!(if face.rev {
                    alignment < 0.
                } else {
                    alignment > 0.
                });
                assert!(directed.insert((tri[k], tri[(k + 1) % 3])));
            }
        }
        assert!(directed.iter().all(|&(i, j)| directed.contains(&(j, i))));
    }
}
