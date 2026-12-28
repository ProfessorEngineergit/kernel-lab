//! Imports where the file's edges do not lie on the faces they bound: the edges are recomputed
//! from the faces, or the file is refused.
use bzk::{
    geom::Shared,
    gbrep::GBrep,
    geom::{cross, dot, Curve, Knots, Nurbs, NurbsS, Surface, P3},
    gmass::volume,
    gprim::box_brep,
    stepin, stepout,
    tess::tessellate,
};

fn cube() -> GBrep {
    box_brep([0.0; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [10.0; 3])
}

fn read(g: &GBrep) -> Result<GBrep, String> {
    stepin::import(stepout::export(g).as_bytes())
}

/// The volume inside a triangle mesh of the body.
fn mesh_volume(g: &GBrep, deflection: f64) -> f64 {
    let m = tessellate(g, deflection, 0.05).unwrap();
    let p = |i: u32| m.pos[i as usize];
    m.idx.chunks_exact(3).map(|t| dot(p(t[0]), cross(p(t[1]), p(t[2])))).sum::<f64>() / 6.0
}

/// Replaces edge e, a line, by a cubic that bulges by `by` in the middle.
fn bulge(g: &mut GBrep, e: usize, by: P3) {
    let ed = &mut g.edges[e];
    let c = ed.curve.clone().unwrap();
    let at = |x: f64, s: f64| {
        let p = c.at(ed.t0 + (ed.t1 - ed.t0) * x);
        [0, 1, 2].map(|i| p[i] + s * by[i] * 4.0 / 3.0)
    };
    let poles = [at(0.0, 0.0), at(1.0 / 3.0, 1.0), at(2.0 / 3.0, 1.0), at(1.0, 0.0)];
    ed.curve = Some(Curve::Nurbs(Shared::new(Nurbs::new(3, &poles, None, &[0.0, 1.0], &[4, 4]))));
    (ed.t0, ed.t1) = (0.0, 1.0);
}

#[test]
fn an_edge_beside_its_faces_is_recomputed_from_them() {
    let mut g = cube();
    for e in 0..g.edges.len() {
        bulge(&mut g, e, [1.5e-3, 1e-3, 2e-3].map(|x| x * (e as f64 / 12.0)));
    }
    let r = read(&g).unwrap();
    assert_eq!((r.faces.len(), r.edges.len()), (6, 12));
    let v = volume(&r).unwrap();
    assert!((v - 1000.0).abs() < 1e-6, "volume {v}");
    for e in &r.edges {
        let (a, b, m) = (r.verts[e.v0].p, r.verts[e.v1].p, e.curve.as_ref().unwrap().at(0.5 * (e.t0 + e.t1)));
        assert!((0..3).all(|i| (m[i] - 0.5 * (a[i] + b[i])).abs() < 1e-7));
    }
}

#[test]
fn an_edge_far_from_its_faces_is_refused() {
    let mut g = cube();
    bulge(&mut g, 0, [0.6; 3]);
    assert!(read(&g).is_err());
}

#[test]
fn a_surface_ending_short_of_its_edge_goes_on_to_it() {
    // The lid as a spline patch that stops 1e-4 before the box does.
    let mut g = cube();
    let top = g.faces.iter().position(|f| matches!(f.surf, Surface::Plane(a) if a.z[2] > 0.9)).unwrap();
    let (lo, hi) = (1e-4, 10.0 - 1e-4);
    let pw = [[lo, lo], [lo, hi], [hi, lo], [hi, hi]].iter().map(|p| [p[0], p[1], 10.0, 1.0]).collect();
    let k = || Knots::from_mults(1, &[0.0, 1.0], &[2, 2]);
    g.faces[top].surf = Surface::Nurbs(Shared::new(NurbsS::new(k(), k(), pw, false, 1e-7)));
    let r = read(&g).unwrap();
    let v = mesh_volume(&r, 1e-3);
    assert!((v - 1000.0).abs() < 1e-6, "volume {v}");
}
