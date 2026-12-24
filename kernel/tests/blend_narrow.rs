//! Blends exactly as large as a face has room for: what is left of the face has no width.
use bzk::{gbrep::GBrep, gcreate::{Profile, Seg2, extrude}, geom::dist, gfillet::blend, gmass::volume};

/// A box of this ground and height 20 whose upper edges are blended by half its width.
fn top(a: f64, b: f64, fillet: bool) -> GBrep {
    let q = [[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]];
    let sides = (0..4).map(|k| Seg2::Line { a: q[k], b: q[(k + 1) % 4] }).collect();
    let g = extrude(&Profile { o: [0.0; 3], n: [0.0, 0.0, 1.0], x: [1.0, 0.0, 0.0], loops: vec![sides] }, 20.0).unwrap();
    let up = |e: usize| [g.edges[e].v0, g.edges[e].v1].iter().all(|&v| g.verts[v].p[2] > 19.0);
    let edges: Vec<usize> = (0..g.edges.len()).filter(|&e| up(e)).collect();
    assert_eq!(edges.len(), 4);
    blend(&g, &edges, a / 2.0, fillet).unwrap()
}

fn is(g: &GBrep, faces: usize, want: f64) {
    let v = volume(g).unwrap();
    assert!((v - want).abs() < 1e-7 * want, "{v} for {want}");
    assert_eq!((g.solids.len(), g.shells.len(), g.faces.len()), (1, 1, faces));
    for f in 0..g.faces.len() {
        assert!(!g.faces[f].wires.is_empty() && g.faces[f].wires.iter().all(|w| !w.is_empty()));
    }
    for e in &g.edges {
        if let Some(c) = &e.curve {
            assert!(dist(c.at(e.t0), c.at(0.5 * (e.t0 + e.t1))) > 1e-3, "an edge without length");
        }
    }
    assert!(bzk::gcheck::pcurves_off(g, 1e-6).is_empty());
}

#[test]
fn to_a_point() {
    // A pyramid, and a cloister vault: two thirds of the box round it.
    is(&top(10.0, 10.0, false), 9, 1500.0 + 500.0 / 3.0);
    is(&top(10.0, 10.0, true), 9, 1500.0 + 1000.0 / 3.0);
}

#[test]
fn to_a_line() {
    // The same, with a roof or a half cylinder between its halves.
    is(&top(10.0, 16.0, false), 9, 2400.0 + 500.0 / 3.0 + 150.0);
    is(&top(10.0, 16.0, true), 9, 2400.0 + 1000.0 / 3.0 + 75.0 * std::f64::consts::PI);
}
