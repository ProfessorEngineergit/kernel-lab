//! Vertices of more than three walls, which come apart when the walls move.

use bzk::{
    gbrep::{GBrep, GEdge, GFace, GVert},
    geom::{Ax, Curve, P2, P3, Surface, cross, dot, len, sub, unit},
    gmass::volume,
    gshell::shell,
};

/// The pyramid of height h over the convex polygon, its apex over the origin.
fn pyramid(base: &[P2], h: f64) -> GBrep {
    let n = base.len();
    let mut p: Vec<P3> = base.iter().map(|q| [q[0], q[1], 0.]).collect();
    p.push([0., 0., h]);
    let mut loops: Vec<Vec<usize>> = vec![(0..n).rev().collect()];
    loops.extend((0..n).map(|i| vec![i, (i + 1) % n, n]));
    let (mut edges, mut faces): (Vec<GEdge>, Vec<GFace>) = Default::default();
    for l in &loops {
        let mut w = Vec::new();
        for k in 0..l.len() {
            let (i, j) = (l[k], l[(k + 1) % l.len()]);
            if let Some(e) = edges.iter().position(|e| (e.v0, e.v1) == (j, i)) {
                w.push((e, false));
                continue;
            }
            let d = sub(p[j], p[i]);
            edges.push(GEdge { curve: Some(Curve::Line { p: p[i], d: unit(d) }), t0: 0., t1: len(d), v0: i, v1: j, tol: 1e-7, pcs: vec![].into() });
            w.push((edges.len() - 1, true));
        }
        let x = unit(sub(p[l[1]], p[l[0]]));
        let z = unit(cross(x, sub(p[l[2]], p[l[1]])));
        faces.push(GFace { tag: 0, surf: Surface::Plane(Ax { o: p[l[0]], z, x, y: cross(z, x) }), rev: false, wires: vec![w].into(), tol: 1e-7 });
    }
    let shells = vec![(0..faces.len()).collect()];
    GBrep { verts: p.into_iter().map(|p| GVert { p, tol: 1e-7 }).collect(), edges, faces, shells, solids: vec![vec![0]] }
}

/// The area at height z of what lies t or more behind every side of the pyramid.
fn section(base: &[P2], h: f64, t: f64, z: f64) -> f64 {
    let n = base.len();
    let mut poly: Vec<P2> = vec![[-1e3, -1e3], [1e3, -1e3], [1e3, 1e3], [-1e3, 1e3]];
    for i in 0..n {
        let (a, b) = (base[i], base[(i + 1) % n]);
        let (p, q) = ([a[0], a[1], 0.], [b[0], b[1], 0.]);
        let m = unit(cross(sub(q, p), sub([0., 0., h], p)));
        let f = |x: P2| dot(sub([x[0], x[1], z], p), m) + t;
        let mut out = Vec::new();
        for k in 0..poly.len() {
            let (u, v) = (poly[k], poly[(k + 1) % poly.len()]);
            let (fu, fv) = (f(u), f(v));
            if fu <= 0. {
                out.push(u);
            }
            if fu * fv < 0. {
                let s = fu / (fu - fv);
                out.push([u[0] + (v[0] - u[0]) * s, u[1] + (v[1] - u[1]) * s]);
            }
        }
        poly = out;
        if poly.is_empty() {
            return 0.;
        }
    }
    (0..poly.len()).map(|k| { let (a, b) = (poly[k], poly[(k + 1) % poly.len()]); 0.5 * (a[0] * b[1] - a[1] * b[0]) }).sum()
}

#[test]
fn an_apex_becomes_a_ridge() {
    // Sides 20 and 12 long: the steep and the flat walls move the apex down by different amounts.
    let (a, b, h, t) = (10., 6., 12., 1.);
    let g = pyramid(&[[-a, -b], [a, -b], [a, b], [-a, b]], h);
    let solid = 4. * a * b * h / 3.;
    assert!((volume(&g).unwrap() - solid).abs() < 1e-9);
    // Half widths of the hollow a (1 - z/h) - t l/h, l the wall's height along its slope.
    let half = |a: f64| (a - t * f64::hypot(h, a) / h, a / h);
    let ((p, q), (r, s)) = (half(a), half(b));
    let top = (p / q).min(r / s);
    let inner = 4. * (p * r * top - (p * s + q * r) * top * top / 2. + q * s * top * top * top / 3.);
    let out = shell(&g, &[0], t).unwrap();
    let v = volume(&out).unwrap();
    assert!((v - (solid - inner)).abs() < 1e-9 * solid, "{v} != {}", solid - inner);
    // The hollow has two vertices and one edge at the top.
    assert_eq!((out.verts.len(), out.edges.len(), out.faces.len()), (5 + 6, 8 + 9, 4 + 4 + 1));
}

#[test]
fn a_square_apex_stays_a_point() {
    let g = pyramid(&[[-8., -8.], [8., -8.], [8., 8.], [-8., 8.]], 12.);
    let out = shell(&g, &[0], 1.).unwrap();
    assert_eq!(out.verts.len(), 10);
}

#[test]
fn five_walls_leave_two_new_edges() {
    let base = [[-9., -5.], [4., -8.], [11., -1.], [6., 7.], [-7., 6.]];
    let (h, t) = (14., 0.8);
    let g = pyramid(&base, h);
    let solid = volume(&g).unwrap();
    let n = 40000;
    let inner: f64 = (0..n).map(|k| { let d = h / n as f64; section(&base, h, t, (k as f64 + 0.5) * d) * d }).sum();
    let out = shell(&g, &[0], t).unwrap();
    let v = volume(&out).unwrap();
    assert!((v - (solid - inner)).abs() < 1e-6 * solid, "{v} != {}", solid - inner);
    assert_eq!((out.verts.len(), out.edges.len()), (6 + 8, 10 + 12));
}
