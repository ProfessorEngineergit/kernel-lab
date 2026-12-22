//! A fillet along an elliptical edge that ends at walls, against the volume the rolling ball
//! leaves, integrated over the plan view.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    geom::{P3, cross, dist, unit},
    gfillet::blend,
    gprim::{box_brep, cylinder_brep},
    tess::tessellate,
};
use std::f64::consts::TAU;

const X: P3 = [1., 0., 0.];
const Y: P3 = [0., 1., 0.];
const Z: P3 = [0., 0., 1.];
const M: f64 = 0.4;
const R: f64 = 10.;

/// Closed, and the volume by a fine mesh.
fn mesh_volume(g: &GBrep) -> f64 {
    let m = tessellate(g, 2e-5, 0.03).unwrap();
    let mut open = std::collections::HashMap::new();
    let mut v = 0.;
    for t in m.idx.chunks_exact(3) {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            *open.entry((a.min(b), a.max(b))).or_insert(0) += if a < b { 1 } else { -1 };
        }
        let p = [t[0], t[1], t[2]].map(|i| m.pos[i as usize]);
        let n = cross(p[1], p[2]);
        v += (p[0][0] * n[0] + p[0][1] * n[1] + p[0][2] * n[2]) / 6.;
    }
    assert!(open.values().all(|&x| x == 0));
    v
}

/// What a ball of radius s cannot reach under the plane z = M x, inside (side 1) or outside (-1) the
/// cylinder of radius R about z, where x > 2 and y > 3.
fn out_of_reach(s: f64, side: f64) -> f64 {
    let w = (1. + M * M).sqrt();
    let q = R - side * s;
    // Highest point of the balls whose centres are s below the plane, at distance q from the axis.
    let top = |x: f64, y: f64| {
        let z = |a: f64| {
            let c = [q * a.cos(), q * a.sin()];
            let d = (x - c[0]).powi(2) + (y - c[1]).powi(2);
            if d < s * s { M * c[0] - s * w + (s * s - d).sqrt() } else { -1e3 - d }
        };
        let a = y.atan2(x);
        let h = 0.999 * (s * s - (x.hypot(y) - q).powi(2)).max(0.).sqrt() / q.min(R) + 1e-9;
        let (mut lo, mut hi) = (a - h, a + h);
        for _ in 0..90 {
            let (p, r) = (lo + (hi - lo) * 0.382, lo + (hi - lo) * 0.618);
            if z(p) < z(r) { lo = p } else { hi = r }
        }
        z(0.5 * (lo + hi))
    };
    // Distances from the axis up to where the plane's contact can be.
    let depth = (s * (1. + M / w)).min(0.999 * R);
    let (n, m) = (500, 400);
    let mut v = 0.;
    for i in 0..n {
        let u = (i as f64 + 0.5) / n as f64;
        let rho = R - side * depth * u * u;
        let (a, b) = ((3f64 / rho).asin(), (2f64 / rho).acos());
        for j in 0..m {
            let t = a + (b - a) * (j as f64 + 0.5) / m as f64;
            let (x, y) = (rho * t.cos(), rho * t.sin());
            // A ball touching the plane straight above.
            let c = (x + s * M / w).hypot(y);
            if side * (q - c) >= 0. {
                continue;
            }
            v += (M * x - top(x, y)).max(0.) * rho * (b - a) / m as f64 * 2. * depth * u / n as f64;
        }
    }
    v
}

fn part(side: f64) -> GBrep {
    let c = cylinder_brep([0., 0., -20.], Z, X, R, 40.);
    let b = box_brep([2., 3., -10.], X, Y, Z, [22., 19., 30.]);
    let g = boolean(&b, &c, if side > 0. { BoolOp::Common } else { BoolOp::Cut }).unwrap();
    let n = unit([-M, 0., 1.]);
    let x = unit([1., 0., M]);
    boolean(&g, &box_brep([-60. * x[0], -60., -60. * x[2]], x, Y, n, [120., 120., 60.]), BoolOp::Cut).unwrap()
}

#[test]
fn a_fillet_on_an_ellipse_ends_at_walls() {
    for side in [1., -1.] {
        let g = part(side);
        let a = TAU / 8.;
        let p = [R * a.cos(), R * a.sin(), M * R * a.cos()];
        let d = |e: &bzk::gbrep::GEdge| {
            let c = e.curve.as_ref().unwrap();
            (0..=400).map(|k| dist(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 400.), p)).fold(f64::INFINITY, f64::min)
        };
        let e = (0..g.edges.len()).filter(|&i| g.edges[i].curve.is_some()).min_by(|&a, &b| d(&g.edges[a]).total_cmp(&d(&g.edges[b]))).unwrap();
        let before = mesh_volume(&g);
        for s in [0.6, 1.3, 2.2] {
            let r = blend(&g, &[e], s, true).unwrap();
            assert_eq!(r.faces.len(), g.faces.len() + 1);
            let (got, want) = (before - mesh_volume(&r), out_of_reach(s, side));
// The mesh stays 2e-5 off either part's curved faces.
            assert!((got - want).abs() < 4e-4 * s, "side {side} size {s}: {got} {want}");
        }
    }
}
