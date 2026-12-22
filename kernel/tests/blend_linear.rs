//! Fillets with a radius that changes along the edge, against the volume the balls leave and closed forms.

use bzk::{
    gbrep::GBrep,
    geom::{P3, Surface, dist},
    gbool::{BoolOp, boolean},
    gfillet::{blend, blend_linear},
    gmass::volume,
    gprim::{box_brep, cylinder_brep, from_poly},
    poly::{Face, Solid},
    tess::tessellate,
};
use std::f64::consts::PI;

const X: P3 = [1., 0., 0.];
const Y: P3 = [0., 1., 0.];
const Z: P3 = [0., 0., 1.];

fn closed(g: &GBrep) {
    let m = tessellate(g, 0.01, 0.1).unwrap();
    let mut open = std::collections::HashMap::new();
    for t in m.idx.chunks_exact(3) {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            *open.entry((a.min(b), a.max(b))).or_insert(0) += if a < b { 1 } else { -1 };
        }
    }
    assert!(open.values().all(|&x| x == 0));
}

/// The edge between two corners and the radii in its own direction.
fn edge(g: &GBrep, a: P3, b: P3, r: [f64; 2]) -> (usize, [f64; 2]) {
    let at = |v: usize, p: P3| dist(g.verts[v].p, p) < 1e-9;
    (0..g.edges.len())
        .find_map(|i| {
            let e = &g.edges[i];
            if at(e.v0, a) && at(e.v1, b) {
                Some((i, r))
            } else {
                (at(e.v0, b) && at(e.v1, a)).then_some((i, [r[1], r[0]]))
            }
        })
        .unwrap()
}

/// A bar along y of the corner (0, 0): faces x = 0 and z = m x below; the ends y = 0 + c0 x and l + c1 x.
fn bar(m: f64, c: [f64; 2], l: f64) -> GBrep {
    let p = [[0., 0.], [20., 20. * m], [20., 30.], [0., 30.]];
    let at = |q: [f64; 2], k: usize| [q[0], [0., l][k] + c[k] * q[0], q[1]];
    let mut faces: Vec<Vec<P3>> = vec![p.iter().map(|&q| at(q, 0)).collect(), p.iter().rev().map(|&q| at(q, 1)).collect()];
    for k in 0..4 {
        let (a, b) = (p[k], p[(k + 1) % 4]);
        faces.push(vec![at(b, 0), at(a, 0), at(a, 1), at(b, 1)]);
    }
    from_poly(&Solid { faces: faces.into_iter().map(|l| Face::from_loops(vec![l])).collect() })
}

/// What no ball reaches in the corner x = 0, z = m x at the origin, r(y) = r0 + k y: over the plane x = 0
/// turned into sections across the edge. In a section at y the envelope is the highest reach.
/// The radii hold at y = o and o + l; `ends` gives the ends' y at x.
fn out_of_reach(m: f64, ends: &dyn Fn(f64) -> [f64; 2], o: f64, l: f64, r: [f64; 2]) -> f64 {
    let k = (r[1] - r[0]) / l;
    let r = [r[0] - k * o, r[1]];
    // Half the angle between the faces; the ball's centre in the section per radius.
    let half = 0.5 * (PI / 2. - m.atan());
    let (cx, w) = (1., (1. + m * m).sqrt());
    let cz = m * cx + w;
    // Depth along x from the edge to the contact on the lower face, per radius.
    let deep = m.atan().cos() / half.tan();
    // Lowest reach of the balls over x at y: the ball centred at s.
    let low = |x: f64, y: f64| {
        let z = |s: f64| {
            let r = r[0] + k * s;
            let d = r * r - (x - cx * r).powi(2) - (y - s).powi(2);
            if d > 0. { cz * r - d.sqrt() } else { 1e3 - d }
        };
        // The ball that touches it lies at most its slope times its radius away.
        let ry = r[0] + k * y;
        let (mut lo, mut hi) = (y - 1.5 * ry * k.abs() - 1e-9, y + 1.5 * ry * k.abs() + 1e-9);
        for _ in 0..100 {
            let (a, b) = (lo + (hi - lo) * 0.382, lo + (hi - lo) * 0.618);
            if z(a) > z(b) { lo = a } else { hi = b }
        }
        z(0.5 * (lo + hi))
    };
    let (n, q) = (160, 400);
    let mut v = 0.;
    // Coordinates (x / r(y), y) follow the taper; u squared takes the wall's upright tangent.
    for j in 0..q {
        let u = (j as f64 + 0.5) / q as f64;
        let xi = deep * u * u;
        // y between the ends where x = xi r(y).
        let end = |i: usize| (0..60).fold(o + l * i as f64, |y, _| ends(xi * (r[0] + k * y))[i]);
        let (a, b) = (end(0), end(1));
        for i in 0..n {
            let y = a + (b - a) * (i as f64 + 0.5) / n as f64;
            let ry = r[0] + k * y;
            let x = xi * ry;
            v += (low(x, y) - m * x).max(0.) * ry * (b - a) / n as f64 * deep * 2. * u / q as f64;
        }
    }
    v
}

#[test]
fn a_radius_that_changes_along_an_edge() {
    for (m, c) in [(0., [0., 0.]), (0.5, [0., 0.]), (-0.6, [0.3, -0.4]), (0.3, [-0.5, 0.2])] {
        let g = bar(m, c, 30.);
        let v = volume(&g).unwrap();
        for r in [[1., 3.], [4., 0.5], [0.3, 0.6], [2., 2.]] {
            let f = blend_linear(&g, &[edge(&g, [0.; 3], [0., 30., 0.], r)]).unwrap();
            closed(&f);
            assert_eq!(f.faces.len(), 7);
            let (got, want) = (v - volume(&f).unwrap(), out_of_reach(m, &|x| [c[0] * x, 30. + c[1] * x], 0., 30., r));
assert!((got - want).abs() < 1e-5 * want, "{m} {c:?} {r:?}: {got} {want}");
        }
    }
}

#[test]
fn several_edges_and_refusals() {
    let g = box_brep([0.; 3], X, Y, Z, [30., 20., 10.]);
    let v = volume(&g).unwrap();
    let e = edge(&g, [0.; 3], [0., 20., 0.], [1., 2.]);
    let f = edge(&g, [30., 0., 10.], [30., 20., 10.], [2., 1.]);
    let one = v - volume(&blend_linear(&g, &[e]).unwrap()).unwrap();
    let both = blend_linear(&g, &[e, f]).unwrap();
    closed(&both);
    assert!((v - volume(&both).unwrap() - 2. * one).abs() < 1e-9 * v);
    // The balls' tilt takes a little less than round sections: of second order in the slope.
    let round = (1. - PI / 4.) * 20. * 7. / 3.;
    assert!(one < round && one > round * (1. - 0.05f64.powi(2) * 2.));
    // One radius all along: as `blend` does it.
    let a = blend_linear(&g, &[(e.0, [1.5; 2])]).unwrap();
    let b = blend(&g, &[e.0], 1.5, true).unwrap();
    assert!((volume(&a).unwrap() - volume(&b).unwrap()).abs() < 1e-9 * v);
    assert!(a.faces.iter().any(|f| matches!(f.surf, Surface::Cyl(..))));
    // Edges that meet, a radius wider than the face, none at all.
    let next = edge(&g, [0.; 3], [30., 0., 0.], [1., 2.]);
    assert!(blend_linear(&g, &[e, next]).is_err());
    assert!(blend_linear(&g, &[edge(&g, [0.; 3], [0., 20., 0.], [1., 10.5])]).is_err());
    assert!(blend_linear(&g, &[(e.0, [0., 1.])]).is_err());
}

/// Up to walls that are parts of an upright cylinder.
#[test]
fn a_changing_radius_up_to_round_walls() {
    for m in [0., 0.4, -0.3] {
        let wall = cylinder_brep([8., 20., -30.], Z, X, 18., 90.);
        let g = boolean(&bar(m, [0.; 2], 40.), &wall, BoolOp::Common).unwrap();
        let v = volume(&g).unwrap();
        let ends = |x: f64| [-1., 1.].map(|s: f64| 20. + s * (18f64.powi(2) - (x - 8.) * (x - 8.)).sqrt());
        let [a, b] = ends(0.);
        for r in [[1., 3.], [4., 0.5], [0.3, 0.6], [2., 2.]] {
            let f = blend_linear(&g, &[edge(&g, [0., a, 0.], [0., b, 0.], r)]).unwrap();
            closed(&f);
            let (got, want) = (v - volume(&f).unwrap(), out_of_reach(m, &ends, a, b - a, r));
            assert!((got - want).abs() < 1e-5 * want, "{m} {r:?}: {got} {want}");
        }
    }
}
