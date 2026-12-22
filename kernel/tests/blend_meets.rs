//! Blended edges that meet at sharp vertices, as parts of runs that go on over rounded corners:
//! mitres (straight and round pieces, equal and unequal sides) and corners of three blends.
//! Volumes against closed forms or quadrature.

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    geom::{P3, cross, dist, dot},
    gfillet::blend,
    gmass::volume,
    gprim::{box_brep, cylinder_brep, from_poly},
    poly::{Face, Solid},
    tess::tessellate,
};
use std::f64::consts::PI;

/// Runs that meet are followed to their end, as single runs are. By default the picked edges alone are
/// blended where that is possible.
fn follow() {
    static SET: std::sync::Once = std::sync::Once::new();
    // Before the first blend of the process: every test starts here.
    SET.call_once(|| unsafe { std::env::set_var("BZK_BLEND_MEET_FIRST", "1") });
}

const X: P3 = [1., 0., 0.];
const Y: P3 = [0., 1., 0.];
const Z: P3 = [0., 0., 1.];

fn block(o: P3, l: [f64; 3]) -> GBrep {
    box_brep(o, X, Y, Z, l)
}

fn edge_at(g: &GBrep, p: P3) -> usize {
    let d = |e: &bzk::gbrep::GEdge| {
        let c = e.curve.as_ref().unwrap();
        (0..=200).map(|k| dist(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 200.), p)).fold(f64::INFINITY, f64::min)
    };
    (0..g.edges.len()).filter(|&i| g.edges[i].curve.is_some()).min_by(|&a, &b| d(&g.edges[a]).total_cmp(&d(&g.edges[b]))).unwrap()
}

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

/// Width of the removed section at depth d below the common face, and its area.
fn width(size: f64, round: bool, d: f64) -> f64 {
    if round { size - (size * size - (size - d) * (size - d)).max(0.).sqrt() } else { (size - d).max(0.) }
}

fn area(size: f64, round: bool) -> f64 {
    if round { (1. - PI / 4.) * size * size } else { 0.5 * size * size }
}

/// Integral over [0, b], with the root's steep start at 0 taken out.
fn quad(b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 20000;
    let h = b.sqrt() / n as f64;
    (0..n).map(|k| { let s = h * (k as f64 + 0.5); f(s * s) * 2. * s }).sum::<f64>() * h
}

fn taken(g: &GBrep, e: &[usize], size: f64, round: bool) -> f64 {
    let r = blend(g, e, size, round).unwrap();
    closed(&r);
    volume(g).unwrap() - volume(&r).unwrap()
}

/// The volume of a solid with spline faces, from a fine mesh.
fn meshed(g: &GBrep) -> f64 {
    let m = tessellate(g, 5e-5, 0.02).unwrap();
    m.idx.chunks_exact(3).map(|t| {
        let p = [0, 1, 2].map(|i| m.pos[t[i] as usize]);
        dot(p[0], cross(p[1], p[2])) / 6.
    }).sum::<f64>()
}

/// Compares what a blend takes away; within 1e-6, or 3e-4 where a mesh has to do.
fn takes(g: &GBrep, e: &[usize], size: f64, round: bool, want: f64) {
    let r = blend(g, e, size, round).unwrap();
    closed(&r);
    let (v, tol) = volume(&r).map_or_else(|| (meshed(&r), 3e-4), |v| (v, 1e-6));
    let got = volume(g).unwrap() - v;
    assert!((got - want).abs() < tol * want, "{size} {round}: {got} {want}");
}

/// A plate [0, 40] x [0, 30] x [0, 10] whose upright edges at x = 0 are rounded (radius 4).
fn plate() -> GBrep {
    let b = block([0.; 3], [40., 30., 10.]);
    let e = [edge_at(&b, [0., 0., 5.]), edge_at(&b, [0., 30., 5.])];
    blend(&b, &e, 4., true).unwrap()
}

/// Area of the plate's outline drawn in by w.
fn inner(w: f64) -> f64 {
    (40. - 2. * w) * (30. - 2. * w) - 2. * (1. - PI / 4.) * (4. - w) * (4. - w)
}

/// All round a plate with two rounded and two sharp corners.
#[test]
fn a_run_closes_over_sharp_corners() {
    follow();
    let g = plate();
    let e = [[20., 0., 10.], [40., 15., 10.], [20., 30., 10.]].map(|p| edge_at(&g, p));
    for (size, round) in [(1., true), (1., false), (2.5, true), (3.9, true), (3.5, false)] {
        let want = quad(size, |d| inner(0.) - inner(width(size, round, d)));
        takes(&g, &e, size, round, want);
        // Without the last edge: the run gets there round the corners.
        takes(&g, &e[..2], size, round, want);
    }
}

/// The same with the sharp corners' upright edges picked: a ball in either corner.
#[test]
fn runs_end_in_a_corner_of_three() {
    follow();
    let g = plate();
    let e = [[20., 0., 10.], [40., 15., 10.], [40., 0., 5.], [40., 30., 5.]].map(|p| edge_at(&g, p));
    for (size, round) in [(1., true), (3., true), (1., false), (3., false)] {
        // The three blends at one corner, between the corner and the ball's centre; against the
        // same corner of a box.
        let b = block([0.; 3], [20., 20., 10.]);
        let three = [[10., 0., 10.], [20., 10., 10.], [20., 0., 5.]].map(|p| edge_at(&b, p));
        let bv = 20. * 20. * 10. - volume(&blend(&b, &three, size, round).unwrap()).unwrap();
        let corner = bv - 50. * area(size, round);
        let want = quad(size, |d| inner(0.) - inner(width(size, round, d)));
        // Without the upright edges the two corners are mitres.
        let mitre = quad(size, |d| -width(size, round, d) * width(size, round, d));
        let want = want + 2. * (10. * area(size, round) + corner - mitre);
        takes(&g, &e, size, round, want);
    }
}

/// Blends as large as the rounded corners they go round, or larger: the drawn-in outline has
/// smaller rounds with depth, sharp corners once they are used up.
#[test]
fn a_blend_wider_than_the_corner_it_rounds() {
    follow();
    let g = plate();
    let e = [[20., 0., 10.], [40., 15., 10.]].map(|p| edge_at(&g, p));
    let inner = |w: f64| {
        let r = f64::max(4. - w, 0.);
        (40. - 2. * w) * (30. - 2. * w) - 2. * (1. - PI / 4.) * r * r
    };
    for size in [3.99, 4., 4.2, 6., 8.5] {
        for round in [true, false] {
            let want = quad(size, |d| inner(0.) - inner(width(size, round, d)));
            takes(&g, &e, size, round, want);
        }
    }
}

/// Mitres into an inner corner of the common face.
#[test]
fn a_mitre_at_an_inner_corner() {
    follow();
    let g = boolean(&plate(), &block([25., -1., -1.], [16., 12., 12.]), BoolOp::Cut).unwrap();
    let e = [[12., 0., 10.], [25., 5., 10.], [33., 11., 10.], [40., 20., 10.], [20., 30., 10.]].map(|p| edge_at(&g, p));
    for (size, round) in [(1., true), (1., false), (2.5, true), (3.9, true), (3.5, false)] {
        // The notch is as large as before, its corners sharp.
        let l = |w: f64| inner(w) - 15. * 11.;
        let want = quad(size, |d| l(0.) - l(width(size, round, d)));
        takes(&g, &e, size, round, want);
    }
}

/// Sides that lean differently: the blends meet the edge between them at different depths, and
/// the wider one goes on alone.
#[test]
fn a_mitre_between_unequal_sides() {
    follow();
    // A prism standing on [0, 20] x [0, 20], drawn in at the top by a (x = 0) and b (y = 0) over
    // its height 10; the outer sides upright.
    for (a, b) in [(4., 0.), (4., -3.), (1., 6.), (-2., -5.)] {
        let l = [[0., 0.], [20., 0.], [20., 20.], [0., 20.]];
        let lo: Vec<P3> = l.iter().map(|p| [p[0], p[1], 0.]).collect();
        let hi: Vec<P3> = l.iter().map(|p| [if p[0] == 0. { a } else { 20. }, if p[1] == 0. { b } else { 20. }, 10.]).collect();
        let mut faces = vec![lo.iter().rev().copied().collect::<Vec<_>>(), hi.clone()];
        for k in 0..4 {
            let j = (k + 1) % 4;
            faces.push(vec![lo[k], lo[j], hi[j], hi[k]]);
        }
        let g = from_poly(&Solid { faces: faces.into_iter().map(|l| Face::from_loops(vec![l])).collect() });
        let e = [edge_at(&g, [a, 10., 10.]), edge_at(&g, [10., b, 10.])];
        for (size, round) in [(1., true), (1., false), (2.5, true), (2.5, false)] {
            // The side at depth d below the top, and the blended one: from the side out to the blend.
            let edge = |lean: f64, d: f64| {
                let m = lean / 10.;
                let half = 0.5 * (PI / 2. + m.atan());
                let t = if round { size / half.tan() } else { size };
                let side = lean - m * d;
                // The contact with the side.
                let deep = t / (1. + m * m).sqrt();
                if d >= deep {
                    return side;
                }
                if round {
                    lean + t - (size * size - (size - d) * (size - d)).sqrt()
                } else {
                    let low = lean - m * deep;
                    lean + t + (low - lean - t) * d / deep
                }
            };
            let n = 200000;
            let mut want = 0.;
            for k in 0..n {
                let d = 2. * size * (k as f64 + 0.5) / n as f64;
                let (x0, y0) = (a - a / 10. * d, b - b / 10. * d);
                want += ((20. - x0) * (20. - y0) - (20. - edge(a, d)) * (20. - edge(b, d))) * 2. * size / n as f64;
            }
            let got = taken(&g, &e, size, round);
            assert!((got - want).abs() < 1e-5 * want, "{a} {b} {size} {round}: {got} {want}");
        }
    }
}

/// A round end cut off square: the arc meets the straight edge at an angle, the mitre is no plane
/// curve.
#[test]
fn a_mitre_between_a_round_and_a_straight_edge() {
    follow();
    let g = boolean(&cylinder_brep([0.; 3], Z, X, 10., 10.), &block([4., -20., -1.], [20., 40., 12.]), BoolOp::Cut).unwrap();
    let e = [edge_at(&g, [4., 0., 10.]), edge_at(&g, [-10., 0., 10.])];
    // A disc of radius r right of which x > c is missing.
    let disc = |r: f64, c: f64| r * r * (PI - (c / r).acos()) + c * (r * r - c * c).sqrt();
    for (size, round) in [(1., true), (1., false), (3., true), (3., false)] {
        let want = quad(size, |d| {
            let w = width(size, round, d);
            disc(10., 4.) - disc(10. - w, 4. - w)
        });
        let got = taken(&g, &e, size, round);
        assert!((got - want).abs() < 1e-6 * want, "{size} {round}: {got} {want}");
    }
}
