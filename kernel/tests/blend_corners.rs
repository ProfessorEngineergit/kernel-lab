//! All edges of a body with curved walls rounded: at each corner a ball touches the three faces.
//!
//! Rounding every edge of a convex body with a ball of radius r leaves all the points such balls inside it
//! reach: the body of the balls' centres K, grown by r. Its volume is V + A r + M r² + 4/3 π r³, with M = π h + π p / 2 for a
//! prism of height h over a base with perimeter p.
use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gfillet::blend,
    gmass::props,
    gprim::{box_brep, cylinder_brep},
    tess::tessellate,
};
use std::f64::consts::PI;

const Z: [f64; 3] = [0., 0., 1.];
const R: f64 = 20.;
const H: f64 = 12.;

/// The part of a disc of radius 20 with x > a, y > b.
fn part(a: f64, b: f64) -> GBrep {
    let disc = cylinder_brep([0.; 3], Z, [1., 0., 0.], R, H);
    boolean(&disc, &box_brep([a, b, -1.], [1., 0., 0.], [0., 1., 0.], Z, [50., 50., 20.]), BoolOp::Common).unwrap()
}

/// Area and perimeter of the part of a disc of radius q about the origin with x > a and y > b.
fn base(q: f64, a: f64, b: f64) -> (f64, f64) {
    let (t0, t1) = if b < -q { (-(a / q).acos(), (a / q).acos()) } else { ((b / q).asin(), (a / q).acos()) };
    let sector = 0.5 * q * q * (t1 - t0);
    let (p, s) = ([q * t0.cos(), q * t0.sin()], [q * t1.cos(), q * t1.sin()]);
    if b < -q {
        (sector - a * s[1], q * (t1 - t0) + 2. * s[1])
    } else {
        // Less the two triangles beside the corner (a, b).
        let area = sector - 0.5 * b * (p[0] - a) - 0.5 * a * (s[1] - b);
        (area, q * (t1 - t0) + (p[0] - a) + (s[1] - b))
    }
}

fn check(a: f64, b: f64, r: f64) {
    let g = part(a, b);
    let all: Vec<usize> = (0..g.edges.len()).filter(|&e| g.edges[e].curve.is_some()).collect();
    let h = blend(&g, &all, r, true).unwrap();
    let (s, p) = base(R - r, a + r, if b < -R { b } else { b + r });
    let l = H - 2. * r;
    let want = s * l + (2. * s + p * l) * r + (PI * l + 0.5 * PI * p) * r * r + 4. / 3. * PI * r.powi(3);
    let v = props(&h).unwrap().volume;
    assert!((v - want).abs() < 1e-6 * want, "{a} {b} {r}: {v} {want}");
    let m = tessellate(&h, 0.01, 0.1).unwrap();
    let mut open = std::collections::HashMap::new();
    for t in m.idx.chunks_exact(3) {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            *open.entry((a.min(b), a.max(b))).or_insert(0) += if a < b { 1 } else { -1 };
        }
    }
    assert!(open.values().all(|&x| x == 0));
}

#[test]
fn a_quarter_of_a_disc() {
    for r in [0.5, 2., 4.] {
        check(0., 0., r);
    }
}

#[test]
fn half_a_disc_and_a_segment() {
    for r in [0.5, 2.] {
        check(0., -30., r);
        check(10., -30., r);
        check(-7., -30., r);
    }
}
