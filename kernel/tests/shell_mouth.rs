//! Solids with a round along the opened face, or beside it round a corner of its own: hollowed by way of another
//! face, and where rounds meet in a concave edge. What the hollow holds is told from its flat ends' areas.
use bzk::{
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude},
    gfillet::blend,
    gmass::props,
    gshell::{pick_faces, shell},
};
use std::f64::consts::PI;

const BOTTOM: [f64; 3] = [-20., -10., 0.];
const TOP: [f64; 3] = [-20., -10., 20.];
const SIDE: [f64; 3] = [-5., -20., 11.];

fn vol(g: &GBrep) -> f64 {
    props(g).unwrap().volume
}

fn edge(g: &GBrep, p: [f64; 3]) -> usize {
    let d = |e: usize| {
        let ed = &g.edges[e];
        ed.curve.as_ref().map_or(f64::INFINITY, |c| (0..=64).map(|k| bzk::geom::dist(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 64.), p)).fold(f64::INFINITY, f64::min))
    };
    (0..g.edges.len()).min_by(|&a, &b| d(a).total_cmp(&d(b))).unwrap()
}

fn prism(p: &[[f64; 2]]) -> GBrep {
    let l = (0..p.len()).map(|k| Seg2::Line { a: p[k], b: p[(k + 1) % p.len()] }).collect();
    extrude(&Profile { o: [0.; 3], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![l] }, 20.).unwrap()
}

/// 60 by 40 by 20, its upright edges rounded by 1, the ones below by r.
fn block(r: f64) -> GBrep {
    let g = prism(&[[-30., -20.], [30., -20.], [30., 20.], [-30., 20.]]);
    let e = [[-30., -20., 10.], [30., -20., 10.], [30., 20., 10.], [-30., 20., 10.]].map(|p| edge(&g, p));
    let g = blend(&g, &e, 1., true).unwrap();
    let e = [[0., -20., 0.], [30., 0., 0.], [0., 20., 0.], [-30., 0., 0.]].map(|p| edge(&g, p));
    blend(&g, &e, r, true).unwrap()
}

/// The same without a quarter of it, its upright edges sharp.
fn corner(r: f64) -> GBrep {
    let g = prism(&[[-30., -20.], [30., -20.], [30., 0.], [0., 0.], [0., 20.], [-30., 20.]]);
    let e = [[0., -20., 0.], [30., -10., 0.], [15., 0., 0.], [0., 10., 0.], [-15., 20., 0.], [-30., 0., 0.]].map(|p| edge(&g, p));
    blend(&g, &e, r, true).unwrap()
}

/// The volume taken out.
fn taken(g: &GBrep, open: &[[f64; 3]], t: f64) -> f64 {
    let s = shell(g, &pick_faces(g, open).unwrap(), t).unwrap_or_else(|e| panic!("{open:?} {t}: {e}"));
    assert!(bzk::gcheck::pcurves_off(&s, 1e-7).is_empty());
    assert_eq!(s.solids.len(), 1);
    let m = bzk::tess::tessellate(&s, 0.01, 0.2).unwrap();
    let mut n = std::collections::HashMap::new();
    for t in m.idx.chunks(3) {
        for k in 0..3 {
            *n.entry((t[k], t[(k + 1) % 3])).or_insert(0) += 1;
        }
    }
    assert!(n.iter().all(|(&(a, b), &k)| k == 1 && n.get(&(b, a)) == Some(&1)), "the mesh does not close");
    vol(g) - vol(&s)
}

fn same(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-6 * b.abs(), "{a} for {b}");
}

/// What a round of radius r holds of sections that shrink by the round's inset.
fn sum(r: f64, area: impl Fn(f64) -> f64) -> f64 {
    let n = 4000;
    let f = |a: f64| area(r - r * a.sin()) * r * a.sin();
    // z = r - r cos(a) from the flat end on: dz = r sin(a) da
    (0..=n).map(|k| f(0.5 * PI * k as f64 / n as f64) * if k == 0 || k == n { 1. } else { 2. + 2. * (k % 2) as f64 }).sum::<f64>() * 0.5 * PI / n as f64 / 3.
}

#[test]
fn through_a_face_with_a_round_along_it() {
    // The upright rounds are gone inside, the ones below have the radius 2.
    let (g, t) = (block(4.), 2.);
    let room = 56. * 36. * 14. + sum(2., |d| (56. - 2. * d) * (36. - 2. * d));
    let (top, bottom, side) = (56. * 36. * t, 52. * 32. * t, 56. * 14. * t);
    same(taken(&g, &[TOP], t), room + top);
    same(taken(&g, &[BOTTOM], t), room + bottom);
    same(taken(&g, &[SIDE], t), room + side);
    same(taken(&g, &[TOP, SIDE], t), room + top + side + 56. * t * t);
}

#[test]
fn with_a_thin_wall() {
    let (g, t) = (block(4.), 0.8);
    let top = (58.4 * 38.4 - (4. - PI) * 0.04) * t;
    let room = taken(&g, &[TOP], t) - top;
    same(taken(&g, &[BOTTOM], t), room + 52. * 32. * t);
    same(taken(&g, &[SIDE], t), room + 58. * 15.2 * t);
}

#[test]
fn rounds_that_meet_in_a_concave_edge() {
    let (g, t) = (corner(4.), 2.);
    // (Round the concave edge the hollow comes nearer to the corner than two flat walls that meet.)
    let top = (56. * 36. - 600. + (4. - PI)) * t;
    let room = taken(&g, &[TOP], t) - top;
    same(taken(&g, &[BOTTOM], t), room + (52. * 32. - 600.) * t);
    same(taken(&g, &[SIDE], t), room + 56. * 14. * t);
}

#[test]
fn and_bend_tighter_there_than_the_wall_is_thick() {
    for (r, t) in [(4., 3.), (1., 0.8)] {
        let g = corner(r);
        let q = r - t;
        let area = |d: f64| (60. - 2. * (t + d)) * (40. - 2. * (t + d)) - 600.;
        let room = area(0.) * (20. - t - r) + sum(q, area);
        same(taken(&g, &[TOP], t), room + area(0.) * t);
        same(taken(&g, &[BOTTOM], t), room + area(q) * t);
        same(taken(&g, &[SIDE], t), room + (60. - 2. * t) * (20. - t - r) * t);
    }
}
