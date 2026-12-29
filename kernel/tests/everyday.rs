//! Things done to ordinary bodies whose walls are ellipses and splines or whose top leans: hollowed with a wall
//! thicker than the rounds, faces pushed, bevels where bodies meet. What each adds or takes is worked out by hand.
use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude, extrude_face},
    geom::{P3, Surface, dist, dot, len, mul, unit},
    gfillet::blend,
    gmass::props,
    gshell::{pick_faces, shell},
};
use std::f64::consts::PI;

fn vol(g: &GBrep) -> f64 {
    props(g).unwrap().volume
}

fn edge(g: &GBrep, p: P3) -> usize {
    let d = |e: usize| {
        let ed = &g.edges[e];
        ed.curve.as_ref().map_or(f64::INFINITY, |c| (0..=64).map(|k| dist(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 64.), p)).fold(f64::INFINITY, f64::min))
    };
    (0..g.edges.len()).min_by(|&a, &b| d(a).total_cmp(&d(b))).unwrap()
}

fn prism(l: Vec<Seg2>, z: f64, h: f64) -> GBrep {
    extrude(&Profile { o: [0., 0., z], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![l] }, h).unwrap()
}

/// The body up to a plane that leans by a about the y axis and is at the height h above the origin.
fn below(g: &GBrep, h: f64, a: f64) -> GBrep {
    let (x, y) = bzk::gsplit::split_plane(g, [0., 0., h], [-a.sin(), 0., a.cos()]).unwrap();
    if x.verts.iter().any(|v| v.p[2] < 1e-9) { x } else { y }
}

fn ellipse() -> Vec<Seg2> {
    vec![Seg2::Ellipse { c: [0., 0.], major: [25., 0.], minor: 12., arc: None }]
}

/// A rectangle with rounded corners, 2 w by 2 h.
fn rounded(w: f64, h: f64, r: f64) -> Vec<Seg2> {
    let mid = [[w - r, r - h], [w - r, h - r], [r - w, h - r], [r - w, r - h]];
    let at = |k: usize, turns: f64| {
        let a = 0.5 * PI * (k as f64 - 1. + turns);
        [mid[k % 4][0] + r * a.cos(), mid[k % 4][1] + r * a.sin()]
    };
    (0..4).flat_map(|k| [Seg2::Arc { a: at(k, 0.), m: at(k, 0.5), b: at(k, 1.) }, Seg2::Line { a: at(k, 1.), b: at((k + 1) % 4, 0.) }]).collect()
}

fn top(g: &GBrep, lean: f64) -> usize {
    let n = [-lean.sin(), 0., lean.cos()];
    (0..g.faces.len()).find(|&f| matches!(&g.faces[f].surf, Surface::Plane(a) if dot(mul(a.z, if g.faces[f].rev { -1. } else { 1. }), n) > 1. - 1e-9)).unwrap()
}

fn around(g: &GBrep, f: usize) -> Vec<usize> {
    g.faces[f].wires.iter().flatten().map(|u| u.0).collect()
}

fn same(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-5 * b.abs(), "{a} for {b}");
}

/// The hollow of a body whose rounds at the opened face are smaller than the wall is thick goes straight up.
#[test]
fn a_wall_thicker_than_the_rounds() {
    let (t, r) = (2., 1.5);
    let n = 200_000;
    let girth: f64 = (0..n).map(|k| 2. * PI * (k as f64 + 0.5) / n as f64).map(|x| (25. * x.sin()).hypot(12. * x.cos()) * 2. * PI / n as f64).sum();
    let bodies = [
        (vec![Seg2::Circle { c: [0., 0.], r: 12. }], PI * 100.),
        (ellipse(), PI * 25. * 12. - girth * t + PI * t * t),
        // (Upright rounds a little larger than the wall, which has a small one behind them.)
        (rounded(20., 10., 2.5), 36. * 16. - (4. - PI) * 0.25),
    ];
    for (l, area) in &bodies {
        for lean in [0., 0.05, 0.3f64] {
            let g = below(&prism(l.clone(), 0., 40.), 18., lean);
            let g = blend(&g, &around(&g, top(&g, lean)), r, true).unwrap();
            let s = shell(&g, &[top(&g, lean)], t).unwrap_or_else(|e| panic!("{lean} {area}: {e}"));
            assert_eq!(s.solids.len(), 1);
            same(vol(&g) - vol(&s), area * (18. - t));
        }
    }
}

/// A face of ellipses and splines pushed. The round along its border goes with it: the body grows by the area the
/// top had without the round times the way. (Where rounds meet in a hollow edge they stay, and the face leaves a step.)
#[test]
fn a_face_with_a_round_along_a_free_border() {
    let notched = vec![
        Seg2::Line { a: [-20., -10.], b: [-6., -10.] },
        Seg2::Arc { a: [-6., -10.], m: [0., -4.], b: [6., -10.] },
        Seg2::Line { a: [6., -10.], b: [20., -10.] },
        Seg2::Line { a: [20., -10.], b: [20., 10.] },
        Seg2::Line { a: [20., 10.], b: [-20., 10.] },
        Seg2::Line { a: [-20., 10.], b: [-20., -10.] },
    ];
    for (l, along) in [(ellipse(), true), (notched, false)] {
        let g = below(&prism(l, 0., 40.), 20., 0.05);
        let flat = |g: &GBrep| bzk::gmass::face_props(g, top(g, 0.05)).unwrap().area;
        let whole = flat(&g);
        let g = blend(&g, &around(&g, top(&g, 0.05)), 1.5, true).unwrap();
        let f = top(&g, 0.05);
        let area = if along { whole } else { flat(&g) };
        assert!(extrude_face(&g, f, 3.).unwrap().faces.len() < 24);
        for d in [3., 0.4, -0.4] {
            let h = bzk::gedit::pull(&g, &[f], d).unwrap();
            assert_eq!(h.solids.len(), 1);
            same(vol(&h) - vol(&g), area * d);
            assert!(h.faces.len() <= g.faces.len() + 8, "{} faces from {}", h.faces.len(), g.faces.len());
        }
    }
}

/// What a bevel or round takes or adds along the edge, by its sections across.
fn along(g: &GBrep, e: usize, r: f64, round: bool) -> f64 {
    let ed = &g.edges[e];
    let c = ed.curve.as_ref().unwrap();
    let fs: Vec<usize> = (0..g.faces.len()).filter(|&f| g.faces[f].wires.iter().flatten().any(|u| u.0 == e)).collect();
    let n = 400;
    (0..n).map(|k| {
        let (p, d) = c.d1(ed.t0 + (ed.t1 - ed.t0) * (k as f64 + 0.5) / n as f64);
        let [a, b] = [fs[0], fs[1]].map(|f| {
            let s = &g.faces[f].surf;
            let q = s.invert(p, None);
            mul(unit(s.normal(q[0], q[1])), if g.faces[f].rev { -1. } else { 1. })
        });
        let turn = dot(a, b).clamp(-1., 1.).acos();
        let x = if round { r * r * ((0.5 * turn).tan() - 0.5 * turn) } else { 0.5 * r * r * turn.sin() };
        x * len(d) * (ed.t1 - ed.t0) / n as f64
    }).sum()
}

/// Bevels and rounds along the foot of a boss that stands on a tube or on a ball, across the seams of both.
#[test]
fn the_foot_of_a_boss_on_a_round_body() {
    let circle = |r: f64| vec![Seg2::Circle { c: [0., 0.], r }];
    let tube = {
        let p = |r: f64| Profile { o: [-30., 0., 0.], n: [1., 0., 0.], x: [0., 1., 0.], loops: vec![vec![Seg2::Circle { c: [0., 0.], r }]] };
        extrude(&p(15.), 60.).unwrap()
    };
    let ball = bzk::gprim::sphere_brep([0.; 3], [0., 0., 1.], [1., 0., 0.], 16.);
    for (g, reach) in [(tube, 15.), (ball, 16.)] {
        for lean in [0., 0.3f64] {
            let pin = extrude(&Profile { o: [0.; 3], n: [lean.sin(), 0., lean.cos()], x: [lean.cos(), 0., -lean.sin()], loops: vec![circle(6.)] }, 30.).unwrap();
            let g = boolean(&g, &pin, BoolOp::Fuse).unwrap();
            // All pieces of the foot.
            let foot: Vec<usize> = (0..g.edges.len()).filter(|&e| {
                let ed = &g.edges[e];
                ed.curve.as_ref().is_some_and(|c| (0..=4).all(|k| {
                    let p = c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 4.);
                    let on = if reach == 15. { p[1].hypot(p[2]) } else { len(p) };
                    let q = [lean.sin(), 0., lean.cos()];
                    (on - reach).abs() < 1e-5 && (len(bzk::geom::cross(p, q)) - 6.).abs() < 1e-5
                }))
            }).collect();
            assert!(!foot.is_empty());
            for round in [true, false] {
                let r = 0.8;
                let h = blend(&g, &foot, r, round).unwrap_or_else(|e| panic!("{reach} {lean} {round}: {e}"));
                let (by, want) = (vol(&h) - vol(&g), foot.iter().map(|&e| along(&g, e, r, round)).sum::<f64>());
                assert!((by - want).abs() < 0.12 * want, "{reach} {lean} {round}: {by} for {want}");
            }
        }
    }
}

/// (Walls of an opening are found where they are picked.)
#[test]
fn and_opened_at_its_side() {
    let g = prism(rounded(20., 10., 2.5), 0., 18.);
    let s = shell(&g, &pick_faces(&g, &[[0., -10., 9.]]).unwrap(), 2.).unwrap();
    assert_eq!(s.solids.len(), 1);
    assert!(edge(&s, [0., -10., 2.]) < s.edges.len());
}
