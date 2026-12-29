//! Rounds and bevels of everyday parts: a bevelled block rounded all over, where four edges meet in a corner; an
//! upright edge bevelled that runs out in a round along the foot; what stands on a floor, rounded.
use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude},
    gfillet::{Other, blend, chamfer},
    gmass::props,
    geom::Surface,
};
use std::f64::consts::PI;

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

fn all(g: &GBrep) -> Vec<usize> {
    (0..g.edges.len()).filter(|&e| g.edges[e].curve.is_some()).collect()
}

fn same(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-8 * b.abs(), "{a} for {b}");
}

fn sound(g: &GBrep) {
    assert_eq!(g.solids.len(), 1);
    assert!(bzk::gcheck::pcurves_off(g, 1e-7).is_empty());
    bzk::tess::tessellate(g, 0.02, 0.2).unwrap();
}

fn block(z: [f64; 2], a: [f64; 2]) -> GBrep {
    let p = [[-0.5 * a[0], -0.5 * a[1]], [0.5 * a[0], -0.5 * a[1]], [0.5 * a[0], 0.5 * a[1]], [-0.5 * a[0], 0.5 * a[1]]];
    let l = (0..4).map(|k| Seg2::Line { a: p[k], b: p[(k + 1) % 4] }).collect();
    extrude(&Profile { o: [0., 0., z[0]], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![l] }, z[1] - z[0]).unwrap()
}

fn round_the_top(g: &GBrep, z: f64) -> [usize; 4] {
    [[0., -20., z], [30., 0., z], [0., 20., z], [-30., 0., z]].map(|p| edge(g, p))
}

/// What a convex body rounded all over holds: the one a ball's radius within, and that ball round all of it.
#[test]
fn four_edges_at_a_corner() {
    let g = block([0., 20.], [60., 40.]);
    let g = blend(&g, &round_the_top(&g, 20.), 1., false).unwrap();
    for r in [0.1, 0.5, 1.2] {
        let s = blend(&g, &all(&g), r, true).unwrap();
        sound(&s);
        let (a, c, h, b) = (60. - 2. * r, 40. - 2. * r, 20. - 2. * r, 1. - r * (2. - 2f64.sqrt()));
        let volume = a * c * (h - b) + a * c * b - (a + c) * b * b + 4. / 3. * b * b * b;
        let area = a * c + (a - 2. * b) * (c - 2. * b) + 2. * (a + c) * (h - b) + 2f64.sqrt() * b * 2. * (a + c - 2. * b);
        let bent = 0.5 * PI * (2. * (a + c) + 4. * (h - b)) + 0.25 * PI * (4. * (a + c) - 8. * b) + PI / 3. * 4. * b * 3f64.sqrt();
        same(vol(&s), volume + r * area + 0.5 * r * r * bent + 4. / 3. * PI * r * r * r);
    }
    // Bevels meet there in a flat face with four corners.
    let s = blend(&g, &all(&g), 0.3, false).unwrap();
    sound(&s);
    assert_eq!(s.faces.len(), 10 + 20 + 12);
}

#[test]
fn a_bevel_runs_out_in_a_round_along_the_foot() {
    let plain = block([0., 20.], [60., 40.]);
    for r in [1., 4.] {
        let g = blend(&plain, &round_the_top(&plain, 0.), r, true).unwrap();
        // The part of a corner that a bevel with these legs takes from it, in slices.
        let gone = |a: f64, b: f64| {
            let n = 20000;
            let slice = |z: f64| {
                let x = r - (r * r - (r - z) * (r - z)).max(0.).sqrt();
                0.5 * a * b * (1. - x / a - x / b).max(0.).powi(2)
            };
            0.5 * a * b * (20. - r) + (0..n).map(|k| slice(r * (k as f64 + 0.5) / n as f64)).sum::<f64>() * r / n as f64
        };
        let e = edge(&g, [30., 20., 10.]);
        for d in [0.5, 1.5, 3.] {
            let s = blend(&g, &[e], d, false).unwrap();
            sound(&s);
            let took = vol(&g) - vol(&s);
            assert!((took - gone(d, d)).abs() < 1e-5 * took, "{r} {d}: {took} for {}", gone(d, d));
        }
        let four = [[30., 20., 10.], [-30., 20., 10.], [-30., -20., 10.], [30., -20., 10.]].map(|p| edge(&g, p));
        same(vol(&g) - vol(&blend(&g, &four, 0.5, false).unwrap()), 4. * (vol(&g) - vol(&blend(&g, &[e], 0.5, false).unwrap())));
        let f = (0..g.faces.len()).find(|&f| matches!(&g.faces[f].surf, bzk::geom::Surface::Plane(a) if a.z[0].abs() > 0.9 && a.o[0] > 0.)).unwrap();
        let s = chamfer(&g, &[(e, f)], 1., Other::Leg(2.)).unwrap();
        let took = vol(&g) - vol(&s);
        assert!((took - gone(1., 2.)).abs() < 1e-5 * took, "{took} for {}", gone(1., 2.));
    }
}

/// Where the edge goes on round the corner, as sharp as before, the bevel goes with it.
#[test]
fn a_bevel_does_not_cut_a_corner() {
    let plain = block([0., 20.], [60., 40.]);
    let up = [[30., 20., 10.], [-30., 20., 10.], [-30., -20., 10.], [30., -20., 10.]].map(|p| edge(&plain, p));
    let g = blend(&plain, &up, 2., true).unwrap();
    for d in [0.5, 1.5] {
        let s = blend(&g, &[edge(&g, [0., -20., 20.])], d, false).unwrap();
        sound(&s);
        same(vol(&g) - vol(&s), 0.5 * d * d * 2. * (56. + 36.) + PI * d * d * (2. - d / 3.));
    }
}

/// Above, the same bevels meet those round the top. What happens there and at the foot has nothing to do with each other.
#[test]
fn and_meets_others_at_its_other_end() {
    let plain = block([0., 20.], [60., 40.]);
    let g = blend(&plain, &round_the_top(&plain, 0.), 1., true).unwrap();
    let up = [[30., 20., 10.], [-30., 20., 10.], [-30., -20., 10.], [30., -20., 10.]];
    let with = |g: &GBrep, tops: usize, d: f64| {
        let e: Vec<usize> = up.iter().map(|&p| edge(g, p)).chain(round_the_top(g, 20.).into_iter().take(tops)).collect();
        let s = blend(g, &e, d, false).unwrap();
        sound(&s);
        (vol(&s), s.faces.len())
    };
    for d in [0.5, 1.5] {
        for tops in [1, 2, 4] {
            let (v, n) = with(&g, tops, d);
            same(v, with(&g, 0, d).0 + with(&plain, tops, d).0 - with(&plain, 0, d).0);
            assert_eq!(n - g.faces.len(), with(&plain, tops, d).1 - plain.faces.len());
        }
    }
}

/// A round bar with a step cut into its side: the edges of what is left above the step.
#[test]
fn what_stands_on_a_floor() {
    let y = (400f64 - 225.).sqrt();
    let l = vec![Seg2::Circle { c: [0., 0.], r: 20. }];
    let bar = |z: [f64; 2]| extrude(&Profile { o: [0., 0., z[0]], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![l.clone()] }, z[1] - z[0]).unwrap();
    let cut = bzk::gprim::box_brep([-40., -30., 12.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [25., 60., 18.]);
    let g = boolean(&bar([0., 20.]), &cut, BoolOp::Cut).unwrap();
    let above = boolean(&bar([12., 20.]), &cut, BoolOp::Cut).unwrap();
    let (a, b, top, rim) = ([-15., y, 16.], [-15., -y, 16.], [-15., 5., 20.], [12., 16., 20.]);
    for picks in [vec![a, top, rim], vec![a, b, top, rim], vec![a, b]] {
        for r in [0.5, 2.] {
            let took = |g: &GBrep| {
                let e: Vec<usize> = picks.iter().map(|&p| edge(g, p)).collect();
                let s = blend(g, &e, r, true).unwrap();
                sound(&s);
                vol(g) - vol(&s)
            };
            let (x, y) = (took(&g), took(&above));
            assert!((x - y).abs() < 1e-6 * y, "{x} for {y}");
        }
    }
}

/// Half a round boss at a wall, level with the top, all of its new edges bevelled as wide as its corner is deep:
/// made or refused, but never a crash.
#[test]
fn bevels_that_leave_nothing_at_their_end() {
    let b = block([0., 20.], [60., 40.]);
    for (z, h) in [(12., 8.), (0., 20.)] {
        let boss = extrude(&Profile { o: [0., 0., z], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![vec![Seg2::Circle { c: [-30., -10.], r: 5. }]] }, h).unwrap();
        let g = boolean(&b, &boss, BoolOp::Fuse).unwrap();
        let up = [-15., -5.].map(|y| edge(&g, [-30., y, z + 0.5 * h]));
        for d in [0.5, 1., 2.] {
            let Ok(s) = blend(&g, &up, d, false) else { continue };
            sound(&s);
            let _ = blend(&s, &[edge(&s, [-35., -10., 20.])], d, false).inspect(sound);
            let mut both = up.to_vec();
            both.push(edge(&g, [-35., -10., 20.]));
            let _ = blend(&g, &both, d, false).inspect(sound);
        }
    }
}

fn round_boss(b: &GBrep, c: [f64; 2], z: f64, h: f64, op: BoolOp) -> GBrep {
    let tool = extrude(&Profile { o: [0., 0., z], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![vec![Seg2::Circle { c, r: 5. }]] }, h).unwrap();
    boolean(b, &tool, op).unwrap()
}

/// The foot of a boss, and the mouth of a pocket, near one side of the plate or two, over them and just touching:
/// the blend ends where the plate does.
#[test]
fn beside_the_border_of_the_plate() {
    let mut b = block([0., 20.], [60., 40.]);
    b.faces.iter_mut().enumerate().for_each(|(k, f)| f.tag = k as u32 + 1);
    let d = 1.;
    for c in [[-24.5, -10.], [-25., -10.], [-24.5, -14.5], [-25., -15.], [-24.5, -15.]] {
        for (z, h, op) in [(20., 6., BoolOp::Fuse), (12., 8., BoolOp::Cut)] {
            if op == BoolOp::Cut && (c[0] == -25. || c[1] == -15.) {
                continue; // No wall is left there.
            }
            let g = round_boss(&b, c, z, h, op);
            let foot: Vec<usize> = all(&g).into_iter().filter(|&e| {
                let ed = &g.edges[e];
                (0..=8).all(|k| {
                    let p = ed.curve.as_ref().unwrap().at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.);
                    (p[2] - 20.).abs() < 1e-9 && ((p[0] - c[0]).hypot(p[1] - c[1]) - 5.).abs() < 1e-9
                })
            }).collect();
            for fillet in [true, false] {
                let r = blend(&g, &foot, d, fillet).unwrap_or_else(|e| panic!("{c:?} {op:?} fillet {fillet}: {e}"));
                sound(&r);
                // Round the axis: the section, over the part of the way round that is on the plate.
                let high = |x: f64| if fillet { d - (d * d - (d - x) * (d - x)).sqrt() } else { d - x };
                let (n, m) = (400, 4000);
                let mut want = 0.;
                for i in 0..n {
                    let x = d * (i as f64 + 0.5) / n as f64;
                    let rad = 5. + x;
                    let on = (0..m).filter(|k| {
                        let a = 2. * PI * (*k as f64 + 0.5) / m as f64;
                        c[0] + rad * a.cos() > -30. && c[1] + rad * a.sin() > -20.
                    }).count() as f64 / m as f64;
                    want += high(x) * 2. * PI * rad * on * d / n as f64;
                }
                let got = (vol(&r) - vol(&g)).abs();
                assert!((got - want).abs() < 2e-3 * want, "{c:?} {op:?} fillet {fillet}: {got} for {want}");
                // The sides of the plate are still known as such. (A corner of the top may stand alone.)
                let mut sides: Vec<u32> = r.faces.iter().filter(|f| matches!(f.surf, Surface::Plane(_))).map(|f| f.tag).filter(|t| (1..=6).contains(t)).collect();
                sides.sort_unstable();
                sides.dedup();
                assert_eq!(sides.len(), 6, "{c:?} {op:?} fillet {fillet}");
            }
        }
    }
}

/// What fills the foot of a boss does not hang over a hole beside it.
#[test]
fn a_hole_beside_a_boss_stays_open() {
    let b = block([0., 20.], [60., 40.]);
    let g = round_boss(&b, [0., 0.], 20., 6., BoolOp::Fuse);
    let hole = extrude(&Profile { o: [0., 0., -1.], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![vec![Seg2::Circle { c: [8.5, 0.], r: 3. }]] }, 40.).unwrap();
    let h = boolean(&g, &hole, BoolOp::Cut).unwrap();
    let foot = |g: &GBrep| -> Vec<usize> {
        all(g).into_iter().filter(|&e| {
            let ed = &g.edges[e];
            (0..=8).all(|k| {
                let p = ed.curve.as_ref().unwrap().at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 8.);
                (p[2] - 20.).abs() < 1e-9 && (p[0].hypot(p[1]) - 5.).abs() < 1e-9
            })
        }).collect()
    };
    for fillet in [true, false] {
        // Drilled after the blend it is the same part.
        let want = boolean(&blend(&g, &foot(&g), 1., fillet).unwrap(), &hole, BoolOp::Cut).unwrap();
        let r = blend(&h, &foot(&h), 1., fillet).unwrap();
        sound(&r);
        assert!((vol(&r) - vol(&want)).abs() < 1e-6 * vol(&want), "fillet {fillet}: {} for {}", vol(&r), vol(&want));
    }
}

/// A round notch through the rounded border of a plate: its mouth goes on smoothly from the front over the round to
/// the top, and is blended whole, the same wherever it is picked.
#[test]
fn a_round_notch_in_a_rounded_border() {
    let b = block([0., 20.], [60., 40.]);
    let b = blend(&b, &round_the_top(&b, 20.), 1., true).unwrap();
    let tool = extrude(&Profile { o: [0., 0., 12.], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![vec![Seg2::Circle { c: [-10., -20.], r: 5. }]] }, 9.).unwrap();
    let g = boolean(&b, &tool, BoolOp::Cut).unwrap();
    let on = 1. - 0.5f64.sqrt();
    let picks = [[-15., -20., 15.5], [-10. - (25. - on * on).sqrt(), -20. + on, 20. - on], [-10., -15., 20.], [-5., -20., 15.5]];
    for fillet in [true, false] {
        let made: Vec<GBrep> = picks.iter().map(|&p| blend(&g, &[edge(&g, p)], 0.5, fillet).unwrap()).collect();
        made.iter().for_each(sound);
        made.iter().for_each(|r| assert!((vol(r) - vol(&made[0])).abs() < 1e-4, "fillet {fillet}: {} and {}", vol(r), vol(&made[0])));
        // What another modeller makes of the bevel.
        assert!(fillet || (vol(&made[0]) - 47641.6297).abs() < 0.01, "{}", vol(&made[0]));
        // No sharp edge is left between the notch and the plate.
        for p in picks {
            let e = edge(&made[0], p);
            let ed = &made[0].edges[e];
            let c = ed.curve.as_ref().unwrap();
            assert!(bzk::geom::dist(c.at(c.project(p, None)), p) > 0.1, "fillet {fillet} at {p:?}");
        }
    }
}

/// A rim on a slanted face that goes over from a straight wall into a round one, from that into one that is
/// an ellipse, and on along another straight wall.
#[test]
fn a_slanted_rim_over_two_kinds_of_round() {
    let l = vec![
        Seg2::Line { a: [-20., -10.], b: [30., -10.] },
        Seg2::Arc { a: [30., -10.], m: [30. + 10. * 0.5f64.sqrt(), -10. * 0.5f64.sqrt()], b: [40., 0.] },
        Seg2::Ellipse { c: [25., 0.], major: [15., 0.], minor: 8., arc: Some((0., 0.5 * PI)) },
        Seg2::Line { a: [25., 8.], b: [-20., 8.] },
        Seg2::Line { a: [-20., 8.], b: [-20., -10.] },
    ];
    let g = extrude(&Profile { o: [0.; 3], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![l] }, 40.).unwrap();
    for lean in [0.2f64, 0.5] {
        let up = [-lean.sin(), 0., lean.cos()];
        let (a, b) = bzk::gsplit::split_plane(&g, [0., 0., 15.], up).unwrap();
        let g = if a.verts.iter().any(|v| v.p[2] < 1e-9) { a } else { b };
        let z = |x: f64| 15. + x * lean.tan();
        let e = edge(&g, [30. + 10. * 0.5f64.sqrt(), -10. * 0.5f64.sqrt(), z(30. + 10. * 0.5f64.sqrt())]);
        // What a section across takes away, along the rim.
        let lost = |r: f64, round: bool| {
            let on = [edge(&g, [0., -10., z(0.)]), e, edge(&g, [25. + 15. * 0.5f64.sqrt(), 8. * 0.5f64.sqrt(), z(25. + 15. * 0.5f64.sqrt())]), edge(&g, [0., 8., z(0.)])];
            on.iter().map(|&e| {
                let ed = &g.edges[e];
                let c = ed.curve.as_ref().unwrap();
                let n = 2000;
                (0..n).map(|k| {
                    let t = ed.t0 + (ed.t1 - ed.t0) * (k as f64 + 0.5) / n as f64;
                    let (p, d) = c.d1(t);
                    // The wall's normal: across the edge's way in the plane of the sketch, outwards.
                    let w = bzk::geom::unit([d[1], -d[0], 0.]);
                    let w = if w[0] * (p[0] - 10.) + w[1] * p[1] > 0. { w } else { [-w[0], -w[1], 0.] };
                    let turn = bzk::geom::dot(w, up).acos();
                    let a = if round { r * r * ((0.5 * turn).tan() - 0.5 * turn) } else { 0.5 * r * r * turn.sin() };
                    a * bzk::geom::len(d) * (ed.t1 - ed.t0) / n as f64
                }).sum::<f64>()
            }).sum::<f64>()
        };
        for r in [0.2, 1.] {
            for round in [true, false] {
                let h = blend(&g, &[e], r, round).unwrap();
                sound(&h);
                let (by, want) = (vol(&g) - vol(&h), lost(r, round));
                assert!((by - want).abs() < 0.06 * r.max(0.3) * want, "{lean} {r} {round}: {by} for {want}");
            }
        }
    }
}
