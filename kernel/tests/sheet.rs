//! Faces that bound no volume: thickened to solids, against volumes in closed form. A smooth face
//! thickened by t with walls square to it has the volume A t + H t^2 + K t^3 / 3 (area, integral of
//! the mean curvature, integral of the Gaussian one).

use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    geom::{Ax, P3, Surface},
    gmass::{props, volume},
    gprim::{box_brep, cylinder_brep, sphere_brep, torus_brep},
    gsheet::thicken,
    gshell::pick_faces,
};
use std::f64::consts::PI;

const X: P3 = [1.0, 0.0, 0.0];
const Y: P3 = [0.0, 1.0, 0.0];
const Z: P3 = [0.0, 0.0, 1.0];

fn block(l: P3) -> GBrep { box_brep([0.0; 3], X, Y, Z, l) }

fn cut(a: &GBrep, b: &GBrep) -> GBrep { boolean(a, b, BoolOp::Cut).unwrap() }

fn vol(g: &GBrep) -> f64 { volume(g).unwrap_or_else(|| props(g).unwrap().volume) }

/// Every edge joins two faces, and the parameter curves lie on the edges.
fn sound(g: &GBrep) {
    let mut n = vec![0; g.edges.len()];
    g.faces.iter().flat_map(|f| f.wires.iter().flatten()).for_each(|u| n[u.0] += 1);
    assert!(g.edges.iter().zip(&n).all(|(e, &n)| n == if e.curve.is_some() { 2 } else { 1 }));
    assert!(bzk::gcheck::pcurves_off(g, 1e-6).is_empty());
}

fn check(g: &GBrep, picks: &[P3], from: f64, to: f64, want: f64) -> GBrep {
    let s = thicken(g, &pick_faces(g, picks).unwrap(), from, to).unwrap_or_else(|e| panic!("{from} {to}: {e}"));
    sound(&s);
    let v = vol(&s);
    assert!((v - want).abs() < 1e-7 * want, "{from} {to}: {v} instead of {want}");
    s
}

#[test]
fn a_flat_face() {
    let g = block([20.0, 10.0, 6.0]);
    let top = [[10.0, 5.0, 6.0]];
    for (a, b) in [(0.0, 2.0), (-3.0, 0.0), (-1.0, 1.0)] {
        assert_eq!(check(&g, &top, a, b, 200.0 * (b - a)).faces.len(), 6);
    }
    // With a bore through it, thicker than the bore is wide.
    let g = cut(&g, &cylinder_brep([10.0, 5.0, -1.0], Z, X, 1.0, 8.0));
    check(&g, &[[2.0, 2.0, 6.0]], 0.0, 9.0, 9.0 * (200.0 - PI));
}

#[test]
fn faces_that_meet_at_an_angle() {
    let g = block([20.0, 10.0, 6.0]);
    let (top, front, side) = ([10.0, 5.0, 6.0], [10.0, 0.0, 3.0], [20.0, 5.0, 3.0]);
    let two = 20.0 * 16.0;
    // The four walls beside each other are two faces.
    assert_eq!(check(&g, &[top, front], 0.0, 2.0, two * 2.0 + 20.0 * 4.0).faces.len(), 8);
    check(&g, &[top, front], -2.0, 0.0, two * 2.0 - 20.0 * 4.0);
    check(&g, &[top, front], -1.0, 2.0, two * 3.0 + 20.0 * (4.0 - 1.0));
    check(&g, &[top, front, side], 0.0, 1.0, 21.0 * 11.0 * 7.0 - 1200.0);
    check(&g, &[top, front, side], -1.0, 0.0, 1200.0 - 19.0 * 9.0 * 5.0);
}

#[test]
fn walls_that_do_not_go_on_in_each_other() {
    // One end of the block cut off obliquely: the walls there stand apart by a gap.
    let mut t = box_brep([0.0; 3], X, Y, Z, [40.0, 40.0, 40.0]);
    t = t.moved(&bzk::geom::Motion { pt: &|p| bzk::geom::add(bzk::geom::rotv(p, bzk::geom::unit([0.3, 1.0, 0.5]), 0.4), [15.0, -20.0, -10.0]), dir: &|d| bzk::geom::rotv(d, bzk::geom::unit([0.3, 1.0, 0.5]), 0.4) });
    let g = cut(&block([20.0, 10.0, 6.0]), &t);
    let picks = [[5.0, 5.0, 6.0], [5.0, 0.0, 3.0]];
    let f = pick_faces(&g, &picks).unwrap();
    let area: f64 = f.iter().map(|&f| bzk::gmass::face_props(&g, f).unwrap().area).sum();
    // The length of the edge between them.
    let l = g.edges.iter().filter(|e| [e.v0, e.v1].iter().all(|&v| g.verts[v].p[1].abs() < 1e-9 && (g.verts[v].p[2] - 6.0).abs() < 1e-9)).map(|e| (e.t1 - e.t0).abs()).sum::<f64>();
    check(&g, &picks, 0.0, 2.0, 2.0 * area + 4.0 * l);
    // Inside they cross: what both have, about 1 x 1 all along the edge, counts once.
    let s = thicken(&g, &f, -1.0, 0.0).unwrap();
    sound(&s);
    assert!((vol(&s) - (area - l)).abs() < 1.0, "{} {area} {l}", vol(&s));
}

#[test]
fn round_faces() {
    let g = cylinder_brep([0.0; 3], Z, X, 5.0, 8.0);
    let (side, top) = ([5.0, 0.0, 4.0], [0.0, 0.0, 8.0]);
    let ring = |a: f64, b: f64, h: f64| PI * ((5.0 + b).powi(2) - (5.0 + a).powi(2)) * h;
    for (a, b) in [(0.0, 2.0), (-2.0, 0.0), (-1.0, 3.0)] {
        assert_eq!(check(&g, &[side], a, b, ring(a, b, 8.0)).faces.len(), 4);
    }
    check(&g, &[side, top], 0.0, 1.0, PI * (36.0 * 9.0 - 25.0 * 8.0));
    check(&g, &[side, top], -1.0, 0.0, PI * (25.0 * 8.0 - 16.0 * 7.0));
    check(&g, &[side, top], -1.0, 1.0, PI * (36.0 * 9.0 - 16.0 * 7.0));
    // A radius that would vanish.
    let f = pick_faces(&g, &[side]).unwrap();
    assert!(thicken(&g, &f, -5.0, 0.0).is_err() && thicken(&g, &f, -6.0, 0.0).is_err());
}

#[test]
fn balls_and_rings() {
    let ball = |r: f64| 4.0 / 3.0 * PI * r.powi(3);
    let g = sphere_brep([1.0, 2.0, 3.0], Z, X, 5.0);
    check(&g, &[[6.0, 2.0, 3.0]], 0.0, 1.0, ball(6.0) - ball(5.0));
    // Half and an eighth of it.
    let half = cut(&g, &box_brep([-9.0, -9.0, -9.0], X, Y, Z, [20.0, 20.0, 12.0]));
    let on = |v: P3| [1.0 + 5.0 * v[0], 2.0 + 5.0 * v[1], 3.0 + 5.0 * v[2]];
    check(&half, &[on([0.36, 0.48, 0.8])], -1.0, 2.0, 0.5 * (ball(7.0) - ball(4.0)));
    let eighth = boolean(&g, &box_brep([1.0, 2.0, 3.0], X, Y, Z, [9.0; 3]), BoolOp::Common).unwrap();
    let s = 3f64.sqrt().recip();
    check(&eighth, &[on([s; 3])], 0.0, 2.0, (ball(7.0) - ball(5.0)) / 8.0);
    // A cap whose wall is a cone.
    let cap = cut(&g, &box_brep([-9.0, -9.0, -9.0], X, Y, Z, [20.0, 20.0, 15.0]));
    check(&cap, &[on([0.36, 0.48, 0.8])], 0.0, 2.0, (ball(7.0) - ball(5.0)) * 0.5 * (1.0 - 0.6));
    let g = torus_brep(Ax::new([0.0; 3], Z, None), 9.0, 2.0);
    let tor = |r: f64| 2.0 * PI * PI * 9.0 * r * r;
    check(&g, &[[11.0, 0.0, 0.0]], -1.0, 1.0, tor(3.0) - tor(1.0));
    // Its outer half, of two faces: 2 pi (9 pi r + 2 r^2) dr.
    let outer = cut(&g, &cylinder_brep([0.0, 0.0, -5.0], Z, X, 9.0, 10.0));
    let o = |r: f64| 2.0 * PI * (4.5 * PI * r * r + 2.0 / 3.0 * r.powi(3));
    let r = 9.0 + 2.0 * 0.5f64.cos();
    check(&outer, &[[0.6 * r, 0.8 * r, 2.0 * 0.5f64.sin()], [0.6 * r, 0.8 * r, -2.0 * 0.5f64.sin()]], 0.0, 1.0, o(3.0) - o(2.0));
}

#[test]
fn all_faces_leave_a_hollow() {
    let g = block([20.0, 10.0, 6.0]);
    let all: Vec<usize> = (0..6).collect();
    let s = thicken(&g, &all, 0.0, 1.0).unwrap();
    assert_eq!((s.solids.len(), s.shells.len()), (1, 2));
    assert!((vol(&s) - (22.0 * 12.0 * 8.0 - 1200.0)).abs() < 1e-9);
}

#[test]
fn faces_apart_and_faces_that_grow_together() {
    let g = block([20.0, 10.0, 6.0]);
    let ends = [[0.0, 5.0, 3.0], [20.0, 5.0, 3.0]];
    assert_eq!(check(&g, &ends, 0.0, 1.0, 120.0).solids.len(), 2);
    // Inwards by more than half: they meet.
    assert_eq!(check(&g, &ends, -12.0, 0.0, 1200.0).solids.len(), 1);
}

#[test]
fn rounded_corners() {
    // A block with one edge rounded: flat, round, flat, all smooth.
    let g = block([20.0, 10.0, 6.0]);
    let e = g.edges.iter().position(|e| [e.v0, e.v1].iter().all(|&v| g.verts[v].p[1] == 0.0 && g.verts[v].p[2] == 6.0)).unwrap();
    let g = bzk::gfillet::blend(&g, &[e], 2.0, true).unwrap();
    let picks = [[10.0, 6.0, 6.0], [10.0, 0.0, 2.0], [10.0, 2.0 - 2f64.sqrt(), 4.0 + 2f64.sqrt()]];
    let v = |a: f64, b: f64| 20.0 * (12.0 * (b - a) + PI / 4.0 * ((2.0 + b).powi(2) - (2.0 + a).powi(2)));
    for (a, b) in [(0.0, 3.0), (-1.0, 0.0), (-1.5, 2.0)] {
        check(&g, &picks, a, b, v(a, b));
    }
    // Over the end of the round: that face and the round's sharp edge.
    let end = [20.0, 5.0, 3.0];
    let s = thicken(&g, &pick_faces(&g, &[picks[0], picks[1], picks[2], end]).unwrap(), 0.0, 1.0).unwrap();
    sound(&s);
    let a = |r: f64| 10.0 * 6.0 - (1.0 - PI / 4.0) * r * r;
    let big = (10.0 + 1.0) * (6.0 + 1.0) - (1.0 - PI / 4.0) * 9.0;
    assert!((vol(&s) - (big * 21.0 - a(2.0) * 20.0)).abs() < 1e-6, "{}", vol(&s));
}

#[test]
fn a_free_form_face() {
    use bzk::gcreate::{Profile, Seg2, extrude};
    let p = Profile { o: [0.0; 3], n: Z, x: X, loops: vec![vec![
        Seg2::Line { a: [0.0, 0.0], b: [20.0, 0.0] },
        Seg2::Line { a: [20.0, 0.0], b: [20.0, 8.0] },
        Seg2::Spline { poles: vec![[20.0, 8.0], [14.0, 14.0], [6.0, 2.0], [0.0, 8.0]] },
        Seg2::Line { a: [0.0, 8.0], b: [0.0, 0.0] },
    ]] };
    let g = extrude(&p, 5.0).unwrap();
    let f = (0..g.faces.len()).find(|&f| !matches!(g.faces[f].surf, Surface::Plane(_))).unwrap();
    let area = props(&g).unwrap().area - (0..g.faces.len()).filter(|&x| x != f).map(|x| bzk::gmass::face_props(&g, x).unwrap().area).sum::<f64>();
    // The way turns by as much to one side as to the other: the curvature's integral is zero.
    for (a, b) in [(0.0, 1.0), (-1.0, 0.0), (-0.5, 1.0)] {
        let s = thicken(&g, &[f], a, b).unwrap();
        sound(&s);
        let want = area * (b - a);
        assert!((vol(&s) - want).abs() < 1e-5 * want, "{} instead of {want}", vol(&s));
    }
}

#[test]
fn a_round_thinner_than_the_solid_is_thick() {
    // The rounded edge again, inwards by more than its radius: the inner corner is sharp.
    let g = block([20.0, 10.0, 6.0]);
    let e = g.edges.iter().position(|e| [e.v0, e.v1].iter().all(|&v| g.verts[v].p[1] == 0.0 && g.verts[v].p[2] == 6.0)).unwrap();
    let g = bzk::gfillet::blend(&g, &[e], 1.0, true).unwrap();
    let r = 0.5f64.sqrt();
    let picks = [[10.0, 6.0, 6.0], [10.0, 0.0, 2.0], [10.0, 1.0 - r, 5.0 + r]];
    check(&g, &picks, -2.0, 0.0, 20.0 * (60.0 - (1.0 - PI / 4.0) - 8.0 * 4.0));
}

#[test]
fn walls_that_cross_inside_a_corner() {
    // Two faces of a step whose ends lie one behind the other.
    let g = boolean(&block([20.0, 10.0, 2.0]), &box_brep([4.0, 6.0, 0.0], X, Y, Z, [8.0, 4.0, 9.0]), BoolOp::Fuse).unwrap();
    let picks = [[1.0, 1.0, 2.0], [8.0, 6.0, 5.0]];
    // The floor's band is 20 x 10 less the foot of the block; one wall of the block stands on it.
    check(&g, &picks, 0.0, 1.0, (200.0 - 32.0) + 8.0 * 7.0 - 8.0);
}

#[test]
fn a_hole_that_outgrows_its_face() {
    // A pipe's bore and the ring at its end: into the solid the ring's inner circle moves out by
    // the distance, at last past its outer one. Then the ring's part lies wholly in the bore's.
    let g = boolean(&cylinder_brep([0.0; 3], Z, X, 10.0, 20.0), &cylinder_brep([0.0, 0.0, -1.0], Z, X, 6.0, 30.0), BoolOp::Cut).unwrap();
    let picks = [[0.0, 8.0, 20.0], [0.0, 6.0, 9.0]];
    check(&g, &picks, -2.0, 0.0, PI * ((64.0 - 36.0) * 18.0 + (100.0 - 36.0) * 2.0));
    check(&g, &picks, -4.5, 0.0, PI * (10.5 * 10.5 - 36.0) * 20.0);
}

#[test]
fn sheets_go_through_files() {
    use bzk::gsheet::{area, from_step, sheet, to_occt, to_step};
    // The side of a cylinder with a hole through it, and its top.
    let g = cut(&cylinder_brep([0.0; 3], Z, X, 5.0, 8.0), &cylinder_brep([0.0, 0.0, 4.0], X, Y, 1.0, 9.0));
    let f = pick_faces(&g, &[[0.0, 5.0, 4.0], [0.0, 0.0, 8.0]]).unwrap();
    let s = sheet(&g, &f);
    assert!(s.solids.is_empty() && s.shells.len() == 1);
    let a = area(&s).unwrap();
    // The hole takes a little more than its cross-section.
    assert!(a < PI * (80.0 + 25.0) - PI && a > PI * (80.0 + 25.0) - 1.02 * PI, "{a}");
    let b = bzk::gextent::bounds(&s);
    assert!((0..3).all(|k| (b.lo[k] - [-5.0, -5.0, 0.0][k]).abs() < 1e-6 && (b.hi[k] - [5.0, 5.0, 8.0][k]).abs() < 1e-6));
    assert!(!bzk::tess::tessellate(&s, 0.01, 0.1).unwrap().idx.is_empty());
    assert!(to_occt(&s).contains("\nSh\n\n0101000\n"));
    let r = from_step(to_step(&s).unwrap().as_bytes()).unwrap();
    assert!(r.solids.is_empty() && r.faces.len() == 2 && (area(&r).unwrap() - a).abs() < 1e-9 * a);
    // What was read is as good to stand on as what was written.
    let all: Vec<usize> = (0..r.faces.len()).collect();
    let (x, y) = (thicken(&g, &f, 0.0, 1.0).unwrap(), thicken(&r, &all, 0.0, 1.0).unwrap());
    assert!((vol(&x) - vol(&y)).abs() < 1e-8 * vol(&x));
    // A closed one comes back as a solid.
    let all: Vec<usize> = (0..g.faces.len()).collect();
    let r = from_step(to_step(&sheet(&g, &all)).unwrap().as_bytes()).unwrap();
    assert!(r.solids.len() == 1 && (vol(&r) - vol(&g)).abs() < 1e-8 * vol(&g));
}

/// Every face a sheet of its own, each moved by up to `gap` and every other one turned over.
fn apart(g: &GBrep, gap: f64) -> Vec<GBrep> {
    (0..g.faces.len())
        .map(|i| {
            let d = [0.7, 1.9, 3.1].map(|x| gap * (x * (i + 1) as f64).sin());
            let (pt, dir) = (move |p: P3| [p[0] + d[0], p[1] + d[1], p[2] + d[2]], |v: P3| v);
            let mut s = bzk::gsheet::sheet(g, &[i]).moved(&bzk::geom::Motion { pt: &pt, dir: &dir });
            s.faces[0].rev ^= i % 2 == 1;
            s
        })
        .collect()
}

fn sewn(parts: &[GBrep], tol: f64) -> Result<GBrep, String> { bzk::gsheet::sew(&parts.iter().collect::<Vec<_>>(), tol) }

/// Edges that one face uses.
fn open(g: &GBrep) -> usize {
    let mut n = vec![0; g.edges.len()];
    g.faces.iter().flat_map(|f| f.wires.iter().flatten()).for_each(|u| n[u.0] += 1);
    g.edges.iter().zip(&n).filter(|(e, n)| e.curve.is_some() && **n == 1).count()
}

#[test]
fn faces_sewn_to_a_solid() {
    let bodies = [
        block([4.0, 5.0, 6.0]),
        cylinder_brep([0.0; 3], Z, X, 5.0, 8.0),
        cut(&block([20.0, 10.0, 6.0]), &cylinder_brep([7.0, 5.0, -1.0], Z, X, 2.0, 9.0)),
        cut(&cylinder_brep([0.0; 3], Z, X, 5.0, 8.0), &cylinder_brep([0.0, -9.0, 4.0], Y, X, 1.0, 18.0)),
    ];
    for g in &bodies {
        for (gap, tol, near) in [(0.0, 1e-5, 1e-9), (1e-4, 1e-3, 1e-3)] {
            let s = sewn(&apart(g, gap), tol).unwrap();
            assert!((s.solids.len(), s.shells.len(), s.faces.len()) == (1, 1, g.faces.len()));
            assert!(open(&s) == 0 && bzk::gcheck::pcurves_off(&s, 1e-6).is_empty());
            assert!((vol(&s) - vol(g)).abs() < near * vol(g), "{} {}", vol(&s), vol(g));
        }
        // Too far apart: nothing meets, or they stick through each other.
        assert!(sewn(&apart(g, 1e-2), 1e-4).map_or(true, |s| s.solids.is_empty() && open(&s) > 0));
    }
}

#[test]
fn faces_sewn_to_a_sheet() {
    // A box without its last face; it can then be made thick.
    let g = block([4.0, 5.0, 6.0]);
    let mut p = apart(&g, 0.0);
    p.pop();
    let s = sewn(&p, 1e-5).unwrap();
    assert!((s.solids.len(), s.shells.len(), open(&s)) == (0, 1, 4));
    let all: Vec<usize> = (0..5).collect();
    let t = [thicken(&s, &all, 0.0, 0.5).unwrap(), thicken(&s, &all, -0.5, 0.0).unwrap()].map(|t| { sound(&t); vol(&t) });
    let gone = bzk::gmass::face_props(&g, 5).unwrap().area;
    let (h, a) = (120.0 / gone, [4.0, 5.0, 6.0]);
    let b: Vec<f64> = a.into_iter().filter(|x| *x != h).collect();
    let mut want = [(b[0] + 1.0) * (b[1] + 1.0) * (h + 0.5) - 120.0, 120.0 - (b[0] - 1.0) * (b[1] - 1.0) * (h - 0.5)];
    let mut t = t;
    t.sort_by(f64::total_cmp);
    want.sort_by(f64::total_cmp);
    assert!((0..2).all(|k| (t[k] - want[k]).abs() < 1e-7 * want[k]), "{t:?} {want:?}");
}

#[test]
fn an_edge_that_ends_on_another() {
    // The lid of a box in two halves; the walls have no corner where they meet.
    let g = block([4.0, 5.0, 6.0]);
    let lid = pick_faces(&g, &[[1.0, 1.0, 6.0]]).unwrap()[0];
    let mut p = apart(&g, 0.0);
    p.remove(lid);
    for x in [0.0, 1.5] {
        let h = box_brep([x, 0.0, 6.0], X, Y, Z, [if x == 0.0 { 1.5 } else { 2.5 }, 5.0, 1.0]);
        let f = pick_faces(&h, &[[x + 1.0, 1.0, 6.0]]).unwrap();
        p.push(bzk::gsheet::sheet(&h, &f));
    }
    let s = sewn(&p, 1e-5).unwrap();
    assert!(s.solids.len() == 1 && s.faces.len() == 7 && open(&s) == 0);
    assert!((vol(&s) - 120.0).abs() < 1e-9);
}

#[test]
fn a_hollow_and_what_does_not_sew() {
    let (a, b) = (block([9.0; 3]), box_brep([2.0; 3], X, Y, Z, [3.0; 3]));
    let mut p = apart(&a, 0.0);
    p.extend(apart(&b, 0.0));
    let s = sewn(&p, 1e-5).unwrap();
    assert!(s.solids.len() == 1 && s.solids[0].len() == 2 && (vol(&s) - 702.0).abs() < 1e-8);
    // A wall more inside the box: three faces at its edges.
    let mut p = apart(&a, 0.0);
    p.push(bzk::gsheet::sheet(&box_brep([0.0; 3], X, Y, Z, [9.0, 9.0, 4.0]), &pick_faces(&box_brep([0.0; 3], X, Y, Z, [9.0, 9.0, 4.0]), &[[1.0, 1.0, 0.0]]).unwrap()));
    assert!(sewn(&p, 1e-5).is_err());
    // One face twice, a solid, no tolerance, nothing.
    let f = bzk::gsheet::sheet(&a, &[0]);
    assert!(sewn(&[f.clone(), f.clone()], 1e-5).is_err());
    assert!(sewn(std::slice::from_ref(&a), 1e-5).is_err() && sewn(&[f], 0.0).is_err() && sewn(&[], 1e-5).is_err());
    // Two boxes that run into each other.
    let mut p = apart(&a, 0.0);
    p.extend(apart(&box_brep([5.0; 3], X, Y, Z, [9.0; 3]), 0.0));
    assert!(sewn(&p, 1e-5).is_err());
}
