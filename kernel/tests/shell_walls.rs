//! Shells whose hollow is found by its walls (see gshell_hollow.rs): several faces of one surface,
//! walls that touch in a point, pipes round edges that are no lines or circles, spline faces;
//! against volumes in closed form.

use bzk::{
    geom::Shared,
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    geom::{Ax, Knots, NurbsS, P3, Surface, add, cross, dot, madd, mul, pcurve, sub, unit},
    gfillet::blend,
    gmass::volume,
    gprim::{box_brep, cylinder_brep},
    gshell::shell,
    tess::tessellate_labeled,
};
use std::f64::consts::PI;

const X: P3 = [1.0, 0.0, 0.0];
const Y: P3 = [0.0, 1.0, 0.0];
const Z: P3 = [0.0, 0.0, 1.0];

fn block(lo: P3, hi: P3) -> GBrep {
    box_brep(lo, X, Y, Z, [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]])
}

fn cut(a: &GBrep, b: &GBrep) -> GBrep {
    boolean(a, b, BoolOp::Cut).unwrap()
}

fn flat(g: &GBrep, z: f64) -> usize {
    g.faces.iter().position(|f| matches!(f.surf, Surface::Plane(a) if a.z[2].abs() > 0.999 && (a.o[2] - z).abs() < 1e-9)).unwrap()
}

/// The shell open at the height z has lost `hollow` of the solid's volume.
fn check(g: &GBrep, z: f64, t: f64, hollow: f64) {
    let s = shell(g, &[flat(g, z)], t).unwrap();
    let (v, want) = (volume(&s).unwrap(), volume(g).unwrap() - hollow);
    assert!((v - want).abs() < 1e-6 * want, "{v} instead of {want}");
    assert_eq!(s.solids.len(), 1);
}

/// The volume of a fine mesh of the solid.
fn meshed(g: &GBrep) -> f64 {
    let m = tessellate_labeled(g, 2e-4, 0.05, f64::INFINITY, None).unwrap();
    m.idx.chunks(3).map(|t| { let [a, b, c] = [t[0], t[1], t[2]].map(|i| m.pos[i as usize]); dot(a, cross(b, c)) / 6.0 }).sum()
}

/// The integral of f over [a, b].
fn sum(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 2000;
    let h = (b - a) / n as f64;
    (0..=n).map(|k| f(a + h * k as f64) * if k == 0 || k == n { 1.0 } else if k % 2 == 1 { 4.0 } else { 2.0 }).sum::<f64>() * h / 3.0
}

/// The two discs of radius 2 round bores of radius 1, 3 apart, less what they share.
fn discs() -> f64 {
    8.0 * PI - (8.0 * 0.75_f64.acos() - 1.5 * 7.0_f64.sqrt())
}

/// Gives face f another surface, its parameter curves made anew.
fn resurface(g: &mut GBrep, f: usize, s: Surface) {
    let m = g.faces[f].wires[0].iter().find_map(|u| g.edges[u.0].curve.as_ref().map(|c| c.at(0.5 * (g.edges[u.0].t0 + g.edges[u.0].t1)))).unwrap();
    let n = |s: &Surface| { let q = s.invert(m, None); s.normal(q[0], q[1]) };
    if dot(n(&g.faces[f].surf), n(&s)) < 0.0 {
        let f = &mut g.faces[f];
        f.rev = !f.rev;
        f.wires.iter_mut().for_each(|w| { w.reverse(); w.iter_mut().for_each(|u| u.1 = !u.1) });
    }
    for e in 0..g.edges.len() {
        if !g.faces[f].wires.iter().flatten().any(|u| u.0 == e) {
            continue;
        }
        let ed = &mut g.edges[e];
        ed.pcs.retain(|x| x.0 != f);
        let (pc, dev) = pcurve(ed.curve.as_ref().unwrap(), ed.t0, ed.t1, &s, 1e-9, None);
        assert!(dev < 1e-7, "{dev}");
        ed.pcs.push((f, pc, None));
    }
    g.faces[f].surf = s;
}

/// The quarter of a cylinder between the points p and q (of its axis' plane), h long, as a spline.
fn quarter(a: &Ax, r: f64, p: P3, q: P3, h: [f64; 2]) -> Surface {
    let flat = |p: P3| { let w = sub(p, a.o); sub(w, mul(a.z, dot(w, a.z))) };
    let (p, q) = (mul(unit(flat(p)), r), mul(unit(flat(q)), r));
    let w = 0.5f64.sqrt();
    let mut pw = Vec::new();
    for h in h {
        for (c, w) in [(p, 1.0), (add(p, q), w), (q, 1.0)] {
            let c = add(madd(a.o, a.z, h), c);
            pw.push([c[0] * w, c[1] * w, c[2] * w, w]);
        }
    }
    let (ku, kv) = (Knots { deg: 1, k: vec![0., 0., 1., 1.] }, Knots { deg: 2, k: vec![0., 0., 0., 1., 1., 1.] });
    Surface::Nurbs(Shared::new(NurbsS::new(ku, kv, pw, true, 1e-9)))
}


#[test]
fn a_groove_parts_the_floor_and_its_wall_stays_one() {
    let bore = |x: f64| cylinder_brep([x, 5.0, -1.0], Z, X, 1.0, 8.0);
    let g = cut(&cut(&block([0.0; 3], [20.0, 10.0, 6.0]), &bore(8.0)), &bore(11.0));
    let g = cut(&g, &block([4.0, -1.0, -1.0], [4.5, 11.0, 0.5]));
    // Over the groove the floor rises by half, down to both sides in arcs.
    let arc = PI / 6.0 - 3.0_f64.sqrt() / 8.0;
    check(&g, 6.0, 1.0, (18.0 * 8.0 - discs()) * 5.0 - (0.25 + 2.0 * arc) * 8.0);
}

#[test]
fn a_straight_and_a_round_pipe_meet_in_a_mitre() {
    // A pocket in the floor, a rectangle with a half disc of radius 2 on one side.
    let g = cut(&block([0.0; 3], [20.0, 10.0, 6.0]), &block([6.0, 3.0, -1.0], [14.0, 5.0, 1.5]));
    let g = cut(&g, &cylinder_brep([10.0, 5.0, -1.0], Z, X, 2.0, 2.5));
    // At a height where the pipes are s wide the hollow loses the pocket's outline moved by s.
    let outline = |s: f64| {
        let r = 2.0 + s;
        16.0 + 20.0 * s + PI * s * s + r * r * (s / r).acos() - s * (r * r - s * s).sqrt()
    };
    check(&g, 6.0, 1.0, 18.0 * 8.0 * 5.0 - 0.5 * outline(1.0) - sum(|a| outline(a.cos()) * a.cos(), 0.0, PI / 2.0));
}

#[test]
fn a_pipe_goes_round_an_elliptic_edge() {
    // A half round hole from one side, its end slanting by k: x < l + k (z - 2.5).
    let (r, l, k, t): (f64, f64, f64, f64) = (2.0, 8.0, 0.5, 1.0);
    let w = (1.0 + k * k).sqrt();
    let rod = cylinder_brep([-1.0, 5.0, 2.5], X, Y, r, 14.0);
    let rod = cut(&rod, &block([-2.0, 0.0, -2.0], [20.0, 10.0, 2.5]));
    let rod = cut(&rod, &box_brep([l - k * 5.0, 0.0, -2.5], [1.0 / w, 0.0, -k / w], Y, [k / w, 0.0, 1.0 / w], [20.0, 10.0, 20.0]));
    let g = cut(&block([0.0; 3], [20.0, 10.0, 8.0]), &rod);
    // Steiner's formula for the convex hole from the wall's inner side on, all round it, less what
    // lies beyond the wall.
    let (a, l) = (0.5 * PI * r * r, l - t);
    let side = PI * r * l + 2.0 * k * r * r;
    let v = a * l + 2.0 / 3.0 * k * r.powi(3);
    let s = a + 2.0 * r * l + side + a * w;
    let turn = PI / 2.0 * (PI * r + 2.0 * r + 2.0 * l)
        + 2.0 * r * (k / w).acos()
        + sum(|f| (-k * f.sin() / w).acos() * r * (1.0 + (k * f.cos()).powi(2)).sqrt(), 0.0, PI);
    let all = v + s * t + (0.5 * turn + 0.5 * side / r) * t * t + 4.0 / 3.0 * PI * t.powi(3);
    let beyond = a * t + (PI * r + 2.0 * r) * PI * t * t / 4.0 + 2.0 / 3.0 * PI * t.powi(3);
    let s = shell(&g, &[flat(&g, 8.0)], t).unwrap();
    let want = volume(&g).unwrap() - 18.0 * 8.0 * 7.0 + all - beyond;
    // (Of the pipe round the ellipse there is no volume in closed form; chords lose a little.)
    let v = meshed(&s);
    assert!((v - want).abs() < 2e-4 * want, "{v} instead of {want}");
}

#[test]
fn bores_grow_into_each_other_beside_spline_rounds() {
    let g = block([-10.0, -10.0, 0.0], [10.0, 10.0, 10.0]);
    let at = |v: usize| g.verts[v].p;
    let es: Vec<usize> = (0..g.edges.len()).filter(|&e| { let e = &g.edges[e]; let (p, q) = (at(e.v0), at(e.v1)); p[2] > 9. && q[2] > 9. && (p[0] - q[0]).abs() > 1. }).collect();
    let mut g = blend(&g, &es, 3.0, true).unwrap();
    for f in 0..g.faces.len() {
        let Surface::Cyl(a, r) = g.faces[f].surf else { continue };
        let y = a.o[1].signum();
        let o = a.o[0] * a.z[0];
        resurface(&mut g, f, quarter(&a, r, [0.0, 10.0 * y, 7.0], [0.0, 7.0 * y, 10.0], [-10.5 - o, 10.5 - o]));
    }
    let bore = |x: f64| cylinder_brep([x, 0.0, -1.0], Z, X, 1.0, 12.0);
    let g = cut(&cut(&g, &bore(-1.5)), &bore(1.5));
    let mut s = shell(&g, &[flat(&g, 0.0)], 1.0).unwrap();
    // As the cylinders they are, the rounds have a volume in closed form.
    for g in [&mut s] {
        for f in 0..g.faces.len() {
            let Surface::Nurbs(n) = g.faces[f].surf.clone() else { continue };
            let ((u0, u1), (v0, v1)) = (n.ku.domain(), n.kv.domain());
            let p = n.at(0.5 * (u0 + u1), 0.5 * (v0 + v1));
            let y = 7.0 * p[1].signum();
            let r = (p[1] - y).hypot(p[2] - 7.0);
            assert!((r - 3.0).abs() < 1e-6 || (r - 2.0).abs() < 1e-6, "{r}");
            resurface(g, f, Surface::Cyl(Ax::new([0.0, y, 7.0], X, Some(mul(Z, -1.0))), r.round()));
        }
    }
    let round = 1.0 - PI / 4.0;
    let want = 20.0 * (200.0 - 18.0 * round) - 20.0 * PI - 18.0 * (162.0 - 8.0 * round) + discs() * 9.0;
    let v = volume(&s).unwrap();
    assert!((v - want).abs() < 1e-5 * want, "{v} instead of {want}");
}

/// Rounds at the opened face that are smaller than the wall is thick: the hollow goes on straight.
#[test]
fn a_wall_thicker_than_the_rounds_at_its_opening() {
    let near = |g: &GBrep, ps: &[P3]| -> Vec<usize> {
        let d = |e: usize, p: P3| {
            let ed = &g.edges[e];
            ed.curve.as_ref().map_or(f64::INFINITY, |c| (0..=32).map(|k| bzk::geom::dist(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 32.0), p)).fold(f64::INFINITY, f64::min))
        };
        ps.iter().map(|&p| (0..g.edges.len()).min_by(|&a, &b| d(a, p).total_cmp(&d(b, p))).unwrap()).collect()
    };
    let bar = cylinder_brep([0.0; 3], Z, X, 5.0, 40.0);
    let round = blend(&bar, &near(&bar, &[[5.0, 0.0, 40.0]]), 1.0, true).unwrap();
    check(&round, 40.0, 2.0, PI * 9.0 * 38.0);
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let rim = [[20.0, 0.0, 20.0], [20.0, 30.0, 20.0], [0.0, 15.0, 20.0], [40.0, 15.0, 20.0]];
    check(&blend(&b, &near(&b, &rim), 1.0, true).unwrap(), 20.0, 2.0, 36.0 * 26.0 * 18.0);
    // Round on all its edges; and with a slanted hole through both ends.
    let mut all = rim.to_vec();
    all.extend(rim.map(|p| [p[0], p[1], 0.0]));
    all.extend([[0.0, 0.0, 10.0], [40.0, 0.0, 10.0], [0.0, 30.0, 10.0], [40.0, 30.0, 10.0]]);
    check(&blend(&b, &near(&b, &all), 1.0, true).unwrap(), 20.0, 2.0, 36.0 * 26.0 * 18.0);
    let a = unit([0.1, 0.0, 1.0]);
    let hole = |r: f64| cylinder_brep(madd([0.0, 0.0, 20.0], a, -40.0), a, Y, r, 80.0);
    let g = cut(&round, &hole(0.8));
    let s = shell(&g, &[flat(&g, 40.0), flat(&g, 0.0)], 2.0);
    let hollow = volume(&cut(&cylinder_brep([0.0; 3], Z, X, 3.0, 40.0), &hole(2.8))).unwrap();
    let (v, want) = (volume(&s.unwrap()).unwrap(), volume(&g).unwrap() - hollow);
    assert!((v - want).abs() < 1e-6 * want, "{v} instead of {want}");
}
