//! Shells of parts whose walls are given as splines or turned lines, against the same parts in
//! closed form.

use bzk::{
    geom::Shared,
    gbrep::GBrep,
    geom::{Ax, Curve, Knots, Nurbs, NurbsS, P3, Surface, add, dist, dot, madd, mul, pcurve, sub, unit},
    gfillet::blend,
    gmass::volume,
    gprim::{box_brep, cylinder_brep},
    gshell::shell,
};
use std::f64::consts::PI;

const X: P3 = [1.0, 0.0, 0.0];
const Y: P3 = [0.0, 1.0, 0.0];
const Z: P3 = [0.0, 0.0, 1.0];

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

/// A block 20 x 20 x 10, its upper edges along x rounded with radius 3, the rounds as splines.
fn block() -> GBrep {
    let block = box_brep([-10., -10., 0.], X, Y, Z, [20., 20., 10.]);
    let at = |v: usize| block.verts[v].p;
    let es: Vec<usize> = (0..block.edges.len()).filter(|&e| { let e = &block.edges[e]; let (p, q) = (at(e.v0), at(e.v1)); p[2] > 9. && q[2] > 9. && (p[0] - q[0]).abs() > 1. }).collect();
    let mut g = blend(&block, &es, 3., true).unwrap();
    for f in 0..g.faces.len() {
        let Surface::Cyl(a, r) = g.faces[f].surf.clone() else { continue };
        let s = dot(a.o, Y).signum();
        let (p, q) = (madd(a.o, Y, 3. * s), madd(a.o, Z, 3.));
        let o = dot(a.o, a.z);
        // A little longer than the face at both ends.
        resurface(&mut g, f, quarter(&a, r, p, q, [-10.5 - o, 10.5 - o]));
    }
    g
}

fn face(g: &GBrep, n: P3, h: f64) -> usize {
    g.faces.iter().position(|f| matches!(f.surf, Surface::Plane(a) if dot(a.z, n).abs() > 0.999 && (dot(a.o, n) - h).abs() < 1e-9)).unwrap()
}

/// Every spline of the shell is a cylinder of radius 3 (outside) or 2 to 1e-7; as such the shell
/// has the volume v.
fn check(r: &GBrep, v: f64) {
    let mut r = r.clone();
    let mut n = 0;
    for f in 0..r.faces.len() {
        let Surface::Nurbs(s) = r.faces[f].surf.clone() else { continue };
        let ((u0, u1), (v0, v1)) = (s.ku.domain(), s.kv.domain());
        let side = s.at(u0, v0)[1].signum();
        let ax = Ax { o: [0., 7. * side, 7.], z: X, x: Y, y: Z };
        let off = |p: P3| (p[1] - 7. * side).hypot(p[2] - 7.);
        let rad = off(s.at(u0, v0)).round();
        for i in 0..=30 {
            for j in 0..=30 {
                let p = s.at(u0 + (u1 - u0) * i as f64 / 30., v0 + (v1 - v0) * j as f64 / 30.);
                assert!((off(p) - rad).abs() < 1e-7, "{}", off(p) - rad);
            }
        }
        n += if rad == 2. { 1 } else { 0 };
        resurface(&mut r, f, Surface::Cyl(ax, rad));
    }
    assert_eq!(n, 2);
    let w = volume(&r).unwrap();
    assert!((w - v).abs() < 1e-7 * v, "{w} != {v}");
}

#[test]
fn spline_rounds_get_thinner_with_the_wall() {
    let g = block();
    // Half the section: 7 wide up to z = 10 and the round's column.
    let half = |r: f64, w: f64, z: f64| (w - r) * z + r * (z - r) + 0.25 * PI * r * r;
    let solid = 20. * 2. * half(3., 10., 10.);
    // One end opened: the rounds end at a flat rim.
    let r = shell(&g, &[face(&g, X, 10.)], 1.).unwrap();
    check(&r, solid - 19. * 2. * half(2., 9., 8.));
    // The bottom opened: they run from wall to wall.
    let r = shell(&g, &[face(&g, Z, 0.)], 1.).unwrap();
    check(&r, solid - 18. * 2. * half(2., 9., 9.));
}

#[test]
fn a_wall_thicker_than_a_spline_round_uses_it_up() {
    // Moved by more than its radius the round folds over; the walls beside it meet in an edge.
    let g = block();
    let r = shell(&g, &[face(&g, Z, 0.)], 3.5).unwrap();
    assert_eq!(r.faces.iter().filter(|f| matches!(f.surf, Surface::Nurbs(_))).count(), 2);
    let mut r = r;
    for f in 0..r.faces.len() {
        let Surface::Nurbs(s) = r.faces[f].surf.clone() else { continue };
        let side = s.at(s.ku.domain().0, s.kv.domain().0)[1].signum();
        resurface(&mut r, f, Surface::Cyl(Ax { o: [0., 7. * side, 7.], z: X, x: Y, y: Z }, 3.));
    }
    let want = 20. * 2. * (7. * 10. + 3. * 7. + 0.25 * PI * 9.) - 13. * 13. * 6.5;
    let v = volume(&r).unwrap();
    assert!((v - want).abs() < 1e-7 * want, "{v} != {want}");
}

#[test]
fn a_turned_line_is_a_cylinder() {
    let g = cylinder_brep([0., 0., 0.], Z, X, 10., 10.);
    let f = g.faces.iter().position(|f| matches!(f.surf, Surface::Cyl(..))).unwrap();
    // The wall as a line turned about z, run downwards, so the normal points inwards.
    for (from, to) in [(0., 10.), (10., 0.)] {
        let mut h = g.clone();
        let n = Nurbs::new(1, &[[10., 0., from], [10., 0., to]], None, &[0., 1.], &[2, 2]);
        h.faces[f].surf = Surface::Revolution(Box::new(Curve::Nurbs(Shared::new(n))), [0.; 3], Z);
        let down = to < from;
        let v = |p: [f64; 2]| [p[0], (p[1] - from) / (to - from)];
        for e in h.edges.iter_mut() {
            let (t0, t1) = (e.t0, e.t1);
            for (_, pc, pc2) in e.pcs.iter_mut().filter(|x| x.0 == f) {
                let line = |pc: &bzk::geom::PCurve| {
                    let (a, b) = (v(pc.at(t0)), v(pc.at(t1)));
                    let d = [(b[0] - a[0]) / (t1 - t0), (b[1] - a[1]) / (t1 - t0)];
                    bzk::geom::PCurve::Line { o: [a[0] - d[0] * t0, a[1] - d[1] * t0], d }
                };
                *pc = line(pc);
                *pc2 = pc2.as_ref().map(line);
                if let (true, Some(p2)) = (down, pc2.as_mut()) {
                    std::mem::swap(pc, p2);
                }
            }
        }
        if down {
            let f = &mut h.faces[f];
            f.rev = !f.rev;
            f.wires.iter_mut().for_each(|w| { w.reverse(); w.iter_mut().for_each(|u| u.1 = !u.1) });
        }
        let p = h.faces[f].surf.at(0.3, 0.2);
        assert!((p[0].hypot(p[1]) - 10.).abs() < 1e-12 && dist(p, [0., 0., 0.]) > 9.);
        let r = shell(&h, &[face(&h, Z, 10.)], 1.).unwrap();
        let w = PI * (1000. - 81. * 9.);
        assert!((volume(&r).unwrap() - w).abs() < 1e-9 * w);
    }
}
