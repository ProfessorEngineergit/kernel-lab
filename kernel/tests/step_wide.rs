//! Faces of other programs, whole on closed surfaces, that must be cut open in more than one place.
use bzk::{
    geom::Shared,
    gbrep::{GBrep, GEdge, GFace, GVert},
    geom::{add, cross, dist, dot, mul, Ax, Curve, Nurbs, Surface, P3},
    gmass::volume,
    stepin, stepout,
    tess::tessellate,
};
use std::f64::consts::{PI, TAU};

fn mesh_volume(g: &GBrep, deflection: f64) -> f64 {
    let m = tessellate(g, deflection, 0.05).unwrap();
    let p = |i: u32| m.pos[i as usize];
    m.idx.chunks_exact(3).map(|t| dot(p(t[0]), cross(p(t[1]), p(t[2])))).sum::<f64>() / 6.0
}

/// A curve through f on [0, end] as a C1 cubic of n pieces.
fn spline(f: impl Fn(f64) -> P3, end: f64, n: usize) -> Curve {
    let at = |i: usize| end * i as f64 / n as f64;
    let d = |t: f64| mul(add(f(t + 1e-5), mul(f(t - 1e-5), -1.0)), 0.5e5);
    let k = at(1) / 3.0;
    let mut poles = vec![f(0.0)];
    for i in 0..n {
        poles.push(add(f(at(i)), mul(d(at(i)), k)));
        poles.push(add(f(at(i + 1)), mul(d(at(i + 1)), -k)));
    }
    poles.push(if dist(f(0.0), f(end)) < 1e-9 { f(0.0) } else { f(end) });
    let mut m = vec![2; n + 1];
    (m[0], m[n]) = (4, 4);
    Curve::Nurbs(Shared::new(Nurbs::new(3, &poles, None, &(0..=n).map(at).collect::<Vec<_>>(), &m)))
}

/// One closed edge between two faces, which lies forwards in the first.
fn two_faces(curve: Curve, t0: f64, t1: f64, a: (Surface, bool), b: (Surface, bool)) -> GBrep {
    let mut g = GBrep::default();
    g.verts.push(GVert { p: curve.at(t0), tol: 1e-7 });
    g.edges.push(GEdge { curve: Some(curve), t0, t1, v0: 0, v1: 0, tol: 1e-7, pcs: vec![].into() });
    for ((surf, rev), fw) in [(a, true), (b, false)] {
        g.faces.push(GFace { tag: 0, surf, rev, wires: vec![vec![(0, fw)]].into(), tol: 1e-7 });
    }
    g.shells.push(vec![0, 1]);
    g.solids.push(vec![0]);
    g
}

/// The torus of radii 10 and 3 sawn off at x = 11: the small piece is a patch of the torus, the large
/// one all of it but the patch, and only the way round its one edge tells which.
#[test]
fn a_torus_sawn_through_its_bulge() {
    let (big, r, cut) = (10.0, 3.0, 11.0f64);
    let top = (1.0 - ((cut - big) / r).powi(2)).sqrt();
    let rim = |s: f64| {
        let z = top * s.sin();
        let rho = big + r * (1.0 - z * z).sqrt();
        // y runs through zero where s passes a quarter turn: signed there, not a root.
        [cut, (rho * rho - cut * cut).max(0.0).sqrt() * s.cos().signum(), r * z]
    };
    // The slice at x beyond the cut, over the height z = r sin w.
    let n = 2000;
    let slice = |x: f64| {
        let lim = (1.0 - ((x - big) / r).powi(2)).max(0.0).sqrt().asin();
        (0..n).map(|i| {
            let w = lim * (2.0 * (i as f64 + 0.5) / n as f64 - 1.0);
            let rho = big + r * w.cos();
            2.0 * (rho * rho - x * x).max(0.0).sqrt() * r * w.cos() * 2.0 * lim / n as f64
        }).sum::<f64>()
    };
    // (x = 13 - 2 q^2 takes the root out of the end.)
    let cap: f64 = (0..n).map(|i| { let q = (i as f64 + 0.5) / n as f64; slice(big + r - 2.0 * q * q) * 4.0 * q / n as f64 }).sum();
    let whole = 2.0 * PI * PI * big * r * r;
    for start in [0.0f64, 0.3, 2.0, 3.1] {
        // (A rim that starts away from the places where y is a root of zero: differences need that.)
        let curve = spline(|s| rim(s + 0.4), TAU, 256);
        let torus = Surface::Torus(Ax::new([0.; 3], [0., 0., 1.], Some([start.cos(), start.sin(), 0.])), big, r);
        // Seen from beyond, the rim goes round to the left: forwards about the cap.
        let small = two_faces(curve.clone(), 0.0, TAU, (torus.clone(), false), (Surface::Plane(Ax::new([cut, 0., 0.], [-1., 0., 0.], None)), false));
        let mut large = two_faces(curve, 0.0, TAU, (torus, false), (Surface::Plane(Ax::new([cut, 0., 0.], [1., 0., 0.], None)), false));
        for f in &mut large.faces {
            f.wires[0][0].1 ^= true;
        }
        for (g, exact) in [(small, cap), (large, whole - cap)] {
            let b = stepin::import(stepout::export(&g).as_bytes()).unwrap();
            let v = volume(&b).unwrap();
            assert!((v - exact).abs() < 2e-5 * exact, "start {start}: volume {v}, not {exact}");
        }
    }
}

/// Half a ball whose rim runs through both poles of its sphere, in one edge.
#[test]
fn a_rim_through_both_poles() {
    for a in [0.7f64, PI / 2.0, 4.0] {
        let ax = Ax::new([0.; 3], [1., 0., 0.], Some([0., a.cos(), a.sin()]));
        let g = two_faces(Curve::Circle { ax, r: 2.0 }, 0.0, TAU, (Surface::Sphere(Ax::new([0.; 3], [0., 0., 1.], None), 2.0), false), (Surface::Plane(Ax::new([0.; 3], [-1., 0., 0.], None)), false));
        let b = stepin::import(stepout::export(&g).as_bytes()).unwrap();
        let v = volume(&b).unwrap();
        let exact = 16.0 / 3.0 * PI;
        assert!((v - exact).abs() < 1e-6, "volume {v}, not {exact}");
    }
}

/// A bar of rectangular section wound about the z axis (radii 3 to 4, 0.8 high, rising 2 a turn),
/// with a window right through it from the axis outwards.
fn coil_with_window(turns: f64, at: f64) -> GBrep {
    let (r, end, h, rise) = ([3.0, 4.0], TAU * turns, 0.8, 2.0 / TAU);
    let mut g = GBrep::default();
    let vert = |g: &mut GBrep, r: f64, a: f64, z: f64| {
        g.verts.push(GVert { p: [r * a.cos(), r * a.sin(), z], tol: 1e-7 });
        g.verts.len() - 1
    };
    let edge = |g: &mut GBrep, curve: Curve, t0: f64, t1: f64, v0: usize, v1: usize| {
        g.edges.push(GEdge { curve: Some(curve), t0, t1, v0, v1, tol: 1e-7, pcs: vec![].into() });
        g.edges.len() - 1
    };
    let line = |g: &mut GBrep, a: usize, b: usize| {
        let (p, q) = (g.verts[a].p, g.verts[b].p);
        let l = dist(p, q);
        edge(g, Curve::Line { p, d: mul(add(q, mul(p, -1.0)), 1.0 / l) }, 0.0, l, a, b)
    };
    let z = [0., 0., 1.];
    // Two boxes in angle and height, seen from outside: the bar's own ends, and the window's.
    // Corners by ring, side and top; edges along the angle by ring and top.
    let mut faces: Vec<(Surface, bool, Vec<Vec<(usize, bool)>>)> = Vec::new();
    let mut strips = [vec![], vec![]];
    let w0 = [at, at + 0.2];
    for window in [false, true] {
        let (a, zs) = if window { (w0, [rise * at + 0.3, rise * at + 0.5]) } else { ([0.0, end], [0.0, h]) };
        let height = |s: usize, t: usize| if window { zs[t] } else { zs[t] + rise * a[s] };
        let v = [0, 1].map(|i| [0, 1].map(|s| [0, 1].map(|t| vert(&mut g, r[i], a[s], height(s, t)))));
        let along = [0, 1].map(|i| [0, 1].map(|t| {
            let c = if window {
                Curve::Circle { ax: Ax::new([0., 0., zs[t]], z, Some([1., 0., 0.])), r: r[i] }
            } else {
                spline(|x| [r[i] * x.cos(), r[i] * x.sin(), zs[t] + rise * x], end, (96.0 * turns) as usize)
            };
            edge(&mut g, c, a[0], a[1], v[i][0][t], v[i][1][t])
        }));
        let up = [0, 1].map(|i| [0, 1].map(|s| line(&mut g, v[i][s][0], v[i][s][1])));
        let out = [0, 1].map(|s| [0, 1].map(|t| line(&mut g, v[0][s][t], v[1][s][t])));
        // (The window is what is missing: every loop the other way round, every wall facing in.)
        let turn = |w: Vec<(usize, bool)>| -> Vec<(usize, bool)> { if window { w.into_iter().rev().map(|(e, f)| (e, !f)).collect() } else { w } };
        for i in 0..2 {
            strips[i].push(turn(vec![(along[i][0], true), (up[i][1], true), (along[i][1], false), (up[i][0], false)]));
        }
        for s in 0..2 {
            let n = if s == 0 { 1.0 } else { -1.0 };
            let w = vec![(out[s][0], true), (up[1][s], true), (out[s][1], false), (up[0][s], false)];
            let w = if s == 0 { w } else { w.into_iter().rev().map(|(e, f)| (e, !f)).collect() };
            let n = if window { -n } else { n };
            faces.push((Surface::Plane(Ax::new(g.verts[v[0][s][0]].p, [n * a[s].sin(), -n * a[s].cos(), 0.0], None)), false, vec![turn(w)]));
        }
        for t in 0..2 {
            let w = turn(vec![(out[0][t], true), (along[1][t], true), (out[1][t], false), (along[0][t], false)]);
            if window {
                // Seen from above, that way round is to the left for the floor of the window.
                faces.push((Surface::Plane(Ax::new([0., 0., zs[t]], z, None)), t == 0, vec![w]));
            } else {
                let c = |i: usize| match &g.edges[along[i][t]].curve { Some(Curve::Nurbs(n)) => n.clone(), _ => unreachable!() };
                let (c0, c1) = (c(0), c(1));
                let n = (96.0 * turns) as usize;
                let mut m = vec![2; n + 1];
                (m[0], m[n]) = (4, 4);
                let ks: Vec<f64> = (0..=n).map(|i| end * i as f64 / n as f64).collect();
                let pw = c0.pw.iter().chain(&c1.pw).copied().collect();
                let s = bzk::geom::NurbsS::new(bzk::geom::Knots::from_mults(1, &[0., 1.], &[2, 2]), bzk::geom::Knots::from_mults(3, &ks, &m), pw, false, 1e-7);
                faces.push((Surface::Nurbs(Shared::new(s)), t == 0, vec![w]));
            }
        }
    }
    for i in 0..2 {
        faces.push((Surface::Cyl(Ax::new([0.; 3], z, Some([1., 0., 0.])), r[i]), i == 0, strips[i].clone()));
    }
    for (surf, rev, wires) in faces {
        // Loops above are given as seen from outside the bar; a reversed face lists them from its side.
        g.faces.push(GFace { tag: 0, surf, rev, wires: wires.into(), tol: 1e-7 });
    }
    g.shells.push((0..g.faces.len()).collect());
    g.solids.push(vec![0]);
    g
}

#[test]
fn a_strip_of_several_turns_with_a_window() {
    for (turns, at) in [(2.25, 3.0), (3.5, 8.1), (3.5, 6.2)] {
        let b = stepin::import(stepout::export(&coil_with_window(turns, at)).as_bytes()).unwrap();
        let exact = PI * turns * 7.0 * 0.8 - 0.5 * 7.0 * 0.2 * 0.2;
        let v = mesh_volume(&b, 2e-4);
        assert!((v - exact).abs() < 2e-4 * exact, "{turns} turns, window at {at}: volume {v}, not {exact}");
        let window = 0.5 * 7.0 * 0.2 * 0.2;
        assert!((v - exact).abs() < 0.1 * window, "the window counts: {v}, {exact}");
    }
}
