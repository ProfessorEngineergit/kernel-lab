//! What files of other programs hold beside clean solids: edges next to nothing, neighbours that
//! cross beside their vertex, loops through the pole of a closed spline surface.
use bzk::{
    geom::Shared,
    gbrep::{GBrep, GEdge, GFace, GVert},
    geom::{add, cross, dist, dot, mul, Ax, Curve, Knots, NurbsS, Surface, P3},
    gmass::{props, volume},
    gprim::box_brep,
    stepin, stepout,
    tess::tessellate,
};
use std::f64::consts::{FRAC_1_SQRT_2, PI};

fn mesh_volume(g: &GBrep, deflection: f64) -> f64 {
    let m = tessellate(g, deflection, 0.05).unwrap();
    let p = |i: u32| m.pos[i as usize];
    m.idx.chunks_exact(3).map(|t| dot(p(t[0]), cross(p(t[1]), p(t[2])))).sum::<f64>() / 6.0
}

/// The places of the vertices that edges have.
fn vertices(g: &GBrep) -> Vec<P3> {
    let mut v: Vec<usize> = g.edges.iter().flat_map(|e| [e.v0, e.v1]).collect();
    v.sort_unstable();
    v.dedup();
    v.into_iter().map(|v| g.verts[v].p).collect()
}

fn cube() -> String {
    stepout::export(&box_brep([0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [3.; 3]))
}

fn line(src: &str, id: &str) -> String {
    let i = src.find(&format!("\n{id}=")).unwrap() + 1;
    src[i..i + src[i..].find('\n').unwrap()].to_owned()
}

/// The k-th edge of the first loop: its record, its two vertices, and their points.
fn edge_of_loop(src: &str, k: usize) -> (String, [String; 2], [P3; 2]) {
    let at = src.find("=EDGE_LOOP(").unwrap();
    let list = &src[at..at + src[at..].find(");").unwrap()];
    let oriented = list.split('(').nth(2).unwrap().trim_end_matches(')').split(',').nth(k).unwrap().to_owned();
    let used = line(src, &oriented);
    let e = line(src, used.trim_end_matches(");").rsplit(',').nth(1).unwrap());
    let v = [1, 2].map(|i| e.split(',').nth(i).unwrap().to_owned());
    let p = [0, 1].map(|i| {
        let point = line(src, line(src, &v[i]).split(',').nth(1).unwrap().trim_end_matches(");"));
        let x: Vec<f64> = point.rsplit('(').next().unwrap().trim_end_matches("));").split(',').map(|x| x.parse().unwrap()).collect();
        [x[0], x[1], x[2]]
    });
    (e, v, p)
}

/// A Bezier edge whose two knots were written as one value has its poles still.
#[test]
fn an_edge_on_a_spline_with_one_knot_value() {
    for (a, b, poles_as_well) in [("0.", "0.", false), ("1.2E-23", "0.", false), ("0.", "0.", true)] {
        let src = cube();
        let (e, _, [p, q]) = edge_of_loop(&src, 0);
        let mut added = String::new();
        for i in 0..4 {
            let x: P3 = add(p, mul(add(q, mul(p, -1.0)), i as f64 / 3.0));
            added += &format!("#{}=CARTESIAN_POINT('',({:?},{:?},{:?}));\n", 9001 + i, x[0], x[1], x[2]);
        }
        // (With more poles than one piece takes the knots are needed: no guess.)
        let (list, m) = if poles_as_well { ("#9001,#9002,#9002,#9003,#9004", 5) } else { ("#9001,#9002,#9003,#9004", 4) };
        added += &format!("#9005=B_SPLINE_CURVE_WITH_KNOTS('',3,({list}),.UNSPECIFIED.,.F.,.F.,(4,{m}),({a},{b}),.UNSPECIFIED.);\n");
        let old = e.split(',').nth(3).unwrap();
        let src = src.replacen(&e, &e.replacen(&format!(",{old},"), ",#9005,", 1), 1).replacen("DATA;", &format!("DATA;\n{added}"), 1);
        let got = stepin::import(src.as_bytes()).map(|g| volume(&g).unwrap());
        assert_eq!(got.as_ref().is_ok_and(|v| (v - 27.0).abs() < 1e-9), !poles_as_well, "{got:?}");
    }
}

/// A straight edge shorter than a vertex is sure joins its vertices.
#[test]
fn a_straight_edge_next_to_nothing_is_left_out() {
    let src = cube();
    let (e, [v0, _], [p, q]) = edge_of_loop(&src, 0);
    let d = mul(add(q, mul(p, -1.0)), 1.0 / dist(p, q));
    let s = add(p, mul(d, 4e-8));
    // The first edge starts a little later, at a vertex of its own, with a piece between.
    let added = format!(
        "#9001=CARTESIAN_POINT('',({:?},{:?},{:?}));\n#9002=VERTEX_POINT('',#9001);\n#9003=EDGE_CURVE('',{v0},#9002,{},.T.);\n",
        s[0], s[1], s[2], e.split(',').nth(3).unwrap()
    );
    let id = &e[..e.find('=').unwrap()];
    let mut out = src.replacen(&e, &e.replacen(&format!(",{v0},"), ",#9002,", 1), 1).replacen("DATA;", &format!("DATA;\n{added}"), 1);
    let users: Vec<String> = src.lines().filter(|l| l.contains("=ORIENTED_EDGE(") && l.contains(&format!(",{id},"))).map(str::to_owned).collect();
    assert_eq!(users.len(), 2);
    for (k, u) in users.iter().enumerate() {
        let (uid, fw) = (&u[..u.find('=').unwrap()], u.contains(".T."));
        let piece = format!("#{}", 9010 + k);
        out = out.replacen("DATA;", &format!("DATA;\n{piece}=ORIENTED_EDGE('',*,*,#9003,{});", if fw { ".T." } else { ".F." }), 1);
        let l = src.lines().find(|l| l.contains("=EDGE_LOOP(") && l.split(['(', ',', ')']).any(|x| x == uid)).unwrap();
        let both = if fw { format!("{piece},{uid}") } else { format!("{uid},{piece}") };
        let new: String = {
            let at = l.find(&format!("{uid},")).or_else(|| l.find(&format!("{uid})"))).unwrap();
            format!("{}{both}{}", &l[..at], &l[at + uid.len()..])
        };
        out = out.replacen(l, &new, 1);
    }
    let g = stepin::import(out.as_bytes()).unwrap();
    assert_eq!((vertices(&g).len(), g.edges.len()), (8, 12));
    assert!((volume(&g).unwrap() - 27.0).abs() < 1e-6);
}

/// A prism over a triangle, one side of which is an arc that dips below the straight side beside it
/// before it rises: near their vertex the two are one edge between the outer faces.
#[test]
fn neighbours_that_cross_beside_their_vertex() {
    let (r, eps, h) = (10.0f64, 1e-3f64, 5.0);
    // The arc leaves the origin eps below the x axis and turns left up to an angle of one.
    let c = [r * eps.sin(), r * eps.cos()];
    let arc = |z: f64| Curve::Circle { ax: Ax::new([c[0], c[1], z], [0., 0., 1.], Some([-eps.sin(), -eps.cos(), 0.])), r };
    let top = arc(0.0).at(1.0);
    let flat = [[0.0, 0.0], [top[0], 0.0], [top[0], top[1]]];
    let mut g = GBrep::default();
    for z in [0.0, h] {
        g.verts.extend(flat.map(|p| GVert { p: [p[0], p[1], z], tol: 1e-7 }));
    }
    let edge = |g: &mut GBrep, a: usize, b: usize, curve: Option<Curve>| {
        let (p, q) = (g.verts[a].p, g.verts[b].p);
        let l = dist(p, q);
        let t1 = if curve.is_some() { 1.0 } else { l };
        let curve = curve.unwrap_or(Curve::Line { p, d: mul(add(q, mul(p, -1.0)), 1.0 / l) });
        g.edges.push(GEdge { curve: Some(curve), t0: 0.0, t1, v0: a, v1: b, tol: 1e-7, pcs: vec![].into() });
        g.edges.len() - 1
    };
    let ring = [0, 1].map(|k| [edge(&mut g, 3 * k, 3 * k + 1, None), edge(&mut g, 3 * k + 1, 3 * k + 2, None), edge(&mut g, 3 * k, 3 * k + 2, Some(arc(h * k as f64)))]);
    let up = [0, 1, 2].map(|i| edge(&mut g, i, i + 3, None));
    let plane = |p: P3, n: P3| Surface::Plane(Ax::new(p, n, None));
    let mut face = |surf: Surface, rev: bool, w: Vec<(usize, bool)>| g.faces.push(GFace { tag: 0, surf, rev, wires: vec![w].into(), tol: 1e-7 });
    let (b, t) = (ring[0], ring[1]);
    face(plane([0.; 3], [0., 0., -1.]), false, vec![(b[2], true), (b[1], false), (b[0], false)]);
    face(plane([0., 0., h], [0., 0., 1.]), false, vec![(t[0], true), (t[1], true), (t[2], false)]);
    face(plane([0.; 3], [0., -1., 0.]), false, vec![(b[0], true), (up[1], true), (t[0], false), (up[0], false)]);
    face(plane([top[0], 0., 0.], [1., 0., 0.]), false, vec![(b[1], true), (up[2], true), (t[1], false), (up[1], false)]);
    let round = Surface::Cyl(Ax::new([c[0], c[1], 0.], [0., 0., 1.], Some([-eps.sin(), -eps.cos(), 0.])), r);
    // (A reversed face lists its loop from the surface's side.)
    face(round, true, vec![(up[2], true), (t[2], false), (up[0], false), (b[2], true)]);
    g.shells.push((0..5).collect());
    g.solids.push(vec![0]);
    let got = stepin::import(stepout::export(&g).as_bytes()).unwrap();
    // Below the arc, down to the x axis: the integral of its height.
    let area = {
        let (a0, a1) = (eps, 1.0 - eps);
        // y = cy - r cos s, x = cx + r sin s, s from -eps to 1 - eps.
        c[1] * r * (a1.sin() + a0.sin()) - r * r * (0.5 * (a1 + a0) + 0.25 * ((2.0 * a1).sin() + (2.0 * a0).sin()))
    };
    let v = volume(&got).unwrap();
    assert!((v - h * area).abs() < 1e-5, "volume {v}, not {}", h * area);
    assert!((mesh_volume(&got, 1e-3) - h * area).abs() < 1e-1);
    // Two more vertices, and the flat faces' loops begin where the sides part.
    let all = vertices(&got);
    assert_eq!(all.len(), 8, "{all:?}");
    assert_eq!(all.iter().filter(|p| dist(**p, [2.0 * c[0], 0.0, p[2]]) < 1e-4).count(), 2, "{all:?}");
}

/// The ball stretched by k along the axis (so that no simple surface is recognised in it), as a
/// rational spline surface: closed round the axis, run together at both ends.
fn spline_ball(r: f64, k: f64) -> Surface {
    let w = FRAC_1_SQRT_2;
    let around = [[1., 0., 1.], [1., 1., w], [0., 1., 1.], [-1., 1., w], [-1., 0., 1.], [-1., -1., w], [0., -1., 1.], [1., -1., w], [1., 0., 1.]];
    let up = [[0., -1., 1.], [1., -1., w], [1., 0., 1.], [1., 1., w], [0., 1., 1.]];
    let pw = around.iter().flat_map(|a| up.iter().map(move |b| {
        let w = a[2] * b[2];
        [r * a[0] * b[0] * w, r * a[1] * b[0] * w, r * k * b[1] * w, w]
    })).collect();
    let ku = Knots::from_mults(2, &[0., 1., 2., 3., 4.], &[3, 2, 2, 2, 3]);
    let kv = Knots::from_mults(2, &[0., 1., 2.], &[3, 2, 3]);
    Surface::Nurbs(Shared::new(NurbsS::new(ku, kv, pw, true, 1e-7)))
}

/// An eighth of the ball: its loop meets the collapsed end once, at a corner of a right angle.
#[test]
fn a_corner_at_the_pole_of_a_closed_spline_surface() {
    let mut g = GBrep::default();
    for p in [[0., 0., 3.], [2., 0., 0.], [0., 2., 0.], [0.; 3]] {
        g.verts.push(GVert { p, tol: 1e-7 });
    }
    let quarter = PI / 2.0;
    let long = |z: P3, t: f64, x: P3| (Curve::Ellipse { ax: Ax::new([0.; 3], z, Some(x)), a: 3.0, b: 2.0 }, t, t + quarter);
    let (ex, ey, ez) = ([1., 0., 0.], [0., 1., 0.], [0., 0., 1.]);
    let line = |d: P3, l: f64| (Curve::Line { p: [0.; 3], d }, 0.0, l);
    // (Ellipses count from the long axis, which is z.)
    for ((curve, t0, t1), v0, v1) in [
        (long(ey, 0.0, ez), 0, 1),
        ((Curve::Circle { ax: Ax::new([0.; 3], ez, Some(ex)), r: 2.0 }, 0.0, quarter), 1, 2),
        (long(ex, -quarter, ez), 2, 0),
        (line(ez, 3.0), 3, 0),
        (line(ex, 2.0), 3, 1),
        (line(ey, 2.0), 3, 2),
    ] {
        g.edges.push(GEdge { curve: Some(curve), t0, t1, v0, v1, tol: 1e-7, pcs: vec![].into() });
    }
    let out = |n: P3| Surface::Plane(Ax::new([0.; 3], mul(n, -1.0), None));
    for (surf, w) in [
        (spline_ball(2.0, 1.5), vec![(0, true), (1, true), (2, true)]),
        (out(ey), vec![(0, false), (3, false), (4, true)]),
        (out(ez), vec![(1, false), (4, false), (5, true)]),
        (out(ex), vec![(2, false), (5, false), (3, true)]),
    ] {
        g.faces.push(GFace { tag: 0, surf, rev: false, wires: vec![w].into(), tol: 1e-7 });
    }
    g.shells.push((0..4).collect());
    g.solids.push(vec![0]);
    let got = stepin::import(stepout::export(&g).as_bytes()).unwrap();
    let exact = 2.0 * PI;
    let v = props(&got).unwrap().volume;
    assert!((v - exact).abs() < 1e-6, "volume {v}, not {exact}");
    // The corner is a line in the ball's parameters: an edge without a curve lies along it.
    assert_eq!(got.edges.iter().filter(|e| e.curve.is_none()).count(), 1);
    assert!((mesh_volume(&got, 1e-3) - exact).abs() < 2e-2);
}
