//! Fillets and chamfers on closed rims that are no circles: cross holes through a round bar, stubs on
//! one, holes in a slanted face.
use bzk::{
    gbool::{BoolOp, boolean},
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude},
    gfillet::blend,
    gmass::{props, volume},
    gprim::cylinder_brep,
};

fn cylinder(base: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> GBrep {
    cylinder_brep(base, axis, X, r, h)
}

const X: [f64; 3] = [1., 0., 0.];
const Z: [f64; 3] = [0., 0., 1.];
const Y: [f64; 3] = [0., 1., 0.];

fn vol(g: &GBrep) -> f64 {
    volume(g).or_else(|| props(g).map(|p| p.volume)).unwrap()
}

/// What a blend of the edge nearest to p changes in the volume.
fn change(g: &GBrep, p: [f64; 3], size: f64, fillet: bool) -> f64 {
    let d = |e: usize| {
        let ed = &g.edges[e];
        ed.curve.as_ref().map_or(f64::INFINITY, |c| {
            (0..=512).map(|k| bzk::geom::dist(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 512.), p)).fold(f64::INFINITY, f64::min)
        })
    };
    let e = (0..g.edges.len()).min_by(|&a, &b| d(a).total_cmp(&d(b))).unwrap();
    let h = blend(g, &[e], size, fillet).unwrap();
    assert!(bzk::gcheck::pcurves_off(&h, 1e-7).is_empty());
    assert_eq!((h.solids.len(), h.shells.len()), (1, 1));
    vol(&h) - vol(g)
}

fn bar(r: f64) -> (GBrep, [f64; 3]) {
    let (b, t) = (cylinder([0.; 3], Z, 10., 40.), cylinder([0., -20., 20.], Y, r, 40.));
    let x = r * 1f64.cos();
    (boolean(&b, &t, BoolOp::Cut).unwrap(), [x, -(100. - x * x).sqrt(), 20. + r * 1f64.sin()])
}

fn stub(r: f64) -> (GBrep, [f64; 3]) {
    let (b, t) = (cylinder([0.; 3], Z, 10., 40.), cylinder([0., 0., 20.], Y, r, 20.));
    let x = r * 1f64.cos();
    (boolean(&b, &t, BoolOp::Fuse).unwrap(), [x, (100. - x * x).sqrt(), 20. + r * 1f64.sin()])
}

// The volumes for the fillets were integrated apart from the kernel: over the sections of the rolling
// ball, or over columns along the hole.
#[test]
fn fillets_of_cross_holes_and_stubs() {
    for (body, r, size, want, tol) in [
        (bar as fn(f64) -> (GBrep, [f64; 3]), 3., 0.5, -1.6359783, 2e-6),
        (bar, 6., 1., -24.8276926, 2e-6),
        (stub, 3., 0.5, 0.7310786, 2e-6),
        (stub, 6., 1., 4.3260428, 2e-6),
        (stub, 9., 0.5, 1.2871084, 2e-6),
    ] {
        let (g, p) = body(r);
        let v = change(&g, p, size, true);
        assert!((v - want).abs() < tol, "r {r}, size {size}: {v} for {want}");
    }
}

// The chamfers against the volumes OCCT gives. The last one's contact line goes over the bar's seam,
// which moves out of its way.
#[test]
fn chamfers_of_cross_holes_and_stubs() {
    for (body, r, size, want) in [
        (bar as fn(f64) -> (GBrep, [f64; 3]), 3., 0.5, 12004.859153475),
        (bar, 6., 1., 10392.593396350),
        (stub, 3., 0.5, 12854.770972039),
        (stub, 6., 1., 13769.338685607),
    ] {
        let (g, p) = body(r);
        let v = vol(&g) + change(&g, p, size, false);
        assert!((v - want).abs() < 5e-8 * want, "r {r}, size {size}: {v} for {want}");
    }
}

#[test]
fn a_hole_in_a_slanted_face() {
    let at = [[20., 0.], [-10., 17.], [-10., -17.]];
    let loops = vec![(0..3).map(|k| Seg2::Line { a: at[k], b: at[(k + 1) % 3] }).collect()];
    let g = extrude(&Profile { o: [0.; 3], n: [1., 0., 0.], x: Y, loops }, 20.).unwrap();
    for (r, size, want, tol) in [(4., 1., 20.99878961, 1e-7), (1.5, 0.5, 1.99293293, 1e-7), (1.5, 1., 8.36048, 2e-5)] {
        let h = boolean(&g, &cylinder([10., -20., 8.], Y, r, 200.), BoolOp::Cut).unwrap();
        // The slanted face is 17 y + 30 z = 340.
        let v = change(&h, [10. - r, (340. - 240.) / 17., 8.], size, true);
        assert!((v + want).abs() < tol, "r {r}, size {size}: {v} for {want}");
    }
}

/// A hole slanted against the bar's axis, where the seam of the hole's face runs through the rim.
#[test]
fn a_slanted_hole_through_a_round_bar() {
    let (bar, hole) = (
        cylinder([0.; 3], Z, 15., 20.),
        cylinder([-49.579440190872873, 39.087543654707844, 21.54155395408339], [0.80454186325983712, -0.54720142835374819, -0.23083107908166778], 5., 200.),
    );
    let g = boolean(&bar, &hole, BoolOp::Cut).unwrap();
    // Integrated over columns along the hole.
    let v = change(&g, [-12.699243539601174, 7.9830579293115163, 10.633970359722458], 2., true);
    assert!((v + 78.43524).abs() < 2e-4, "{v}");
}

/// A groove's fill joins the edges beside it smoothly to others: those were not picked and stay sharp.
#[test]
fn only_picked_edges_after_a_fill() {
    let (boss, foot) = (cylinder([0.; 3], Z, 10., 4.), cylinder([0., 0., -10.], Z, 20., 10.));
    let g = boolean(&boolean(&foot, &boss, BoolOp::Fuse).unwrap(), &cylinder([9., 0., -5.], Z, 1.5, 20.), BoolOp::Cut).unwrap();
    // Where the hole's wall leaves the boss.
    let x: f64 = (100. + 81. - 2.25) / 18.;
    let near = |p: [f64; 3]| {
        let d = |e: usize| {
            let ed = &g.edges[e];
            ed.curve.as_ref().map_or(f64::INFINITY, |c| bzk::geom::dist(c.at(0.5 * (ed.t0 + ed.t1)), p))
        };
        (0..g.edges.len()).min_by(|&a, &b| d(a).total_cmp(&d(b))).unwrap()
    };
    let (line, groove) = (near([x, (100. - x * x).sqrt(), 2.]), near([-10., 0., 0.]));
    let [a, b] = [line, groove].map(|e| vol(&blend(&g, &[e], 0.3, true).unwrap()) - vol(&g));
    if let Ok(h) = blend(&g, &[line, groove], 0.3, true) {
        assert!((vol(&h) - vol(&g) - a - b).abs() < 0.02, "{a} {b} {}", vol(&h) - vol(&g));
    }
}

/// The fillet at the foot of a step that is wider than the step's floor: it must not stand out as a collar.
#[test]
fn no_collar_past_the_edge() {
    let (post, base) = (cylinder([0.; 3], Z, 8., 14.), cylinder([0.; 3], Z, 10., 5.));
    let base = {
        // The base's rim is round, so that the floor goes on smoothly into it.
        let e = (0..base.edges.len()).find(|&e| base.edges[e].curve.as_ref().is_some_and(|c| c.at(0.)[2] > 4.9 && c.at(0.)[2] < 5.1 && c.at(1.)[2] > 4.9)).unwrap();
        blend(&base, &[e], 0.5, true).unwrap()
    };
    let g = boolean(&base, &post, BoolOp::Fuse).unwrap();
    let foot = (0..g.edges.len()).find(|&e| g.edges[e].curve.as_ref().is_some_and(|c| [0., 1., 2.].iter().all(|&t| { let p = c.at(t); (p[2] - 5.).abs() < 1e-9 && (p[0].hypot(p[1]) - 8.).abs() < 1e-9 }))).unwrap();
    assert!(blend(&g, &[foot], 1., true).is_ok());
    // Radius 3: the ball touches the post and the rim's round. By formula, in rings from the post on.
    let (c, end) = (4.5 + 10f64.sqrt(), 9.5 + 0.5 * 1.5 / 3.5);
    let ring = |r: f64| {
        let floor = if r <= 9.5 { 5. } else { 4.5 + (0.25 - (r - 9.5) * (r - 9.5)).sqrt() };
        2. * std::f64::consts::PI * r * (c - (9. - (11. - r) * (11. - r)).sqrt() - floor)
    };
    let (n, w) = (200_000, end - 8.);
    let want = (0..n).map(|k| ring(8. + w * (k as f64 + 0.5) / n as f64)).sum::<f64>() * w / n as f64;
    let got = vol(&blend(&g, &[foot], 3., true).unwrap()) - vol(&g);
    assert!((got - want).abs() < 1e-5 * want, "{got} for {want}");
}
