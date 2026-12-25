//! Rounds and chamfers on the seam where a solid goes on in a loft: four edges meet at its corners, so a blend
//! runs out over two walls.

use bzk::{
    gbrep::GBrep,
    gcreate::{LoftEnd, LoftOptions, LoftSection, Profile, Seg2, joined, loft_with},
    geom::{Curve, P3, cross, dist, dot, len, unit},
    gfillet::{RunBlend, Section, Size, blend, blend_with},
    gmass::props,
    gprim::box_brep,
    gshell::pick_faces,
    tess::tessellate,
};

const X: P3 = [1., 0., 0.];
const Y: P3 = [0., 1., 0.];
const Z: P3 = [0., 0., 1.];

fn sound(g: &GBrep) -> f64 {
    let m = tessellate(g, 0.02, 0.05).unwrap();
    let mut open = std::collections::HashMap::new();
    for t in m.idx.chunks_exact(3) {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            *open.entry((a.min(b), a.max(b))).or_insert(0) += if a < b { 1 } else { -1 };
        }
    }
    assert!(open.values().all(|&x| x == 0));
    assert_eq!(g.solids.len(), 1);
    props(g).unwrap().volume
}

fn edge_at(g: &GBrep, p: P3) -> usize {
    let d = |e: &bzk::gbrep::GEdge| {
        let c = e.curve.as_ref().unwrap();
        (0..=400).map(|k| dist(c.at(e.t0 + (e.t1 - e.t0) * k as f64 / 400.), p)).fold(f64::INFINITY, f64::min)
    };
    (0..g.edges.len()).filter(|&i| g.edges[i].curve.is_some()).min_by(|&a, &b| d(&g.edges[a]).total_cmp(&d(&g.edges[b]))).unwrap()
}

/// A box that goes on in a loft from its top to a circle.
fn neck(r: f64, h: f64) -> GBrep {
    let b = box_brep([-8., -5., 0.], X, Y, Z, [16., 10., 5.]);
    let top = pick_faces(&b, &[[3., 1., 5.]]).unwrap()[0];
    let p = Profile { o: [0., 0., 5. + h], n: Z, x: X, loops: vec![vec![Seg2::Circle { c: [0., 0.], r }]] };
    let o = LoftOptions { ruled: false, start: LoftEnd::Free, end: LoftEnd::Free, guides: vec![], keep_shape: false, centre: None, closed: false };
    let l = loft_with(&[LoftSection::Face(&b, top), LoftSection::Profile(&p)], &o).unwrap();
    joined(&b, &[top], &l).unwrap()
}

/// What a small ball takes off an edge, by the angle between the faces along it: r^2 (tan(a/2) - a/2) per length.
fn sliver(g: &GBrep, e: usize, chamfer: bool) -> f64 {
    let ed = &g.edges[e];
    let c = ed.curve.as_ref().unwrap();
    let f: Vec<usize> = (0..g.faces.len()).filter(|&f| g.faces[f].wires.iter().flatten().any(|u| u.0 == e)).collect();
    const N: usize = 2000;
    (0..N).map(|k| {
        let (p, d) = c.d1(ed.t0 + (ed.t1 - ed.t0) * (k as f64 + 0.5) / N as f64);
        let n = [0, 1].map(|i| {
            let q = g.faces[f[i]].surf.invert(p, None);
            let n = unit(g.faces[f[i]].surf.normal(q[0], q[1]));
            if g.faces[f[i]].rev { n.map(|x| -x) } else { n }
        });
        let a = len(cross(n[0], n[1])).atan2(dot(n[0], n[1]));
        let s = if chamfer { 0.5 * a.sin() } else { (0.5 * a).tan() - 0.5 * a };
        s * len(d) * (ed.t1 - ed.t0).abs() / N as f64
    }).sum()
}

#[test]
fn a_blend_on_the_seam_of_a_loft() {
    for (r, h, at) in [(4., 10., [0., 5., 5.]), (4., 3., [0., 5., 5.]), (3., 4., [8., 0., 5.]), (4.5, 2., [0., -5., 5.])] {
        let g = neck(r, h);
        let e = edge_at(&g, at);
        assert!(matches!(g.edges[e].curve, Some(Curve::Line { .. }) | Some(Curve::Nurbs(_))));
        let v = sound(&g);
        for fillet in [true, false] {
            let want = sliver(&g, e, !fillet);
            let off = [0.2, 0.1].map(|s| (v - sound(&blend(&g, &[e], s, fillet).unwrap())) / (s * s));
            println!("{r} {h} {at:?} {fillet}: {off:?} {want}");
            // The rest falls with the size.
            assert!((2. * off[1] - off[0] - want).abs() < 0.01 * want, "{off:?} not {want}");
        }
        let c = g.edges[e].curve.as_ref().unwrap();
        let ends = [g.edges[e].t0, g.edges[e].t1].map(|t| c.at(t));
        let size = Size::Linear(vec![(ends[0], 0.3), (ends[1], 0.6)]);
        for section in [Section::Round, Section::Curvature, Section::Conic(0.6), Section::Chamfer] {
            let h = blend_with(&g, &[RunBlend { edges: vec![e], size: size.clone(), section }]).unwrap();
            assert!(sound(&h) < v);
            assert_eq!(h.faces.len(), g.faces.len() + 1);
        }
    }
}

/// The whole seam: at each of its corners two blends meet between four faces. In any order and all at once the
/// same solid; for small sizes what the four take off is the sum of what each does.
#[test]
fn a_blend_all_round_the_seam_of_a_loft() {
    let mid = [[0., 5., 5.], [0., -5., 5.], [8., 0., 5.], [-8., 0., 5.]];
    let g = neck(4., 10.);
    let v = sound(&g);
    for fillet in [true, false] {
        let want: f64 = mid.iter().map(|&p| sliver(&g, edge_at(&g, p), !fillet)).sum();
        let off = |s: f64| {
            let all = blend(&g, &mid.map(|p| edge_at(&g, p)), s, fillet).unwrap();
            let one = [2, 0, 3, 1].iter().fold(g.clone(), |h, &k| blend(&h, &[edge_at(&h, mid[k])], s, fillet).unwrap());
            let (a, b) = (sound(&all), sound(&one));
            assert!((a - b).abs() < 1e-6, "{a} {b}");
            assert_eq!(all.faces.len(), g.faces.len() + 4);
            (v - a) / (s * s)
        };
        let (a, b) = (off(0.2), off(0.1));
        println!("{fillet}: {a} {b} {want}");
        assert!((2. * b - a - want).abs() < 0.02 * want, "{a} {b} not {want}");
    }
    // Every corner alike, where both contacts end in one point; and almost: a sliver of a wall between them.
    for (x, y) in [(7., 7.), (7.182, 7.209), (7.001, 7.)] {
        let b = box_brep([-x, -y, 0.], X, Y, Z, [2. * x, 2. * y, 5.]);
        let top = pick_faces(&b, &[[3., 1., 5.]]).unwrap()[0];
        let p = Profile { o: [0., 0., 15.], n: Z, x: X, loops: vec![vec![Seg2::Circle { c: [0., 0.], r: 4. }]] };
        let l = loft_with(&[LoftSection::Face(&b, top), LoftSection::Profile(&p)], &LoftOptions::default()).unwrap();
        let g = joined(&b, &[top], &l).unwrap();
        let es = [[0., y, 5.], [0., -y, 5.], [x, 0., 5.], [-x, 0., 5.]].map(|p| edge_at(&g, p));
        for (s, fillet) in [(0.5, true), (2., true), (0.5, false), (1.5, false)] {
            let h = blend(&g, &es, s, fillet).unwrap_or_else(|e| panic!("{x} {y} {s} {fillet}: {e}"));
            assert!(sound(&h) < sound(&g));
            assert_eq!(h.faces.len(), g.faces.len() + 4);
        }
    }
}
