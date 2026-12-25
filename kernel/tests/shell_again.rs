//! Hollowed housings whose top edge has a larger round than their upright ones, opened below. The wall is the
//! solid without a smaller one of the same kind: its walls moved in, its rounds smaller by the thickness.
use bzk::{
    gbrep::GBrep,
    gcreate::{Profile, Seg2, extrude, taper},
    gedit::remove,
    gfillet::blend,
    gmass::props,
    gshell::shell,
};

fn vol(g: &GBrep) -> f64 {
    props(g).unwrap().volume
}

fn edge(g: &GBrep, p: [f64; 3]) -> usize {
    let d = |e: usize| {
        let ed = &g.edges[e];
        ed.curve.as_ref().map_or(f64::INFINITY, |c| {
            (0..=64).map(|k| bzk::geom::dist(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 64.), p)).fold(f64::INFINITY, f64::min)
        })
    };
    (0..g.edges.len()).min_by(|&a, &b| d(a).total_cmp(&d(b))).unwrap()
}

/// 40 by 30 at the bottom and 20 high, all of it smaller by the thickness t.
fn body(lean: f64, r: f64, size: f64, t: f64) -> GBrep {
    let i = t / lean.cos();
    let p = [[i, i], [40. - i, i], [40. - i, 30. - i], [i, 30. - i]];
    let l = (0..4).map(|k| Seg2::Line { a: p[k], b: p[(k + 1) % 4] }).collect();
    let p = Profile { o: [0.; 3], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![l] };
    let h = 20. - t;
    let g = if lean == 0. { extrude(&p, h) } else { taper(&p, h, lean) }.unwrap();
    let m = i + 0.5 * h * lean.tan();
    let e = [[m, m], [40. - m, m], [40. - m, 30. - m], [m, 30. - m]].map(|q| edge(&g, [q[0], q[1], 0.5 * h]));
    let g = if r > t { blend(&g, &e, r - t, true).unwrap() } else { g };
    let e = edge(&g, [20., i + h * lean.tan(), h]);
    blend(&g, &[e], size - t, true).unwrap()
}

fn flat(g: &GBrep, z: f64) -> usize {
    (0..g.faces.len()).find(|&f| matches!(&g.faces[f].surf, bzk::geom::Surface::Plane(a) if a.z[2].abs() > 0.999 && (a.o[2] - z).abs() < 1e-9)).unwrap()
}

#[test]
fn as_thick_everywhere() {
    for (lean, r, size, t) in [(0., 1., 3., 0.7), (0., 2., 2.5, 0.7), (0.05, 2., 2.5, 0.7), (-0.17, 3., 8., 0.7), (0.03, 3., 8., 2.6)] {
        let g = body(lean, r, size, 0.);
        let s = shell(&g, &[flat(&g, 0.)], t).unwrap();
        let want = vol(&g) - vol(&body(lean, r, size, t));
        assert!((vol(&s) - want).abs() < 1e-7 * want, "{lean} {r} {size} {t}: {} for {want}", vol(&s));
        assert!(bzk::gcheck::pcurves_off(&s, 1e-7).is_empty());
    }
}

#[test]
fn the_rounds_come_off() {
    for lean in [0., 0.05, -0.17] {
        let g = body(lean, 2., 2.5, 0.);
        // All that touches neither the walls' lower half nor the top's middle.
        let (top, low) = (flat(&g, 20.), flat(&g, 0.));
        let ef: Vec<Vec<usize>> = (0..g.faces.len()).map(|f| g.faces[f].wires.iter().flatten().map(|u| u.0).collect()).collect();
        let by = |f: usize, q: usize| ef[f].iter().any(|e| ef[q].contains(e));
        let gone: Vec<usize> = (0..g.faces.len()).filter(|&f| f != top && f != low && !by(f, low)).collect();
        assert_eq!(gone.len(), 8);
        let h = remove(&g, &gone).unwrap();
        assert_eq!(h.faces.len(), 10);
        // A box or a cut pyramid, less what the four upright rounds take from it.
        let z = 20. * lean.tan();
        let whole = 20. / 3. * (1200. + (40. - 2. * z) * (30. - 2. * z) + (1200. * (40. - 2. * z) * (30. - 2. * z)).sqrt());
        assert!(vol(&h) > vol(&g) && vol(&h) < whole * 1.001, "{} {whole}", vol(&h));
        let e = edge(&h, [20., z, 20.]);
        assert!((vol(&blend(&h, &[e], 2.5, true).unwrap()) - vol(&g)).abs() < 1e-7 * vol(&g));
    }
}
