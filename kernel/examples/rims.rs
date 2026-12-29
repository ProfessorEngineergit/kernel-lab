//! Rims of slanted and flat tops over many outlines, outside, inside and at the foot: refusals, volumes and times.
use bzk::{gbool::{BoolOp, boolean}, gbrep::GBrep, gcreate::{Profile, Seg2, extrude}, geom::*, gfillet::blend, gmass::props};
use std::f64::consts::PI;
fn vol(g: &GBrep) -> f64 { props(g).unwrap().volume }
fn main() {
    let only: Option<String> = std::env::args().nth(1);
    let q = 0.5f64.sqrt();
    let spline = |a: P2, da: P2, b: P2, db: P2| Seg2::Spline { poles: vec![a, [a[0] + da[0], a[1] + da[1]], [b[0] - db[0], b[1] - db[1]], b] };
    let outlines: Vec<(&str, Vec<Seg2>)> = vec![
        ("stadium", vec![Seg2::Line { a: [-20., -10.], b: [20., -10.] }, Seg2::Arc { a: [20., -10.], m: [30., 0.], b: [20., 10.] }, Seg2::Line { a: [20., 10.], b: [-20., 10.] }, Seg2::Arc { a: [-20., 10.], m: [-30., 0.], b: [-20., -10.] }]),
        ("rounded", vec![Seg2::Line { a: [-16., -10.], b: [16., -10.] }, Seg2::Arc { a: [16., -10.], m: [16. + 4. * q, -6. - 4. * q], b: [20., -6.] }, Seg2::Line { a: [20., -6.], b: [20., 6.] }, Seg2::Arc { a: [20., 6.], m: [16. + 4. * q, 6. + 4. * q], b: [16., 10.] }, Seg2::Line { a: [16., 10.], b: [-16., 10.] }, Seg2::Arc { a: [-16., 10.], m: [-16. - 4. * q, 6. + 4. * q], b: [-20., 6.] }, Seg2::Line { a: [-20., 6.], b: [-20., -6.] }, Seg2::Arc { a: [-20., -6.], m: [-16. - 4. * q, -6. - 4. * q], b: [-16., -10.] }]),
        ("two arcs", vec![Seg2::Line { a: [-20., -10.], b: [10., -10.] }, Seg2::Arc { a: [10., -10.], m: [10. + 10. * q, -10. * q], b: [20., 0.] }, Seg2::Arc { a: [20., 0.], m: [15. + 5. * q, 5. * q], b: [15., 5.] }, Seg2::Line { a: [15., 5.], b: [-20., 5.] }, Seg2::Line { a: [-20., 5.], b: [-20., -10.] }]),
        ("ellipse end", vec![Seg2::Line { a: [-20., -10.], b: [20., -10.] }, Seg2::Arc { a: [20., -10.], m: [20. + 10. * q, -10. * q], b: [30., 0.] }, Seg2::Ellipse { c: [15., 0.], major: [15., 0.], minor: 8., arc: Some((0., 0.5 * PI)) }, Seg2::Line { a: [15., 8.], b: [-20., 8.] }, Seg2::Line { a: [-20., 8.], b: [-20., -10.] }]),
        ("ellipse", vec![Seg2::Ellipse { c: [0., 0.], major: [25., 0.], minor: 12., arc: None }]),
        ("circle", vec![Seg2::Circle { c: [0., 0.], r: 12. }]),
        ("spline side", vec![Seg2::Line { a: [-20., -10.], b: [5., -10.] }, spline([5., -10.], [12., 0.], [20., 5.], [0., 9.]), Seg2::Line { a: [20., 5.], b: [20., 12.] }, Seg2::Line { a: [20., 12.], b: [-20., 12.] }, Seg2::Line { a: [-20., 12.], b: [-20., -10.] }]),
        ("wave", vec![Seg2::Line { a: [-20., -10.], b: [-8., -10.] }, spline([-8., -10.], [6., 0.], [8., -4.], [6., 0.]), Seg2::Line { a: [8., -4.], b: [20., -4.] }, Seg2::Line { a: [20., -4.], b: [20., 10.] }, Seg2::Line { a: [20., 10.], b: [-20., 10.] }, Seg2::Line { a: [-20., 10.], b: [-20., -10.] }]),
        ("notch", vec![Seg2::Line { a: [-20., -10.], b: [-6., -10.] }, Seg2::Arc { a: [-6., -10.], m: [0., -4.], b: [6., -10.] }, Seg2::Line { a: [6., -10.], b: [20., -10.] }, Seg2::Line { a: [20., -10.], b: [20., 10.] }, Seg2::Line { a: [20., 10.], b: [-20., 10.] }, Seg2::Line { a: [-20., 10.], b: [-20., -10.] }]),
        ("s bend", vec![Seg2::Line { a: [-20., -10.], b: [0., -10.] }, Seg2::Arc { a: [0., -10.], m: [5. * q, -5. - 5. * q], b: [5., -5.] }, Seg2::Arc { a: [5., -5.], m: [10. - 5. * q, -5. + 5. * q], b: [10., 0.] }, Seg2::Line { a: [10., 0.], b: [20., 0.] }, Seg2::Line { a: [20., 0.], b: [20., 10.] }, Seg2::Line { a: [20., 10.], b: [-20., 10.] }, Seg2::Line { a: [-20., 10.], b: [-20., -10.] }]),
    ];
    let slab = |w: f64, lean: f64, up: f64| {
        // A thick slab whose top is the slanted plane through [0, 0, 20 + up].
        let (s, c) = lean.sin_cos();
        let p = [[-w, -w], [w, -w], [w, w], [-w, w]];
        extrude(&Profile { o: [0., 0., 20. + up], n: [-s, 0., c], x: [c, 0., s], loops: vec![(0..4).map(|k| Seg2::Line { a: p[k], b: p[(k + 1) % 4] }).collect()] }, -60.).unwrap()
    };
    let (mut n, mut no, mut bad, mut worst) = (0, 0, 0, 0.0f64);
    for (name, l) in &outlines {
        let prism = |z: f64, h: f64| extrude(&Profile { o: [0., 0., z], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![l.clone()] }, h).unwrap();
        for lean in [0.0f64, 0.05, 0.3, 0.7] {
            let up = [-lean.sin(), 0., lean.cos()];
            let on = |p: P3| (dot(up, p) - up[2] * 20.).abs();
            let bodies = [
                ("top", boolean(&prism(-30., 100.), &slab(100., lean, 0.), BoolOp::Common)),
                ("mouth", boolean(&slab(60., lean, 0.), &prism(-90., 200.), BoolOp::Cut)),
                ("foot", boolean(&slab(60., lean, 0.), &prism(-10., 80.), BoolOp::Fuse)),
            ];
            for (what, g) in bodies {
                let Ok(g) = g else { println!("BODY {name} {lean} {what}: {:?}", g.err()); continue };
                // The rim: edges in the slanted plane that lie on the outline's walls.
                let rim: Vec<usize> = (0..g.edges.len()).filter(|&e| { let ed = &g.edges[e]; ed.curve.as_ref().is_some_and(|c| (0..=4).all(|k| { let p = c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 4.); on(p) < 1e-6 && p[0].abs() < 40. && p[1].abs() < 40. })) }).collect();
                let v = vol(&g);
                for r in [0.3, 1., 2.5] {
                    for round in [true, false] {
                        for pick in ["all", "one"] {
                            let id = format!("{name}/{lean}/{what}/{r}/{}/{pick}", if round { "round" } else { "bevel" });
                            if only.as_ref().is_some_and(|o| !id.contains(o.as_str())) { continue }
                            let es = if pick == "all" { rim.clone() } else { vec![rim[rim.len() / 2]] };
                            let t = std::time::Instant::now();
                            let h = blend(&g, &es, r, round);
                            let ms = t.elapsed().as_secs_f64() * 1e3;
                            n += 1; worst = worst.max(ms);
                            match h {
                                Err(e) => { no += 1; println!("NO {id} {ms:.0} ms: {e}") }
                                Ok(h) => {
                                    let by = (v - vol(&h)) * if what == "foot" { -1. } else { 1. };
                                    let mut on = es.clone();
                                    if pick == "one" { on = bzk_run(&g, &rim, es[0]); }
                                    let want: f64 = on.iter().map(|&e| section(&g, e, r, round)).sum();
                                    let off = by / want - 1.;
                                    let t = bzk::tess::tessellate(&h, 0.05, 0.3);
                                    if off.abs() > 0.04 + 0.25 * r.min(1.) * (r / 2.5) || t.is_err() || h.solids.len() != 1 { bad += 1; println!("BAD {id}: {by:.5} for {want:.5}, mesh {:?}, {} solids", t.err(), h.solids.len()) }
                                    if ms > 400. { println!("SLOW {id} {ms:.0} ms") }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    println!("{n} blends, {no} refused, {bad} bad, longest {worst:.0} ms");
}
/// The edges of the rim that go on smoothly from e.
fn bzk_run(g: &GBrep, rim: &[usize], e: usize) -> Vec<usize> {
    let mut on = vec![e];
    loop {
        let more = rim.iter().copied().find(|x| !on.contains(x) && on.iter().any(|&y| {
            let end = |e: usize| { let ed = &g.edges[e]; let c = ed.curve.as_ref().unwrap(); [(ed.v0, unit(c.d1(ed.t0).1)), (ed.v1, unit(c.d1(ed.t1).1))] };
            end(*x).iter().any(|a| end(y).iter().any(|b| a.0 == b.0 && len(cross(a.1, b.1)) < 2e-3))
        }));
        match more { Some(x) => on.push(x), None => return on }
    }
}
/// What a blend's sections across an edge hold, along it.
fn section(g: &GBrep, e: usize, r: f64, round: bool) -> f64 {
    let ed = &g.edges[e];
    let c = ed.curve.as_ref().unwrap();
    let fs: Vec<usize> = (0..g.faces.len()).filter(|&f| g.faces[f].wires.iter().flatten().any(|u| u.0 == e)).collect();
    let n = 400;
    (0..n).map(|k| {
        let t = ed.t0 + (ed.t1 - ed.t0) * (k as f64 + 0.5) / n as f64;
        let (p, d) = c.d1(t);
        let m = [0, 1].map(|i| { let f = &g.faces[fs[i]]; let uv = f.surf.invert(p, None); let n = unit(f.surf.normal(uv[0], uv[1])); if f.rev { mul(n, -1.) } else { n } });
        let turn = dot(m[0], m[1]).clamp(-1., 1.).acos();
        let a = if round { r * r * ((0.5 * turn).tan() - 0.5 * turn) } else { 0.5 * r * r * turn.sin() };
        a * len(d) * (ed.t1 - ed.t0) / n as f64
    }).sum()
}
