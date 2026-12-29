//! Everyday bodies hollowed, their faces pushed and drafted: volumes against tight meshes, and times.
use bzk::{gbool::{BoolOp, boolean}, gbrep::GBrep, gcreate::{Profile, Seg2, extrude}, geom::*, gfillet::blend, gmass::props, gedit::{Edit, edit, pull}, gshell::shell};
use std::f64::consts::PI;
fn vol(g: &GBrep) -> f64 { props(g).unwrap().volume }
type Tri = ([P3; 3], usize);
fn tris(g: &GBrep, d: f64, a: f64) -> Result<Vec<Tri>, String> {
    let (m, left) = bzk::tess::tessellate_drawable(g, d, a)?;
    if !left.is_empty() { return Err("faces left out".into()) }
    Ok(m.idx.chunks(3).zip(&m.tri_face).map(|(t, f)| ([t[0], t[1], t[2]].map(|k| m.pos[k as usize]), *f as usize)).collect())
}
fn away(p: P3, t: &[P3; 3]) -> f64 {
    let (ab, ac, ap) = (sub(t[1], t[0]), sub(t[2], t[0]), sub(p, t[0]));
    let n = cross(ab, ac); let nn = dot(n, n);
    if nn > 1e-24 {
        let v = dot(cross(ap, ac), n) / nn; let w = dot(cross(ab, ap), n) / nn;
        if v >= 0. && w >= 0. && v + w <= 1. { return dot(ap, n).abs() / nn.sqrt() }
    }
    (0..3).map(|k| { let (a, b) = (t[k], t[(k + 1) % 3]); let d = sub(b, a); let s = (dot(sub(p, a), d) / dot(d, d).max(1e-30)).clamp(0., 1.); dist(p, madd(a, d, s)) }).fold(1e300, f64::min)
}
fn inside(p: P3, ts: &[Tri]) -> bool {
    let d = [0.5377, 0.2811, 0.7949];
    ts.iter().filter(|(t, _)| { let (e1, e2) = (sub(t[1], t[0]), sub(t[2], t[0])); let h = cross(d, e2); let a = dot(e1, h); if a.abs() < 1e-14 { return false } let s = sub(p, t[0]); let u = dot(s, h) / a; if !(0. ..=1.).contains(&u) { return false } let q = cross(s, e1); let v = dot(d, q) / a; v >= 0. && u + v <= 1. && dot(e2, q) / a > 0. }).count() % 2 == 1
}
fn main() {
    let only: Option<String> = std::env::args().nth(1);
    let ops = std::env::var("OPS").unwrap_or("shell push draft".into());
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

    let mut rng = 88172645463325252u64;
    let mut rnd = || { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; (rng >> 11) as f64 / (1u64 << 53) as f64 };
    let mut sums: std::collections::BTreeMap<&str, (usize, usize, usize, f64)> = Default::default();
    for (name, l) in &outlines {
        let prism = |z: f64, h: f64| extrude(&Profile { o: [0., 0., z], n: [0., 0., 1.], x: [1., 0., 0.], loops: vec![l.clone()] }, h).unwrap();
        for lean in [0.0f64, 0.05, 0.3] {
            let (s, c) = lean.sin_cos();
            let p = [[-100., -100.], [100., -100.], [100., 100.], [-100., 100.]];
            let slab = extrude(&Profile { o: [0., 0., 20.], n: [-s, 0., c], x: [c, 0., s], loops: vec![(0..4).map(|k| Seg2::Line { a: p[k], b: p[(k + 1) % 4] }).collect()] }, -60.).unwrap();
            let g0 = boolean(&prism(0., 60.), &slab, BoolOp::Common).unwrap();
            for dress in ["plain", "round", "bevel", "uprights", "all"] {
                let up = [-s, 0., c];
                let on = |p: P3, top: bool| if top { (dot(up, p) - up[2] * 20.).abs() < 1e-6 } else { p[2].abs() < 1e-6 };
                let rim = |g: &GBrep, top: bool| (0..g.edges.len()).filter(|&e| { let ed = &g.edges[e]; ed.curve.as_ref().is_some_and(|c| (0..=4).all(|k| on(c.at(ed.t0 + (ed.t1 - ed.t0) * k as f64 / 4.), top))) }).collect::<Vec<_>>();
                let sharp = |g: &GBrep| (0..g.edges.len()).filter(|&e| { let ed = &g.edges[e]; let Some(Curve::Line { p, d }) = &ed.curve else { return false }; if d[2].abs() < 0.99 * len(*d) { return false } let m = madd(*p, *d, 0.5 * (ed.t0 + ed.t1)); let n: Vec<P3> = g.faces.iter().filter(|f| f.wires.iter().flatten().any(|u| u.0 == e)).map(|f| { let uv = f.surf.invert(m, None); unit(f.surf.normal(uv[0], uv[1])) }).collect(); n.len() == 2 && len(cross(n[0], n[1])) > 0.05 }).collect::<Vec<_>>();
                let g = match dress {
                    "plain" => Ok(g0.clone()),
                    "round" => blend(&g0, &rim(&g0, true), 1.5, true),
                    "bevel" => blend(&g0, &rim(&g0, false), 1.5, false),
                    "uprights" => { let e = sharp(&g0); if e.is_empty() { continue } blend(&g0, &e, 2.5, true) }
                    _ => { let e = sharp(&g0); (if e.is_empty() { Ok(g0.clone()) } else { blend(&g0, &e, 2.5, true) }).and_then(|g| blend(&g, &rim(&g, true), 1., true)).and_then(|g| blend(&g, &rim(&g, false), 1., true)) }
                };
                let g = match g { Ok(g) => g, Err(e) => { println!("BODY {name}/{lean}/{dress}: {e}"); continue } };
                let v = vol(&g);
                let flat = |f: usize| matches!(g.faces[f].surf, Surface::Plane(_));
                let top = (0..g.faces.len()).find(|&f| if let Surface::Plane(a) = &g.faces[f].surf { on(a.o, true) && dot(a.z, up).abs() > 0.999 } else { false });
                let bottom = (0..g.faces.len()).find(|&f| if let Surface::Plane(a) = &g.faces[f].surf { on(a.o, false) && a.z[2].abs() > 0.999 } else { false });
                let side = (0..g.faces.len()).filter(|&f| Some(f) != top && Some(f) != bottom && flat(f)).max_by(|&a, &b| bzk::gmass::face_props(&g, a).unwrap().area.total_cmp(&bzk::gmass::face_props(&g, b).unwrap().area));
                let picks = [("top", top), ("bottom", bottom), ("side", side)];
                let mut fine: Option<Vec<Tri>> = None;
                for op in ["shell", "push", "draft"] { if !ops.contains(op) { continue }
                for (what, f) in picks { let Some(f) = f else { continue };
                for by in match op { "shell" => vec![0.8, 2.], "push" => vec![0.4, -0.4, 3., -3.], _ => vec![0.02, 0.1, -0.1] } {
                    let id = format!("{op}/{name}/{lean}/{dress}/{what}/{by}");
                    if only.as_ref().is_some_and(|o| !id.contains(o.as_str())) { continue }
                    let t = std::time::Instant::now();
                    let h = match op {
                        "shell" => shell(&g, &[f], by),
                        "push" => pull(&g, &[f], by),
                        _ => { let Surface::Plane(a) = &g.faces[f].surf else { continue }; let z = if what == "side" { [0., 0., 1.] } else { a.x }; edit(&g, &[f], Edit::Draft(z, 0., by)) }
                    };
                    let ms = t.elapsed().as_secs_f64() * 1e3;
                    let sum = sums.entry(op).or_default();
                    sum.0 += 1; sum.3 = sum.3.max(ms);
                    if ms > 500. { println!("SLOW {id} {ms:.0} ms") }
                    let h = match h { Ok(h) => h, Err(e) => { sum.1 += 1; println!("NO {id} {ms:.0} ms: {e}"); continue } };
                    let mut why = String::new();
                    match tris(&h, 0.05, 0.3) {
                        Err(e) => why = e,
                        Ok(ts) => {
                            let m = ts.iter().map(|(t, _)| dot(t[0], cross(t[1], t[2])) / 6.).sum::<f64>();
                            if (m - vol(&h)).abs() > 0.02 * v { why = format!("mesh holds {m} of {}", vol(&h)) }
                            match op {
                                "shell" => {
                                    let fine = fine.get_or_insert_with(|| tris(&g, 0.02, 0.15).unwrap());
                                    let (lo, hi) = fine.iter().flat_map(|t| t.0).fold(([1e9f64; 3], [-1e9f64; 3]), |(a, b), p| ([0, 1, 2].map(|k| a[k].min(p[k])), [0, 1, 2].map(|k| b[k].max(p[k]))));
                                    let bx = (0..3).map(|k| hi[k] - lo[k]).product::<f64>();
                                    let n = 1500;
                                    let (mut wrong, mut at) = (0, [0.; 3]);
                                    for _ in 0..n {
                                        let p = [0, 1, 2].map(|k| lo[k] + rnd() * (hi[k] - lo[k]));
                                        if !inside(p, fine) { continue }
                                        if let Surface::Plane(a) = &g.faces[f].surf { if dot(sub(p, a.o), a.z).abs() < by + 1.7 { continue } }
                                        let d = fine.iter().filter(|t| t.1 != f).map(|t| away(p, &t.0)).fold(1e300, f64::min);
                                        if (d - by).abs() < 0.12 || fine.iter().map(|t| away(p, &t.0)).fold(1e300, f64::min) < 0.12 { continue }
                                        if inside(p, &ts) != (d < by) { wrong += 1; at = p }
                                    }
                                    let _ = bx;
                                    if wrong > 2 { why = format!("{wrong} of {n} places wrong, as {at:?}") }
                                }
                                "push" => { let area = bzk::gmass::face_props(&g, f).unwrap().area; let d = vol(&h) - v; if d * by <= 0. || d.abs() > 9. * area * by.abs() + 1. || d.abs() < 0.5 * area * by.abs() { why = format!("by {d} for {}", area * by) } }
                                _ => { let d = vol(&h) - v; if d.abs() > 0.5 * v { why = format!("by {d} of {v}") } }
                            }
                        }
                    }
                    if h.solids.len() != 1 { why = format!("{} solids", h.solids.len()) }
                    if !why.is_empty() { sum.2 += 1; println!("BAD {id}: {why}") }
                } } }
            }
        }
    }
    for (k, (n, no, bad, ms)) in sums { println!("{k}: {n}, {no} refused, {bad} bad, longest {ms:.0} ms"); }
}
