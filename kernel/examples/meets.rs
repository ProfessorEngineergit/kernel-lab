//! Bodies that meet, rounded and bevelled along where they meet: refusals, volumes and times.
use bzk::{gbool::{BoolOp, boolean}, gbrep::GBrep, gcreate::{Profile, Seg2, extrude}, gprim::*, geom::*, gfillet::blend, gmass::props};
fn vol(g: &GBrep) -> f64 { props(g).unwrap().volume }
fn main() {
    let only: Option<String> = std::env::args().nth(1);
    let ex = [1., 0., 0.]; let ey = [0., 1., 0.]; let ez = [0., 0., 1.];
    let bx = |c: P3, l: [f64; 3]| box_brep([c[0] - 0.5 * l[0], c[1] - 0.5 * l[1], c[2] - 0.5 * l[2]], ex, ey, ez, l);
    let cyl = |c: P3, d: P3, r: f64, h: f64| { let d = unit(d); let x = if d[0].abs() < 0.9 { unit(cross(d, ex)) } else { unit(cross(d, ey)) }; cylinder_brep(c, d, x, r, h) };
    let poly = |o: P3, n: P3, x: P3, p: &[P2], h: f64| extrude(&Profile { o, n, x, loops: vec![(0..p.len()).map(|k| Seg2::Line { a: p[k], b: p[(k + 1) % p.len()] }).collect()] }, h).unwrap();
    // One body, another, how they are joined.
    let mut v: Vec<(String, GBrep, GBrep, BoolOp)> = Vec::new();
    for tilt in [0.0f64, 0.2, 0.6] {
        let d = [tilt.sin(), 0., tilt.cos()];
        let e = [0., tilt.sin(), tilt.cos()];
        let block = bx([0., 0., 0.], [60., 40., 20.]);
        let tube = cyl([-50., 0., 0.], ex, 12., 100.);
        for (op, n) in [(BoolOp::Fuse, "boss"), (BoolOp::Cut, "hole")] {
            v.push((format!("round {n} on block/{tilt}"), block.clone(), cyl([0.; 3], d, 6., 30.), op));
            for off in [0., 3., 7.] {
                v.push((format!("round {n} on tube/{tilt}/{off}"), tube.clone(), cyl([0., off, 0.], d, 4., 30.), op));
            }
            v.push((format!("round {n} on tube across/{tilt}"), tube.clone(), cyl([0.; 3], e, 4., 30.), op));
            v.push((format!("square {n} on tube/{tilt}"), tube.clone(), poly([0.; 3], d, [tilt.cos(), 0., -tilt.sin()], &[[-5., -4.], [5., -4.], [5., 4.], [-5., 4.]], 30.), op));
            v.push((format!("square {n} on ball/{tilt}"), sphere_brep([0.; 3], ez, ex, 15.), poly([0.; 3], d, [tilt.cos(), 0., -tilt.sin()], &[[-5., -4.], [5., -4.], [5., 4.], [-5., 4.]], 30.), op));
            v.push((format!("round {n} on ball/{tilt}"), sphere_brep([0.; 3], ez, ex, 15.), cyl([2., 1., 0.], d, 5., 30.), op));
            v.push((format!("hexagon {n} on block/{tilt}"), block.clone(), poly([0.; 3], d, [tilt.cos(), 0., -tilt.sin()], &(0..6).map(|k| { let a = k as f64 * std::f64::consts::PI / 3.; [8. * a.cos(), 8. * a.sin()] }).collect::<Vec<_>>(), 30.), op));
            v.push((format!("step {n} at the edge/{tilt}"), block.clone(), poly([20., 0., 0.], d, [tilt.cos(), 0., -tilt.sin()], &[[-8., -10.], [30., -10.], [30., 10.], [-8., 10.]], 25.), op));
        }
        // A wall on a plate with a rib between, and a gusset.
        let l = boolean(&bx([0., 0., 0.], [60., 40., 6.]), &poly([0., 0., 0.], e, ex, &[[-30., 10.], [30., 10.], [30., 16.], [-30., 16.]], 30.), BoolOp::Fuse);
        if let Ok(l) = l {
            v.push((format!("gusset/{tilt}"), l.clone(), poly([-2.5, 0., 0.], ex, ey, &[[-15., 2.], [14., 2.], [14. + 22. * tilt.tan(), 22.]], 5.), BoolOp::Fuse));
            v.push((format!("hole through the wall/{tilt}"), l, cyl([10., -30., 15.], ey, 4., 80.), BoolOp::Cut));
        }
        let pipe = boolean(&cyl([0., 0., -20.], ez, 12., 40.), &cyl([0., 0., -20.], ez, 9., 40.), BoolOp::Cut).unwrap();
        v.push((format!("slot in a pipe/{tilt}"), pipe.clone(), poly([0.; 3], [tilt.cos(), tilt.sin(), 0.], ez, &[[-6., -3.], [6., -3.], [6., 3.], [-6., 3.]], 30.), BoolOp::Cut));
        v.push((format!("hole in a pipe/{tilt}"), pipe.clone(), cyl([0., 0., 0.], [tilt.cos(), 0., tilt.sin()], 3., 30.), BoolOp::Cut));
        v.push((format!("pipe on a plate/{tilt}"), bx([0., 0., -22.], [80., 60., 20.]), { let p = bzk::gprim::merge_all([&boolean(&cyl([0., 0., -22.], d, 12., 60.), &cyl(madd([0., 0., -22.], d, -20.), d, 9., 120.), BoolOp::Cut).unwrap()]); p }, BoolOp::Fuse));
    }
    let (mut n, mut no, mut bad, mut worst) = (0, 0, 0, 0.0f64);
    for (name, a, b, op) in &v {
        if only.as_ref().is_some_and(|o| !format!("{name}/").contains(o.split('|').next().unwrap())) { continue }
        let (mut a, mut b) = (a.clone(), b.clone());
        for f in &mut a.faces { f.tag = 1 }
        for f in &mut b.faces { f.tag = 2 }
        let g = match boolean(&a, &b, *op) { Ok(g) => g, Err(e) => { println!("BODY {name}: {e}"); continue } };
        let joint: Vec<usize> = (0..g.edges.len()).filter(|&e| {
            let fs: Vec<u32> = g.faces.iter().filter(|f| f.wires.iter().flatten().any(|u| u.0 == e)).map(|f| f.tag).collect();
            fs.len() == 2 && fs[0] != fs[1]
        }).collect();
        if joint.is_empty() { println!("NONE {name}"); continue }
        let v0 = vol(&g);
        let (lo, hi) = bbox(&g); let _ = (lo, hi);
        if let Ok(x) = std::env::var("SET") {
            let es: Vec<usize> = x.split(' ').map(|x| joint[x.parse::<usize>().unwrap()]).collect();
            for r in [0.03, 0.1, 0.3, 1.] { for round in [true, false] {
                let want = |e: usize| section(&g, e, r, round);
                println!("{r} {round} {es:?} {:?} for {:?}, all {:?}", blend(&g, &es, r, round).map(|h| v0 - vol(&h)), es.iter().map(|&e| want(e)).sum::<f64>(), joint.iter().map(|&e| (e, (want(e) * 1e5).round() / 1e5)).collect::<Vec<_>>());
            } }
            continue;
        }
        for r in [0.3, 1., 2.] { for round in [true, false] { for pick in ["all", "one"] {
            let id = format!("{name}/|{r}/{}/{pick}", if round { "round" } else { "bevel" });
            if only.as_ref().is_some_and(|o| !id.contains(o.as_str())) { continue }
            let es = if pick == "all" { joint.clone() } else { vec![joint[joint.len() / 2]] };
            let t = std::time::Instant::now();
            let h = blend(&g, &es, r, round);
            let ms = t.elapsed().as_secs_f64() * 1e3;
            n += 1; worst = worst.max(ms);
            match h {
                Err(e) => { no += 1; println!("NO {id} {ms:.0} ms: {e}") }
                Ok(h) => {
                    let by = v0 - vol(&h);
                    let on = if pick == "one" { bzk_run(&g, &joint, es[0]) } else { es.clone() };
                    let want: f64 = on.iter().map(|&e| section(&g, e, r, round)).sum();
                    let size: f64 = on.iter().map(|&e| section(&g, e, r, round).abs()).sum();
                    let off = (by - want).abs() / size;
                    let t = bzk::tess::tessellate_display(&h, 0.05, 0.3);
                    if std::env::var("WIRES").is_ok() { wires(&h) }
                    if off > if r > 1. { 0.8 } else { 0.05 + 0.25 * r } || t.is_err() || h.solids.len() != 1 { bad += 1; println!("BAD {id}: {by:.5} for {want:.5}, mesh {:?}, {} solids", t.err(), h.solids.len()) }
                    if ms > 400. { println!("SLOW {id} {ms:.0} ms") }
                }
            }
        } } }
    }
    println!("{n} blends, {no} refused, {bad} bad, longest {worst:.0} ms");
}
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
        let way = g.faces[fs[0]].wires.iter().flatten().find(|u| u.0 == e).unwrap().1;
        let sign = if dot(cross(m[0], m[1]), d) * if way != g.faces[fs[0]].rev { 1. } else { -1. } > 0. { 1. } else { -1. };
        let a = if round { r * r * ((0.5 * turn).tan() - 0.5 * turn) } else { 0.5 * r * r * turn.sin() };
        sign * a * len(d) * (ed.t1 - ed.t0) / n as f64
    }).sum()
}

fn wires(h: &GBrep) {
    for (f, fc) in h.faces.iter().enumerate() {
        println!("face {f} tag {} {:?} rev {}", fc.tag, match &fc.surf { Surface::Plane(_) => "plane", Surface::Cyl(..) => "cyl", Surface::Sphere(..) => "ball", Surface::Nurbs(_) => "spline", _ => "other" }, fc.rev);
        for w in &fc.wires { println!("  wire"); for &(e, fw) in w {
            let ed = &h.edges[e];
            let pc = ed.pcs.iter().find(|x| x.0 == f).map(|x| if fw { &x.1 } else { x.2.as_ref().unwrap_or(&x.1) });
            let (a, b) = if fw { (ed.t0, ed.t1) } else { (ed.t1, ed.t0) };
            if std::env::var("ENDS").is_ok() { println!("      {:?} {:?}", h.verts[ed.v0].p, h.verts[ed.v1].p) } println!("    {e} {fw} v{}-v{} {:?} -> {:?}", if fw { ed.v0 } else { ed.v1 }, if fw { ed.v1 } else { ed.v0 }, pc.map(|p| p.at(a).map(|x| (x * 1e5).round() / 1e5)), pc.map(|p| p.at(b).map(|x| (x * 1e5).round() / 1e5)));
        } }
    }
}
