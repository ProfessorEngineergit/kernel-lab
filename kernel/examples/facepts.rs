//! A point in every face of the files named: file, face, point, area, mean width.
use bzk::{gbrep::GBrep, geom::*, gmass::face_props, stepin::import};
fn kind(s: &Surface) -> &'static str {
    match s { Surface::Plane(_) => "plane", Surface::Cyl(..) => "cylinder", Surface::Cone(..) => "cone", Surface::Sphere(..) => "sphere", Surface::Torus(..) => "torus", _ => "free" }
}
/// The kinds of the faces it goes over into without an edge.
fn beside(g: &GBrep, f: usize) -> String {
    let mut r = Vec::new();
    for &(e, _) in g.faces[f].wires.iter().flatten() {
        let ed = &g.edges[e];
        let Some(c) = &ed.curve else { continue };
        let p = c.at(0.5 * (ed.t0 + ed.t1));
        let n = |f: usize| { let s = &g.faces[f].surf; let q = s.invert(p, None); let n = s.normal(q[0], q[1]); if g.faces[f].rev { mul(n, -1.0) } else { n } };
        for (h, x) in g.faces.iter().enumerate() {
            if h != f && x.wires.iter().flatten().any(|u| u.0 == e) && dot(n(h), n(f)) > 1.0 - 1e-6 { r.push(kind(&x.surf)); }
        }
    }
    r.sort(); r.dedup();
    r.join("+")
}
fn main() {
    for file in std::env::args().skip(1) {
        let Ok(text) = std::fs::read(&file) else { continue };
        let r = std::panic::catch_unwind(|| -> Option<Vec<String>> {
            let g = import(&text).ok()?;
            let (m, _) = bzk::tess::tessellate_drawable(&g, 0.1, 0.3).ok()?;
            let mut best = vec![(0.0f64, [0.0f64; 3]); g.faces.len()];
            for (t, f) in m.idx.chunks(3).zip(&m.tri_face) {
                let p = [t[0], t[1], t[2]].map(|k| m.pos[k as usize]);
                let (a, b): ([f64; 3], [f64; 3]) = (std::array::from_fn(|k| p[1][k] - p[0][k]), std::array::from_fn(|k| p[2][k] - p[0][k]));
                let c = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
                let s = c.iter().map(|x| x * x).sum::<f64>();
                let q = &mut best[*f as usize];
                if s > q.0 { *q = (s, std::array::from_fn(|k| (p[0][k] + p[1][k] + p[2][k]) / 3.0)); }
            }
            Some(best.iter().enumerate().filter(|x| x.1.0 > 0.0).map(|(f, (_, p))| format!("{file}\t{f}\t{} {} {}\t{}\t{} by [{}]", p[0], p[1], p[2], face_props(&g, f).map_or(0.0, |x| x.area), kind(&g.faces[f].surf), beside(&g, f))).collect())
        });
        if let Ok(Some(v)) = r { println!("{}", v.join("\n")); }
    }
}
