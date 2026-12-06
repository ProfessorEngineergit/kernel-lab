//! Bench runner for bzk: reads a program in the same flat text form as the native OCCT runner
//! (bench/src/drivers/occt-native.ts), runs it, times the timed step, writes OCCT BREP text.
//! Prints "ok <median ms> <reps>", "error <msg>" or "unsupported <msg>".

use bzk::brep::{assemble, Brep};
use bzk::cbrep::{self, CBrep, CEdge, CFace, Curve, Surf};
use bzk::geom2::{self, Rule, Seg};
use bzk::poly::{add, boolean, cross, dot, extrude, mul, sub, unit, Op, Solid, P3};
use bzk::lathe::Lathe;
use bzk::prism::Prism;
type Region = bzk::geom2::Region;
use std::io::Read;
use std::time::Instant;

struct Tok<'a> {
    it: std::str::SplitWhitespace<'a>,
}
impl<'a> Tok<'a> {
    fn word(&mut self) -> Result<&'a str, String> { self.it.next().ok_or_else(|| "parse".to_string()) }
    fn num(&mut self) -> Result<f64, String> { self.word()?.parse::<f64>().map_err(|e| e.to_string()) }
    fn int(&mut self) -> Result<usize, String> { Ok(self.num()? as usize) }
    fn p3(&mut self) -> Result<P3, String> { Ok([self.num()?, self.num()?, self.num()?]) }
}

enum Fail {
    Unsupported(String),
    Error(String),
}
impl From<String> for Fail {
    fn from(s: String) -> Fail { Fail::Error(s) }
}

/// A sketch profile: its frame (origin, x, normal) and its region (lines, arcs, circles).
fn profile(t: &mut Tok) -> Result<(P3, P3, P3, Region), Fail> {
    let (o, xd, n, loops) = profile_raw(t)?;
    let r = geom2::boolean(&vec![loops], &vec![], Rule::Subject)?;
    Ok((o, xd, n, r))
}

/// A profile's frame and its loops as given (paths may be open).
fn profile_raw(t: &mut Tok) -> Result<(P3, P3, P3, Vec<Vec<Seg>>), Fail> {
    if t.word()? != "P" {
        return Err(Fail::Error("profile".into()));
    }
    let o = t.p3()?;
    let n = unit(t.p3()?);
    let xd = t.p3()?;
    let nl = t.int()?;
    let mut loops: Vec<Vec<Seg>> = Vec::new();
    let mut unsupported = None;
    for _ in 0..nl {
        let ns = t.int()?;
        let mut l = Vec::new();
        for _ in 0..ns {
            match t.word()? {
                "l" => {
                    let (a, b) = ([t.num()?, t.num()?], [t.num()?, t.num()?]);
                    if a != b {
                        l.push(Seg::Line { a, b });
                    }
                }
                "a" => {
                    let (a, m, b) = ([t.num()?, t.num()?], [t.num()?, t.num()?], [t.num()?, t.num()?]);
                    // Circumcentre of a, m, b.
                    let (bx, by) = (m[0] - a[0], m[1] - a[1]);
                    let (cx, cy) = (b[0] - a[0], b[1] - a[1]);
                    let d = 2.0 * (bx * cy - by * cx);
                    if d == 0.0 {
                        l.push(Seg::Line { a, b });
                        continue;
                    }
                    let ux = (cy * (bx * bx + by * by) - by * (cx * cx + cy * cy)) / d;
                    let uy = (bx * (cx * cx + cy * cy) - cx * (bx * bx + by * by)) / d;
                    let c = [a[0] + ux, a[1] + uy];
                    let r = (ux * ux + uy * uy).sqrt();
                    let ccw = (m[0] - a[0]) * (b[1] - m[1]) - (m[1] - a[1]) * (b[0] - m[0]) > 0.0;
                    l.push(Seg::Arc { c, r, a, b, ccw });
                }
                "c" => {
                    let (c, r) = ([t.num()?, t.num()?], t.num()?);
                    let a = [c[0] + r, c[1]];
                    l.push(Seg::Arc { c, r, a, b: a, ccw: true });
                }
                k => {
                    unsupported = Some(format!("segment {k}"));
                    let skip = match k { "e" => 8, "s" => { let n = t.int()?; 2 * n } _ => 0 };
                    for _ in 0..skip { t.num()?; }
                }
            }
        }
        loops.push(l);
    }
    if let Some(u) = unsupported {
        return Err(Fail::Unsupported(u));
    }
    Ok((o, xd, n, loops))
}

#[derive(Clone)]
enum Shape {
    Poly(Solid),
    Prism(Prism),
    Lathe(Lathe),
    Parts(Vec<Shape>),
}

enum Out {
    P(Brep),
    C(CBrep),
}
impl Out {
    fn to_occt(&self) -> String {
        match self {
            Out::P(b) => b.to_occt(),
            Out::C(b) => b.to_occt(),
        }
    }
}

fn cfaces(s: &Shape, out: &mut Vec<CFace>) -> Result<(), String> {
    match s {
        Shape::Prism(p) => out.extend(p.faces()?),
        Shape::Lathe(l) => out.extend(l.faces()?),
        Shape::Poly(p) => {
            for f in &p.faces {
                let loops = f.loops.iter().map(|l| (0..l.len()).map(|i| CEdge { a: l[i], b: l[(i + 1) % l.len()], curve: Curve::Line, uv: None }).collect()).collect();
                out.push(CFace { surf: Surf::Plane { n: f.n, d: f.d }, loops });
            }
        }
        Shape::Parts(v) => {
            for x in v {
                cfaces(x, out)?;
            }
        }
    }
    Ok(())
}

fn output(s: &Shape) -> Result<Out, String> {
    match s {
        Shape::Poly(p) => Ok(Out::P(assemble(&p.faces)?)),
        _ => {
            let mut f = Vec::new();
            cfaces(s, &mut f)?;
            Ok(Out::C(cbrep::assemble(&f)?))
        }
    }
}

fn finish(faces: Vec<bzk::Face>) -> Result<Solid, Fail> {
    let b = assemble(&faces).map_err(Fail::Error)?;
    let faces = b.solids().into_iter().flat_map(|s| s.faces).collect();
    Ok(Solid { faces })
}

fn as_poly(s: &Shape) -> Result<Option<Solid>, Fail> {
    match s {
        Shape::Poly(p) => Ok(Some(p.clone())),
        Shape::Prism(p) if !p.has_arcs() => Ok(Some(p.to_poly()?)),
        _ => Ok(None),
    }
}

fn boolean_shapes(a: &Shape, b: &Shape, op: Op) -> Result<Shape, Fail> {
    let rule = match op { Op::Fuse => Rule::Union, Op::Cut => Rule::Difference, Op::Common => Rule::Intersect };
    if let (Shape::Poly(x), Shape::Poly(y)) = (a, b) {
        return Ok(Shape::Poly(finish(boolean(x, y, op))?));
    }
    // Prisms on a shared axis (planar solids converted when they fit).
    let pair = match (a, b) {
        (Shape::Prism(p), Shape::Prism(q)) => Some((p.clone(), q.clone())),
        (Shape::Prism(p), Shape::Poly(s)) => Prism::from_poly(s, p)?.map(|q| (p.clone(), q)),
        (Shape::Poly(s), Shape::Prism(q)) => Prism::from_poly(s, q)?.map(|p| (p, q.clone())),
        _ => None,
    };
    if let Some((p, q)) = pair {
        if let Some(r) = p.boolean(&q, rule)? {
            return Ok(Shape::Prism(r));
        }
    }
    // Solids of revolution on one axis line.
    let lathe_of = |x: &Shape, frame: Option<&Lathe>, rmax: f64, first: bool| -> Result<Option<Lathe>, Fail> {
        Ok(match x {
            Shape::Lathe(l) => Some(l.clone()),
            Shape::Prism(p) => Lathe::from_prism(p)?,
            // A planar solid acts as discs within the other's radius when only its caps matter.
            Shape::Poly(s) => match frame {
                Some(f) if op == Op::Common || (op == Op::Cut && !first) => Lathe::from_poly_within(s, f, rmax)?,
                _ => None,
            },
            _ => None,
        })
    };
    if matches!(a, Shape::Lathe(_)) || matches!(b, Shape::Lathe(_)) {
        let la = lathe_of(a, None, 0.0, true)?;
        let lb = lathe_of(b, None, 0.0, false)?;
        let (la, lb) = match (la, lb) {
            (Some(x), None) => {
                let lb = lathe_of(b, Some(&x), x.max_r(), false)?;
                (Some(x), lb)
            }
            (None, Some(y)) => (lathe_of(a, Some(&y), y.max_r(), true)?, Some(y)),
            p => p,
        };
        if let (Some(x), Some(y)) = (la, lb) {
            if let Some(r) = x.boolean(&y, rule)? {
                return Ok(Shape::Lathe(r));
            }
        }
        // Turned solids with only cylinders and planes, as prisms.
        let pa = match a { Shape::Lathe(l) => l.to_prism().map(Shape::Prism), _ => Some(a.clone()) };
        let pb = match b { Shape::Lathe(l) => l.to_prism().map(Shape::Prism), _ => Some(b.clone()) };
        if let (Some(x), Some(y)) = (pa, pb) {
            if !matches!(x, Shape::Lathe(_)) && !matches!(y, Shape::Lathe(_)) {
                return boolean_shapes(&x, &y, op);
            }
        }
    }
    match (as_poly(a)?, as_poly(b)?) {
        (Some(x), Some(y)) => Ok(Shape::Poly(finish(boolean(&x, &y, op))?)),
        _ => Err(Fail::Unsupported("boolean of curved solids on different axes".into())),
    }
}

fn transform(s: &Shape, f: &dyn Fn(&Solid) -> Solid, g: &dyn Fn(&Prism) -> Option<Prism>, h: &dyn Fn(&Lathe) -> Option<Lathe>) -> Result<Shape, Fail> {
    Ok(match s {
        Shape::Poly(p) => Shape::Poly(f(p)),
        Shape::Prism(p) => Shape::Prism(g(p).ok_or_else(|| Fail::Unsupported("transform".into()))?),
        Shape::Lathe(l) => Shape::Lathe(h(l).ok_or_else(|| Fail::Unsupported("transform".into()))?),
        Shape::Parts(v) => Shape::Parts(v.iter().map(|x| transform(x, f, g, h)).collect::<Result<_, _>>()?),
    })
}

fn rot(p: P3, o: P3, a: P3, t: f64) -> P3 {
    let x = sub(p, o);
    let (c, s) = (t.cos(), t.sin());
    let k = cross(a, x);
    add(o, add(add(mul(x, c), mul(k, s)), mul(a, dot(a, x) * (1.0 - c))))
}

fn split_poly(a: &Solid, o: P3, n: P3) -> Result<Solid, Fail> {
    let (lo, hi) = a.bbox();
    let big = 4.0 * dot(sub(hi, lo), sub(hi, lo)).sqrt() + 10.0;
    let helper = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u = unit(cross(helper, n));
    let v = cross(n, u);
    let sq = vec![
        add(o, add(mul(u, -big), mul(v, -big))),
        add(o, add(mul(u, big), mul(v, -big))),
        add(o, add(mul(u, big), mul(v, big))),
        add(o, add(mul(u, -big), mul(v, big))),
    ];
    let up = extrude(&[sq.clone()], mul(n, big));
    let down = extrude(&[sq], mul(n, -big));
    let mut faces = finish(boolean(a, &up, Op::Common))?.faces;
    faces.extend(finish(boolean(a, &down, Op::Common))?.faces);
    Ok(Solid { faces })
}

fn run_step(line: &str, shapes: &[Shape]) -> Result<Shape, Fail> {
    let mut t = Tok { it: line.split_whitespace() };
    let op = t.word()?;
    let s = |i: usize| -> Result<&Shape, Fail> { shapes.get(i).ok_or_else(|| Fail::Error("ref".into())) };
    match op {
        "box" => Ok(Shape::Poly(Solid::boxed(t.p3()?, t.p3()?))),
        "cylinder" => {
            let (base, axis, r, h) = (t.p3()?, unit(t.p3()?), t.num()?, t.num()?);
            let helper = if axis[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
            let x = unit(cross(helper, axis));
            let a = [r, 0.0];
            let region = vec![vec![vec![Seg::Arc { c: [0.0, 0.0], r, a, b: a, ccw: true }]]];
            Ok(Shape::Prism(Prism::new(base, x, axis, region, 0.0, h)))
        }
        "extrude" => {
            let (o, xd, n, region) = profile(&mut t)?;
            let d = t.num()?;
            if t.num()? != 0.0 {
                return Err(Fail::Unsupported("taper".into()));
            }
            Ok(Shape::Prism(Prism::new(o, xd, n, region, 0.0, d)))
        }
        "fuse" | "cut" | "intersect" => {
            let (a, b) = (t.int()?, t.int()?);
            let o = match op { "fuse" => Op::Fuse, "cut" => Op::Cut, _ => Op::Common };
            boolean_shapes(s(a)?, s(b)?, o)
        }
        "cutMany" => {
            let target = s(t.int()?)?;
            let n = t.int()?;
            let tools: Vec<&Shape> = (0..n).map(|_| s(t.int()?)).collect::<Result<_, _>>()?;
            // All tools at once when they are prisms on the target's axis.
            let frame = match (target, tools.iter().find(|x| matches!(x, Shape::Prism(_)))) {
                (Shape::Prism(p), _) => Some(p.clone()),
                (Shape::Poly(_), Some(Shape::Prism(q))) => Some(q.clone()),
                _ => None,
            };
            if let Some(fr) = frame {
                let to_prism = |x: &Shape| -> Result<Option<Prism>, Fail> {
                    Ok(match x {
                        Shape::Prism(p) => Some(p.clone()),
                        Shape::Poly(s) => Prism::from_poly(s, &fr)?,
                        _ => None,
                    })
                };
                if let Some(tp) = to_prism(target)? {
                    let mut ps = Vec::new();
                    for x in &tools {
                        match to_prism(x)? {
                            Some(p) => ps.push(p),
                            None => break,
                        }
                    }
                    if ps.len() == tools.len() {
                        if let Some(r) = tp.boolean_many(&ps, Rule::Difference)? {
                            return Ok(Shape::Prism(r));
                        }
                    }
                }
            }
            let mut cur = target.clone();
            for tool in tools {
                cur = boolean_shapes(&cur, tool, Op::Cut)?;
            }
            Ok(cur)
        }
        "translate" => {
            let a = s(t.int()?)?;
            let v = t.p3()?;
            transform(a, &|p| p.map(|q| add(q, v), false), &|p| Some(p.moved(|q| add(q, v), |d| d)), &|l| Some(l.moved(|q| add(q, v), |d| d)))
        }
        "rotate" => {
            let a = s(t.int()?)?;
            let (o, ax, ang) = (t.p3()?, unit(t.p3()?), t.num()?);
            transform(
                a,
                &|p| p.map(|q| rot(q, o, ax, ang), false),
                &|p| Some(p.moved(|q| rot(q, o, ax, ang), |d| rot(d, [0.0; 3], ax, ang))),
                &|l| Some(l.moved(|q| rot(q, o, ax, ang), |d| rot(d, [0.0; 3], ax, ang))),
            )
        }
        "mirror" => {
            let a = s(t.int()?)?;
            let (o, n) = (t.p3()?, unit(t.p3()?));
            transform(a, &|p| p.map(|q| sub(q, mul(n, 2.0 * dot(sub(q, o), n))), true), &|p| Some(p.mirrored(o, n)), &|l| Some(l.mirrored(o, n)))
        }
        "scale" => {
            let a = s(t.int()?)?;
            let (c, f) = (t.p3()?, t.num()?);
            transform(a, &|p| p.map(|q| add(c, mul(sub(q, c), f)), f < 0.0), &|p| p.scaled(c, f), &|l| l.scaled(c, f))
        }
        "split" => {
            let a = s(t.int()?)?;
            let (o, n) = (t.p3()?, unit(t.p3()?));
            if let Shape::Lathe(l) = a {
                if let Some((lo, hi)) = l.split(o, n)? {
                    let parts = [lo, hi].into_iter().filter(|x| !x.r.is_empty()).map(Shape::Lathe).collect();
                    return Ok(Shape::Parts(parts));
                }
                if let Some(p) = l.to_prism() {
                    return run_split(&Shape::Prism(p), o, n);
                }
            }
            run_split(a, o, n)
        }
        "fillet" | "chamfer" => {
            let a = s(t.int()?)?;
            let size = t.num()?;
            let n = t.int()?;
            let picks: Vec<P3> = (0..n).map(|_| t.p3()).collect::<Result<_, _>>()?;
            corner_op(a, &picks, op == "fillet", size)
        }
        "sphere" => {
            let (c, r) = (t.p3()?, t.num()?);
            Ok(Shape::Lathe(Lathe::sphere(c, r, [0.0, 0.0, 1.0])))
        }
        "revolve" => {
            let (o, xd, n, region) = profile(&mut t)?;
            let (ao, ad, ang, pitch) = (t.p3()?, unit(t.p3()?), t.num()?, t.num()?);
            if pitch != 0.0 {
                return Err(Fail::Unsupported("helical revolve".into()));
            }
            if ang.abs() < std::f64::consts::TAU * (1.0 - 1e-12) {
                return Err(Fail::Unsupported("partial revolve".into()));
            }
            let x = unit(xd);
            let y = cross(n, x);
            if dot(n, ad).abs() > 1e-12 || dot(n, sub(ao, o)).abs() > 1e-9 * (1.0 + dot(o, o).sqrt()) {
                return Err(Fail::Unsupported("revolve axis off the profile plane".into()));
            }
            let mut e = unit(cross(ad, n));
            // r must be positive on the profile.
            let rmax = region.iter().flatten().flatten().map(|g| { let q = g.a(); dot(sub(add(o, add(mul(x, q[0]), mul(y, q[1]))), ao), e) }).fold(0.0, |m: f64, v| if v.abs() > m.abs() { v } else { m });
            if rmax < 0.0 {
                e = mul(e, -1.0);
            }
            let (r0, h0) = (dot(sub(o, ao), e), dot(sub(o, ao), ad));
            let (rx, ry, hx, hy) = (dot(x, e), dot(y, e), dot(x, ad), dot(y, ad));
            let flip = rx * hy - ry * hx < 0.0;
            let f = |q: [f64; 2]| [r0 + rx * q[0] + ry * q[1], h0 + hx * q[0] + hy * q[1]];
            let r = map_region(&region, &f, flip);
            let lo = r.iter().flatten().flatten().map(|g| g.a()[0].min(g.b()[0])).fold(f64::INFINITY, f64::min);
            if lo < -1e-9 * (1.0 + rmax.abs()) {
                return Err(Fail::Unsupported("profile crosses the axis".into()));
            }
            Ok(Shape::Lathe(Lathe::new(ao, ad, e, r)))
        }
        "loft" => {
            let ruled = t.int()? == 1;
            let n = t.int()?;
            let mut secs = Vec::new();
            for _ in 0..n {
                secs.push(profile(&mut t)?);
            }
            // Coaxial circles in parallel planes: a solid of revolution (cones; or one cylinder).
            let mut pts: Vec<(P3, f64)> = Vec::new();
            for (o, xd, nn, region) in &secs {
                let [sh] = region.as_slice() else { return Err(Fail::Unsupported("loft".into())) };
                let [l] = sh.as_slice() else { return Err(Fail::Unsupported("loft".into())) };
                let [Seg::Arc { c, r, a, b, .. }] = l.as_slice() else { return Err(Fail::Unsupported("loft".into())) };
                if a != b {
                    return Err(Fail::Unsupported("loft".into()));
                }
                let x = unit(*xd);
                let y = cross(*nn, x);
                pts.push((add(*o, add(mul(x, c[0]), mul(y, c[1]))), *r));
            }
            let ax = unit(sub(pts[n - 1].0, pts[0].0));
            for (o, _, nn, _) in &secs {
                if (dot(*nn, ax).abs() - 1.0).abs() > 1e-12 {
                    return Err(Fail::Unsupported("loft".into()));
                }
                let _ = o;
            }
            for (p, _) in &pts {
                let d = sub(*p, pts[0].0);
                let off = sub(d, mul(ax, dot(d, ax)));
                if dot(off, off) > 1e-18 * (1.0 + dot(d, d)) {
                    return Err(Fail::Unsupported("loft".into()));
                }
            }
            let hs: Vec<f64> = pts.iter().map(|(p, _)| dot(sub(*p, pts[0].0), ax)).collect();
            let radii: Vec<f64> = pts.iter().map(|x| x.1).collect();
            // A smooth loft through more than two sections is a straight cone only if the
            // radius is linear in height.
            if !ruled && n > 2 {
                for i in 1..n - 1 {
                    let lin = radii[0] + (radii[n - 1] - radii[0]) * (hs[i] - hs[0]) / (hs[n - 1] - hs[0]);
                    if (lin - radii[i]).abs() > 1e-12 * (1.0 + radii[i]) {
                        return Err(Fail::Unsupported("smooth loft".into()));
                    }
                }
            }
            let mut poly: Vec<[f64; 2]> = vec![[0.0, hs[0]]];
            for i in 0..n {
                poly.push([radii[i], hs[i]]);
            }
            poly.push([0.0, hs[n - 1]]);
            let loops: Vec<Seg> = (0..poly.len()).map(|i| Seg::Line { a: poly[i], b: poly[(i + 1) % poly.len()] }).filter(|g| g.a() != g.b()).collect();
            let region = geom2::boolean(&vec![vec![loops]], &vec![], Rule::Subject)?;
            let helper = if ax[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
            Ok(Shape::Lathe(Lathe::new(pts[0].0, ax, unit(cross(helper, ax)), region)))
        }
        "sweep" => {
            let (o, xd, n, region) = profile(&mut t)?;
            let (po, pxd, pn, path) = profile_raw(&mut t)?;
            // A straight path along the profile normal is an extrusion.
            let [l] = path.as_slice() else { return Err(Fail::Unsupported("sweep".into())) };
            let [Seg::Line { a, b }] = l.as_slice() else { return Err(Fail::Unsupported("sweep along a curve".into())) };
            let px = unit(pxd);
            let py = cross(pn, px);
            let w = |q: [f64; 2]| add(po, add(mul(px, q[0]), mul(py, q[1])));
            let d = sub(w(*b), w(*a));
            let len = dot(d, d).sqrt();
            let c = dot(unit(d), n);
            if (c.abs() - 1.0).abs() > 1e-12 {
                return Err(Fail::Unsupported("sweep oblique to the profile".into()));
            }
            Ok(Shape::Prism(Prism::new(o, xd, n, region, 0.0, c.signum() * len)))
        }
        other => Err(Fail::Unsupported(other.to_string())),
    }
}

fn perp(a: P3) -> P3 {
    let helper = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    unit(cross(helper, a))
}

fn seg_dist2(q: [f64; 2], g: &Seg) -> f64 {
    let d = |a: [f64; 2], b: [f64; 2]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt();
    match *g {
        Seg::Line { a, b } => {
            let ab = [b[0] - a[0], b[1] - a[1]];
            let l2 = ab[0] * ab[0] + ab[1] * ab[1];
            let t = (((q[0] - a[0]) * ab[0] + (q[1] - a[1]) * ab[1]) / l2).clamp(0.0, 1.0);
            d(q, [a[0] + ab[0] * t, a[1] + ab[1] * t])
        }
        Seg::Arc { c, r, a, b, ccw } => {
            let sw = geom2::sweep(c, a, b, ccw);
            let ang = |p: [f64; 2]| (p[1] - c[1]).atan2(p[0] - c[0]);
            let rel = if ccw { ang(q) - ang(a) } else { ang(a) - ang(q) }.rem_euclid(std::f64::consts::TAU);
            if rel <= sw { (d(q, c) - r).abs() } else { d(q, a).min(d(q, b)) }
        }
    }
}

/// Nearest and second-nearest of (distance, item); refuses ties like the OCCT drivers do.
fn nearest<T: Clone>(mut c: Vec<(f64, T)>) -> Result<T, Fail> {
    c.sort_by(|a, b| a.0.total_cmp(&b.0));
    match c.as_slice() {
        [] => Err(Fail::Error("nothing to pick".into())),
        [x] => Ok(x.1.clone()),
        [x, y, ..] => {
            if (y.0 - x.0).abs() <= 1e-9 * (1.0 + x.0) {
                Err(Fail::Error("ambiguous pick".into()))
            } else {
                Ok(x.1.clone())
            }
        }
    }
}

/// Fillet or chamfer of edges that are corners of a 2D section: edges along a prism's axis, or
/// circular edges of a solid of revolution.
fn corner_op(a: &Shape, picks: &[P3], fillet: bool, size: f64) -> Result<Shape, Fail> {
    match a {
        Shape::Poly(sol) => {
            let mut edges: Vec<(f64, (P3, P3))> = Vec::new();
            let mut dirs = Vec::new();
            for p in picks {
                edges.clear();
                for f in &sol.faces {
                    for l in &f.loops {
                        for i in 0..l.len() {
                            let (a, b) = (l[i], l[(i + 1) % l.len()]);
                            if a > b {
                                continue; // each edge once (it is used forward by one face)
                            }
                            let ab = sub(b, a);
                            let tt = (dot(sub(*p, a), ab) / dot(ab, ab)).clamp(0.0, 1.0);
                            let q = add(a, mul(ab, tt));
                            edges.push((dot(sub(*p, q), sub(*p, q)).sqrt(), (a, b)));
                        }
                    }
                }
                let (ea, eb) = nearest(edges.clone())?;
                dirs.push(unit(sub(eb, ea)));
            }
            let d = dirs[0];
            if dirs.iter().any(|e| dot(cross(*e, d), cross(*e, d)) > 1e-24) {
                return Err(Fail::Unsupported("fillet of edges in several directions".into()));
            }
            let frame = Prism { o: [0.0; 3], x: perp(d), y: cross(d, perp(d)), z: d, slabs: vec![] };
            match Prism::from_poly(sol, &frame)? {
                Some(p) => corner_op(&Shape::Prism(p), picks, fillet, size),
                None => Err(Fail::Unsupported("fillet".into())),
            }
        }
        Shape::Prism(p) => {
            let tol = 1e-9 * (1.0 + dot(p.o, p.o).sqrt()) + 5e-8;
            let mut corners = Vec::new();
            for q in picks {
                let d = sub(*q, p.o);
                let (u, v, w) = (dot(d, p.x), dot(d, p.y), dot(d, p.z));
                let mut cands: Vec<(f64, Option<[f64; 2]>)> = Vec::new();
                for sl in &p.slabs {
                    let dz = if w < sl.z0 { sl.z0 - w } else if w > sl.z1 { w - sl.z1 } else { 0.0 };
                    for g in sl.r.iter().flatten().flatten() {
                        let vtx = g.a();
                        let dd = ((u - vtx[0]).powi(2) + (v - vtx[1]).powi(2) + dz * dz).sqrt();
                        if !g.is_arc() || vtx != g.b() {
                            cands.push((dd, Some(vtx)));
                        }
                        for z in [sl.z0, sl.z1] {
                            let e = seg_dist2([u, v], g);
                            cands.push(((e * e + (w - z).powi(2)).sqrt(), None));
                        }
                    }
                }
                // Several slabs give the same vertical edge: keep distinct distances per item.
                cands.sort_by(|a, b| a.0.total_cmp(&b.0));
                cands.dedup_by(|a, b| (a.0 - b.0).abs() <= tol && a.1.is_some() == b.1.is_some() && match (a.1, b.1) { (Some(x), Some(y)) => (x[0] - y[0]).abs() <= tol && (x[1] - y[1]).abs() <= tol, _ => true });
                match nearest(cands)? {
                    Some(vtx) => corners.push((vtx, fillet, size)),
                    None => {
                        // A cap edge: fine if the prism is also a solid of revolution.
                        if let Some(l) = Lathe::from_prism(p)? {
                            return corner_op(&Shape::Lathe(l), picks, fillet, size);
                        }
                        return Err(Fail::Unsupported("fillet of an edge across the prism axis".into()));
                    }
                }
            }
            let mut out = p.clone();
            let mut done = vec![false; corners.len()];
            for sl in out.slabs.iter_mut() {
                let here: Vec<([f64; 2], bool, f64)> = corners
                    .iter()
                    .enumerate()
                    .filter(|(_, c)| sl.r.iter().flatten().flatten().any(|g| (g.a()[0] - c.0[0]).abs() <= tol && (g.a()[1] - c.0[1]).abs() <= tol))
                    .map(|(i, c)| {
                        done[i] = true;
                        *c
                    })
                    .collect();
                if !here.is_empty() {
                    sl.r = geom2::round_corners(&sl.r, &here, tol)?;
                }
            }
            if done.iter().any(|d| !d) {
                return Err(Fail::Error("fillet: edge not found".into()));
            }
            Ok(Shape::Prism(out))
        }
        Shape::Lathe(l) => {
            let tol = 1e-9 * (1.0 + l.size()) + 5e-8;
            let mut corners = Vec::new();
            for q in picks {
                let d = sub(*q, l.o);
                let h = dot(d, l.a);
                let rr = dot(sub(d, mul(l.a, h)), sub(d, mul(l.a, h))).sqrt();
                let mut cands: Vec<(f64, Option<[f64; 2]>)> = Vec::new();
                for g in l.r.iter().flatten().flatten() {
                    let v = g.a();
                    if v[0] > tol {
                        cands.push((((rr - v[0]).powi(2) + (h - v[1]).powi(2)).sqrt(), Some(v)));
                    }
                }
                match nearest(cands)? {
                    Some(v) => corners.push((v, fillet, size)),
                    None => unreachable!(),
                }
            }
            let mut out = l.clone();
            out.r = geom2::round_corners(&l.r, &corners, tol)?;
            out.sphere = false;
            Ok(Shape::Lathe(out))
        }
        Shape::Parts(_) => Err(Fail::Unsupported("fillet of several solids".into())),
    }
}

fn run_split(a: &Shape, o: P3, n: P3) -> Result<Shape, Fail> {
    if let Shape::Prism(p) = a {
        if let Some((lo, hi)) = p.split(o, n)? {
            let parts = [lo, hi].into_iter().filter(|x| !x.slabs.is_empty()).map(Shape::Prism).collect();
            return Ok(Shape::Parts(parts));
        }
    }
    match as_poly(a)? {
        Some(p) => Ok(Shape::Poly(split_poly(&p, o, n)?)),
        None => Err(Fail::Unsupported("split of curved solid".into())),
    }
}

fn map_region(r: &Region, f: &dyn Fn([f64; 2]) -> [f64; 2], flip: bool) -> Region {
    r.iter()
        .map(|sh| {
            sh.iter()
                .map(|l| {
                    let m: Vec<Seg> = l
                        .iter()
                        .map(|g| match *g {
                            Seg::Line { a, b } => Seg::Line { a: f(a), b: f(b) },
                            Seg::Arc { c, r, a, b, ccw } => {
                                let fa = f(a);
                                Seg::Arc { c: f(c), r, a: fa, b: if a == b { fa } else { f(b) }, ccw: ccw != flip }
                            }
                        })
                        .collect();
                    if flip { m.iter().rev().map(|g| g.rev()).collect() } else { m }
                })
                .collect()
        })
        .collect()
}
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let brep_path = args.get(2).cloned().unwrap_or_else(|| "/dev/null".into());
    let mut text = String::new();
    std::io::stdin().read_to_string(&mut text).unwrap();
    let mut lines = text.lines();
    let mut head = Tok { it: lines.next().unwrap_or("").split_whitespace() };
    let parsed = (|| -> Result<(usize, f64, i64, usize), String> { Ok((head.int()?, head.num()?, head.num()? as i64, head.int()?)) })();
    let (max_reps, budget, timed, n) = match parsed {
        Ok(x) => x,
        Err(e) => {
            println!("error {e}");
            return;
        }
    };
    let steps: Vec<&str> = lines.take(n).collect();
    // The timed work includes building the B-rep (topology), as OCCT's time does.
    let result = (|| -> Result<(Out, f64, usize), Fail> {
        let mut shapes: Vec<Shape> = Vec::new();
        let all = timed < 0;
        let last = if all { n - 1 } else { timed as usize };
        if !all {
            for i in 0..last {
                let s = run_step(steps[i], &shapes)?;
                shapes.push(s);
            }
        }
        let mut times = Vec::new();
        let mut spent = 0.0;
        let mut result = None;
        for _ in 0..max_reps {
            let t0 = Instant::now();
            if all {
                shapes.clear();
                for i in 0..=last {
                    let s = run_step(steps[i], &shapes)?;
                    shapes.push(s);
                }
                result = Some(output(&shapes[last]).map_err(Fail::Error)?);
            } else {
                let s = run_step(steps[last], &shapes)?;
                result = Some(output(&s).map_err(Fail::Error)?);
            }
            let ms = t0.elapsed().as_secs_f64() * 1e3;
            times.push(ms);
            spent += ms;
            if spent > budget {
                break;
            }
        }
        times.sort_by(|a, b| a.partial_cmp(b).unwrap());
        Ok((result.unwrap(), times[times.len() / 2], times.len()))
    })();
    match result {
        Ok((b, ms, reps)) => {
            std::fs::write(&brep_path, b.to_occt()).unwrap();
            println!("ok {ms:.6} {reps}");
        }
        Err(Fail::Unsupported(m)) => println!("unsupported {m}"),
        Err(Fail::Error(m)) => println!("error {m}"),
    }
}
