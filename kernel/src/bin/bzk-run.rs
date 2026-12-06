//! Bench runner for bzk: reads a program in the same flat text form as the native OCCT runner
//! (bench/src/drivers/occt-native.ts), runs it, times the timed step, writes OCCT BREP text.
//! Prints "ok <median ms> <reps>", "error <msg>" or "unsupported <msg>".

use bzk::brep::{assemble, Brep};
use bzk::cbrep::{self, CBrep, CEdge, CFace, Curve, Surf};
use bzk::geom2::{self, Rule, Seg};
use bzk::poly::{add, boolean, cross, dot, extrude, mul, sub, unit, Op, Solid, P3};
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
    let r = geom2::boolean(&vec![loops], &vec![], Rule::Subject)?;
    Ok((o, xd, n, r))
}

#[derive(Clone)]
enum Shape {
    Poly(Solid),
    Prism(Prism),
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
        Shape::Poly(p) => {
            for f in &p.faces {
                let loops = f.loops.iter().map(|l| (0..l.len()).map(|i| CEdge { a: l[i], b: l[(i + 1) % l.len()], curve: Curve::Line }).collect()).collect();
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
    match (as_poly(a)?, as_poly(b)?) {
        (Some(x), Some(y)) => Ok(Shape::Poly(finish(boolean(&x, &y, op))?)),
        _ => Err(Fail::Unsupported("boolean of curved solids on different axes".into())),
    }
}

fn transform(s: &Shape, f: &dyn Fn(&Solid) -> Solid, g: &dyn Fn(&Prism) -> Option<Prism>) -> Result<Shape, Fail> {
    Ok(match s {
        Shape::Poly(p) => Shape::Poly(f(p)),
        Shape::Prism(p) => Shape::Prism(g(p).ok_or_else(|| Fail::Unsupported("transform".into()))?),
        Shape::Parts(v) => Shape::Parts(v.iter().map(|x| transform(x, f, g)).collect::<Result<_, _>>()?),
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
            transform(a, &|p| p.map(|q| add(q, v), false), &|p| Some(p.moved(|q| add(q, v), |d| d)))
        }
        "rotate" => {
            let a = s(t.int()?)?;
            let (o, ax, ang) = (t.p3()?, unit(t.p3()?), t.num()?);
            transform(a, &|p| p.map(|q| rot(q, o, ax, ang), false), &|p| Some(p.moved(|q| rot(q, o, ax, ang), |d| rot(d, [0.0; 3], ax, ang))))
        }
        "mirror" => {
            let a = s(t.int()?)?;
            let (o, n) = (t.p3()?, unit(t.p3()?));
            transform(a, &|p| p.map(|q| sub(q, mul(n, 2.0 * dot(sub(q, o), n))), true), &|p| Some(p.mirrored(o, n)))
        }
        "scale" => {
            let a = s(t.int()?)?;
            let (c, f) = (t.p3()?, t.num()?);
            transform(a, &|p| p.map(|q| add(c, mul(sub(q, c), f)), f < 0.0), &|p| p.scaled(c, f))
        }
        "split" => {
            let a = s(t.int()?)?;
            let (o, n) = (t.p3()?, unit(t.p3()?));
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
        other => Err(Fail::Unsupported(other.to_string())),
    }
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
