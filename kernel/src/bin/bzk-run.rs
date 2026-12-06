//! Bench runner for bzk: reads a program in the same flat text form as the native OCCT runner
//! (bench/src/drivers/occt-native.ts), runs it, times the timed step, writes OCCT BREP text.
//! Prints "ok <median ms> <reps>", "error <msg>" or "unsupported <msg>".

use bzk::brep::{assemble, Brep};
use bzk::poly::{add, boolean, cross, dot, extrude, mul, sub, unit, Op, Solid, P3};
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

/// Profile with line segments only (anything else is not supported by this prototype).
fn profile(t: &mut Tok) -> Result<(Vec<Vec<P3>>, P3), Fail> {
    if t.word()? != "P" {
        return Err(Fail::Error("profile".into()));
    }
    let o = t.p3()?;
    let n = unit(t.p3()?);
    let xd = t.p3()?;
    let y = unit(cross(n, xd));
    let x = cross(y, n);
    let w = |u: f64, v: f64| add(o, add(mul(x, u), mul(y, v)));
    let nl = t.int()?;
    let mut loops = Vec::new();
    let mut unsupported = None;
    for _ in 0..nl {
        let ns = t.int()?;
        let mut l = Vec::new();
        for _ in 0..ns {
            match t.word()? {
                "l" => {
                    let (a, b, _, _) = (t.num()?, t.num()?, t.num()?, t.num()?);
                    l.push(w(a, b));
                }
                k => {
                    unsupported = Some(format!("segment {k}"));
                    let skip = match k { "a" => 6, "c" => 3, "e" => 8, "s" => { let n = t.int()?; 2 * n } _ => 0 };
                    for _ in 0..skip { t.num()?; }
                }
            }
        }
        loops.push(l);
    }
    if let Some(u) = unsupported {
        return Err(Fail::Unsupported(u));
    }
    Ok((loops, n))
}

fn finish(faces: Vec<bzk::Face>) -> Result<Solid, Fail> {
    let b = assemble(&faces).map_err(Fail::Error)?;
    let faces = b.solids().into_iter().flat_map(|s| s.faces).collect();
    Ok(Solid { faces })
}

fn rot(p: P3, o: P3, a: P3, t: f64) -> P3 {
    let x = sub(p, o);
    let (c, s) = (t.cos(), t.sin());
    let k = cross(a, x);
    add(o, add(add(mul(x, c), mul(k, s)), mul(a, dot(a, x) * (1.0 - c))))
}

fn run_step(line: &str, shapes: &[Solid]) -> Result<Solid, Fail> {
    let mut t = Tok { it: line.split_whitespace() };
    let op = t.word()?;
    let s = |i: usize| -> Result<&Solid, Fail> { shapes.get(i).ok_or_else(|| Fail::Error("ref".into())) };
    match op {
        "box" => Ok(Solid::boxed(t.p3()?, t.p3()?)),
        "extrude" => {
            let (loops, n) = profile(&mut t)?;
            let d = t.num()?;
            if t.num()? != 0.0 {
                return Err(Fail::Unsupported("taper".into()));
            }
            // Outer loops and holes: holes are the loops inside another (point test on first vertex).
            let solids: Vec<Solid> = nest(&loops, n).into_iter().map(|ls| extrude(&ls, mul(n, d))).collect();
            Ok(Solid { faces: solids.into_iter().flat_map(|s| s.faces).collect() })
        }
        "fuse" | "cut" | "intersect" => {
            let (a, b) = (t.int()?, t.int()?);
            let o = match op { "fuse" => Op::Fuse, "cut" => Op::Cut, _ => Op::Common };
            finish(boolean(s(a)?, s(b)?, o))
        }
        "cutMany" => {
            let target = t.int()?;
            let n = t.int()?;
            let mut cur = s(target)?.clone();
            for _ in 0..n {
                let tool = s(t.int()?)?;
                cur = finish(boolean(&cur, tool, Op::Cut))?;
            }
            Ok(cur)
        }
        "translate" => {
            let a = s(t.int()?)?;
            let v = t.p3()?;
            Ok(a.map(|p| add(p, v), false))
        }
        "rotate" => {
            let a = s(t.int()?)?;
            let (o, ax, ang) = (t.p3()?, unit(t.p3()?), t.num()?);
            Ok(a.map(|p| rot(p, o, ax, ang), false))
        }
        "mirror" => {
            let a = s(t.int()?)?;
            let (o, n) = (t.p3()?, unit(t.p3()?));
            Ok(a.map(|p| sub(p, mul(n, 2.0 * dot(sub(p, o), n))), true))
        }
        "scale" => {
            let a = s(t.int()?)?;
            let (c, f) = (t.p3()?, t.num()?);
            Ok(a.map(|p| add(c, mul(sub(p, c), f)), f < 0.0))
        }
        "split" => {
            let a = s(t.int()?)?;
            let (o, n) = (t.p3()?, unit(t.p3()?));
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
        other => Err(Fail::Unsupported(other.to_string())),
    }
}

/// Groups loops into (outer, holes...) by containment, using each loop's first vertex.
fn nest(loops: &[Vec<P3>], n: P3) -> Vec<Vec<Vec<P3>>> {
    let helper = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u = unit(cross(helper, n));
    let v = cross(n, u);
    let flat: Vec<Vec<[f64; 2]>> = loops.iter().map(|l| l.iter().map(|p| [dot(*p, u), dot(*p, v)]).collect()).collect();
    let inside = |poly: &Vec<[f64; 2]>, q: [f64; 2]| {
        let mut c = false;
        let mut j = poly.len() - 1;
        for i in 0..poly.len() {
            let (a, b) = (poly[i], poly[j]);
            if (a[1] > q[1]) != (b[1] > q[1]) && q[0] < (b[0] - a[0]) * (q[1] - a[1]) / (b[1] - a[1]) + a[0] {
                c = !c;
            }
            j = i;
        }
        c
    };
    let depth: Vec<usize> = (0..loops.len()).map(|i| (0..loops.len()).filter(|&j| j != i && inside(&flat[j], flat[i][0])).count()).collect();
    let mut out = Vec::new();
    for i in 0..loops.len() {
        if depth[i] % 2 == 1 {
            continue;
        }
        let mut group = vec![loops[i].clone()];
        for j in 0..loops.len() {
            if depth[j] == depth[i] + 1 && inside(&flat[i], flat[j][0]) {
                group.push(loops[j].clone());
            }
        }
        out.push(group);
    }
    out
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
    let result = (|| -> Result<(Brep, f64, usize), Fail> {
        let mut shapes: Vec<Solid> = Vec::new();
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
                result = Some(assemble(&shapes[last].faces).map_err(Fail::Error)?);
            } else {
                let s = run_step(steps[last], &shapes)?;
                result = Some(assemble(&s.faces).map_err(Fail::Error)?);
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
