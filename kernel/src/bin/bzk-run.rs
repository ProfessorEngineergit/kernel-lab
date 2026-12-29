//! Bench runner for bzk: reads a program in the same flat text form as the native OCCT runner
//! (bench/src/drivers/occt-native.ts), runs it, times the timed step, writes OCCT BREP text.
//! Prints "ok <median ms> <reps>", "error <msg>" or "unsupported <msg>".

use bzk::brep::{assemble, Brep};
use bzk::cbrep::{self, CBrep, CEdge, CFace, Curve, Surf};
use bzk::geom2::{self, Rule, Seg};
use bzk::poly::{add, boolean, cross, dot, extrude, mul, sub, unit, Op, Solid, P3};
use bzk::geom::Motion;
use bzk::lathe::Lathe;
use bzk::prism::{Prism, Slab};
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

thread_local! {
    static REFUSED_MS: std::cell::Cell<Option<f64>> = const { std::cell::Cell::new(None) };
}

/// Notes how long the timed step ran before it failed.
fn refused_at(t0: Instant, e: Fail) -> Fail {
    REFUSED_MS.with(|c| c.set(Some(t0.elapsed().as_secs_f64() * 1e3)));
    e
}

#[derive(Debug)]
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
    /// A general B-rep (imported); only operations that keep it as it is are supported.
    G(bzk::gbrep::GBrep),
}

static CORPUS: std::sync::OnceLock<String> = std::sync::OnceLock::new();
thread_local! {
    /// The display mesh of the last `tessellate` step, written to argv[3].
    static MESH: std::cell::RefCell<Option<bzk::tess::Mesh>> = const { std::cell::RefCell::new(None) };
}

enum Out {
    P(Brep),
    C(CBrep),
    G(bzk::gbrep::GBrep),
}
impl Out {
    fn to_occt(&self) -> String {
        match self {
            Out::P(b) => b.to_occt(),
            Out::C(b) => b.to_occt(),
            Out::G(b) => bzk::gsheet::to_occt(b),
        }
    }
}

fn cfaces(s: &Shape, out: &mut Vec<CFace>) -> Result<(), String> {
    match s {
        Shape::G(_) => return Err("general B-rep in a part list".into()),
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
        Shape::Poly(p) => {
            let b = assemble(&p.faces)?;
            // Parts that touch along a line: each gets its own copy of the edge.
            if b.shares_edges() {
                if let Some(g) = as_g(s).map_err(|(Fail::Unsupported(e) | Fail::Error(e))| e)? {
                    return Ok(Out::G(g));
                }
            }
            Ok(Out::P(b))
        }
        Shape::G(g) => Ok(Out::G(g.clone())),
        _ => {
            let mut f = Vec::new();
            cfaces(s, &mut f)?;
            let b = cbrep::assemble(&f)?;
            // Parts that touch along a line: each gets its own copy of the edge.
            Ok(if b.shares_edges() { Out::G(b.to_general()?) } else { Out::C(b) })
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

/// A boolean by the short ways for polyhedra, prisms and turned solids where they apply, else (or
/// where one of them fails) by the general one.
fn boolean_shapes(a: &Shape, b: &Shape, op: Op) -> Result<Shape, Fail> {
    // The result of a short way counts once its faces close: an edge in which parts of it touch
    // is found only then.
    let r = boolean_short(a, b, op).and_then(|r| match &r {
        Shape::G(_) | Shape::Poly(_) => Ok(r),
        _ => output(&r).map(|_| r).map_err(Fail::Error),
    });
    if r.is_ok() || std::env::var_os("BZK_NO_PRIM_G").is_some() || matches!((a, b), (Shape::G(_), Shape::G(_))) {
        return r;
    }
    if std::env::var_os("BZK_DEBUG").is_some() {
        eprintln!("short boolean: {:?}", r.as_ref().err());
    }
    match (as_g(a), as_g(b)) {
        (Ok(Some(x)), Ok(Some(y))) => boolean_short(&Shape::G(x), &Shape::G(y), op),
        (x, y) => {
            if std::env::var_os("BZK_DEBUG").is_some() {
                eprintln!("as general solids: {:?} {:?}", x.err(), y.err());
            }
            r
        }
    }
}

fn boolean_short(a: &Shape, b: &Shape, op: Op) -> Result<Shape, Fail> {
    let rule = match op { Op::Fuse => Rule::Union, Op::Cut => Rule::Difference, Op::Common => Rule::Intersect };
    if let (Shape::Poly(x), Shape::Poly(y)) = (a, b) {
        return Ok(Shape::Poly(finish(boolean(x, y, op))?));
    }
    if let (Shape::G(x), Shape::G(y)) = (a, b) {
        let o = match op { Op::Fuse => bzk::gbool::BoolOp::Fuse, Op::Cut => bzk::gbool::BoolOp::Cut, Op::Common => bzk::gbool::BoolOp::Common };
        return bzk::gbool::boolean(x, y, o).map(Shape::G).map_err(Fail::Unsupported);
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
        _ => {
            // Curved solids on different axes: through the general B-rep boolean when both
            // convert (planar solids, round cylinders).
            if std::env::var_os("BZK_NO_PRIM_G").is_none() {
                if let (Some(x), Some(y)) = (as_g(a)?, as_g(b)?) {
                    return boolean_shapes(&Shape::G(x), &Shape::G(y), op);
                }
            }
            Err(Fail::Unsupported("boolean of curved solids on different axes".into()))
        }
    }
}

/// A shape as a general B-rep: planar solids, and a prism of one slab whose region is one full
/// circle (a cylinder).
fn as_g(s: &Shape) -> Result<Option<bzk::gbrep::GBrep>, Fail> {
    if let Some(p) = as_poly(s)? {
        let g = bzk::gprim::from_poly(&p);
        // One shell in which every edge joins two faces, else sorted out by assembling it.
        let mut uses = vec![(0, 0); g.edges.len()];
        for &(e, fw) in g.faces.iter().flat_map(|f| f.wires.iter().flatten()) {
            if fw { uses[e].0 += 1 } else { uses[e].1 += 1 }
        }
        let mut seen = vec![false; g.faces.len()];
        let mut by_edge = vec![Vec::new(); g.edges.len()];
        for (i, f) in g.faces.iter().enumerate() {
            f.wires.iter().flatten().for_each(|x| by_edge[x.0].push(i));
        }
        let mut todo = vec![0];
        while let Some(i) = todo.pop() {
            if !std::mem::replace(&mut seen[i], true) {
                todo.extend(g.faces[i].wires.iter().flatten().flat_map(|x| by_edge[x.0].iter().copied()));
            }
        }
        if uses.iter().all(|u| *u == (1, 1)) && seen.iter().all(|x| *x) {
            return Ok(Some(g));
        }
        let mut f = Vec::new();
        cfaces(&Shape::Poly(p), &mut f)?;
        return general(&f).map(Some);
    }
    match s {
        Shape::G(g) => Ok(Some(g.clone())),
        Shape::Lathe(l) if l.sphere => {
            let Some(Seg::Arc { r, .. }) = l.r.first().and_then(|s| s.first()).and_then(|lp| lp.first()) else { return Ok(None) };
            Ok(Some(bzk::gprim::sphere_brep(l.o, l.a, l.x, *r)))
        }
        Shape::Prism(p) if p.slabs.len() == 1 => {
            let sl = &p.slabs[0];
            if let [sh] = sl.r.as_slice() {
                if let [lp] = sh.as_slice() {
                    if let [Seg::Arc { c, r, a, b, .. }] = lp.as_slice() {
                        if a == b && *r > 0.0 && sl.z1 > sl.z0 {
                            let base = add(p.o, add(add(mul(p.x, c[0]), mul(p.y, c[1])), mul(p.z, sl.z0)));
                            return Ok(Some(bzk::gprim::cylinder_brep(base, p.z, p.x, *r, sl.z1 - sl.z0)));
                        }
                    }
                }
            }
            general(&p.faces()?).map(Some)
        }
        Shape::Prism(p) => general(&p.faces()?).map(Some),
        Shape::Lathe(l) => general(&l.faces()?).map(Some),
        _ => Ok(None),
    }
}

/// Faces of a prism or a turned solid as a general B-rep.
fn general(f: &[cbrep::CFace]) -> Result<bzk::gbrep::GBrep, Fail> {
    cbrep::assemble(f)?.to_general().map_err(Fail::Unsupported)
}

/// None when the parts' volume (boundary integrals) matches the input's within `rel` of the sum
/// of the face terms' magnitudes; else the reason. Also None where a face is not analytic.
fn split_volume_error(g: &bzk::gbrep::GBrep, r: &bzk::gbrep::GBrep, rel: f64) -> Option<String> {
    // Opt-in: on the dev set it caught nothing (the wrong split volumes there are OCCT's
    // integration of faces whose input edges lie off them, not lost pieces).
    if std::env::var_os("BZK_SPLIT_VOL").is_none() {
        return None;
    }
    let (vi, ai) = bzk::gmass::volume_with_scale(g)?;
    let (vo, ao) = bzk::gmass::volume_with_scale(r)?;
    if std::env::var_os("BZK_DEBUG_SPLIT").is_some() {
        eprintln!("split volume: in {vi} (scale {ai:e}) out {vo} (scale {ao:e}) diff {:e}", vo - vi);
    }
    if (vo - vi).abs() > rel * (ai + ao) {
        Some(format!("split: the parts' volume {vo} differs from the input's {vi}"))
    } else {
        None
    }
}

/// Split of a general B-rep by a plane: its parts on either side (common and difference with a
/// half-space box), as one shape of several solids.
fn split_g(g: &bzk::gbrep::GBrep, o: P3, n: P3) -> Result<Shape, Fail> {
    // Exact split first; the mesh-guided boolean with a half-space box where it refuses.
    if std::env::var_os("BZK_NO_GSPLIT").is_none() {
        match bzk::gsplit::split_plane(g, o, n) {
            Ok((below, above)) => {
                let r = match (below.faces.is_empty(), above.faces.is_empty()) {
                    (true, _) => above,
                    (_, true) => below,
                    _ => bzk::gprim::merge(&below, &above),
                };
                // The parts keep the input's faces (cut) and share each new edge and cap in
                // opposite directions, whose boundary integrals cancel: their volumes sum to the
                // input's to rounding. A larger difference is a lost or doubled piece.
                if let Some(e) = split_volume_error(g, &r, 1e-9) {
                    if std::env::var_os("BZK_DEBUG_SPLIT").is_some() {
                        eprintln!("gsplit: {e}");
                    }
                } else {
                    return Ok(Shape::G(r));
                }
            }
            Err(e) => {
                if std::env::var_os("BZK_DEBUG_SPLIT").is_some() {
                    eprintln!("gsplit: {e}");
                }
            }
        }
    }
    use bzk::gbool::{boolean, BoolOp};
    // Room for the body: the box of a coarse mesh (finer where chords of a coarse boundary cross).
    let coarse = |ang| bzk::tess::tessellate(g, 1e9, ang);
    let m = coarse(1.0).or_else(|_| coarse(0.25)).or_else(|_| coarse(0.06)).map_err(Fail::Unsupported)?;
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in &m.pos {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let d = dot(sub(hi, lo), sub(hi, lo)).sqrt() + 1e-6;
    let c = mul(add(lo, hi), 0.5);
    let helper = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let x = unit(cross(helper, n));
    let y = cross(n, x);
    let h = dot(sub(c, o), n).max(0.0) + 2.0 * d;
    let q = sub(c, mul(n, dot(sub(c, o), n)));
    let corner = sub(sub(q, mul(x, 2.0 * d)), mul(y, 2.0 * d));
    let half = bzk::gprim::box_brep(corner, x, y, n, [4.0 * d, 4.0 * d, h]);
    // Both halves from one section.
    let (above, below) = if std::env::var_os("BZK_SPLIT_TWICE").is_some() {
        (boolean(g, &half, BoolOp::Common).map_err(Fail::Unsupported)?, boolean(g, &half, BoolOp::Cut).map_err(Fail::Unsupported)?)
    } else {
        bzk::gbool::boolean_pair(g, &half, [BoolOp::Common, BoolOp::Cut]).map_err(Fail::Unsupported)?
    };
    Ok(Shape::G(bzk::gprim::merge(&above, &below)))
}

/// A prism that is one full circle extruded: the cylinder as a general B-rep.
fn prism_cylinder(p: &Prism) -> Option<bzk::gbrep::GBrep> {
    if p.slabs.len() != 1 || p.slabs[0].r.len() != 1 || p.slabs[0].r[0].len() != 1 || p.slabs[0].r[0][0].len() != 1 {
        return None;
    }
    let sl = &p.slabs[0];
    match sl.r[0][0][0] {
        Seg::Arc { c, r, a, b, .. } if a == b => {
            let base = add(p.o, add(add(mul(p.x, c[0]), mul(p.y, c[1])), mul(p.z, sl.z0)));
            Some(bzk::gprim::cylinder_brep(base, p.z, p.x, r, sl.z1 - sl.z0))
        }
        _ => None,
    }
}

/// Several tools cut from a general B-rep at once: disjoint cylinders become one tool.
fn cut_many_g(g: &bzk::gbrep::GBrep, tools: &[&Shape]) -> Result<Shape, Fail> {
    let mut gs = Vec::new();
    for t in tools {
        match t {
            Shape::G(x) => gs.push(x.clone()),
            Shape::Prism(p) => gs.push(prism_cylinder(p).ok_or_else(|| Fail::Unsupported("cut of a general B-rep by this prism".into()))?),
            _ => return Err(Fail::Unsupported("cut of a general B-rep by this tool".into())),
        }
    }
    let boxes: Vec<_> = gs.iter().map(bzk::gextent::bounds).collect();
    let apart = |i: usize, j: usize| boxes[i].gap(&boxes[j]) > 0.0;
    let disjoint = (0..gs.len()).all(|i| (i + 1..gs.len()).all(|j| apart(i, j)));
    if disjoint && !gs.is_empty() {
        let mut tool = gs[0].clone();
        for x in &gs[1..] {
            tool = bzk::gprim::merge(&tool, x);
        }
        return bzk::gbool::boolean_with(g, &tool, bzk::gbool::BoolOp::Cut, true).map(Shape::G).map_err(Fail::Unsupported);
    }
    let mut cur = g.clone();
    for x in &gs {
        cur = bzk::gbool::boolean(&cur, x, bzk::gbool::BoolOp::Cut).map_err(Fail::Unsupported)?;
    }
    Ok(Shape::G(cur))
}

fn transform(s: &Shape, f: &dyn Fn(&Solid) -> Solid, g: &dyn Fn(&Prism) -> Option<Prism>, h: &dyn Fn(&Lathe) -> Option<Lathe>) -> Result<Shape, Fail> {
    transform_g(s, f, g, h, None)
}

fn transform_g(s: &Shape, f: &dyn Fn(&Solid) -> Solid, g: &dyn Fn(&Prism) -> Option<Prism>, h: &dyn Fn(&Lathe) -> Option<Lathe>, m: Option<&Motion>) -> Result<Shape, Fail> {
    Ok(match s {
        Shape::Poly(p) => Shape::Poly(f(p)),
        Shape::Prism(p) => Shape::Prism(g(p).ok_or_else(|| Fail::Unsupported("transform".into()))?),
        Shape::Lathe(l) => Shape::Lathe(h(l).ok_or_else(|| Fail::Unsupported("transform".into()))?),
        Shape::Parts(v) => Shape::Parts(v.iter().map(|x| transform_g(x, f, g, h, m)).collect::<Result<_, _>>()?),
        Shape::G(b) => match m {
            Some(m) => Shape::G(b.moved(m)),
            None => return Err(Fail::Unsupported("this transform of a general B-rep".into())),
        },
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
    // As the app's bridge does: every solid is a general B-rep from the start.
    if std::env::var_os("BZK_APP").is_some() {
        let mut t = Tok { it: line.split_whitespace() };
        match t.word()? {
            "extrude" | "revolve" | "loft" | "sweep" => return create(line),
            "cylinder" => return known_step(&format!("g{line}"), shapes),
            "box" => {
                let (a, b) = (t.p3()?, t.p3()?);
                let l = std::array::from_fn(|k| b[k] - a[k]);
                return Ok(Shape::G(bzk::gprim::box_brep(a, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], l)));
            }
            _ => {}
        }
    }
    let r = known_step(line, shapes);
    // What the prisms and solids of revolution do not cover, or cannot trace: general solids.
    let open = match &r { Err(Fail::Unsupported(_)) => true, Err(Fail::Error(e)) => e.starts_with("2d:"), _ => false };
    match line.split_whitespace().next() {
        Some("extrude" | "revolve" | "loft" | "sweep") if open && std::env::var_os("BZK_NO_CREATE").is_none() => create(line),
        _ => r,
    }
}

/// A profile with every kind of segment.
fn profile_any(t: &mut Tok) -> Result<bzk::gcreate::Profile, Fail> {
    use bzk::gcreate::Seg2;
    if t.word()? != "P" {
        return Err(Fail::Error("profile".into()));
    }
    let (o, n, x) = (t.p3()?, t.p3()?, t.p3()?);
    let mut loops = Vec::new();
    for _ in 0..t.int()? {
        let mut l = Vec::new();
        for _ in 0..t.int()? {
            let k = t.word()?;
            let mut p2 = || -> Result<[f64; 2], String> { Ok([t.num()?, t.num()?]) };
            l.push(match k {
                "l" => Seg2::Line { a: p2()?, b: p2()? },
                "a" => Seg2::Arc { a: p2()?, m: p2()?, b: p2()? },
                "c" => Seg2::Circle { c: p2()?, r: t.num()? },
                "s" => { let n = t.int()?; Seg2::Spline { poles: (0..n).map(|_| Ok([t.num()?, t.num()?])).collect::<Result<_, String>>()? } }
                "e" => {
                    let (c, major) = (p2()?, p2()?);
                    let (minor, from, sweep) = (t.num()?, t.num()?, t.num()?);
                    Seg2::Ellipse { c, major, minor, arc: if t.int()? == 1 { None } else { Some((from, sweep)) } }
                }
                k => return Err(Fail::Unsupported(format!("segment {k}"))),
            });
        }
        loops.push(l);
    }
    Ok(bzk::gcreate::Profile { o, n, x, loops })
}

/// General solids from sketches (gcreate).
fn create(line: &str) -> Result<Shape, Fail> {
    let mut t = Tok { it: line.split_whitespace() };
    let r = match t.word()? {
        "extrude" => {
            let p = profile_any(&mut t)?;
            let (d, taper) = (t.num()?, t.num()?);
            if taper == 0.0 { bzk::gcreate::extrude(&p, d) } else { bzk::gcreate::taper(&p, d, taper.to_radians()) }
        }
        "revolve" => {
            let p = profile_any(&mut t)?;
            bzk::gcreate::revolve(&p, t.p3()?, t.p3()?, t.num()?, t.num()?)
        }
        "loft" => {
            let ruled = t.int()? == 1;
            let ps = (0..t.int()?).map(|_| profile_any(&mut t)).collect::<Result<Vec<_>, _>>()?;
            bzk::gcreate::loft(&ps, ruled)
        }
        _ => {
            let (p, path) = (profile_any(&mut t)?, profile_any(&mut t)?);
            bzk::gcreate::sweep(&p, &path)
        }
    };
    r.map(Shape::G).map_err(Fail::Unsupported)
}

/// A path in space: `W n`, then n segments. `l` two points; `a` start, a point between, end; `c`
/// centre, normal, radius; `e` centre, two half axes, angle from, turn (radians); `s` a count and
/// 3k + 1 poles; `E` a shape and a point on its edge.
fn path3(t: &mut Tok, shapes: &[Shape]) -> Result<Vec<bzk::gcreate::Seg3>, Fail> {
    use bzk::gcreate::Seg3;
    if t.word()? != "W" {
        return Err(Fail::Error("path".into()));
    }
    let mut out = Vec::new();
    for _ in 0..t.int()? {
        match t.word()? {
            "l" => out.push(Seg3::Line { a: t.p3()?, b: t.p3()? }),
            "a" => out.push(Seg3::Arc { a: t.p3()?, m: t.p3()?, b: t.p3()? }),
            "c" => out.push(Seg3::Circle { c: t.p3()?, n: t.p3()?, r: t.num()? }),
            "e" => out.push(Seg3::Ellipse { c: t.p3()?, a: t.p3()?, b: t.p3()?, from: t.num()?, turn: t.num()? }),
            "s" => { let n = t.int()?; out.push(Seg3::Spline { poles: (0..n).map(|_| t.p3()).collect::<Result<_, _>>()? }) }
            "E" => {
                let (g, p) = (solid(t, shapes)?, t.p3()?);
                out.extend(bzk::gcreate::edge_path(&g, nearest_edge(&g, p)?).map_err(Fail::Unsupported)?);
            }
            k => return Err(Fail::Error(format!("path segment {k}"))),
        }
    }
    Ok(out)
}

fn solid(t: &mut Tok, shapes: &[Shape]) -> Result<bzk::gbrep::GBrep, Fail> {
    let s = shapes.get(t.int()?).ok_or_else(|| Fail::Error("ref".into()))?;
    as_g(s)?.ok_or_else(|| Fail::Unsupported("no general solid".into()))
}

/// Lofts and sweeps with options.
/// `loftWith ruled closed keep n section.. end end guides path.. centre [path]`: a section is a profile
/// `P ..`, a point `T x y z` or a solid's flat face `F shape x y z` (a point on it); an end is
/// `free`, `square k`, `angle degrees k`, `along x y z k`, `tangent k`, `plane nx ny nz k` or
/// `straight k`, k the strength; `keep` 1: guides scale the outline as a whole; `centre` is 0 or 1 and then the path.
/// `sweepWith profile path twist(degrees) scale guide [path scales]`: guide is 0 or 1; scales 0 or 1.
fn create_with(line: &str, shapes: &[Shape]) -> Result<Shape, Fail> {
    use bzk::gcreate::{LoftEnd, LoftOptions, LoftSection, Profile, SweepOptions};
    let mut t = Tok { it: line.split_whitespace() };
    if t.word()? == "sweepWith" {
        let (p, path) = (profile_any(&mut t)?, path3(&mut t, shapes)?);
        let (twist, scale) = (t.num()?.to_radians(), t.num()?);
        let mut o = SweepOptions { twist, scale, ..Default::default() };
        if t.int()? == 1 {
            o.guide = Some(path3(&mut t, shapes)?);
            o.guide_scales = t.int()? == 1;
        }
        return bzk::gcreate::sweep_with(&p, &path, &o).map(Shape::G).map_err(Fail::Unsupported);
    }
    enum Own { P(Profile), F(bzk::gbrep::GBrep, usize), T(P3) }
    enum End { Free, Square(f64), Angle(f64, f64), Along(P3, f64), Tangent(f64), Plane(P3, f64), Straight(f64) }
    let (ruled, closed, keep_shape) = (t.int()? == 1, t.int()? == 1, t.int()? == 1);
    let mut own = Vec::new();
    for _ in 0..t.int()? {
        own.push(match t.it.clone().next() {
            Some("P") => Own::P(profile_any(&mut t)?),
            Some("T") => { t.word()?; Own::T(t.p3()?) }
            Some("F") => {
                t.word()?;
                let g = solid(&mut t, shapes)?;
                let f = bzk::gshell::pick_faces(&g, &[t.p3()?]).map_err(Fail::Unsupported)?[0];
                Own::F(g, f)
            }
            _ => return Err(Fail::Error("loft section".into())),
        });
    }
    let mut end = || -> Result<End, Fail> {
        Ok(match t.word()? {
            "free" => End::Free,
            "square" => End::Square(t.num()?),
            "angle" => End::Angle(t.num()?.to_radians(), t.num()?),
            "along" => End::Along(t.p3()?, t.num()?),
            "tangent" => End::Tangent(t.num()?),
            "plane" => End::Plane(t.p3()?, t.num()?),
            "straight" => End::Straight(t.num()?),
            k => return Err(Fail::Error(format!("loft end {k}"))),
        })
    };
    let ends = [end()?, end()?];
    let guides = (0..t.int()?).map(|_| path3(&mut t, shapes)).collect::<Result<Vec<_>, _>>()?;
    let centre = if t.int()? == 1 { Some(path3(&mut t, shapes)?) } else { None };
    let dirs = [0, 1].map(|k| { let d = if let End::Along(d, _) = &ends[k] { *d } else { [0.0; 3] }; move |_: P3| d });
    let as_end = |k: usize| match &ends[k] {
        End::Free => LoftEnd::Free,
        End::Square(s) => LoftEnd::Square(*s),
        End::Angle(a, s) => LoftEnd::Angle(*a, *s),
        End::Along(_, s) => LoftEnd::Along(&dirs[k], *s),
        End::Tangent(s) => LoftEnd::Tangent(*s),
        End::Plane(n, s) => LoftEnd::Plane(*n, *s),
        End::Straight(k) => LoftEnd::Straight(*k),
    };
    let secs: Vec<LoftSection> = own.iter().map(|s| match s { Own::P(p) => LoftSection::Profile(p), Own::F(g, f) => LoftSection::Face(g, *f), Own::T(p) => LoftSection::Point(*p) }).collect();
    bzk::gcreate::loft_with(&secs, &LoftOptions { ruled, start: as_end(0), end: as_end(1), guides, keep_shape, centre, closed }).map(Shape::G).map_err(Fail::Unsupported)
}

/// `round`, `curvature`, `conic rho` or `chamfer`.
fn blend_section(t: &mut Tok) -> Result<bzk::gfillet::Section, Fail> {
    use bzk::gfillet::Section;
    Ok(match t.word()? {
        "round" => Section::Round,
        "curvature" => Section::Curvature,
        "conic" => Section::Conic(t.num()?),
        "chamfer" => Section::Chamfer,
        x => return Err(Fail::Error(format!("unknown section {x}"))),
    })
}

/// The steps over prisms, solids of revolution, planar solids and general B-reps.
fn known_step(line: &str, shapes: &[Shape]) -> Result<Shape, Fail> {
    let mut t = Tok { it: line.split_whitespace() };
    let op = t.word()?;
    let s = |i: usize| -> Result<&Shape, Fail> { shapes.get(i).ok_or_else(|| Fail::Error("ref".into())) };
    match op {
        "loftWith" | "sweepWith" => create_with(line, shapes),
        // Shape a with b, made on the flat faces of a at the points, sewn to it there: a b n points.
        "joinAt" => {
            let mut t = Tok { it: line.split_whitespace() };
            t.word()?;
            let (a, b) = (solid(&mut t, shapes)?, solid(&mut t, shapes)?);
            let at = (0..t.int()?).map(|_| t.p3()).collect::<Result<Vec<_>, _>>()?;
            let on = bzk::gshell::pick_faces(&a, &at).map_err(Fail::Unsupported)?;
            bzk::gcreate::joined(&a, &on, &b).map(Shape::G).map_err(Fail::Unsupported)
        }
        "box" => Ok(Shape::Poly(Solid::boxed(t.p3()?, t.p3()?))),
        // Testing only: a cylinder as a general B-rep (base, axis, radius, height), written as
        // STEP for the other kernel when BZK_TEST_STEP is set.
        "gcylinder" => {
            let (b, a) = (t.p3()?, unit(t.p3()?));
            let (r, h) = (t.num()?, t.num()?);
            let x = unit(cross(a, if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }));
            let g = bzk::gprim::cylinder_brep(b, a, x, r, h);
            if let Ok(path) = std::env::var("BZK_TEST_STEP") {
                std::fs::write(path, bzk::stepout::export(&g)).map_err(|e| Fail::Error(e.to_string()))?;
            }
            Ok(Shape::G(g))
        }
        // Testing only (no bench case uses it): a straight-edged profile extruded as a general
        // B-rep, as the occt runner's extrude of the same profile.
        "gextrude" => {
            let (o, xd, n, loops) = profile_raw(&mut t)?;
            let d = t.num()?;
            let _taper = t.num()?;
            let y = cross(n, xd);
            let mut pl: Vec<Vec<P3>> = Vec::new();
            for l in &loops {
                let mut q = Vec::new();
                for sg in l {
                    match sg {
                        Seg::Line { a, .. } => q.push(add(o, add(mul(xd, a[0]), mul(y, a[1])))),
                        _ => return Err(Fail::Unsupported("gextrude of arcs".into())),
                    }
                }
                pl.push(q);
            }
            // Optional skew along x (testing), and the solid written as STEP for the other kernel.
            let skew = std::env::var("BZK_TEST_SKEW").ok().and_then(|x| x.parse::<f64>().ok()).unwrap_or(0.0);
            let g = bzk::gprim::from_poly(&bzk::poly::extrude(&pl, add(mul(n, d), mul(xd, skew * d))));
            if let Ok(path) = std::env::var("BZK_TEST_STEP") {
                std::fs::write(path, bzk::stepout::export(&g)).map_err(|e| Fail::Error(e.to_string()))?;
            }
            Ok(Shape::G(g))
        }
        "tessellate" | "display" => match s(t.int()?)? {
            Shape::G(g) => {
                let (lin, ang) = (t.num()?, t.num()?);
                let make = if op == "display" { bzk::tess::tessellate_display } else { bzk::tess::tessellate_dense };
                let m = make(g, lin, ang).map_err(Fail::Error)?;
                MESH.with(|x| *x.borrow_mut() = Some(m));
                Ok(Shape::G(g.clone()))
            }
            _ => Err(Fail::Unsupported("display mesh of this shape kind".into())),
        },
        "stepRoundtrip" => match s(t.int()?)? {
            Shape::G(g) => {
                let text = bzk::stepout::export(g);
                if let Ok(p) = std::env::var("BZK_DUMP_STEP") {
                    let _ = std::fs::write(p, &text);
                }
                Ok(Shape::G(bzk::stepin::import(text.as_bytes()).map_err(|e| Fail::Error(format!("re-import: {e}")))?))
            }
            _ => Err(Fail::Unsupported("STEP export of this shape kind".into())),
        },
        "import" | "importIges" => {
            let f = t.word()?;
            let path = format!("{}/{}", CORPUS.get().map(|s| s.as_str()).unwrap_or("."), f);
            let bytes = std::fs::read(&path).map_err(|e| Fail::Error(format!("{path}: {e}")))?;
            let read = if op == "import" { bzk::stepin::import } else { bzk::stepin::import_iges };
            Ok(Shape::G(read(&bytes).map_err(Fail::Unsupported)?))
        }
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
            let angle = t.num()?.to_radians();
            let solid = Shape::Prism(Prism::new(o, xd, n, region, 0.0, d));
            if angle == 0.0 { return Ok(solid) }
            let g = as_g(&solid)?.ok_or_else(|| Fail::Unsupported("taper".into()))?;
            bzk::gplane::taper(&g, mul(n, d.signum()), angle).map(Shape::G).map_err(Fail::Unsupported)
        }
        // What a face sweeps when pushed or pulled straight by a distance: a shape, a point on the face, the distance.
        "faceTool" => {
            let g = as_g(s(t.int()?)?)?.ok_or_else(|| Fail::Unsupported("face of this shape kind".into()))?;
            let f = bzk::gshell::pick_faces(&g, &[t.p3()?]).map_err(Fail::Error)?;
            bzk::gcreate::extrude_face(&g, f[0], t.num()?).map(Shape::G).map_err(Fail::Unsupported)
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
            if let Shape::G(g) = target {
                return cut_many_g(g, &tools);
            }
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
            let m = Motion { pt: &|q| add(q, v), dir: &|d| d };
            transform_g(a, &|p| p.map(|q| add(q, v), false), &|p| Some(p.moved(|q| add(q, v), |d| d)), &|l| Some(l.moved(|q| add(q, v), |d| d)), Some(&m))
        }
        "rotate" => {
            let a = s(t.int()?)?;
            let (o, ax, ang) = (t.p3()?, unit(t.p3()?), t.num()?);
            let m = Motion { pt: &|q| rot(q, o, ax, ang), dir: &|d| rot(d, [0.0; 3], ax, ang) };
            transform_g(
                a,
                &|p| p.map(|q| rot(q, o, ax, ang), false),
                &|p| Some(p.moved(|q| rot(q, o, ax, ang), |d| rot(d, [0.0; 3], ax, ang))),
                &|l| Some(l.moved(|q| rot(q, o, ax, ang), |d| rot(d, [0.0; 3], ax, ang))),
                Some(&m),
            )
        }
        "mirror" => {
            let a = s(t.int()?)?;
            let (o, n) = (t.p3()?, unit(t.p3()?));
            if let Shape::G(g) = a {
                return bzk::gmirror::mirror(g, o, n).map(Shape::G).map_err(Fail::Unsupported);
            }
            transform(a, &|p| p.map(|q| sub(q, mul(n, 2.0 * dot(sub(q, o), n))), true), &|p| Some(p.mirrored(o, n)), &|l| Some(l.mirrored(o, n)))
        }
        "scale" => {
            let a = s(t.int()?)?;
            let (c, f) = (t.p3()?, t.num()?);
            if let Shape::G(g) = a {
                return bzk::gmirror::scale(g, c, [f; 3]).map(Shape::G).map_err(Fail::Unsupported);
            }
            transform(a, &|p| p.map(|q| add(c, mul(sub(q, c), f)), f < 0.0), &|p| p.scaled(c, f), &|l| l.scaled(c, f))
        }
        "split" => {
            let a = s(t.int()?)?;
            let (o, n) = (t.p3()?, unit(t.p3()?));
            if let Shape::G(g) = a {
                return split_g(g, o, n);
            }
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
        "filletLinear" => {
            // Per edge: a point on it, a point next to one end, the radii at that end and at the other.
            let g = as_g(s(t.int()?)?)?.ok_or_else(|| Fail::Unsupported("fillet with a changing radius".into()))?;
            let mut edges = Vec::new();
            for _ in 0..t.int()? {
                let (on, end, r) = (t.p3()?, t.p3()?, [t.num()?, t.num()?]);
                let e = nearest_edge(&g, on)?;
                let [a, b] = [g.edges[e].v0, g.edges[e].v1].map(|v| sub(g.verts[v].p, end));
                edges.push((e, if dot(a, a) <= dot(b, b) { r } else { [r[1], r[0]] }));
            }
            bzk::gfillet::blend_linear(&g, &edges).map(Shape::G).map_err(Fail::Unsupported)
        }
        "filletFaces" => {
            let g = as_g(s(t.int()?)?)?.ok_or_else(|| Fail::Unsupported("fillet between faces".into()))?;
            let section = blend_section(&mut t)?;
            let size = t.num()?;
            let f = bzk::gshell::pick_faces(&g, &[t.p3()?, t.p3()?]).map_err(Fail::Unsupported)?;
            bzk::gfillet::blend_faces(&g, f[0], f[1], size, section).map(Shape::G).map_err(Fail::Unsupported)
        }
        "filletWith" => {
            let g = as_g(s(t.int()?)?)?.ok_or_else(|| Fail::Unsupported("fillet with options".into()))?;
            let mut blends = Vec::new();
            for _ in 0..t.int()? {
                use bzk::gfillet::{RunBlend, Size};
                let section = blend_section(&mut t)?;
                let kind = t.word()?;
                let size = if kind == "constant" {
                    Size::Constant(t.num()?)
                } else {
                    let at = (0..t.int()?).map(|_| Ok((t.p3()?, t.num()?))).collect::<Result<Vec<_>, Fail>>()?;
                    match kind {
                        "linear" => Size::Linear(at),
                        "smooth" => Size::Smooth(at),
                        x => return Err(Fail::Error(format!("unknown size {x}"))),
                    }
                };
                let edges = (0..t.int()?).map(|_| t.p3().map_err(Fail::from).and_then(|p| nearest_edge(&g, p))).collect::<Result<Vec<_>, _>>()?;
                blends.push(RunBlend { edges, size, section });
            }
            bzk::gfillet::blend_with(&g, &blends).map(Shape::G).map_err(Fail::Unsupported)
        }
        "draft" => {
            let g = as_g(s(t.int()?)?)?.ok_or_else(|| Fail::Unsupported("draft".into()))?;
            let (angle, pull, origin) = (t.num()?, unit(t.p3()?), t.p3()?);
            let picks: Vec<_> = (0..t.int()?).map(|_| t.p3()).collect::<Result<_, _>>()?;
            let ids = bzk::gshell::pick_faces(&g, &picks).map_err(Fail::Unsupported)?;
            let change = bzk::gplane::Change::Draft(pull, dot(pull, origin), angle);
            // Boxes and the like the short way, any other solid by its surfaces.
            bzk::gplane::edit(&g, &ids, change)
                .or_else(|_| bzk::gedit::edit(&g, &ids, bzk::gedit::Edit::Draft(pull, dot(pull, origin), angle)))
                .map(Shape::G)
                .map_err(Fail::Unsupported)
        }
        "shell" | "offsetFaces" | "pullFaces" | "removeFaces" => {
            let a = s(t.int()?)?;
            let amount = if op == "removeFaces" { 0.0 } else { t.num()? };
            let n = t.int()?;
            let picks: Vec<P3> = (0..n).map(|_| t.p3()).collect::<Result<_, _>>()?;
            match face_op(a, &picks, op, amount) {
                Err(Fail::Unsupported(why)) if !matches!((a, op), (Shape::G(_), "shell")) => {
                    let Some(g) = as_g(a)? else { return Err(Fail::Unsupported(why)) };
                    let faces = bzk::gshell::pick_faces(&g, &picks).map_err(|e| if e.contains("ambiguous") { Fail::Error("ambiguous pick".into()) } else { Fail::Unsupported(e) })?;
                    match op {
                        "shell" => bzk::gshell::shell(&g, &faces, amount),
                        "pullFaces" => bzk::gedit::pull(&g, &faces, amount),
                        "offsetFaces" => bzk::gedit::edit(&g, &faces, bzk::gedit::Edit::Offset(amount)),
                        _ => bzk::gedit::remove(&g, &faces),
                    }
                    .map(Shape::G)
                    .map_err(Fail::Unsupported)
                }
                r => r,
            }
        }
        "sheet" => {
            // The picked faces alone.
            let g = as_g(s(t.int()?)?)?.ok_or_else(|| Fail::Unsupported("sheet".into()))?;
            let picks: Vec<P3> = (0..t.int()?).map(|_| t.p3()).collect::<Result<_, _>>()?;
            let faces = bzk::gshell::pick_faces(&g, &picks).map_err(Fail::Unsupported)?;
            Ok(Shape::G(bzk::gsheet::sheet(&g, &faces)))
        }
        "sheetRoundtrip" => {
            let g = as_g(s(t.int()?)?)?.ok_or_else(|| Fail::Unsupported("sheet".into()))?;
            let text = bzk::gsheet::to_step(&g).map_err(Fail::Unsupported)?;
            if let Ok(p) = std::env::var("BZK_DUMP_STEP") {
                let _ = std::fs::write(p, &text);
            }
            bzk::gsheet::from_step(text.as_bytes()).map(Shape::G).map_err(|e| Fail::Error(format!("re-import: {e}")))
        }
        "fill" => {
            // A point on each edge of the run, one on each face to go on in smoothly.
            let g = as_g(s(t.int()?)?)?.ok_or_else(|| Fail::Unsupported("fill".into()))?;
            let edges = (0..t.int()?).map(|_| nearest_edge(&g, t.p3()?)).collect::<Result<Vec<_>, _>>()?;
            let picks: Vec<P3> = (0..t.int()?).map(|_| t.p3()).collect::<Result<_, _>>()?;
            let faces = bzk::gshell::pick_faces(&g, &picks).map_err(Fail::Unsupported)?;
            bzk::gsheet::fill(&g, &edges, &faces).map(Shape::G).map_err(Fail::Unsupported)
        }
        "sew" => {
            let tol = t.num()?;
            let parts = (0..t.int()?).map(|_| as_g(s(t.int()?)?)?.ok_or_else(|| Fail::Unsupported("sew".into()))).collect::<Result<Vec<_>, _>>()?;
            bzk::gsheet::sew(&parts.iter().collect::<Vec<_>>(), tol).map(Shape::G).map_err(Fail::Unsupported)
        }
        "thicken" => {
            // From one distance to another along the outward normals of the picked faces.
            let g = as_g(s(t.int()?)?)?.ok_or_else(|| Fail::Unsupported("thicken".into()))?;
            let (from, to) = (t.num()?, t.num()?);
            let picks: Vec<P3> = (0..t.int()?).map(|_| t.p3()).collect::<Result<_, _>>()?;
            let faces = bzk::gshell::pick_faces(&g, &picks).map_err(Fail::Unsupported)?;
            bzk::gsheet::thicken(&g, &faces, from, to).map(Shape::G).map_err(Fail::Unsupported)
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
            let eps = 1e-9 * (1.0 + rmax.abs());
            if r.iter().flatten().flatten().any(|g| least_r(g) < -eps) {
                return Err(Fail::Unsupported("profile crosses the axis".into()));
            }
            // Holes are hollows, and an outline that meets the axis in single points needs a corner
            // for each of its sides: both are solids of their own kind.
            let on = |g: &Seg| matches!(g, Seg::Line { a, b } if a[0].abs() <= eps && b[0].abs() <= eps);
            let point = |l: &[Seg]| (0..l.len()).any(|i| {
                let (g, next) = (&l[i], &l[(i + 1) % l.len()]);
                let inner = least_r(g) <= eps && g.a()[0] > eps && g.b()[0] > eps;
                inner || (g.b()[0] <= eps && !on(g) && !on(next))
            });
            if r.iter().any(|part| part.len() > 1) || r.iter().flatten().any(|l| point(l)) {
                return Err(Fail::Unsupported("revolve of a holed outline or one that meets the axis in a point".into()));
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
            if dot(sub(w(*a), o), unit(n)).abs() > 1e-9 * (1.0 + len) {
                return Err(Fail::Unsupported("sweep path starting off the profile's plane".into()));
            }
            let c = dot(unit(d), n);
            if (c.abs() - 1.0).abs() > 1e-12 {
                return Err(Fail::Unsupported("sweep oblique to the profile".into()));
            }
            Ok(Shape::Prism(Prism::new(o, xd, n, region, 0.0, c.signum() * len)))
        }
        other => Err(Fail::Unsupported(other.to_string())),
    }
}

/// The least first coordinate on a segment (its radius in a meridian plane).
fn least_r(g: &Seg) -> f64 {
    let ends = g.a()[0].min(g.b()[0]);
    let Seg::Arc { c, r, a, b, ccw } = *g else { return ends };
    if a == b {
        return c[0] - r;
    }
    let turn = |p: [f64; 2], q: [f64; 2]| {
        let t = (q[1] - c[1]).atan2(q[0] - c[0]) - (p[1] - c[1]).atan2(p[0] - c[0]);
        t.rem_euclid(std::f64::consts::TAU)
    };
    let (from, to) = if ccw { (a, b) } else { (b, a) };
    let left = [c[0] - r, c[1]];
    if turn(from, left) <= turn(from, to) { left[0] } else { ends }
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

/// Recover the complete circular rims of a planar extrusion with through holes.
fn drilled_prism(p: &Prism) -> Option<bzk::gbrep::GBrep> {
    let [sl] = p.slabs.as_slice() else { return None };
    let [region] = sl.r.as_slice() else { return None };
    let (outer, holes) = region.split_first()?;
    if holes.is_empty() || outer.iter().any(Seg::is_arc) { return None }
    let h = sl.z1 - sl.z0;
    let base = add(p.o, mul(p.z, sl.z0));
    let point = |uv: [f64; 2]| add(base, add(mul(p.x, uv[0]), mul(p.y, uv[1])));
    let path = outer.iter().map(|e| point(e.a())).collect();
    let mut g = bzk::gprim::from_poly(&extrude(&[path], mul(p.z, h)));
    for hole in holes {
        let [Seg::Arc { c, r, a, b, .. }] = hole.as_slice() else { return None };
        if a != b || *r <= 0.0 { return None }
        // The region already contains the cut. Attach its wall directly
        // and keep the circle's start as the seam. The two planar faces
        // of poly::extrude are the bottom and top, in that order.
        let radial = sub(point(*a), point(*c));
        let mut wall = bzk::gprim::cylinder_brep(point(*c), p.z, unit(radial), *r, h);
        wall.faces.truncate(1);
        wall.faces[0].rev = true;
        wall.shells.clear();
        wall.solids.clear();
        let (e, f) = (g.edges.len(), g.faces.len());
        g = bzk::gprim::merge(&g, &wall);
        g.faces[0].wires.push(vec![(e, true)]);
        g.faces[1].wires.push(vec![(e + 1, false)]);
        g.shells[0].push(f);
    }
    Some(g)
}

/// Fillet or chamfer of edges that are corners of a 2D section: edges along a prism's axis, or
/// circular edges of a solid of revolution.
fn corner_op(a: &Shape, picks: &[P3], fillet: bool, size: f64) -> Result<Shape, Fail> {
    match corner_short(a, picks, fillet, size) {
        // What the short way for prisms does not do, the general one may. Too big for it may still go (a
        // face beside the edge that is narrower than the blend); what then is too big stays an error.
        Err(e) if !matches!(a, Shape::G(_)) && !matches!(&e, Fail::Error(why) if why.contains("ambiguous")) => match as_g(a)? {
            Some(g) => corner_short(&Shape::G(g), picks, fillet, size).map_err(|x| if matches!(e, Fail::Error(_)) { e } else { x }),
            None => Err(e),
        },
        r => r,
    }
}

/// The nearest edge to a point (by distance to sampled points of its curve). Where a face closes
/// on itself (a seam) there is no edge to pick, and where it starts is each kernel's own choice.
fn nearest_edge(g: &bzk::gbrep::GBrep, p: P3) -> Result<usize, Fail> {
    let mut cands: Vec<(f64, usize)> = Vec::new();
    let mut seam = vec![false; g.edges.len()];
    for f in &g.faces {
        let mut used: Vec<usize> = f.wires.iter().flatten().map(|u| u.0).collect();
        used.sort_unstable();
        used.windows(2).filter(|w| w[0] == w[1]).for_each(|w| seam[w[0]] = true);
    }
    for (i, e) in g.edges.iter().enumerate() {
        let Some(c) = &e.curve else { continue };
        if seam[i] {
            continue;
        }
        let mut d = f64::INFINITY;
        for k in 0..=64 {
            let t = e.t0 + (e.t1 - e.t0) * k as f64 / 64.0;
            d = d.min(dot(sub(c.at(t), p), sub(c.at(t), p)).sqrt());
        }
        let t = c.project(p, None).clamp(e.t0.min(e.t1), e.t0.max(e.t1));
        d = d.min(dot(sub(c.at(t), p), sub(c.at(t), p)).sqrt());
        cands.push((d, i));
    }
    nearest(cands)
}

fn corner_short(a: &Shape, picks: &[P3], fillet: bool, size: f64) -> Result<Shape, Fail> {
    match a {
        Shape::G(g) => {
            let ids = picks.iter().map(|p| nearest_edge(g, *p)).collect::<Result<Vec<_>, _>>()?;
            bzk::gfillet::blend(g, &ids, size, fillet).map(Shape::G).map_err(Fail::Unsupported)
        }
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
                if std::env::var_os("BZK_NO_CORNER").is_none() {
                    return corner_short(&Shape::G(bzk::gprim::from_poly(sol)), picks, fillet, size);
                }
                return Err(Fail::Unsupported("fillet of edges in several directions".into()));
            }
            let frame = Prism { o: [0.0; 3], x: perp(d), y: cross(d, perp(d)), z: d, slabs: vec![] };
            match Prism::from_poly(sol, &frame)? {
                Some(p) => corner_short(&Shape::Prism(p), picks, fillet, size),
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
                            return corner_short(&Shape::Lathe(l), picks, fillet, size);
                        }
                        if let Some(g) = drilled_prism(p) {
                            return corner_short(&Shape::G(g), picks, fillet, size);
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

#[derive(Clone, Copy, Debug)]
enum PFace {
    Cap { slab: usize, top: bool },
    Wall { slab: usize, sh: usize, lp: usize, sg: usize },
}

fn pick_prism_face(p: &Prism, q: P3) -> Result<PFace, Fail> {
    let d = sub(q, p.o);
    let (u, v, w) = (dot(d, p.x), dot(d, p.y), dot(d, p.z));
    let mut cands: Vec<(f64, PFace)> = Vec::new();
    for (si, sl) in p.slabs.iter().enumerate() {
        let edge = sl.r.iter().flatten().flatten().map(|g| seg_dist2([u, v], g)).fold(f64::INFINITY, f64::min);
        let inside = geom2::inside(&sl.r, [u, v]);
        for (z, top) in [(sl.z0, false), (sl.z1, true)] {
            let below_or_above = if top { si + 1 < p.slabs.len() && p.slabs[si + 1].z0 == sl.z1 } else { si > 0 && p.slabs[si - 1].z1 == sl.z0 };
            if below_or_above {
                continue; // a level inside the stack: not simply this cap
            }
            let dz = w - z;
            let dd = if inside { dz.abs() } else { (edge * edge + dz * dz).sqrt() };
            cands.push((dd, PFace::Cap { slab: si, top }));
        }
        let dz = if w < sl.z0 { sl.z0 - w } else if w > sl.z1 { w - sl.z1 } else { 0.0 };
        for (shi, sh) in sl.r.iter().enumerate() {
            for (li, l) in sh.iter().enumerate() {
                for (gi, g) in l.iter().enumerate() {
                    let e = seg_dist2([u, v], g);
                    cands.push(((e * e + dz * dz).sqrt(), PFace::Wall { slab: si, sh: shi, lp: li, sg: gi }));
                }
            }
        }
    }
    nearest(cands)
}

/// A planar solid as a prism along the normal of the face nearest to q.
fn poly_prism_for_face(sol: &Solid, q: P3) -> Result<Option<Prism>, Fail> {
    let mut cands: Vec<(f64, P3)> = Vec::new();
    for f in &sol.faces {
        cands.push(((dot(f.n, q) + f.d).abs(), f.n));
    }
    cands.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n = cands[0].1;
    let frame = Prism { o: [0.0; 3], x: perp(n), y: cross(n, perp(n)), z: n, slabs: vec![] };
    Ok(Prism::from_poly(sol, &frame)?)
}

/// Shell (open faces), offset faces, remove faces: as 2D edits of a prism.
fn face_op(a: &Shape, picks: &[P3], op: &str, amount: f64) -> Result<Shape, Fail> {
    if let (Shape::G(g), "shell") = (a, op) {
        let faces = bzk::gshell::pick_faces(g, picks).map_err(|e| if e.contains("ambiguous") { Fail::Error("ambiguous pick".into()) } else { Fail::Unsupported(e) })?;
        return bzk::gshell::shell(g, &faces, amount).map(Shape::G).map_err(Fail::Unsupported);
    }
    let p = match a {
        Shape::Prism(p) => p.clone(),
        Shape::Poly(sol) => match poly_prism_for_face(sol, picks[0])? {
            Some(p) => p,
            None => return Err(Fail::Unsupported(op.to_string())),
        },
        _ => return Err(Fail::Unsupported(op.to_string())),
    };
    let tol = 1e-9 * (1.0 + dot(p.o, p.o).sqrt()) + 5e-8;
    let faces: Vec<PFace> = picks.iter().map(|q| pick_prism_face(&p, *q)).collect::<Result<_, _>>()?;
    let mut out = p.clone();
    match (op, faces.as_slice()) {
        ("shell", [PFace::Cap { slab, top }]) if p.slabs.len() == 1 && amount > 0.0 => {
            let sl = &p.slabs[*slab];
            let inner = geom2::erode(&sl.r, amount)?;
            let wall = geom2::boolean(&sl.r, &inner, Rule::Difference)?;
            if sl.z1 - sl.z0 <= amount {
                return Err(Fail::Error("shell: thicker than the solid".into()));
            }
            out.slabs = if *top {
                vec![Slab { z0: sl.z0, z1: sl.z0 + amount, r: sl.r.clone() }, Slab { z0: sl.z0 + amount, z1: sl.z1, r: wall }]
            } else {
                vec![Slab { z0: sl.z0, z1: sl.z1 - amount, r: wall }, Slab { z0: sl.z1 - amount, z1: sl.z1, r: sl.r.clone() }]
            };
        }
        ("offsetFaces", [PFace::Cap { slab, top }]) if p.slabs.len() == 1 => {
            let sl = &mut out.slabs[*slab];
            if *top { sl.z1 += amount } else { sl.z0 -= amount }
            if sl.z1 - sl.z0 <= tol {
                return Err(Fail::Error("offset: solid vanishes".into()));
            }
        }
        ("offsetFaces", [PFace::Wall { slab, sh, lp, sg }]) if p.slabs.len() == 1 => {
            let l = &mut out.slabs[*slab].r[*sh][*lp];
            match l[*sg] {
                Seg::Arc { c, r, a, b, ccw } if a == b => {
                    let nr = if ccw { r + amount } else { r - amount };
                    if nr <= tol {
                        return Err(Fail::Error("offset: circle vanishes".into()));
                    }
                    let q = [c[0] + nr, c[1]];
                    l[*sg] = Seg::Arc { c, r: nr, a: q, b: q, ccw };
                }
                Seg::Line { a, b } => {
                    let n = l.len();
                    let (Seg::Line { a: pa, .. }, Seg::Line { b: nb, .. }) = (l[(*sg + n - 1) % n], l[(*sg + 1) % n]) else {
                        return Err(Fail::Unsupported("offset of a wall next to a curve".into()));
                    };
                    let d = { let x = [b[0] - a[0], b[1] - a[1]]; let m = (x[0] * x[0] + x[1] * x[1]).sqrt(); [x[0] / m, x[1] / m] };
                    let out_n = [d[1], -d[0]];
                    let (a2, b2) = ([a[0] + out_n[0] * amount, a[1] + out_n[1] * amount], [b[0] + out_n[0] * amount, b[1] + out_n[1] * amount]);
                    let meet = |p1: [f64; 2], q1: [f64; 2], p2: [f64; 2], q2: [f64; 2]| -> Option<[f64; 2]> {
                        let (d1, d2) = ([q1[0] - p1[0], q1[1] - p1[1]], [q2[0] - p2[0], q2[1] - p2[1]]);
                        let den = d1[0] * d2[1] - d1[1] * d2[0];
                        if den.abs() < 1e-12 { return None; }
                        let s = ((p2[0] - p1[0]) * d2[1] - (p2[1] - p1[1]) * d2[0]) / den;
                        Some([p1[0] + d1[0] * s, p1[1] + d1[1] * s])
                    };
                    let na = meet(pa, a, a2, b2).ok_or_else(|| Fail::Unsupported("offset".into()))?;
                    let nb2 = meet(a2, b2, b, nb).ok_or_else(|| Fail::Unsupported("offset".into()))?;
                    l[(*sg + n - 1) % n] = Seg::Line { a: pa, b: na };
                    l[*sg] = Seg::Line { a: na, b: nb2 };
                    l[(*sg + 1) % n] = Seg::Line { a: nb2, b: nb };
                }
                _ => return Err(Fail::Unsupported("offset of a partial arc".into())),
            }
        }
        ("removeFaces", [PFace::Wall { slab, sh, lp, sg }]) => {
            let l = p.slabs[*slab].r[*sh][*lp].clone();
            let n = l.len();
            if *lp > 0 {
                // A hole: remove its loop wherever the same loop is.
                for s2 in out.slabs.iter_mut() {
                    for shape in s2.r.iter_mut() {
                        shape.retain(|x| !(x.len() == l.len() && x.iter().zip(&l).all(|(g, h)| (g.a()[0] - h.a()[0]).abs() <= tol && (g.a()[1] - h.a()[1]).abs() <= tol)));
                    }
                }
            } else if let (Seg::Arc { .. }, Seg::Line { a: pa, b: pb }, Seg::Line { a: qa, b: qb }) = (l[*sg], l[(*sg + n - 1) % n], l[(*sg + 1) % n]) {
                // A round between two lines: extend the lines to their corner.
                let (d1, d2) = ([pb[0] - pa[0], pb[1] - pa[1]], [qb[0] - qa[0], qb[1] - qa[1]]);
                let den = d1[0] * d2[1] - d1[1] * d2[0];
                if den.abs() < 1e-12 {
                    return Err(Fail::Unsupported("remove".into()));
                }
                let s = ((qa[0] - pa[0]) * d2[1] - (qa[1] - pa[1]) * d2[0]) / den;
                let c = [pa[0] + d1[0] * s, pa[1] + d1[1] * s];
                let lref = &mut out.slabs[*slab].r[*sh][*lp];
                lref[(*sg + n - 1) % n] = Seg::Line { a: pa, b: c };
                lref[(*sg + 1) % n] = Seg::Line { a: c, b: qb };
                lref.remove(*sg);
            } else {
                return Err(Fail::Unsupported("remove".into()));
            }
        }
        _ => return Err(Fail::Unsupported(format!("{op} of these faces"))),
    }
    Ok(Shape::Prism(out))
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
    let _ = CORPUS.set(args.get(1).cloned().unwrap_or_else(|| ".".into()));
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
                    let s = run_step(steps[i], &shapes).map_err(|e| refused_at(t0, e))?;
                    shapes.push(s);
                }
                result = Some(output(&shapes[last]).map_err(Fail::Error)?);
            } else {
                let s = run_step(steps[last], &shapes).map_err(|e| refused_at(t0, e))?;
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
            if std::env::var_os("BZK_PRINT_VOL").is_some() {
                if let Out::G(g) = &b {
                    let t = std::time::Instant::now();
                    let v = bzk::gmass::volume_with_scale(g).or_else(|| bzk::gmass::props(g).map(|p| (p.volume, 0.0)));
                    eprintln!("gmass volume {:?} in {:.3} ms", v, t.elapsed().as_secs_f64() * 1e3);
                }
            }
            std::fs::write(&brep_path, b.to_occt()).unwrap();
            if let (Some(mp), Some(m)) = (args.get(3), MESH.with(|x| x.borrow_mut().take())) {
                let mut buf: Vec<u8> = Vec::with_capacity(8 + 12 * m.pos.len() + 4 * m.idx.len());
                buf.extend_from_slice(&((3 * m.pos.len()) as u32).to_le_bytes());
                buf.extend_from_slice(&(m.idx.len() as u32).to_le_bytes());
                for p in &m.pos {
                    for c in p {
                        buf.extend_from_slice(&(*c as f32).to_le_bytes());
                    }
                }
                for i in &m.idx {
                    buf.extend_from_slice(&i.to_le_bytes());
                }
                std::fs::write(mp, buf).unwrap();
            }
            if std::env::var_os("BZK_COUNT").is_some() {
                eprintln!("count: {} grid searches, {} inversions, {} newton iterations", bzk::geom::GRID_SEARCHES.load(std::sync::atomic::Ordering::Relaxed), bzk::geom::INVERTS.load(std::sync::atomic::Ordering::Relaxed), bzk::geom::ITERS.load(std::sync::atomic::Ordering::Relaxed));
            }
            if let (Some(_), Out::G(g)) = (std::env::var_os("BZK_CHECK_PCURVES"), &b) {
                let off = bzk::gcheck::pcurves_off(g, 1e-5);
                eprintln!("pcurves off: {} of {} edges, worst {:?}", off.len(), g.edges.len(), off.iter().max_by(|a, b| a.2.total_cmp(&b.2)));
            }
            println!("ok {ms:.6} {reps}");
        }
        Err(Fail::Unsupported(m)) => {
            // The time spent on the timed step before giving up, which a caller that falls back
            // to another kernel pays on top of that kernel's time.
            if let Some(ms) = REFUSED_MS.with(|c| c.get()) {
                println!("refused {ms:.6}");
            }
            println!("unsupported {m}")
        }
        Err(Fail::Error(m)) => println!("error {m}"),
    }
}

#[test]
fn keep_the_profile_seam_when_building_a_bore() {
    let points = [[0., 0.], [8., 0.], [8., 8.], [0., 8.]];
    let outer = (0..4).map(|i| Seg::Line { a: points[i], b: points[(i+1)%4] }).collect();
    let a = [4., 6.];
    let hole = vec![Seg::Arc { c: [4., 4.], r: 2., a, b: a, ccw: false }];
    let p = Prism::new([0.; 3], [1., 0., 0.], [0., 0., 1.], vec![vec![outer, hole]], -1., 2.);
    let g = drilled_prism(&p).unwrap();
    assert!(g.verts.iter().any(|v| v.p == [4., 6., -1.]));
    assert!((bzk::gmass::volume(&g).unwrap() - 3. * (64. - 4. * std::f64::consts::PI)).abs() < 1e-7);
}

#[cfg(test)]
mod sketch_tests {
    use super::*;

    fn volume(line: &str) -> f64 {
        match run_step(line, &[]) {
            Ok(Shape::G(g)) => {
                assert_eq!(g.solids.len(), 1, "{line}");
                bzk::gmass::volume(&g).unwrap().abs()
            }
            Ok(_) => panic!("fast arm: {line}"),
            Err(_) => panic!("refused: {line}"),
        }
    }

    #[test]
    fn revolves_and_sweeps_the_fast_arms_get_wrong() {
        use std::f64::consts::PI;
        let quad = |x0: f64, y0: f64, x1: f64, y1: f64| format!("4 l {x0} {y0} {x1} {y0} l {x1} {y0} {x1} {y1} l {x1} {y1} {x0} {y1} l {x0} {y1} {x0} {y0}");
        // A ring of 4 x 4 at radius 6 with a hollow of 2 x 2: one solid.
        let v = volume(&format!("revolve P 0 0 0 0 0 1 1 0 0 2 {} {} 0 0 0 0 1 0 {} 0", quad(4., -2., 8., 2.), quad(5., -1., 7., 1.), 2.0 * PI));
        assert!((v - 2.0 * PI * 6.0 * 12.0).abs() < 1e-6, "{v}");
        // A diamond that meets the axis in one point: turned all round it touches itself there.
        let line = format!("revolve P 0 0 0 0 0 1 1 0 0 1 4 l 0 0 2 -2 l 2 -2 4 0 l 4 0 2 2 l 2 2 0 0 0 0 0 0 1 0 {} 0", 2.0 * PI);
        assert!(run_step(&line, &[]).is_err());
        // Turned by one radian it is a solid.
        let v = volume("revolve P 0 0 0 0 0 1 1 0 0 1 4 l 0 0 2 -2 l 2 -2 4 0 l 4 0 2 2 l 2 2 0 0 0 0 0 0 1 0 1 0");
        assert!((v - 16.0).abs() < 1e-6, "{v}");
        // A straight path that starts below the outline's plane.
        let v = volume(&format!("sweep P 0 0 0 0 0 1 1 0 0 1 {} P 0 0 0 0 1 0 1 0 0 1 1 l 0 3 0 -7", quad(-1., -1., 1., 1.)));
        assert!((v - 40.0).abs() < 1e-6, "{v}");
    }
}
