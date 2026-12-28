//! IGES import: trimmed surfaces (143, 144), untrimmed ones and B-rep solids (186) become the
//! same faces and edges a STEP file gives; loose faces are sewn. What does not close is refused.

use super::igesgeom::{Geo, Piece, Sheet};
use super::*;
use crate::iges;

pub(super) fn import(src: &[u8]) -> R<GBrep> {
    let _budget = crate::budget::guard();
    let file = iges::parse(src)?;
    let none = step::parse(b"DATA;ENDSEC;")?;
    let plan = plan(&file)?;
    let g = read_with(Imp::new(&none, 1.0, 1.0, 1e-7), &|im| load(im, &file, &plan)).map_err(|e| e.replace("STEP", "IGES"))?;
    sides(g)
}

/// What the file holds: shells of B-rep faces, and loose surfaces.
struct Plan {
    shells: Vec<Vec<u32>>,
    loose: Vec<u32>,
}

fn plan(file: &iges::File) -> R<Plan> {
    let geo = Geo { f: file, used: Default::default() };
    let mut shells = Vec::new();
    let mut taken = crate::fxhash::FxSet::default();
    let mut faces = |id: u32| -> R<Vec<u32>> {
        taken.insert(id);
        let e = geo.of(id, 514)?;
        (0..e.count(0)?).map(|i| {
            let f = e.at(2 * i + 1)?;
            taken.insert(f);
            Ok(f)
        }).collect()
    };
    for &id in &file.order {
        let e = geo.ent(id)?;
        match e.kind {
            186 => {
                shells.push(faces(e.at(0)?)?);
                for i in 0..e.count(2)? {
                    shells.push(faces(e.at(3 + 2 * i)?)?);
                }
            }
            150 | 152 | 154 | 156 | 158 | 160 | 162 | 164 | 168 | 180 | 182 | 184 | 430 => return Err(format!("IGES: solid entity {} unsupported", e.kind)),
            408 | 412 | 414 => return Err("IGES: repeated instances unsupported".into()),
            _ => {}
        }
        if matches!(e.kind, 186 | 514 | 510) && e.transform != 0 {
            return Err("IGES: placed topology unsupported".into());
        }
    }
    for &id in &file.order {
        if geo.ent(id)?.kind == 514 && !taken.contains(&id) {
            taken.insert(id);
            let e = geo.ent(id)?;
            let list = (0..e.count(0)?).map(|i| e.at(2 * i + 1)).collect::<R<Vec<_>>>()?;
            taken.extend(list.iter().copied());
            shells.push(list);
        }
    }
    let mut loose: Vec<u32> = file.order.iter().copied().filter(|id| matches!(file.ents[id].kind, 143 | 144 | 510) && !taken.contains(id)).collect();
    // Surfaces that nothing refers to stand for themselves.
    let mut named = crate::fxhash::FxSet::default();
    for e in file.ents.values() {
        let at: &[usize] = match e.kind {
            144 | 510 | 142 => if e.kind == 142 { &[1] } else { &[0] },
            143 => &[1],
            140 => &[4],
            _ => &[],
        };
        for &i in at {
            named.insert(e.at(i)?);
        }
    }
    loose.extend(file.order.iter().copied().filter(|id| {
        let e = &file.ents[id];
        matches!(e.kind, 114 | 118 | 120 | 122 | 128 | 140) && e.part_of == 0 && !named.contains(id)
    }));
    if shells.is_empty() && loose.is_empty() {
        return Err("IGES: no surfaces".into());
    }
    Ok(Plan { shells, loose })
}

/// Edges and vertices of B-rep solids by the list that holds them and their place in it.
#[derive(Default)]
struct Named {
    verts: FxMap<(u32, usize), usize>,
    edges: FxMap<(u32, usize), usize>,
}

fn load(im: &mut Imp<'_>, file: &iges::File, plan: &Plan) -> R<Faces> {
    let geo = Geo { f: file, used: Default::default() };
    let mut out: Faces = Vec::new();
    let mut named = Named::default();
    let mut sets: Vec<Vec<usize>> = Vec::new();
    for shell in &plan.shells {
        let from = out.len();
        for &f in shell {
            out.push(im.iges_face(&geo, &mut named, f)?);
        }
        sets.push(out[from..].iter().map(|x| x.0).collect());
    }
    let from = out.len();
    for &id in &plan.loose {
        let face = match geo.ent(id)?.kind {
            510 => im.iges_face(&geo, &mut named, id)?,
            _ => im.iges_trimmed(&geo, id)?,
        };
        out.push(face);
    }
    if out.len() > from {
        sets.push(out[from..].iter().map(|x| x.0).collect());
    }
    // The file's resolution, or what its numbers are good for at its size.
    let (lo, hi) = im.b.verts.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(l, h), v| ([0, 1, 2].map(|k| l[k].min(v.p[k])), [0, 1, 2].map(|k| h[k].max(v.p[k]))));
    let size = dist(lo, hi);
    if !size.is_finite() {
        return Err("IGES: no extent".into());
    }
    let most = file.tol.unwrap_or(0.0).min(1e-3 * size).max(1e-5 * size);
    for set in sets {
        let shells = sew::sew(&mut im.b, &set, most)?;
        for &f in &set {
            im.settle(f);
        }
        for shell in shells {
            sew::orient(&mut im.b, &shell)?;
            im.b.shells.push(shell);
            let s = im.b.shells.len() - 1;
            im.b.solids.push(vec![s]);
        }
    }
    // Found before the edges have their final form; computed anew.
    im.pcs.clear();
    im.vuv.clear();
    Ok(out)
}

impl Imp<'_> {
    fn new_vertex(&mut self, p: P3) -> usize {
        self.b.verts.push(GVert { p, tol: 1e-7 });
        self.b.verts.len() - 1
    }

    fn new_face(&mut self, s: &Sheet, mut wires: Vec<Vec<(usize, bool)>>) -> usize {
        if !s.same {
            for w in &mut wires {
                w.reverse();
                w.iter_mut().for_each(|u| u.1 = !u.1);
            }
        }
        self.b.faces.push(GFace { surf: s.surf.clone(), rev: false, wires: wires.into(), tol: 1e-7, tag: 0 });
        self.b.faces.len() - 1
    }

    /// A loop of new edges through the pieces, each run in the direction that continues the loop.
    fn loop_of(&mut self, pieces: Vec<Piece>, gap: f64) -> R<Vec<(usize, bool)>> {
        let ps: Vec<Piece> = pieces.into_iter().filter(|p| p.length() > 1e-9).collect();
        let n = ps.len();
        if n == 0 {
            return Err("IGES: boundary without length".into());
        }
        let ends = |i: usize, fw: bool| if fw { (ps[i].start(), ps[i].end()) } else { (ps[i].end(), ps[i].start()) };
        let mut fw = vec![true; n];
        if n > 1 {
            // The first piece leaves at the end nearer to the second.
            let near = |p: P3| dist(p, ends(1, true).0).min(dist(p, ends(1, true).1));
            fw[0] = near(ends(0, true).1) <= near(ends(0, true).0) + gap;
            for i in 1..n {
                let p = ends(i - 1, fw[i - 1]).1;
                fw[i] = dist(p, ends(i, true).0) <= dist(p, ends(i, true).1) + gap;
            }
        }
        let mut vs = Vec::with_capacity(n);
        for i in 0..n {
            let (p, q) = (ends((i + n - 1) % n, fw[(i + n - 1) % n]).1, ends(i, fw[i]).0);
            if dist(p, q) > gap {
                return Err(format!("IGES: boundary with a gap ({:e})", dist(p, q)));
            }
            vs.push(self.new_vertex(mul(add(p, q), 0.5)));
        }
        let mut out = Vec::with_capacity(n);
        for (i, p) in ps.into_iter().enumerate() {
            let (a, b) = (vs[i], vs[(i + 1) % n]);
            let (v0, v1) = if fw[i] { (a, b) } else { (b, a) };
            let tol = dist(p.start(), self.b.verts[v0].p).max(dist(p.end(), self.b.verts[v1].p)).max(1e-7);
            self.b.edges.push(GEdge { curve: Some(p.c), t0: p.t0, t1: p.t1, v0, v1, tol, pcs: Vec::new().into() });
            out.push((self.b.edges.len() - 1, fw[i]));
        }
        Ok(out)
    }

    fn iges_trimmed(&mut self, geo: &Geo, id: u32) -> R<(usize, Vec<usize>)> {
        let e = geo.ent(id)?;
        let gap = 10.0 * geo.f.tol.unwrap_or(0.0).max(1e-3);
        let mut wires = Vec::new();
        let sheet;
        match e.kind {
            144 => {
                sheet = geo.sheet(e.at(0)?, 0)?;
                if e.int(1)? == 0 {
                    wires.push(self.loop_of(border(&sheet)?, gap)?);
                }
                let own = e.int(1)? != 0;
                for i in (usize::from(!own)..=e.count(2)?).map(|i| 3 + i) {
                    let c = geo.of(e.at(i)?, 142)?;
                    let pieces = if c.at(3)? != 0 { geo.boundary(c.at(3)?)? } else { geo.lifted(&sheet, c.at(2)?)? };
                    wires.push(self.loop_of(pieces, gap)?);
                }
            }
            143 => {
                sheet = geo.sheet(e.at(1)?, 0)?;
                for i in 0..e.count(2)? {
                    let c = geo.of(e.at(3 + i)?, 141)?;
                    let mut pieces = Vec::new();
                    let mut at = 4;
                    for _ in 0..c.count(3)? {
                        let mut ps = geo.boundary(c.at(at)?)?;
                        if c.int(at + 1)? == 2 {
                            ps.reverse();
                        }
                        pieces.extend(ps);
                        at += 3 + c.count(at + 2)?;
                    }
                    wires.push(self.loop_of(pieces, gap)?);
                }
            }
            _ => {
                sheet = geo.sheet(id, 0)?;
                wires.push(self.loop_of(border(&sheet)?, gap)?);
            }
        }
        Ok((self.new_face(&sheet, wires), Vec::new()))
    }

    /// A face of a B-rep solid (510): its loops (508) name edges (504) and vertices (502) in lists.
    fn iges_face(&mut self, geo: &Geo, named: &mut Named, id: u32) -> R<(usize, Vec<usize>)> {
        let e = geo.of(id, 510)?;
        let sheet = geo.sheet(e.at(0)?, 0)?;
        let (mut wires, mut points) = (Vec::new(), Vec::new());
        for i in 0..e.count(1)? {
            let l = geo.of(e.at(3 + i)?, 508)?;
            let mut wire = Vec::new();
            let mut at = 1;
            for _ in 0..l.count(0)? {
                let (list, place) = (l.at(at + 1)?, l.count(at + 2).or_else(|_| l.int(at + 2).map(|x| x.max(0) as usize))?);
                if l.int(at)? == 1 {
                    points.push(self.iges_vertex(geo, named, list, place)?);
                } else {
                    let fw = l.int(at + 3)? == 1;
                    wire.push((self.iges_edge(geo, named, list, place)?, fw));
                }
                at += 5 + 2 * l.count(at + 4)?;
            }
            if !wire.is_empty() {
                wires.push(wire);
            }
        }
        Ok((self.new_face(&sheet, wires), points))
    }

    fn iges_vertex(&mut self, geo: &Geo, named: &mut Named, list: u32, place: usize) -> R<usize> {
        if let Some(&v) = named.verts.get(&(list, place)) {
            return Ok(v);
        }
        let e = geo.of(list, 502)?;
        if place == 0 {
            return Err("IGES: vertex 0 of a list".into());
        }
        let v = self.new_vertex(mul(e.p3(3 * place - 2)?, geo.f.unit));
        named.verts.insert((list, place), v);
        Ok(v)
    }

    fn iges_edge(&mut self, geo: &Geo, named: &mut Named, list: u32, place: usize) -> R<usize> {
        if let Some(&x) = named.edges.get(&(list, place)) {
            return Ok(x);
        }
        let e = geo.of(list, 504)?;
        if place == 0 {
            return Err("IGES: edge 0 of a list".into());
        }
        let i = 5 * place - 4;
        let nth = |k: usize| -> R<usize> { usize::try_from(e.int(k)?).map_err(|_| "IGES: wrong list index".to_string()) };
        let v0 = self.iges_vertex(geo, named, e.at(i + 1)?, nth(i + 2)?)?;
        let v1 = self.iges_vertex(geo, named, e.at(i + 3)?, nth(i + 4)?)?;
        let mut ps = geo.boundary(e.at(i)?)?;
        if ps.len() != 1 {
            return Err("IGES: edge on several curves unsupported".into());
        }
        let p = ps.remove(0);
        let miss = dist(p.start(), self.b.verts[v0].p).max(dist(p.end(), self.b.verts[v1].p));
        let x = if miss <= 1e-3 {
            self.b.edges.push(GEdge { curve: Some(p.c), t0: p.t0, t1: p.t1, v0, v1, tol: miss.max(1e-7), pcs: Vec::new().into() });
            self.b.edges.len() - 1
        } else {
            self.edge_between(p.c, v0, v1, list)?
        };
        named.edges.insert((list, place), x);
        Ok(x)
    }

    /// Turns the loops of a face so that it lies on their left in the surface's parameters, where
    /// that can be told: IGES does not say how the loops of a trimmed surface run. Where a face
    /// can lie on either side (a cap of a sphere) the loop stays as the file has it.
    fn settle(&mut self, f: usize) {
        let given = self.b.faces[f].wires.to_vec();
        let surf = self.b.faces[f].surf.clone();
        let mut wires = given.clone();
        if surf.uperiod().is_some() || surf.vperiod().is_some() {
            wires = drop_seams(wires);
        }
        // Per loop: how it winds, and its mean place across that.
        let mut round: Vec<(usize, i64, f64)> = Vec::new();
        let mut flat: Vec<(usize, f64)> = Vec::new();
        for (i, w) in wires.iter().enumerate() {
            if let Surface::Plane(a) = &surf {
                flat.push((i, self.flat_area(a, w)));
                continue;
            }
            let (sh, wind, gap) = self.chain(f, w);
            if gap > 1e-2 {
                return;
            }
            match wind {
                [0, 0] => flat.push((i, self.wire_area(f, w))),
                [n, 0] | [0, n] => {
                    let across = if wind[0] != 0 { 1 } else { 0 };
                    let at: f64 = w.iter().zip(&sh).map(|(&(e, _), s)| {
                        let pc = self.base_pc(e, f).0.clone();
                        let ed = &self.b.edges[e];
                        pc.at(0.5 * (ed.t0 + ed.t1))[across] + s[across]
                    }).sum::<f64>() / w.len() as f64;
                    // With the face above it a loop runs up in u; with the face on its lower side
                    // it runs up in v.
                    round.push((i, if across == 1 { n } else { -n }, at));
                }
                _ => return,
            }
        }
        let mut turn = vec![false; wires.len()];
        let across = if surf.uperiod().is_some() { surf.vperiod() } else { surf.uperiod() };
        let mut lower: Option<bool> = None;
        match round.as_slice() {
            [] => {}
            [a, b] if across.is_none() => {
                let (lo, hi) = if a.2 < b.2 { (a, b) } else { (b, a) };
                turn[lo.0] = lo.1 < 0;
                turn[hi.0] = hi.1 > 0;
                lower = Some(turn[lo.0]);
            }
            [a] if across.is_none() => {
                let dir = if surf.uperiod().is_some() { 0 } else { 1 };
                let (up, down) = (self.pole(f, dir, a.2, true, &[]).is_some(), self.pole(f, dir, a.2, false, &[]).is_some());
                if up != down {
                    turn[a.0] = (a.1 > 0) != up;
                }
                lower = Some(turn[a.0]);
            }
            _ => {}
        }
        // Without a loop round the surface the largest bounds the face, the others are holes. On a
        // closed surface a face may be the rest: one loop alone tells nothing there.
        let both = surf.uperiod().is_some() && (surf.vperiod().is_some() || matches!(surf, Surface::Sphere(..)));
        let outer = if round.is_empty() { flat.iter().max_by(|a, b| a.1.abs().total_cmp(&b.1.abs())).map(|x| x.0) } else { None };
        if !(both && round.is_empty()) {
            for &(i, a) in &flat {
                turn[i] = (a < 0.0) == (Some(i) == outer);
            }
        }
        let same = given.len() == wires.len() && given.iter().zip(&wires).all(|(a, b)| a.len() == b.len());
        let back = |w: &mut Vec<(usize, bool)>| {
            w.reverse();
            w.iter_mut().for_each(|u| u.1 = !u.1);
        };
        if !same && turn.iter().any(|&t| t != turn[0]) {
            // Two rings joined by a seam, of which the file does not say which way each runs:
            // turned one by one, the reader sets the seam anew.
            for (w, _) in wires.iter_mut().zip(&turn).filter(|x| *x.1) {
                back(w);
            }
            self.b.faces[f].wires = wires.into();
        } else if same {
            for (w, _) in self.b.faces[f].wires.iter_mut().zip(&turn).filter(|x| *x.1) {
                back(w);
            }
        } else if outer.map(|i| turn[i]).or(lower) == Some(true) {
            // Loops joined by a seam turn together.
            self.b.faces[f].wires.iter_mut().for_each(back);
        }
    }
}

/// The natural bounds of a surface as pieces, counter-clockwise in the parameters of `raw`, then
/// as the file's normal asks for.
fn border(s: &Sheet) -> R<Vec<Piece>> {
    let [u, v] = s.dom.ok_or("IGES: surface without bounds")?;
    let piece = |c: Curve, t: P2| Piece { c, t0: t[0], t1: t[1], own: (t[0], t[1]) };
    let line = |a: P3, b: P3| piece(Curve::Line { p: a, d: if dist(a, b) > 0.0 { unit(sub(b, a)) } else { [1.0, 0.0, 0.0] } }, [0.0, dist(a, b)]);
    let out = match &s.raw {
        Surface::Nurbs(n) => {
            let whole = |k: &Knots, d: P2| { let (a, b) = k.domain(); (d[0] - a).abs() + (d[1] - b).abs() < 1e-9 * (b - a) };
            if !whole(&n.ku, u) || !whole(&n.kv, v) {
                return Err("IGES: untrimmed part of a spline surface unsupported".into());
            }
            let (nu, nv) = (n.ku.n(), n.kv.n());
            let along = |row: Vec<[f64; 4]>, k: &Knots, t: P2| piece(Curve::Nurbs(Shared::new(Nurbs { kn: k.clone(), pw: row, rational: n.rational, periodic: false, spans: SpanCache::default() })), t);
            let at_u = |i: usize| (0..nv).map(|j| n.pw[i * nv + j]).collect::<Vec<_>>();
            let at_v = |j: usize| (0..nu).map(|i| n.pw[i * nv + j]).collect::<Vec<_>>();
            [along(at_v(0), &n.ku, u), along(at_u(nu - 1), &n.kv, v), along(at_v(nv - 1), &n.ku, u), along(at_u(0), &n.kv, v)]
        }
        Surface::Extrusion(c, d) => {
            let up = |c: &Curve| c.mapped(&|p| madd(p, *d, v[1]), &|x| x);
            let at = |t: f64| (c.at(t), madd(c.at(t), *d, v[1]));
            let (a, b) = (at(u[0]), at(u[1]));
            [piece((**c).clone(), u), line(b.0, b.1), piece(up(c), u), line(a.0, a.1)]
        }
        Surface::Revolution(c, o, a) => {
            let ring = |t: f64| -> Option<Piece> {
                let Curve::Circle { ax, r } = iso(&s.raw, 1, t)? else { return None };
                Some(piece(Curve::Circle { ax, r }, u))
            };
            let turned = |t: f64| c.mapped(&|p| add(*o, rotv(sub(p, *o), *a, t)), &|x| rotv(x, *a, t));
            let flat = || line(c.at(v[0]), c.at(v[0]));
            [ring(v[0]).unwrap_or_else(flat), piece(turned(u[1]), v), ring(v[1]).unwrap_or_else(flat), piece(turned(u[0]), v)]
        }
        _ => return Err("IGES: surface without bounds".into()),
    };
    Ok(out.into_iter().map(super::igesgeom::plain).collect())
}

/// Outer shells outwards; a shell inside another one is a void of it.
fn sides(mut g: GBrep) -> R<GBrep> {
    let n = g.shells.len();
    let turn = |g: &mut GBrep, s: usize| for f in g.shells[s].clone() { g.faces[f].rev = !g.faces[f].rev; };
    let mut boxes = Vec::with_capacity(n);
    let mut meshes = Vec::with_capacity(n);
    for s in 0..n {
        let part = GBrep { shells: vec![(0..g.shells[s].len()).collect()], solids: vec![vec![0]], ..part(&g, s) };
        let (lo, hi) = (0..part.faces.len()).map(|f| crate::tess::face_box(&part, f)).fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(l, h), b| ([0, 1, 2].map(|k| l[k].min(b.0[k])), [0, 1, 2].map(|k| h[k].max(b.1[k]))));
        boxes.push((lo, hi));
        let mesh = || crate::tess::tessellate_dense(&part, 1e-3 * dist(lo, hi), 0.3).map_err(|e| format!("IGES: {e}"));
        let v = match crate::gmass::volume(&part) {
            Some(v) => v,
            None => {
                let m = mesh()?;
                m.idx.chunks_exact(3).map(|t| {
                    let [a, b, c] = [0, 1, 2].map(|k| sub(m.pos[t[k] as usize], lo));
                    dot(a, cross(b, c))
                }).sum::<f64>() / 6.0
            }
        };
        if !(v != 0.0) {
            return Err("IGES: shell without a volume".into());
        }
        if v < 0.0 {
            turn(&mut g, s);
        }
        meshes.push(if n > 1 { Some(mesh()?) } else { None });
    }
    if n < 2 {
        return Ok(g);
    }
    // How many shells a shell lies in, and the innermost of them.
    let inside = |a: usize, b: usize| -> bool {
        let ((l, h), (x, y)) = (boxes[b], boxes[a]);
        if (0..3).any(|k| x[k] < l[k] || y[k] > h[k]) {
            return false;
        }
        let Some(p) = g.shells[a].iter().flat_map(|&f| g.faces[f].wires.iter().flatten()).map(|u| g.verts[g.edges[u.0].v0].p).next() else { return false };
        let m = meshes[b].as_ref().unwrap();
        let sum: f64 = m.idx.chunks(3).map(|t| {
            let [a, b, c] = [0, 1, 2].map(|k| sub(m.pos[t[k] as usize], p));
            let (la, lb, lc) = (len(a), len(b), len(c));
            2.0 * dot(a, cross(b, c)).atan2(la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb)
        }).sum();
        sum.abs() > TAU
    };
    let around: Vec<Vec<usize>> = (0..n).map(|a| (0..n).filter(|&b| b != a && inside(a, b)).collect()).collect();
    let mut solids: Vec<Vec<usize>> = Vec::new();
    let mut of = vec![usize::MAX; n];
    for s in (0..n).filter(|&s| around[s].len() % 2 == 0) {
        of[s] = solids.len();
        solids.push(vec![s]);
    }
    for s in (0..n).filter(|&s| around[s].len() % 2 == 1) {
        let host = *around[s].iter().max_by_key(|&&b| around[b].len()).unwrap();
        if of[host] == usize::MAX {
            return Err("IGES: shells nested without order".into());
        }
        solids[of[host]].push(s);
        turn(&mut g, s);
    }
    g.solids = solids;
    Ok(g)
}

/// The faces of one shell with the edges and vertices of the whole.
fn part(g: &GBrep, s: usize) -> GBrep {
    let mut out = GBrep { verts: g.verts.clone(), edges: g.edges.clone(), faces: g.shells[s].iter().map(|&f| g.faces[f].clone()).collect(), ..GBrep::default() };
    let at: FxMap<usize, usize> = g.shells[s].iter().enumerate().map(|(i, &f)| (f, i)).collect();
    for e in &mut out.edges {
        e.pcs = e.pcs.iter().filter_map(|(f, a, b)| at.get(f).map(|&i| (i, a.clone(), b.clone()))).collect();
    }
    out
}
