//! The calls Bezier makes, with numeric arguments or file bytes and a numeric result.
//! Shapes stay here between calls and are named by id.

mod combine;
mod cubic_outline;
mod evolve;
mod facts;
mod general;
mod lines;
mod mesh;
mod moves;
mod packet;
mod rounds;
mod shaping;
mod stl;
pub mod store;

use bzk::gbool::BoolOp;
use bzk::gbrep::*;
use bzk::geom::*;
use evolve::{beside, moved, settle};
use facts::push3;
use std::rc::Rc;
use store::*;

pub struct In<'a> {
    v: &'a [f64],
    i: usize,
}

impl In<'_> {
    fn num(&mut self) -> R<f64> {
        let x = self.v.get(self.i).copied().ok_or("short call")?;
        self.i += 1;
        Ok(x)
    }
    fn count(&mut self) -> R<usize> { Ok(self.num()? as usize) }
    fn p3(&mut self) -> R<P3> { Ok([self.num()?, self.num()?, self.num()?]) }
    fn p2(&mut self) -> R<[f64; 2]> { Ok([self.num()?, self.num()?]) }
    fn list(&mut self) -> R<Vec<f64>> { (0..self.count()?).map(|_| self.num()).collect() }
    /// A direction, made a unit long.
    fn dir(&mut self) -> R<P3> {
        let v = self.p3()?;
        if !(len(v) > 1e-12 && len(v).is_finite()) {
            return Err("a direction without a length".into());
        }
        Ok(unit(v))
    }
    fn place(&mut self) -> R<P3> {
        let p = self.p3()?;
        if p.iter().all(|v| v.is_finite()) { Ok(p) } else { Err("a place that is not finite".into()) }
    }
    fn step_part(&mut self) -> R<bzk::stepout::StepPart> {
        let rgb = self.num()?;
        let colour = if rgb == -1. {
            None
        } else if (0.0..=16777215.0).contains(&rgb) && rgb.fract() == 0. {
            let [_, r, g, b] = (rgb as u32).to_be_bytes();
            Some([r, g, b])
        } else {
            return Err("invalid STEP colour".into());
        };
        let name = String::from_utf8(self.list()?.into_iter().map(|v| v as u8).collect()).map_err(|_| "invalid STEP name")?;
        Ok(bzk::stepout::StepPart { name, colour })
    }
}

/// Fits a motion to a body, refusing one that leaves the range of numbers.
/// The section of a blend: its kind and rho, which only a conic has.
fn section(i: &mut In) -> R<bzk::gfillet::Section> {
    use bzk::gfillet::Section;
    let (kind, rho) = (i.count()?, i.num()?);
    Ok(match kind {
        0 => Section::Round,
        1 => Section::Curvature,
        2 => Section::Conic(rho),
        3 => Section::Chamfer,
        _ => return Err("unknown section".into()),
    })
}

fn rigid(g: &GBrep, m: Motion) -> R<GBrep> {
    let r = g.moved(&m);
    if r.verts.iter().flat_map(|v| v.p).all(|x| x.is_finite()) { Ok(r) } else { Err("coordinate overflow".into()) }
}

fn run(op: u32, i: &mut In, out: &mut Vec<f64>) -> R<()> {
    match op {
        0 => out.push(count() as f64),
        1 | 29 | 41 | 42 | 51 => out.push(new_body(general::create(op, i)?)),
        65 => out.push(new_body(shaping::loft(i)?)),
        66 => out.push(new_body(shaping::sweep(i)?)),
        2 => {
            let kind = [BoolOp::Fuse, BoolOp::Cut, BoolOp::Common].into_iter().nth(i.count()?).ok_or("unknown boolean")?;
            let (a, b) = (body(i.num()?)?, body(i.num()?)?);
            let (merge, follow) = (i.num()? != 0.0, i.num()? != 0.0);
            settle(out, &[(&a, true), (&b, follow)], combine::combine(&a, &b, kind, merge)?);
        }
        3 => {
            let g = body(i.num()?)?;
            let by = i.place()?;
            moved(out, &g, rigid(&g, Motion { pt: &|q| add(q, by), dir: &|d| d })?);
        }
        4 | 5 | 37 | 38 => mesh::display(op, i, out)?,
        6 => {
            let g = body(i.num()?)?;
            out.push(g.faces.len() as f64);
            let ids = put_faces(&g);
            for (f, id) in ids.into_iter().enumerate() {
                out.extend([id, f64::from(g.faces[f].tag), facts::surface_kind(&g.faces[f].surf)]);
            }
        }
        7 => out.extend(body(i.num()?)?.faces.iter().map(|f| f64::from(f.tag))),
        8 => {
            let b = facts::extent(&get(i.num()?)?);
            if !b.full() {
                return Err("an empty shape".into());
            }
            push3(out, b.lo);
            push3(out, b.hi);
        }
        9 => {
            let g = body(i.num()?)?;
            let p = facts::of_all(&g)?;
            let solid = !g.solids.is_empty() && p.volume.abs() > 1e-12;
            out.extend([if solid { p.volume } else { 0.0 }, p.area]);
            push3(out, if solid { p.centre() } else { p.face_centre() });
        }
        10 => sub_shapes(get(i.num()?)?, i.count()?, out),
        11 => {
            let (g, f) = face(i.num()?)?;
            let n = facts::flat(&g, f).ok_or("that face is not flat")?;
            push3(out, facts::of_face(&g, f)?.face_centre());
            push3(out, n);
        }
        12 => {
            for id in i.list()? {
                if let Item::Edge(g, e) = get(id)? {
                    out.push(0.0);
                    push3(out, middle(&g.edges[e], &g));
                    continue;
                }
                let (g, f) = face(id)?;
                let p = facts::of_face(&g, f)?;
                out.push(p.area);
                push3(out, p.face_centre());
            }
        }
        13 => dispose(i.count()?),
        14 => {
            let target = i.num()?;
            let (fillet, size) = (i.count()? == 1, i.num()?);
            let edges = i.list()?;
            facts::cornered(&edges)?;
            if fillet {
                rounds::round(target, &edges, size, out)?;
            } else {
                general::edit(target, &edges, out, |g, e| bzk::gfillet::blend(g, e, size, false))?;
            }
        }
        64 => {
            // What would have fitted: 0 if nothing was found.
            let (what, target, size) = (i.count()?, body(i.num()?)?, i.num()?);
            let ids = i.list()?;
            let works = |x: f64| {
                general::edited(&target, &ids, |g, on| match what {
                    2 => bzk::gshell::shell(g, on, x.copysign(size)),
                    _ => bzk::gfillet::blend(g, on, x, what == 1),
                })
                .is_ok()
            };
            out.push(bzk::gfits::largest(size.abs(), 400, works).unwrap_or(0.0));
        }
        // The most degrees an outline's walls can lean over the way asked for, below the angle given.
        69 => out.push(general::leaning(i)?),
        52 => {
            let target = i.num()?;
            let (first, second) = (i.num()?, i.num()?);
            let edges = i.list()?;
            facts::cornered(&edges)?;
            general::edit(target, &edges, out, |g, e| {
                let around = sides(g);
                let on: Vec<(usize, usize)> = e.iter().map(|&e| (e, around[e][0])).collect();
                bzk::gfillet::chamfer(g, &on, first, bzk::gfillet::Other::Leg(second))
            })?;
        }
        // Blends with a section, a rho and either a size (0), or sizes at places, even (1) or smooth (2) between.
        67 => {
            use bzk::gfillet::{RunBlend, Size};
            let target = i.num()?;
            let section = section(i)?;
            let size = match i.count()? {
                0 => Size::Constant(i.num()?),
                kind => {
                    let at = (0..i.count()?).map(|_| Ok((i.p3()?, i.num()?))).collect::<Result<Vec<_>, String>>()?;
                    if kind == 1 { Size::Linear(at) } else { Size::Smooth(at) }
                }
            };
            let edges = i.list()?;
            facts::cornered(&edges)?;
            general::edit(target, &edges, out, |g, e| bzk::gfillet::blend_with(g, &[RunBlend { edges: e.to_vec(), size: size.clone(), section }]))?;
        }
        68 => {
            let target = i.num()?;
            let (section, size) = (section(i)?, i.num()?);
            general::edit(target, &i.list()?, out, |g, f| match *f {
                [a, b] => bzk::gfillet::blend_faces(g, a, b, size, section),
                _ => Err("two faces of one solid are needed".into()),
            })?;
        }
        15 => {
            let target = i.num()?;
            let t = i.num()?;
            if body(target)?.solids.len() > 1 {
                return Err("one solid at a time can be hollowed".into());
            }
            general::edit(target, &i.list()?, out, |g, f| bzk::gshell::shell(g, f, t))?;
        }
        16 => {
            let (a, b) = (face(i.num()?)?, face(i.num()?)?);
            let fb = if Rc::ptr_eq(&a.0, &b.0) { Some(b.1) } else { by_hash(&a.0).get(&b.0.faces[b.1].tag).copied() };
            let around = sides(&a.0);
            let shared: Vec<usize> = (0..around.len()).filter(|&e| fb.is_some_and(|f| f != a.1 && around[e].contains(&a.1) && around[e].contains(&f))).collect();
            out.push(match shared[..] {
                [e] => put(Item::Edge(a.0.clone(), e)),
                _ if fb.is_none() => facts::common_edge(&a, &b).map_or(0.0, put),
                _ => 0.0,
            });
        }
        19 => out.push(new_body((*body(i.num()?)?).clone())),
        20 => beside(out, own(i.num()?)?, &*body(i.num()?)?),
        21 => {
            let g = body(i.num()?)?;
            let groups = solid_faces(&g);
            out.push(groups.len() as f64);
            for faces in groups {
                out.push(faces.len() as f64);
                out.extend(faces.into_iter().map(|f| f64::from(g.faces[f].tag)));
            }
        }
        22 => {
            let g = body(i.num()?)?;
            let known = by_hash(&g);
            let wanted: Vec<usize> = i.list()?.into_iter().map(|h| known.get(&(h as u32)).copied().ok_or("a face of another shape")).collect::<Result<_, _>>()?;
            let has = |s: &usize| g.solids[*s].iter().any(|&sh| g.shells[sh].iter().any(|f| wanted.contains(f)));
            let (chosen, rest): (Vec<usize>, Vec<usize>) = (0..g.solids.len()).partition(has);
            if chosen.is_empty() {
                return Err("no solid selected".into());
            }
            if rest.is_empty() {
                out.extend([put(Item::Body(g)), 0.0]);
            } else {
                out.push(put(Item::Body(Rc::new(solids(&g, &chosen)))));
                out.push(put_rest(g, rest));
            }
        }
        23 => {
            let faces = i.list()?.into_iter().map(face).collect::<R<Vec<_>>>()?;
            let Some((g, _)) = faces.first().cloned() else { return Err("no faces".into()) };
            let known = by_hash(&g);
            let on = |f: usize, v: usize| g.faces[f].wires.iter().flatten().any(|u| [g.edges[u.0].v0, g.edges[u.0].v1].contains(&v));
            let here: Option<Vec<usize>> = faces.iter().map(|(h, f)| if Rc::ptr_eq(h, &g) { Some(*f) } else { known.get(&h.faces[*f].tag).copied() }).collect();
            let Some(here) = here else {
                out.push(facts::common_corner(&faces).map_or(0.0, put));
                return Ok(());
            };
            let common: Vec<usize> = (0..g.verts.len()).filter(|&v| here.iter().all(|&f| on(f, v))).collect();
            out.push(if let [v] = common[..] { put(Item::Vertex(g, v)) } else { 0.0 });
        }
        24 => {
            let g = body(i.num()?)?;
            let (o, axis, angle) = (i.place()?, i.dir()?, i.num()?);
            if !angle.is_finite() {
                return Err("invalid rotation".into());
            }
            let (s, c) = angle.sin_cos();
            let turn = move |v: P3| add(add(mul(v, c), mul(cross(axis, v), s)), mul(axis, dot(axis, v) * (1.0 - c)));
            moved(out, &g, rigid(&g, Motion { pt: &|q| add(o, turn(sub(q, o))), dir: &turn })?);
        }
        70 => moves::move_solids(i, out)?,
        25 => {
            let (g, f) = face(i.num()?)?;
            out.push(new_body(bzk::gcreate::extrude_face(&g, f, i.num()?)?));
        }
        26 => {
            let g = body(i.num()?)?;
            let (o, n) = (i.place()?, i.dir()?);
            settle(out, &[(&g, true)], general::split(&g, o, n)?);
        }
        27 => {
            let g = body(i.num()?)?;
            moved(out, &g, bzk::gmirror::mirror(&g, i.place()?, i.dir()?)?);
        }
        28 => {
            let g = body(i.num()?)?;
            moved(out, &g, bzk::gmirror::scale(&g, i.place()?, i.place()?)?);
        }
        30 => facts::measure(get(i.num()?)?, out)?,
        31 => {
            let (g, f) = face(i.num()?)?;
            if let Some(w) = facts::wall(&g, f) {
                w.write(out);
            }
        }
        32 => out.push(facts::contact(&*body(i.num()?)?, &*body(i.num()?)?, i.num()?)?),
        33 => {
            let target = i.num()?;
            let (faces, d) = (i.list()?, i.num()?);
            general::edit(target, &faces, out, |g, f| bzk::gedit::pull(g, f, d))?;
        }
        35 => {
            let target = i.num()?;
            let (faces, angle, z) = (i.list()?, i.num()?, i.dir()?);
            let low = body(target)?.verts.iter().map(|v| dot(v.p, z)).fold(f64::INFINITY, f64::min);
            general::edit(target, &faces, out, |g, f| bzk::gedit::edit(g, f, bzk::gedit::Edit::Draft(z, low, angle)))?;
        }
        36 => {
            let target = i.num()?;
            general::edit(target, &i.list()?, out, bzk::gedit::remove)?;
        }
        39 => facts::nearby(&body(i.num()?)?, &body(i.num()?)?, i.count()?, i.num()?, out)?,
        40 => moves::resize(i, out)?,
        43 => lines::outlines(&*body(i.num()?)?, out)?,
        44 => lines::cut(&*body(i.num()?)?, i.place()?, i.dir()?, out)?,
        45 => {
            let (g, f) = face(i.num()?)?;
            out.push(new_body(bzk::gcreate::along_rim(&g, f, i.num()?, i.num()?)?));
        }
        46 => lines::project(&*body(i.num()?)?, i.dir()?, out)?,
        47 => lines::level(&*body(i.num()?)?, i.num()?, out)?,
        48 => {
            let (g, f) = face(i.num()?)?;
            let Surface::Cyl(ax, r) = &g.faces[f].surf else { return Err("wrap goes onto a round face: pick a cylindrical one".into()) };
            let (lo, hi) = facts::reach(&g, f, ax.o, ax.z);
            let (p, depth) = general::sketch(i)?;
            out.push(new_body(bzk::gcreate::round_tool(madd(ax.o, ax.z, lo), ax.z, hi - lo, *r, &p, depth)?));
        }
        49 => {
            let g = body(i.num()?)?;
            let p = picks(&g, &i.list()?)?;
            moves::picked(&g, &p, out);
        }
        50 => moves::move_faces(i, out)?,
        54 => out.push(put(Item::Body(with(|s| s.kept.clone()).ok_or("no kept import")?))),
        55 => with(|s| s.kept = None),
        57 | 58 => {
            let g = body(i.num()?)?;
            let text = if op == 57 {
                bzk::stepout::export(&g)
            } else {
                let parts = g.solids.iter().map(|_| i.step_part()).collect::<R<Vec<_>>>()?;
                if i.i != i.v.len() {
                    return Err("unexpected extra STEP products".into());
                }
                bzk::stepout::export_parts(&g, &parts)?
            };
            file(text.into_bytes(), out);
        }
        60 => {
            let g = body(i.num()?)?;
            let (from, to) = (i.count()?, i.count()?);
            if from >= to || to > g.solids.len() {
                return Err("no such solids".into());
            }
            file(packet::write(&solids(&g, &(from..to).collect::<Vec<_>>())), out);
        }
        62 => file(packet::write(&*body(i.num()?)?), out),
        71 => {
            let (head, bodies) = with(|s| (s.hand_over(), s.moving()));
            file(head.iter().flat_map(|x| x.to_le_bytes()).collect(), out);
            out.push(bodies as f64);
        }
        72 => {
            let k = i.count()?;
            let g = with(|s| s.body_on_the_move(k))?;
            let mut bytes = packet::write(&g);
            g.faces.iter().for_each(|f| bytes.extend(f.tag.to_le_bytes()));
            file(bytes, out);
        }
        _ => return Err("unknown call".into()),
    }
    Ok(())
}

/// Leaves a file for the caller to copy. Only the span uses numbers.
fn file(bytes: Vec<u8>, out: &mut Vec<f64>) {
    out.extend([bytes.as_ptr() as usize as f64, bytes.len() as f64]);
    with(|s| s.file = bytes);
}

fn solid_faces(g: &GBrep) -> Vec<Vec<usize>> {
    g.solids.iter().map(|shells| shells.iter().flat_map(|&s| g.shells[s].iter().copied()).collect()).collect()
}

/// The faces (0), edges (1), corners (2) or solids (3) of a shape.
fn sub_shapes(item: Item, kind: usize, out: &mut Vec<f64>) {
    let (g, of) = match item {
        Item::Body(g) => (g, None),
        Item::Face(g, f) => (g, Some(f)),
        Item::Edge(g, e) => {
            if kind == 2 {
                let ed = &g.edges[e];
                let ends = if ed.v0 == ed.v1 { vec![ed.v0] } else { vec![ed.v0, ed.v1] };
                out.extend(ends.into_iter().map(|v| put(Item::Vertex(g.clone(), v))));
            }
            return;
        }
        Item::Vertex(..) => return,
    };
    let on = |e: usize| of.is_none_or(|f| g.faces[f].wires.iter().flatten().any(|u| u.0 == e));
    match kind {
        0 => (0..g.faces.len()).filter(|&f| of.is_none_or(|x| x == f)).for_each(|f| out.push(put(Item::Face(g.clone(), f)))),
        1 => {
            let around = sides(&g);
            (0..g.edges.len()).filter(|&e| on(e) && mesh::sharp(&g, &around, e)).for_each(|e| out.push(put(Item::Edge(g.clone(), e))));
        }
        2 => {
            let of_it = |v: usize| of.is_none() || (0..g.edges.len()).any(|e| on(e) && [g.edges[e].v0, g.edges[e].v1].contains(&v));
            (0..g.verts.len()).filter(|&v| of_it(v)).for_each(|v| out.push(put(Item::Vertex(g.clone(), v))));
        }
        _ if of.is_some() => {}
        _ if g.solids.len() == 1 => out.push(put(Item::Body(g))),
        _ => (0..g.solids.len()).for_each(|s| out.push(put(Item::Body(Rc::new(solids(&g, &[s])))))),
    }
}

#[unsafe(no_mangle)]
pub extern "C" fn bz_alloc(n: usize) -> *mut f64 {
    let mut v = Vec::<f64>::with_capacity(n);
    let p = v.as_mut_ptr();
    std::mem::forget(v);
    p
}

/// Runs call `op` on the `n` numbers at `ptr` (from `bz_alloc`, freed here). Returns a pointer to
/// [length, status, ...]: status 0 is the result, 1 a refusal with its message as character codes.
#[unsafe(no_mangle)]
pub extern "C" fn bz_call(op: u32, ptr: *mut f64, n: usize) -> *const f64 {
    let input = unsafe { Vec::from_raw_parts(ptr, n, n) };
    bzk::budget::clear();
    let mut out = vec![0.0, 0.0];
    let result = run(op, &mut In { v: &input, i: 0 }, &mut out);
    finish(result, out)
}

/// Makes the shapes readable again after an operation that stopped in the middle.
#[unsafe(no_mangle)]
pub extern "C" fn bz_let_go() {
    store::let_go();
}

#[unsafe(no_mangle)]
pub extern "C" fn bz_release_file() {
    with(|s| s.file = Vec::new());
}

/// File input uses one byte per element. The caller fills the entire
/// allocation before handing ownership back to bz_read.
#[unsafe(no_mangle)]
pub extern "C" fn bz_alloc_bytes(n: usize) -> *mut u8 {
    Box::into_raw(Box::<[u8]>::new_uninit_slice(n)) as *mut u8
}

/// # Safety
/// The pointer must be from bz_alloc_bytes(n), initialized and passed only once.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bz_read(op: u32, ptr: *mut u8, n: usize) -> *const f64 {
    let bytes = unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(ptr, n)) };
    let mut out = vec![0.0, 0.0];
    bzk::budget::clear();
    if matches!(op, 73 | 74) {
        let numbers = |b: &[u8]| b.chunks_exact(4).map(|c| u32::from_le_bytes(c.try_into().unwrap())).collect::<Vec<_>>();
        let result = if op == 73 {
            packet::read_tagged(&bytes).map(|g| with(|s| s.arrive(g)))
        } else {
            with(|s| s.take_over(&numbers(&bytes)))
        };
        return finish(result, out);
    }
    if matches!(op, 53 | 56 | 63) {
        let result = bzk::stepin::import_with_sources(&bytes).or_else(|e| loose(&bytes, e).map(|g| (g, vec![]))).map(|(mut g, sources)| {
            if op != 56 {
                name_all(&mut g);
            }
            let g = Rc::new(g);
            if op != 56 {
                if op == 53 {
                    with(|s| s.kept = Some(g.clone()));
                }
                out.push(put(Item::Body(g.clone())));
            }
            for (id, shells) in sources.iter().zip(&g.solids) {
                let faces: usize = shells.iter().map(|&s| g.shells[s].len()).sum();
                out.extend([*id as f64, faces as f64]);
            }
        });
        return finish(result, out);
    }
    let result = match op {
        17 => bzk::stepin::import(&bytes).or_else(|e| loose(&bytes, e)),
        51 => stl::read(&bytes),
        59 => bzk::stepin::import_iges(&bytes),
        61 => packet::read(&bytes),
        _ => Err("unknown file type".into()),
    };
    finish(result.map(|g| out.push(new_body(g))), out)
}

/// A file of loose flat faces is one to take sketches from.
fn loose(bytes: &[u8], e: String) -> R<bzk::gbrep::GBrep> {
    if e != "STEP: no solid" {
        return Err(e);
    }
    bzk::stepin::import_loose(bytes).map_err(|l| format!("{e}; as loose faces: {l}"))
}

fn finish(result: R<()>, mut out: Vec<f64>) -> *const f64 {
    if let Err(message) = result {
        out = vec![0.0, 1.0];
        out.extend(message.chars().map(|c| c as u32 as f64));
    }
    out[0] = (out.len() - 1) as f64;
    with(|s| {
        s.out = out;
        s.out.as_ptr()
    })
}
