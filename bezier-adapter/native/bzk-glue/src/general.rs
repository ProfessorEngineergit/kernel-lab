//! Solids from sketches and edits of whole solids, by the kernel's general constructions.
use crate::evolve::{settle, Traced};
use crate::store::*;
use crate::In;
use bzk::gbrep::*;
use bzk::gcreate::{self, Profile, Seg2};
use bzk::geom::*;

/// A sketch as the calls send it, and the number that goes with it (a height, an angle).
pub(super) fn sketch(i: &mut In) -> Result<(Profile, f64), String> {
    let (p, by, _) = with_joints(i)?;
    Ok((p, by))
}

/// The same, and the points where the cubics of a spline sent as one curve meet: one wall may run
/// over them. A closed spline that is an outline by itself keeps the one halfway, so that its wall
/// has a beginning and an end.
fn with_joints(i: &mut In) -> Result<(Profile, f64, Vec<[f64; 2]>), String> {
    let mut inner = Vec::new();
    let start = i.i;
    let (o, n, x, by) = (i.p3()?, i.p3()?, i.p3()?, i.num()?);
    let mut loops = Vec::new();
    for _ in 0..i.count()? {
        let mut segs = Vec::new();
        let n = i.count()?;
        for _ in 0..n {
            segs.push(match i.count()? {
                0 => Seg2::Line { a: i.p2()?, b: i.p2()? },
                1 => Seg2::Arc { a: i.p2()?, m: i.p2()?, b: i.p2()? },
                2 => Seg2::Circle { c: i.p2()?, r: i.num()? },
                3 => {
                    let (c, major, minor, from, sweep) = (i.p2()?, i.p2()?, i.num()?, i.num()?, i.num()?);
                    let whole = (sweep.abs() - std::f64::consts::TAU).abs() < 1e-12;
                    Seg2::Ellipse { c, major, minor, arc: (!whole).then_some((from, sweep)) }
                }
                4 => {
                    let n = i.count()?;
                    Seg2::Spline { poles: (0..n).map(|_| i.p2()).collect::<Result<_, _>>()? }
                }
                5 => {
                    let poles = (0..i.count()?).map(|_| i.p2()).collect::<Result<Vec<_>, _>>()?;
                    let cubics = poles.len().saturating_sub(1) / 3;
                    let kept = if n == 1 { cubics / 2 } else { 0 };
                    inner.extend((1..cubics).filter(|&k| k != kept).map(|k| poles[3 * k]));
                    Seg2::Spline { poles }
                }
                _ => return Err("unknown profile curve".into()),
            });
        }
        loops.push(segs);
    }
    if !i.v[start..i.i].iter().all(|v| v.is_finite()) {
        return Err("non-finite profile input".into());
    }
    Ok((Profile { o, n, x, loops }, by, inner))
}

pub(super) fn create(op: u32, i: &mut In) -> Result<GBrep, String> {
    let (p, by, inner) = with_joints(i)?;
    match op {
        1 => gcreate::extrude_whole(&p, by, &inner),
        51 => gcreate::taper(&p, by, i.num()?.to_radians()),
        29 => gcreate::revolve_whole(&p, i.p3()?, i.p3()?, by, i.num()?, &inner),
        42 => gcreate::sweep(&p, &sketch(i)?.0),
        // The number with the first section says whether the sides are ruled.
        _ => {
            let mut all = vec![p];
            while i.i < i.v.len() {
                all.push(sketch(i)?.0);
            }
            gcreate::loft(&all, by != 0.0)
        }
    }
}

/// The largest angle at which a sketch's walls can lean, below the one asked for: 0 if none was found.
pub(super) fn leaning(i: &mut In) -> Result<f64, String> {
    let ((p, by), angle) = (sketch(i)?, i.num()?);
    let works = |x: f64| gcreate::taper(&p, by, x.copysign(angle).to_radians()).is_ok();
    Ok(bzk::gfits::largest(angle.abs(), 400, works).unwrap_or(0.0))
}

/// The solid with its faces numbered from 1, to tell where the result's faces come from.
pub(super) fn numbered(g: &GBrep) -> GBrep {
    let mut g = g.clone();
    for (k, f) in g.faces.iter_mut().enumerate() {
        f.tag = k as u32 + 1;
    }
    g
}

/// Keeps the result of an edit of the numbered solid `was`.
pub(super) fn finish(out: &mut Vec<f64>, was: &GBrep, r: GBrep) {
    let from = r.faces.iter().map(|f| (f.tag as usize).checked_sub(1).map(|f| (0, f)).into_iter().collect()).collect();
    settle(out, &[(was, true)], Traced { g: r, from });
}

/// Runs an edit on each solid it has picks on, leaving the others as they are, and writes the
/// result with its history. The picks are edges or faces.
pub(super) fn edit(target: f64, ids: &[f64], out: &mut Vec<f64>, run: impl Fn(&GBrep, &[usize]) -> Result<GBrep, String>) -> Result<(), String> {
    let g = body(target)?;
    let r = edited(&g, ids, run)?;
    finish(out, &g, r);
    Ok(())
}

/// The solids of `edit`, not kept.
pub(super) fn edited(g: &std::rc::Rc<GBrep>, ids: &[f64], run: impl Fn(&GBrep, &[usize]) -> Result<GBrep, String>) -> Result<GBrep, String> {
    let p = picks(g, ids)?;
    if p.faces.is_empty() == p.edges.is_empty() || !p.verts.is_empty() {
        return Err("expected faces or edges".into());
    }
    let marked = numbered(g);
    let on_edges = p.faces.is_empty();
    let wanted = if on_edges { &p.edges } else { &p.faces };
    Ok(if g.solids.len() == 1 {
        run(&marked, wanted)?
    } else {
        let mut parts = Vec::new();
        for s in 0..g.solids.len() {
            let (part, faces, edges) = solids_from(&marked, &[s]);
            let was = if on_edges { edges } else { faces };
            let here: Vec<usize> = (0..was.len()).filter(|&k| wanted.contains(&was[k])).collect();
            parts.push(if here.is_empty() { part } else { run(&part, &here)? });
        }
        bzk::gprim::merge_all(&parts)
    })
}

/// Every solid the plane goes through as the pieces on its two sides.
pub(super) fn split(g: &GBrep, o: P3, n: P3) -> Result<Traced, String> {
    let mut parts = Vec::new();
    let mut hit = false;
    for s in 0..g.solids.len() {
        let one = Traced::some(g, &[s], 0);
        let b = bzk::gextent::bounds(&one.g);
        let far = |up: bool| dot(sub(std::array::from_fn(|k| if (n[k] > 0.0) == up { b.hi[k] } else { b.lo[k] }), o), n);
        if far(true) < 1e-7 || far(false) > -1e-7 {
            parts.push(one);
            continue;
        }
        let (x, y, origins) = bzk::gsplit::split_with_origins(&one.g, o, n)?;
        if x.solids.is_empty() || y.solids.is_empty() {
            parts.push(one);
            continue;
        }
        hit = true;
        let from = origins.into_iter().map(|f| f.map_or(Vec::new(), |f| one.from[f].clone())).collect();
        parts.push(Traced { g: bzk::gprim::merge(&x, &y), from });
    }
    if !hit {
        return Err("the plane misses the body".into());
    }
    Ok(Traced::join(parts))
}
