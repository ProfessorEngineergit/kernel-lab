//! Booleans of whole bodies. A body may be many solids: each is worked on only with what is near
//! it, and the rest stays as it is.

use crate::evolve::Traced;
use crate::store::R;
use bzk::gbool::{boolean_with_origins, BoolOp};
use bzk::gbrep::*;
use bzk::gextent::{bounds, loose_bounds, Extent};

/// Closer than this counts as meeting.
const NEAR: f64 = 1e-6;

/// A solid of the first body, taken out of it only once something is done to it.
struct Part {
    /// Its number in the body, while nothing has happened to it.
    solid: usize,
    made: Option<Traced>,
    /// Whether something was done to it, so `made` is no copy of the solid any more.
    changed: bool,
    b: Extent,
}

impl Part {
    fn take(&mut self, g: &GBrep) -> &Traced {
        self.made.get_or_insert_with(|| Traced::some(g, &[self.solid], 0))
    }
}

/// The solids of a body. Those surely clear of all of `others` keep a box that is larger than they
/// are: measuring an assembly exactly takes longer than the boolean itself.
fn parts(g: &GBrep, others: &[(Traced, Extent)]) -> Vec<Part> {
    (0..g.solids.len())
        .map(|solid| {
            let b = loose_bounds(g, solid);
            if others.iter().all(|(_, o)| o.gap(&b) > NEAR) {
                return Part { solid, made: None, changed: false, b };
            }
            let made = Traced::some(g, &[solid], 0);
            let b = bounds(&made.g);
            Part { solid, made: Some(made), changed: false, b }
        })
        .collect()
}

/// The parts as one body again, those left alone copied in runs. With `merge`, faces that go on in
/// each other become one, on the parts that were worked on.
fn whole(g: &GBrep, parts: Vec<Part>, merge: bool) -> Traced {
    let mut out: Vec<Traced> = Vec::new();
    let mut run: Vec<usize> = Vec::new();
    for p in parts {
        match p.made.filter(|_| p.changed) {
            None => run.push(p.solid),
            Some(t) => {
                if !run.is_empty() {
                    out.push(Traced::some(g, &std::mem::take(&mut run), 0));
                }
                out.push(if merge { unified(t) } else { t });
            }
        }
    }
    if !run.is_empty() {
        out.push(Traced::some(g, &run, 0));
    }
    if out.len() == 1 { out.remove(0) } else { Traced::join(out) }
}

fn tools(g: &GBrep) -> Vec<(Traced, Extent)> {
    let one = |t: Traced| { let b = bounds(&t.g); (t, b) };
    if g.solids.len() < 2 {
        return vec![one(Traced::all(g, 1))];
    }
    (0..g.solids.len()).map(|s| one(Traced::some(g, &[s], 1))).collect()
}

fn op(a: &Traced, b: &Traced, kind: BoolOp) -> R<Traced> {
    let (g, from) = boolean_with_origins(&a.g, &b.g, kind)?;
    let from = from.into_iter().map(|(s, f)| [a, b][s].from[f].clone()).collect();
    Ok(Traced { g, from })
}

/// A solid less several tools: at once if they lie apart and allow it, else one by one.
fn cut(a: &Traced, tools: &[&Traced], boxes: &[&Extent]) -> R<Traced> {
    if let [t] = tools {
        return op(a, t, BoolOp::Cut);
    }
    let one_by_one = || {
        let mut r = Traced { g: a.g.clone(), from: a.from.clone() };
        for t in tools {
            if r.g.faces.is_empty() {
                break;
            }
            r = op(&r, t, BoolOp::Cut)?;
        }
        Ok(r)
    };
    // Tools that overlap are no one solid.
    if (0..boxes.len()).any(|i| boxes[..i].iter().any(|b| !(b.gap(boxes[i]) > 0.0))) {
        return one_by_one();
    }
    let all = Traced { g: bzk::gprim::merge_all(tools.iter().map(|t| &t.g)), from: tools.iter().flat_map(|t| t.from.iter().cloned()).collect() };
    op(a, &all, BoolOp::Cut).or_else(|_| one_by_one())
}

/// The result may be empty: whether that is right is for the caller to say.
pub fn combine(a: &GBrep, b: &GBrep, kind: BoolOp, merge: bool) -> R<Traced> {
    let ys = tools(b);
    // A body that is no solid stands for itself.
    let mut xs = if a.solids.is_empty() {
        vec![Part { solid: 0, made: Some(Traced::all(a, 0)), changed: true, b: bounds(a) }]
    } else {
        parts(a, &ys)
    };
    Ok(match kind {
        BoolOp::Fuse => {
            for (y, box_) in ys {
                add(a, &mut xs, y, box_)?;
            }
            whole(a, xs, merge)
        }
        BoolOp::Cut => {
            for x in &mut xs {
                let near: Vec<_> = ys.iter().filter(|y| y.1.gap(&x.b) <= NEAR).collect();
                if !near.is_empty() {
                    let (tools, boxes): (Vec<_>, Vec<_>) = near.iter().map(|y| (&y.0, &y.1)).unzip();
                    x.made = Some(cut(x.take(a), &tools, &boxes)?);
                    x.changed = true;
                }
            }
            whole(a, xs, merge)
        }
        _ => {
            let mut out = Vec::new();
            for x in &mut xs {
                let near: Vec<_> = ys.iter().filter(|y| y.1.gap(&x.b) <= NEAR).collect();
                for y in near {
                    out.push(op(x.take(a), &y.0, kind)?);
                }
            }
            let r = Traced::join(out);
            if merge { unified(r) } else { r }
        }
    })
}

/// Joins `y` with the solids it meets itself. Others that only touch those stay what they are: a
/// boss on a panel does not make one part of the panel and the frame it lies on.
fn add(g: &GBrep, xs: &mut Vec<Part>, y: Traced, box_: Extent) -> R<()> {
    let solids = |t: &Traced| t.g.solids.len();
    let mut joined: Vec<usize> = Vec::new();
    let mut all: Option<Traced> = None;
    for i in 0..xs.len() {
        if xs[i].b.gap(&box_) > NEAR {
            continue;
        }
        let through = all.is_some() && joined.iter().any(|&k| xs[k].b.gap(&xs[i].b) <= NEAR);
        let x = xs[i].take(g);
        let meets = |r: &Traced, y: &Traced| solids(r) < 2 || solids(r) < solids(x) + solids(y);
        let r = op(x, all.as_ref().unwrap_or(&y), BoolOp::Fuse)?;
        if !meets(&r, all.as_ref().unwrap_or(&y)) {
            continue;
        }
        // It may have met what was joined before, and not `y`.
        if through && !meets(&op(x, &y, BoolOp::Fuse)?, &y) {
            continue;
        }
        joined.push(i);
        all = Some(r);
    }
    let mut b = box_;
    for &i in joined.iter().rev() {
        let x = xs.remove(i);
        b.put(x.b.lo);
        b.put(x.b.hi);
    }
    let at = joined.first().copied().unwrap_or(xs.len());
    xs.insert(at, Part { solid: 0, made: Some(all.unwrap_or(y)), changed: true, b });
    Ok(())
}

/// Faces that go on in each other as one.
pub fn unified(t: Traced) -> Traced {
    let (g, was) = bzk::gunify::unify(&t.g);
    let from = was.into_iter().map(|fs| fs.into_iter().flat_map(|f| t.from[f].iter().copied()).collect()).collect();
    Traced { g, from }
}
