//! Booleans of whole bodies. A body may be many solids: each is worked on only with what is near
//! it, and the rest stays as it is.

use crate::body::Body;
use crate::evolve::{Piece, Traced};
use crate::store::R;
use bzk::gbool::{boolean_with_origins, BoolOp};
use bzk::gextent::Extent;

/// Closer than this counts as meeting.
const NEAR: f64 = 1e-6;

/// How long joining one more solid with several joined already may take (ms).
const TOGETHER: u64 = 4000;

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
    fn take(&mut self, g: &Body) -> &Traced {
        self.made.get_or_insert_with(|| Traced::part(g, self.solid, 0))
    }
}

/// The solids of a body. Those surely clear of all of `others` keep a box that is larger than they
/// are: measuring an assembly exactly takes longer than the boolean itself.
fn parts(g: &Body, others: &[(Traced, Extent)]) -> Vec<Part> {
    g.parts.iter().enumerate().map(|(solid, p)| {
        let b = p.about();
        let b = if others.iter().all(|(_, o)| o.gap(&b) > NEAR) { b } else { p.bounds() };
        Part { solid, made: None, changed: false, b }
    }).collect()
}

/// What is left alone, and what was worked on. With `merge`, faces that go on in each other become
/// one there.
fn pieces(parts: Vec<Part>, merge: bool) -> Vec<Piece> {
    parts.into_iter().map(|p| match p.made.filter(|_| p.changed) {
        None => Piece::Kept(p.solid),
        Some(t) => Piece::Made(if merge { unified(t) } else { t }),
    }).collect()
}

fn tools(g: &Body) -> Vec<(Traced, Extent)> {
    (0..g.parts.len()).map(|s| (Traced::part(g, s, 1), g.parts[s].bounds())).collect()
}

pub fn op(a: &Traced, b: &Traced, kind: BoolOp) -> R<Traced> {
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
pub fn combine(a: &Body, b: &Body, kind: BoolOp, merge: bool) -> R<Vec<Piece>> {
    let ys = tools(b);
    let mut xs = parts(a, &ys);
    Ok(match kind {
        BoolOp::Fuse => {
            for (y, box_) in ys {
                add(a, &mut xs, y, box_)?;
            }
            pieces(xs, merge)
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
            pieces(xs, merge)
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
            vec![Piece::Made(if merge { unified(r) } else { r })]
        }
    })
}

/// Joins `y` with the solids it meets itself. Others that only touch those stay what they are: a
/// boss on a panel does not make one part of the panel and the frame it lies on.
fn add(g: &Body, xs: &mut Vec<Part>, y: Traced, box_: Extent) -> R<()> {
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
        let r = {
            // The parts of an assembly fit each other as badly as whoever drew them left them.
            let _less = all.is_some().then(|| bzk::budget::part(TOGETHER));
            op(x, all.as_ref().unwrap_or(&y), BoolOp::Fuse)
        };
        let r = match r {
            Ok(r) => r,
            Err(e) if all.is_none() => return Err(e),
            // Parts that stood in each other before `y` came and cannot be made one: this one stays
            // what it was, as it does where it does not meet `y` itself.
            Err(_) if op(x, &y, BoolOp::Fuse).is_ok() => continue,
            Err(e) => return Err(e),
        };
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
