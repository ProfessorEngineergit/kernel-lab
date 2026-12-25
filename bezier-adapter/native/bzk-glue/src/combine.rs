//! Booleans of whole bodies. A body may be many solids: each is worked on only with what is near
//! it, and the rest stays as it is.

use crate::evolve::Traced;
use crate::store::R;
use bzk::gbool::{boolean_with_origins, BoolOp};
use bzk::gbrep::*;
use bzk::gextent::{bounds, Extent};

/// Closer than this counts as meeting.
const NEAR: f64 = 1e-6;

struct Part {
    t: Traced,
    b: Extent,
}

fn parts(g: &GBrep, side: usize) -> Vec<Part> {
    let one = |t: Traced| { let b = bounds(&t.g); Part { t, b } };
    if g.solids.len() < 2 {
        return vec![one(Traced::all(g, side))];
    }
    (0..g.solids.len()).map(|s| one(Traced::some(g, &[s], side))).collect()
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
    let (mut xs, ys) = (parts(a, 0), parts(b, 1));
    let r = match kind {
        BoolOp::Fuse => {
            for y in ys {
                let mut acc = y;
                let mut at = xs.len();
                let mut i = 0;
                while i < xs.len() {
                    if xs[i].b.gap(&acc.b) > NEAR {
                        i += 1;
                        continue;
                    }
                    let r = op(&xs[i].t, &acc.t, BoolOp::Fuse)?;
                    if r.g.solids.len() > 1 && r.g.solids.len() >= xs[i].t.g.solids.len() + acc.t.g.solids.len() {
                        // Near each other only.
                        i += 1;
                        continue;
                    }
                    xs.remove(i);
                    at = at.min(i);
                    acc = Part { b: bounds(&r.g), t: r };
                    // What has grown may reach solids that were passed over.
                    i = 0;
                }
                xs.insert(at.min(xs.len()), acc);
            }
            Traced::join(xs.into_iter().map(|p| p.t).collect())
        }
        BoolOp::Cut => {
            let mut out = Vec::new();
            for x in xs {
                let near: Vec<&Part> = ys.iter().filter(|y| y.b.gap(&x.b) <= NEAR).collect();
                let (tools, boxes): (Vec<_>, Vec<_>) = near.iter().map(|y| (&y.t, &y.b)).unzip();
                out.push(if near.is_empty() { x.t } else { cut(&x.t, &tools, &boxes)? });
            }
            Traced::join(out)
        }
        _ => {
            let mut out = Vec::new();
            for x in &xs {
                for y in ys.iter().filter(|y| y.b.gap(&x.b) <= NEAR) {
                    out.push(op(&x.t, &y.t, kind)?);
                }
            }
            Traced::join(out)
        }
    };
    Ok(if merge { unified(r) } else { r })
}

/// Faces that go on in each other as one.
pub fn unified(t: Traced) -> Traced {
    let (g, was) = bzk::gunify::unify(&t.g);
    let from = was.into_iter().map(|fs| fs.into_iter().flat_map(|f| t.from[f].iter().copied()).collect()).collect();
    Traced { g, from }
}
