//! What became of every face: a face nothing happened to keeps its hash, all others get new ones.

use crate::body::Body;
use crate::store::*;
use bzk::gbrep::*;
use bzk::geom::*;
use bzk::fxhash::{FxMap, FxSet};
use std::rc::Rc;

/// A result, and for each of its faces those it comes from: (which input, its face).
pub struct Traced {
    pub g: GBrep,
    pub from: Vec<Vec<(usize, usize)>>,
}

impl Traced {
    /// A part of an input, its faces counted through the whole of it.
    pub fn part(b: &Body, part: usize, side: usize) -> Traced {
        let g = GBrep::clone(&b.parts[part]);
        let from = (0..g.faces.len()).map(|f| vec![(side, b.at(part) + f)]).collect();
        Traced { g, from }
    }
    pub fn join(parts: Vec<Traced>) -> Traced {
        let (gs, from): (Vec<_>, Vec<_>) = parts.into_iter().map(|p| (p.g, p.from)).unzip();
        Traced { g: bzk::gprim::merge_owned(gs), from: from.into_iter().flatten().collect() }
    }
}

fn outward(f: &GFace, p: P3) -> P3 {
    let q = f.surf.invert(p, None);
    unit(mul(f.surf.normal(q[0], q[1]), if f.rev { -1.0 } else { 1.0 }))
}

/// Whether a face is a mere copy: most of a large body is, and seeing that takes no evaluation.
fn copied(a: &GBrep, x: &GFace, b: &GBrep, y: &GFace) -> bool {
    let curve = |p: &Option<Curve>, q: &Option<Curve>| p.as_ref().zip(q.as_ref()).map_or(p.is_none() && q.is_none(), |(p, q)| p.is(q));
    x.rev == y.rev && x.wires.len() == y.wires.len() && x.surf.is(&y.surf) && x.wires.iter().zip(&y.wires).all(|(p, q)| {
        p.len() == q.len() && p.iter().zip(q).all(|(&(e, s), &(d, t))| {
            let (e, d) = (&a.edges[e], &b.edges[d]);
            s == t && e.t0 == d.t0 && e.t1 == d.t1 && a.verts[e.v0].p == b.verts[d.v0].p && a.verts[e.v1].p == b.verts[d.v1].p && curve(&e.curve, &d.curve)
        })
    })
}

/// Whether a face is where and what it was.
fn same(a: &GBrep, f: usize, b: &GBrep, k: usize) -> bool {
    let (x, y) = (&a.faces[f], &b.faces[k]);
    if copied(a, x, b, y) {
        return true;
    }
    if std::mem::discriminant(&x.surf) != std::mem::discriminant(&y.surf) || x.wires.len() != y.wires.len() {
        return false;
    }
    // The ends and the middle alone do not do: a round face that tips about a line through the ends
    // of its rim keeps all three, and only the quarters show that it moved.
    let places = |g: &GBrep, f: &GFace| -> Vec<[P3; 5]> {
        f.wires.iter().flatten().map(|&(e, _)| {
            let ed = &g.edges[e];
            [along(ed, g, 0.5), g.verts[ed.v0].p, g.verts[ed.v1].p, along(ed, g, 0.25), along(ed, g, 0.75)]
        }).collect()
    };
    let (p, q) = (places(a, x), places(b, y));
    if p.len() != q.len() {
        return false;
    }
    let near = |a: P3, b: P3| dist(a, b) < 1e-7 * (1.0 + len(a));
    let pair = |s: &[P3; 5], t: &[P3; 5], a: usize| near(s[a], t[a]) && near(s[a + 1], t[a + 1]);
    let turned = |s: &[P3; 5], t: &[P3; 5], a: usize| near(s[a], t[a + 1]) && near(s[a + 1], t[a]);
    let one = |s: &[P3; 5], t: &[P3; 5]| near(s[0], t[0]) && (pair(s, t, 1) && pair(s, t, 3) || turned(s, t, 1) && turned(s, t, 3));
    p.iter().enumerate().all(|(i, s)| one(s, &q[i]) || q.iter().any(|t| one(s, t))) && p.first().is_none_or(|s| dot(outward(x, s[0]), outward(y, s[0])) > 0.0)
}

fn list(out: &mut Vec<f64>, v: &[f64]) {
    out.push(v.len() as f64);
    out.extend(v);
}

/// A part of a result: a solid of the first input left alone, or something made. What is made
/// counts the faces of the inputs through the whole body.
pub enum Piece {
    Kept(usize),
    Made(Traced),
}

/// The first input with something else in the place of one of its solids.
pub fn instead(b: &Body, part: usize, new: Piece) -> Vec<Piece> {
    let mut pieces: Vec<Piece> = (0..b.parts.len()).map(Piece::Kept).collect();
    pieces[part] = new;
    pieces
}

/// Keeps the result and writes its id, then the faces that changed (each with what it became),
/// those that are new, those that are gone and those left alone. Only inputs marked `true` are
/// followed: faces of the others count as new.
pub fn settle(out: &mut Vec<f64>, inputs: &[(&Body, bool)], pieces: Vec<Piece>) {
    let first = inputs[0].0;
    let mut kept = vec![false; first.parts.len()];
    pieces.iter().for_each(|p| if let Piece::Kept(s) = p { kept[*s] = true });
    // What the faces of the inputs became: a piece and a face of it.
    let mut children: FxMap<(usize, usize), Vec<(usize, usize)>> = FxMap::default();
    for (i, p) in pieces.iter().enumerate() {
        let Piece::Made(t) = p else { continue };
        for (k, ps) in t.from.iter().enumerate() {
            ps.iter().for_each(|&(s, f)| children.entry((s, f)).or_default().push((i, k)));
        }
    }
    // A face of another input may bear the hash of one left alone in the first.
    let others: FxSet<u32> = children.keys().filter(|x| x.0 != 0 && inputs[x.0].1).map(|&(s, f)| inputs[s].0.tag(f)).collect();
    let mut used: FxSet<u32> = FxSet::default();
    if !others.is_empty() {
        used.extend(first.parts.iter().zip(&kept).filter(|x| *x.1).flat_map(|(p, _)| p.faces.iter().map(|f| f.tag)).filter(|t| others.contains(t)));
    }
    let mut new = Vec::new();
    let mut same_as: FxSet<(usize, usize)> = FxSet::default();
    let mut tags: Vec<Vec<u32>> = Vec::new();
    let mut parts = Vec::with_capacity(pieces.len());
    for (i, p) in pieces.into_iter().enumerate() {
        let Traced { mut g, from } = match p {
            Piece::Kept(s) => {
                parts.push(first.parts[s].clone());
                tags.push(Vec::new());
                continue;
            }
            Piece::Made(t) => t,
        };
        look(&g);
        for (k, ps) in from.iter().enumerate() {
            let followed: Vec<_> = ps.iter().filter(|p| inputs[p.0].1).collect();
            let tag = match followed.as_slice() {
                &[&(s, f)] if children[&(s, f)].len() == 1 && { let (h, f) = inputs[s].0.face(f); same(h, f, &g, k) } && used.insert(inputs[s].0.tag(f)) => {
                    same_as.insert((i, k));
                    inputs[s].0.tag(f)
                }
                _ => new_tag(),
            };
            g.faces[k].tag = tag;
            if followed.is_empty() {
                new.push(f64::from(tag));
            }
        }
        tags.push(g.faces.iter().map(|f| f.tag).collect());
        // Where nothing is left of a solid there is none any more.
        parts.extend(Body::new(g).parts.into_iter().filter(|p| !p.faces.is_empty()));
    }
    if parts.is_empty() {
        parts.push(Default::default());
    }
    let (mut modified, mut deleted, mut unchanged) = (Vec::new(), Vec::new(), Vec::new());
    for (s, (h, _)) in inputs.iter().enumerate().filter(|x| x.1.1) {
        for (n, p) in h.parts.iter().enumerate() {
            if s == 0 && kept[n] {
                unchanged.extend(p.faces.iter().map(|f| f64::from(f.tag)));
                continue;
            }
            for (f, face) in p.faces.iter().enumerate() {
                let from = f64::from(face.tag);
                match children.get(&(s, h.at(n) + f)).map_or(&[][..], |x| x.as_slice()) {
                    [] => deleted.push(from),
                    [k] if same_as.contains(k) => unchanged.push(from),
                    to => modified.push((from, to.iter().map(|&(i, k)| f64::from(tags[i][k])).collect::<Vec<_>>())),
                }
            }
        }
    }
    out.push(put(Item::Body(Rc::new(Body::of(parts)))));
    out.push(modified.len() as f64);
    for (from, to) in &modified {
        out.push(*from);
        list(out, to);
    }
    list(out, &new);
    list(out, &deleted);
    list(out, &unchanged);
}

/// The body with every solid changed by `f`, each face in its old place: every face changed.
pub fn moved(out: &mut Vec<f64>, was: &Body, f: impl Fn(&GBrep) -> R<GBrep>) -> R<()> {
    let mut tags = Vec::with_capacity(was.faces());
    let mut parts = Vec::with_capacity(was.parts.len());
    for p in &was.parts {
        let mut g = f(p)?;
        name_all(&mut g);
        tags.extend(p.faces.iter().zip(&g.faces).map(|(a, b)| (a.tag, b.tag)));
        parts.push(Rc::new(g.into()));
    }
    out.push(put(Item::Body(Rc::new(Body::of(parts)))));
    out.push(tags.len() as f64);
    for (a, b) in tags {
        out.extend([f64::from(a), 1.0, f64::from(b)]);
    }
    out.extend([0.0; 3]);
    Ok(())
}

/// The first body as it is, the second beside it.
pub fn beside(out: &mut Vec<f64>, a: &Body, b: &Body) {
    let theirs: FxSet<u32> = b.tags().collect();
    let taken: FxSet<u32> = a.tags().filter(|t| theirs.contains(t)).collect();
    let other = b.parts.iter().map(|p| {
        if taken.is_empty() || !p.faces.iter().any(|f| taken.contains(&f.tag)) {
            return p.clone();
        }
        let mut g = GBrep::clone(p);
        g.faces.iter_mut().filter(|f| taken.contains(&f.tag)).for_each(|f| f.tag = new_tag());
        Rc::new(g.into())
    });
    let r = Body::of(a.parts.iter().cloned().chain(other).collect());
    let tags: Vec<f64> = r.tags().map(f64::from).collect();
    let n = a.faces();
    out.push(put(Item::Body(Rc::new(r))));
    out.push(0.0);
    list(out, &tags[n..]);
    list(out, &[]);
    list(out, &tags[..n]);
}
