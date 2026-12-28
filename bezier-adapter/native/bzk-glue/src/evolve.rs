//! What became of every face: a face nothing happened to keeps its hash, all others get new ones.

use crate::store::*;
use bzk::gbrep::*;
use bzk::geom::*;
use bzk::fxhash::FxSet;
use std::rc::Rc;

/// A result, and for each of its faces those it comes from: (which input, its face).
pub struct Traced {
    pub g: GBrep,
    pub from: Vec<Vec<(usize, usize)>>,
}

impl Traced {
    pub fn all(g: &GBrep, side: usize) -> Traced {
        Traced { g: g.clone(), from: (0..g.faces.len()).map(|f| vec![(side, f)]).collect() }
    }
    /// The solids `which` of an input.
    pub fn some(g: &GBrep, which: &[usize], side: usize) -> Traced {
        let (g, faces, _) = solids_from(g, which);
        Traced { g, from: faces.into_iter().map(|f| vec![(side, f)]).collect() }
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
    let places = |g: &GBrep, f: &GFace| -> Vec<[P3; 3]> {
        f.wires.iter().flatten().map(|&(e, _)| { let ed = &g.edges[e]; [middle(ed, g), g.verts[ed.v0].p, g.verts[ed.v1].p] }).collect()
    };
    let (p, q) = (places(a, x), places(b, y));
    if p.len() != q.len() {
        return false;
    }
    let near = |a: P3, b: P3| dist(a, b) < 1e-7 * (1.0 + len(a));
    let one = |s: &[P3; 3], t: &[P3; 3]| near(s[0], t[0]) && (near(s[1], t[1]) && near(s[2], t[2]) || near(s[1], t[2]) && near(s[2], t[1]));
    p.iter().enumerate().all(|(i, s)| one(s, &q[i]) || q.iter().any(|t| one(s, t))) && p.first().is_none_or(|s| dot(outward(x, s[0]), outward(y, s[0])) > 0.0)
}

fn list(out: &mut Vec<f64>, v: &[f64]) {
    out.push(v.len() as f64);
    out.extend(v);
}

/// Keeps the result and writes its id, then the faces that changed (each with what it became),
/// those that are new, those that are gone and those left alone. Only inputs marked `true` are
/// followed: faces of the others count as new.
pub fn settle(out: &mut Vec<f64>, inputs: &[(&GBrep, bool)], t: Traced) {
    let Traced { mut g, from } = t;
    let mut children: Vec<Vec<Vec<usize>>> = inputs.iter().map(|x| vec![Vec::new(); x.0.faces.len()]).collect();
    for (k, ps) in from.iter().enumerate() {
        ps.iter().for_each(|&(s, f)| children[s][f].push(k));
    }
    let mut used: FxSet<u32> = FxSet::default();
    let mut kept = vec![false; g.faces.len()];
    for (k, ps) in from.iter().enumerate() {
        let followed: Vec<_> = ps.iter().filter(|p| inputs[p.0].1).collect();
        let tag = match followed.as_slice() {
            &[&(s, f)] if children[s][f].len() == 1 && same(inputs[s].0, f, &g, k) && used.insert(inputs[s].0.faces[f].tag) => {
                kept[k] = true;
                inputs[s].0.faces[f].tag
            }
            _ => new_tag(),
        };
        g.faces[k].tag = tag;
    }
    let hash = |k: usize| f64::from(g.faces[k].tag);
    let (mut modified, mut deleted, mut unchanged) = (Vec::new(), Vec::new(), Vec::new());
    for (s, (h, _)) in inputs.iter().enumerate().filter(|x| x.1.1) {
        for (f, to) in children[s].iter().enumerate() {
            let from = f64::from(h.faces[f].tag);
            match to.as_slice() {
                [] => deleted.push(from),
                [k] if kept[*k] => unchanged.push(from),
                _ => modified.push((from, to.iter().map(|&k| hash(k)).collect::<Vec<_>>())),
            }
        }
    }
    let new: Vec<f64> = (0..g.faces.len()).filter(|&k| from[k].iter().all(|p| !inputs[p.0].1)).map(hash).collect();
    out.push(put(Item::Body(Rc::new(g))));
    out.push(modified.len() as f64);
    for (from, to) in &modified {
        out.push(*from);
        list(out, to);
    }
    list(out, &new);
    list(out, &deleted);
    list(out, &unchanged);
}

/// A moved copy: every face changed, in the same order.
pub fn moved(out: &mut Vec<f64>, was: &GBrep, mut g: GBrep) {
    name_all(&mut g);
    let tags: Vec<_> = was.faces.iter().zip(&g.faces).map(|(a, b)| (a.tag, b.tag)).collect();
    out.push(put(Item::Body(Rc::new(g))));
    out.push(tags.len() as f64);
    for (a, b) in tags {
        out.extend([f64::from(a), 1.0, f64::from(b)]);
    }
    out.extend([0.0; 3]);
}

/// The first body as it is, the second beside it.
pub fn beside(out: &mut Vec<f64>, mut g: GBrep, b: &GBrep) {
    let n = g.faces.len();
    let taken: FxSet<u32> = g.faces.iter().map(|f| f.tag).collect();
    bzk::gprim::add_to(&mut g, b);
    g.faces[n..].iter_mut().filter(|f| taken.contains(&f.tag)).for_each(|f| f.tag = new_tag());
    let tags: Vec<f64> = g.faces.iter().map(|f| f64::from(f.tag)).collect();
    out.push(put(Item::Body(Rc::new(g))));
    out.push(0.0);
    list(out, &tags[n..]);
    list(out, &[]);
    list(out, &tags[..n]);
}
