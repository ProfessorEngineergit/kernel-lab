//! The shapes held between calls, named by id. A face carries its hash (`GFace::tag`), which it
//! keeps for as long as nothing changes it, also in another body.

use bzk::gbrep::*;
use bzk::geom::*;
use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

pub type R<T> = Result<T, String>;

/// A body, or a part of one.
#[derive(Clone)]
pub enum Item {
    Body(Rc<GBrep>),
    Face(Rc<GBrep>, usize),
    Edge(Rc<GBrep>, usize),
    Vertex(Rc<GBrep>, usize),
}

#[derive(Default)]
pub struct Store {
    items: Vec<Option<Item>>,
    /// The last import, kept for the next time it is asked for.
    pub kept: Option<Rc<GBrep>>,
    pub file: Vec<u8>,
    pub out: Vec<f64>,
    tags: u32,
    /// The places of described faces by hash. They stay: a caller may come back to an earlier
    /// state of a body with the ids it was given then.
    described: HashMap<u32, usize>,
    /// Bodies let go of since the last description.
    gone: Vec<Rc<GBrep>>,
}


impl Store {
    /// Of a body let go of, keeps only the described faces that are not in a newer one.
    fn shrink(&mut self, old: &Rc<GBrep>) {
        let held = |x: &Option<Item>, f: usize| matches!(x, Some(Item::Face(g, k)) if Rc::ptr_eq(g, old) && *k == f);
        let left: Vec<usize> = (0..old.faces.len()).filter(|&f| self.described.get(&old.faces[f].tag).is_some_and(|&i| held(&self.items[i], f))).collect();
        if left.is_empty() || left.len() == old.faces.len() {
            return;
        }
        let small = Rc::new(part(old, &left));
        for (k, &f) in left.iter().enumerate() {
            self.items[self.described[&old.faces[f].tag]] = Some(Item::Face(small.clone(), k));
        }
    }
}

thread_local! {
    static STORE: RefCell<Store> = RefCell::new(Store::default());
}

pub fn with<T>(f: impl FnOnce(&mut Store) -> T) -> T {
    STORE.with(|s| f(&mut s.borrow_mut()))
}

pub fn put(item: Item) -> f64 {
    with(|s| {
        s.items.push(Some(item));
        s.items.len() as f64
    })
}

pub fn get(id: f64) -> R<Item> {
    with(|s| s.items.get((id as usize).wrapping_sub(1)).and_then(|x| x.clone())).ok_or_else(|| "that shape no longer exists".to_string())
}

pub fn drop_item(id: usize) {
    with(|s| {
        if let Some(slot) = s.items.get_mut(id.wrapping_sub(1)) {
            *slot = None;
        }
    });
}

/// The faces of a body, for the caller to hold without disposing of them: a face nothing has
/// changed gets the id it had in the last description, whatever body it is in now.
pub fn put_faces(g: &Rc<GBrep>) -> Vec<f64> {
    with(|s| {
        let ids = (0..g.faces.len()).map(|f| {
            let item = Some(Item::Face(g.clone(), f));
            let id = s.described.entry(g.faces[f].tag).or_insert(s.items.len());
            // The newest body holding it: older ones need not be kept for it.
            if *id == s.items.len() { s.items.push(item) } else { s.items[*id] = item }
            (*id + 1) as f64
        });
        let ids = ids.collect();
        for old in std::mem::take(&mut s.gone) {
            s.shrink(&old);
        }
        ids
    })
}

/// Lets go of a shape the caller held. Described faces stay (`put_faces`).
pub fn dispose(id: usize) {
    let described = with(|s| match s.items.get(id.wrapping_sub(1)) {
        Some(Some(Item::Body(g))) => {
            // Only a body with described faces has something to leave behind. Any other goes now: the
            // next description may never come, and an assembly holds hundreds of megabytes.
            let g = g.clone();
            let holds = |f: &GFace| s.described.get(&f.tag).is_some_and(|&i| matches!(&s.items[i], Some(Item::Face(h, _)) if Rc::ptr_eq(h, &g)));
            let left = g.faces.iter().filter(|f| holds(f)).count();
            if left > 0 && 2 * left < g.faces.len() {
                // A newer body has most of them already.
                s.shrink(&g);
            } else if left > 0 {
                s.gone.push(g);
            }
            false
        }
        Some(Some(Item::Face(g, f))) => s.described.get(&g.faces[*f].tag).is_some_and(|d| d + 1 == id),
        _ => false,
    });
    if !described {
        drop_item(id);
    }
}

pub fn count() -> usize {
    with(|s| s.items.iter().filter(|x| x.is_some()).count())
}

pub fn new_tag() -> u32 {
    with(|s| {
        s.tags += 1;
        s.tags
    })
}

/// Gives every face a hash of its own.
pub fn name_all(g: &mut GBrep) {
    g.faces.iter_mut().for_each(|f| f.tag = new_tag());
}

/// Keeps a body all of whose faces are new.
pub fn new_body(mut g: GBrep) -> f64 {
    name_all(&mut g);
    put(Item::Body(Rc::new(g)))
}

/// A body; a face stands for itself alone.
pub fn body(id: f64) -> R<Rc<GBrep>> {
    match get(id)? {
        Item::Body(g) => Ok(g),
        Item::Face(g, f) => Ok(Rc::new(part(&g, &[f]))),
        _ => Err("expected a solid or a face".into()),
    }
}

pub fn face(id: f64) -> R<(Rc<GBrep>, usize)> {
    match get(id)? {
        Item::Face(g, f) => Ok((g, f)),
        Item::Body(g) if g.faces.len() == 1 => Ok((g, 0)),
        _ => Err("expected a face".into()),
    }
}

/// The faces on each side of every edge.
pub fn sides(g: &GBrep) -> Vec<Vec<usize>> {
    let mut out = vec![Vec::new(); g.edges.len()];
    for (fi, f) in g.faces.iter().enumerate() {
        f.wires.iter().flatten().for_each(|&(e, _)| out[e].push(fi));
    }
    out
}

pub fn middle(e: &GEdge, g: &GBrep) -> P3 {
    e.curve.as_ref().map_or(g.verts[e.v0].p, |c| c.at(0.5 * (e.t0 + e.t1)))
}

/// The faces of a body by their hashes.
pub fn by_hash(g: &GBrep) -> HashMap<u32, usize> {
    g.faces.iter().enumerate().map(|(i, f)| (f.tag, i)).collect()
}

/// What the picked parts are in a body: they may have been picked on another one that shares
/// these faces with it.
#[derive(Default)]
pub struct Picks {
    pub faces: Vec<usize>,
    pub edges: Vec<usize>,
    pub verts: Vec<usize>,
}

pub fn picks(g: &Rc<GBrep>, ids: &[f64]) -> R<Picks> {
    let mut out = Picks::default();
    let known = std::cell::OnceCell::new();
    let here = |tag: u32| known.get_or_init(|| by_hash(g)).get(&tag).copied();
    let around = std::cell::OnceCell::new();
    for &id in ids {
        match get(id)? {
            Item::Face(h, f) => out.faces.push(if Rc::ptr_eq(&h, g) { f } else { here(h.faces[f].tag).ok_or("a face of another shape")? }),
            Item::Edge(h, e) if Rc::ptr_eq(&h, g) => out.edges.push(e),
            Item::Edge(h, e) => {
                let p = middle(&h.edges[e], &h);
                let mut want: Vec<usize> = Vec::new();
                for (fi, f) in h.faces.iter().enumerate() {
                    if f.wires.iter().flatten().any(|u| u.0 == e) {
                        want.push(here(h.faces[fi].tag).ok_or("an edge of another shape")?);
                    }
                }
                let around = around.get_or_init(|| sides(g));
                let on = |e: &usize| want.iter().all(|f| around[*e].contains(f));
                let near = (0..g.edges.len()).filter(on).min_by(|&a, &b| dist(middle(&g.edges[a], g), p).total_cmp(&dist(middle(&g.edges[b], g), p)));
                out.edges.push(near.filter(|&e| dist(middle(&g.edges[e], g), p) < 1e-4).ok_or("an edge of another shape")?);
            }
            Item::Vertex(h, v) if Rc::ptr_eq(&h, g) => out.verts.push(v),
            Item::Vertex(h, v) => {
                let p = h.verts[v].p;
                let near = (0..g.verts.len()).min_by(|&a, &b| dist(g.verts[a].p, p).total_cmp(&dist(g.verts[b].p, p)));
                out.verts.push(near.filter(|&v| dist(g.verts[v].p, p) < 1e-4).ok_or("a corner of another shape")?);
            }
            Item::Body(_) => return Err("expected faces, edges or corners".into()),
        }
    }
    for v in [&mut out.faces, &mut out.edges, &mut out.verts] {
        v.sort_unstable();
        v.dedup();
    }
    Ok(out)
}
