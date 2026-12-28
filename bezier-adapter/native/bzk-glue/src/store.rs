//! The shapes held between calls, named by id. A face carries its hash (`GFace::tag`), which it
//! keeps for as long as nothing changes it, also in another body.

use bzk::gbrep::*;
use bzk::geom::*;
use std::cell::RefCell;
use bzk::fxhash::FxMap;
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
    /// Solids of a body taken out by number and not built yet, by the id they were given. What a
    /// step leaves alone is often only put back beside the rest, or not looked at again.
    rests: FxMap<usize, (Rc<GBrep>, Vec<usize>)>,
    /// The last import, kept for the next time it is asked for.
    pub kept: Option<Rc<GBrep>>,
    pub file: Vec<u8>,
    pub out: Vec<f64>,
    tags: u32,
    /// The places of described faces by hash. They stay for as long as a body with them is held: a
    /// caller may come back to an earlier state of a body with the ids it was given then.
    described: FxMap<u32, usize>,
    /// Bodies let go of since the last description.
    gone: Vec<Rc<GBrep>>,
    /// The bodies on their way to another instance (`hand_over`) or from one.
    moving: Vec<Rc<GBrep>>,
}

impl Store {
    /// Everything held but the bodies themselves, as numbers. The bodies follow one by one
    /// (`moving`), each once, however many shapes are parts of it.
    pub fn hand_over(&mut self) -> Vec<u32> {
        for (id, (g, which)) in std::mem::take(&mut self.rests) {
            self.items[id - 1] = Some(Item::Body(Rc::new(solids(&g, &which))));
        }
        let mut at: HashMap<*const GBrep, u32> = HashMap::new();
        let mut bodies = Vec::new();
        let mut place = |g: &Rc<GBrep>| {
            *at.entry(Rc::as_ptr(g)).or_insert_with(|| {
                bodies.push(g.clone());
                bodies.len() as u32
            })
        };
        let mut out = vec![self.tags, self.kept.as_ref().map_or(0, &mut place), self.items.len() as u32];
        for item in &self.items {
            out.extend(match item {
                None => [0; 3],
                Some(Item::Body(g)) => [1, place(g), 0],
                Some(Item::Face(g, k)) => [2, place(g), *k as u32],
                Some(Item::Edge(g, k)) => [3, place(g), *k as u32],
                Some(Item::Vertex(g, k)) => [4, place(g), *k as u32],
            });
        }
        out.push(self.described.len() as u32);
        self.described.iter().for_each(|(&tag, &item)| out.extend([tag, item as u32]));
        out.push(self.gone.len() as u32);
        out.extend(self.gone.iter().map(&mut place));
        self.moving = bodies;
        out
    }

    /// How many bodies are on their way.
    pub fn moving(&self) -> usize { self.moving.len() }

    pub fn body_on_the_move(&self, k: usize) -> R<Rc<GBrep>> {
        self.moving.get(k).cloned().ok_or_else(|| "no such body".into())
    }

    pub fn arrive(&mut self, g: GBrep) {
        self.moving.push(Rc::new(g));
    }

    /// Takes the place of the store `hand_over` described, once all of its bodies have arrived.
    pub fn take_over(&mut self, head: &[u32]) -> R<()> {
        let bodies = std::mem::take(&mut self.moving);
        let mut head = head.iter().copied();
        let mut next = || head.next().map(|x| x as usize).ok_or("a cut-off store");
        let body = |k: usize| bodies.get(k.wrapping_sub(1)).cloned().ok_or("a missing body");
        let mut new = Store { tags: next()? as u32, ..Store::default() };
        new.kept = match next()? {
            0 => None,
            k => Some(body(k)?),
        };
        for _ in 0..next()? {
            let (kind, g, k) = (next()?, next()?, next()?);
            new.items.push(match kind {
                0 => None,
                1 => Some(Item::Body(body(g)?)),
                2 => Some(Item::Face(body(g)?, k)),
                3 => Some(Item::Edge(body(g)?, k)),
                _ => Some(Item::Vertex(body(g)?, k)),
            });
        }
        for _ in 0..next()? {
            new.described.insert(next()? as u32, next()?);
        }
        for _ in 0..next()? {
            new.gone.push(body(next()?)?);
        }
        *self = new;
        Ok(())
    }

    /// The described faces that are looked up in this body, and not in a newer one.
    fn left_in(&self, old: &Rc<GBrep>) -> Vec<usize> {
        let held = |x: &Option<Item>, f: usize| matches!(x, Some(Item::Face(g, k)) if Rc::ptr_eq(g, old) && *k == f);
        (0..old.faces.len()).filter(|&f| self.described.get(&old.faces[f].tag).is_some_and(|&i| held(&self.items[i], f))).collect()
    }

    /// Of a body let go of, keeps those faces alone, until the next description.
    fn shrink(&mut self, old: &Rc<GBrep>, left: &[usize]) {
        let small = Rc::new(part(old, left));
        for (k, &f) in left.iter().enumerate() {
            self.items[self.described[&old.faces[f].tag]] = Some(Item::Face(small.clone(), k));
        }
        self.gone.push(small);
    }

    /// Takes the described faces out of a body let go of. One that is in another body held is looked
    /// up there from now on. Any other nobody can come back to: kept, each state of a large body
    /// that is built anew would leave a whole body behind.
    fn retire(&mut self, old: &Rc<GBrep>) {
        let mut left: FxMap<u32, ()> = self.left_in(old).into_iter().map(|f| (old.faces[f].tag, ())).collect();
        let bodies = self.items.iter().filter_map(|x| match x {
            Some(Item::Body(g)) => Some(g),
            _ => None,
        });
        let bodies: Vec<Rc<GBrep>> = bodies.chain(self.rests.values().map(|x| &x.0)).chain(&self.kept).cloned().collect();
        for g in bodies {
            if left.is_empty() {
                return;
            }
            for (f, face) in g.faces.iter().enumerate() {
                if left.remove(&face.tag).is_some() {
                    self.items[self.described[&face.tag]] = Some(Item::Face(g.clone(), f));
                }
            }
        }
        for tag in left.into_keys() {
            if let Some(i) = self.described.remove(&tag) {
                self.items[i] = None;
            }
        }
    }
}

thread_local! {
    static STORE: RefCell<Store> = RefCell::new(Store::default());
}

pub fn with<T>(f: impl FnOnce(&mut Store) -> T) -> T {
    STORE.with(|s| f(&mut s.borrow_mut()))
}

/// After an operation that stopped in the middle: a store it held then is held for good, and nothing
/// would be readable any more, not even to carry the shapes over to a new instance.
pub fn let_go() {
    STORE.with(|s| {
        if s.try_borrow_mut().is_err() {
            // What held it is gone with its stack.
            unsafe {
                let store = std::ptr::read(s.as_ptr());
                std::ptr::write((s as *const RefCell<Store>).cast_mut(), RefCell::new(store));
            }
        }
    });
}

pub fn put(item: Item) -> f64 {
    with(|s| {
        s.items.push(Some(item));
        s.items.len() as f64
    })
}

/// Keeps these solids of a body without building them.
pub fn put_rest(g: Rc<GBrep>, which: Vec<usize>) -> f64 {
    with(|s| {
        s.items.push(None);
        s.rests.insert(s.items.len(), (g, which));
        s.items.len() as f64
    })
}

pub fn get(id: f64) -> R<Item> {
    if let Some((g, which)) = with(|s| s.rests.remove(&(id as usize))) {
        let item = Item::Body(Rc::new(solids(&g, &which)));
        with(|s| s.items[id as usize - 1] = Some(item));
    }
    with(|s| s.items.get((id as usize).wrapping_sub(1)).and_then(|x| x.clone())).ok_or_else(|| "that shape no longer exists".to_string())
}

pub fn drop_item(id: usize) {
    with(|s| {
        s.rests.remove(&id);
        if let Some(slot) = s.items.get_mut(id.wrapping_sub(1)) {
            *slot = None;
        }
    });
}

/// The faces of a body, for the caller to hold without disposing of them: a face nothing has
/// changed gets the id it had in the last description, whatever body it is in now. The ids last as
/// long as a body with the face is held, and until the next description.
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
            s.retire(&old);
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
            let left = s.left_in(&g);
            if !left.is_empty() && 2 * left.len() < g.faces.len() {
                // A newer body has most of them already.
                s.shrink(&g, &left);
            } else if !left.is_empty() {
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
    with(|s| s.items.iter().filter(|x| x.is_some()).count() + s.rests.len())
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

/// A body to change: a copy, unless it is only a choice of solids so far, which is built for it.
pub fn own(id: f64) -> R<GBrep> {
    match with(|s| s.rests.get(&(id as usize)).cloned()) {
        Some((g, which)) => Ok(solids(&g, &which)),
        None => Ok((*body(id)?).clone()),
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
pub fn by_hash(g: &GBrep) -> FxMap<u32, usize> {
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
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_store_held_by_an_operation_that_stopped_can_be_read_again() {
        let id = put(Item::Body(Rc::new(GBrep::default())));
        // What a trap leaves behind: the borrow is never given back.
        STORE.with(|s| std::mem::forget(s.borrow_mut()));
        let_go();
        assert!(get(id).is_ok());
        let_go();
        assert!(put(Item::Body(Rc::new(GBrep::default()))) > id);
    }

    /// A box whose last face is another one in each state, and its id.
    fn state(last: u32) -> (Rc<GBrep>, f64) {
        let mut g = bzk::gprim::box_brep([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0; 3]);
        g.faces.iter_mut().zip(1..).for_each(|(f, tag)| f.tag = tag);
        g.faces[5].tag = last;
        let g = Rc::new(g);
        let id = put(Item::Body(g.clone()));
        (g, id)
    }

    #[test]
    fn faces_go_with_the_last_body_that_has_them() {
        let (mut ids, mut faces) = (Vec::new(), Vec::new());
        for k in 0..4 {
            let (g, id) = state(100 + k);
            ids.push(id);
            faces.push(put_faces(&g));
        }
        assert!(faces.iter().all(|f| f[..5] == faces[0][..5]), "an unchanged face keeps its id");
        assert_eq!(count(), 4 + 5 + 4);
        // Out of order, as an undo does: the newest goes, an older one stays and is looked at again.
        dispose(ids[3] as usize);
        dispose(ids[0] as usize);
        let (g, id) = state(104);
        let new = put_faces(&g);
        assert_eq!(new[..5], faces[0][..5]);
        assert_eq!(count(), 3 + 5 + 3);
        assert!(get(faces[0][5]).is_err() && get(faces[3][5]).is_err());
        assert!(faces[1].iter().chain(&faces[2]).all(|&f| get(f).is_ok()));
        // Whatever still had the shared faces: they are read in a body that is left.
        dispose(id as usize);
        dispose(ids[2] as usize);
        put_faces(&state(105).0);
        assert!(faces[1].iter().all(|&f| get(f).is_ok()));
        assert!(get(faces[2][5]).is_err());
    }
}
