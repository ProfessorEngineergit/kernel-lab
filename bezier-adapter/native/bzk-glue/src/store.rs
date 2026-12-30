//! The shapes held between calls, named by id. A face carries its hash (`GFace::tag`), which it
//! keeps for as long as nothing changes it, also in another body.

pub use crate::body::{Body, Solid};
use bzk::fxhash::{FxMap, FxSet};
use bzk::gbrep::*;
use bzk::geom::*;
use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap};
use std::rc::{Rc, Weak};

pub type R<T> = Result<T, String>;

/// A body, or something on one of its solids.
#[derive(Clone)]
pub enum Item {
    Body(Rc<Body>),
    Face(Rc<Solid>, usize),
    Edge(Rc<Solid>, usize),
    Vertex(Rc<Solid>, usize),
}

#[derive(Default)]
pub struct Store {
    /// A body of this call has a place that is no number: the call is refused.
    pub broken: bool,
    items: Vec<Option<Item>>,
    /// The last import, kept for the next time it is asked for.
    pub kept: Option<Rc<Body>>,
    pub file: Vec<u8>,
    /// The assembly that is read in packets, with its text.
    pub split: Option<(Box<[u8]>, Vec<bzk::stepin::Packet>)>,
    /// Parts of the next import that another instance has read.
    pub read: Vec<(u32, bzk::stepin::Part)>,
    pub out: Vec<f64>,
    tags: u32,
    /// The places of described faces by hash. They stay for as long as a body with them is held: a
    /// caller may come back to an earlier state of a body with the ids it was given then.
    described: FxMap<u32, usize>,
    /// Solids with described faces that no body held has any more, since the last description.
    gone: Vec<Rc<Solid>>,
    /// The body looked at last, and its solids: what is on two of them has nothing in common, however
    /// close they lie.
    seen: (Weak<Body>, FxSet<*const Solid>),
    /// The solids on their way to another instance (`hand_over`) or from one.
    moving: Vec<Rc<Solid>>,
}

/// The solids of a store by the numbers they travel under, from 1.
#[derive(Default)]
struct Load {
    at: HashMap<*const Solid, u32>,
    solids: Vec<Rc<Solid>>,
}

impl Load {
    fn place(&mut self, g: &Rc<Solid>) -> u32 {
        *self.at.entry(Rc::as_ptr(g)).or_insert_with(|| {
            self.solids.push(g.clone());
            self.solids.len() as u32
        })
    }
    /// How many solids a body has, and which; 0 for none.
    fn body(&mut self, g: Option<&Rc<Body>>, out: &mut Vec<u32>) {
        let parts = g.map_or(&[][..], |g| g.parts.as_slice());
        out.push(parts.len() as u32);
        out.extend(parts.iter().map(|p| self.place(p)));
    }
}

impl Store {
    /// Everything held but the solids themselves, as numbers. The solids follow one by one
    /// (`moving`), each once, however many shapes are parts of it.
    pub fn hand_over(&mut self) -> Vec<u32> {
        let mut load = Load::default();
        let mut out = vec![self.tags];
        load.body(self.kept.as_ref(), &mut out);
        out.push(self.items.len() as u32);
        for item in &self.items {
            let (kind, g, k) = match item {
                None => { out.push(0); continue }
                Some(Item::Body(g)) => { out.push(1); load.body(Some(g), &mut out); continue }
                Some(Item::Face(g, k)) => (2, g, k),
                Some(Item::Edge(g, k)) => (3, g, k),
                Some(Item::Vertex(g, k)) => (4, g, k),
            };
            out.extend([kind, load.place(g), *k as u32]);
        }
        out.push(self.described.len() as u32);
        self.described.iter().for_each(|(&tag, &item)| out.extend([tag, item as u32]));
        out.push(self.gone.len() as u32);
        out.extend(self.gone.iter().map(|g| load.place(g)));
        let seen = self.seen.0.upgrade();
        out.push(self.items.iter().position(|x| matches!((x, &seen), (Some(Item::Body(g)), Some(s)) if Rc::ptr_eq(g, s))).map_or(0, |i| i as u32 + 1));
        self.moving = load.solids;
        out
    }

    /// How many solids are on their way.
    pub fn moving(&self) -> usize { self.moving.len() }

    pub fn on_the_move(&self, k: usize) -> R<Rc<Solid>> {
        self.moving.get(k).cloned().ok_or_else(|| "no such solid".into())
    }

    pub fn arrive(&mut self, g: GBrep) {
        self.moving.push(Rc::new(g.into()));
    }

    /// Takes the place of the store `hand_over` described, once all of its solids have arrived.
    pub fn take_over(&mut self, head: &[u32]) -> R<()> {
        let solids = std::mem::take(&mut self.moving);
        let mut head = head.iter().copied();
        let mut next = || head.next().map(|x| x as usize).ok_or("a cut-off store");
        let solid = |k: usize| solids.get(k.wrapping_sub(1)).cloned().ok_or("a missing solid");
        let body = |next: &mut dyn FnMut() -> Result<usize, &'static str>| -> Result<Option<Rc<Body>>, &'static str> {
            let n = next()?;
            let parts = (0..n).map(|_| solid(next()?)).collect::<Result<Vec<_>, _>>()?;
            Ok((n > 0).then(|| Rc::new(Body::of(parts))))
        };
        let mut new = Store { tags: next()? as u32, ..Store::default() };
        new.kept = body(&mut next)?;
        for _ in 0..next()? {
            let kind = next()?;
            new.items.push(match kind {
                0 => None,
                1 => body(&mut next)?.map(Item::Body),
                _ => {
                    let (g, k) = (solid(next()?)?, next()?);
                    Some(match kind { 2 => Item::Face(g, k), 3 => Item::Edge(g, k), _ => Item::Vertex(g, k) })
                }
            });
        }
        for _ in 0..next()? {
            new.described.insert(next()? as u32, next()?);
        }
        for _ in 0..next()? {
            new.gone.push(solid(next()?)?);
        }
        if let Some(Some(Item::Body(g))) = new.items.get(next()?.wrapping_sub(1)).cloned() {
            new.see(&g);
        }
        *self = new;
        Ok(())
    }

    fn see(&mut self, b: &Rc<Body>) {
        self.seen = (Rc::downgrade(b), b.parts.iter().map(Rc::as_ptr).collect());
    }

    /// Every solid some body held has, each once.
    fn held(&self) -> FxMap<*const Solid, Rc<Solid>> {
        let bodies = self.items.iter().filter_map(|x| if let Some(Item::Body(g)) = x { Some(g) } else { None });
        bodies.chain(&self.kept).flat_map(|g| &g.parts).map(|p| (Rc::as_ptr(p), p.clone())).collect()
    }

    /// The described faces that are looked up on this solid, and not on a newer one.
    fn left_on(&self, old: &Rc<Solid>) -> Vec<usize> {
        let held = |x: &Option<Item>, f: usize| matches!(x, Some(Item::Face(g, k)) if Rc::ptr_eq(g, old) && *k == f);
        (0..old.faces.len()).filter(|&f| self.described.get(&old.faces[f].tag).is_some_and(|&i| held(&self.items[i], f))).collect()
    }

    /// Takes the described faces off solids no body has any more. One that is on another solid held
    /// is looked up there from now on. Any other nobody can come back to: kept, each state of a
    /// large body that is built anew would leave a whole body behind.
    fn retire(&mut self, old: Vec<Rc<Solid>>) {
        let mut left: FxSet<u32> = old.iter().flat_map(|g| self.left_on(g).into_iter().map(|f| g.faces[f].tag)).collect();
        if left.is_empty() {
            return;
        }
        for g in self.held().into_values() {
            for (f, face) in g.faces.iter().enumerate() {
                if left.remove(&face.tag) {
                    self.items[self.described[&face.tag]] = Some(Item::Face(g.clone(), f));
                }
            }
        }
        for tag in left {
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

pub fn get(id: f64) -> R<Item> {
    with(|s| s.items.get((id as usize).wrapping_sub(1)).and_then(|x| x.clone())).ok_or_else(|| "that shape no longer exists".to_string())
}

/// The faces of a body, for the caller to hold without disposing of them: a face nothing has
/// changed gets the id it had in the last description, whatever body it is in now. The ids last as
/// long as a body with the face is held, and until the next description.
pub fn put_faces<'a>(parts: impl IntoIterator<Item = &'a Rc<Solid>>) -> Vec<f64> {
    with(|s| {
        let mut ids = Vec::new();
        for g in parts {
            for (f, face) in g.faces.iter().enumerate() {
                let id = *s.described.entry(face.tag).or_insert(s.items.len());
                // The newest solid with it: older ones need not be kept for it.
                if id == s.items.len() {
                    s.items.push(Some(Item::Face(g.clone(), f)));
                } else if !matches!(&s.items[id], Some(Item::Face(h, k)) if Rc::ptr_eq(h, g) && *k == f) {
                    s.items[id] = Some(Item::Face(g.clone(), f));
                }
                ids.push((id + 1) as f64);
            }
        }
        let old = std::mem::take(&mut s.gone);
        s.retire(old);
        ids
    })
}

/// The same for all of a body, which counts as the one looked at from now on.
pub fn describe(b: &Rc<Body>) -> Vec<f64> {
    with(|s| s.see(b));
    put_faces(&b.parts)
}

/// The same with the ids of some of its solids alone.
pub fn describe_some(b: &Rc<Body>, which: &[usize]) -> Vec<f64> {
    with(|s| s.see(b));
    put_faces(which.iter().map(|&s| &b.parts[s]))
}

/// Whether these are two solids of the body looked at last.
pub fn side_by_side(a: &Rc<Solid>, b: &Rc<Solid>) -> bool {
    !Rc::ptr_eq(a, b) && with(|s| s.seen.0.strong_count() > 0 && [a, b].iter().all(|p| s.seen.1.contains(&Rc::as_ptr(p))))
}

/// Lets go of a shape the caller held. Described faces stay (`put_faces`).
pub fn dispose(id: usize) {
    with(|s| {
        let Some(slot) = s.items.get_mut(id.wrapping_sub(1)) else { return };
        if matches!(slot, Some(Item::Face(g, f)) if s.described.get(&g.faces[*f].tag).is_some_and(|d| d + 1 == id)) {
            return;
        }
        let Some(Item::Body(old)) = slot.take() else { return };
        let held = s.held();
        // Only a solid with described faces has something to leave behind.
        let gone = old.parts.iter().filter(|p| !held.contains_key(&Rc::as_ptr(p)) && !s.left_on(p).is_empty()).cloned().collect::<Vec<_>>();
        s.gone.extend(gone);
    });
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

/// Every body an operation makes is seen here before it is kept.
pub fn look(g: &GBrep) {
    if !g.in_numbers() {
        with(|s| s.broken = true);
    }
}

/// Gives every face a hash of its own.
pub fn name_all(g: &mut GBrep) {
    look(g);
    g.faces.iter_mut().for_each(|f| f.tag = new_tag());
}

/// Keeps a body all of whose faces are new.
pub fn new_body(mut g: GBrep) -> f64 {
    name_all(&mut g);
    put(Item::Body(Rc::new(Body::new(g))))
}

/// A body by its solids; a face stands for itself alone.
pub fn body(id: f64) -> R<Rc<Body>> {
    match get(id)? {
        Item::Body(g) => Ok(g),
        Item::Face(g, f) => Ok(Rc::new(Body::new(part(&g, &[f])))),
        _ => Err("expected a solid or a face".into()),
    }
}

/// A body in one, for what looks at all of it.
pub fn whole(id: f64) -> R<Rc<Solid>> { Ok(body(id)?.whole()) }

pub fn face(id: f64) -> R<(Rc<Solid>, usize)> {
    match get(id)? {
        Item::Face(g, f) => Ok((g, f)),
        Item::Body(g) if g.faces() == 1 => Ok((g.whole(), 0)),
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
    along(e, g, 0.5)
}

/// The point this share of the way along an edge.
pub fn along(e: &GEdge, g: &GBrep, part: f64) -> P3 {
    e.curve.as_ref().map_or(g.verts[e.v0].p, |c| c.at(e.t0 + part * (e.t1 - e.t0)))
}

/// The faces of a body by their hashes.
pub fn by_hash(g: &GBrep) -> FxMap<u32, usize> {
    g.faces.iter().enumerate().map(|(i, f)| (f.tag, i)).collect()
}

/// What the picked things are on one solid of a body.
#[derive(Default)]
pub struct Picks {
    pub faces: Vec<usize>,
    pub edges: Vec<usize>,
    pub verts: Vec<usize>,
}

/// The picked things by the solids of a body they are on. They may have been picked on another
/// body that shares these faces with it.
pub fn picks(b: &Body, ids: &[f64]) -> R<BTreeMap<usize, Picks>> {
    let mut out: BTreeMap<usize, Picks> = BTreeMap::new();
    let part: FxMap<*const Solid, usize> = b.parts.iter().enumerate().map(|(i, p)| (Rc::as_ptr(p), i)).collect();
    let known = std::cell::OnceCell::new();
    let here = |tag: u32| {
        let known = known.get_or_init(|| b.parts.iter().enumerate().flat_map(|(i, p)| p.faces.iter().enumerate().map(move |(f, x)| (x.tag, (i, f)))).collect::<FxMap<_, _>>());
        known.get(&tag).copied()
    };
    for &id in ids {
        match get(id)? {
            Item::Face(h, f) => {
                let (i, f) = part.get(&Rc::as_ptr(&h)).map(|&i| (i, f)).or_else(|| here(h.faces[f].tag)).ok_or("a face of another shape")?;
                out.entry(i).or_default().faces.push(f);
            }
            Item::Edge(h, e) => {
                if let Some(&i) = part.get(&Rc::as_ptr(&h)) {
                    out.entry(i).or_default().edges.push(e);
                    continue;
                }
                let p = middle(&h.edges[e], &h);
                let mut want: Vec<(usize, usize)> = Vec::new();
                for f in h.faces.iter().filter(|f| f.wires.iter().flatten().any(|u| u.0 == e)) {
                    want.push(here(f.tag).ok_or("an edge of another shape")?);
                }
                let i = want.first().filter(|x| want.iter().all(|y| y.0 == x.0)).ok_or("an edge of another shape")?.0;
                let g = &b.parts[i];
                let around = sides(g);
                let on = |e: &usize| want.iter().all(|f| around[*e].contains(&f.1));
                let near = (0..g.edges.len()).filter(on).min_by(|&a, &b| dist(middle(&g.edges[a], g), p).total_cmp(&dist(middle(&g.edges[b], g), p)));
                out.entry(i).or_default().edges.push(near.filter(|&e| dist(middle(&g.edges[e], g), p) < 1e-4).ok_or("an edge of another shape")?);
            }
            Item::Vertex(h, v) => {
                if let Some(&i) = part.get(&Rc::as_ptr(&h)) {
                    out.entry(i).or_default().verts.push(v);
                    continue;
                }
                let p = h.verts[v].p;
                let all = b.parts.iter().enumerate().flat_map(|(i, g)| g.verts.iter().enumerate().map(move |(v, x)| (dist(x.p, p), i, v)));
                let (_, i, v) = all.min_by(|a, b| a.0.total_cmp(&b.0)).filter(|x| x.0 < 1e-4).ok_or("a corner of another shape")?;
                out.entry(i).or_default().verts.push(v);
            }
            Item::Body(_) => return Err("expected faces, edges or corners".into()),
        }
    }
    for p in out.values_mut() {
        for v in [&mut p.faces, &mut p.edges, &mut p.verts] {
            v.sort_unstable();
            v.dedup();
        }
    }
    Ok(out)
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_store_held_by_an_operation_that_stopped_can_be_read_again() {
        let id = put(Item::Body(Rc::new(Body::new(GBrep::default()))));
        // What a trap leaves behind: the borrow is never given back.
        STORE.with(|s| std::mem::forget(s.borrow_mut()));
        let_go();
        assert!(get(id).is_ok());
        let_go();
        assert!(put(Item::Body(Rc::new(Body::new(GBrep::default())))) > id);
    }

    /// A box whose last face is another one in each state, and its id.
    fn state(last: u32) -> (Rc<Body>, f64) {
        let mut g = bzk::gprim::box_brep([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0; 3]);
        g.faces.iter_mut().zip(1..).for_each(|(f, tag)| f.tag = tag);
        g.faces[5].tag = last;
        let g = Rc::new(Body::new(g));
        let id = put(Item::Body(g.clone()));
        (g, id)
    }

    #[test]
    fn faces_go_with_the_last_body_that_has_them() {
        let (mut ids, mut faces) = (Vec::new(), Vec::new());
        for k in 0..4 {
            let (g, id) = state(100 + k);
            ids.push(id);
            faces.push(put_faces(&g.parts));
        }
        assert!(faces.iter().all(|f| f[..5] == faces[0][..5]), "an unchanged face keeps its id");
        assert_eq!(count(), 4 + 5 + 4);
        // Out of order, as an undo does: the newest goes, an older one stays and is looked at again.
        dispose(ids[3] as usize);
        dispose(ids[0] as usize);
        let (g, id) = state(104);
        let new = put_faces(&g.parts);
        assert_eq!(new[..5], faces[0][..5]);
        assert_eq!(count(), 3 + 5 + 3);
        assert!(get(faces[0][5]).is_err() && get(faces[3][5]).is_err());
        assert!(faces[1].iter().chain(&faces[2]).all(|&f| get(f).is_ok()));
        // Whatever still had the shared faces: they are read in a body that is left.
        dispose(id as usize);
        dispose(ids[2] as usize);
        put_faces(&state(105).0.parts);
        assert!(faces[1].iter().all(|&f| get(f).is_ok()));
        assert!(get(faces[2][5]).is_err());
    }
}
