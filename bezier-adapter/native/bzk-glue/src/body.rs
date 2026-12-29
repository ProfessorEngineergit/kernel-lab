//! A body as the solids it is made of, each on its own. What a step leaves alone is the very same
//! solid in the next body: nothing of it is copied, however large the assembly.

use bzk::fxhash::FxMap;
use bzk::gbrep::*;
use bzk::gextent::{bounds, loose_bounds, Extent};
use std::cell::{OnceCell, RefCell};
use std::ops::Deref;
use std::rc::{Rc, Weak};

/// One solid with all its hollows, or a body that is none, and what was measured on it. It never changes.
#[derive(Default)]
pub struct Solid {
    g: GBrep,
    loose: OnceCell<Extent>,
    tight: OnceCell<Extent>,
    corners: OnceCell<Extent>,
}

impl Deref for Solid {
    type Target = GBrep;
    fn deref(&self) -> &GBrep { &self.g }
}

impl From<GBrep> for Solid {
    fn from(g: GBrep) -> Solid { Solid { g, ..Solid::default() } }
}

impl Solid {
    /// A box it surely lies in, quickly.
    pub fn about(&self) -> Extent {
        *self.tight.get().unwrap_or_else(|| self.loose.get_or_init(|| if self.solids.len() == 1 { loose_bounds(&self.g, 0) } else { bounds(&self.g) }))
    }
    /// The box of its corners and of the middle of each edge (a ring has one corner): near enough to
    /// tell how large it is.
    pub fn corners(&self) -> Extent {
        *self.corners.get_or_init(|| {
            let middles = self.edges.iter().filter_map(|e| e.curve.as_ref().map(|c| c.at((e.t0 + e.t1) / 2.)));
            let mut b = Extent::empty();
            self.verts.iter().map(|v| v.p).chain(middles).for_each(|p| b.put(p));
            b
        })
    }
    pub fn bounds(&self) -> Extent { *self.tight.get_or_init(|| bounds(&self.g)) }
}

pub struct Body {
    pub parts: Vec<Rc<Solid>>,
    /// The number of each part's first face in the body, and how many there are.
    at: Vec<usize>,
    whole: RefCell<Weak<Solid>>,
}

impl Body {
    pub fn of(parts: Vec<Rc<Solid>>) -> Body {
        let mut at = vec![0];
        parts.iter().for_each(|p| at.push(at[at.len() - 1] + p.faces.len()));
        Body { parts, at, whole: RefCell::default() }
    }
    /// The solids of a body, each taken out of it.
    pub fn new(g: GBrep) -> Body {
        if g.solids.len() < 2 {
            return Body::of(vec![Rc::new(g.into())]);
        }
        Body::of(apart(g).into_iter().map(|g| Rc::new(g.into())).collect())
    }
    pub fn faces(&self) -> usize { self.at[self.parts.len()] }
    /// The number of a part's first face in the body.
    pub fn at(&self, part: usize) -> usize { self.at[part] }
    /// The part a face is on by its number in the body.
    pub fn part_of(&self, f: usize) -> usize { self.at.partition_point(|&a| a <= f) - 1 }
    /// A face by its number in the body: the part it is on, and its number there.
    pub fn face(&self, f: usize) -> (&Rc<Solid>, usize) {
        let p = self.part_of(f);
        (&self.parts[p], f - self.at[p])
    }
    pub fn tag(&self, f: usize) -> u32 {
        let (p, f) = self.face(f);
        p.faces[f].tag
    }
    /// All in one, for what looks at the body as a whole. Copied together anew unless somebody still has it.
    pub fn whole(&self) -> Rc<Solid> {
        if let [one] = self.parts.as_slice() {
            return one.clone();
        }
        if let Some(g) = self.whole.borrow().upgrade() {
            return g;
        }
        let g = Rc::new(self.joined().into());
        *self.whole.borrow_mut() = Rc::downgrade(&g);
        g
    }
    pub fn joined(&self) -> GBrep { bzk::gprim::merge_all(self.parts.iter().map(|p| &p.g)) }
    /// Every face with its part and its number there.
    pub fn each(&self) -> impl Iterator<Item = (&Rc<Solid>, usize)> { self.parts.iter().flat_map(|p| (0..p.faces.len()).map(move |f| (p, f))) }
    pub fn tags(&self) -> impl Iterator<Item = u32> + '_ { self.each().map(|(p, f)| p.faces[f].tag) }
    /// Exact, but worked out only for the parts that may reach its sides: of an assembly a few.
    pub fn bounds(&self) -> Extent {
        let mut b = Extent::empty();
        // How far a box reaches to one of the six sides.
        let reach = |b: &Extent, side: usize| if side < 3 { -b.lo[side] } else { b.hi[side - 3] };
        for side in 0..6 {
            let mut far: Vec<(f64, &Rc<Solid>)> = self.parts.iter().map(|p| (reach(&p.about(), side), p)).collect();
            far.sort_by(|a, b| b.0.total_cmp(&a.0));
            for (most, p) in far {
                if most <= reach(&b, side) {
                    break;
                }
                let c = p.bounds();
                if c.lo[0] <= c.hi[0] {
                    b.put(c.lo);
                    b.put(c.hi);
                }
            }
        }
        b
    }
}

/// The solids of a body one by one. Where each has its own faces and edges they are moved, not copied.
fn apart(g: GBrep) -> Vec<GBrep> {
    const NONE: usize = usize::MAX;
    let mut owner = vec![NONE; g.edges.len()];
    let mut own = true;
    for (s, shells) in g.solids.iter().enumerate() {
        for &(e, _) in shells.iter().flat_map(|&h| &g.shells[h]).flat_map(|&f| g.faces[f].wires.iter().flatten()) {
            own &= owner[e] == NONE || owner[e] == s;
            owner[e] = s;
        }
    }
    let faces: usize = g.solids.iter().flatten().map(|&h| g.shells[h].len()).sum();
    if !own || faces != g.faces.len() {
        return (0..g.solids.len()).map(|s| solids(&g, &[s])).collect();
    }
    let mut place = vec![NONE; g.faces.len()];
    let mut faces: Vec<Option<GFace>> = g.faces.into_iter().map(Some).collect();
    let mut edges: Vec<Option<GEdge>> = g.edges.into_iter().map(Some).collect();
    let mut now = vec![NONE; edges.len()];
    let mut out = Vec::with_capacity(g.solids.len());
    for shells in &g.solids {
        let mut one = GBrep::default();
        for &h in shells {
            let from = one.faces.len();
            for &f in &g.shells[h] {
                place[f] = one.faces.len();
                // Each face is in one shell, as many as there are being told above.
                one.faces.extend(faces[f].take());
            }
            one.shells.push((from..one.faces.len()).collect());
        }
        one.solids.push((0..one.shells.len()).collect());
        let mut corners: FxMap<usize, usize> = FxMap::default();
        for (e, _) in one.faces.iter_mut().flat_map(|f| f.wires.iter_mut().flatten()) {
            if let Some(mut x) = edges[*e].take() {
                for v in [&mut x.v0, &mut x.v1] {
                    *v = *corners.entry(*v).or_insert_with(|| {
                        one.verts.push(g.verts[*v].clone());
                        one.verts.len() - 1
                    });
                }
                x.pcs.iter_mut().for_each(|p| p.0 = place[p.0]);
                now[*e] = one.edges.len();
                one.edges.push(x);
            }
            *e = now[*e];
        }
        out.push(one);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_body_taken_apart_and_joined_is_the_same() {
        let cube = |x: f64| bzk::gprim::box_brep([x, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0; 3]);
        let mut g = bzk::gprim::merge_all(&[cube(0.0), cube(2.0), cube(4.0)]);
        g.faces.iter_mut().zip(1..).for_each(|(f, tag)| f.tag = tag);
        let (all, each) = (solids(&g, &[0, 1, 2]).to_occt(), (0..3).map(|s| solids(&g, &[s]).to_occt()).collect::<Vec<_>>());
        let b = Body::new(g);
        assert_eq!(b.parts.iter().map(|p| p.to_occt()).collect::<Vec<_>>(), each);
        assert_eq!((b.faces(), b.at(2)), (18, 12));
        assert!(b.tags().eq(1..=18));
        assert_eq!(b.whole().to_occt(), all);
        assert_eq!(b.bounds().hi, [5.0, 1.0, 1.0]);
    }

    #[test]
    fn the_box_of_many_parts_is_exact() {
        let ring = |o: [f64; 3], z: [f64; 3], m: f64| bzk::gprim::torus_brep(bzk::geom::Ax::new(o, z, None), m, 0.5);
        let mut g: Vec<GBrep> = (0..24).map(|k| ring([f64::from(k % 5), f64::from(k / 5), 0.0], [f64::from(k % 3), 1.0, f64::from(k % 2)], 1.0)).collect();
        g.extend([[1.0, 0.0, 0.2], [0.0, 1.0, 0.3], [0.1, 0.0, 1.0]].map(|z| ring([2.0; 3], z, 20.0)));
        let whole = bounds(&bzk::gprim::merge_all(&g));
        let b = Body::new(bzk::gprim::merge_all(&g));
        let got = b.bounds();
        assert!((0..3).all(|k| (got.lo[k] - whole.lo[k]).abs() < 1e-12 && (got.hi[k] - whole.hi[k]).abs() < 1e-12), "{got:?} {whole:?}");
        assert!(b.parts.iter().filter(|p| p.tight.get().is_some()).count() <= 3);
    }
}
