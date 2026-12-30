//! Booleans already done, for as long as one blend takes: its ways overlap, and one that comes to the
//! same tool on the same solid would only do the same again. Off: BZK_NO_CUT_MEMORY.

use crate::fxhash::Fx;
use crate::gbool::BoolOp;
use crate::gbrep::GBrep;
use crate::geom::{Ax, Curve, P3, Surface};
use std::cell::{Cell, RefCell};
use std::hash::Hasher;

type R<T> = Result<T, String>;

/// More than one operation comes to.
const MOST: usize = 256;

thread_local! {
    static ON: Cell<bool> = const { Cell::new(false) };
    static DONE: RefCell<Vec<(u64, R<GBrep>)>> = const { RefCell::new(Vec::new()) };
}

/// Remembers while it lives, if it started that.
pub(crate) struct Memory(bool);
impl Drop for Memory {
    fn drop(&mut self) {
        if self.0 {
            ON.with(|x| x.set(false));
            DONE.with(|x| x.borrow_mut().clear());
        }
    }
}

pub(crate) fn start() -> Memory {
    if crate::budget::env_on!("BZK_NO_CUT_MEMORY") {
        return Memory(false);
    }
    let first = !ON.with(|x| x.replace(true));
    if first {
        // (Left over where a panic did not unwind.)
        DONE.with(|x| x.borrow_mut().clear());
    }
    Memory(first)
}

/// What `f` gives, or gave before for the same solids.
pub(crate) fn once(a: &GBrep, b: &GBrep, op: BoolOp, contact: bool, f: impl FnOnce() -> R<GBrep>) -> R<GBrep> {
    if !ON.with(|x| x.get()) {
        return f();
    }
    let mut h = Fx::default();
    h.write_usize(4 * (op as usize) + usize::from(contact));
    solid(&mut h, a);
    solid(&mut h, b);
    let key = h.finish();
    if let Some(r) = DONE.with(|x| x.borrow().iter().find(|x| x.0 == key).map(|x| x.1.clone())) {
        return r;
    }
    let r = f();
    // (One that ran out of time might get farther.)
    if r.is_ok() || crate::budget::check("").is_ok() {
        DONE.with(|x| {
            let mut x = x.borrow_mut();
            if x.len() < MOST {
                x.push((key, r.clone()));
            }
        });
    }
    r
}

fn numbers(h: &mut Fx, x: &[f64]) {
    x.iter().for_each(|x| h.write_u64(x.to_bits()));
}

fn axes(h: &mut Fx, a: &Ax) {
    [a.o, a.z, a.x, a.y].iter().for_each(|p: &P3| numbers(h, p));
}

fn curve(h: &mut Fx, c: &Curve) {
    match c {
        Curve::Line { p, d } => {
            h.write_usize(1);
            numbers(h, p);
            numbers(h, d);
        }
        Curve::Circle { ax, r } => {
            h.write_usize(2);
            axes(h, ax);
            numbers(h, &[*r]);
        }
        Curve::Ellipse { ax, a, b } => {
            h.write_usize(3);
            axes(h, ax);
            numbers(h, &[*a, *b]);
        }
        Curve::Nurbs(n) => {
            h.write_usize(4 + usize::from(n.periodic));
            h.write_usize(n.kn.deg);
            numbers(h, &n.kn.k);
            n.pw.iter().for_each(|p| numbers(h, p));
        }
    }
}

fn surface(h: &mut Fx, s: &Surface) {
    match s {
        Surface::Plane(a) => {
            h.write_usize(1);
            axes(h, a);
        }
        Surface::Cyl(a, r) | Surface::Sphere(a, r) => {
            h.write_usize(if matches!(s, Surface::Cyl(..)) { 2 } else { 3 });
            axes(h, a);
            numbers(h, &[*r]);
        }
        Surface::Cone(a, x, y) | Surface::Torus(a, x, y) => {
            h.write_usize(if matches!(s, Surface::Cone(..)) { 4 } else { 5 });
            axes(h, a);
            numbers(h, &[*x, *y]);
        }
        Surface::Nurbs(n) => {
            h.write_usize(6 + 2 * usize::from(n.uclosed) + usize::from(n.vclosed));
            [&n.ku, &n.kv].iter().for_each(|k| {
                h.write_usize(k.deg);
                numbers(h, &k.k);
            });
            n.pw.iter().for_each(|p| numbers(h, p));
        }
        Surface::Extrusion(c, d) => {
            h.write_usize(10);
            curve(h, c);
            numbers(h, d);
        }
        Surface::Revolution(c, o, d) => {
            h.write_usize(11);
            curve(h, c);
            numbers(h, o);
            numbers(h, d);
        }
    }
}

fn solid(h: &mut Fx, g: &GBrep) {
    [g.verts.len(), g.edges.len(), g.faces.len()].iter().for_each(|&n| h.write_usize(n));
    for v in &g.verts {
        numbers(h, &v.p);
        numbers(h, &[v.tol]);
    }
    for e in &g.edges {
        numbers(h, &[e.t0, e.t1, e.tol]);
        h.write_usize(e.v0);
        h.write_usize(e.v1);
        match &e.curve {
            Some(c) => curve(h, c),
            None => h.write_usize(0),
        }
    }
    for f in &g.faces {
        surface(h, &f.surf);
        numbers(h, &[f.tol]);
        h.write_usize(2 * f.tag as usize + usize::from(f.rev));
        for w in &f.wires {
            h.write_usize(w.len());
            w.iter().for_each(|u| h.write_usize(2 * u.0 + usize::from(u.1)));
        }
    }
    for s in g.shells.iter().chain(&g.solids) {
        h.write_usize(s.len());
        s.iter().for_each(|&x| h.write_usize(x));
    }
}
