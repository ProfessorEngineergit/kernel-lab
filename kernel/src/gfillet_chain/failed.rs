//! Attempts at a blend that failed, for as long as one operation takes: its ways overlap, and one that
//! comes to the runs of an earlier one would only find out the same again. Off: BZK_NO_BLEND_MEMORY.

use super::*;
use crate::fxhash::Fx;
use std::cell::RefCell;
use std::hash::Hasher;

/// The error, and what the attempt left for the ways after it.
type Told = (String, [Option<P3>; 2], bool);

/// How long all other ways may take together once the direct one has failed: of the blends that come out,
/// none in the development sets takes a tenth of that.
const OTHER_WAYS: std::time::Duration = std::time::Duration::from_millis(1500);

thread_local! {
    /// Until when, and what the direct way said.
    static UNTIL: RefCell<Option<(std::time::Instant, String)>> = const { RefCell::new(None) };
    static KNOWN: RefCell<Vec<(u64, Told)>> = const { RefCell::new(Vec::new()) };
}

pub(crate) fn forget() {
    KNOWN.with(|k| k.borrow_mut().clear());
    afresh();
}

/// Starts the time for other ways anew.
pub(crate) fn afresh() {
    UNTIL.with(|x| *x.borrow_mut() = None);
}

/// After the direct way has failed with e: the time that is left for the others, as long as this lives.
pub(crate) fn others(e: &str) -> Option<crate::budget::Part> {
    if !crate::budget::env_on!("BZK_NO_BLEND_LIMIT") {
        UNTIL.with(|x| x.borrow_mut().get_or_insert_with(|| (std::time::Instant::now() + OTHER_WAYS, e.to_string())).0);
    }
    left()
}

/// What the direct way said, where e is only that the time was up.
pub(crate) fn first(e: String) -> String {
    if e.contains("time budget") { UNTIL.with(|x| x.borrow().as_ref().map(|x| x.1.clone())).unwrap_or(e) } else { e }
}

/// The same where it may not have failed yet.
pub(crate) fn left() -> Option<crate::budget::Part> {
    UNTIL.with(|x| x.borrow().as_ref().map(|x| x.0)).map(crate::budget::until)
}

/// The solid, the picked edges and the size.
fn picked(g: &GBrep, edges: &[usize], size: f64) -> Fx {
    let mut h = Fx::default();
    let mut f = |x: f64| h.write_u64(x.to_bits());
    g.verts.iter().flat_map(|v| v.p).for_each(&mut f);
    g.edges.iter().flat_map(|e| [e.t0, e.t1, e.tol]).for_each(&mut f);
    f(size);
    g.edges.iter().for_each(|e| { h.write_usize(e.v0); h.write_usize(e.v1); });
    for x in &g.faces {
        h.write_usize(usize::from(x.rev));
        for w in &x.wires {
            h.write_usize(w.len());
            w.iter().for_each(|u| h.write_usize(2 * u.0 + usize::from(u.1)));
        }
    }
    h.write_usize(edges.len());
    edges.iter().for_each(|&e| h.write_usize(e));
    h
}

/// What f gives, or how it failed before with the same solid, edges, size, settings and `what` it does.
pub(crate) fn once<T>(what: usize, g: &GBrep, edges: &[usize], size: f64, on: [bool; 3], f: impl FnOnce() -> R<T>) -> R<T> {
    let mut h = picked(g, edges, size);
    crate::gfillet_cut::ways()[0].iter().flatten().for_each(|x| h.write_u64(x.to_bits()));
    let on = [on[0], on[1], on[2], is_wide(), crate::gfillet_cut::under_bosses(), unparted()];
    h.write_usize(on.iter().fold(8 + what, |a, &b| 2 * a + usize::from(b)));
    let h = h.finish();
    let straight = u64::from(crate::gextend::straight());
    let key = |s: u64| h.wrapping_mul(2).wrapping_add(s);
    if let Some(e) = known(key(straight)) {
        return Err(e);
    }
    let (r, asked) = crate::gextend::asking(f);
    if let Err(e) = &r {
        keep(key(straight), e);
        // Without a long continuation it makes no difference how these go on.
        if !asked {
            keep(key(1 - straight), e);
        }
    }
    r
}

/// The solid, its runs and all settings an attempt depends on.
pub(super) fn key(g: &GBrep, edges: &[usize], runs: &[(Vec<Seg>, bool)], size: f64, fillet: bool, joined: bool) -> u64 {
    let mut h = picked(g, edges, size);
    BOUND.with(|b| b.borrow().iter().flatten().for_each(|x| h.write_u64(x.to_bits())));
    for (r, closed) in runs {
        h.write_usize(2 * r.len() + usize::from(*closed));
        for s in r {
            [s.e, s.f[0], s.f[1], s.v[0], s.v[1], usize::from(s.fwd), usize::from(s.picked)].iter().for_each(|&x| h.write_usize(x));
        }
    }
    let on = [fillet, joined, runs.len() > 1 && is_wide(), crate::gextend::straight(), crate::gfillet_cut::under_bosses(), unparted()];
    h.write_usize(on.iter().fold(1, |a, &b| 2 * a + usize::from(b)));
    h.finish()
}

pub(crate) fn known(k: u64) -> Option<String> {
    if crate::budget::env_on!("BZK_NO_BLEND_MEMORY") {
        return None;
    }
    let (e, way, long) = KNOWN.with(|x| x.borrow().iter().find(|x| x.0 == k).map(|x| x.1.clone()))?;
    crate::gfillet_cut::set_ways(way);
    if long {
        crate::gextend::was_long();
    }
    Some(e)
}

pub(crate) fn keep(k: u64, e: &str) {
    // (One that ran out of time might get farther.)
    if !e.contains("time budget") {
        KNOWN.with(|x| x.borrow_mut().push((k, (e.to_string(), crate::gfillet_cut::ways(), crate::gextend::long()))));
    }
}
