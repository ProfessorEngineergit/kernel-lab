//! Attempts at a blend that failed, for as long as one operation takes: its ways overlap, and one that
//! comes to the runs of an earlier one would only find out the same again. Off: BZK_NO_BLEND_MEMORY.

use super::*;
use crate::fxhash::Fx;
use std::cell::RefCell;
use std::hash::Hasher;

/// The error, and what the attempt left for the ways after it.
type Told = (String, [Option<P3>; 2], bool);

thread_local! {
    static KNOWN: RefCell<Vec<(u64, Told)>> = const { RefCell::new(Vec::new()) };
}

pub(crate) fn forget() {
    KNOWN.with(|k| k.borrow_mut().clear());
}

/// The solid, its runs and all settings an attempt depends on.
pub(super) fn key(g: &GBrep, edges: &[usize], runs: &[(Vec<Seg>, bool)], size: f64, fillet: bool, joined: bool) -> u64 {
    let mut h = Fx::default();
    let mut f = |x: f64| h.write_u64(x.to_bits());
    g.verts.iter().flat_map(|v| v.p).for_each(&mut f);
    g.edges.iter().flat_map(|e| [e.t0, e.t1, e.tol]).for_each(&mut f);
    f(size);
    BOUND.with(|b| b.borrow().iter().flatten().for_each(|x| f(*x)));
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
    for (r, closed) in runs {
        h.write_usize(2 * r.len() + usize::from(*closed));
        for s in r {
            [s.e, s.f[0], s.f[1], s.v[0], s.v[1], usize::from(s.fwd), usize::from(s.picked)].iter().for_each(|&x| h.write_usize(x));
        }
    }
    let on = [fillet, joined, runs.len() > 1 && is_wide(), crate::gextend::straight(), crate::gfillet_cut::under_bosses()];
    h.write_usize(on.iter().fold(1, |a, &b| 2 * a + usize::from(b)));
    h.finish()
}

pub(super) fn known(k: u64) -> Option<String> {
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

pub(super) fn keep(k: u64, e: &str) {
    // (One that ran out of time might get farther.)
    if !e.contains("time budget") {
        KNOWN.with(|x| x.borrow_mut().push((k, (e.to_string(), crate::gfillet_cut::ways(), crate::gextend::long()))));
    }
}
