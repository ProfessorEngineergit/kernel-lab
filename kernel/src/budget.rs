//! A time budget per top-level operation: an operation that would run on for long refuses
//! instead ("time budget exceeded"), so the caller can fall back or report it. The first entry
//! point on a thread sets the deadline (BZK_BUDGET_MS, default 20000; 0 turns it off); nested
//! entry points share it. Checked at the expensive steps (each mesh level of a boolean, each
//! refinement round of an intersection curve, each face of a tessellation).

use std::cell::Cell;
use std::time::{Duration, Instant};

thread_local! {
    static DEADLINE: Cell<Option<Instant>> = const { Cell::new(None) };
}

fn budget_ms() -> u64 {
    static G: std::sync::OnceLock<u64> = std::sync::OnceLock::new();
    *G.get_or_init(|| std::env::var("BZK_BUDGET_MS").ok().and_then(|x| x.parse().ok()).unwrap_or(20_000))
}

/// Holds the deadline while it lives, if it set it.
pub struct Guard {
    owner: bool,
}

impl Drop for Guard {
    fn drop(&mut self) {
        if self.owner {
            DEADLINE.with(|d| d.set(None));
        }
    }
}

/// Starts the budget unless one runs already on this thread.
pub fn guard() -> Guard {
    let ms = budget_ms();
    let owner = ms > 0 && DEADLINE.with(|d| d.get().is_none());
    if owner {
        DEADLINE.with(|d| d.set(Some(Instant::now() + Duration::from_millis(ms))));
    }
    Guard { owner }
}

/// Err once the deadline has passed.
pub fn check(what: &str) -> Result<(), String> {
    match DEADLINE.with(|d| d.get()) {
        Some(t) if Instant::now() > t => Err(format!("{what}: time budget exceeded")),
        _ => Ok(()),
    }
}
