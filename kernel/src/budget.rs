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

/// Forgets a deadline whose operation never came to its end: where a panic stops the program without unwinding,
/// as in the browser, nobody else does, and everything after it would be out of time.
pub fn clear() {
    DEADLINE.with(|d| d.set(None));
}

/// A nearer deadline while it lives, for a way that need not take all the time there is.
pub struct Part(Option<Instant>);

impl Drop for Part {
    fn drop(&mut self) {
        DEADLINE.with(|d| d.set(self.0));
    }
}

pub fn part(ms: u64) -> Part {
    until(Instant::now() + Duration::from_millis(ms))
}

pub fn until(new: Instant) -> Part {
    let old = DEADLINE.with(|d| d.get());
    DEADLINE.with(|d| d.set(Some(old.map_or(new, |t| t.min(new)))));
    Part(old)
}

/// Moves a running deadline to `ms` from now, for work made of many independent pieces.
pub fn extend(ms: u64) {
    DEADLINE.with(|d| {
        if d.get().is_some() {
            d.set(Some(Instant::now() + Duration::from_millis(ms)));
        }
    });
}

/// Err once the deadline has passed.
pub fn check(what: &str) -> Result<(), String> {
    match DEADLINE.with(|d| d.get()) {
        Some(t) if Instant::now() > t => Err(format!("{what}: time budget exceeded")),
        _ => Ok(()),
    }
}

macro_rules! switch {
    ($($f:ident $n:literal),*) => {$(
        /// Debug switch, read once: the environment is searched linearly.
        pub(crate) fn $f() -> bool {
            static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
            *ON.get_or_init(|| std::env::var_os($n).is_some())
        }
    )*};
}
/// Whether an environment switch is set, read once per place: the environment is searched linearly.
macro_rules! env_on {
    ($n:literal) => {{
        static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *ON.get_or_init(|| std::env::var_os($n).is_some())
    }};
}
pub(crate) use env_on;

switch!(debug_on "BZK_DEBUG", debug_ruled "BZK_DEBUG_RULED", debug_pair "BZK_DEBUG_PAIR", debug2_on "BZK_DEBUG2");
