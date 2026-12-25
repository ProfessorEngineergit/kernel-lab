//! What would have fitted: for a round, a bevel or a wall that was refused, a size near the largest
//! that works. It is found by trying, so what is said has been made; sizes need not all work below it.

use std::time::{Duration, Instant};

/// Halvings below the size asked for: a hundredth of it is not what anybody meant.
const HALVES: usize = 7;

/// The largest size below `size` that `works` says yes to, near enough to be shown: two digits. None if no
/// size does, or none was found in `ms` milliseconds.
pub fn largest(size: f64, ms: u64, works: impl Fn(f64) -> bool) -> Option<f64> {
    if !(size > 0.0 && size.is_finite()) {
        return None;
    }
    let end = Instant::now() + Duration::from_millis(ms);
    let left = || end.saturating_duration_since(Instant::now());
    let works = |x: f64| {
        let rest = left().as_millis() as u64;
        let _part = crate::budget::part(rest);
        rest > 0 && works(x)
    };
    let (mut lo, mut hi) = (size, size);
    for k in 0.. {
        lo *= 0.5;
        if works(lo) {
            break;
        }
        if k + 1 == HALVES || left().is_zero() {
            return None;
        }
        hi = lo;
    }
    while hi > 1.01 * lo && !left().is_zero() {
        let mid = 0.5 * (lo + hi);
        if works(mid) { lo = mid } else { hi = mid }
    }
    // A round number just above (a limit is often one, and works itself), else just below.
    let step = 10f64.powi(lo.log10().floor() as i32 - 1);
    // (By division where the step is a fraction: 32 / 10 is the number that prints as 3.2.)
    let at = |n: f64| if step < 1.0 { n / (1.0 / step).round() } else { n * step };
    let n = (lo / step).floor();
    let up = at(n + 1.0);
    if up < size && works(up) {
        return Some(up);
    }
    let down = at(n);
    if down == lo || works(down) {
        return Some(down);
    }
    Some(lo)
}

#[cfg(test)]
mod tests {
    use super::largest;

    #[test]
    fn a_limit_is_found_from_below() {
        assert_eq!(largest(10.0, 1000, |x| x < 3.25), Some(3.2));
        assert_eq!(largest(10.0, 1000, |x| x <= 5.0), Some(5.0));
        assert_eq!(largest(5.1, 1000, |x| x <= 5.0), Some(5.0));
        assert_eq!(largest(300.0, 1000, |x| x < 47.9), Some(47.0));
        assert_eq!(largest(0.5, 1000, |x| x < 0.0333), Some(0.033));
        assert_eq!(largest(10.0, 1000, |_| false), None);
        assert_eq!(largest(10.0, 1000, |x| x < 0.01), None);
        assert_eq!(largest(f64::NAN, 1000, |_| true), None);
    }

    #[test]
    fn it_ends_in_time() {
        let t = std::time::Instant::now();
        let slow = |x: f64| { std::thread::sleep(std::time::Duration::from_millis(20)); x < 1.0 };
        assert!(largest(10.0, 50, slow).is_none_or(|x| x < 1.0));
        assert!(t.elapsed().as_millis() < 500);
    }
}
