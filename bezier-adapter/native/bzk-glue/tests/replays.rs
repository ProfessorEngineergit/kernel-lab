//! Recorded calls of whole models, run again.

use bzk_glue::*;

fn call(op: u32, v: &[f64]) -> Result<Vec<f64>, String> {
    let out = unsafe {
        let p = bz_alloc(v.len());
        std::ptr::copy_nonoverlapping(v.as_ptr(), p, v.len());
        let out = bz_call(op, p, v.len());
        std::slice::from_raw_parts(out.add(1), *out as usize)
    };
    if out[0] != 0.0 {
        return Err(out[1..].iter().map(|&c| c as u8 as char).collect());
    }
    Ok(out[1..].to_vec())
}

/// A rib run across the cut coils of a spring. The spring's faces are splines, and the exact union
/// took most of the time it is allowed: on a slower machine the rib was refused.
#[test]
fn rib_on_a_spring() {
    let mut last = Err("no calls".into());
    for line in include_str!("rib-on-a-spring.txt").lines() {
        let mut w = line.split(' ').skip(1);
        let op = w.next().unwrap().parse().unwrap();
        last = call(op, &w.map(|x| x.parse().unwrap()).collect::<Vec<_>>());
    }
    let body = last.expect("the rib is joined to the spring");
    assert!(body.len() > 1);
}
