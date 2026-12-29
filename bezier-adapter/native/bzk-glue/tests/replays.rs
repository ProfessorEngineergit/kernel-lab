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

/// Vertices and normals as drawn: the body is what the call `op` makes.
fn drawn(op: u32, v: &[f64]) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
    let body = call(op, v).unwrap()[0];
    let out = call(4, &[body, 0.05, 0.3]).unwrap();
    let n = out[0] as usize;
    let list = |from: usize| out[from..from + 3 * n].chunks(3).map(|p| [p[0], p[1], p[2]]).collect();
    (list(1), list(1 + 3 * n))
}

/// Each turn of a long spring is as fine as one of a short one. The steps were measured over more
/// than a whole turn, and what came of it took ten seconds to mend.
#[test]
fn a_long_spring() {
    let spring = |turns: f64| {
        let turn = turns * std::f64::consts::TAU;
        let v = [0., 0., 0., 0., -1., 0., 1., 0., 0., turn, 1., 1., 2., 10., 0., 1., 0., 0., 0., 0., 0., 1., 5.];
        drawn(29, &v).0.len() as f64 / turns
    };
    let (short, long) = (spring(4.0), spring(60.0));
    assert!(long < 1.3 * short && long > 0.7 * short, "{short} {long}");
}

/// A sphere and a cone, turned about their axis: at the pole there is a normal too, or the light
/// leaves a black speck there.
#[test]
fn the_light_at_a_pole() {
    let turned = |loop_: &[f64]| {
        let mut v = vec![0., 0., 0., 0., -1., 0., 1., 0., 0., std::f64::consts::TAU];
        v.extend(loop_);
        v.extend([0., 0., 0., 0., 0., 1., 0.]);
        drawn(29, &v)
    };
    let sphere = turned(&[1., 2., 1., 0., -15., 15., 0., 0., 15., 0., 0., 15., 0., -15.]);
    let cone = turned(&[1., 3., 0., 0., 0., 15., 0., 0., 15., 0., 0., 20., 0., 0., 20., 0., 0.]);
    for (p, n) in sphere.0.iter().zip(&sphere.1) {
        let along: f64 = (0..3).map(|k| p[k] * n[k]).sum();
        assert!(along > 0.99 * 15.0 * n.iter().map(|x| x * x).sum::<f64>().sqrt() && along > 1e-3, "{p:?} {n:?}");
    }
    assert!(cone.1.iter().all(|n| n.iter().map(|x| x * x).sum::<f64>() > 1e-9));
}

/// The end of a cylinder tipped about a line through the seam: the ends and the middle of its rim
/// stay where they were. It was taken for the same face, and a hole drilled next, with the draft
/// taken back, went into the tipped one.
#[test]
fn an_end_tipped_about_its_seam_is_another_face() {
    let mut v = vec![0., 0., 0., 0., -1., 0., 1., 0., 0., std::f64::consts::TAU, 1., 4.];
    v.extend([0., 0., 0., 15., 0., 0., 15., 0., 15., 20., 0., 15., 20., 0., 20., 0., 0., 20., 0., 0.]);
    v.extend([0., 0., 0., 0., 0., 1., 0.]);
    let body = call(29, &v).unwrap()[0];
    let faces = call(6, &[body]).unwrap();
    let flat = (0..3).map(|k| faces[1 + 3 * k]).find(|&f| call(11, &[f]).is_ok()).unwrap();
    let out = call(35, &[body, 1., flat, 2f64.to_radians(), 0., 1., 0.]).unwrap();
    // The end and the wall whose rim it is.
    assert_eq!(out[1], 2.0, "{out:?}");
}
