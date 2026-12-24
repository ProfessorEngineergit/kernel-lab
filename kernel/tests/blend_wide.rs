//! Blends larger than a face beside their edge. Volumes by hand: with the ball's centre the
//! height f over the face, the section beside it is bounded by the circle.
use std::f64::consts::PI;
use std::io::Write;
use std::process::{Command, Stdio};

fn volume(name: &str, steps: &[&str]) -> Option<f64> {
    let out = std::env::temp_dir().join(format!("bzk-wide-{}-{name}.brep", std::process::id()));
    let mut p = Command::new(env!("CARGO_BIN_EXE_bzk-run"))
        .args([".", out.to_str().unwrap()])
        .envs([("BZK_APP", "1"), ("BZK_PRINT_VOL", "1")])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let n = steps.len();
    p.stdin.take().unwrap().write_all(format!("1 1e12 {} {n}\n{}\n", n - 1, steps.join("\n")).as_bytes()).unwrap();
    let o = p.wait_with_output().unwrap();
    let _ = std::fs::remove_file(&out);
    String::from_utf8_lossy(&o.stderr).lines().find_map(|l| l.strip_prefix("gmass volume Some((")?.split([',', ')']).next()?.parse().ok())
}

fn is(name: &str, steps: &[&str], want: f64) {
    let got = volume(name, steps);
    assert!(got.is_some_and(|v| (v - want).abs() < 1e-8 * want), "{name}: {got:?} for {want}");
}

/// The area under sqrt(r² - u²) from a to b.
fn under(r: f64, a: f64, b: f64) -> f64 {
    let f = |u: f64| 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * (u / r).asin());
    f(b) - f(a)
}

#[test]
fn a_plate_thinner_than_the_radius() {
    // Tangent to the side as if it went on below; the lower face ends where the round meets it.
    let cut = 12.0 - under(4.0, 1.0, 4.0);
    is("plate", &["box 0 0 0 40 30 3", "fillet 0 4 1 40 15 3"], 3600.0 - 30.0 * cut);
    is("chamfer", &["box 0 0 0 40 30 3", "chamfer 0 4 1 40 15 3"], 3600.0 - 30.0 * (8.0 - 0.5));
    // Two at a corner: what both take is counted once. Its section at the depth z is a square.
    let g = |z: f64| 4.0 - (16.0 - (4.0 - z) * (4.0 - z)).max(0.0).sqrt();
    let n = 20000;
    // Middles of steps that crowd at the top, where the width falls steeply.
    let both: f64 = (0..n).map(|i| { let (a, b) = (i as f64 / n as f64, (i + 1) as f64 / n as f64); let m = 0.5 * (a + b); g(3.0 * m * m).powi(2) * 3.0 * (b * b - a * a) }).sum();
    is("corner", &["box 0 0 0 40 30 3", "fillet 0 4 2 40 15 3 20 0 3"], 3600.0 - 70.0 * cut + both);
}

#[test]
fn a_ledge_narrower_than_the_radius() {
    // The ball touches the wall and rolls on the ledge's border: its centre 4 from both.
    let h = 12f64.sqrt();
    let put = 2.0 * h - under(4.0, 2.0, 4.0);
    is("ledge", &["box 0 0 0 40 30 10", "box 0 0 10 38 30 20", "fuse 0 1", "fillet 2 4 1 38 15 10"], 23400.0 + 30.0 * put);
    // Round a pin of radius 8 on a disc of radius 10: 2 pi times the first moment.
    let (area, flat) = (under(4.0, 2.0, 4.0), ((16.0f64 - 4.0).powf(1.5)) / 3.0);
    let first = h * 2.0 * 9.0 - (12.0 * area - flat);
    is("ring", &["cylinder 0 0 0 0 0 1 10 10", "cylinder 0 0 10 0 0 1 8 10", "fuse 0 1", "fillet 2 4 1 8 0 10"], 1640.0 * PI + 2.0 * PI * first);
}

#[test]
fn a_step_smaller_than_the_radius_both_ways() {
    // On both edges: a segment of the circle over the chord between them is left out of the triangle.
    let chord = 13f64.sqrt();
    let half = (0.5 * chord / 4.0).asin();
    let segment = 16.0 * half - 0.25 * chord * (64.0 - 13.0f64).sqrt();
    is("step", &["box 0 0 0 40 30 10", "box 0 0 10 38 30 13", "fuse 0 1", "fillet 2 4 1 38 15 10"], 12000.0 + 38.0 * 90.0 + 30.0 * (3.0 - segment));
}

#[test]
fn a_rounded_ledge_goes_on() {
    // The ledge of 2 ends in a round of radius 1 before its border: the ball of radius 4 touches that.
    let base = ["cylinder 0 0 0 0 0 1 12 10", "cylinder 0 0 10 0 0 1 9 10", "fuse 0 1", "fillet 2 1 1 12 0 10"];
    let before = volume("rounded", &base).unwrap();
    // Centre of the ball: 13 from the axis, 5 from the round's middle at (11, 9).
    let z = 9.0 + 21f64.sqrt();
    let (tx, r) = (11.0 + 2.0 / 5.0, 4.0);
    // Between the ball below and the solid: from the pin at 9 to the contact.
    let n = 200000;
    let put: f64 = (0..n).map(|i| {
        let x = 9.0 + (tx - 9.0) * (i as f64 + 0.5) / n as f64;
        let low = if x < 11.0 { 10.0 } else { 9.0 + (1.0 - (x - 11.0) * (x - 11.0)).sqrt() };
        2.0 * PI * x * (z - (r * r - (13.0 - x) * (13.0 - x)).max(0.0).sqrt() - low) * (tx - 9.0) / n as f64
    }).sum();
    let steps: Vec<&str> = base.iter().copied().chain(["fillet 3 4 1 9 0 10"]).collect();
    let got = volume("rounded-ledge", &steps).unwrap();
    assert!((got - before - put).abs() < 1e-5 * put, "{got} for {}", before + put);
}
