//! Blends beside walls that stand within their reach: what lies under a wall's foot stays.
use std::io::Write;
use std::process::{Command, Stdio};

fn volume(name: &str, steps: &[&str]) -> Option<f64> {
    let out = std::env::temp_dir().join(format!("bzk-walls-{}-{name}.brep", std::process::id()));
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


/// What a round of radius 4 takes from a section, from the side to the depth y.
fn round(y: f64) -> f64 {
    4.0 * y - under(4.0, 4.0 - y, 4.0)
}

/// The same where a wall slants away from the edge's end: its place along the edge at each depth.
fn slanting(end: &dyn Fn(f64) -> f64) -> f64 {
    let n = 40000;
    (0..n).map(|i| {
        // Middles of steps that crowd at the side, where the round is steep.
        let (a, b) = (i as f64 / n as f64, (i + 1) as f64 / n as f64);
        let y = (0.5 * (a + b)).powi(2) * 4.0;
        (4.0 - (16.0 - (4.0 - y) * (4.0 - y)).max(0.0).sqrt()) * end(y) * 4.0 * (b * b - a * a)
    }).sum()
}

#[test]
fn a_rib_up_to_the_far_side() {
    let rib = ["box 0 0 0 40 30 10", "box 15 2 10 20 30 16", "fuse 0 1"];
    let with = |x: &'static str| [&rib[..], &[x]].concat();
    is("round", &with("fillet 2 4 1 5 0 10"), 12840.0 - 35.0 * round(4.0) - 5.0 * round(2.0));
    is("chamfer", &with("chamfer 2 4 1 5 0 10"), 12840.0 - 35.0 * 8.0 - 5.0 * 6.0);
}

#[test]
fn a_step_over_a_part_of_the_edge() {
    is("step", &["box 0 0 0 40 30 10", "box 30 2 10 40 30 16", "fuse 0 1", "fillet 2 4 1 5 0 10"], 13680.0 - 30.0 * round(4.0) - 10.0 * round(2.0));
}

#[test]
fn walls_on_either_side() {
    // Two ribs on top; one on top and one in front.
    let r = ["box 0 0 0 40 30 10", "box 15 2 10 20 30 16"];
    let of = |b: &'static str| [&r[..], &[b, "fuse 0 1", "fuse 3 2", "fillet 4 4 1 5 0 10"]].concat();
    is("two", &of("box 25 1 10 28 30 14"), 12000.0 + 840.0 + 348.0 - 32.0 * round(4.0) - 5.0 * round(2.0) - 3.0 * round(1.0));
    // In front it stands up to 2 below the edge: the round is the same seen from there.
    is("front", &of("box 25 -5 0 28 0 8"), 12000.0 + 840.0 + 120.0 - 32.0 * round(4.0) - 5.0 * round(2.0) - 3.0 * round(2.0));
}

#[test]
fn a_rib_that_overhangs_the_edge() {
    // The blend ends at its side.
    let r = ["box 0 0 0 40 30 10", "box 15 -3 10 20 20 16"];
    is("straight", &[&r[..], &["fuse 0 1", "fillet 2 4 1 5 0 10"]].concat(), 12000.0 + 690.0 - 15.0 * round(4.0));
    let (s, c) = 0.3f64.sin_cos();
    let end = move |y: f64| 17.0 - 2.0 * c - (y + 2.0 * s) * s / c;
    is("slanting", &[&r[..], &["rotate 1 17 0 10 0 0 1 0.3", "fuse 0 2", "fillet 3 4 1 5 0 10"]].concat(), 12690.0 - slanting(&end));
}
