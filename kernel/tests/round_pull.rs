//! A round that is pulled gets another radius; the walls beside it stay where they are. Volumes by hand, or
//! of the same solid rounded with that radius at once.
use std::f64::consts::PI;
use std::io::Write;
use std::process::{Command, Stdio};

/// The volume after the last step, or what was said instead.
fn run(name: &str, steps: &[&str]) -> Result<f64, String> {
    let out = std::env::temp_dir().join(format!("bzk-pull-{}-{name}.brep", std::process::id()));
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
    let said = String::from_utf8_lossy(&o.stdout).lines().last().unwrap_or("").to_string();
    if !said.starts_with("ok") {
        return Err(said);
    }
    String::from_utf8_lossy(&o.stderr).lines().find_map(|l| l.strip_prefix("gmass volume Some((")?.split([',', ')']).next()?.parse().ok()).ok_or(said)
}

fn is(name: &str, steps: &[&str], want: f64) {
    let got = run(name, steps);
    assert!(got.as_ref().is_ok_and(|v| (v - want).abs() < 1e-9 * want), "{name}: {got:?} for {want}");
}

/// What a round of radius r between two walls at a right angle leaves of the corner, per length.
fn corner(r: f64) -> f64 { (1.0 - PI / 4.0) * r * r }

/// The middle of such a round is this many radii off the corner.
const K: f64 = std::f64::consts::SQRT_2 - 1.0;

fn pull(d: f64, x: f64, y: f64, z: f64) -> String { format!("pullFaces 1 {d} 1 {x} {y} {z}") }

#[test]
fn an_edge_of_a_block() {
    let m = 2.0 - 2f64.sqrt();
    for (name, d, r) in [("in", -K, 3.0), ("out", 0.5 * K, 1.5)] {
        is(name, &["box 0 0 0 20 20 10", "fillet 0 2 1 0 0 5", &pull(d, m, m, 5.0)], 4000.0 - 10.0 * corner(r));
    }
}

/// In an inner corner outwards is where the material grows.
#[test]
fn an_inner_corner() {
    let m = 10.0 + 2.0 - 2f64.sqrt();
    let steps = ["box 0 0 0 30 10 5", "box 0 0 0 10 30 5", "fuse 0 1", "fillet 2 2 1 10 10 2.5", &pull(K, m, m, 2.5).replace("pullFaces 1", "pullFaces 3")];
    is("inner", &steps, 5.0 * (500.0 + corner(3.0)));
}

/// All pieces of a round go along: the rim of a plate with round corners, and three edges at a corner.
#[test]
fn what_hangs_together_goes_along() {
    let m = 2.0 - 2f64.sqrt();
    let rim = |r: f64| vec!["box 0 0 0 40 30 10".to_string(), "fillet 0 5 4 0 0 5 40 0 5 0 30 5 40 30 5".into(), format!("fillet 1 {r} 1 20 0 10")];
    let three = |r: f64| vec!["box 0 0 0 20 20 20".to_string(), format!("fillet 0 {r} 3 10 0 0 0 10 0 0 0 10")];
    for (name, start, want, at) in [("rim", rim(2.0), rim(3.0), format!("20 {m} {}", 10.0 - m)), ("three", three(2.0), three(3.0), format!("10 {m} {m}"))] {
        let mut s = start.clone();
        s.push(format!("pullFaces {} {} 1 {at}", start.len() - 1, -K));
        let v = |x: &[String]| run(name, &x.iter().map(|x| &x[..]).collect::<Vec<_>>());
        let (got, want) = (v(&s), v(&want).unwrap());
        assert!(got.as_ref().is_ok_and(|x| (x - want).abs() < 1e-9 * want), "{name}: {got:?} for {want}");
    }
}

#[test]
fn pulled_beyond_its_edge() {
    let m = 2.0 - 2f64.sqrt();
    let got = run("beyond", &["box 0 0 0 20 20 10", "fillet 0 2 1 0 0 5", &pull(1.0, m, m, 5.0)]);
    assert!(got.as_ref().is_err_and(|e| e.contains("more than 0.8284")), "{got:?}");
}
