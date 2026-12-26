//! Blends that end exactly at what lies beside their edge: a step rounded by its whole height.
use std::io::Write;
use std::process::{Command, Stdio};

fn run(name: &str, steps: &[&str]) -> Result<f64, String> {
    let out = std::env::temp_dir().join(format!("bzk-reach-{}-{name}.brep", std::process::id()));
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

#[test]
fn a_blend_as_high_as_its_step() {
    const PLATE: &str = "box 0 0 0 40 30 20";
    const STEP: &str = "extrude P 0 0 0 0 0 1 1 0 0 1 6 l 0 0 40 0 l 40 0 40 20 l 40 20 25 20 l 25 20 25 15 l 25 15 0 15 l 0 15 0 0 30 0";
    const STAIR: &str = "extrude P 0 0 0 0 0 1 1 0 0 1 8 l 0 0 40 0 l 40 0 40 20 l 40 20 25 20 l 25 20 25 15 l 25 15 10 15 l 10 15 10 10 l 10 10 0 10 l 0 10 0 0 30 0";
    let pi = std::f64::consts::PI;
    // What a round of 5 and a chamfer of 5 take away per length.
    let (r, c) = (25.0 * (1.0 - pi / 4.0), 12.5);
    // The same around a circle of 8: by the way of its centre (Pappus).
    let ring = 25.0 * 2.0 * pi * 5.5 - 2.0 * pi * (25.0 * pi / 4.0 * 3.0 + 125.0 / 3.0);
    for (name, steps, want) in [
        ("step_r", vec![STEP, "fillet 0 5 1 25 20 15"], 20250.0 - 30.0 * r),
        ("step_c", vec![STEP, "chamfer 0 5 1 25 20 15"], 20250.0 - 30.0 * c),
        ("stair_r", vec![STAIR, "fillet 0 5 2 25 20 15 10 15 15"], 18750.0 - 60.0 * r),
        ("stair_c", vec![STAIR, "chamfer 0 5 2 25 20 15 10 15 15"], 18750.0 - 60.0 * c),
        ("wide_r", vec![PLATE, "box 0 -4 5 40 0 15", "fuse 0 1", "fillet 2 5 1 20 0 20"], 25600.0 - 40.0 * r),
        ("end_r", vec![PLATE, "box -5 5 -3 20 10 0", "fuse 0 1", "fillet 2 5 1 0 0 10"], 24375.0 - 20.0 * r),
        ("end_c", vec![PLATE, "box -5 5 -3 20 10 0", "fuse 0 1", "chamfer 2 5 1 0 0 10"], 24375.0 - 20.0 * c),
        ("pocket_r", vec![PLATE, "box 10 8 15 30 22 21", "cut 0 1", "fillet 2 5 1 20 8 20"], 22600.0 - 20.0 * r),
        ("boss_r", vec![PLATE, "cylinder 20 15 20 0 0 1 8 5", "fuse 0 1", "fillet 2 5 1 28 15 25"], 24000.0 + 320.0 * pi - ring),
        ("boss_c", vec![PLATE, "cylinder 20 15 20 0 0 1 8 5", "fuse 0 1", "chamfer 2 5 1 28 15 25"], 24000.0 + 320.0 * pi - 12.5 * 2.0 * pi * (8.0 - 5.0 / 3.0)),
    ] {
        let got = run(name, &steps);
        assert!(got.as_ref().is_ok_and(|x| (x - want).abs() < 1e-9 * want), "{name}: {got:?} for {want}");
    }
}
