//! Shells of what comes from sketches with ellipses and splines: walls that go all the way round, pockets,
//! outlines that bend nearly as tightly as the wall is thick. Volumes from the outline's area and length:
//! at the distance r outside a smooth outline lies the area A + L r + pi r^2, inside A - L r + pi r^2.
use std::f64::consts::PI;
use std::io::Write;
use std::process::{Command, Stdio};

/// The volume after the last step, or what was said instead.
fn run(name: &str, steps: &[String]) -> Result<f64, String> {
    let out = std::env::temp_dir().join(format!("bzk-ellipse-{}-{name}.brep", std::process::id()));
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
    near(name, steps, want, 1e-7);
}

fn near(name: &str, steps: &[&str], want: f64, tol: f64) {
    let got = run(name, &steps.iter().map(|s| s.to_string()).collect::<Vec<_>>());
    assert!(got.as_ref().is_ok_and(|v| (v - want).abs() < tol * want), "{name}: {got:?} for {want}");
}

const ELLIPSE: &str = "1 e 0 0 12 0 6 0 6.283185307179586 1";
/// Two splines, each of which turns half round.
const OVAL: &str = "1 s 7 -10 0 -10 12 10 12 10 0 10 -12 -10 -12 -10 0";
/// Eight pieces of one spline; the tightest bend has the radius 1.2.
const BLOB: &str = "1 s 25 15 0 15 2.12132 9.48528 6.27817 6.98528 7.77817 4.48528 9.27817 2.82843 9.4714 7.34788e-16 9 -2.82843 8.5286 -8.48528 6.44975 -9.98528 4.94975 -11.4853 3.44975 -9 2.12132 -9 1.10218e-15 -9 -2.12132 -11.4853 -6.27817 -9.98528 -7.77817 -8.48528 -9.27817 -2.82843 -9.4714 -2.20436e-15 -9 2.82843 -8.5286 4.48528 -6.44975 6.98528 -4.94975 9.48528 -3.44975 15 -2.12132 15 0";

/// Area and length of the ellipse, and of the oval.
fn measures(p: &str) -> (f64, f64) {
    let n = 20_000;
    let mids = (0..n).map(|k| (k as f64 + 0.5) / n as f64);
    if p == ELLIPSE {
        let l = mids.map(|s| (12.0 * (2.0 * PI * s).sin()).hypot(6.0 * (2.0 * PI * s).cos())).sum::<f64>() * 2.0 * PI / n as f64;
        return (72.0 * PI, l);
    }
    let l = mids.map(|t| {
        let u = 1.0 - t;
        // From (-10, 0) by (-10, 12) and (10, 12) to (10, 0).
        (120.0 * u * t).hypot(36.0 * (u * u - t * t))
    }).sum::<f64>() / n as f64;
    (288.0, 2.0 * l)
}

fn up(p: &str) -> String {
    format!("extrude P 0 0 0 0 0 1 1 0 0 1 {p} 10 0")
}

#[test]
fn walls_all_the_way_round() {
    for (name, p) in [("ellipse", ELLIPSE), ("oval", OVAL)] {
        let (a, l) = measures(p);
        let hollow = |t: f64| 10.0 * a - (10.0 - t) * (a - l * t + PI * t * t);
        is(&format!("{name}_top"), &[&up(p), "shell 0 1 1 0 0 10"], hollow(1.0));
        is(&format!("{name}_bottom"), &[&up(p), "shell 0 0.5 1 0 0 0"], hollow(0.5));
    }
}

/// The wall of 1 inside a bend of 1.2.
#[test]
fn a_bend_nearly_as_tight_as_the_wall() {
    // With coordinates of six digits the outline turns by 6.7e-6 at two of its joints, and the walls inside
    // are apart there by as much: over their height and at their distance that is 7e-7 of the volume.
    near("blob", &[&up(BLOB), "shell 0 1 1 0 0 10"], 948.5761833, 1e-6);
}

/// A block with a pocket, hollowed from below: a wall of t round the pocket and under its floor.
#[test]
fn round_a_pocket() {
    let t = 0.5;
    for (name, p) in [("ellipse", ELLIPSE), ("oval", OVAL)] {
        let (a, l) = measures(p);
        let round = (8.0 - t) * (a + l * t + PI * t * t) + a * t + l * PI * t * t / 4.0 + 2.0 / 3.0 * PI * t * t * t;
        let want = 6400.0 * 23.0 - 8.0 * a - (79.0 * 79.0 * 22.5 - round);
        is(&format!("{name}_pocket"), &["box -40 -40 -15 40 40 8", &up(p), "cut 0 1", "shell 2 0.5 1 -39 -39 -15"], want);
    }
}

/// The rim of the ellipse rounded, hollowed from below.
#[test]
fn a_rounded_rim() {
    is("rim", &[&up(ELLIPSE), "fillet 0 1 1 0 0 10", "shell 1 0.5 1 0 0 0"], 372.49560234);
}

/// The rim of a pocket that is no circle is rounded as quickly as any other (it once took three seconds).
#[test]
fn the_rim_of_a_pocket() {
    let t = std::time::Instant::now();
    let body = ["box -40 -40 -5 40 40 8", &up(ELLIPSE), "cut 0 1", "fillet 2 0.8 1 -12 0 8"];
    near("rim", &body, 81382.3044558, 1e-8);
    assert!(t.elapsed().as_secs_f64() < 1.5, "{:?}", t.elapsed());
}
