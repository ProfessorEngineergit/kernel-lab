//! Shells of turned bodies: cups, bottles, vases, rings. Volumes worked out by hand where the walls are lines and
//! arcs, by integrating the moved outline for the vase, else those another kernel gives too.
use std::f64::consts::PI;
use std::io::Write;
use std::process::{Command, Stdio};

/// The volume of the shell, or what was said instead.
fn run(name: &str, outline: &str, shell: &str) -> Result<f64, String> {
    steps(name, outline, &format!("shell 0 {shell}\n")).map(|x| x.0)
}

/// The volume after more steps on the turned body, and how many surfaces it has.
fn steps(name: &str, outline: &str, more: &str) -> Result<(f64, usize), String> {
    let out = std::env::temp_dir().join(format!("bzk-turned-{}-{name}.brep", std::process::id()));
    let n = more.lines().count();
    let mut p = Command::new(env!("CARGO_BIN_EXE_bzk-run"))
        .args([".", out.to_str().unwrap()])
        .envs([("BZK_APP", "1"), ("BZK_PRINT_VOL", "1")])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let steps = format!("1 1e12 {n} {}\nrevolve P 0 0 0 0 -1 0 1 0 0 1 {outline} 0 0 0 0 0 1 6.283185307179586 0\n{more}", n + 1);
    p.stdin.take().unwrap().write_all(steps.as_bytes()).unwrap();
    let o = p.wait_with_output().unwrap();
    let faces = std::fs::read_to_string(&out).unwrap_or_default().lines().find_map(|l| l.strip_prefix("Surfaces ")?.trim().parse().ok()).unwrap_or(0);
    let _ = std::fs::remove_file(&out);
    let said = String::from_utf8_lossy(&o.stdout).lines().last().unwrap_or("").to_string();
    if !said.starts_with("ok") {
        return Err(said);
    }
    String::from_utf8_lossy(&o.stderr).lines().find_map(|l| l.strip_prefix("gmass volume Some((")?.split([',', ')']).next()?.parse().ok()).map(|v| (v, faces)).ok_or(said)
}

fn is(name: &str, outline: &str, shell: &str, want: f64) {
    let got = run(name, outline, shell);
    assert!(got.as_ref().is_ok_and(|v| (v - want).abs() < 1e-7 * want), "{name}: {got:?} for {want}");
}

/// A frustum's volume.
fn cone(a: f64, b: f64, h: f64) -> f64 {
    PI * h * (a * a + a * b + b * b) / 3.0
}

const CONE: &str = "3 l 0 0 12 0 l 12 0 0 20 l 0 20 0 0";
const VASE: &str = "4 l 0 0 8 0 s 4 8 0 18 10 2 25 6 40 l 6 40 0 40 l 0 40 0 0";
/// Its foot rounded.
const ROUND: &str = "5 l 0 0 6 0 a 6 0 7.414213562373095 0.5857864376269049 8 2 s 4 8 2 18 12 2 25 6 40 l 6 40 0 40 l 0 40 0 0";
/// The arc is one whose circle reaches over the axis.
const BOTTLE: &str = "6 l 0 0 10 0 l 10 0 10 20 a 10 20 7.0710678118654755 27.071067811865476 4 30 l 4 30 4 40 l 4 40 0 40 l 0 40 0 0";

#[test]
fn a_cone_opened_and_closed() {
    // The slanted wall stands w further in along the floor.
    let s = 20.0f64.hypot(12.0);
    let w = s / 20.0;
    let whole = cone(12.0, 0.0, 20.0);
    is("open", CONE, "1 1 0 0 0", whole - cone(12.0 - w, 0.0, (12.0 - w) / 0.6));
    is("shut", CONE, "1 0", whole - cone(12.0 - w - 0.6, 0.0, (12.0 - w - 0.6) / 0.6));
}

#[test]
fn rings() {
    let ring = "4 l 10 0 20 0 l 20 0 20 8 l 20 8 10 8 l 10 8 10 0";
    is("top", ring, "1 1 15 0 8", PI * (300.0 * 8.0 - (19.0f64.powi(2) - 121.0) * 7.0));
    is("within", ring, "1 1 10 0 4", PI * (300.0 * 8.0 - (19.0f64.powi(2) - 100.0) * 6.0));
    is("shut", ring, "1 0", PI * (300.0 * 8.0 - (19.0f64.powi(2) - 121.0) * 6.0));
    let torus = "2 a 14 0 10 4 6 0 a 6 0 10 -4 14 0";
    is("torus", torus, "1 0", 2.0 * PI * PI * 10.0 * (16.0 - 9.0));
}

#[test]
fn vases() {
    is("top", VASE, "1 1 0 0 40", 2212.1437771);
    is("foot", VASE, "1 1 0 0 0", 2128.1003471);
    is("both", VASE, "0.8 2 0 0 40 0 0 0", 1664.55092);
    is("round", ROUND, "1 1 0 0 40", 2165.27824);
}

#[test]
fn bottles() {
    is("top", BOTTLE, "1 1 0 0 40", 2205.75043);
    is("foot", BOTTLE, "1 1 0 0 0", 1979.55577);
    is("both bottle", BOTTLE, "1.5 2 0 0 0 0 0 40", 2823.65357);
}

/// Next to a round the wall ends straight across.
#[test]
fn opened_beside_a_round() {
    let cup = "5 l 0 0 12 0 l 12 0 12 18 a 12 18 11.414213562373096 19.414213562373096 10 20 l 10 20 0 20 l 0 20 0 0";
    let turned = |r: f64, out: f64, h: f64| {
        // Cylinder up to the round, and the round itself by its section's moment.
        let c = out - r;
        PI * out * out * (h - r) + PI * c * c * r + 2.0 * PI * (c * PI * r * r / 4.0 + r * r * r / 3.0)
    };
    // Hollow: up to the moved round's top, and a straight cut of radius 10 through the wall above it.
    let hollow = turned(1.0, 11.0, 18.0) + PI * 100.0;
    is("cup", cup, "1 1 0 0 20", turned(2.0, 12.0, 20.0) - hollow);
}

/// What is thinner than its walls opens nothing.
#[test]
fn refused() {
    let bowl = "5 a 0 0 7.071067811865475 2.9289321881345254 10 10 l 10 10 6 10 a 6 10 4.242640687119286 5.757359312880714 0 4 l 0 4 0 0";
    assert!(run("rim", &bowl.replacen('5', "4", 1), "1 1 8 0 10").is_err());
    assert!(run("neck", BOTTLE, "4.5 1 0 0 40").is_err());
}

/// The hollow of a step nearer to the axis than the wall is thick goes round it in a torus that would meet itself.
#[test]
fn a_tight_corner() {
    let stem = "7 l 0 0 12 0 l 12 0 12 8 l 12 8 2 8 l 2 8 2 11 l 2 11 9 11 l 9 11 9 24 l 9 24 0 24 l";
    let stem = &format!("8 {} 0 24 0 0", &stem[2..]);
    assert!(run("stem", stem, "3 1 0 0 24").is_err(), "nothing leads through the stem");
    // A dish on a foot narrower than its wall, open below.
    let dish = "6 l 0 0 2 0 l 2 0 2 8 l 2 8 14 8 l 14 8 14 20 l 14 20 0 20 l 0 20 0 0";
    // The hollow's floor lies at 11, over the foot sqrt(9 - s^2) above its corner, s inwards from there:
    // 2 pi times the integral of (2 - s)(3 - sqrt(9 - s^2)) from 0 to 2 more is gone.
    let root = 0.5 * (2.0 * 5f64.sqrt() + 9.0 * (2.0f64 / 3.0).asin());
    let dip = 2.0 * PI * (6.0 - (2.0 * root - (27.0 - 5f64.powf(1.5)) / 3.0));
    is("dish", dish, "3 1 0 0 20", PI * (4.0 * 8.0 + 196.0 * 12.0 - 121.0 * 9.0) - dip);
}

/// The rim beside a wall of free form is one torus or one cone, and the body is still hollowed after it.
#[test]
fn rims() {
    let near = |name: &str, more: &str, want: f64, faces: usize| {
        let got = steps(name, VASE, more);
        assert!(got.as_ref().is_ok_and(|v| (v.0 - want).abs() < 1e-7 * want && v.1 == faces), "{name}: {got:?} for {want}, {faces}");
    };
    near("fillet", "fillet 0 0.4 1 -6 0 40\n", 9297.53152938, 4);
    near("chamfer", "chamfer 0 0.4 1 -6 0 40\n", 9296.88206414, 4);
    near("both rims", "fillet 0 0.4 1 -6 0 40\nfillet 1 0.6 1 -8 0 0\nshell 2 0.3 1 0 0 40\n", 699.632604807, 9);
    let got = steps("bottle", BOTTLE, "fillet 0 0.4 1 -4 0 40\nfillet 1 0.6 1 -10 0 0\nshell 2 0.3 1 0 0 40\n");
    assert!(got.as_ref().is_ok_and(|v| (v.0 - 699.251246609).abs() < 1e-6), "{got:?}");
}
