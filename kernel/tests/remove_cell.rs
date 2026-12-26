//! Faces taken away whose gap is closed by the faces around it going on, and shells opened at a wall
//! that goes all the way round. Volumes by hand.
use std::f64::consts::PI;
use std::io::Write;
use std::process::{Command, Stdio};

/// The volume after the last step, or what was said instead.
fn run(name: &str, steps: &[&str]) -> Result<f64, String> {
    let out = std::env::temp_dir().join(format!("bzk-cell-{}-{name}.brep", std::process::id()));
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

const BORE: [&str; 3] = ["box 0 0 0 20 20 20", "cylinder 10 10 -1 0 0 1 5 22", "cut 0 1"];

/// A bore with a chamfer at both ends: without its wall the chamfers go on to their tips.
#[test]
fn a_bore_between_two_chamfers() {
    is("bore", &[&BORE[..], &["chamfer 2 1 2 15 10 0 15 10 20", "removeFaces 3 1 15 10 10"]].concat(), 8000.0 - 144.0 * PI);
}

/// What is left of a cup without its outer side is the hollow, inside out: no solid.
#[test]
fn a_cup_without_its_outside_is_refused() {
    let got = run("cup", &["sphere 0 0 0 10", "sphere 0 0 0 9", "cut 0 1", "box -20 -20 0 20 20 20", "cut 2 3", "removeFaces 4 1 0 0 -10"]);
    assert!(got.is_err(), "{got:?}");
}

/// Opened at the wall of a bore: the rim is a band at each end. At the side of a disc only its two ends
/// are left, which hang together nowhere.
#[test]
fn a_shell_opened_at_a_round_wall() {
    is("inside", &[&BORE[..], &["shell 2 1 1 15 10 10"]].concat(), 2168.0 - 50.0 * PI);
    let got = run("outside", &["cylinder 0 0 0 0 0 1 10 6", "shell 0 1 1 10 0 3"]);
    assert!(got.as_ref().is_err_and(|e| e.contains("separate solids")), "{got:?}");
}

/// A square boss beside the edge, with corners the ball cannot roll round: it stands on what the
/// blend leaves under it.
#[test]
fn a_blend_beside_a_square_boss() {
    let plate = ["box 0 0 0 40 30 10", "box 10 1 10 20 9 22", "fuse 0 1"];
    // Under the boss, 1 to 3 from the edge.
    let under = 6.0 - 0.5 * (2.0 * 5f64.sqrt() + 9.0 * (2.0f64 / 3.0).asin());
    is("round", &[&plate[..], &["fillet 2 3 1 30 0 10"]].concat(), 12960.0 - 40.0 * (9.0 - 9.0 * PI / 4.0) + 10.0 * under);
    is("chamfer", &[&plate[..], &["chamfer 2 3 1 30 0 10"]].concat(), 12960.0 - 180.0 + 20.0);
}

/// Two round faces with their seams at different places: the circle in which they meet again has a
/// corner on each.
#[test]
fn a_round_between_faces_with_seams_apart() {
    let l = 39f64.sqrt();
    let h = 8.0 - l;
    let want = 25.0 * PI * (14.0 - l) + 4.0 / 3.0 * PI * 512.0 - PI * h * h * (24.0 - h) / 3.0;
    let neck = ["cylinder 0 0 0 0 0 1 5 10", "rotate 0 0 0 0 0 0 1 1.0", "sphere 0 0 14 8", "fuse 1 2"];
    let z = 14.0 - l;
    let on = [format!("fillet 3 1 1 5 0 {z}"), "removeFaces 4 1 5.0871 0 7.7001".to_string()];
    is("neck", &[&neck[..], &on.each_ref().map(|x| &x[..])].concat(), want);
    // The same as a hollow.
    let hollow = ["box -20 -20 0 20 20 30", "cut 4 3"];
    let on = [format!("fillet 5 1 1 5 0 {z}"), "removeFaces 6 1 5.0871 0 7.7001".to_string()];
    is("hollow", &[&neck[..], &hollow, &on.each_ref().map(|x| &x[..])].concat(), 48000.0 - want);
}

/// Blends at a step of a shaft whose lower part is turned: rings about the axis (Pappus).
#[test]
fn blends_round_a_step_of_a_turned_shaft() {
    let shaft = ["cylinder 0 0 0 0 0 1 5 10", "rotate 0 0 0 0 0 0 1 1.0", "cylinder 0 0 6 0 0 1 8 10", "fuse 1 2"];
    let whole = 790.0 * PI;
    let (area, off) = (1.0 - PI / 4.0, (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI));
    let ring = |r: f64| 2.0 * PI * r * area;
    is("foot", &[&shaft[..], &["fillet 3 1 1 5 0 6"]].concat(), whole + ring(5.0 + off));
    is("rim", &[&shaft[..], &["fillet 3 1 1 8 0 6"]].concat(), whole - ring(8.0 - off));
    is("bevel", &[&shaft[..], &["chamfer 3 1 1 5 0 6"]].concat(), whole + PI * (5.0 + 1.0 / 3.0));
    is("back", &[&shaft[..], &["fillet 3 1 1 5 0 6", "removeFaces 4 1 5.2928932188 0 5.7071067812"]].concat(), whole);
}

const ROUND: [&str; 2] = ["box 0 0 0 20 20 20", "fillet 0 4 1 20 20 10"];

/// A round with a rib on it, with a notch in it, with a groove that only just reaches it: the sharp corner
/// comes back round what is there.
#[test]
fn a_round_with_something_on_it() {
    let go = |name: &str, more: &[&str], want: f64| is(name, &[&ROUND[..], more].concat(), want);
    go("rib", &["box 17 14 5 26 18 10", "fuse 1 2", "removeFaces 3 1 18.8284 18.8284 15"], 8120.0);
    go("notch", &["box 17 -1 8 26 26 12", "cut 1 2", "removeFaces 3 1 18.8284 18.8284 15"], 7760.0);
    go("groove", &["box 18.9 -1 8 26 26 12", "cut 1 2", "removeFaces 3 1 18.8284 18.8284 15"], 7912.0);
    go("ribs", &["box 14 18 5 18 26 10", "fuse 1 2", "box 18 14 11 26 18 16", "fuse 3 4", "removeFaces 5 1 18.8284 18.8284 18"], 8240.0);
}
