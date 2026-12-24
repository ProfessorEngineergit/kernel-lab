//! One face of a groove, a pocket, a slot or a hole taken away: the floor goes on through the
//! solid, a wall takes the whole cavity with it. Volumes by hand.
use std::f64::consts::PI;
use std::io::Write;
use std::process::{Command, Stdio};

const PLATE: &str = "box 0 0 0 40 20 10";

/// Volume and number of faces after the plate got the hollow and lost the face at `pick`.
fn without(name: &str, tool: &str, pick: &str) -> Option<(f64, usize)> {
    let out = std::env::temp_dir().join(format!("bzk-cavity-{}-{name}.brep", std::process::id()));
    let mut p = Command::new(env!("CARGO_BIN_EXE_bzk-run"))
        .args([".", out.to_str().unwrap()])
        .envs([("BZK_APP", "1"), ("BZK_PRINT_VOL", "1")])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let steps = if pick.is_empty() { format!("1 1e12 2 3\n{PLATE}\n{tool}\ncut 0 1\n") } else { format!("1 1e12 3 4\n{PLATE}\n{tool}\ncut 0 1\nremoveFaces 2 1 {pick}\n") };
    p.stdin.take().unwrap().write_all(steps.as_bytes()).unwrap();
    let o = p.wait_with_output().unwrap();
    let brep = std::fs::read_to_string(&out);
    let _ = std::fs::remove_file(&out);
    let notes = String::from_utf8_lossy(&o.stderr);
    let v = notes.lines().find_map(|l| l.strip_prefix("gmass volume Some((")?.split([',', ')']).next()?.parse().ok())?;
    Some((v, brep.ok()?.lines().filter(|l| l.starts_with("Fa")).count()))
}

fn is(name: &str, tool: &str, pick: &str, want: f64) {
    let got = without(name, tool, pick).map(|x| x.0);
    assert!(got.is_some_and(|v| (v - want).abs() < 1e-8 * want), "{name}: {got:?} for {want}");
}

/// What a round of radius 2.5 whose axis lies 1.25 above the plate's top cuts off its section.
fn segment() -> f64 {
    6.25 * (0.5f64).acos() - 1.25 * (6.25f64 - 1.5625).sqrt()
}

#[test]
fn a_floor_goes_on_through_the_solid() {
    is("pocket", "box 10 5 4 20 15 24", "15 10 4", 7000.0);
    is("slot", "box 10 5 4 50 15 24", "30 10 4", 5000.0);
    is("slot-end", "box 10 5 4 50 15 24", "10 10 7", 5600.0);
    is("hole", "cylinder 10 10 4 0 0 1 3 20", "10 10 4", 8000.0 - 90.0 * PI);
    is("groove-end", "cylinder 10 10 11.25 1 0 0 2.5 60", "10 10 9", 8000.0 - 40.0 * segment());
}

#[test]
fn a_wall_takes_the_whole_cavity_with_it() {
    is("pocket-wall", "box 10 5 4 20 15 24", "10 10 7", 8000.0);
    is("slot-wall", "box 10 5 4 50 15 24", "30 5 7", 8000.0);
    is("through-wall", "box -10 5 4 50 15 24", "20 5 7", 8000.0);
    is("hole-wall", "cylinder 10 10 4 0 0 1 3 20", "13 10 7", 8000.0);
    is("groove-wall", "cylinder 10 10 11.25 1 0 0 2.5 60", "20 10 8.75", 8000.0);
    is("groove-inside", "cylinder 10 10 11.25 1 0 0 2.5 20", "20 10 8.75", 8000.0);
}

/// A groove cut by a round tool whose seam lies in its bottom is one face.
#[test]
fn a_groove_is_one_face() {
    let (v, faces) = without("whole", "cylinder -5 10 11.25 1 0 0 2.5 60", "").unwrap();
    assert!((v - (8000.0 - 40.0 * segment())).abs() < 1e-5, "{v}");
    // Two of the top, the bottom, four sides and the groove.
    assert_eq!(faces, 8);
    is("groove", "cylinder -5 10 11.25 1 0 0 2.5 60", "20 10 8.75", 8000.0);
}
