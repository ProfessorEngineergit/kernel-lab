//! Ducts from a square to a circle, hollowed: walls that go over smoothly into each other at the round end and
//! part below it. The volumes are those of the moved walls' sections, integrated over the height on their own.
use std::io::Write;
use std::process::{Command, Stdio};

const SQUARE: &str = "P 0 0 0 0 0 1 1 0 0 1 4 l -10 -10 10 -10 l 10 -10 10 10 l 10 10 -10 10 l -10 10 -10 -10";

fn round_end(h: f64) -> String {
    format!("P 0 0 {h} 0 0 1 1 0 0 1 4 a -4 -4 0 -5.656854249492381 4 -4 a 4 -4 5.656854249492381 0 4 4 a 4 4 0 5.656854249492381 -4 4 a -4 4 -5.656854249492381 0 -4 -4")
}

/// The volume of the shell, or what was said instead.
fn run(name: &str, base: &str, top: &str, shell: &str) -> Result<f64, String> {
    steps(name, &format!("loft 1 2 {base} {top}\nshell 0 {shell}\n"))
}

/// The volume after the steps, or what was said instead.
fn steps(name: &str, all: &str) -> Result<f64, String> {
    let out = std::env::temp_dir().join(format!("bzk-duct-{}-{name}.brep", std::process::id()));
    let mut p = Command::new(env!("CARGO_BIN_EXE_bzk-run"))
        .args([".", out.to_str().unwrap()])
        .envs([("BZK_APP", "1"), ("BZK_PRINT_VOL", "1")])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    p.stdin.take().unwrap().write_all(format!("1 1e12 {} {}\n{all}", all.lines().count() - 1, all.lines().count()).as_bytes()).unwrap();
    let o = p.wait_with_output().unwrap();
    let _ = std::fs::remove_file(&out);
    let said = String::from_utf8_lossy(&o.stdout).lines().last().unwrap_or("").to_string();
    if !said.starts_with("ok") {
        return Err(said);
    }
    String::from_utf8_lossy(&o.stderr).lines().find_map(|l| l.strip_prefix("gmass volume Some((")?.split([',', ')']).next()?.parse().ok()).ok_or(said)
}

#[test]
fn from_a_square_to_a_circle() {
    for (k, (h, t, up, through, down)) in [
        (20.0, 1.0, 1415.363422106, 1101.970492194, 1173.134457627),
        (20.0, 2.0, 2528.090954808, 2052.465181439, 2146.211069674),
        (6.0, 2.0, 1109.743429119, 753.886706673, 846.515937708),
        (6.0, 0.5, 385.295790660, 217.734332361, 260.215333748),
    ].into_iter().enumerate() {
        for (at, faces, want) in [("up", format!("1 0 0 {h}"), up), ("through", format!("2 0 0 {h} 0 0 0"), through), ("down", "1 0 0 0".into(), down)] {
            let got = run(&format!("{at}{k}"), SQUARE, &round_end(h), &format!("{t} {faces}"));
            // (The runner integrates over the faces to about 1e-8.)
            assert!(got.as_ref().is_ok_and(|v| (v - want).abs() < 3e-8 * want), "{at} {h} {t}: {got:?} for {want}");
        }
    }
}

/// Where the walls beside a corner are not alike the crease between them leaves the corner to one side.
#[test]
fn from_a_rectangle_to_a_circle() {
    let base = "P 0 0 0 0 0 1 1 0 0 1 4 l -14 -8 14 -8 l 14 -8 14 8 l 14 8 -14 8 l -14 8 -14 -8";
    for (at, faces) in [("up", "1 0 0 20"), ("through", "2 0 0 20 0 0 0")] {
        let got = run(&format!("rect-{at}"), base, &round_end(20.0), &format!("1 {faces}"));
        assert!(got.is_ok(), "{at}: {got:?}");
    }
}

/// Two flat ends, round in the middle: the walls touch smoothly half way along the corners only.
#[test]
fn square_round_square() {
    let sq = |z: f64| format!("P 0 0 {z} 0 0 1 1 0 0 1 4 l -10 -10 10 -10 l 10 -10 10 10 l 10 10 -10 10 l -10 10 -10 -10");
    let loft = format!("loft 0 3 {} P 0 0 15 0 0 1 1 0 0 1 1 c 0 0 7 {}", sq(0.0), sq(30.0));
    let through = steps("srs2", &format!("{loft}\nshell 0 1 2 0 0 0 0 0 30\n"));
    let up = steps("srs1", &format!("{loft}\nshell 0 1 1 0 0 30\n"));
    assert!(through.as_ref().is_ok_and(|v| (v - 1628.2651).abs() < 1e-3), "{through:?}");
    assert!(up.as_ref().is_ok_and(|v| (v - 1928.6933).abs() < 1e-3), "{up:?}");
}

/// Block, duct and pipe in one, the joint at the pipe rounded, hollowed through: the round's pieces meet in seams
/// that are smooth at the pipe and open a little towards the duct.
#[test]
fn adapter_with_a_rounded_joint() {
    let got = steps("joint", &format!("box -10 -10 -12 10 10 0\nloft 1 2 {SQUARE} {}\ncylinder 0 0 20 0 0 1 5.656854249492381 15\nfuse 0 1\nfuse 3 2\n\
        fillet 4 2 1 5.656854249492381 0 20\nshell 5 1 2 0 0 -12 0 0 35\n", round_end(20.0)));
    assert!(got.as_ref().is_ok_and(|v| (v - 2499.8898).abs() < 1e-3), "{got:?}");
}

/// The rim rounded, then opened on that side: the wall ends straight across under the round, along an edge of any
/// kind. A pipe along a straight spline is the cylinder.
#[test]
fn opened_inside_a_rounded_rim() {
    let more = "fillet 0 0.6 1 0 3 40\nshell 1 0.3 1 0 0 40\n";
    let plain = steps("rim-cyl", &format!("cylinder 0 0 0 0 0 1 3 40\n{more}")).unwrap();
    let pipe = "sweep P 0 0 0 0 0 1 1 0 0 1 2 a -3 0 0 3 3 0 a 3 0 0 -3 -3 0 P 0 0 0 0 -1 0 1 0 0 1 1 s 4 0 0 0 10 0 25 0 40";
    let got = steps("rim-pipe", &format!("{pipe}\n{more}")).unwrap();
    assert!((got - plain).abs() < 1e-7 * plain, "{got} for {plain}");
    // An ellipse, a bent pipe, the round end of a duct.
    let ellipse = steps("rim-ell", "extrude P 0 0 0 0 0 1 1 0 0 1 1 e 0 0 9 0 5 0 6.283185307179586 1 12 0\nfillet 0 1.5 1 9 0 12\nshell 1 0.8 1 0 0 12\n");
    assert!(ellipse.as_ref().is_ok_and(|v| (v - 497.2649063).abs() < 1e-4), "{ellipse:?}");
    let bent = steps("rim-bent", "sweep P 0 0 0 0 0 1 1 0 0 1 2 a -3 0 0 3 3 0 a 3 0 0 -3 -3 0 P 0 0 0 0 -1 0 1 0 0 1 1 s 4 0 0 0 20 20 20 20 40\n\
        fillet 0 0.6 1 20 3 40\nshell 1 0.3 1 20 0 40\n");
    assert!(bent.as_ref().is_ok_and(|v| (v - 255.5438468).abs() < 1e-3), "{bent:?}");
    let duct = steps("rim-duct", &format!("loft 1 2 {SQUARE} {}\nfillet 0 0.6 1 5.656854249492381 0 20\nshell 1 0.3 1 0 0 20\n", round_end(20.0)));
    assert!(duct.as_ref().is_ok_and(|v| (v - 459.1864735).abs() < 1e-3), "{duct:?}");
}
