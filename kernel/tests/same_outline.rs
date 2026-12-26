//! Solids made from one sketch, or cut apart and put together again: their curved walls lie in each other,
//! whole, in part or side by side. Volumes from the plain solid.
use std::io::Write;
use std::process::{Command, Stdio};

/// The volume after the last step, or what was said instead.
fn run(name: &str, steps: &[String]) -> Result<f64, String> {
    let out = std::env::temp_dir().join(format!("bzk-same-{}-{name}.brep", std::process::id()));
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
    let got = run(name, &steps.iter().map(|s| s.to_string()).collect::<Vec<_>>());
    assert!(got.as_ref().is_ok_and(|v| (v - want).abs() < 1e-8 * want), "{name}: {got:?} for {want}");
}

/// Outlines: with corners between splines; two splines that go over into each other; one spline of eight pieces;
/// a spline that runs smoothly into lines; an ellipse.
const OUTLINES: [(&str, &str); 5] = [
    ("corners", "3 s 4 -10 -5 0 -12 5 2 12 -5 l 12 -5 12 8 s 4 12 8 4 14 -6 2 -10 -5"),
    ("smooth", "1 s 7 -10 0 -10 12 10 12 10 0 10 -12 -10 -12 -10 0"),
    ("eight", "1 s 25 15 0 15 2.12132 9.48528 6.27817 6.98528 7.77817 4.48528 9.27817 2.82843 9.4714 7.34788e-16 9 -2.82843 8.5286 -8.48528 6.44975 -9.98528 4.94975 -11.4853 3.44975 -9 2.12132 -9 1.10218e-15 -9 -2.12132 -11.4853 -6.27817 -9.98528 -7.77817 -8.48528 -9.27817 -2.82843 -9.4714 -2.20436e-15 -9 2.82843 -8.5286 4.48528 -6.44975 6.98528 -4.94975 9.48528 -3.44975 15 -2.12132 15 0"),
    ("lines", "4 l -10 -6 10 -6 s 4 10 -6 16 -6 16 6 10 6 l 10 6 -10 6 a -10 6 -16 0 -10 -6"),
    ("ellipse", "1 e 0 0 12 0 6 0 6.283185307179586 1"),
];

#[test]
fn walls_of_one_sketch() {
    for (name, p) in OUTLINES {
        let up = |z: f64, h: f64| format!("extrude P 0 0 {z} 0 0 1 1 0 0 1 {p} {h} 0");
        let a = run(name, &[up(0.0, 1.0)]).unwrap();
        let (low, high, inner, through) = (up(0.0, 8.0), up(5.0, 7.0), up(3.0, 4.0), up(-5.0, 20.0));
        is(&format!("{name}_fuse"), &[&low, &high, "fuse 0 1"], 12.0 * a);
        is(&format!("{name}_both"), &[&low, &high, "intersect 0 1"], 3.0 * a);
        is(&format!("{name}_apart"), &[&up(0.0, 12.0), &inner, "cut 0 1"], 8.0 * a);
        let block = "box -30 -30 0 30 30 10";
        is(&format!("{name}_plug"), &[block, &through, "cut 0 1", &up(0.0, 10.0), "fuse 2 3"], 36000.0);
        is(&format!("{name}_proud"), &[block, &through, "cut 0 1", &up(0.0, 12.0), "fuse 2 3"], 36000.0 + 2.0 * a);
        is(&format!("{name}_deeper"), &[block, &up(6.0, 20.0), "cut 0 1", &up(3.0, 20.0), "cut 2 3"], 36000.0 - 7.0 * a);
        is(&format!("{name}_through"), &[block, &up(6.0, 20.0), "cut 0 1", &up(-9.0, 15.0), "cut 2 3"], 36000.0 - 10.0 * a);
    }
}

/// Of two outlines on one spline, one has a part of it.
#[test]
fn a_part_of_the_same_spline() {
    let all = "extrude P 0 0 0 0 0 1 1 0 0 1 1 s 7 -10 0 -10 12 10 12 10 0 10 -12 -10 -12 -10 0 8 0";
    let half = "extrude P 0 0 5 0 0 1 1 0 0 1 3 s 4 -10 0 -10 -6 -5 -9 0 -9 l 0 -9 0 9 s 4 0 9 -5 9 -10 6 -10 0 7 0";
    let most = "extrude P 0 0 5 0 0 1 1 0 0 1 4 s 4 -10 0 -10 -6 -5 -9 0 -9 s 4 0 -9 5 -9 10 -6 10 0 l 10 0 0 9 s 4 0 9 -5 9 -10 6 -10 0 7 0";
    let (a, part) = (288.0, 288.0 - (72.0 - 45.0));
    for (name, p, b) in [("half", half, 0.5 * a), ("most", most, part)] {
        is(&format!("{name}_fuse"), &[all, p, "fuse 0 1"], 8.0 * a + 4.0 * b);
        is(&format!("{name}_cut"), &[all, p, "cut 0 1"], 8.0 * a - 3.0 * b);
        is(&format!("{name}_both"), &[all, p, "intersect 0 1"], 3.0 * b);
        is(&format!("{name}_rest"), &[p, all, "cut 0 1"], 4.0 * b);
    }
}

/// A vase, a loft through three rectangles, a pipe along a spline.
const BODIES: [(&str, &str); 3] = [
    ("vase", "revolve P 0 0 0 0 -1 0 1 0 0 1 4 l 0 0 10 0 s 4 10 0 18 8 4 16 9 30 l 9 30 0 30 l 0 30 0 0 0 0 0 0 0 1 6.283185307179586 0"),
    ("loft", "loft 0 3 P 0 0 0 0 0 1 1 0 0 1 4 l -10 -10 10 -10 l 10 -10 10 10 l 10 10 -10 10 l -10 10 -10 -10 P 0 0 15 0 0 1 1 0 0 1 4 l -6 -6 6 -6 l 6 -6 6 6 l 6 6 -6 6 l -6 6 -6 -6 P 0 0 30 0 0 1 1 0 0 1 4 l -12 -8 12 -8 l 12 -8 12 8 l 12 8 -12 8 l -12 8 -12 -8"),
    ("pipe", "sweep P 0 0 0 0 0 1 1 0 0 1 2 a -3 0 0 3 3 0 a 3 0 0 -3 -3 0 P 0 0 0 0 -1 0 1 0 0 1 1 s 4 0 0 0 20 20 20 20 40"),
];

#[test]
fn cut_apart_and_together_again() {
    let lower = "box -100 -100 -10 100 100 13";
    for (name, b) in BODIES {
        let whole = run(name, &[b.to_string()]).unwrap();
        let low = run(&format!("{name}_low"), &[b, lower, "intersect 0 1"].map(String::from)).unwrap();
        is(&format!("{name}_two"), &[b, lower, "intersect 0 1", "cut 0 1", "fuse 2 3"], whole);
        is(&format!("{name}_over"), &[b, "box -100 -100 -10 100 100 17", "box -100 -100 11 100 100 90", "intersect 0 1", "intersect 0 2", "fuse 3 4"], whole);
        is(&format!("{name}_upright"), &[b, "box 2 -100 -10 100 100 90", "intersect 0 1", "cut 0 1", "fuse 2 3"], whole);
        is(&format!("{name}_less"), &[b, lower, "intersect 0 1", "cut 0 2"], whole - low);
        is(&format!("{name}_plug"), &[b, "cylinder -30 1 12 1 0 0 2 60", "cut 0 1", "intersect 0 1", "fuse 2 3"], whole);
        is(&format!("{name}_twice"), &[b, b, "fuse 0 1"], whole);
    }
}
