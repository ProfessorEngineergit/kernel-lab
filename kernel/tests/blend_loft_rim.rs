//! The round rim of a loft from a square to a circle: its four walls go over smoothly at the rim's corners and
//! part below them.
use std::io::Write;
use std::process::{Command, Stdio};

const LOFT: &str = "loft 1 2 P 0 0 0 0 0 1 1 0 0 1 4 l -10 -10 10 -10 l 10 -10 10 10 l 10 10 -10 10 l -10 10 -10 -10 \
P 0 0 20 0 0 1 1 0 0 1 4 a -4 -4 0 -5.656854249492381 4 -4 a 4 -4 5.656854249492381 0 4 4 a 4 4 0 5.656854249492381 -4 4 a -4 4 -5.656854249492381 0 -4 -4";
const ARCS: [&str; 4] = ["5.656854249492381 0 20", "-5.656854249492381 0 20", "0 5.656854249492381 20", "0 -5.656854249492381 20"];

/// How many surfaces the result has, or what was said instead.
fn run(name: &str, step: &str) -> Result<usize, String> {
    let out = std::env::temp_dir().join(format!("bzk-loft-rim-{}-{name}.brep", std::process::id()));
    let mut p = Command::new(env!("CARGO_BIN_EXE_bzk-run"))
        .args([".", out.to_str().unwrap()])
        .env("BZK_APP", "1")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .unwrap();
    p.stdin.take().unwrap().write_all(format!("1 1e12 1 2\n{LOFT}\n{step}\n").as_bytes()).unwrap();
    let o = p.wait_with_output().unwrap();
    let faces = std::fs::read_to_string(&out).unwrap_or_default().lines().find_map(|l| l.strip_prefix("Surfaces ")?.trim().parse().ok()).unwrap_or(0);
    let _ = std::fs::remove_file(&out);
    let said = String::from_utf8_lossy(&o.stdout).lines().last().unwrap_or("").to_string();
    if said.starts_with("ok") { Ok(faces) } else { Err(said) }
}

#[test]
fn the_whole_rim() {
    for (k, op) in ["fillet 0 0.6", "fillet 0 2.5", "chamfer 0 0.6", "chamfer 0 2"].iter().enumerate() {
        // Six faces before, four blends more.
        assert_eq!(run(&format!("all{k}"), &format!("{op} 4 {}", ARCS.join(" "))), Ok(10), "{op}");
    }
}

/// One arc stands for the rim it is part of.
#[test]
fn one_arc_of_it() {
    assert_eq!(run("one", &format!("fillet 0 0.6 1 {}", ARCS[0])), Ok(10));
    assert_eq!(run("two", &format!("fillet 0 0.6 2 {} {}", ARCS[0], ARCS[2])), Ok(10));
    assert_eq!(run("cut", &format!("chamfer 0 0.6 1 {}", ARCS[1])), Ok(10));
}
