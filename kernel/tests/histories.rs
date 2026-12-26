//! Whole modelling histories through the program runner: every one is built, and its last step has
//! the volume that OCCT gave for it (for 12.4.8, 22.12.8, 22.47.8 and 60.6.5, where OCCT's last step does nothing,
//! fails or is wrong, the volume by hand or that of the solid built without the hole).
use std::io::Write;
use std::process::{Command, Stdio};

#[test]
fn histories_keep_their_volumes() {
    keep(include_str!("histories/agreed.txt"), 101);
}

/// Whole models of everyday kinds: a plate with 144 holes, gears, an enclosure, a bottle, a knob.
#[test]
fn everyday_models_keep_their_volumes() {
    keep(include_str!("histories/everyday.txt"), 33);
}

/// Rounds and chamfers all along spline outlines with sharp corners.
#[test]
fn blends_round_pointed_outlines_keep_their_volumes() {
    keep(include_str!("histories/outlines.txt"), 18);
}

/// Rounds and chamfers where walls, rims and floors of pockets and bosses meet, some picked, some not.
#[test]
fn blends_in_pockets_and_on_bosses_keep_their_volumes() {
    keep(include_str!("histories/pockets.txt"), 20);
}

/// Rounds and chamfers at the foot of ribs on a pipe, a ball and a plate, some foot edges left sharp, with
/// OCCT's volumes; and at the root of a lofted blade. Those keep the volume they had when they were first
/// built: with a blunt trailing edge within 7e-6 of OCCT's, with a sharp one up to 3e-4 more, as both rounds go on
/// there until they meet.
#[test]
fn blends_at_ribs_and_blades_keep_their_volumes() {
    keep(include_str!("histories/ribs.txt"), 32);
}

/// Bores and bosses that only just touch a wall, and hollows round pockets with a rounded floor.
#[test]
fn flush_bores_and_hollowed_pockets_keep_their_volumes() {
    keep(include_str!("histories/flush.txt"), 14);
}

/// Shells opened at the foot of a wall, and overlapping tools cut at once.
#[test]
fn shells_opened_at_the_foot_of_a_wall_keep_their_volumes() {
    keep(include_str!("histories/levels.txt"), 27);
}

/// Boxes hollowed round letters cut through them: walls that bend tighter than they are thick.
#[test]
fn shells_round_letters_keep_their_volumes() {
    keep(include_str!("histories/letters.txt"), 8);
}

/// Solids that came out differently in another position.
#[test]
fn results_do_not_depend_on_the_position() {
    keep(include_str!("histories/positions.txt"), 10);
}

fn keep(text: &str, least: usize) {
    let cases: Vec<&str> = text.split("\n= ").skip(1).collect();
    assert!(cases.len() >= least);
    let next = std::sync::atomic::AtomicUsize::new(0);
    let bad = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|s| {
        for n in 0..4 {
            let (next, bad, cases) = (&next, &bad, &cases);
            s.spawn(move || loop {
                let k = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                let Some(case) = cases.get(k) else { break };
                let (head, program) = case.split_once('\n').unwrap();
                let (name, want) = head.split_once(' ').unwrap();
                let want: f64 = want.parse().unwrap();
                let out = std::env::temp_dir().join(format!("bzk-history-{}-{least}-{n}.brep", std::process::id()));
                let mut p = Command::new(env!("CARGO_BIN_EXE_bzk-run"))
                    .args([".", out.to_str().unwrap()])
                    .envs([("BZK_APP", "1"), ("BZK_PRINT_VOL", "1"), ("BZK_CHECK_PCURVES", "1")])
                    .stdin(Stdio::piped())
                    .stdout(Stdio::piped())
                    .stderr(Stdio::piped())
                    .spawn()
                    .unwrap();
                p.stdin.take().unwrap().write_all(format!("{program}\n").as_bytes()).unwrap();
                let o = p.wait_with_output().unwrap();
                let _ = std::fs::remove_file(&out);
                let (said, notes) = (String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr));
                let volume = notes.lines().find_map(|l| l.strip_prefix("gmass volume Some((")?.split([',', ')']).next()?.parse::<f64>().ok());
                let curves = notes.lines().any(|l| l.starts_with("pcurves off: 0 "));
                if !volume.is_some_and(|v| (v - want).abs() <= 2e-6 * want) || !curves {
                    bad.lock().unwrap().push(format!("{name}: {} volume {volume:?} for {want}, parameter curves {curves}", said.trim()));
                }
            });
        }
    });
    let bad = bad.into_inner().unwrap();
    assert!(bad.is_empty(), "{} of {}:\n{}", bad.len(), cases.len(), bad.join("\n"));
}

/// Shells that would have walls without thickness are refused, not returned.
#[test]
fn walls_that_touch_are_refused() {
    refused(include_str!("histories/walls_touch.txt"), 3, "unsupported shell");
}

#[test]
fn wrong_results_are_refused() {
    refused(include_str!("histories/refused.txt"), 1, "unsupported");
}

fn refused(text: &str, count: usize, how: &str) {
    let cases: Vec<&str> = text.split("\n= ").skip(1).collect();
    assert_eq!(cases.len(), count);
    for (n, case) in cases.iter().enumerate() {
        let (name, program) = case.split_once('\n').unwrap();
        let out = std::env::temp_dir().join(format!("bzk-refused-{}-{}-{n}.brep", std::process::id(), text.len()));
        let mut p = Command::new(env!("CARGO_BIN_EXE_bzk-run"))
            .args([".", out.to_str().unwrap()])
            .env("BZK_APP", "1")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .unwrap();
        p.stdin.take().unwrap().write_all(format!("{program}\n").as_bytes()).unwrap();
        let o = p.wait_with_output().unwrap();
        let _ = std::fs::remove_file(&out);
        let said = String::from_utf8_lossy(&o.stdout);
        assert!(said.contains(how), "{name}: {}", said.trim());
    }
}
