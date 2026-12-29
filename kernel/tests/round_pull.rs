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

/// The ball at a corner stands for the rounds that meet in it: pulled, it goes as far from the corner as they
/// give it.
#[test]
fn the_ball_at_a_corner() {
    let (m, k) = (2.0 - 2.0 / 3f64.sqrt(), 3f64.sqrt() - 1.0);
    let all = |r: f64| format!("fillet 0 {r} 3 10 0 0 0 10 0 0 0 10");
    for (name, d, r) in [("ball in", -k, 3.0), ("ball out", 0.5 * k, 1.5)] {
        let want = run("ball", &["box 0 0 0 20 20 20", &all(r)]).unwrap();
        is(name, &["box 0 0 0 20 20 20", &all(2.0), &pull(d, m, m, m)], want);
    }
}

#[test]
fn pulled_beyond_its_edge() {
    let m = 2.0 - 2f64.sqrt();
    let got = run("beyond", &["box 0 0 0 20 20 10", "fillet 0 2 1 0 0 5", &pull(1.0, m, m, 5.0)]);
    assert!(got.as_ref().is_err_and(|e| e.contains("more than 0.8284")), "{got:?}");
}

/// Rounds beside a pulled face go along as they are; what lies behind them stays.
#[test]
fn rounds_go_along_with_a_face() {
    let v = |name: &str, x: &[String]| run(name, &x.iter().map(|x| &x[..]).collect::<Vec<_>>());
    let same = |name: &str, steps: Vec<String>, want: Vec<String>| {
        let (got, want) = (v(name, &steps), v("along_want", &want).unwrap());
        assert!(got.as_ref().is_ok_and(|x| (x - want).abs() < 1e-9 * want), "{name}: {got:?} for {want}");
    };
    // A plate with a rounded hole: thicker or thinner, and its hole wider.
    let plate = |h: f64, r: f64| vec![format!("box 0 0 0 40 40 {h}"), format!("cylinder 20 20 -1 0 0 1 {r} 20"), "cut 0 1".into(), format!("fillet 2 1 1 20 {} {h}", 20.0 + r)];
    let with = |mut s: Vec<String>, d: f64, at: &str| { s.push(format!("pullFaces {} {d} 1 {at}", s.len() - 1)); s };
    for d in [2.0, -0.5, -2.0] {
        same("along_plate", with(plate(10.0, 5.0), d, "35 3 10"), plate(10.0 + d, 5.0));
    }
    same("along_hole", with(plate(10.0, 5.0), -1.0, "25 20 5"), plate(10.0, 6.0));
    // Round corners, and a round rim that runs over them.
    let rounded = |y: f64, z: f64, rim: bool| {
        let mut s = vec![format!("box 0 {y} 0 40 30 {z}"), format!("fillet 0 5 4 0 {y} 5 40 {y} 5 0 30 5 40 30 5")];
        if rim { s.push(format!("fillet 1 2 1 20 {y} {z}")); }
        s
    };
    for d in [1.5, -1.5] {
        same("along_side", with(rounded(0.0, 10.0, false), d, "20 0 5"), rounded(-d, 10.0, false));
        same("along_side_rim", with(rounded(0.0, 10.0, true), d, "20 0 5"), rounded(-d, 10.0, true));
        same("along_top_rim", with(rounded(0.0, 10.0, true), d, "20 15 10"), rounded(0.0, 10.0 + d, true));
    }
    // A pocket with round corners and a round foot: a wall and the floor.
    let pocket = |x: f64, z: f64| {
        vec![
            "box 0 0 0 60 40 20".to_string(),
            format!("box {x} 10 {z} 50 30 35"),
            format!("fillet 1 4 4 {x} 10 15 {x} 30 15 50 10 15 50 30 15"),
            "cut 0 2".into(),
            format!("fillet 3 2 1 30 10 {z}"),
        ]
    };
    for d in [3.0, -2.0] {
        same("along_wall", with(pocket(10.0, 5.0), d, "10 20 12"), pocket(10.0 + d, 5.0));
        same("along_floor", with(pocket(10.0, 5.0), d, "30 20 5"), pocket(10.0, 5.0 + d));
    }
    // A boss with a round foot: wider, and the floor round it up.
    let boss = |z: f64, r: f64| vec![format!("box 0 0 0 40 40 {z}"), format!("cylinder 20 20 {} 0 0 1 {r} {}", z - 1.0, 23.0 - z), "fuse 0 1".into(), format!("fillet 2 2 1 {} 20 {z}", 20.0 + r)];
    same("along_boss", with(boss(10.0, 6.0), 1.0, "14 20 17"), boss(10.0, 7.0));
    same("along_ground", with(boss(10.0, 6.0), 2.0, "5 5 10"), boss(12.0, 6.0));
}

/// A wall of a hole, a pocket or a boss taken away: its rounds go too, and what it belonged to closes. A round
/// that others run over goes alone, a piece of a run without ends takes the whole run along.
#[test]
fn walls_with_rounds_are_removed() {
    let is = |name: &str, steps: &[&str], want: f64| {
        let got = run(name, steps);
        assert!(got.as_ref().is_ok_and(|x| (x - want).abs() < 1e-9 * want), "{name}: {got:?} for {want}");
    };
    let with = |a: &[&'static str], b: &[&'static str]| [a, b].concat();
    let hole = ["box 0 0 0 40 40 10", "cylinder 20 20 -1 0 0 1 5 20", "cut 0 1", "fillet 2 1 1 20 25 10"];
    is("rem_hole", &with(&hole, &["removeFaces 3 1 25 20 4"]), 16000.0);
    let blind = ["box 0 0 0 40 40 10", "cylinder 20 20 4 0 0 1 5 20", "cut 0 1", "fillet 2 1 1 20 25 10", "fillet 3 1 1 20 25 4"];
    is("rem_blind", &with(&blind, &["removeFaces 4 1 25 20 7"]), 16000.0);
    let boss = ["box 0 0 0 40 40 10", "cylinder 20 20 9 0 0 1 6 13", "fuse 0 1", "fillet 2 2 1 26 20 10", "fillet 3 1 1 26 20 22"];
    is("rem_boss", &with(&boss, &["removeFaces 4 1 14 20 15"]), 16000.0);
    let rib = ["box 0 0 0 40 30 10", "box 15 0 9 20 30 25", "fuse 0 1", "fillet 2 2 2 15 15 10 20 15 10"];
    is("rem_rib", &with(&rib, &["removeFaces 3 1 15 15 18"]), 12000.0);
    let pocket = ["box 0 0 0 60 40 20", "box 10 10 5 50 30 35", "fillet 1 4 4 10 10 15 10 30 15 50 10 15 50 30 15", "cut 0 2", "fillet 3 2 1 30 10 5"];
    is("rem_pocket", &with(&pocket, &["removeFaces 4 1 10 20 12"]), 48000.0);
    // Its foot alone; then one of its corners, under the round foot.
    let pi = std::f64::consts::PI;
    is("rem_foot", &with(&pocket, &["removeFaces 4 1 30 10.585786 5.585786"]), 48000.0 - 15.0 * (800.0 - (4.0 - pi) * 16.0));
    let three = ["box 0 0 0 60 40 20", "box 10 10 5 50 30 35", "fillet 1 4 3 10 30 15 50 10 15 50 30 15", "cut 0 2", "fillet 3 2 4 30 10 5 10 20 5 30 30 5 50 20 5"];
    is("rem_corner", &with(&pocket, &["removeFaces 4 1 11.171573 11.171573 12"]), run("rem_three", &three).unwrap());
    let plate = ["box 0 0 0 40 30 10", "fillet 0 5 4 0 0 5 40 0 5 0 30 5 40 30 5", "fillet 1 2 1 20 0 10"];
    is("rem_rim", &with(&plate, &["removeFaces 2 1 20 0.585786437626905 9.414213562373095"]), 10.0 * (1200.0 - (4.0 - pi) * 25.0));
}

/// Walls that go over smoothly into each other lean together, with a round rim or foot as without: the same solid
/// as when the rim is made round afterwards, whether one wall is picked or all.
#[test]
fn a_smooth_chain_of_walls_leans_together() {
    let with = |a: &[&'static str], b: &[&'static str]| [a, b].concat();
    let plate = ["box 0 0 0 40 30 10", "fillet 0 5 4 0 0 5 40 0 5 0 30 5 40 30 5"];
    let want = run("lean_after", &with(&plate, &["draft 1 0.05 0 0 1 0 0 0 1 20 0 5", "fillet 2 2 1 20 0.5 10"])).unwrap();
    let pocket = ["box 0 0 0 60 40 20", "box 10 10 5 50 30 35", "fillet 1 4 4 10 10 15 10 30 15 50 10 15 50 30 15", "cut 0 2"];
    let hollow = run("lean_foot", &with(&pocket, &["draft 3 0.05 0 0 1 0 0 20 1 10 20 12", "fillet 4 2 1 30 10.75 5"])).unwrap();
    for (name, steps, want) in [
        ("lean_one", with(&plate, &["fillet 1 2 1 20 0 10", "draft 2 0.05 0 0 1 0 0 0 1 20 0 5"]), want),
        ("lean_four", with(&plate, &["fillet 1 2 1 20 0 10", "draft 2 0.05 0 0 1 0 0 0 4 20 0 4 40 15 4 20 30 4 0 15 4"]), want),
        ("lean_pocket", with(&pocket, &["fillet 3 2 1 30 10 5", "draft 4 0.05 0 0 1 0 0 20 1 10 20 12"]), hollow),
    ] {
        let got = run(name, &steps);
        assert!(got.as_ref().is_ok_and(|x| (x - want).abs() < 1e-9 * want), "{name}: {got:?} for {want}");
    }
}

/// One wall of a slot pulled or removed: all walls round it move together, the rounds at its rim go along, the face
/// the rim ends on stays where it is. Against the slot cut wider from the start.
#[test]
fn a_slot_with_a_round_rim_gets_wider() {
    let with = |a: &[&'static str], b: &[&'static str]| [a, b].concat();
    let slot = ["box 0 0 0 80 30 8", "box 20 10 -1 60 20 9", "cylinder 20 15 -1 0 0 1 5 10", "cylinder 60 15 -1 0 0 1 5 10", "cutMany 0 3 1 2 3"];
    let wide = ["box 0 0 0 80 30 8", "box 20 8 -1 60 22 9", "cylinder 20 15 -1 0 0 1 7 10", "cylinder 60 15 -1 0 0 1 7 10", "cutMany 0 3 1 2 3"];
    let one = run("slot_one", &with(&wide, &["fillet 4 1 1 40 8 8"])).unwrap();
    let two = run("slot_two", &with(&wide, &["fillet 4 1 2 40 8 8 40 8 0"])).unwrap();
    let bare = run("slot_bare", &wide).unwrap();
    let pi = std::f64::consts::PI;
    let hole = ["box 0 0 0 40 40 10", "cylinder 20 20 -1 0 0 1 5 20", "cut 0 1"];
    for (name, steps, want) in [
        ("slot_a", with(&slot, &["fillet 4 1 1 40 10 8", "pullFaces 5 -2 1 40 10 4"]), one),
        ("slot_b", with(&slot, &["fillet 4 1 1 40 10 8", "pullFaces 5 -2 1 15 15 4"]), one),
        ("slot_c", with(&slot, &["fillet 4 1 2 40 10 8 40 10 0", "pullFaces 5 -2 1 40 10 4"]), two),
        ("slot_d", with(&slot, &["fillet 4 1 1 40 10 8", "removeFaces 5 1 40 10 4"]), 19200.0),
        // A chamfer that the push goes past is gone.
        ("slot_e", with(&slot, &["chamfer 4 1 1 40 10 8", "pullFaces 5 -2 1 40 10 4"]), bare),
        ("past_a", with(&hole, &["chamfer 2 1 1 25 20 10", "pullFaces 3 -2 1 25 20 4"]), 16000.0 - 490.0 * pi),
        ("past_b", with(&hole, &["fillet 2 1 1 25 20 10", "chamfer 3 1 1 25 20 0", "pullFaces 4 -2 1 25 20 5"]), run("past_w", &["box 0 0 0 40 40 10", "cylinder 20 20 -1 0 0 1 7 20", "cut 0 1", "fillet 2 1 1 27 20 10"]).unwrap()),
    ] {
        let got = run(name, &steps);
        assert!(got.as_ref().is_ok_and(|x| (x - want).abs() < 1e-9 * want), "{name}: {got:?} for {want}");
    }
}

/// A wall between round corners pulled: its corners come along, the walls behind them stay where they are.
#[test]
fn a_wall_between_round_corners_moves_alone() {
    let with = |a: &[&'static str], b: &[&'static str]| [a, b].concat();
    let plate = ["box 0 0 0 40 30 20", "fillet 0 5 4 0 0 10 40 0 10 40 30 10 0 30 10"];
    let cut = ["box 1 0 0 40 30 20", "fillet 0 5 4 1 0 10 40 0 10 40 30 10 1 30 10"];
    // A box on it that stands exactly where a round begins.
    let foot = ["box -5 5 -3 20 10 0", "fuse 1 2"];
    for (name, steps, want) in [
        ("corner_a", with(&plate, &["pullFaces 1 -1 1 0 15 10"]), run("corner_aw", &cut).unwrap()),
        ("corner_b", with(&with(&plate, &foot), &["pullFaces 3 -1 1 0 15 10"]), run("corner_bw", &with(&cut, &foot)).unwrap()),
    ] {
        let got = run(name, &steps);
        assert!(got.as_ref().is_ok_and(|x| (x - want).abs() < 1e-9 * want), "{name}: {got:?} for {want}");
    }
}

/// A side of a block on a plate, or of a pocket in it, with rounds at its foot or its rim, is what the block of
/// the new width has with the same rounds.
#[test]
fn a_side_with_rounds_at_its_corners() {
    let plate = "box 0 0 0 40 30 20";
    for (kind, z, n) in [("boss", 20, 2), ("boss", 20, 4), ("boss", 25, 2), ("boss", 25, 3), ("pocket", 20, 3), ("pocket", 20, 4)] {
        for d in [3, -3] {
            let block = |x: i32| {
                let m = f64::from(10 + x) / 2.0;
                let edges = [format!("{x} 15 {z}"), format!("{m} 8 {z}"), format!("{m} 22 {z}"), format!("10 15 {z}")];
                let (from, to, how) = if kind == "boss" { (20, 25, "fuse") } else { (15, 26, "cut") };
                vec![plate.to_string(), format!("box 10 8 {from} {x} 22 {to}"), format!("{how} 0 1"), format!("fillet 2 1 {n} {}", edges[..n].join(" "))]
            };
            let (h, way) = if kind == "boss" { (22.5, d) } else { (18.0, -d) };
            let mut steps = block(30);
            steps.push(format!("pullFaces 3 {way} 1 30 15 {h}"));
            let list = |s: &[String]| run(&format!("side-{kind}-{z}-{n}-{d}"), &s.iter().map(|x| x.as_str()).collect::<Vec<_>>());
            let (got, want) = (list(&steps), list(&block(30 + d)));
            assert!(matches!((&got, &want), (Ok(a), Ok(b)) if (a - b).abs() < 1e-9 * b), "{kind} at {z}, {n} rounds, by {d}: {got:?} for {want:?}");
        }
    }
}

/// Rounds that lie on others are taken off before them and come back after them.
#[test]
fn a_side_with_rounds_in_layers() {
    let block = |x: i32| vec![
        format!("box 9 14 8 {x} 33 33"),
        format!("fillet 0 3 2 {x} 14 20 {x} 33 20"),
        format!("fillet 1 1 1 {x} 23 33"),
    ];
    let mut steps = block(39);
    steps.push("pullFaces 2 3 1 39 23 20".into());
    let list = |s: &[String]| run("layers", &s.iter().map(|x| x.as_str()).collect::<Vec<_>>());
    let (got, want) = (list(&steps), list(&block(42)));
    assert!(matches!((&got, &want), (Ok(a), Ok(b)) if (a - b).abs() < 1e-9 * b), "{got:?} for {want:?}");
}

/// A face pulled until it lies flush with the next one, where nothing is left between them.
#[test]
fn flush_with_what_is_there() {
    let plate = "box 0 0 0 40 30 20";
    let on = [plate, "box 10 8 20 30 22 25", "fuse 0 1"];
    let with = |more: &[&'static str]| on.iter().copied().chain(more.iter().copied()).collect::<Vec<_>>();
    is("side", &with(&["pullFaces 2 10 1 30 15 22"]), 24000.0 + 30.0 * 14.0 * 5.0);
    is("two sides", &with(&["pullFaces 2 10 2 30 15 22 10 15 22"]), 24000.0 + 40.0 * 14.0 * 5.0);
    let direct = |edges: &str| run("direct", &[plate, "box 10 8 20 40 22 25", "fuse 0 1", edges]).unwrap();
    // The round goes with the foot it lay on; the others run on to the plate's end.
    let foot = direct("fillet 2 1 3 25 8 20 25 22 20 10 15 20");
    is("foot", &with(&["fillet 2 1 4 20 8 20 20 22 20 10 15 20 30 15 20", "pullFaces 3 10 1 30 15 23"]), foot);
    let top = direct("fillet 2 2 4 25 8 25 25 22 25 10 15 25 40 15 25");
    is("top", &with(&["fillet 2 2 4 20 8 25 20 22 25 10 15 25 30 15 25", "pullFaces 3 10 1 30 15 21"]), top);
    let two = ["box 5 8 15 15 22 21", "box 20 8 15 30 22 21", "cutMany 0 2 1 2"];
    for d in ["-5", "-7"] {
        let last = format!("pullFaces 3 {d} 1 15 15 18");
        is("pockets", &[plate, two[0], two[1], two[2], &last], 24000.0 - 25.0 * 14.0 * 5.0);
    }
    is("ribs", &[plate, "box 5 8 20 15 22 25", "box 20 8 20 30 22 25", "fuse 0 1", "fuse 3 2", "pullFaces 4 5 1 15 15 22"], 24000.0 + 25.0 * 14.0 * 5.0);
}
