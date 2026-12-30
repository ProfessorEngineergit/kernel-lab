//! Runs recorded calls natively, to look into one with a debugger or the kernel's diagnostics.
//!   replay calls.txt [folder for the bodies as BREP text]
//! One call per line: `C op numbers...`, or `R op path` for a file.

use bzk_glue::store::{get, Item};
use bzk_glue::*;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    for (k, line) in std::fs::read_to_string(&a[1]).unwrap().lines().enumerate() {
        let mut w = line.split(' ');
        let (kind, op) = (w.next().unwrap(), w.next().unwrap().parse::<u32>().unwrap());
        let t = std::time::Instant::now();
        eprintln!("== {k} {}", &line[..line.len().min(160)]);
        let out = unsafe {
            let out = if kind == "R" {
                let b = std::fs::read(w.next().unwrap()).unwrap();
                let p = bz_alloc_bytes(b.len());
                std::ptr::copy_nonoverlapping(b.as_ptr(), p, b.len());
                bz_read(op, p, b.len())
            } else {
                let v: Vec<f64> = w.map(|x| x.parse().unwrap()).collect();
                let p = bz_alloc(v.len());
                std::ptr::copy_nonoverlapping(v.as_ptr(), p, v.len());
                bz_call(op, p, v.len())
            };
            std::slice::from_raw_parts(out.add(1), *out as usize)
        };
        let ms = t.elapsed().as_secs_f64() * 1e3;
        if out[0] != 0.0 {
            println!("{k} op {op} {ms:.1} ms REFUSED {}", out[1..].iter().map(|&c| c as u8 as char).collect::<String>());
            continue;
        }
        println!("{k} op {op} {ms:.1} ms -> {:?}", &out[1..if std::env::var("REPLAY_ALL").is_ok() { out.len() } else { out.len().min(9) }]);
        // Edges that do not lie on their faces: the picture of such a body is wrong where its volume is right.
        if let (true, Some(&id)) = (std::env::var_os("REPLAY_CHECK").is_some() && matches!(op, 1 | 2 | 14 | 15 | 17 | 25..=29 | 33..=36 | 40..=42 | 45 | 48 | 50..=53 | 65 | 66), out.get(1)) {
            if let Ok(Item::Body(g)) = get(id) {
                let off = bzk::gcheck::pcurves_off(&g.whole(), 1e-4);
                if let Some(worst) = off.iter().map(|x| x.2).reduce(f64::max) {
                    println!("{k} op {op} OFF {} edges, worst {worst:e}: {:?}", off.len(), &off[..off.len().min(4)]);
                }
            }
        }
        if let (Some(dir), Some(&id)) = (a.get(2), out.get(1)) {
            if let (Ok(Item::Body(g)), true) = (get(id), matches!(op, 1 | 2 | 14 | 15 | 17 | 25..=29 | 33..=36 | 40..=42 | 45 | 48 | 50..=53)) {
                std::fs::write(format!("{dir}/{k}.brep"), g.whole().to_occt()).unwrap();
            }
        }
    }
}
