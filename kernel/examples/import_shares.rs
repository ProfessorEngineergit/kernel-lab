//! An assembly read in packets by several threads, held against the same file read in one go.
use bzk::stepin;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let threads: usize = args[0].parse().unwrap();
    for file in &args[1..] {
        let text = std::fs::read(file).unwrap();
        let t = Instant::now();
        let packets: Vec<Vec<u8>> = stepin::split(&text, 4 * threads).unwrap().iter().map(|p| p.of(&text)).collect();
        let split = t.elapsed().as_secs_f64();
        let next = std::sync::atomic::AtomicUsize::new(0);
        // (Bodies are not sent between threads: each hands its own over as text of every number in it.)
        let mut took = vec![0.0; packets.len()];
        let sizes: Vec<usize> = packets.iter().map(Vec::len).collect();
        std::thread::scope(|s| {
            let all: Vec<_> = (0..threads).map(|_| s.spawn(|| {
                let mut mine = Vec::new();
                loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some(p) = packets.get(i) else { return mine };
                    let t = Instant::now();
                    let n = stepin::read_share(p).unwrap().len();
                    mine.push((i, t.elapsed().as_secs_f64(), n));
                }
            })).collect();
            all.into_iter().flat_map(|h| h.join().unwrap()).for_each(|(i, t, _)| took[i] = t);
        });
        println!("{file}: split {split:.1} s, packets read by {:.1} s, each {:.1?} s of {sizes:?} bytes", t.elapsed().as_secs_f64(), took);
        if std::env::var_os("SAME").is_some() {
            let parts = packets.iter().flat_map(|p| stepin::read_share(p).unwrap()).collect();
            let t = Instant::now();
            let (a, ia) = stepin::import_shared(&text, parts).unwrap();
            println!("placed in {:.1} s", t.elapsed().as_secs_f64());
            let (b, ib) = stepin::import_with_sources(&text).unwrap();
            println!("the same: {}", ia == ib && format!("{a:?}") == format!("{b:?}"));
        }
    }
}
