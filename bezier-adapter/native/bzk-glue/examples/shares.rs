//! shares <threads> <file.step>: an assembly read in packets by threads, as the browser's workers do,
//! against the same file read in one go; both bodies written out and held against each other.
use bzk_glue::*;
use std::time::Instant;

fn file(p: *const f64) -> Vec<u8> {
    let o = unsafe { std::slice::from_raw_parts(p.add(1), *p as usize) };
    if o[0] != 0.0 {
        panic!("{}", o[1..].iter().map(|&c| c as u8 as char).collect::<String>());
    }
    let bytes = unsafe { std::slice::from_raw_parts(o[1] as usize as *const u8, o[2] as usize) }.to_vec();
    bz_release_file();
    bytes
}
fn read(op: u32, b: &[u8]) -> *const f64 {
    let p = bz_alloc_bytes(b.len());
    unsafe {
        std::ptr::copy_nonoverlapping(b.as_ptr(), p, b.len());
        bz_read(op, p, b.len())
    }
}
fn body(text: &[u8]) -> Vec<u8> {
    let o = read(63, text);
    let id = unsafe { *o.add(2) };
    let p = bz_alloc(1);
    unsafe { *p = id };
    file(bz_call(62, p, 1))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let threads: usize = args[1].parse().unwrap();
    let text = std::fs::read(&args[2]).unwrap();
    let t = Instant::now();
    let count = unsafe { *read(75, &text).add(2) } as usize;
    let packets: Vec<Vec<u8>> = (0..count).map(|i| {
        let p = bz_alloc(1);
        unsafe { *p = i as f64 };
        file(bz_call(78, p, 1))
    }).collect();
    println!("{} packets after {:.1} s", packets.len(), t.elapsed().as_secs_f64());
    let next = std::sync::atomic::AtomicUsize::new(0);
    let shares: Vec<Vec<u8>> = std::thread::scope(|s| {
        let all: Vec<_> = (0..threads).map(|_| s.spawn(|| {
            let mut mine = Vec::new();
            while let Some(p) = packets.get(next.fetch_add(1, std::sync::atomic::Ordering::Relaxed)) {
                mine.push(file(read(76, p)));
            }
            mine
        })).collect();
        all.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    println!("read after {:.1} s, {:.0} MB", t.elapsed().as_secs_f64(), shares.iter().map(Vec::len).sum::<usize>() as f64 / 1e6);
    shares.iter().for_each(|s| { read(77, s); });
    let a = body(&[]);
    println!("whole after {:.1} s, {:.0} MB", t.elapsed().as_secs_f64(), a.len() as f64 / 1e6);
    let t = Instant::now();
    let b = body(&text);
    println!("in one go {:.1} s; the same: {}", t.elapsed().as_secs_f64(), a == b);
}
