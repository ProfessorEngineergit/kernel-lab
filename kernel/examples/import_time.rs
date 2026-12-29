//! How long files take to be read: file by file, with the number of faces.
fn main() {
    for file in std::env::args().skip(1) {
        let Ok(text) = std::fs::read(&file) else { continue };
        let t = std::time::Instant::now();
        let r = bzk::stepin::import(&text);
        if let (Ok(g), Some(_)) = (&r, std::env::var_os("LIST")) {
            for (i, shells) in g.solids.iter().enumerate() {
                let faces: Vec<usize> = shells.iter().flat_map(|&s| g.shells[s].iter().copied()).collect();
                let one = bzk::gbrep::part(g, &faces);
                println!("solid {i} {} faces {} edges, volume {:.9}", faces.len(), one.edges.len(), bzk::gmass::volume(&one).unwrap_or(f64::NAN));
            }
        }
        println!("{:9.1} ms  {:6.1} MB  {}  {file}", t.elapsed().as_secs_f64() * 1e3, text.len() as f64 / 1e6, r.map_or_else(|e| e, |g| format!("{} faces, {} solids", g.faces.len(), g.solids.len())));
    }
}
