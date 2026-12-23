//! Face ancestry in result order.

pub struct History {
    /// (input face hash, result face hashes)
    pub modified: Vec<(f64, Vec<f64>)>,
    pub generated: Vec<f64>,
    pub deleted: Vec<f64>,
}

/// Output order is the order in which the kernel assembled the faces.
pub fn traced(inputs: &[(u64, usize)], origins: &[Option<(usize, usize)>], serial: u64) -> History {
    let base = serial as f64 * crate::SPAN;
    let mut children: Vec<_> = inputs
        .iter()
        .map(|&(_, count)| vec![Vec::new(); count])
        .collect();
    let mut generated = Vec::new();
    for (i, origin) in origins.iter().enumerate() {
        let hash = base + i as f64;
        match *origin {
            Some((side, face)) => children[side][face].push(hash),
            None => generated.push(hash),
        }
    }
    let mut modified = Vec::new();
    let mut deleted = Vec::new();
    for (&(s, _), faces) in inputs.iter().zip(children) {
        for (f, to) in faces.into_iter().enumerate() {
            let from = s as f64 * crate::SPAN + f as f64;
            if to.is_empty() {
                deleted.push(from);
            } else {
                modified.push((from, to));
            }
        }
    }
    History {
        modified,
        generated,
        deleted,
    }
}
