//! An assembly read by several workers. Its parts have nothing to do with each other: they go out in
//! packets, each a small file of its own, come back as bodies and are placed as if read here.

use super::*;
use std::fmt::Write;

/// A part of an assembly read elsewhere.
pub enum Part {
    Read(R<GBrep>),
    /// The same solid as another part.
    As(u32),
}

/// Where the parts of an assembly come from.
pub(super) enum Hand {
    /// Read here, one after the other.
    Here,
    /// Only asked for.
    Asked(Vec<Asked>),
    /// Read elsewhere. What is missing is read here.
    Given(FxMap<u32, Part>),
}

/// A part to be read, with its units, and the parts that are the same solid.
pub(super) struct Asked {
    id: u32,
    units: [f64; 2],
    same: Vec<u32>,
    /// The entities it is made of.
    made_of: Vec<u32>,
}

impl Hand {
    /// What is known of a part.
    pub(super) fn part(&mut self, id: u32) -> Option<Part> {
        if let Hand::Given(parts) = self { parts.remove(&id) } else { None }
    }
    /// Notes a part that is needed, or that it is the same solid as an earlier one.
    pub(super) fn asked(&mut self, id: u32, units: [f64; 2], same: Option<u32>, made_of: Vec<u32>) {
        let Hand::Asked(all) = self else { return };
        match all.iter_mut().find(|p| Some(p.id) == same) {
            Some(first) => first.same.push(id),
            None if same.is_some() => {
                if let Some(first) = all.iter_mut().find(|p| p.same.contains(&same.unwrap())) { first.same.push(id) }
            }
            None => all.push(Asked { id, units, same: Vec::new(), made_of }),
        }
    }
    pub(super) fn asks(&self) -> bool {
        matches!(self, Hand::Asked(_))
    }
}

/// Some parts of a file, as places in its text.
pub struct Packet {
    head: String,
    of: Vec<std::ops::Range<usize>>,
}

impl Packet {
    /// The packet as a small file of its own, taken from the text it was found in.
    pub fn of(&self, src: &[u8]) -> Vec<u8> {
        const END: &[u8] = b"ENDSEC;\n";
        let mut out = Vec::with_capacity(self.head.len() + self.of.iter().map(|s| s.len() + 1).sum::<usize>() + END.len());
        out.extend_from_slice(self.head.as_bytes());
        for span in &self.of {
            out.extend_from_slice(&src[span.clone()]);
            out.push(b'\n');
        }
        out.extend_from_slice(END);
        out
    }
}

/// The parts of an assembly in up to `n` packets of about the same work, the largest first. None where
/// the file is no assembly, or of one part only.
pub fn split(src: &[u8], n: usize) -> R<Vec<Packet>> {
    let _budget = crate::budget::guard();
    let file = step::parse(src)?;
    let mut hand = Hand::Asked(Vec::new());
    read_file(&file, None, &mut hand)?;
    let Hand::Asked(asked) = hand else { return Ok(Vec::new()) };
    if asked.len() < 2 || n < 2 {
        return Ok(Vec::new());
    }
    let mut parts = asked;
    parts.sort_by_key(|p| std::cmp::Reverse(p.made_of.len()));
    let mut packets: Vec<(usize, Vec<usize>)> = vec![(0, Vec::new()); n.min(parts.len())];
    for (i, p) in parts.iter().enumerate() {
        let least = packets.iter_mut().min_by_key(|x| x.0).unwrap();
        least.0 += p.made_of.len();
        least.1.push(i);
    }
    Ok(packets.into_iter().map(|(_, of)| {
        let mut head = format!("PARTS {}\n", of.len());
        for &i in &of {
            let Asked { id, units: [length, angle], same, .. } = &parts[i];
            let _ = write!(head, "{id} {:x} {:x}", length.to_bits(), angle.to_bits());
            same.iter().for_each(|s| { let _ = write!(head, " {s}"); });
            head.push('\n');
        }
        head.push_str(if file.own { step::SYSTEM } else { "" });
        head.push_str("\nDATA;\n");
        let mut all: Vec<u32> = of.iter().flat_map(|&i| parts[i].made_of.iter().copied()).collect();
        all.sort_unstable();
        all.dedup();
        Packet { head, of: all.iter().filter_map(|&id| file.span(id)).collect() }
    }).collect())
}

/// Reads the parts of one packet, each under its number in the file.
pub fn read_share(packet: &[u8]) -> R<Vec<(u32, Part)>> {
    let _budget = crate::budget::guard();
    let broken = || "a broken packet".to_string();
    let mut lines = packet.split(|&b| b == b'\n').map(|l| std::str::from_utf8(l).unwrap_or(""));
    let count: usize = lines.next().and_then(|l| l.strip_prefix("PARTS ")).and_then(|n| n.parse().ok()).ok_or_else(broken)?;
    let file = step::parse(packet)?;
    let mut out = Vec::new();
    for _ in 0..count {
        let mut words = lines.next().unwrap_or("").split(' ');
        let id: u32 = words.next().and_then(|w| w.parse().ok()).ok_or_else(broken)?;
        let mut unit = || words.next().and_then(|w| u64::from_str_radix(w, 16).ok()).map(f64::from_bits).ok_or_else(broken);
        let im = Imp::new(&file, unit()?, unit()?, tolerance());
        let shells = solid_shells(&im, file.get(id).ok_or_else(broken)?)?.ok_or_else(broken)?;
        crate::budget::extend(instances::PART_MS);
        let all = 0..shells.len();
        out.push((id, Part::Read(read_groups(im, &shells, &[all]))));
        for same in words {
            out.push((same.parse().map_err(|_| broken())?, Part::As(id)));
        }
    }
    Ok(out)
}

/// As `import_with_sources`, with the parts that were read elsewhere.
pub fn import_shared(src: &[u8], parts: Vec<(u32, Part)>) -> R<(GBrep, Vec<u32>)> {
    let _budget = crate::budget::guard();
    let file = step::parse(src)?;
    let mut ids = Vec::new();
    let g = read_file(&file, Some(&mut ids), &mut Hand::Given(parts.into_iter().collect()))?;
    Ok((fans_apart(g), ids))
}
