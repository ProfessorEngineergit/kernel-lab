//! Sheets written and read. The writers know solids only: a sheet goes through them as if its shells
//! were solids, and what they are called is put right afterwards.

use crate::gbrep::*;

type R<T> = Result<T, String>;

/// The shells of no solid.
pub(super) fn loose(g: &GBrep) -> Vec<usize> { (0..g.shells.len()).filter(|s| !g.solids.iter().flatten().any(|x| x == s)).collect() }

/// The body in OCCT's text format, sheets as shells beside the solids.
pub fn to_occt(g: &GBrep) -> String {
    let free = loose(g);
    let mut s = g.to_occt();
    if free.is_empty() {
        return s;
    }
    let uses = super::uses(g);
    let open = |sh: usize| g.shells[sh].iter().flat_map(|&f| g.faces[f].wires.iter().flatten()).any(|u| uses[u.0] == 1 && g.edges[u.0].curve.is_some());
    // The shapes at the end of the list: shells, solids, the compound. They are numbered from the end.
    let from = s.find("\nTShapes ").unwrap_or(0);
    let mut at = from;
    for sh in 0..g.shells.len() {
        const CLOSED: &str = "\nSh\n\n0101100\n";
        let Some(k) = s[at..].find(CLOSED) else { break };
        at += k;
        if open(sh) {
            s.replace_range(at..at + CLOSED.len(), "\nSh\n\n0101000\n");
        }
        at += CLOSED.len();
    }
    if let Some(k) = s.rfind("Co\n\n1100000\n") {
        let list: String = free.iter().map(|i| format!("+{} 0 ", g.shells.len() + g.solids.len() + 1 - i)).collect();
        s.insert_str(k + "Co\n\n1100000\n".len(), &list);
    }
    s
}

/// STEP with the sheets as surface models. Solids and sheets do not go into one file.
pub fn to_step(g: &GBrep) -> R<String> {
    let free = loose(g);
    if free.is_empty() {
        return Ok(crate::stepout::export(g));
    }
    if !g.solids.is_empty() {
        return Err("STEP: solids and sheets in one body".into());
    }
    let mut h = g.clone();
    h.solids = free.iter().map(|&s| vec![s]).collect();
    // (No name in the file holds these words: the writer leaves them empty.)
    let mut s = crate::stepout::export(&h).replace("=CLOSED_SHELL(", "=OPEN_SHELL(").replace("=ADVANCED_BREP_SHAPE_REPRESENTATION(", "=MANIFOLD_SURFACE_SHAPE_REPRESENTATION(");
    const SOLID: &str = "=MANIFOLD_SOLID_BREP('',";
    while let Some(k) = s.find(SOLID) {
        let from = k + SOLID.len();
        let end = from + s[from..].find(')').ok_or("STEP: a shell without an end")?;
        let shell = s[from..end].to_string();
        s.replace_range(k..end, &format!("=SHELL_BASED_SURFACE_MODEL('',({shell})"));
    }
    Ok(s)
}
