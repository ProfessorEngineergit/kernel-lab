//! Run single-solid edits on independent solids, then rebase face history.
use super::*;
use std::collections::HashSet;

type Edit = Result<(GBrep, Vec<Option<usize>>), String>;

pub(super) fn shell(g: &GBrep, open: &[usize], thickness: f64) -> Edit {
    let r = bzk::gshell::shell(g, open, thickness)?;
    // Shell emits surviving outer faces, new inner walls, then one rim per open wire.
    let mut parents: Vec<_> = (0..g.faces.len())
        .filter(|f| !open.contains(f))
        .map(Some)
        .collect();
    let rims: Vec<_> = open
        .iter()
        .flat_map(|&f| g.faces[f].wires.iter().map(move |_| Some(f)))
        .collect();
    let walls_end = r
        .faces
        .len()
        .checked_sub(rims.len())
        .ok_or("missing shell rims")?;
    if walls_end < parents.len() {
        return Err("missing outer faces".into());
    }
    parents.resize(walls_end, None);
    parents.extend(rims);
    Ok((r, parents))
}

pub(super) fn apply(
    g: &GBrep,
    picks: &[usize],
    edges: bool,
    edit: impl Fn(&GBrep, &[usize]) -> Edit,
) -> Edit {
    let wanted: HashSet<_> = picks.iter().copied().collect();
    if wanted.is_empty() || wanted.len() != picks.len() {
        return Err("expected distinct picks".into());
    }
    if g.solids.len() == 1 {
        return edit(g, picks);
    }
    let mut seen = HashSet::new();
    let mut parents = Vec::new();
    let mut pieces = Vec::new();
    for solid in &g.solids {
        let faces: Vec<_> = solid
            .iter()
            .flat_map(|&s| g.shells[s].iter().copied())
            .collect();
        let (mut part, map) = subset_with_picks(g, &faces, 0);
        let indices = if edges { map.edges } else { map.faces };
        let mut local = Vec::new();
        for (old, new) in indices {
            if wanted.contains(&old) {
                if !seen.insert(old) {
                    return Err("ambiguous pick across solids".into());
                }
                local.push(new);
            }
        }
        // Keep void shells separate, including on unaffected parts.
        let mut at = 0;
        part.shells = solid
            .iter()
            .map(|&s| {
                let start = at;
                at += g.shells[s].len();
                (start..at).collect()
            })
            .collect();
        part.solids = vec![(0..solid.len()).collect()];
        if local.is_empty() {
            pieces.push(part);
            parents.extend(faces.into_iter().map(Some));
        } else {
            local.sort_unstable();
            let (changed, history) = edit(&part, &local)?;
            if history.len() != changed.faces.len() {
                return Err("incomplete part history".into());
            }
            parents.extend(history.into_iter().map(|source| source.map(|i| faces[i])));
            pieces.push(changed);
        }
    }
    if seen != wanted {
        return Err("pick has no owning solid".into());
    }
    // Merge adjacent pairs so the first solid is not copied once per subsequent solid.
    while pieces.len() > 1 {
        let mut queue = pieces.into_iter();
        pieces = Vec::new();
        while let Some(left) = queue.next() {
            pieces.push(match queue.next() {
                Some(right) => bzk::gprim::merge(&left, &right),
                None => left,
            });
        }
    }
    Ok((pieces.pop().ok_or("missing solid")?, parents))
}
