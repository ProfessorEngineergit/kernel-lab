//! Sheets from STEP: the shells of surface models, read as the shells of solids are. (A part of `stepin`.)

use super::*;

/// The surface models of a file. A shell without an open edge becomes a solid, any other a sheet.
pub fn import_sheets(src: &[u8]) -> R<GBrep> {
    let _budget = crate::budget::guard();
    let file = step::parse(src)?;
    let mut contexts = units::Contexts::default();
    let mut im = Imp::new(&file, 1., 1., 1e-7);
    let mut shells = Vec::new();
    for (_, e) in file.numbered() {
        contexts.observe(&file, e)?;
        if matches!(e.name(), "MAPPED_ITEM" | "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") || e.has("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") {
            return Err("STEP: sheets in an assembly".into());
        }
        if e.name() != "SHELL_BASED_SURFACE_MODEL" {
            continue;
        }
        for sh in e.args().get(1).and_then(Val::list).ok_or("STEP: surface model without shells")? {
            shells.push(faces_of(&im, args_of(im.ent(sh)?)?, false)?);
        }
    }
    if shells.is_empty() {
        return Err("STEP: no surface model".into());
    }
    (im.len, im.ang) = contexts.resolve(&file, 0)?;
    let mut g = read_shells(im, &shells)?;
    let uses = crate::gsheet::uses(&g);
    let closed = |s: &Vec<usize>| s.iter().flat_map(|&f| g.faces[f].wires.iter().flatten()).all(|u| g.edges[u.0].curve.is_none() || uses[u.0] == 2);
    let solid: Vec<usize> = (0..g.shells.len()).filter(|&s| closed(&g.shells[s])).collect();
    g.solids = solid.iter().map(|&s| vec![s]).collect();
    crate::gsheet::outwards(&mut g);
    Ok(fans_apart(g))
}
