//! Faces that bound no volume. A sheet is a `GBrep` with shells that belong to no solid; an edge
//! that only one of its faces uses is open. Faces of a solid or a sheet become a solid by thickening
//! (`thicken`), sheets whose edges meet become one, or a solid, by sewing (`sew`), and a closed run of
//! edges is closed by a face, a sheet of its own, by filling (`fill`). They are written
//! and read as bodies are (`to_occt`, `to_step`, `from_step`); `tess`, `gextent::bounds` and `gmass::face_props` take them as they are.

mod files;
mod fill;
mod thick;

pub use crate::stepin::{import_sheets as from_step, sew_sheets as sew};
pub use files::{to_occt, to_step};
pub use fill::{fill, fill_curves};
pub use thick::thicken;
pub(crate) use thick::tolerances;

use crate::gbrep::*;

/// How often faces use each edge.
pub(crate) fn uses(g: &GBrep) -> Vec<u32> {
    let mut n = vec![0; g.edges.len()];
    g.faces.iter().flat_map(|f| f.wires.iter().flatten()).for_each(|u| n[u.0] += 1);
    n
}

/// Some faces of a body as a sheet, their neighbours left out.
pub fn sheet(g: &GBrep, faces: &[usize]) -> GBrep {
    let mut s = part(g, faces);
    s.solids.clear();
    s
}

/// The area of all faces.
pub fn area(g: &GBrep) -> Option<f64> { (0..g.faces.len()).try_fold(0.0, |a, f| Some(a + crate::gmass::face_props(g, f)?.area)) }

/// Turns the solids of one shell whose faces look inwards.
pub(crate) fn outwards(g: &mut GBrep) {
    for s in g.solids.clone() {
        let [s] = s[..] else { continue };
        if crate::gmass::props(&part(g, &g.shells[s])).is_some_and(|p| p.volume < 0.0) {
            for f in g.shells[s].clone() {
                g.faces[f].rev = !g.faces[f].rev;
            }
        }
    }
}
