# Sheets: thicken, sew, fill

In kernel/src/gsheet.rs and kernel/src/gsheet/. A sheet is a `GBrep` whose shell belongs to no solid; an edge
that one face uses is open. Everything that takes a `GBrep` and does not ask for a volume takes a sheet:
`tess::tessellate`, `gextent::bounds`, `gmass::face_props`.

```rust
use bzk::gsheet::*;                       // Err: refused, with the reason

sheet(&g, &faces) -> GBrep                // some faces of a body, without the rest
area(&g) -> Option<f64>

thicken(&g, &faces, from, to)             // the solid between two distances from the faces, from <= 0 <= to,
                                          // along the outward normals: (0, t) out, (-t, 0) in, (-t, t) both
fill(&g, &edges, &smooth_with)            // a closed run of edges (any order) closed by a face; it goes on
                                          // smoothly in the faces of g named, along the edges they share
fill_curves(&[(curve, t0, t1), ..])       // the same for curves
sew(&[&a, &b, ..], tol)                   // edges that lie on each other within tol become one; what closes
                                          // becomes a solid, what does not stays a sheet

to_occt(&g) -> String                     // BRep text, written only: the kernel has no reader for it
to_step(&g) -> Result<String>             // surface models; solids and sheets not in one file
from_step(&bytes)                         // surface models read; a closed shell comes back as a solid
```

`gshell::pick_faces` finds faces by points. Runner steps: `sheet`, `thicken`, `sew`, `fill`, `sheetRoundtrip`
(their arguments are noted in bzk-run.rs).

## What the results are

**thicken.** Walls stand on the open edges, square to the face there: plane, cylinder, cone, extrusion or a
fitted spline. Picked faces that meet at an angle are taken as far as they meet, inside and outside of the
corner. Where such an edge ends at the border and the two walls do not lie in one plane, the gap on the
corner's outside is a flat face square to the edge; on its inside the two solids are fused. Faces that hang
together become one solid, others separate ones, fused where they touch. All faces of a solid leave a hollow.
Unlike the shell (`gshell::shell`), whose walls lie on the opened faces and which goes inwards only.

**fill.** A run in a plane: that plane. Else two to four corners: a Coons patch. No corner: over the disc, by
chords. Slopes to neighbours are met within 2e-4 rad, or it is refused.

**sew.** The smallest tolerance that leaves the fewest open edges is used, up to the one given. Faces are turned
to a common side. A closed shell inside another becomes its hollow.

## What is refused

- thicken: a face, an edge or a radius that shrinks to nothing (inwards also tried as a shell), faces that fold,
  walls that cross at less than a right angle, faces that meet almost but not quite smoothly (5e-5 to 1.5e-3 rad)
  or like a knife, a boundary with a cusp, a solid that runs into itself, more than one sharp edge that ends in
  one corner of the border.
- fill: open, branching or crossing runs; one corner; more than four corners outside of a plane; a face that
  folds; smoothness where edges and neighbours ask for different directions at a corner.
- sew: solids among the parts, three faces at an edge, faces on top of each other, sheets that run into each
  other, shells inside of a hollow, a boundary that cannot be followed on its face.
- from_step: assemblies. to_step: solids and sheets together.
