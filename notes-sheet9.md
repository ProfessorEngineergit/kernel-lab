# Sheets: thicken, sew, fill (notes, sheet9)

Use and refusals: docs/sheets.md. Code: kernel/src/gsheet.rs, kernel/src/gsheet/. Tests: kernel/tests/sheet.rs.
All counts below are from dev sets (dev2, dev3), with native OCCT 7 as the judge; no holdout model was used. No
speed was measured (the machine was shared).

## What works, and the test that covers it

| | tests in kernel/tests/sheet.rs |
|---|---|
| thicken flat, round, ball, ring faces; out, in, both; against volumes in closed form (1e-7) | a_flat_face, round_faces, balls_and_rings, all_faces_leave_a_hollow |
| thicken faces that meet at an angle, walls in line or not, inside and outside of corners | faces_that_meet_at_an_angle, walls_that_do_not_go_on_in_each_other, walls_that_cross_inside_a_corner, a_hole_that_outgrows_its_face |
| thicken faces apart, rounds, free-form faces, more than a round's radius | faces_apart_and_faces_that_grow_together, rounded_corners, a_free_form_face, a_round_thinner_than_the_solid_is_thick |
| sheets: area, bounds, mesh, STEP and back, thick after reading | sheets_go_through_files |
| sew: whole solids from single faces with and without gaps, open sheets, an edge that ends on another, a hollow | faces_sewn_to_a_solid, faces_sewn_to_a_sheet, an_edge_that_ends_on_another, a_hollow_and_what_does_not_sew |
| fill: flat runs, two to four corners, none, smooth with a neighbour | flat_runs_filled, bent_runs_filled, a_hole_closed_smoothly |

Refusals tested there: a radius that vanishes; three faces at an edge, one face twice, solids, crossing sheets in
sew; open and crossing runs, five corners in no plane in fill. The other refusals in docs/sheets.md were only met
on models.

## Thicken

Asked first: can the shell do it? Only in part. `gshell::shell` goes inwards only, and its walls lie on the faces
opened next to the kept ones, so they are square to the kept face only where those neighbours are. Kept as a last
resort for exactly that case (`as_shell`), where a face shrinks to nothing on the way in.

Own construction: two layers at the two distances from the shell's helpers for moved faces and edges, walls ruled
between. Tried on random sets of 1 to 12 faces, 0.2, 1 and 5 % of the diagonal thick, out, in and both:

| | cases | solids | refused |
|---|---|---|---|
| dev2, 30 models | 174 | 133 | 41 |
| dev2, 70 other picks | 350 | 239 | 111 |
| dev3, 100 | 300 | 196 | 104 |

All 568 solids pass BRepCheck, and no point judged by its distance from the picked faces lies on the wrong side.
Eight had another volume in OCCT's tight integration by more than 1e-5; its own mesh of the same solids agrees
with ours there (its integration of extruded splines is off). OCCT's own thickening of the one-sided cases gave a
valid solid in 321 of 401 (35 threw, 38 invalid, 6 crashed, 1 failed); 292 of the 321 have our volume to 1e-4, the
others differ in how walls end at a corner or are empty. That comparison was made before the last checks took out
a few of our solids.

The common reasons for refusal: a face shrinks to nothing (80), walls that cross inside of a corner (88).

What went wrong on the way:
- Walls crossing on the inside of a corner have no simple shared end. Thickening the parts one by one and fusing
  gives the same solid where the angle is a right one or wider.
- The shell as a last resort at first gave a wrong solid (one that rolled a round about an edge the shell met).
  Since then every result is judged by points along the faces' normals before it is returned (`holds`). It turned
  down two more solids, which OCCT's classifier called wrong too.
- An arc through three points whose plane was taken from elsewhere had a frame that was not square: 5e-7 off.
- A ring whose inner circle outgrows its outer one: nested the wrong way round, and closed. The sense is checked.

## Sew

`stepin/sew.rs` does the joining (weld, pair, divide). Its driver wants everything closed, so here is another round
it: the fewest open edges win. New: parameter curves of joined edges on their second face, traced from the middle of
the edge, where no seam is near.

Every model taken apart into single faces, half of them turned over, a third of the models one face short, with
gaps of 0 and of 1e-5 of the diagonal:

| | cases | sewn as expected | refused | wrong |
|---|---|---|---|---|
| dev2 | 198 | 185 | 13 | 0 |
| dev3 | 198 | 183 | 15 | 0 |

Of those 368, two fail BRepCheck, both with gaps (00001042: a wire on a spline face whose ends OCCT finds too far
apart in the parameters; 00003516: a boundary that touches itself within the gap). BRepBuilderAPI_Sewing gives
valid results in 195 and 198: it is ahead here. All but two of the refusals are with gaps: an edge too far off a
bent face to follow, or faces that the crossing check cannot tell apart.

## Fill

| boundaries of faces | runs | filled | valid by OCCT |
|---|---|---|---|
| dev2, only runs in no plane | 119 | 98 | all |
| dev3, any | 297 | 295 | all |
| dev2, smooth with the neighbours | 119 | 20 | all |
| dev3, smooth with the neighbours | 297 | 106 | all |

Smooth fills are mostly refused because the neighbours of a face of a solid meet at sharp corners there: no smooth
face exists. Put back in the solid by sewing, 286 of 291 plain fills closed it; the other five belong to two models
whose own faces the crossing check turns down. Areas are within 2 % of BRepFill_Filling's in most cases; where they
differ much, ours is the original face's (three half cylinders) or the smaller one.

What went wrong on the way:
- The disc by a harmonic series grows without bound outside of the rim, where the spline still needs values. By
  chords between two opposite places it is linear there.
- Knots of a fit with one derivative to spare in places 6e-6 apart: the fit went on splitting there. With as many
  derivatives as the curve has it does not.
- Taking the slope's part in the neighbour's plane fails where the face starts square to it (a dome on a pipe). The
  slope is turned about the edge, away from the neighbour.
- `area` of a disc made smooth can be 5e-4 off: the integration runs through the part of the surface outside of the
  rim, where it may fold. The volume is not affected.

## Found elsewhere, not changed

- `tess::face_box` takes 17 places on each edge, so the box of a flat face with an arc is too small by up to the
  arc's height over a chord. `gxsect::RayClass` uses it and can call a point near such an arc outside (seen on
  00000008). `holds` asks a mesh for a second opinion for this reason.

- `a_changing_radius_round_an_arc` in tests/blend_linear.rs fails here (0.82425 for 0.82491), and just so at 5591a4b,
  where this work began. All other tests of the kernel pass (391, one run).
- Outside of kernel/src/gsheet: one line in lib.rs, two in stepin.rs and three in stepin/sew.rs (modules that use
  their private helpers), new steps in bzk-run.rs, whose output now goes through `gsheet::to_occt` (unchanged for
  bodies without sheets).

## Left

- More than four corners in no plane; one corner; a fill that follows curvature.
- Sharp picked faces with walls that cross at less than a right angle; sharp edges that fade out.
- A reader for BRep text (the kernel only writes it).
