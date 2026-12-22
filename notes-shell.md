# Notes: shell

## Concave edges that meet (gshell_joins.rs, kept)
- What the reference builds: `MakeThickSolidByJoin(solid, faces, -t, 1e-3)` with the default arc
  join, so the offset goes inward, opened faces stay where they are, and a concave edge of the
  solid gets a pipe of radius t round the original edge (the points at distance t from it).
- One plan for all pipe ends instead of a case per corner: round each vertex the faces form a
  cycle, tangent faces count as one, and the kinds of the edges left decide.
  - all concave: arcs of the ball of radius t round the vertex; three or more moved faces add a
    patch of the ball, two join the pipes (a tangent chain). Edges may be arcs (parts of a torus).
  - one concave, two convex: the third moved face cuts the pipe (as before).
  - two concave, one convex: two cylinders of one radius with crossing axes meet in a plane
    ellipse. If the walls lean differently, the wall met second first cuts the other pipe.
  - concave, convex, concave, convex: each pipe is cut by one moved face of the other pair.
- A closed concave circle whose two faces both have a seam at its vertex is a ring as well.
- Development set: 163, 346, 1792, 2259, 3435 pass, also 444, 2094, 2554, which OCCT fails. Volume
  and area agree with OCCT's to 1e-6 relative or better, face counts too (3435: 22 for 21, the ring
  round an edge the file cuts in two stays in two).
- Tests (kernel/tests/shell_concave.rs) against volumes in closed form: boss, boss with a leaning
  wall, rounded, half-round and square pocket, the four-edge vertex.
- Opt-out: BZK_NO_SHELL_JOINS.

## Clearance of the walls (gshell_clear.rs, kept)
- Found while testing: a blind hole over a floor of 1.5 with walls of 1 gave a body whose floor
  passes through itself. The checks looked at wires crossing within one moved face; two moved
  faces passing through each other away from their edges went unseen.
- Now every sampled point of the inner side must keep distance t from every kept face, and every
  sampled point of the outer side from every moved face. Edges are sampled once each, curved faces
  also inside; two flat faces come nearest at a boundary point, so they need no inner samples.
- A first version took the boundary polygons at their word: their chords cut arcs by enough to
  give false alarms (2964, then nine more when the side of an edge was asked at a corner). Points
  near a chord that stands for an arc now ask the edge itself.
- Also checked: every edge of the offset is used once in each direction.
- Opt-out: BZK_NO_SHELL_CLEAR. No passing case lost.

## Moved edges that are neither lines nor circles (kept)
- An edge between two curved walls (a bore opening into a wider one), or a line or circle that
  does not stay one when its faces move, is the section of the moved surfaces: 33 samples solved
  in planes across the old edge, refused where the edge would turn round, then fitted with the
  boolean's own section fit, which also gives the parameter curves.
- A closed edge alone at its vertex leaves the vertex free along the edge; it is taken across from
  the old one.
- 953, 1002, 3215 pass; volumes agree with OCCT's to 4e-7 relative or better.
- The parameter polygons of a face's wires could lie whole periods apart, so a hole in a cylinder
  was not compared with the boundary round it. They are moved together before the checks.
- Test: two bores that meet, against the volume by quadrature. Opt-out: BZK_NO_SHELL_SECTION.

## Apexes and poles (kept)
- A degenerate edge (cone apex, sphere pole) has one use and no curve; it moves with its vertex. A
  cone's apex moves to the moved cone's apex: a hollow's conical tip stays sharp, as OCCT builds it
  (a ball of radius t would touch it only at one distance; the wall there is t / sin of the
  half-angle, thicker than t, so the clearance check holds).
- 630 passes (two drilled holes with conical ends), volume as OCCT's.
- Test: a cone, and a block with a hemispherical hollow. Opt-out: BZK_NO_SHELL_POLES.

## Extruded spline walls (gshell_profile.rs, kept)
- Such a wall moves as the offset of its profile, extruded again. The offset of a spline is fitted
  over the old parameters (cubic pieces, halved until within 1e-10 of the part's size), so the
  parameter curves stay lines. Refused: a profile that is slanted, closed, jumps in curvature, or
  would fold (1 - curvature x t near zero).
- The moved edge on a plane across the wall is the moved profile itself, not another fit.
- 3904 (119 faces, a profile 262 long, walls of 0.0375) first refused with "rim is not a ring": the
  32 chords of the profile strayed from it by more than the wall. Edges now take as many chords as
  keep them within t/20, and the crossing check sweeps the chords in order instead of comparing
  all pairs.
- 3904 passes, 276 faces and volume as OCCT's. occt-wasm's mesher skips one of its faces; the
  checker's native retry confirms the mesh.
- Test: a cubic wall between flat ones, against the area by quadrature.
  Opt-out: BZK_NO_SHELL_PROFILE.
- The moved profile's curve on the plane across it is copied cubic by cubic. A resampled one was off
  by 6e-6 on a profile of 570 pieces, and the edge then fell back to a second fit.
- A wall that draws in to a neck between its own two arms: at t = 0.98 of half the neck the volume
  is the one by quadrature (1e-7), at 1.001 and above it is refused by the clearance check, further
  on by the crossing wires.

## Cost, and what the clearance check may skip
- Instructions per shell (callgrind, m0 -> now): 0123 1.68M -> 3.28M, 1171 0.70M -> 0.77M,
  1313 8.5M -> 14.6M, 1533 1.67M -> 2.70M, 3369 40.3M -> 36.1M, 0890 104M -> 65M, 2920 188M -> 156M.
  Small parts with large arcs pay up to 1.95 times for the check and the finer chords; large parts
  gain from the swept crossing check.
- A moved plane, cylinder or sphere is not asked against the very face it came from: it is at t
  everywhere. Cones, tori and extrusions are, since they can come back to within t of themselves.
- Left: grid points near an arc ask every edge of the face; a box per edge would cut that.

## State
- Shell category, development set (109 with the constructed ones): 49 pass, 0 fail, 60 unsupported.
  Before: 36. None lost. OCCT native solves none of the 60 (it passes 32 of the 109).
