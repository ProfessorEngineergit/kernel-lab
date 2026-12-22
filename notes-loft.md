# Solids from sketches: revolve, sweep, loft, tapered extrude

`kernel/src/gcreate.rs` and `kernel/src/gcreate/`; the runner calls them only for what the earlier
fast cases refuse or cannot trace. `BZK_NO_CREATE=1` switches them off. Tests: `kernel/tests/create_*.rs`.

## Idea

Each of these solids is a grid: outline pieces one way, stations of the motion the other. Pieces at a
station and ways of corners between stations are edges, a piece between two stations is a face. One
assembler (`build.rs`) makes the B-rep from the grid, holes and hollows included; one check (`check.rs`)
decides whether it leaves: edges used twice in opposite directions, one fan per corner, edges on their
faces within 5e-7, no folding spline wall, the volume equal to the closed form of the motion (1e-7
relative), and no crossing triangles where the motion alone does not rule crossings out.

- Revolve: plane, cylinder, cone, sphere, torus where the segment gives one, else a turned curve.
  Volume by Pappus. With a pitch: spline walls whose edges are exactly their boundary lines, fitted
  within 1e-8; turns that would meet are found by shifting the outline by the pitch.
- Sweep: lines push, arcs turn (exact), ellipses and cubics carry a fitted frame. The path is planar,
  so the frame of least rotation turns about the plane's normal only. Two lines meet in a mitre.
- Loft: the outline with most corners sets the count. Equal counts are matched in cyclic order by least
  squared distance; missing corners are put in by share of length, on circles and ellipses by direction.
  Ruled walls: plane, cone, cylinder, extrusion where they are one, else a spline linear in height.
  Smooth: one polynomial through up to nine outlines, a C2 cubic spline beyond.
- Taper: line walls planes, arc walls cones, others the ruled surface to the curve's parallel. Corners
  that are not straight are solved for by Newton and fitted within 1e-8. Volume by integrating sections.

## Results

- Constructed corpus: 63 -> 68 of 69 pass, none lost. New: extrude/spline, revolve/quarter,
  revolve/helix-3-turns, loft/ruled-frustum, sweep/quarter-arc. Still refused: fillet/boss-root (not ours).
- About 150 hand-made parts and 210 random ones against OCCT 7.6. Every solid returned passed
  brepcheck. Revolve, sweep and taper agree with OCCT within 1e-4 except where OCCT is wrong: it drops
  the holes of a screw, counts a hollow twice, and loses volume at sharp path corners (an L path with a
  2 x 2 square gives 80 instead of 140). OCCT refused every taper with an ellipse or spline.
- Lofts equal OCCT's when the corner counts agree. When they do not, OCCT adds the corners of both
  outlines by direction, we split by length: other faces and up to about 4 % other volume, both valid.
- STEP export of a sample of 18 read back the same except for two kinds (below); booleans with a box
  and a tilted cylinder kept the volume sum on all of them.

## What failed or surprised

- Lofts first used a cubic with chord lengths between corners: 1 to 8 % off OCCT. Its curves showed one
  polynomial of degree n - 1 up to nine outlines, and heights from the root mean square distance of the
  poles, the circle's being of degree 14. With that the volumes agree to 1e-9. From ten outlines on
  OCCT approximates (its volumes jump by 30 % from one count to the next) and we do not follow it.
- A corner on the axis needs one collapsed edge per wall; one shared edge is no manifold.
- The display mesh gives a wall between skew edges two triangles, because it looks for curvature along
  the parameter lines only: 10 % volume error on a square twisted by 0.3. The crossing check here
  therefore asks for short triangles. The mesh itself needs a term for the twist (`tess.rs`).
- A line and an arc that meet at an angle have no common section in the plane halfway; refused.
- A hollow arc tapered outwards can lose the line beside it; refused (OCCT returns an invalid solid).

## Left

- Sweep: sharp corners at arcs and curves, paths that leave a plane (the profile type has none).
- Loft: outlines with holes (OCCT ignores them silently), points as outlines.
- Taper: segments that vanish on the way up, a cone up to its tip.
- One random smooth loft is refused as crossing itself on a single pair of triangles; not settled
  whether it does.
