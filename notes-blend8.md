# Blends with options: what was tried

What came of it, signatures and step syntax: docs/blends.md. All numbers by bzk-run, bench/tools/brepcheck
(OCCT's check) and the tests named; volumes are the kernel's own exact quadrature.

## 1. Sizes that change along a run

- **Idea.** The rolling ball that follows any edge (gfillet_chain/free.rs) with a radius taken from a law over the
  run's length: linear, or a monotone cubic after Fritsch and Butland. The run is divided at the places given, so each
  piece has one cubic; pieces where the size stays go the way of `blend` and remain cylinders and tori.
- **Which section.** The true envelope of a ball that grows (as `blend_linear`) tilts its contacts by r'. Where the
  law's slope or the edge's curvature jumps, two envelopes do not meet. So each section across the edge is the arc of
  the ball of just that size: exact radius at each place, no gap. `blend_linear` stays the envelope.
- **Result.** Lines, arcs, ellipses, splines, open and closed, convex and concave, chamfers too. Against integrals made
  apart from it: 1e-5 of what is taken off or better. OCCT's BRepFilletAPI on a box edge, radius 1 to 4 over 40: with a
  table of 41 radii 23939.91108, here 23939.91149, closed form 23939.91149. (OCCT's own two-radius call gives
  23938.32: its law between the two is not linear.)
- **Found by random runs, fixed.** (a) Pieces of one edge were smoothed each to its own tolerance, by their own size:
  the joint gaped by 6e-5. Now all by the least size of the run. (b) A chamfer's first guess took the piece's largest
  size and gave up where the first section is less than half of it. (c) Two joints in 1040 runs lay 1.01 times their
  tolerance off the surface: the pcurve is fitted closer now.

## 2. Curvature-continuous and conic sections

- **What the size means.** Tried on paper: contacts at a distance, or the ball's. The ball's: neighbours do not change
  with the section, a size fits for all or for none, and on faces that turn the distance would give another
  round at every place.
- **Curvature.** Degree 5 over the ball's contacts: the curvature poles come from the faces' normal curvature across the
  edge. Curvature on both sides of the contact lines differs by less than 4e-8 (times the radius; a ball's by 1 or more)
  on a pin at a slant, two pipes, a drilled pipe and a barrel's rim, with constant and changing size.
- **Conic.** One span with a weight above 1.5 rushes through its ends: fits did not converge and quadrature was off
  by 1e-3. It is divided in halves until the weight lies in 0.3 to 1.5. What is left: OCCT's own volume integration
  over an extrusion or revolution of a sharp conic (rho above 0.6) is off by up to 6 % of what is taken off, as it does
  not divide at the section's inner knot. The kernel's own agrees with the closed integrals to 1e-5; the surface is exact.

## 3. Between two faces that share no edge

- **Idea.** Take away what lies between and within the ball's reach (`gedit::remove`), let the faces meet, blend that edge,
  and accept only if both contact lines lie on the two faces as they were. Then it is the ball's own result, and any
  section works.
- **Result.** Steps, chamfers, lips, grooves, notches in an edge, collars and undercuts round a boss: equal to the
  plain part's blend. 350 random corners (interior angle 50 to 140 degrees, convex and concave): all equal to the plain
  part's blend to 1e-6 of its volume. (At first 12 chamfers on obtuse corners were refused: their reach had been taken for a
  ball's.)
- **Left.** `gedit::remove` refuses the chamfer or round at the foot of a pin at a slant and between two pipes ("a face
  would turn", "an edge turns"): the closing ellipse comes back the wrong way round, a defect in choosing its direction from the
  old closed edge (gedit.rs `section`, `heading` at the edge's start, which is not where the new edge starts). Not my file. Faces
  whose surfaces never meet (a ball in a slot between a boss and a wall) are refused.

## 4. Seam edges of lofts

- **Why refused.** At the corner four faces meet (box wall, box wall, loft wall, loft wall): the blend ends in two walls,
  not in one. Now the end is cut piece by piece, one for each wall the section crosses, also where it covers the end of a
  side edge (all four seam edges, where the second blend runs over the first one's end).
- The walls may be tangent to each other where the section changes from one to the next, so the sign of the gap to
  the second wall says nothing. The side of the edge between them does.
- **Tried and dropped.** Bodies for the cut with freeform hosts carried on in the solid: the boolean refuses them ("overlay:
  general surface"), and the direct way one edge after another does it.
- **Result.** The box 16 x 10 x 5 with a free loft to a circle: single edges, all four at once, one after another give the
  same solid; what is taken off goes to the integral over the tangent planes' sections as the size goes to 0 (0.5 %).
  190 random seams, 1 to 4 edges: 143 valid, 3 refused, none invalid; the other 44 have a loft that leaves its face
  square, which is tangent to the box's walls: there is no edge to round ("the edge is not convex").
- OCCT on one such edge, r 0.5: takes off 0.00224, here 0.00099, the integral 0.00099.

## 5. Refused blends on foreign models: not done

The programs in wild/ read their models from corpus/_cache of the main checkout, which this work may not open. None of
them is in the sets at hand. One start with the worktree's own path ended before any model was read: there
is no such file.

## Random runs

| kind | runs | valid | refused | invalid |
|---|--:|--:|--:|--:|
| sizes and sections along runs (polygons with arcs, splines, ellipses, circles; rims, feet, holes), seeds 1 to 5, before the last fixes | 1240 | 1199 | 39 | 2 |
| the same, seeds 11, 12, 21, after them | 900 | 884 | 16 | 0 |
| between two faces | 350 | 350 | 0 | 0 |
| seams of lofts | 190 | 143 | 47 | 0 |

- The two invalid ones are the joint tolerances above; both programs are valid now.
- Of the 884, 732 have the volume of the integral over the outline to 1e-5 of what is taken off, and 6 have stretches where a
  ball of constant size is larger than an arc's radius, where that integral counts twice (the same as `blend` gives
  there). The other 146 are open runs whose ends lie at slanted walls, where the integral does not hold either: these were only
  checked for validity. For such ends the test `ends_at_slanted_walls` integrates the cut sections: 48 cases within 1e-3,
  mostly 1e-5.
- Refused are sizes above the bend of an edge, looked at one by one for the first seeds only.

## A loss found late

The four benchmark sets (902 fillet and chamfer cases) showed no change at any time, but the unit suite's histories did: in
26.8.9 a side edge leads round a cone, and its far end on the other side was taken for a corner under the blend. Now only a
corner next to the contact line counts, and where the walls beyond it are not as expected the end is made as before.
