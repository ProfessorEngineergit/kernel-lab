## Exact split: general curves (2026-12-22, base f46ca67)

Development split category, 214 cases, against the run before the change: 193 to 200 pass, 0 wrong,
21 to 14 refused, no pass lost. New: 2 split-oblique, 746 both, 3815 both, 3948 split-mid-z, ftc_10
split-mid-z.

- Tracing (kernel/src/gsplit_zero.rs, off: BZK_NO_SPLIT_TRACE). The signed height of the plane on a
  face is bounded over boxes of the parameters: the control net on a B-spline, intervals with the
  mean value form on the round and ruled surfaces. Boxes are halved until h has one sign or is
  strictly monotone in u or v; there the zero set is a graph, its ends are roots on the box sides,
  and the pieces join in order. So no branch and no small loop is missed: a loop of radius 0.03
  inside a B-spline face is found without a mesh. The curve is a C1 cubic checked against surface
  and plane at three points per piece.
- Tangencies. In the interior of a face: refused, except where the whole face is certified to stay on
  one side (by the same bounds, to the tolerance) with its material on that side: then the solid only
  rests on the plane. With the void there the cap would touch the face in a point: refused. At a
  boundary vertex the signs of the boundary on
  both sides settle it (different signs: exactly one branch leaves into the face; same: none). A face
  tangent to the plane along an edge on it is taken as turned to the side its slope grows to.
- A cone whose apex is on the plane but not on the face has one side (3815 split-mid-z).
- A plane through a sphere's axis: its two meridians, exactly.

What was learned:
- Gaps at arc ends. On loose input a cut starts at a vertex up to a tolerance from the traced curve.
  Such a gap in the parameters is small as a distance, but the face integral counts it over the full
  width of the face: ftc_10 split-oblique, ftc_10 split-mid-z and 2464 split-oblique came out 1e-6 to
  5e-6 off in volume. Arc ends are now led to the vertex and to the boundary's own parameter point.
- A corner inside a curve is lost when the parameter curve is written as a C1 spline: corners are
  vertices now.
- The closure check (gcheck) measures against the box of the edges. A cut whose edges all lie in the
  plane (a loop inside a face, half a ball) has a box without thickness, and any edge of tolerance
  above 1.5e-7 fails there. Traced curves are fitted to 2e-8 and carry 1e-7. The check itself is
  unchanged; a box of the faces would be the better measure.
- Halving a piece in the chain's own parameter is very uneven near a turning point (deviation fell 4x
  per step instead of 16x); halving by distance in the parameters fixed it.
- The benchmark did not show regressions that random planes did: 24 planes per model (random, axis
  parallel, through vertices or a hair beside them) over the development models, old code against
  new, found three planes the old code solved and the traced one refused. Two (1622, ftc_06) are a
  sphere octant with its pole and a meridian on the plane, fixed by the meridian case; one (2) is a
  B-spline dome 3e-8 beyond the plane, which the old code passed on the word of a mesh, fixed by the
  certified rest above. All three are covered in kernel/tests/split_freeform.rs by like shapes.
- The same planes gave a few solids that are valid by BRepCheck with exact volumes but that tess.rs
  refuses ("boundary crosses itself in parameter space": 746, 1216, 1356, 1486, 2464; 7 of 3024
  planes in the last run). The old code refuses the planes of 746, 1216 and 2464 looked at outright
  and gives the same solid for 1486. Not looked into further.
- Last run, three sets of 1008 planes: no plane the old code solves is refused now.

Still refused, 14: twelve on STEP import (785, 2293, 2326, 2710, 3475, 4058, both planes each); 4106
split-oblique (shell closure) and 4211 split-oblique (volume depends on the reference point): both
as before this change; the cause was not traced to the end. Native OCCT solves neither (wrong
volume in both). Also refused by design: a branch point (a
saddle's centre) inside a face, and a cap that would touch a face in a point.
