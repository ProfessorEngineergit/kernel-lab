# STEP import, meshes, IGES import

## STEP files the kernel was not tuned on (dev3, 100 models)

Causes of the refused or invalid imports and what was done, with the switch that turns it off:

- **Offset surfaces** (1244). `offset.rs`: exact for the elementary surfaces, planes moved, everything else a C1 fit of
  the moved surface, checked between the fit's own points.
- **Faces open on a closed surface** (3174, 1430, 1556, 1069; `BZK_NO_CUT_OPEN`). `open.rs`: a loop round the surface
  without a partner and without a pole, a loop over the end of a closed spline surface, and faces that are "the rest"
  of a sphere or torus. The surface is started elsewhere or the face cut along a parameter line into regions.
  1556's volume was wrong by 74 of 24212 for this reason (two cylinder faces turned inside out).
- **An edge over the end of a closed curve that is not in periodic form** (dev2/1373): the curve is started again at
  the edge's vertex, instead of running past its knots.
- **The file's own seam is kept** (3040 after a round trip). A band's seam was set anew in the widest free gap between
  vertices. There it cut rims in two, 1e-3 off the face, and the parts no longer closed. Now the seam the file has is
  used if every loop round the surface has a vertex on it. `BZK_NO_HELD_SEAM`.
- **Wires that miss closing in the parameter plane** (2667, 3276, nist_ctc_05; `BZK_NO_JOIN`). Third attempt, after
  the file as given and after healing, and only when the parameter plane was the first complaint: ends of neighbouring
  parameter curves are joined halfway if the gap is no larger than what the edges miss their faces and vertices by.
  - First version made ctc_05 invalid: a small shift at an end of an uneven surface is a large one (0.036) in the
    middle. So the distance is measured again after the shift and must stay near what it was; ctc_05 is valid now.
  - 2667 was then invalid by an edge 1.37e-7 off with a tolerance of 1.08e-7: the deviation has to be measured
    between the knots of the edge in this reading too, as after healing.
- **Healing where faces do not quite meet** (3276; `BZK_NO_HEAL_TENTH`). Its edges are 6e-3 off, its faces miss each
  other by 2e-4. The common curve may now stay off the faces by a tenth of the file's own error. The closure limit is
  unchanged and decides in the end (6e-6 of the box; the file as given fails it, the healed one passes).
- **A parameter curve thrown away for a corner** (3276; `BZK_NO_COARSE_PC`). An edge beside its face that runs past the
  surface's end has a corner in its projection. The fixed limit of 1e-5 on the fit is now also judged against the
  edge's own distance (a hundredth of it).
- **Meshes: "boundary crosses itself in parameter space"** (578, 2765; `BZK_NO_DENSE_TESS`). The denser sampling the
  display mesh has is used where the plain one fails.

Still refused: 2076 and ctc_02 (closure beyond the limit), 3985 (wrong knot multiplicity; OCCT gets no solid either).

## References that are not errors of the kernel

The volume of nine dev3 round trips differs from the case's reference by 1e-6 to 8e-3 of it. The largest distance between an edge
and its parameter curve in OCCT's import of the file, and in ours (tools/pcdist):

| model | OCCT | ours | | model | OCCT | ours |
|---|---|---|---|---|---|---|
| 260 | 2.7e-4 | 3.4e-8 | | 3276 | 1.0e-2 | 2.3e-4 |
| 778 | 2.6e-3 | 1.2e-7 | | 3462 | 4.0e-3 | 7.6e-7 |
| 1244 | 1.0e-3 | 1.1e-7 | | 3886 | 9.3e-4 | 1.8e-6 |
| 2765 | 4.1e-3 | 9.9e-8 | | 3935 | 3.6e-2 | 2.4e-6 |
| 3174 | 5.0e-3 | 1.0e-7 | | 3424 | 1.0e-4 | 8.7e-6 |

The reference follows OCCT's parameter curves, ours lie on the edges after healing. For 3174 the reference is also off by the default
integration (432992.807; OCCT's tight integration of its own import gives 432996.418, ours 432996.422); for 1244 OCCT
gives 5089.87 to 5090.05 depending on how it reads the same file, ours is 5089.956. They stay counted as wrong.
1602: BRepMesh cannot mesh a flat ring 2.8e-3 wide at radius 2.5, whose two circles start on opposite sides (the
file has them so); the import is right and its display mesh closed.

## Other ways to write the same STEP geometry

`tests/step_variants.rs`: hand-written files with entities that the 300 corpus files do not use, each against a volume in
closed form and after a round trip. New: parabolas and hyperbolas as edges and as profiles of swept walls, polylines,
quasi-uniform, uniform and Bezier curves and surfaces (written without knots), polygonal faces (`POLY_LOOP`, faceted
solids), rectangular trimmed surfaces, tori that reach over their axis, a whole sphere and torus bounded by a point,
a bore through a ball at any angle to its axis, closed splines with a corner, several `DATA` sections and `DATA;` inside a
string. A knot vector whose end already has some of its multiplicity went out of bounds in the clamping (2076
panicked; found by the regression, unit test added). Not read: composite curves as edges, half-space and CSG solids.

## Display meshes counted wrong (22 on abc/nist and dev2)

For each: the largest distance between an edge and its parameter curve (400 points an edge, tools/pcdist), in OCCT's import and
in ours.

| models | OCCT | ours |
|---|---|---|
| 2293, 2464, 2710 | 2.4e-2, 7.1e-4, 6.8e-4 | 2.0e-4, 3.4e-4, 6.3e-8 |
| ftc_07, 785, 1486 | 3.1e-2, 3.8e-3, 1.1e-2 | 5.9e-3, 2.9e-4, 7.3e-6 |
| 2326, 3475, 4058 | 5.0e-3, 4.0e-3, 8.1e-3 | 9.8e-8, 7.6e-7, 7.0e-8 |
| dev2 790, 1373, 2146 | 3.2e-3, 9.5e-4, 3.9e-3 | 1.6e-4, 2.2e-4, 9.3e-8 |
| dev2 2416, 2834, 2928 | 6.7e-4, 1.8e-3, 4.1e-1 | 5.3e-4, 3.4e-4, 3.7e-6 |
| dev2 3102, 3299, 3691 | 2.7e-3, 5.9e-4, 7.4e-4 | 2.5e-11, 5.9e-4, 4.2e-6 |
| dev2 3911, 3955, 4146 | 1.2e-2, 2.6e-2, 8.5e-4 | 1.8e-4, 9.5e-8, 4.1e-5 |
| dev2 900 | 1e-11 | 1e-11 |

The reference is the volume OCCT integrates along its own parameter curves, so where those stray from the edges it is the
less exact of the two. No mesh error of the kernel among them. 900 is an error of the measure: both imports are exact, but
the tight integration gives 32363 and 32367 for a solid of 32549 (default integration 32549.2 for both, a mesh of the
result converges to it: 32543.5 at 0.01, 32548.4 at 0.002), while it states an error of 1e-15.
