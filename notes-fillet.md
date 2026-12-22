# Fillets and chamfers beyond a single edge between planes

Code: `kernel/src/gfillet_chain.rs` (runs, joints, ends, checks), `kernel/src/gfillet_sweep.rs` (segments
whose section changes). Tests: `kernel/tests/blend_runs.rs`. Switches: `BZK_NO_BLEND_CHAIN` (off, the
state before), `BZK_NO_BLEND_RIMS` (no ball on a hole's rim), `BZK_BLEND_CHAIN` (every blend this way,
to compare with the direct construction), `BZK_CHAIN_FAR` (no limit on the continuation),
`BZK_DEBUG_BLEND` (runs, exits and pieces on stderr).

## One general construction instead of cases

A picked edge is extended to a run of tangent edges. Each segment has a map space <-> (length along
the edge, point in the section), and everything is decided in the section: contacts, the removed
corner, whether a point lies beyond the blend surface. A run is built in place on the B-rep:

- Joint between two segments: one section arc or chord; the smooth side edge is cut at the contact.
- Open end: a walk through the faces round the end vertex from one contact line to the other. An
  edge between two end faces is cut where it crosses the blend surface; an edge in the removed
  corner goes; an edge that leaves the corner at once is extended backwards onto the blend. If a face
  does not reach the second contact line, it is a wall: it is extended and a new edge runs from the
  contact to the old vertex.
- Checks: strips clear of other edges, every edge used twice in opposite directions, changed
  boundaries closed and free of crossings.

What the models needed:

| model | what it is | capability |
| --- | --- | --- |
| 2223 | four edges at the end vertex | walk over two end faces, spoke edge extended |
| 2364, 4135, 220, 3008 | wall in line with one side | wall end |
| 1622 | side edge and arc shorter than the blend | walk drops edges, cuts three walls |
| 346, 4346, 4003 | line, arc, line | runs over arcs (torus, cone) |
| 4314 | the edge goes on as a straight B-spline | runs, straight splines as lines |
| ftc_07 | closed run with elliptical corners | changing section, below |
| 2820 | contact line crosses holes | ball on the hole's rim |

- Elliptical corner (plane, cylinder leaning): the ball's centre and both contact lines are exact
  ellipses with one common parameter, the angle about the cylinder's axis. The joint with the
  straight part is not at the vertex but where the contact reaches the smooth side edge. Only the
  surface is fitted (cubic along, rational quadratic across, to 0.1 of the tolerance).
- Chamfer there: OCCT takes the chord in the plane across the edge. Where the side leans, the second
  contact changes faces before or after the vertex, so there is an extra piece: straight edge with
  contact on the cylinder (leaning in, ftc_07: 285 faces, OCCT 277) or curved edge with contact on
  the flat side (leaning out). OCCT smooths over the crease between these pieces.
- Rim: centre from "radius from the side face, radius from the rim point". The contact line on
  the other face bends, so it and the surface are fitted; the rim edge stays exact and is split.
  A chamfer has no such rule (OCCT fails there too).

## How far a run goes

OCCT goes on over a turn of up to 0.1 rad if every other edge at the vertex is smooth to 0.1 rad.
Here a run goes on only over true tangency; between that and 0.1 rad it is refused.

The benchmark's volume range allows the picked edges plus 4 r^3 (1 + cot^2) per edge for the ends. In 15
or so cases OCCT's own continued result falls outside it and is counted as failed (346, 4003, 3815
chamfer; 65, 890, 1255, 3185, 3369, ftc_10 and others). So: a run is continued only if what the
unpicked edges lose stays below that same allowance, else the picked edges alone are tried, else
refused. **This is a decision for the owner, not geometry**: the threshold is the benchmark's slack,
chosen so that a result far from what was picked is not returned. For Bezier, which gets OCCT's
continuation today, `BZK_CHAIN_FAR` is the matching behaviour. With it the volumes equal OCCT's.

A consequence: on the models of the last list where the direct construction works (163, 1744, 1832,
2052, 2679, 3215, 3400 chamfer, 1313 chamfer) the result still ends at the picked edge, as before.
1313, 3400 and ftc_08 fillet now continue, and equal OCCT.

## Tried, and what went wrong

- Following an end's cut by position across the blend fails where the curve bends back (1622, a
  round wall edge): both ends lie at the same position. It is followed along the blend then.
- 64 samples along an edge missed that it enters and leaves the ball near its end (2223: edge of
  533, radius 0.9). Sampled finely over the first six contact lengths now.
- A wall split by a smooth edge flush with a side (fused blocks, coplanar faces not merged): the
  spoke touches the blend instead of crossing it, and the double root cost half the digits. Taken as
  the end of the contact line now.
- Ends across faces whose neighbours turn by a few degrees were built as single edges at first;
  random prisms (blend_fuzz) showed OCCT continues there (volume off by 1e-5 to 2e-4). Refused now.
- Singular edges (a cone's tip) have one use; the first edge count refused ftc_08 and 630 for it.

## Measured (development set, fillet and chamfer, native)

| | cases | before | now | OCCT native | wrong |
| --- | --- | --- | --- | --- | --- |
| fillet | 79 | 49 | 65 | 56 | 0 |
| chamfer | 74 | 45 | 56 | 46 | 0 |

- "Before" is dev-m0.jsonl; no case lost. OCCT was run again for these two categories: the rows in on-int.jsonl
  are from older radii and ranges for some of them.
- New: ftc_07, 220, 1622, 2223, 2364, 2464, 3008, 3292, 4135, 4314, 4346 (fillet and chamfer);
  ftc_06, 346, 2820, 4003, 4106 (fillet). Volumes equal OCCT's to 1e-8 or better where OCCT passes, ftc_07
  to 2.7e-7, which is the difference the two imports already have. 2464, 3292 and 4106: OCCT
  fails (3292: its shell is open; 2464: removed volume grows with r, not r^2).
- OCCT passes and bzk refuses: 2293 and 2710 (STEP import) and fillet/boss-root, a concave edge
  across the axis of a prism, refused by the prism code before this one is asked.
- 0346 chamfer is not in the list of open cases any more: OCCT fails it too with today's range.
- The models looked at, at 0.3 to 2.6 times the size, with BZK_BLEND_CHAIN and BZK_CHAIN_FAR: wherever both
  kernels build a valid solid the volumes agree to 1e-7, ftc_07 to 6.5e-7 (radius 2.4 in a corner of
  3.05), except 2464 fillet (above).
- That run found one invalid bzk result (3815 chamfer at 0.6 times the size): imported edges lie 1e-5
  off their faces, the cut starts on the edge and leaves its face, and BRepCheck sees the boundary
  crossing itself. An end is refused now if its cut is more than 50 tolerances off. This gives up 3815
  fillet and 4106 chamfer, which passed the benchmark at their own size (OCCT fails both). Repeated
  after that at 0.3, 0.6, 1.4 and 2.6 times the size (46 programs): 115 built, all valid, 69 refused.
- 1200 random skewed prisms against OCCT (blend_fuzz seeds 71, 501, 502, 503, two of them with
  BZK_BLEND_CHAIN): two differences, both from the direct construction as before (seed 71 case 23,
  known; seed 502 case 55): OCCT continues over a turn below 0.1 rad.

## Open

- Slight turns (ctc_03) and the direct construction's silence about them.
- Runs that share a sharp vertex (corners and mitres exist only in the direct construction): 65,
  3185, 3369 with BZK_CHAIN_FAR.
- Arcs between a plane and other surfaces than coaxial cylinders and cones (746), free-form end
  faces (1255), concave runs, runs that end in an elliptical corner.
- `uses_of` searches all faces for an edge; fine for one blend, worth an index for long runs.
