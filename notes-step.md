# STEP import: models that were refused

14 of the 16 refused models of the two development sets are read now (209 of 211): abc 785, 2293, 2326,
2710, 3475, 4058; dev2 790, 1042, 1889, 2146, 2834, 2928, 3691, 3911. dev2 1373, 2293 and 2326 are read again
from our own export. Still refused: ctc_02, ctc_05.

Every import of both sets before and after (status, faces, edges, tight volume, md5 of the B-rep): of the 195
models read before, 189 give the same bytes. 1216, 1569, 3948, 602, 2416: same counts, volume equal to 3e-15 or better, a seam
end moved by less than 1e-7. 1373: 99 faces, 281 edges instead of 285 (slivers of 3e-8 gone), volume
1582.295656 instead of 1582.295742 (OCCT 1582.295088, its value moves by 1.3e-6 with the reference point).

## What was wrong, and what is done

- **Threads** (785, 790, 2834, 3475). Crests and roots wind up to 20 times round a cylinder or cone. The strip
  is cut along rulings into pieces under one turn (`stepin/turns.rs`), the surface is unchanged. Long
  helices need more than the 2048 pieces one projection may have: projected in parts. On a flank of many
  turns the projection started on the wrong turn: retried from a finer grid. A loop that passes the
  seam several times is met on the face's side. Off: BZK_NO_TURN_SPLIT, BZK_NO_SPAN_SEARCH.
- **1042**: a closed spline cap whose last pole row is one point, bounded by a single loop. That row is
  a pole. Off: BZK_NO_CLOSED_POLE.
- **2293**: a face across the end of a closed spline surface. The exact re-seaming existed as an opt-in, now
  the default. Off: BZK_NO_RESEAM. (BZK_MULTI_TURN is gone.)
- **Edges off their faces** (2146, 2710, 4058, 2326, 3475, 1889, 2928, 3691, 3911). The faces are right, the edges are
  not: spline edges run 5e-4 to 9e-3 beside their surfaces. In 2146, 2710 and 4058 the vertices lie on all
  their faces to 1e-14, only the curves are approximate. Trimming both faces at such a curve leaves the gap
  that the closure check reports. Only when the file cannot be read as it is, `stepin/heal.rs` recomputes
  vertices as the point nearest to all faces and edges as the common curve of the two faces, each within
  the error found in the file. Surfaces that end just short go on (`stepin/extend.rs`, the exact
  continuation of the last polynomial piece). Off: BZK_NO_HEAL.
  Refused as before: lines and arcs that contradict their faces (they are written exactly, so neither side is to be
  preferred), faces that miss a common vertex by more than 2e-4, curves further than 1e-5 from the faces,
  and whatever fails the unchanged closure, chaining and crossing checks.
- **1373, own export**: a vertex on a closed curve away from its parameter start was read as lying at the
  start (3e-4 off), and an edge over the end as running backwards. The seam of a closed spline surface
  with knots beyond its domain was taken from the pole row, 0.028 off the surface; the tolerance hid it.
  Off: BZK_NO_ROUND_EDGE.
- **2326, own export**: a rim was split where its fitted parameter curve had the seam's angle; its point had
  another by 1.2e-8 and BRepCheck called the wire open. Off: BZK_NO_EXACT_SEAM.

## Whose volume is right

A closed body has one volume whatever the reference point of the integral. Spread of the volume over the
eight corners and the centre of the box, relative; largest edge deviation of OCCT's import beyond its tolerance:

| model | bzk volume | spread | OCCT's import | spread | deviation |
|---|---|---|---|---|---|
| 785 | 421.21417 | 5e-6 | 421.10234 | 9e-3 | 5.5e-6 |
| 790 | 441.88697 | 2e-6 | 441.86412 | 9e-2 | 5.5e-6 |
| 2834 | 528.51790 | 1e-5 | 528.41011 | 2e-2 | 1.9e-3 |
| 3475 | 116.93879 | 8e-8 | 117.25037 | 3e-2 | 2.5e-3 |
| 2293 | 19855.10106 | 6e-7 | 19855.09584 | 5e-6 | 9.9e-7 |
| 2326 | 2701.98082 | 4e-9 | 2698.92767 | 5e-4 | 5.0e-3 |
| 2710 | 8852.54718 | 1e-10 | 8852.56538 | 7e-6 | 6.8e-4 |
| 4058 | 1092.81251 | 4e-10 | 1092.93223 | 1e-4 | 3.8e-3 |
| 2146 | 23152.44375 | 1e-10 | 23152.35058 | 1e-5 | 4.0e-3 |
| 2928 | 1694629.0106 | 3e-9 | 1694617.1758 | 2e-5 | 1.3e-5 |
| 3691 | 118476.81558 | 1e-8 | 118476.76289 | 9e-7 | 7.4e-4 |
| 3911 | 6770.936 | 2e-5 | 6786.987 | 1e-1 | 2.3e-4 |
| 1042 | 65489.62851 | 9e-7 | 65489.62889 | 9e-7 | 1.5e-6 |

(the deviation column is the largest one the edgedev tool listed; the threads' spread on our side is the quadrature's.)
Second proof for the threads, with OCCT's mesher on both imports at a deflection of 0.01: 785 419.9554 / 419.9510,
790 441.5644 / 441.5661, 2834 528.4012 / 528.4013, 3475 116.2109 / 116.2117 (bzk / OCCT). The bodies are the same,
OCCT's integral of its own import is what is off. For 2326, 4058, 2928 and 3691 the same comparison puts OCCT's import between its own
integral and our volume, so there the evidence is the spread and the edges, not the mesh.

So step-roundtrip, tessellate and the splits of these models are counted wrong against references that are
themselves undefined at 1e-6. OCCT misses them itself: it fails both splits of 785, 790, 2834, 3475, 2293, 2326, 2710,
4058, 2146, 2928 and 3911 (not of 1042 and 3691). No reference was changed. 1889 has no cases (OCCT reads no solid): 27 faces, valid, 18125 by OCCT's mesher at
0.003; its adaptive integration gives 18349, off on extrusion surfaces, so that volume is not confirmed.
3911: the faces of one corner pass each other by 1.8e-4, its volume is certain only to 1e-5.

## Cases

Final build, both sets complete: import 106 of 111 and 99 of 99; step 100 of 105 and 94 of 99. Nothing that
passed is lost. All categories of the 13 models with cases and of 1373: 96 cases pass that did not. The five models
with a moved seam end were run in all categories against the build before: no status changed.

Failures that are not a matter of the reference:
- 3475/cut-12-holes: the checker's mesh has a gap; B-rep valid. OCCT passes, but its seventh hole leaves
  0.30 of material: 0.630 lies inside that cylinder by rays through either import, bzk removes 0.6297, OCCT 0.33.
- 790/intersect-turned-copy: BRepCheck invalid, a sliver triangle on a cone with edges of tolerance 1.5e-4
  (the boolean; OCCT times out).
- 2710/cut-12-holes and 1373/fuse-turned-copy: self-intersections in the checker's mesh, 69 and 11, OCCT 61 and 12.
- 2146 and 3911 fillet, chamfer: bounds derived from OCCT's volume.

## Imports that were wrong, not refused

Tight volumes of all 209 against OCCT's import: apart from the models above only 900, 1216 and 1486 differ by more
than 5e-7. 900: both spread alike by 1e-2, the integration is off for both. 1216 and 1486: our parameter curves lie on
the edges within their tolerance, OCCT's are 1e-3 and 1e-2 off. 1216, 1920 and 4286 import: mesh failures that OCCT shares.
2562/step-roundtrip was the checker's default integration, fixed there before.

## Tried and dropped

- A linear rate along the end of a surface's domain for 2928's edge, then a monotone cubic: both worked, neither
  is needed once the edge is recomputed.
- Recomputing with a curve that follows the file's kinks: not smooth; the guide now has the mean tangent at each knot.
- Spreading a vertex's remainder over the whole edge (3911): the volume then depends on it. It is now blended in
  over 50 times the remainder.
- ctc_05: with vertices up to 5e-4 off allowed it imports valid at 12694911.8, spread 1e-7, but a corner whose faces
  miss each other by 4.9e-4 is not one corner: refused. ctc_02: a vertex would move 5 times its error, faces 3e-4
  apart; edges up to 0.038 off.

Tests: tests/step_turns.rs, step_heal.rs, step_rings.rs, extend.rs (unit).
