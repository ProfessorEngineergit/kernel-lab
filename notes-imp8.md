# STEP import: 159 public files that did not open as valid solids

Set: 8383 public files, of which 159 (without those that hold no solid) were refused or came in with
a B-rep that OCCT's BRepCheck finds invalid. Truth: volume by three independent ways (boundary
integral over the edges, B-rep integral, the kernel's own closed mesh); OCCT's volume only as one
more voice, since it loses whole solids in some of these files (36: one of two, 2563: one of three)
and turns faces over in others (5162, 6612, 4426).

## Kept

- Faces that reach round further than once (threads, coils): cut open along the way round until every
  piece stays within a turn; loops that turn back beyond any seam by `cut_wide`. `BZK_NO_WIDE_CUT`,
  `BZK_NO_CUT_STRIPS`. All 28 of the group are valid now.
- A rim through both poles of a sphere is split at both. `BZK_NO_BOTH_POLES`.
- Deviations measured between the knots of a parameter curve, arcs aslant to a flat face as splines.
  `BZK_NO_DENSE_DEV`.
- Edges next to nothing (up to 1e-7, straight or spline) join their vertices. `BZK_NO_EMPTY_LINES`.
- Neighbours in a loop that leave their vertex the same way and cross beside it: they are one edge up to
  the crossing (`cusps.rs`). Wider tolerances alone do not help: BRepCheck accepts a crossing by
  the sagitta of the piece, not by the gap. `BZK_NO_CUSP_ZIP`.
- Poles: holes beside the loop through a pole (`BZK_NO_POLE_HOLES`), poles of closed spline surfaces
  (`BZK_NO_DOME_POLE`), of horn tori across the turn in v.
- Seams: distances to an axis far from the origin compared absolutely; a cut within 1e-7 of an edge's
  end uses the vertex there.
- An edge that sways about the end of its spline surface by the file's error: its projection has corners
  no smooth curve follows. It runs on the end itself (`along_end`), and its tolerance says what that
  costs. Only in the healed and joined readings and the one with gaps. `BZK_NO_ALONG_END`,
  `BZK_NO_LOOSE_PC`. `iso` gave the first end of an open surface whichever was asked for: corrected.
- Offsets of turned or extruded sections: slopes from within each piece (the bend of a cubic with a
  double knot jumps, and so does the slope of its offset); the normal of a section in a plane with the axis taken
  in that plane, so that it holds on the axis. `BZK_NO_SIDED_OFFSET`.
- Bezier edges whose two knots were written as one value (their exporter clipped them): with degree + 1
  poles the shape needs no knots. Only under an edge whose vertices lie apart; the bare record stays
  refused. `BZK_NO_BEZIER_KNOTS`.

## Tried and dropped

- Offsetting only the part of a spline surface that the face needs, and halving the cells that miss
  between the grid lines: brings in one file (3483), but in 22 s, with a B-rep of 176 MB, whose
  volume (4461) neither its own mesh (4448) nor OCCT (4440) shares. Not kept.
- Wider tolerances at cusps, joining in `drop_seams`: no file.

## Learned

- The start of a one-sided difference must be the point the slope belongs to: a start 1e-3 h away gave
  a hundredfold number of pieces (30 MB instead of 2.6 MB for file 1945).
- An edge 1.4e-3 off its face was followed to 1e-7: 1.2 million pieces (file 997, 67 s, 565 MB). Now to a hundredth
  of what it is off, and at most 20000 pieces before a looser fit takes over: 12 s, 63 MB.
  `BZK_NO_PART_TOL`.

## Result

| at the start | files | valid | imports, checker says invalid | refused |
|---|---|---|---|---|
| imports, invalid B-rep | 64 | 33 | 31 | 0 |
| winds more than once | 28 | 28 | 0 | 0 |
| wire not closed | 17 | 10 | 0 | 7 |
| no parameter curve | 17 | 8 | 2 | 7 |
| no free position / no crossing / one loop around | 11 | 7 | 0 | 4 |
| winding boundary detached | 5 | 5 | 0 | 0 |
| offset of this surface | 5 | 0 | 0 | 5 |
| offset curve does not converge | 4 | 4 | 0 | 0 |
| spline without length | 3 | 2 | 0 | 1 |
| single causes, one timeout | 5 | 1 | 1 | 3 |
| all | 159 | 98 | 34 | 27 |

90 of the 98 give a closed mesh within 0.5 % (deflection) of the B-rep's volume, 6257 a closed mesh but no
B-rep integral. Seven are valid but not meshed: "boundary crosses itself in parameter space" (1945, 3615, 4228,
5360, 5578, 7196, 9609).

## Left

- Refused with reason: gaps in the file of 1e-3 to 1e-1 of its size (419, 420, 421, 6406, 7578, 9785, 7732, 7733,
  8573, 3636, 6407). 794: an edge 0.066 off its face.
- 5067, 9641: a closed edge on a spline surface whose ends miss each other by 0.04.
- 1968, 4723, 5356, 9391, 3483: offsets of spline surfaces with creases, corners or bends too sharp for the offset.
- 6536, 6537: Newton in `geom.rs` (`invert_numeric`) runs off to u = -3.5e11 beside the axis of a turned spline.
- 6096, 2127: a loop that goes 4 and 14 turns along a thread with nothing that comes back.
- 1032, 3066: OCCT finds these invalid as well. 1200: an edge leaves its spline surface.
- 3923: a void the file names lies outside its solid.
- `gcheck::closure_error` measures the box over edges only: flat, hence "open by inf", for half an ellipsoid
  as a spline surface with one plane rim.
- Of the 34 invalid ones OCCT's own reading is invalid too in 21 (arcs that meet in cusps); it is valid in 12: 13, 21,
  681 (four faces of 4e-7 mm2), 1192, 1218, 2113, 3188, 3693, 5445, 7020, 8186, 9944. 9628 has no OCCT reading.
