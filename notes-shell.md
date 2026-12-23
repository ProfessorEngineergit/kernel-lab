# Shell: the hollow from its walls (wt/shell3)

## Idea

Where the wall is thicker than a feature (the land between two holes, a short step, a narrow neck)
the hollow does not keep the solid's arrangement of edges, and moving every edge with its faces
cannot give it. The new way (`gshell_hollow.rs`, `gshell_meet.rs`) assumes nothing about it:

- The hollow is what keeps t from every kept face. Its boundary lies on *walls*: moved faces,
  pipes of radius t round concave edges, balls round their corners and round the tips of drilled
  holes, ribs (straight across the wall, along a smooth edge to the opening), opened faces.
- Candidate edges are the whole curves in which two walls meet (lines, circles, ellipses in closed
  form; else traced on a grid and fitted by `gbool::build_edge`) and the lines where one wall goes
  smoothly into the next.
- Each curve is cut where it crosses a further wall. A part is kept where both walls are there
  (the feet lie in their face or edge) and no kept face is nearer than t.
- The parts are joined by `gbool::faces_from_uses`, then `keeps_distance` and `gshell_check::sound`
  as before. A missing or superfluous part leaves a boundary open: refused.

It runs only after the ordinary way has refused. `BZK_NO_SHELL_HOLLOW` turns it off;
`BZK_SHELL_HOLLOW` uses it alone, `BZK_DEBUG_SHELL` says which corner stays open and why.

Why not extended faces + boolean (PLAN.md): the extended faces of round walls have no natural end,
their boolean has the many tangent contacts of pipes with faces, and the parts still have to be
sorted by the distance test. Here that test is applied to the curves, and the smooth joints are
known in advance instead of being found as intersections.

## Result

| set | before | now |
|---|---|---|
| first development set, 109 cases | 58 pass, 51 refused | 67 pass, 42 refused |
| dev2, 98 cases | 46 pass, 52 refused | 61 pass, 37 refused |

No wrong result, no lost pass. New: abc 0525 2052 2777 2820 3008 3570 3856 4106 4250;
dev2 0170 0275 0312 0543 1008 1225 1930 1978 2196 2684 2717 2749 2970 3406 3781.

Checks of each new pass, on the final build: benchmark, BRepCheck, the thickness program, and 300
random points of the solid, which must be wall exactly where a kept face is nearer than t.

- Thickness: samples of the inner faces are t from the nearest kept face within t/1000 + 1e-5. The
  program does not judge samples within 1.01 t of the opened face, it only counts them as "mouth".
  Six cases have such samples off by more than the tolerance: 2777 (56, up to 0.18 at t 0.53), 3570
  (7, 0.54 at 3.75), 4106 (7, 0.03 at 0.15), dev2 0170 (49, 1.42 at 1.53), 2196 (98, 0.53 at 0.575),
  2684 (7, 0.005 at 1.1). At 0170 and 2196 these are the ribs: the wall runs out to nothing at a
  smooth edge to the opening. There the claim "the wall is t thick" does not hold, by design.
- Points: none wrong but two of 300 at 0170, in the hollow beside a rib, within t of the opening.

The two ways against each other: forced on the 98 cases that passed before, the new one solves 92
and refuses 6 (2016, 3904, dev2 0130, 1631, 1844, 2369). 89 volumes agree within 1e-6; three (0630,
dev2 2517, 3102) differ by 1e-6 to 5e-6. The cause is taken to be the tips of drilled holes: the
ordinary way leaves the moved cone pointed, the new one rounds it with radius t.

Two older tests asserted that such parts are refused (a bore whose grown wall meets the outer one; a
thin floor, a thin rib, a narrow boss). They are solved now. Each was first compared with its closed
form (largest difference 5e-11 relative), then the assertion was replaced by that volume. Walls that
exactly touch, and parts with nothing left, are still asserted to be refused.

## Learned

- 1008 was a valid solid at first, but the benchmark found crossing triangles. The pipe's seam ran
  into another wall and cut an edge there; seams are now put where the pipe is clear, and the case
  passes. At some other deflections BRepMesh still makes 2 or 3 crossing triangles of it. BRepCheck
  and the thickness find nothing, so this looks like the mesher, but it is not proven.
- Cuts at a slant (a curve that nearly touches a wall) are known to the square root of the
  tolerance only. Taking the place from a clean cut through the same point closes them.
- Three walls along one line (a wall exactly as thick as a step): only two of the three pairs are
  edges. A step from the curve into each wall tells which. The step must be short beside smooth
  joints (strips narrower than t/100 exist, abc 2820) and must not be at a crossing.
- The distance from a surface changes by no more than the way gone: samples skipped by that bound
  brought dev2 0393 from over 40 s down to about 3 s (loaded machine).
- An exemption from the clearance check beside ribs, tried for 2862 and dev2 1178, solved neither
  and nothing else needed it. Taken out: the check is as strict as before but for the corners at a
  rib's outer side.

## Still refused

- Separate solids, refused as agreed: 1107, 1744, 2185, 2512, 3134, dev2 0602, 1118, 1800, 2299,
  3542, 4018, 4319. That they fall apart is the kernel's own finding, not checked otherwise.
- Nothing left: 3253, dev2 0393, 1584, 2059 (OCCT returns a negative volume for 2059).
- Free-form faces in the part: 0220, 0307, 0746, 1255, 1356, 1486, 1703, 3948, 4135, 4211, dev2 0231,
  0703, 0900, 1263, 1373, 1672, 2416, 2562, 2605, 3299, 3487, 3955, 4146. The new way has closed
  forms only, for the walls and for the distance.
- A wall runs away: dev2 3220, 3614 (a nearly tangent round wall never reaches the opened plane).
- Most of a ball (2464) and walls nearly touching along an edge (2364).
- Comes too near to a wall: dev2 1178.
- A boundary stays open: 0002, 0268, 1441, 1569, 1622, 1832, 1876, 2634, 2862, 3331, 3815, 4314, dev2
  0008, 2025, 2100, 3820. 1569, 3815, dev2 0008 and 2025 have concave edges that are neither lines nor
  circles, whose pipes are no elementary surfaces; the others were not all traced to a cause.
- Rounds at the opening smaller than t (2862, 1622): tried to let the wall behind the round go on to
  the opening. Neither was solved, and in a constructed part the wall at the round came out thinner
  than t, which the clearance check rightly refused. Taken out again.
- The file is not read at all: 0785, 2293, 2326, 2710, 3475, 4058, dev2 0790, 1042, 2146, 2834, 2928,
  3691, 3911.
- NIST models: ctc_01, ctc_03, ftc_06, ftc_07, ftc_08, ftc_10. Not looked at for the new way.
