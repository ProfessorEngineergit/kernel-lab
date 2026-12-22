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

Checks of each new pass: benchmark, BRepCheck, the thickness program (sample points of all inner
faces are t from the nearest kept face, or at the mouth), and random points of the solid (300 to
400 a case), which must be wall exactly where a kept face is nearer than t. The only deviating
points are two or three at 0170, on the opened side of a rib, where the wall ends by design.

The two ways against each other: forced on the 103 cases the ordinary way solves, the new one
solves 95. 92 volumes agree within 1e-6; the other three (0630, dev2 2517, 3102) differ by 1e-6 to
5e-6 because of drilled holes' tips: the ordinary way leaves the moved cone pointed, the new one
rounds it with radius t. So the two do not give the same tip; both keep the thickness.

## Learned

- A pass that only the benchmark had checked was wrong once (1008: valid solid, but the mesh of
  two faces crossed). The pipe's seam ran into another wall and cut an edge there; seams are now
  put where the pipe is clear. BRepMesh still makes 2 or 3 crossing triangles of that part at some
  deflections, none at others; the crossing vertices are points of the torus beside a chord of its
  boundary, the exact faces do not cross.
- Cuts at a slant (a curve that nearly touches a wall) are known to the square root of the
  tolerance only. Taking the place from a clean cut through the same point closes them.
- Three walls along one line (a wall exactly as thick as a step): only two of the three pairs are
  edges. A step from the curve into each wall tells which. The step must be short beside smooth
  joints (strips narrower than t/100 exist, abc 2820) and must not be at a crossing.
- The distance from a surface changes by no more than the way gone: samples skipped by that bound
  made it 3 to 11 times faster on the slow cases, with the same parts.

## Still refused

- Separate solids: 1800, 0602, 4018, 2299 and others. Not cross-checked that all of them really
  fall apart.
- Nothing left: 2059 (floor 2, t 4.35; OCCT's result has a negative volume), 0393, 1584, 3253.
- 3614: a round wall that meets the opening at 1.6 degrees; moved, it never reaches the opened
  plane, so the hollow has no edge there. No clear meaning.
- Free-form faces: 4146, 0231, 0703, 0900, 1373, 1672, 2562 (dev2), 0220, 0307, 1356 and others.
  Neither the walls nor the distance (closed forms only) are there for them.
- Concave edges that are neither lines nor circles (1569, 1876, dev2 0008, 2025): their pipe is no
  elementary surface; one end of the ball at their corner stays open.
- Rounds at the opening smaller than t (2862, 1622): tried to let the wall behind the round go on
  to the opening. The wall is then thinner than t at the round, which the clearance check rightly
  refuses. Taken out again.
- 0002, 0268, 1441, 1832, 2634, 3331, 4314, dev2 1178, 2100, 3820: a boundary stays open or comes
  too near; single degenerate places, not solved.
