# Shell, second development set (dev2)

Development set of 98 cases (dev2). At the start: 36 pass, 3 wrong, 59 refused; native OCCT 7.6 passes
42 of the 98, seven of which we refused (1449, 1584, 1844, 3338, 3444, 3578, 4292).

## The wrong results (kept)
- 2299 and 3542 (invalid, "not connected"): opened on the side a blind hole starts from, the hole's
  tube stands inside the hollow and touches nothing. The walls are two solids; the kernel returned
  them as one shell. The bench asks for one solid and OCCT fails both, so this is refused now ("the
  walls fall into separate solids"). Handing back two solids would be the other honest answer; that
  is a decision for the interface, not for the shell.
- 2749 (panic): the imported file carries vertices no face uses; the new vertex loop asked for the
  first face of each. Such vertices are dropped first. The part itself is refused (wires meet).
- Same kind of fault elsewhere: the point solver took "not a number" for a solution (a maximum that
  skips NaN); it now asks every residual to be small.
- gshell_check.rs looks at every result before it is returned: each edge between two faces running
  it in opposite directions, wires joined at their vertices, one piece, one fan of faces round each
  vertex, and a volume between zero and the solid's own where gmass has it in closed form.

## Pipes that end in any way (gshell_corner.rs, kept)
- Before: a fixed list of vertex patterns, straight pipes, flat end walls. Now, where no pattern
  fits: near the vertex the inner side is the set of points at t or more from everything there. The
  pipe's line at each angle round it, followed from the vertex, gets clear of each moved wall and each
  other pipe at some point; the farthest of these ends the pipe. The end is a chain of cuts by
  different walls or pipes, solved where two of them meet, and the other edges take those points
  as their new ends. Behind every edge the ball round the vertex takes over.
- A wall or pipe only counts where the point's foot lies on it: on its side of its edges at the
  vertex (either side for a corner of more than half a turn). First try, only concave edges as
  bounds: walls cut pipes on the far side of the vertex (602). Second, all edges as bounds for
  every corner: reflex corners lost half their wall (543, 3220).
- Cuts shorter than a step of the samples were missed first (4319); every end point is now checked
  against everything else and a missed cut put in.
- Pipes round arcs end at convex edges too, and a spline that is a straight line counts as one.
- Tangential case (3338): a step growing out of a ramp; the cut starts along the ramp's moved wall
  without crossing it. The volume agrees with quadrature to 1e-6 (OCCT's own is off by 3e-7 there).
- dev2: 1449, 1844, 3338, 3444, 4292 pass, volumes as OCCT's (1e-8, 3338 see above). First set: ftc_09, 1973,
  2016, 2223, 3292, 4346 pass, all of which OCCT fails.
- Opt-out: BZK_NO_SHELL_CORNER. Tests: kernel/tests/shell_corner.rs.

## An opened face that goes over smoothly into a kept one (gshell_ribbon.rs, kept)
- The flat top of a rounded box. The opened face stays, the kept one moves, so along their edge the
  wall ends in a ribbon straight across it. Built for edges that are lines or circles; the next
  wall of the opening ends the ribbon, or the next ribbon follows. Refused: ribbons that are flat
  rings or cones (no part to test them on), two opened faces there, slanted or curved end walls.
- New: dev2 3052, 3578; first set 590, 2679, 3047. Closed forms in kernel/tests/shell_ribbon.rs.
- OCCT's "pass" on 3578 is a wrong solid: 7698.98 against 5834.646 in closed form (rounded box less
  rounded box less the opening's slab). Its result is two closed shells which both still have the
  opened face, with no ribbons; the difference is what the missing ribbons add to the volume
  integral. The bench gives this case only a range, so it cannot tell. 1584, the other
  case only OCCT passes, is no shell either: the solid as it was plus one face on a whole plane, and
  no inner wall at all. So no case is left on dev2 that OCCT solves and we refuse.
- The clearance check leaves out a zone of 1.5 t round the ends of a ribbon, where the walls meet
  by design. What it no longer sees there is covered by the check below, which is not in the kernel.
- 170, 2196 now stop at "wires meet", 1178, 1584, 2025, 3820 at concave edges beside the opening.
- Opt-out: BZK_NO_SHELL_RIBBON.

## Wall thickness, checked from outside
- A scratch program on OCCT's distance code: 7 x 7 points on every face of a result lie on the
  original solid, or exactly t from the nearest kept face; within 1.01 t of the opening others are
  allowed and counted. It fails when given a wrong t. Tolerance 1e-3 t + 1e-5.
- All passes of dev2 and all imported ones of the first set hold, nearly all to 1e-13 (worst
  1e-6), but one: 630 has points at up to 3.51 instead of 3.175 where the hollow follows a drill
  tip, since a moved cone keeps its sharp apex. OCCT's result is the same there and in volume (1e-9).
- Limits: faces narrower than the grid get no sample; the synthetic cases were not run through it.

## Free-form faces (gshell_free.rs, kept)
- The wall behind a spline S is S + d n, fitted as a quintic tensor spline over the same parameters
  (interpolated, pieces split until points between the sites lie within 2e-10 of the part's size),
  refused where 1 - d k comes near zero in the face. The representation allowed it: all of the shell
  works through a signed distance and an outward normal, and both exist for any surface.
- Measured before building: on the 14 dev2 models with such faces the smooth edges are smooth to
  2e-5 rad at worst and lie 1e-15 to 6e-6 off their faces, so moved faces part by up to 5e-5. The
  moved edge runs midway and carries the gap as its tolerance (no more than the old edge's plus
  5e-5 t). Vertices on such edges are found along the edge, not by meeting all surfaces to 1e-9.
- Failed first: derivatives from three points 1e-3 of a piece apart blew the 5e-10 noise near a
  pole up 150 times, and pieces were halved without end. Now five points over a fifth of it.
- Straight lines turned about an axis become the cylinders, cones and planes they are.
- New: dev2 3102 (thickness holds to 1e-14 at 12538 points; OCCT fails it). An early version gave
  3102 back with open wires: a seam's two curves change places when its face is turned over.
  gshell_check.rs now also asks every wire to close in the parameters and every new edge to lie on its
  faces within its tolerance; no earlier pass is refused by that.
- Opt-out: BZK_NO_SHELL_FREE. Tests: kernel/tests/shell_free.rs.
- Then 130 and 2369 (dev2; OCCT fails both, thickness holds to 4e-10). Three faults at poles, where a
  spline's side is drawn together in a point: the limit of the normal was taken over too long a
  step (3e-8 off, and a jump the fit could never follow); an edge that leaves a pole had its start
  looked up at the singular point (wires "met"); edges ended at any parameter along the pole's
  line, now where the line does (first BRepCheck: wire not closed).
- 130 also showed an old fault: a section fitted up to ten tolerances off was written down with the
  bare tolerance (1e-7, really 1.4e-7). All inner edges, pipe cuts too, are now measured against
  their parameter curves and carry what they need. The check of the result asks for it. The price,
  with all checks: 6 and 11 % more instructions on two typical parts (callgrind).
- Refused for good reason: 231, 1672 (rounds of radius 1.27 and 1.0 behind walls of 2.5 and 1.17
  fold), 703, 1373 (a face shrinks to nothing).

## "Wires of an offset face meet" (looked at, not solved)
- 170, 275, 312, 1978, 2059, 2196, 2749, 2970, 3406: the wall is thicker than the land between two wires, so
  the hollow has another topology than the part (a ring wall that joins its neighbour, a hole that
  breaks through a side). No fault of the check. It takes trimming the moved faces against each
  other, that is a boolean of the inner side with itself. OCCT solves none of them.

## Vertices that come apart (gshell_split.rs, kept)
- Four or more moved walls in general have no common point. With convex edges only, the hollow's
  corners there are the points of three walls that lie behind all others; they must cut the walls'
  polygon into n - 2 triangles, and each pair of corners with two walls in common gets a new edge.
- Closed forms in kernel/tests/shell_split.rs (pyramids of four and five sides). No case of the
  development sets passes through it: 543 and 4018 get past the vertex and then stop because a
  feature is thinner than the wall eats (an arc 0.9 long, a gap of 1.0 between walls of 0.56).
- Not built: with concave or smooth edges at the vertex (2416, 3220).
- Opt-out: BZK_NO_SHELL_SPLIT.
- Tried on the way, kept, but without a new pass: where a vertex with a seam or smooth edge does not
  solve to 1e-9 it is looked for along that edge within the edges' tolerances; a vertex that only
  divides an edge between two faces may lie anywhere on the moved edge.
- "An edge of the offset turns" (1800, 1930, 2717, 4018, 4146; first set 307, 525, 2777, 3008): looked at
  one by one, each is an edge shorter than what the wall takes off it. Refusing is right; it takes
  the same trimming as "wires meet".
