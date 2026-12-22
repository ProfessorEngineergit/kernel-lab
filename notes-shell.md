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
