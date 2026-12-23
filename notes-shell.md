# Notes: shells by their walls

Sets: abc/nist and dev2 (203 shells), dev3 (91). "By its walls" is the second way of a shell
(gshell_hollow.rs), tried where the moved faces lose the solid's edges.

## One wall per surface, ends of curves by corner, points of contact (kept)
- Faces that lie on one surface (a floor parted by a groove, a hole's wall in two halves) make one
  wall. Before, their walls met "along" each other and no curve was found, or two walls each had
  half a boundary. Switch: BZK_NO_SHELL_ONE_WALL.
- Where two walls touch in a point their intersection is two lines crossing there. The grid that the
  curve is traced on joins them up in any way, so the lines are taken apart near the point and each
  is led to it (gshell_meet::at_nodes). Switch: BZK_NO_SHELL_TOUCH.
- The seam of a closed rib lies at the start of the opened face's own edge, not at angle 0: at
  angle 0 it met another wall's corner on dev2/00000170.
- New: abc/00001832, abc/00001876.
- Learned: a curve's trace has to be limited to the part of the turn the other wall's box covers; a
  small ball against a big cylinder otherwise falls between the grid's lines.

## Free-form walls (kept)
- A wall is a surface plus what it stands for ("core"): the wall's distance to a point is the
  core's distance to that point less t. For a moved free-form face the core is the face's own
  surface, for a pipe round an edge that is neither line nor circle it is the edge. So the fitted
  offset is used only as a surface to draw on, never to decide what is near.
- Curves are traced on the elementary wall's grid by the change of sign of that distance; where a
  foot leaps from one part of the face to another the line is cut.
- Free-form faces may lose their edges to other walls, except where they go all the way round.
- Smooth edges between a free-form face and its neighbour, and edges off their faces, set the
  accuracy asked of corners; above 2e-3 t the shell is refused.
- The inner edges' tolerance is measured with the final parameter curves (gshell_free::measure),
  at up to 1000 places; 64 missed a peak of 1e-7 on abc/00001703 and BRepCheck refused the solid.
- New: abc/00001703, dev2/00001263, dev2/00004146, dev3/00001392, dev3/00002444, dev3/00003516.
- Opt-out: BZK_NO_SHELL_FREE_WALL.

## A wire's check used the wrong parameter curve (kept)
- On a face that ends at its cylinder's seam, with another face of the same cylinder beyond it, the
  backward use of the seam has the edge's second curve (as everywhere else in the kernel). The
  shell's own check took the first and called a sound face open. Found by a constructed part, a
  half round hole with a slanting end.

## What the checks say
- Beyond the benchmark's own checks, for each new case: every sampled point of the inner faces is t
  from the nearest kept face or on a rib, and random points in the solid are wall exactly where a kept
  face is nearer than t (3000 each). On dev2/00004146 seven of 3000 points are hollow though a kept
  face is nearer: they lie past a smooth edge to the opened face, where by our rule the wall ends
  straight across the edge.
