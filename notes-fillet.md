# Blends and face edits: log

## Runs are followed whole or refused

Idea: `blend_outer` tried the chain with its tangent continuation first and, where that failed, a chain over
the picked edges alone. The second one ended runs in the middle of a smooth edge, in silence. Now the
second one is only used where the first says that nothing continues ("no run continues").
Off: `BZK_NO_BLEND_WHOLE_RUNS`.

A run goes on over an edge that turns by less than 0.08 degrees (the turn is mitred), and ends before an edge
that turns by more. Between 1e-5 and 0.1 rad it was refused before. OCCT carries on up to 0.1 rad: dev2/3614
turns by 1.6 to 1.9 degrees, five times in a row. Mitring all of them works too (fillet 18705.98, OCCT
18706.42), but there is no reason to call a corner of 1.9 degrees smooth and one of 6 not; the bench draws
the line at 0.08 degrees as well.

## Blends along any smooth edge (`gfillet_chain/free.rs`)

Idea: the ball that touches both faces, by Newton steps, at any point of the edge: distance to both faces -r, centre
in the plane across the edge. Its contacts and the arc's middle point, fitted by cubics on spans halved where
they need it, give the blend as a spline surface. Faces of any kind, edges of any kind. Chamfers: the points
of either face at the given distance from the edge in the plane across it. Off: `BZK_NO_BLEND_FREE`.

- Uniform spans did not converge where an edge joins two curvatures; halving only the spans that miss does.
- The general inversion of a surface leaves out the curvature. At a distance near the radius of curvature it
  creeps (a ball of 2 outside an ellipse with radius 2.7: 1e-4 off after 30 steps), and no ball was found. Newton
  steps with second derivatives from differences finish it (`foot`).
- A short edge between two cylinders (abc/1832) needs its blend to go on by the edge's full length to
  reach the end's wall: the limit was one length, now two. The model is still refused, at a later step.

## Ends

- A wall tangent to the blended side (`wall_corner`, off: `BZK_NO_BLEND_TANGENT_WALL`): the contact line only
  touches the wall's surface, so the crossing is taken from their common edge. dev2/2196, dev3/3516.
- End faces that are splines: distance by foot point (`Level`) in place of an implicit form. abc/746.
- Two parts of one cone or cylinder that touch in the end vertex only (countersink over a hexagon socket): they
  join along the ruling through the vertex. Off: `BZK_NO_BLEND_ONE_SURFACE`. abc/3331, 3475.
- Walls that could close an end from either side: the one that meets the other face in an edge it has
  already, else the nearer one. Off: `BZK_NO_BLEND_NEAR_WALL`.
- A wall that meets the other face in that face's own edge (pyramid pockets, dev3/2391): the piece of the edge
  changes sides. Before, the edge was laid twice and the result invalid. Off: `BZK_NO_BLEND_WALL_LINE`.
- A curved wall that meets the other face in a curve no edge has (dev2/1225): the curve is solved in planes
  across its chord. Off: `BZK_NO_BLEND_WALL_CURVE`.
- An edge between end faces that leaves the corner outwards and comes back far away no longer counts as
  crossed there.
- Files with edges up to 2e-5 off their faces: accepted at an end up to 1.5 times the file's own deviation and
  1e-3 of the blend. Off: `BZK_NO_BLEND_FILE_SLACK`. abc/3331, abc/3815, dev2/3820.
- The direct construction wrote contact lines with the general tolerance even where the file's edge lies further
  off its faces (dev3/1298, 1.7e-7): now with the measured one.

abc/3475 fillet-in and chamfer-in are now solved, valid, and add 0.0054 as they should (0.0055 expected), but count as
wrong: the file's import has volume 116.94 here and 116.00 in OCCT, which the expected range starts from.
The same holds for dev2/2146, 2834, 3911 and dev3/260, whose imports differ too; these were counted wrong before.

## Face edits (gedit.rs)

- **Spline faces that move (abc/00004211, both directions).** The new edge between a moved plane and a
  spline face was fitted from too few points. Now it is traced: in planes across the old edge a Newton
  solve for the point on both surfaces, each from its neighbour's, then the adaptive cubic fit
  (`free::traced`, off: BZK_NO_EDIT_TRACE). What it took, in this order:
  - The start: the old edge is off the moved surface by the whole offset, and Newton does not bridge that
    beside a wavy surface. The surface comes back in 16 steps.
  - The feet must be followed from point to point. A search from scratch found another foot.
  - An edge of a spline face crosses the moved face several times, and Newton leapt to a far crossing
    (z right, y off by 2600): the nearest sign change first, then Newton (off: BZK_NO_EDIT_NEAREST).
  - Continuing the last cubic piece past the face's end turns back after a while (offset-out lost the
    surface there). Second attempt with the face continued straight along its tangents. Volume
    2680886.36 against OCCT's 2680886.32.
- **Corners of more than three faces.** Three cases were refused as "a corner comes apart":
  - Both neighbours are parts of one plane, cylinder or cone (abc 268, 3331, dev2 3911): the new edge is a
    line of that surface.
  - The two neighbours never meet in the moved face, and the face between them goes on past the corner
    looking the other way (dev2 3220: a rib's underside that ends in the moved face's edge). Our volume there is
    area x d less the rib's wedge, exactly; OCCT's is 3.1 larger. Off: BZK_NO_EDIT_CORNERS.
  - Still refused: neighbours that would first have to leave a third face (abc 2464, 4135, dev2 2025, 2834).
- **Removing a bore that led to a hollow** (dev3 3391) left one shell of two closed pieces, which BRepCheck
  calls not connected. Pieces become shells of their own; `hollows` then checks that one encloses the
  others, two separate lumps are refused.

## Import volumes

abc 3475, dev3 2765 and 3462, 778, 260, dev2 2146, 2834, 3911, abc 785: our import has another volume than OCCT's
(3475: 116.939 against 116.000; 2765: 316.688 against 316.952). Every blend and edit on these is then outside
the expected range although it adds or takes away what it should. With more of them solved, more are
counted as wrong: offset-out of 3475, 2765 and 3462, the inner blends of 3475 and 3462. The import is where to look.
dev3 1069 and 1556 import as invalid solids.

## A radius that changes along the edge

- Between flat faces the blend is a part of a cone (`vary.rs`, as before). Now also in concave edges, and along
  arcs of circles and lines beside curved faces by the rolling ball of `free.rs`: with radius r(x) the
  centre c moves by c', found from the same three equations as c. The ball touches the blend in the circle
  square to c' through the contacts, its centre at c - c' r r'/|c'|^2.
- The first version was wrong where an arc is made of two pieces (a cylinder's seam ends in it): the section
  there was drawn about the ball's centre with the nominal radius. The test's 0.2 % did not see it for one
  pair of radii; BRepCheck did. The tests now also hold every edge against its faces, and the volume
  to 2e-4 plus the mesh's own error.
- Half a disc's rim, radii 3 to 0.5: 22.874509 taken away, 22.874447 by direct integration of what no ball
  reaches, the same for 0.5 to 3, valid.
- Refused: all round a closed edge, edges that share a vertex, and runs over pieces of different curvature.
  There the centres' pace jumps and with it the tilt of the circles: a linear radius leaves a gap.
- Program operation: `filletLinear shape n (point on the edge, point next to one end, radius there, radius at the
  other end)...`
