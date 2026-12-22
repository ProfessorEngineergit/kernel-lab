# Fillets and chamfers, second round (dev2)

Code: `kernel/src/gfillet_chain.rs`, `kernel/src/gfillet_chain/*.rs`. Tests: `kernel/tests/blend_ends.rs`,
`blend_runs.rs`. Base: 174b081.

## Results outside the volume range on dev2

Native OCCT run on dev2 fillet and chamfer. All 18 bzk results counted as wrong for their volume are also
counted as wrong for OCCT, with the same volume: the range covers the picked edges, both kernels go on
over the tangent ones. The check is unchanged.

Relative difference of the volumes (tight integration), and of the two imports without a blend:

| case | blend | import |
| --- | --- | --- |
| 72, 2264, 2517 fillet and chamfer; 4067 fillet and chamfer (4e-13); 636 chamfer (4e-14) | below 1e-12 | |
| 3220 chamfer, 1178 fillet, 2369 chamfer | 2e-10, 3e-10, 8e-10 | 2e-13, 8e-11, 7e-10 |
| 1263 chamfer | 2.2e-9 | 2.7e-9 |
| 3299 fillet, chamfer | 1.4e-7 | 1.4e-7 |
| 2416 chamfer | 2.8e-7 | 3.0e-7 |

The last two are above 1e-8, but it is the imports that differ, by the same volume.

2196 (both) and 3614 chamfer pass here and fail for OCCT: the run goes on over an edge this code
refuses, and the direct construction then stops at the picked edge without a word (as 163, 1744, 1832,
2679 on the first set). That is a difference in extent, kept because the task forbids losing a pass;
see "Open".

## Ends: jumps, curved walls, parallel faces

An end walks round the old vertex from one contact line to the other. New alternatives where the next
edge of a face does not reach the blend:

- **Jump.** Two end faces that share only the vertex meet, inside the removed corner, in a line from
  the vertex to the blend: a new edge. Flush faces have no such line; they are parted along any line,
  here halfway across the blend.
- **Wall.** The contact line may run into a wall of any analytic kind. The wall's existing edge with the
  face beside the blend goes on (line, circle, ellipse); two flat faces make a new line.
- **Parallel face.** A face along the blend is left along a ruling, not across a section.

Switches: `BZK_NO_BLEND_JUMP`, `BZK_NO_BLEND_CURVED_WALL`.

Now pass: 602, 1225, 2717 (fillet and chamfer). 2299 (both) is built and equals OCCT to 1e-11 but lies
outside the range, as OCCT's own result does. 2717 equals OCCT to 7.6e-10 (fillet), 6e-15 (chamfer).
OCCT's results for 602 and 1225 are invalid, so only validity and nearness (1e-8 to 6e-4) support them
there; the constructed parts in `blend_ends.rs` have closed forms.

## Holes and bosses in the strip

- Ball: it rolls on the foot of a boss as it does on a hole's rim (one contact on the foot's edge). First
  attempt: pass under the boss like a chamfer. Valid, but 5.9e-5 off OCCT on 1978; dropped.
- Chamfer: no contact to lose. Over a hole the chamfer's plane cuts the hole's wall; under a boss's foot
  a flat overhang remains (`gfillet_chain/over.rs`, switch `BZK_NO_BLEND_OVER`). OCCT fails on these.
- A hole or foot merged into the face's outer boundary (after a blend from the other side) parts the
  face.

Now pass: 1978 fillet (equal to OCCT to 1e-10 at 0.2 to 3 times the size), 1978, 3444 chamfer, and
2820 chamfer on the first set.

Full runs of both development sets after this step (quick build): 1 new pass on the first set, 9 on
the second, none lost, no wrong result other than 2299 above.

## Blended edges that share a vertex

`gfillet_chain/meet.rs`, switch `BZK_NO_BLEND_MEET`.

- **Two, the third edge sharp.** The two runs are joined into one, the vertex is a joint. The contact
  lines meet in the common face; from there a crease runs down: a line (chamfers), an ellipse in the
  plane that mirrors the axes (straight fillets), else the cut of one blend by the other. If the two reach
  the third edge at different depths, the first one's side face cuts the other blend below the crease.
  This also closes a run onto its own start.
- **Three.** Between planes: a ball at rest, or a flat triangle, on the ends of the three runs.

Against OCCT at 0.3 to 2 times the size: 4386 4e-15 (chamfer), 1e-10 (fillet); 3185 6e-14, 1e-12; 65
1e-13, 5e-12; 3369 1.8e-10 at every size (the import's difference); 2335 -2.0e-8 at every size (the
import's, too: it does not change with the size). 3338: the three picks that form the closed run with
its mitres equal OCCT to 1.9e-13. The fourth pick alone differs by 4e-4: there OCCT is wrong. At a tenth of the size its
fillet takes away 7.1 where section times length gives 0.45 (bzk 0.4454), and what it takes away does not
go down with the square of the size.

Of all these only 4386 fillet lies inside the benchmark's volume range. The others are counted as
wrong, as OCCT's own results are.

**Open, for the owner: how far such runs go.** Runs that meet used to be refused by the run code; the
direct construction then blended the picked edges alone and ended there without a word, although a
single picked edge is followed. If the runs are followed first, 163, 1744 (fillet and chamfer) and 2679 chamfer
change from pass to wrong, with OCCT's volume to 1e-9 (e.g. 163 fillet 2546.23416384 for both), since the range covers the picked
edges only. The task allows no lost pass, so the direct construction still goes first. A plate with two
rounded corners shows the effect: front and right edge picked, the blend stops at the round; front edge
alone, it goes round. `BZK_BLEND_MEET_FIRST=1` follows the runs first (OCCT's extent); it should be the
default.

## Blends as large as the rounded corner or larger

`gfillet_chain/tight.rs`, switch `BZK_NO_BLEND_SPINDLE`. A ball of more than half the corner's radius was
refused ("does not fit"), though the torus is only awkward to write down, not wrong.

- More than half, less than all of it: the same torus, whose tube now reaches over its axis. Written as
  an exact rational spline, as no STEP reader takes such a torus.
- As large: a piece of a sphere (chamfer: a cone with its tip). OCCT fails on 65 there; with
  a box rounded and blended by the same 1.0 it gives the closed form.
- Larger: the section reaches the corner's axis below the flat face: a tip, and above it a crease
  between the two neighbours.

First attempt for "larger": no blend round the corner at all, the corner's own face cut by the two
neighbours. Valid, but the volume jumped where the ball's size passes the corner's radius (1979.21 to
1979.46 on a box of 20 x 20 x 5), and the blend no longer touched the side smoothly. Dropped.

OCCT fills such corners with a free-form patch: 65 at 1.7 to 3.5 times the size, 7e-6 to 1.4e-4 apart in volume;
2335 at 2 to 2.3 times, 4e-4 to 8e-4. No closed form says OCCT's patch is meant; bzk's equals the outline
drawn in by the section's width at every depth (tests, 1e-6 for chamfers, 3e-4 by mesh for fillets), and goes over
continuously into the smaller sizes, where both agree.

Full runs of both sets after this step (quick build), against the start: first set 1 new pass, second
set 10; none lost; new "wrong" 6 and 7, all discussed above.

## Chamfers with two legs, or a leg and an angle

What existed: `gfillet::blend` takes one size for both faces; the adapter cuts a convex polyhedron with
a plane for unequal legs on one straight edge (results.md, 2026-12-14). `reference/kernel.ts` asks for
`chamfer(solid, edges, distance, other?)` on any edges.

New: `gfillet::chamfer(g, edges, first, other)`, each edge with one of its faces, on which `first` lies;
`other` is `Other::Leg` or `Other::Angle` (between chamfer and first face, from each segment's own
angle between the faces). The run code already kept the section general: the contact at one common distance
became one distance per side. Runs, mitres and ends follow; the first leg stays on the same side of the run. Refused:
legs that would change sides within a run, elliptical edges.

Against closed forms, 1e-6 relative: round a plate with rounded corners at five pairs of legs (0.3/0.6
to 2/6; the outline drawn in at every depth), leaning sides with an angle, a mitre with legs 2 and 3.

## Whole circles

A rim that is one closed circle went through `grim.rs` only, which takes a straight extrusion and refuses
if any other face of the solid is a cone, a sphere or slanted. Now (switch `BZK_NO_BLEND_ROUND`) such a
circle is divided into three arcs, a run that closes, and the result put together to one face with a
seam. `grim.rs` still goes first. Several rims at once work too. Hole, boss and both hole ends on a
block that also carries a ball: Pappus and an integral over the depth to 1e-6 at 0.3 to 2.6.

One slip on the way, found by `blend_runs`: each segment on a curved face was checked as a strip of its
own, and strips that touch count as overlapping. Only strips that go all the way round are checked so.

Full runs of both sets: as before this step in every case.

## Fillets that end on an elliptical edge

`gfillet_chain/oblique.rs`, switch `BZK_NO_BLEND_OBLIQUE_END`. The rolling ball between a plane and an oblique
cylinder is known in closed form at any angle, also beyond the edge's end. For each point across the arc
the angle is found at which it meets the face the edge ends at (a plane or a cylinder); the surface is fitted
over the whole range, the two contact lines stop at their own angles. Only vertices with three edges, only
fillets.

- 4292 fillet passes. Against OCCT -1.9e-9 at its size, up to -1.3e-7 at 2.6 times (OCCT's result is invalid
  there, and at 0.3 its volume does not go with the square of the size).
- 1584 fillet: outside the range, which covers only the picked edge. OCCT's result is invalid and 1.9e-6
  away, so it was checked apart: the four picks alone add up to the whole; the run with the new end takes 7.5613, section
  times length integrated along its edge gives 7.5587, OCCT 7.476; from 0.5 to 3 times the size it goes with
  the square to 4 digits. A straight pick of the same part: bzk 16.046, section times length 16.036, OCCT 15.67.
- Test: quarter of a cylinder, or a block with a quarter hole, under a leaning plane, ending at two
  upright walls: the volume no ball reaches, integrated over the plan view, 0.6 to 2.2. The difference
  goes down with the mesh.

Also: "another part of the solid is near a rounded corner" took one box round a whole elliptical
segment; now a box for every sixteenth.

Full runs of both sets: 4292 fillet to pass, 1584 fillet from refused to outside the range; else as before.

## A radius that changes along an edge

`gfillet::blend_linear(g, [(edge, [radius at its start, at its end])])`, `gfillet_chain/vary.rs`; nothing calls it
yet, `reference/kernel.ts` has no such operation. Straight convex edges between two planes, one
other face at either vertex, no shared vertices; anything else is refused.

The balls touch both planes, so their centres run along a line through the point of the edge's line where the
radius would be zero: the envelope is a cone, exact, tangent to the planes along two lines. A flat wall cuts
it in a conic whose tangents at the contacts meet in the old vertex: a rational quadratic with that
vertex as middle pole, also exact. Curved walls go through `cut_on` ruling by ruling.

The definition matters: a ball rolls, so the section square to the edge is not quite a circle of the
given radius (it takes less, of second order in the slope: 0.15 % at a slope of 1 in 15); the
contacts lie where such a circle's would. OCCT builds the circles (as far as its public interface shows);
that is a different surface, so its volumes were not used as a reference here.

Checked: the volume no ball reaches, integrated by section, 28 combinations of angle, slanted
or round walls and radii (among them 4 to 0.5 over 30): 5e-6 or better. Equal radii give `blend`'s volume.

## Every straight edge of both development sets

A throwaway program put a chamfer with legs s and 1.7 s, a radius from s to 1.7 s and plain blends on the first
few straight edges between planes of every model (up to 70 faces, 138 models), s from 0.02 to 0.4 times the edge's length,
and compared the volume taken with section times length, or, where a run goes on, with equal legs or half the
size. No volume was wrong. Two results could not be meshed, neither seen by the benchmark:

- 3374, chamfer 17 on one side: the end's wall is three quarters of a cylinder; the cut took the missing
  quarter. An older fault, also with equal legs. Now refused: a changed face on a cylinder or cone whose
  boundary goes round the axis. Test: a bar with a relief at an inner corner.
- 4106: imported edges 6e-5 off their faces. The cut, pinned to the point on the edge, doubled back behind it.
  Now refused if it goes back further than the ends' vertices cover. First tries at that limit refused 3570
  and 4106, which pass at the benchmark's size (the overshoot there is 0.3 to 2 times the cut's own deviation, in the
  broken ones 8 to 80); at five times nothing is lost. Loops of 2e-6 remain at one size on 4106, within
  tolerance, which the mesher rejects.

Changing radii after that: 1615 built, all closed with the right volume; 3029 refused, mostly because the
larger radius is wider than the side of the wall.

## Still refused

Where OCCT passes: 703 fillet (the edge goes on as the ellipse between two crossing cylinders of one radius, the
blend tapers to a point); fillet/boss-root (a concave edge, handled by the prism code in the runner);
2293, 2710 and 2146 chamfer (STEP import).

Where OCCT fails too or lies outside the range: 746, 4146 (general curved edges), ctc_03 and 1255 (an edge goes on
with a slight turn), 1486 (a side edge with one face), 900, 2605 (the strip meets an edge close to its end),
3374 (a wall of radius 1.5 under a blend of 1.8), 3406 (a hole's edge exactly on the contact line), 3815, 3820,
4106 chamfer (imported edges off their faces), 4292 and 1584 chamfer (no chamfer ends on an ellipse yet),
1042, 2928, 3691, 3911, 4058 (STEP import).

## Final runs

Release build, fillet and chamfer complete on both development sets, against the runs at the start: first set
113 passes kept, 2820 chamfer new; second set 69 kept, 11 new (602, 1225, 1978, 2717 fillet and
chamfer, 4292 and 4386 fillet, 3444 chamfer). No pass lost. From refused to outside the volume range: 6 on
the first set, 8 on the second, all discussed above. `cargo test --release`: all pass. Not run: the holdout, WebAssembly, any
timing.
