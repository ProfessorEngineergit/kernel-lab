# Results

One entry per experiment: date, idea, reliability, speedup over OCCT, kept or not, what was learned.
Speedups are geometric means of (OCCT time / bzk time) over cases both get right; times are
medians of up to 5 repetitions of the operation alone.

## 2026-12-06 — Baselines (constructed cases, 69)
- occt-wasm 5.25.1 (OCCT 8 dev, wasm, single thread): 64 pass, 3 fail, 2 unsupported (no
  per-face offset in that build). Fails: `fillet/eats-top-face` (refuses), `shell/rounded-box-t4-r3`
  (refuses: shell thicker than fillet), `split/cylinder-through-axis` (9 faces: lateral face split at
  its seam).
- occt-native 7.6.3 (Ubuntu package): 66 pass, same 3 fails.
- Harness notes: OCCT reuses a triangulation stored in BREP text, so the checker meshes a copy;
  ray-cast reference volumes need ~768² rays per axis on thin parts (error 1e-2 at 256², 1e-3 at 768²).
  NIST CTC-02 as read by OCCT has a face overlapping another (fails the input check): only its
  import case is kept.

## 2026-12-06 — Prototype 1: planar booleans by per-face 2D overlay (kept, for now)
- Idea: for each face of A, the part inside B is the face ∩ (B's cross-section in that face's
  plane). Cross-sections at the plane shifted ±1e-12·size sort out coplanar contact (same/opposite
  side) without special cases. 2D overlays with i_overlay (MIT/Apache-2.0) on one fixed 10 nm grid;
  B-rep rebuilt by welding (5e-8 mm), T-junction splitting, and pairing half-edges around each edge
  (so solids touching along an edge come out as two solids).
- Planar only (line profiles, boxes, transforms, booleans, split). 15/15 supported constructed
  cases pass, including coplanar faces, flush pockets, 1e-5 slivers, edge contact, plane through
  edges.
- Speed, native bzk vs native OCCT 7.6: booleans 14.6x (8 cases), split 5.2x (3).
  vs OCCT wasm: 18.5x and 8.3x — but bzk was native there; wasm vs wasm still to measure.
- Learned: welding tolerance must sit above the 2D snapping grid; the overlay library's adaptive
  scale made snapping depend on the size of the clip polygons (a huge split tool gave 1e-7 slivers);
  one fixed grid for the whole model fixed it. Weak spot: still tolerances (weld, grid), and no
  curves at all.

## 2026-12-06 — Prototype 1 in WebAssembly (wasm32-wasip1 + simd128, Node/V8)
- Same 15/15 pass in wasm. Against occt-wasm: booleans 2.9x, split 1.1x (wasm vs wasm). bzk in
  wasm is ~6-10x slower than bzk native, a much bigger gap than OCCT's (~1.3x): the overlay
  library's allocation and hashing, and i64/i128 arithmetic, are slow in wasm.
- Tried: (a) skip faces whose box is clear of the other solid (keep/drop decided without overlay),
  (b) a 32-bit overlay grid scaled per boolean (2^29/(3·extent)), (c) weld tolerance 4e-9·size.
  Result 8/15: (b) snaps to ~1e-7 mm on a 20 mm part, coarser than the weld tolerance; vertices of
  adjacent faces no longer meet (non-manifold/open edges) and a 1e-5 sliver loses 1e-6 of volume.
  (b) and (c) dropped. (a) kept: 15/15, booleans 3.8x over occt-wasm, 15.4x native over native.
- Learned: 32-bit integer coordinates are not enough for a 10 nm grid on real part sizes. The
  remaining wasm cost has to go by cutting work (fewer overlays, less allocation), not precision.

## 2026-12-06 — Honest timing, then the B-rep assembly hot spot (kept)
- Timing fix: the timed work now includes building the final B-rep (it had been left out, which
  flattered bzk; OCCT's time always included its topology).
- Profile (callgrind, box union): 94% of the time in `assemble`, 6% in the boolean. The T-junction
  search walked every grid cell (size/64) in an edge's box: a diagonal edge visited up to 66³
  cells, each through SipHash. Replaced by vertices sorted along the axis in which the edge is
  shortest (binary search for candidates) and a multiply-rotate hasher for integer keys.
- Box union 0.52 → 0.047 ms, rotated-box octagon 0.90 → 0.046 ms (warm, 2000 reps).
- 15/15 still pass in both builds. Booleans 25.5x over occt-wasm (wasm vs wasm), split 13.4x;
  native vs native 77x and 30.6x. Planar cases only (8 boolean, 3 split): curved cases are all
  still unsupported, so these factors say nothing yet about the corpus.
- Learned: measure before optimising; the expensive part was bookkeeping, not geometry.

## 2026-12-06 — What is published about Parasolid's speed (research, no measurement)
- No controlled public timing comparison of Parasolid with OCCT or ACIS was found. Siemens'
  release posts (v30.1–v39.0, blogs.sw.siemens.com/plm-components) describe speedups only
  qualitatively (caching, multithreading, incremental faceting). Evidence on OCCT vs Parasolid is
  anecdotal: an OCCT forum user called a 1-2 s flange boolean with fillets "not as fast as
  Parasolid" (dev.opencascade.org); Hacker News reports (2016, OCCT 6.9/7.0) call OCCT booleans
  slow and error-prone; OCCT's own profiling put 89% of boolean time in intersection
  (opencascade.blogspot.com, 2008).
- Consequence for this project: the only measurable target is a factor over OCCT. As a working
  assumption, Parasolid is faster than OCCT by an unknown factor, plausibly small integers on
  typical parts; so we aim for ≥10x over OCCT at equal or better reliability in every category,
  which leaves margin for that unknown. This is a target, not a claim.
- Added 2026-12-10 (from the project owner, secondary summary, no primary measurements): the
  Parasolid licence is said to forbid publishing head-to-head timings; industry lore puts
  Parasolid at "2x to 10x+" faster than OCCT on complex B-rep work (booleans 3-10x, blends and
  shelling much more) and more robust on near-tangent, coincident and sliver cases; default
  linear tolerance 1e-8 vs OCCT's 1e-7; analytic/procedural intersection curves instead of dense
  B-spline approximations; fine-grained multithreading. Unverified, so it only sharpens the
  target: >=10x over OCCT stays the working goal, with reliability on tangent/coincident cases
  as the place to beat OCCT. Ideas taken from it: exact analytic intersection curves where both
  surfaces are elementary (plane/plane, plane/cylinder, coaxial cases), threads per face pair.

## 2026-12-06 — Prototype 2: prisms with exact arcs (kept)
- Idea: most sketch-and-extrude parts are prisms: a stack of slabs [z0, z1] × 2D region bounded by
  lines and circular arcs, in a frame. Booleans of prisms with parallel axes (planar solids are
  converted when all their faces are across or along the axis) are 2D booleans per slab; caps come
  from differences of neighbouring slabs, walls are extruded segments (planes, cylinders).
- 2D booleans with exact arcs: every circle becomes the same regular 256-gon at fixed angles of
  the frame (coincident circles give identical chords, arc ends are projected onto the polygon);
  i_overlay gives the topology; each output edge is traced back to its line or circle through a
  grid over the input polygon edges; runs on one carrier become one segment; vertices between
  carriers are input endpoints or exact line/circle intersections. Non-zero fill on oriented
  regions makes "cut 12 tools" one boolean per slab.
- New B-rep (cbrep): planes and cylinders, line and circle edges, weld + T-junctions along lines
  and arcs + pairing (arcs keyed by canonical direction and midpoint) + OCCT BREP text with
  parameter lines on cylinders and two-curve seams.
- Constructed cases: 29 pass, 0 fail, 40 unsupported (was 15). New passes include holes, slots,
  rounded rectangles, coaxial coincident cylinders, stepped shaft, 12 holes (separate and
  overlapping), a cylinder tangent to a face, and split/cylinder-through-axis (both OCCT builds fail
  that one).
- Speed, geometric mean over cases both pass: wasm vs occt-wasm 11.8x (28 cases; boolean 15.1x,
  cut12 12.0x, extrude 9.6x, split 16.2x, transform 4.6x); native vs occt-native 22.6x (boolean
  46.8x). Ring of 12 overlapping holes: 2 ms vs OCCT 120 ms native.
- Two profiling fixes on the way: cutMany as one boolean (12-hole plate 27.5 → 8.5 ms), and edge-index
  cells sized from the mean edge length instead of the model (8.5 → 1.5 ms for the 12-hole plate).
- Limits: only prisms along one axis (cross cylinders, revolve, fillets, ... unsupported); the
  256-gon decides topology, so contacts closer than its sag (7.5e-5·r) can be misjudged.

## 2026-12-06 — Hybrid driver: bzk first, OCCT for what bzk does not support
- `hybrid-native` / `hybrid-wasm`: a case bzk reports unsupported goes to OCCT; every other bzk
  outcome stands. Fallback time is OCCT's alone.
- Constructed: hybrid-native 67/69 (occt-native 66/69), geometric-mean speedup 4.3x over all 65
  cases both pass; hybrid-wasm 65/69 (occt-wasm 64/69), 3.2x over 63. The factor rises with every
  class bzk covers itself (OCCT-handled cases count as 1x).

## 2026-12-06 — Solids of revolution (kept)
- Idea: a full-turn solid is a region in the (r, h) half-plane; booleans of solids sharing an
  axis line are 2D booleans of their regions (same exact-arc machinery as prisms). Each profile
  segment turns into one face whose parameter domain is a rectangle, so the builder hands the
  B-rep its parameter lines (u along circles, v along the seam) and its poles (degenerate edges):
  planes (discs, rings), cylinders, cones, spheres, tori, written as OCCT elementary surfaces.
- Also: spheres take any axis through their centre (two spheres use the line through both);
  a box acts as a stack of discs within the other solid's radius for intersect/cut when its side
  faces stay outside that radius (sphere ∩ slab); coaxial circle lofts are cones; a sweep along a
  straight line across the profile is an extrusion; disc/ring prisms convert to revolutions and
  plane/cylinder-only revolutions to prisms. Profiles of separate circles skip the overlay.
- Constructed: 38 pass, 0 fail, 31 unsupported (was 29). New: revolve ring/on-axis/torus/cone tip,
  loft cone-frustum/three-circles, sweep/line, sphere-slab, sphere-minus-sphere.
- Speed (geometric mean over cases both pass): wasm vs occt-wasm 14.8x (37 cases); native vs
  occt-native 35.7x (37). Hybrid (bzk + OCCT fallback): native 67/69 vs 66/69 at 8.3x over all
  65 cases both pass; wasm 65/69 vs 64/69 at 5.1x over 63.

## 2026-12-06 — Fillet, chamfer, shell, offset, remove as 2D edits (kept)
- Idea: on a prism, an edge along the axis is a corner of the 2D region; on a solid of
  revolution, a circular edge is a corner of the (r, h) profile. Fillet/chamfer = round/bevel that
  corner (the setbacks must fit the segments, else the request is refused: fillet/too-big).
  A box takes the picked edge's direction as its prism axis. Shell with an open cap = full slab of
  thickness t plus (region − region eroded by t); erosion offsets lines, shrinks arcs (they vanish
  at r ≤ t, giving sharp inner corners), rounds concave corners. Offset of a cap moves the slab
  end; offset of a wall shifts a line (neighbours re-trimmed) or changes a circle's radius. Remove
  of a hole drops its loop; remove of a round restores the corner.
- Constructed: 52 pass, 0 fail, 17 unsupported (was 38). bzk passes fillet/eats-top-face,
  shell/rounded-box-t4-r3 and split/cylinder-through-axis, which OCCT fails, and both offset cases,
  which occt-wasm does not support.
- Hybrid (bzk + OCCT fallback): 69/69 native and wasm (OCCT alone 66/69 and 64/69).
  Speed over cases both pass: lab-wasm 14.4x over occt-wasm (46 cases), lab-native 40.2x (48);
  hybrid-wasm 6.8x (63), hybrid-native 14.1x (65). Timings taken while the corpus generator ran in
  the background (noisier, likely pessimistic for both sides).
- Still unsupported: 3D blends (fillet/chamfer of edges in several directions, boss root, hole
  edge), partial and helical revolve, smooth/ruled polygon lofts, sweep along a curve, cross
  cylinders, sphere touching a box, draft, taper, spline profiles.

## 2026-12-06 — General B-rep: STEP import, STEP export, tessellation (kept)
- Idea: a general B-rep (gbrep.rs) with OCCT's parametrisations (plane, cylinder, cone, sphere,
  torus, B-spline, extrusion, revolution surfaces; line, circle, ellipse, B-spline curves), read
  straight from STEP Part 21 (step.rs, stepin.rs), written as OCCT BREP text, STEP AP214
  (stepout.rs) and a watertight display mesh (tess.rs, constrained Delaunay in UV with spade 2.15,
  MIT/Apache-2.0). Parameter curves: exact lines where the curve is affine in UV, else C1 cubic
  Hermite pieces refined against the projection of the 3D curve.
- Import check (bench/src/try-import.ts: native BRepCheck, then the shared checker, volume
  against OCCT's import of the same file to 1e-6): 97 of 111 corpus models valid, 2 volume
  differences, 12 refused as unsupported (6 parameter-space wire gaps, 4 closed non-periodic
  B-spline faces crossed at their seam, 1 offset surface; none wrong silently).
- The two volume differences are OCCT's: on NIST ctc_02 OCCT's own parameter curves lie up to
  0.094 mm off its B-spline faces (its edge tolerance grows to 9.4e-2) where ours stay within
  1.7e-5 mm, so OCCT's face areas differ by 1e-4 and its volume by 6e-6. (4058: 3e-6, not yet
  traced.) NIST ctc_02, 04, 05 also carry open construction surfaces beside the solid, which
  OCCT's import keeps (the corpus gate refuses those imports); the reference is now the solid's
  volume.
- Lessons: (1) many STEP B-spline edges lie up to 5e-3 mm off their faces; fitting the parameter
  curve to the 3D curve itself never converges, fitting to its projection does (error measured
  against the projection, derivatives by central differences of projections). (2) Poles and
  apexes need degenerate edges in the right place and edges split at the pole; seams of closed
  faces go through the widest free gap between the face's own vertices, toward the face.
  (3) Plane edges need a tolerance covering their distance to the plane.
- Speed, native, NIST ctc_01: import 7.4 ms vs OCCT 120 ms (16x), STEP roundtrip 6.0 ms vs 417 ms
  (70x), tessellate 9.3 ms vs 21 ms (2.3x). ctc_02 import 124 ms vs 739 ms (6x; 80 % in parameter
  curves, NURBS evaluation dominates).

## 2026-12-10 — Booleans on general B-reps: topology from a mesh, geometry exact (kept)
- Idea (DESIGN.md, gbool.rs): intersect labelled tessellations of both solids with exact
  orient3d predicates (robust 1.2, MIT/Apache-2.0); the crossing loops give the topology (which
  faces meet, where edges pierce faces). Every event is then solved exactly (edge-face Newton),
  every run between events traced exactly on both surfaces (marching with chord/tangent
  agreement), stored as C1 cubic B-splines with parameter curves on both faces. Exact checks
  refuse wherever mesh and exact topology could differ (traced curve leaving its face, a corner
  the mesh did not resolve, crossings beyond an edge's end); refused attempts retry on meshes
  4x and 16x finer, then return "unsupported" so the hybrid gives the case to OCCT.
- Split = common + cut with a half-space box; 12 holes = one cut with the merged disjoint tools.
- Boolean category (fuse/cut/intersect of turned and shifted copies of every corpus model),
  first full pass: 254 pass, 11 fail, 173 unsupported of 438. Of the 156 non-passing cases (other
  than STEP import gaps), after two fixes: 78 pass, 15 fail, 63 unsupported.
  Fixes: (1) edge tolerance from the curve/parameter-curve deviation sampled 15 times per piece
  instead of 3 (2464: BRepCheck InvalidCurveOnSurface); (2) face boundary polygons sampled
  adaptively to defl/2 instead of 24 points per edge (a circle of radius 41 sagged 0.34 mm, so
  correct curves were refused as leaving their face).
- Every remaining fail checked so far is a case OCCT 7.6 native also gets wrong (163, 346, 1622,
  2679, 2820, 3435, 3815, ftc_06, ftc_11: OCCT with wrong volume or error; ours mostly with the
  right volume but a checker mesh that is not manifold). 2679: a real 0.013 mm^3 lens-shaped void
  between a cylinder and an almost tangent plane; OCCT's mesher folds at its thin tip.
- Speed, native: ctc_01 fuse/cut/intersect turned copies 18-24 ms (OCCT native: error on all
  four, occt-wasm 1652 ms for the one it does); 12 holes in ctc_01 38 ms vs OCCT 119 ms;
  ctc_03 12 holes: unsupported (tangent intersection), OCCT 1713 ms.
- Lessons: the mesh is a good oracle for topology only where it resolves the geometry; every
  place it may not (corners, tangencies, sagging boundaries) needs an exact check that refuses,
  and refusal plus a finer retry is cheap compared to a wrong answer.

## 2026-12-10 — Tessellate-case volumes: the reference is the inaccurate side (finding, no change)
- 22 of the 25 `tessellate` fails are B-rep volume differences of 1e-9 to 1e-8 relative
  (`volumeTol` 1e-9). abc/00000123 is a plain cylinder, r = 41.1521582 mm, h = 25.4 mm:
  exact volume pi r^2 h = 135135.3037709806. bzk's B-rep, measured by the checker (occt-wasm):
  135135.30377098054. Corpus reference (occt-wasm's volume of its own STEP import):
  135135.3027947387, off by 7e-9. OCCT 7.6 native gives the exact value for both its own import
  and bzk's. occt-wasm gives the reference value for OCCT 7.6's BREP of the same solid (a
  RectangularTrimmedSurface cylinder), so its default volume integration depends on the
  representation at this level.
- Writing exact plane parameter curves into bzk's BREP (as OCCT does) changes none of these
  volumes (kept: it is OCCT's usual form).
- Not changed: the references and the tolerance stay as generated (rule: no baseline changes).
  To decide with the owner: recompute every volume reference and every checked volume with an
  accurate integration (the same for all drivers), or keep the cases as they are.
- abc/00001486 is different: bzk's import differs from OCCT 7.6's by 9e-7 (adaptive
  integration on both); a real import difference still to trace.

## 2026-12-10 — Coarser cylinder meshes and a shifted grid for boolean meshes (not kept)
- Idea: the labelled mesh costs ~92% of a boolean's time; cylinders were meshed with a length
  cap of 3x the arc step along the axis. `BZK_CYL_ASPECT=12` cuts 1533's 12 holes from 640 ms
  to 119 ms.
- Measured on nist + abc/00000-01999 booleans, split and cut12 (335 cases, native):
  aspect 3: 230 pass, 6 fail, 99 unsupported; aspect 12: 229 / 5 / 101; 1.40x faster on the 228
  both pass. 65 and 386 cut-12 turned unsupported at 12: a row of mesh vertices fell exactly on
  the model's plane z=0 (holes centred on it), an exact zero the mesh cannot decide.
- Shifting the interior grid of boolean meshes by an irrational fraction of a step fixed those
  two, but over the 335 cases it gave 226 / 9 / 100 at aspect 3 (1832 turned copies pass ->
  BRepCheck invalid; 346, 1569 cut12, 1973 turned unsupported "branch point").
- Not kept: default stays aspect 3 without shift. Lesson: the mesh-guided boolean's outcome
  moves with mesh details in about 3% of cases both ways, and 1832 shows a wrong result can
  hide behind a mesh that happens to work. Exact topology decisions (no mesh oracle) are the
  way to reliability; first for splits by a plane (gsplit).

## 2026-12-10 — Exact plane split (gsplit.rs, kept)
- Idea: a split by a plane needs no mesh oracle. The sign of h(p) = (p - o).n decides every
  vertex (below / on / above within one tolerance), edges are cut at analytic roots (line,
  circle, ellipse; bisection on B-splines), and on a face the zero set of h is a set of
  iso-parameter lines (plane/plane; cylinder, cone, sphere, torus, revolution with axis along
  n; cylinder, cone and extrusion parallel to the plane; a plane holding a cone's axis) or a
  graph v = f(u) (oblique cylinder, cone, extrusion; fitted as C1 cubic B-spline to 1e-7 with
  its parameter curve). The face's boundary meets each line at events (crossing vertices,
  vertices on the plane, runs of boundary on the plane); ordered along the line, each crossing
  says from the boundary's direction whether the face lies before or after it, so the arcs
  inside the face follow without parity or any mesh. Faces, edges and vertices on the plane are
  exact: a face on the plane goes to the part its material is in; an edge on the plane bounds
  the cut face exactly when the solid's wedge at the edge holds the plane's direction on that
  side. The mesh-guided boolean stays as the fallback inside bzk where gsplit refuses.
- Reliability, split category (214 cases incl. constructed; OCCT 7.6 native 190/210):
  before 113 pass / 3 fail / 98 unsupported; gsplit v1 (iso-lines) 163 / 3 / 48; with graphs
  177 / 3 / 34; with exact event parameters, nearest-line assignment and cone generators
  183 / 4 / 27. No case went from pass to fail or unsupported at any step.
- The one new fail (abc/00004106 split-oblique, volume +4.3e-6 relative, tolerance 1e-6) is a
  case OCCT also fails the same way: same 3 solids, 29 faces and area 203.4738, OCCT volume
  +2.3e-6.
- Speed: split 7.0x faster than OCCT 7.6 native (geometric mean over the 177 cases both pass;
  mid-z splits typically 0.1-2 ms vs OCCT 6 ms).
- Left: 14 cases fail in STEP import (wire not closed in parameter space, offset surfaces,
  poles); 6 need general intersection curves (sphere, torus, revolution, B-spline faces
  crossed obliquely); a few tangencies (apex on the plane, edge touching the plane).
- Lesson: exact topology from signs and analytic roots is both more reliable and much faster
  than the mesh oracle; the same idea extends to booleans where one operand's faces are planes
  (cut12's cylinders against planar faces, box tools).

## 2026-12-10 — Closed B-spline surfaces as periodic in STEP import (kept)
- Idea: B-spline surfaces closed in u or v (lofted tubes, revolved splines) are evaluated with
  wrap-around; a face's seam sits at the domain start and its pcurves move into the domain by
  whole periods, or the face is refused when it straddles the closure.
- Full corpus (abc + nist): 74 cases from unsupported to pass, 3 to fail, none from pass to fail.
  Two of the new fails fail in OCCT the same way (split-oblique 4106 and 4211); the third is
  4211 tessellate, volume 5.8e-8 relative off the OCCT reference at a 1e-9 tolerance (the open
  reference-volume question).

## 2026-12-10 — Corpus fix: fillet and chamfer picks took concave edges
- The generator's convexity probe (a point just inside along the bisector of the outward normals
  must be material) holds at concave edges too. 16 of 75 models had a concave edge among the
  picks with an expected volume for a convex blend: no correct kernel could pass them.
- Fix: also require the two points beyond one face's plane and behind the other's to be outside.
  Only fillet and chamfer cases were rebuilt (`gen-corpus --blends`); the other 1160 cases are
  byte-identical. 4 models lost their blend cases (no convex edge left), 12 got new picks.
- Both OCCT baselines rerun on the new cases: fillet 56/79 (was 41/75), chamfer 46/74 (was 36/75).

## 2026-12-10 — Exact fillet and chamfer of straight edges between planes (gfillet.rs, kept)
- Idea: most picked edges are straight convex edges between two planes with planar end faces.
  There the blend is exact: a cylinder of radius r (or a chamfer plane) tangent to both faces,
  the side edges trimmed where the tangent lines meet them, circle or ellipse cuts in the end
  faces. No mesh, no tracing.
- Bugs found on the way: the blend face's edge uses must be opposite to the neighbour's as seen
  from the oriented faces (a reversed neighbour flips the stored flag); the fillet cylinder's
  frame must turn from the first tangent line to the second; the ellipse frame must be
  right-handed (the curve is written out with z and x only, OCCT derives y); pcurves must stay
  on the near side of the cylinder seam.
- Safety: a blend that removes part of a face holding another edge (a hole close to the edge)
  or overlaps another blend in a face is refused; this turned the last wrong result
  (2820 chamfer through a hole) into a refusal.
- Corpus (abc + nist): fillet 30/71, chamfer 30/71, no wrong result; OCCT 49/71 and 43/71.
  Speed where both pass: fillet 51.7x over OCCT native, 64.6x over occt-wasm; chamfer 45.8x
  and 69.1x (typically 0.1-2 ms vs 10-100 ms).
- Open: 26 cases whose edge runs tangentially into a rounded corner. A CAD fillet follows the
  tangent chain, the corpus reference assumes the single edge; OCCT fails 18 of the 26. The
  reference for these needs a decision (see STATE.md); bzk refuses them meanwhile.

## 2026-12-10 — Exact shell by face offsets (gshell.rs, kept)
- Idea: hollowing is an offset, and offsets of planes, cylinders, cones, spheres and tori are
  the same kinds of surface. Move every kept face inward by t, keep the opened faces, solve the
  vertices on the moved faces, refit the edges (lines, coaxial circles) and build the result
  directly: the solid's faces, the inner offset turned inside out, the rim in each opened face.
  No boolean, no mesh. Concave edges get the rolling ball OCCT's default join puts there:
  a cylinder (straight edge), a torus ring (closed circle round a boss), a ball at a corner of
  three concave edges.
- Every change of topology the offset would need is refused: an edge that shrinks or turns,
  wires of a face that meet, a rim that is not a ring, a face that vanishes.
- Steps (shell category, abc + nist + constructed, 109 cases): 13 pass (convex and tangent
  edges only) -> 15 (cylinders at concave edges) -> 18 (torus rings) -> 22 (outer wire found
  by orientation) -> 23 (corner balls) -> 24 (vertices on tangent circles and coplanar
  neighbours). No wrong result at any step.
- Corpus (abc + nist): 20/105 vs OCCT 29/105 (OCCT native and occt-wasm); 47.9x faster than
  OCCT native, 63.7x than occt-wasm, where both pass. bzk passes one OCCT fails.
- Learned: the face pick must follow the same rule as the baseline (distance between shapes);
  31 picks fall in holes and are ambiguous for both. Offsets must be checked at the surface
  point, not on the edge (STEP edges sit within tolerance of their faces).

## 2026-12-10 — STEP import: B-spline faces with a pole, sloppy wire junctions (not kept)
- Idea 1 (poles): four models (307, 1216, 1920, 4286) are refused because an edge reaching a
  collapsed boundary line of a B-spline surface gets no parameter curve. At the pole the
  Jacobian solve gives a derivative of 1e9..1e14 and the end point takes an arbitrary
  parameter along the collapsed line. Tried: take the free parameter from the neighbouring
  sample, difference instead of the Jacobian where one derivative vanishes, and a degenerate
  edge along the collapsed line between the two uses meeting there (only when the whole line
  collapses, not at a seam).
- Result: 307 imports and round-trips correctly (also cut-shifted and 12 holes pass), but
  bzk's own display mesh of 307 is not manifold at the pole (8 edges, each used four times
  around the pole vertex), and 1920 imports to a B-rep that OCCT 7.6 meshes cleanly but
  occt-wasm meshes with folds in the eight pole faces (the checker uses occt-wasm). Two new
  wrong results against four new passes: reverted. The diff is kept outside the repository;
  the next attempt must first make bzk's mesher handle a degenerate edge on a spline face
  (the CDT fan from the boundary point next to the pole) and find what occt-wasm needs.
- Also tried and reverted: counting only the fit error beyond the curve's own distance from
  the surface (1216, 4286 then import to non-manifold meshes), and one-sided differences at a
  clamped boundary (1920 the same). Loosening the fit check lets bad parameter curves through.
- Idea 2 (sloppy junctions): 2326 and ctc_05 refuse "wire not closed" because their edge
  curves end up to 5e-3 from their vertices (declared uncertainty 1e-17). Allowing a junction
  gap up to twice the edges' own end gaps imports both, but 2326's round-trip, tessellate,
  oblique split and intersect then fail on volume or manifoldness and ctc_05 is BRepCheck
  invalid (OCCT itself fails ctc_05). Reverted: such files need real tolerance growth (vertex
  and edge tolerances that every later operation respects), not a looser closure test.
- Also reverted: splitting pinched vertices after a boolean (gbool assemble): no case changed
  status (boolean category, 438 cases), so it does not explain 3435 or 346.
- Tools kept: bench/tools/meshedges (OCCT 7.6 mesh edges not shared by two triangles, with
  faces), bench/src/meshedges.ts (the same with occt-wasm, as the checker meshes),
  bench/src/meshfile.ts (a runner's display mesh: report and bad edges).

## 2026-12-10 — Boolean meshes: no aspect cap on cylinders and cones (kept)
- Profile of 1533 cut-12-holes (590 ms): ~90% in the labelled tessellation, of which the 12
  tool cylinders took ~43 ms each (9975 points apiece): rows along the axis were capped at
  3x the arc step. A cylinder or cone is ruled, so a triangle along the rulings is exact at
  any length; only the general cap (50 x deflection) should limit it.
- Aspect 3 -> 12 -> 30 -> unlimited on cut12: 1.25x, 1.19x, 1.11x faster at each step, more
  cases passing each time. Over booleans, 12 holes and splits (583 cases where both pass):
  unlimited is 1.32x faster than 3; same-case passes boolean 322 -> 324, cut12 83 -> 87,
  split 180 -> 180 (8 gained, 2 refused now: 65 and 2185 cut12), no new wrong result.
  1533 cut-12-holes: 590 ms -> 26 ms (OCCT native 18.6 ms, occt-wasm 17.1 ms).
- Speedup where both pass (abc + nist): boolean 2.6x over OCCT native (41 cases) / 3.9x over
  occt-wasm (307); cut12 2.2x / 2.3x (was 0.9x / 1.0x); split 8.4x / 9.7x (was 6.5x / 7.4x).
- Retry on degenerate mesh contact: once, at resolution x 0.8173 (no shared sample
  positions). For many-tool cuts it gains 3 cases (386, 2259, 2634 at aspect 12). For the
  split fallback it turned 4058 split-mid-z from a refusal into a wrong result (a section face
  with a wrong trim at that resolution: a latent boolean bug, kept as a repro in STATE.md), so
  the retry is used only for many-tool cuts, where every tool is meshed at that resolution.
  The split's half-space box keeps its two triangles per face whatever the resolution.
- Also: the fine-mesh region is now the union of the other solid's face boxes rather than one
  box round it all; no measurable change on 1533 (the holes run through large faces), kept as
  the tighter rule.

## 2026-12-10 — Booleans: local mesh refinement at the failure spot (not kept)
- Observation: the slowest both-pass booleans (3047, 2777, 2185, 1569: 0.06x-0.27x of
  occt-wasm) all fail at rel 1e-3 and 2.5e-4 and pass only at 6.25e-5, so both solids are
  meshed three times, the last 16x finer. Reasons at the coarse levels: "an intersection
  passes a corner the mesh did not resolve", "starts at a branch point", "edge-face crossing
  does not converge / moved away from its mesh estimate".
- Tried: record where the failure happens and refine only the faces whose box comes within
  2% of the size of that spot (per-face deflection factor 1/4 per round, edges take their
  finest face's factor), before the global chain.
- Result on 3047 cut-12-holes (one rep): base 101 ms, local 1/4 214 ms, local 1/16 778 ms
  per round, while the global 2.5e-4 round costs 227 ms: the faces near the spot are the
  large faces holding the holes, so a per-face refinement refines nearly as much as the
  global one, and the branch-point refusal stays at every resolution. Total 3.8 s vs 1.2 s:
  reverted.
- Learned: the cost is in re-meshing large faces; the useful fixes are (a) a size field inside
  a face (fine only near the spot), or better (b) not needing resolution at all: insert the
  edge-face crossing the corner check finds as an event instead of refusing, and handle a run
  that starts at a branch point from the exact tangents of both branches.

## 2026-12-11 — Benchmark: strict volume checks by tight integration (kept; owner approved)
- The 105 mesh cases asked for the B-rep volume within 1e-9 of the reference, which is
  occt-wasm's default-integration volume of its own import. Evidence that this measures
  integration noise, not the result: OCCT 7.6 integrates OCCT's import and bzk's import of
  123 and 3292 to the same value, which differs from the occt-wasm reference by 7e-9 and 2e-9;
  for 1255 the default volumes differ by 7.5e-7 and the tight ones agree to 5.5e-11.
- Change (bench/src/check.ts, applies to every driver alike): for checks of 1e-9 or less, both
  sides use native OCCT with BRepGProp at 1e-12 (bench/tools/tightvol): the reference is the
  tight volume of OCCT's own import of the case's STEP file (cached in
  bench/results/tight-refs.json), the measured value the tight volume of the result. The
  tolerance is max(1e-9 x V, 1e-7 x area): geometry that agrees within OCCT's confusion
  distance (1e-7, the default vertex tolerance) can differ in volume by area x 1e-7 with
  neither wrong. All other checks are unchanged.
- Re-run: OCCT native 103 -> 105, occt-wasm 103 -> 105, bzk 73 -> 93 of 105 (speedup where both
  pass 2.1x over native, 2.2x over wasm). With the 1e-9 bound alone bzk had 79: 14 of the 20
  then failing were within a tenth to eight tenths of area x 1e-7.
- Still failing (real differences of bzk's import, 1.0x to 30x the bound): ftc_07, 1486, 2464,
  3331, 4058, 4211. 1486: bzk's four cone faces are exact quarter cones (area 0.27768); OCCT
  trims them by the file's edges, which run up to ~1e-4 off the rulings (areas 0.277597 and
  0.277929); the file is imprecise there, bzk follows its surfaces, OCCT its edges.

## Display mesher: 0-1 BFS depth and rows on ruled faces (2026-12-11)
- Idea: (a) `inside_faces` relaxed depths with a stack and revisited triangles many times; a 0-1
  BFS gives the same minimal depth parity once per triangle. (b) Cylinders and cones had one grid
  row in the middle; the boundary fanned to it and the centroid refinement repaired it point by
  point (7666 points on 1002 face 0). Display meshes now get rows a few arc steps apart
  (BZK_ROW_ASPECT, 8), at most 16 rows per face (without the cap a thin long pin made thousands:
  2862 went 6 ms -> 590 ms).
- Reliability: mesh category unchanged, 93 pass / 6 fail / 6 refused, no status change.
- Speed (A/B in one session, same load): geometric mean 1.00x, total time 833 -> 535 ms;
  1002 236 -> 55 ms, 1569 26 -> 11 ms; small faces get slower (821 0.2 -> 0.7 ms).
- Learned: the geometric mean is decided by the many small parts, where the mesher's fixed cost
  per face dominates; that is the next target for mesh speed, not the big faces.

## Exact section before the mesh path (2026-12-11)
- Idea: for analytic faces, find the section in closed form (or along the rulings of a cylinder
  or cone for a quadric partner) instead of meshing both solids (DESIGN.md, "Exact section
  before the mesh"). The mesh path stays as the fallback.
- Coverage (exact section alone, all 734 boolean/cut12/split programs): 263 at the first try with
  closed forms only; 281 with rulings; 387 after (a) cutting a ruled branch at its exact exit
  from the face's v range (it was cut at the last sample inside, up to 1 % of the model away,
  so the crossings there found no branch) and (b) skipping the "branch ends inside both faces"
  test where the branch ends at its crossing. Main refusals left: a face that is not analytic 82,
  surfaces of revolution not coaxial 38, two roots of an edge between samples 32.
- Bugs found on the way, each by the harness:
  - Parameter curves of exact arcs were made without a start hint and landed one turn off the
    face's own range on cylinders (wire not closed, face unorientable: 1402, 3215, 3400, 3607,
    2554, 3134, 1002). Fixed: hints walked from the arc's middle (inside both faces), general
    branches shifted by whole turns to the face's range.
  - Input edges lie off their surfaces by up to their tolerance (2464: the cylinder/sphere edge
    is on the cylinder, 1.8e-4 off the sphere), so the exact circle missed the vertex: faces with
    gaps, volume off by 1e-6. Fixed: where an end misses its vertex by more than 1e-7 x size, the
    arc is built from exact samples of the curve that end at the vertices.
  - Ruled branches near an asymptote were refined to 2^30 points (ftc_06: 90 s and the memory
    limit). Fixed: no refinement where both ends are beyond the face's v range, and a bound of
    200 000 samples (refused beyond).
- Wrong results removed (all now refused): ftc_06 fuse and 0002 cut-shifted (the two-way start
  at a branch point accepted a trace along near-tangent surfaces: now refused when the normals'
  cross product is below 0.15); 2820 fuse/cut/intersect (two edges of a lens-shaped face crossed
  within 1/1000 of their length of a vertex, between the 16 samples per edge of the crossing
  test: two-edge boundaries are now sampled finely near the ends).
- Tried and dropped: (a) the same fine test on every boundary: imprecise ABC input crosses
  itself near vertices within a few times its edge tolerance in faces BRepCheck accepts (2820
  cut-shifted and cut-12 were refused); (b) growing a vertex's tolerance to cover a crossing
  within its edges' tolerance: 2820 intersect then gave an invalid result.
- Speed of the exact section (same day): it was slower than the mesh path on the cases it
  covers (geometric mean 0.75x; 1876 cut-shifted 9 ms -> 145 ms) because every face boundary was
  sampled at 1e-6 x size and searched linearly, and every edge was sampled up to 2048 times per
  face pair. Coarse domains first (fine only near a boundary), box runs, and edge sampling
  refined only where |g(a)| + |g(b)| is below the interval's arc length (the implicit functions
  are distance-like) brought 1876 to 34 ms, results equal to the last bit (volumes identical);
  over the corpus 1.39x over the first exact build, 1.07x over the mesh-only baseline, no
  status change.

## Holdout set, first run, and a broken shell pick (2026-12-11)
- First bzk run on the 100 held-out models (never looked at; aggregates only), against native
  OCCT on the same cases: keeps 616 of the 732 OCCT solves (84 %), solves 233 of the 431 OCCT
  failures (54 %), 11.3x geometric mean where both solve, 3.9x total time; 70 counted wrong, 25
  of them shell.
- The shell "wrongs" were no results at all: `error: ambiguous pick` in both kernels (OCCT
  native 27 times on the holdout set, 29 on the ABC part of the corpus). The generator picked
  the face to open with its centre of mass projected onto it, which lands on the edge of a
  central hole: the case names no face. Fixed in bench/src/gen-corpus.ts (`shellPick`: the
  centre if it is clear of every other face by 1e-3 of the diagonal, else the centroid of the
  face's largest mesh triangle that is), applied to the existing case files with
  `--shell-picks`: 40 shell cases of the corpus and 34 of the holdout set changed, nothing
  else (checked case by case). Thickness and checks are unchanged. Every driver re-runs the
  shell category on the new picks.
- Volume checks of 1e-6 (split, STEP round trip) were made against OCCT's default integration
  of the occt-wasm import: on 2710 split bzk and native OCCT agree to 1e-11 and both "fail" by
  1.7e-6 against it (also 4106, 4211). The tight integration used for the 1e-9 mesh checks now
  applies to every volume check of 1e-6 or less (bench/src/check.ts), for every driver alike;
  all drivers re-run split and step.
- Not kept, same day: the tight integration for the 1e-6 checks. On 1255 split (bzk and native
  OCCT give the same pieces: default volumes agree to 6e-9, areas to 1e-8) BRepGProp at 1e-12
  gives 37524.45 summed per solid and 37525.79 for the compound, both "error 2e-13", against
  37527.38 for the input: on this part (surfaces of linear extrusion over B-splines) the tight
  integration does not converge, so it is no better reference at 1e-6 than the default one.
  check.ts is back to the tight integration for checks of 1e-9 only. 2710/4106/4211 split stay
  failing for both kernels (reference noise at 1.7e-6 and below).

## 2026-12-11: mesh intersection by a bounding-volume tree, and smaller fixes (r12)

- Mesh x mesh candidates came from a uniform grid with cells the size of the *mean* triangle.
  On coarse meshes long triangles (along cylinder axes) make that mean large: 3047 cut had
  15 cells for 23 520 triangles, about 1000 triangles per cell, 220 ms. A bounding-volume tree
  over A's triangle boxes (kernel/src/bvh.rs, median splits, leaves of 4) gives the same
  candidate set in 17 ms; outputs are byte-identical (checked on 3047). 3047 cut: 2.1 s -> 1.6 s.
- Interior grid points of the display/boolean mesher get the same 1e-9 parameter-plane shift as
  the boundary points (a regular grid is cocircular in every cell, which sends spade's
  in-circle test to its exact path). Small effect on time; kept for consistency.
- Edge-face crossings on the mesh path: where Newton from the mesh estimate fails or wanders
  more than two mesh segments away, a bracketed search (one sign change of the signed distance
  within that window) is tried. On the slowest cases it does not help: their coarse-level
  failures are real (the coarse meshes cross where the surfaces do not, gaps of 0.02-0.08
  below the mesh deflection). Kept, harmless.
- Exact section: a plane tangent to a cylinder no longer refuses when the touching line keeps
  clear of one face's boundary and lies outside it (the faces cannot meet then).
- Regression r12 against r11 (boolean, cut12, split, mesh; check of 1e-9 restored): no new
  failure; 2710 cut-12 FAIL -> refused ("an intersection starts at a branch point"), 3331
  cut-12 FAIL -> pass; geometric mean 1.07x faster over 708 cases passing in both.
- Found while building the next step: ruled_ssi against a plane took the smaller root of a
  quadratic whose leading coefficient is rounding only (~1e-17), which at isolated rulings is a
  spurious huge root; branches were cut there (163 plane/cone). Now linear against a plane.

## 2026-12-11: the OCCT tessellation baseline timed a stored mesh (fixed)

- Both OCCT drivers timed `tessellate` by meshing the same shape in every repetition. OCCT stores
  the triangulation on the shape, and BRepMesh_IncrementalMesh returns at once when one of that
  deflection is there: the first repetition meshes, the next ones only read it back, and the
  median reported that. 3948 (0.05 mm, 0.3 rad): native 3.2 ms recorded, a real meshing
  608-860 ms; occt-wasm 2.7 ms recorded, 768 ms first call, 5.7 ms second call, 678 ms on a copy.
  bzk meshes from scratch in every repetition, so the mesh category compared a full meshing
  with a cache lookup.
- Fix: every repetition meshes a shape without a stored triangulation, prepared outside the
  timing (native: BRepTools::Clean on the step's shapes; occt-wasm: `copy` of the input, which
  drops the mesh). No other step is affected (no other operation reuses stored results).
  The mesh category is re-run for both OCCT drivers on both sets; the old numbers are wrong
  and are not used any more.
- Splits through the boolean fallback compute both halves from one section
  (`gbool::boolean_pair`): ftc_10 split-oblique 343 ms -> 189 ms, output byte-identical
  (BZK_SPLIT_TWICE=1 gives the old way).

## 2026-12-11: contour section for torus pairs (kept off)

- `contour_ssi` (gxsect.rs, BZK_CONTOUR=1): exact-only coverage of the 734 boolean/cut12/split
  programs 397 -> 434. Regression (boolean, cut12, split): one new wrong result, 1622
  cut-turned (volume right to 5e-11, BRepCheck valid, but the checker's mesh finds an edge
  used four times between a cylinder face and a torus face: two section edges nearly on top of
  each other). Cells made smaller than 5 % of the radii (torus tubes of 1.27 mm had 0.8 mm
  cells) did not change it.
- Speed: the 35 programs it newly takes exactly were all solved by the mesh path before, and
  the contour path is slower on them (geometric mean 0.76x). So it gains neither
  reliability nor speed today; it stays off by default. Lesson: the exact section only pays
  where the coarse mesh level fails; where the coarse mesh works it is cheaper than
  quadtree contours with many root searches.

## 2026-12-11: checker meshing confirmation; dirty-model volume differences

- 590 split-oblique (bzk "wrong", OCCT right): bzk's two solids have the right volumes
  (200123 + 141019) and are BRepCheck-valid; the checker's mesh was open because OCCT's
  BRepMesh (7.6 native and the occt-wasm build) gave one planar face (x = -15, a comb of 16
  line edges) no triangles at all, with no error flag. Isolated: the same face rebuilt from its
  16 vertex points alone fails for 4 of the 16 possible wire start vertices and meshes for the
  other 12 (OCCT's own equivalent face starts at a vertex that works). Tolerances, pcurves,
  3D curves and face flags were each ruled out by rebuilding them. A mesher defect, not a
  result defect.
- Checker: when a solid's mesh is not closed, it is meshed again by native BRepMesh
  (`bench/tools/meshretry`), which re-meshes any face left without triangles after rotating
  its wire's edge order (same edges, same orientations: the same face); a face still without
  triangles keeps the mesh open, and every other check runs on that mesh as before. Applied
  to every driver. Re-run of every case that failed with "mesh not closed": bzk dev 1 -> pass
  (590 split-oblique), bzk holdout 1 of 10 -> pass; OCCT native dev 0 of 28, holdout 0 of 34;
  occt-wasm dev 0 of 14 (their open meshes are real gaps).
- 4058 step-roundtrip and the six tessellate tight-volume failures (ftc_07, 1486, 2464, 3331,
  4058, 4211): all six STEP files are dirty. In OCCT's own import their edge curves lie up to
  7e-4 .. 1.1e-2 mm off the faces they bound (4058: a B-spline edge 1.5e-3 off its cylinder,
  measured as point-to-surface distance). The volume of such a model depends on how each
  kernel closes those gaps; the references are OCCT's own reading at 1e-6 (roundtrip) and
  1e-7 x area (tight). Not changed: noted as a limit of the reference, the cases stay counted
  as wrong for bzk.

## 2026-12-11: point inversion on B-spline surfaces (r16)

- Profile of the slow STEP imports: 92 % of 4211's import in `Surface::invert` on NURBS.
  Newton averaged 27.7 iterations per inversion: when the nearest point lies on the domain
  boundary the step is clamped every time, the unclamped step never shrinks, and the loop ran
  to its limit of 40. Now the step at a bound continues along the boundary alone, and
  convergence is judged on the step actually taken: 657 473 -> 60 253 iterations for 23 514
  inversions (4211).
- `pcurve`: the surface-Jacobian derivative of each sample point was recomputed for every
  point in every refinement round (two inversions per point where the curve is off the
  surface); now computed once per point. Output byte-identical (ctc_02).
- NURBS evaluation: basis without bounds checks (same arithmetic, byte-identical), tensor sum
  per row (different summation order).
- Instructions for ctc_02's import 1.90e9 -> 1.42e9. Import category total 1437 -> 818 ms
  before the last two changes (OCCT native 7050 ms: 4.9x -> 8.6x); r16 vs r14 on all 1371
  dev cases: no status change, geometric mean speed-up import 1.26x, step 1.08x, mesh 1.10x.

## 2026-12-11: intersection edges from imprecise samples (r17)

- 590 cut-12-holes took 1.2 s on the exact path, 97 % of it in `build_edge`: single
  cylinder/cylinder edges of 5 mm became 9700 Hermite pieces. The exact section's samples are
  good to its own tolerance (1e-9 x model size, 1e-6 mm here), above the fit tolerance
  (1e-7 mm); every piece next to an original sample kept a fit error of 1-3e-7 however short
  it got (alternating pieces 1e-13 / 2e-7 at h = 1.5e-3), so refinement ran until its cap.
- Fix: interior samples are first pulled onto both surfaces by the surface/surface Newton
  (`surf_surf`, the same one that makes inserted points); ends (vertices) stay.
  590 cut-12-holes 1220 -> 74 ms. Regression on boolean, cut12 and split (759 cases): no
  status change; cut12 total 5096 -> 3818 ms (OCCT native 20833 ms: 4.1x -> 5.5x).

## 2026-12-11: dense section samples thinned; wire-touch search pruned (r19)

- Exact-section edges arrive with one sample per ruling step (2862 cut-12-holes: 79 620
  samples for 168 edges). Before fitting, a sample is dropped where the cubic Hermite piece
  between the kept neighbours passes it within half the fit tolerance, in 3D and through both
  parameter curves; then interior samples are polished and refined as before. Only for edges
  with more than 64 samples: thinning the short edges (5 samples) of 4106 intersect-turned-copy
  and cut-shifted-copy changed a piece count near a cone apex and made BRepCheck call a wire
  self-intersecting (r18: two pass -> FAIL). That case's edges deviate 7e-5 from their surfaces
  either way; it is valid by margin, not by construction (noted for later).
- `wires_touch` compared every boundary sample of two wires with every other (quadratic in
  the holes of a face); now skipped by box distance (identical output).
- 2862 cut-12-holes 355 -> 165 ms. r19 vs r17 on boolean, cut12, split: no status change,
  geometric mean 1.09x; totals vs OCCT native: boolean 1.81x, cut12 6.26x (was 5.46x),
  split 3.71x (was 2.48x).

## 2026-12-11: exact plane split on B-spline faces (r20)
Idea: the plane split refused every B-spline face. The signed distance of a NURBS surface to a plane is again a rational
B-spline with control values c_i = n·(P_i) − n·o. If all control values of a face have one sign, the face lies on one
side. If the control-net differences along v have one sign in every knot span, the zero set is a single graph v = f(u)
(and with u-differences, a transposed graph u = f(v)); f is found per sample by bisection plus Newton. Anything else is
refused as before (Zero::General).
- Split category, dev set (214 cases): no status change (184 pass, 4 fail, 26 unsupported, as r19).
- 1356 split-oblique 219 → 82 ms (exact path instead of the mesh boolean). 3948 is still refused (not monotone in
  either direction, 50×34 poles).
- Split total vs native OCCT: 1378 ms vs 5820 ms = 4.22× (r19: 3.71×). Booleans and cut12 do not use this path.
Learned: control-net certification is cheap and sound; the next step for 3948 would be subdividing the face at knots
until each piece is monotone.

## 2026-12-11: ruled section by Fourier coefficients (r21)
Idea: a cylinder or cone ruling meets a quadric where a quadratic a(u) w² + b(u) w + c(u) vanishes. The ruling's
point and direction are linear in (1, cos u, sin u), so a, b, c are trigonometric polynomials of degree 2: five
coefficients each, exact from eight samples. Every later evaluation costs one sincos and 15 multiplications instead
of a ruling, three quadric evaluations and two sincos. Branch samples also carry their point, so the refinement test
no longer recomputes it, and the refinement buffers are reused.
- boolean, cut12, split (759 cases): no status change; geometric-mean speedup over r20 1.08×.
- Totals vs native OCCT: boolean 1.81× → 1.95×, cut12 6.26× → 6.86×, split 4.33×.
- 1876 cut-turned-copy 86 → 54 ms; the rest there is the fixed 512-sample grid per branch (380 samples a branch).
Learned: the exact path itself is only about 4× faster than native OCCT on the cases it takes; 20× needs it about
five times faster as well as wider coverage.

## 2026-12-11: parallel cones, precise touching test, pieces near a boundary (r22)
- Cones of one half-angle on parallel axes: every ruling of one is parallel to a generator of the other, so the
  quadratic along the ruling has a zero leading term everywhere. That is now taken as the linear case (one root per
  ruling, as for a plane) instead of refused. The leading term is computed as the exact quadratic part of the
  quadric, not as a difference of two evaluations.
- "A ruling nearly touches the other surface" was decided on the 512-sample grid with a 1e-3 threshold. The
  discriminant is an exact trigonometric polynomial, so its small local extremes are now located by golden section
  and refused only where it changes sign between samples or falls below 1e-8 of its scale.
- A piece between two crossings whose middle is too near a face boundary to classify is classified at six other
  points of it (all decided must agree).
- boolean, cut12, split: no status change. 2777 cut-shifted-copy 1054 → 56 ms (exact path). Boolean total vs native
  OCCT 1.95× → 2.05×.
- 1441 still refuses: its pieces run along a face boundary (coincident geometry). 3047: a plane tangent to a cylinder
  with coplanar faces. Coincident pairs occur in only two programs of the corpus (census over all 737).

## 2026-12-11: unchanged faces carried over whole (r23)
Idea: a face of an input that no intersection curve touches and whose edges are all kept whole is the input face
itself; its wires are carried over edge for edge instead of chained again from edge uses and checked again for
self-crossing boundaries (the input face passed those checks).
- Output byte-identical on the cases compared (2094, 1533, 123, 1876).
- boolean, cut12, split: no status change, geometric-mean speedup 1.03× over r22. Totals vs native OCCT: boolean
  2.04×, cut12 7.17×, split 4.29×.
- Profile of a median exact-path boolean (2094 cut-turned-copy, 2.6 ms, OCCT 7.4 ms): section 48 %, rebuilt faces
  22 % (boundary self-crossing checks most of it), assemble 21 % (a mesh for the volume signs of several shells).

## 2026-12-11: NURBS evaluation by polynomial pieces (r24 surfaces, r25 curves)
Idea: point inversion and parameter curves evaluate B-spline surfaces hundreds of thousands of times per import
(ctc_02: 852k surface evaluations, half the import time in the basis functions). Each pair of knot spans is now
turned once, on first use, into a polynomial in (u - uc, v - vc) about the spans' midpoints (Taylor coefficients of
the basis functions from their derivatives of all orders, The NURBS Book A2.3); evaluation with both first
derivatives is then Horner's rule. Curves get the same per knot span. The basis-function evaluation stays as the
reference (BZK_NO_PATCH=1) and for degree 0 or above 15; BZK_PATCHCHECK=1 compares both on a grid per surface.
- Agreement with the basis functions: points 1e-15, derivatives up to 4e-14 relative to the surface size.
- Full dev run r24 (surfaces): no status change against r16 (1035 pass, 18 fail, 318 refused). Totals vs native
  OCCT: import 10.3x -> 13.8x, step 16.3x -> 20.3x, mesh 11.4x -> 13.3x, boolean 2.2x.
- r25 (curves too), import/step/mesh: no status change; import 16.0x, step 22.6x, mesh 13.4x.
  ctc_02 import 149 -> 91 ms, 1356 111 -> 65 ms.

## 2026-12-11: parameter-curve checks reuse the Newton points (r26)
Idea: each check point of a parameter curve inverted the curve point from the fitted uv, then evaluated the surface
again at the fitted uv and at the projection. The Newton iteration already has the surface point at its start (the
fitted uv) and, once converged, the point at its result to first order in a step below 1e-11 (Surface::invert_at).
Surfaces also remember the knot span last used (span_near), as most evaluations follow one another.
- ctc_02 import 536 M instructions (was 695 M); whole run 881 -> 716 M.
- import, step, mesh: no status change; geometric mean 1.05x over r25. Totals vs native OCCT: import 18.1x,
  step 25.1x, mesh 13.4x.

## r28: anisotropic grid for display meshes of cylinders and cones (2026-12-11)
- Idea: on a cylinder a triangle's deflection depends only on its span in u, so the grid can be
  stretched along the axis (row aspect 8, at most 16 rows). Cones only when the radius changes by
  less than a factor 2 over the face: on ctc_01 a flat cone that reaches its apex folded
  (2 display-mesh self-intersections), so that case is excluded.
- Mesh category (105 cases): no status change against r27. Total 13.4x -> 15.4x over native OCCT,
  geometric mean of the per-case speedup x1.11. 1002: 439M -> 214M instructions.
- Learned: the deflection bound alone does not keep a surface mesh free of self-intersections
  where parameter lines converge.

## r29/r30: tessellation refinement and STEP parser (2026-12-11, kept)
- Refinement tests only the triangles at the points the previous round inserted (an insertion
  and its flips only create triangles at the new point), finds the faces outside the boundary
  once, inserts each round's points in Hilbert order, and evaluates B-spline surface points
  without derivatives (bit-identical). 4211 tessellate 99 -> 24 ms.
- Tried and dropped: grid lines per knot span from the control net's second-derivative bound.
  The grid fits better, but grid points cost as much to insert as refinement points, so the
  face got slower (98 -> 55 ms against 40 ms for the uniform grid).
- STEP parser: entity names and enumerations shared per file, the first record of an entity
  stored inline. ctc_04 import 248M -> 235M instructions, identical output.
- Mesh (105): no status change, total 15.4x -> 21.0x. Boolean, cut12, split: no status
  change (geo mean x1.06, x1.09, x1.05). Import: no status change, 18.1x -> 19.4x; step:
  no status change, 25.1x -> 26.2x.
- The six mesh failures are tight-volume differences of the import on files whose edges lie up to
  3e-4 off their faces (4211: OCCT's own parameter curve is 8.7e-4 off, bzk's 3.3e-4). The
  reference uses OCCT's projection; the check stays as it is (tools/pcdist measures this).

## r31: parameter-curve fit test by one Gauss-Newton step (2026-12-11, kept)
- The fit test of a parameter curve asks whether s(q) lies within 1e-7 of the foot point of the
  curve point. On B-spline, extrusion and revolution surfaces it ran a full Newton projection per
  test point. One Gauss-Newton step from q (with the projection's handling of a domain bound)
  gives that distance to a relative error of about |c(t) - s(q)| times the curvature; it decides
  alone when the distance is below half or above twice the tolerance, otherwise the projection
  runs as before. Identical output on 4211, ctc_02, ctc_04, ftc_07.
- ctc_02 import 696M -> 652M instructions. Import category: no status change, 19.4x -> 21.1x;
  step: no status change, 26.2x -> 27.6x.
- Tried and dropped: a Clinger fast path for STEP numbers (bit-identical, tested against the
  standard parser on 200k random decimals): 0.3 % fewer instructions, not worth the code.

## r32: circle and ellipse boundaries of face domains sampled analytically (2026-12-11, kept)
- The point-in-face domains of the exact section (coarse 2e-4, fine 1e-6 of the model size)
  sampled every edge by bisection; for circles that is one sin/cos per point and per rejected
  midpoint. Now the number of equal steps follows from the chord bound (r (1 - cos(h/2)) for a
  circle, a h^2 / 8 for an ellipse) and the points come by rotation, with the exact angle every
  64 steps.
- 890 intersect: 121.8M -> 90.7M instructions; byte-identical results on 60 random boolean
  programs. Boolean, cut12, split: no status change. The totals barely move: they are set by
  the mesh path.
- Full dev run with r31 (all 1371 cases): 1035 pass, 18 fail, 318 refused, the same as r24.
- Boolean time (r32, BZK_TIME over all programs): exact path 181 cases 1.1 s, failed exact
  attempts 0.76 s, mesh path 154 cases 13.4 s. Of the mesh cases 108 finish at the first level
  (3.3 s, about 30 ms each, mostly tessellating both operands), 27 at the second (2.4 s), 19 at
  the finest (7.7 s). First-level failures by time: a corner the mesh did not resolve 3.0 s,
  edge-face crossing does not converge 2.8 s, crossing beyond the edge's end 1.7 s, parameter
  boundary crossing itself in the tessellation 1.5 s, start at a branch point 1.1 s.

## r33/r34: boundary resampling retry, faster edge roots in the exact section (2026-12-11, kept)
- r33: a face whose sampled boundary crosses itself in its parameter plane is meshed again with
  its edges sampled 4 times as densely (at most 3 times). ftc_08 cut-turned 408 -> 168 ms (now
  done at the first mesh level), 444 fuse and 3815 cut-shifted too. It made one new wrong
  result: model 2 split-oblique, refused before because the split's box mesh failed. With the
  box mesh made, the split's finest mesh level gives two BRepCheck-valid solids of the right
  volume, but OCCT's BRepMesh at the checker's deflection (0.04) meshes two faces that meet
  almost tangentially along a 0.6 mm spline edge into a non-manifold mesh (at 0.02 one solid,
  at 0.005 none). The check stays as it is: the retry is now limited to the labelled meshes of
  booleans (display meshes gained nothing from it), so that case is refused again.
- r34, exact section edge roots: (1) lines, circles and ellipses take their constant speed (an
  ellipse its larger radius as bound) instead of three derivative evaluations per interval;
  (2) roots by regula falsi with the Illinois rule instead of 50 bisections; (3) the golden-
  section search for a touch between samples stops once the Lipschitz bound shows no point of
  the bracket can touch or change sign (the result cannot differ). (3) is the big one: a circle
  edge running at a constant small distance from a surface ran a 100-step search at each of its
  64 samples. Model 123 cut-shifted 9.8M -> 5.4M instructions (whole program), 163 cut-shifted
  94.7M -> 76.2M.
- r34, edges far from the other surface (centre of the edge's box farther than its half
  diagonal, the implicit functions being distances) skip the root search: little gain (the
  candidate pairs are already close).
- r34, a B-spline face anywhere in either solid no longer refuses the exact section; only one
  in a face pair whose boxes meet. On the corpus no case changes: in all 26 refused programs the
  B-spline faces are in such pairs.
- Regression r34 (boolean, cut12, split, mesh): no status change against r32/r29. Geometric
  mean over cases both pass: boolean 1.10x, cut12 1.12x faster than r33. Totals (noisy, a build
  ran alongside): boolean 2.2x, cut12 7.6x, split 4.5x, mesh 19.2x over native OCCT.
- Also tried, kept off: a faster contour section (coarse cells first, Illinois roots, dense
  samples by projection; BZK_CONTOUR=1) and local mesh refinement at the place where the first
  mesh level fails (BZK_SPOTS=1). Both under test.

## r35-r39: boolean speed, more programs on the exact path (2026-12-11 evening)
- r35 (commit c6405fe), local refinement at the place where the first mesh level fails
  (BZK_SPOTS=1): full boolean run, one status change (3435 intersect FAIL -> pass), geometric
  mean 0.96x, 163 169 -> 38 ms, 3815 363 -> 118 ms, but corner failures (2185, 2364, 3904,
  ftc_10) are never fixed by it and other cases get slower. Kept off.
- Tried and reverted: a "band" mesh (fine only near the level-1 crossings): 55k instead of
  102k triangles on ftc_10, but the centroid refinement made it 2-3x slower.
- Contour section for non-coaxial surfaces of revolution (BZK_CONTOUR=1) re-measured on the 35
  programs refused for that reason: 10 now exact, 10 "crossings do not pair", 4 "turns within
  a cell", others. Net time about even (3570 25 -> 5 ms, 3815 gets 30 ms slower), and on the
  bench it makes a new wrong result: 1622 cut-turned (mesh not manifold). Stays off.
- r36, kept: (1) point-in-mesh tests of the mesh path by a ray grid per direction (triangles
  projected to a 2D cell grid, the same hit test): identical output, ftc_10 1298 -> 956 ms;
  (2) shell signs of a multi-shell result decided shell by shell on meshes of only the shells
  still open, coarse first (2e-3 of the size, then 4x finer), the last at the level's own
  deflection; a void's point test accepted only where the point is farther from every host
  mesh than twice its deflection, else the old path. Parameter curves are keyed by face index,
  so the sub-B-rep renumbers them (the first try failed on that). ftc_10 -> 827 ms, identical
  output; (3) a plane tangent to a cylinder is skipped when the tangent ruling is farther than
  the boundary sampling band from both faces' boundaries. No status change in boolean or split.
- r37, kept: (1) an event vertex's tolerance covers the distance from it to the ends of its
  edges (an event merged from two crossings, or a curve end solved more loosely), bounded by
  1e-6 of the size. 8 programs refused with "a face boundary misses a vertex" (gaps 8e-7 to
  3.5e-6 against a tolerance of 1e-7) now go exact: 1569 cut/fuse/intersect-turned 400-600 ms
  -> 22-39 ms, all 9 valid on the bench. (2) a point clearly outside one face decides "not in
  both" without the other face's classification. Regression: 590 cut-shifted and 2464 split-mid-z
  unsupported -> pass, no other change. Boolean total 2.33x (r34 2.20x), cut12 8.3x.
- r38, kept: a ruled surface's section with a quadric whose leading coefficient changes sign
  (a ruling parallel to an asymptote: one root passes infinity) is split at those rulings
  (bisection on the exact trigonometric coefficient), each range solved alone and the branches
  joined where the finite root meets (u shifted by whole turns). Of 39 programs refused that way
  11 now go exact; the rest stop at later refusals. Regression: no status change; boolean total
  2.56x, cut12 8.7x, split 4.5x.
- Where the boolean time goes (r38, cases with a time): the mesh path's final level 10.6 s of
  about 14 s (meshing both solids about two thirds of it, mesh-mesh crossings one fifth),
  failed coarser levels 1.5 s, the exact path 2.1 s. 3047, 1441 and ftc_10 alone 3.1 s.
- r39: (1) the CDT got a frame round all points before the boundary: inserted point after
  point, a boundary grew the convex hull at nearly every point (spade's
  insert_outside_of_convex_hull was 36 % of meshing on 3047; side meshes 11.6G -> 6.3G
  instructions, 3047 1586 -> 1239 ms). (2) grid rows take the boundary segments from per-row
  buckets instead of scanning all (identical output). (3) the shell-sign meshes are display
  meshes (labelled only where that fails) with B-spline edges started from 8 samples instead
  of 64: 1441 cut-turned sign mesh 51598 -> 13732 triangles, 204 -> 53 ms, identical output.
  Regression: boolean total 2.95x, but two new wrong results (3815 and 4106 cut-shifted,
  BRepCheck invalid: a cylinder face's wire self-intersecting near a corner where a level-1
  intersection edge of tolerance 2.9e-4 meets a ruling) and 1441 fuse-turned pass -> refused;
  display meshes slower (mesh geometric mean 0.77x). Cause: the frame. The triangulation it
  gives differs beyond ties, and the mesh path's level-1 result on 3815 is then invalid: a
  latent bug that the old triangulation hides. spade's bulk load of the boundary (also no
  hull walks, 2185 fuse-turned 2267M -> 1844M instructions) shows the same 3815 failure.
- Tried for that bug, removed: a finer check where a new edge meets another at a vertex
  (samples at 2^-j of the ends): it finds the crossing (7.5e-5 from the vertex, vertex
  tolerance 1e-7), but then refuses 3815 at every level and 2820 cut-shifted too; growing the
  vertex's tolerance to the crossing instead (within the edges' tolerance) leaves 3815 invalid
  for BRepCheck. Frame and bulk load stay in the code, off (BZK_FRAME=1, BZK_BULK=1).
- r40 regression: one new wrong result, 4058 intersect-turned (refused before, now BRepCheck
  invalid). Cause: the cheaper shell-sign mesh (r39 (3)). The level-1 result has a face of five
  intersection edges of tolerance up to 3e-3 whose wire crosses itself; the full labelled mesh
  of the result failed on it ("intersection curve lost between samples") and so refused the
  level, a check by accident; the display mesh, and the labelled one with 8 starting samples
  per B-spline edge, do not. Sign meshes are back to the labelled mesh with 64 starting
  samples (BZK_SIGN_COARSE=1 for the cheaper one). Latent bug noted: a level-1 result face can
  have a self-crossing wire that no explicit check catches.
- Display meshing r38 vs r40/r41 re-timed twice on the mesh category: 19.6x/19.9x vs
  19.4x/19.8x over OCCT, no difference (the 0.89 geometric mean was noise).
- Tried, off (BZK_TOUCH=1): a plane tangent to a cylinder along a ruling inside both faces taken
  as a touch without a curve, the result refused where it keeps both faces at a point of the
  line. 3047 cut-shifted does not reach it: its tangent line is also an edge of the cylinder
  face (the fillet meets a plane coincident with the other solid's plane), and no other corpus
  case has that refusal, so it is untested.
- r40: r39 without the frame, plus a tight classification for pieces of the exact section too
  near both faces' boundaries for the size-based margin (1e-5 of the size): a second domain of
  the face sampled to a tenth of a margin set by the face's own accuracy (largest of 1e-6 of
  the size, twice its edges' and vertices' tolerance, three times the measured deviation of its
  parameter curves from its 3D boundary). 1441 cut-shifted then gets past that piece and stops
  at a closed branch whose two crossings pair wrongly (both pieces inside both faces: a crossing
  is missing there).
- Fine wire check (BZK_FINE_WIRE=1, off): each rebuilt face's wires sampled at 128 points per
  edge use, crossings farther than a vertex's tolerance from every vertex refused. It catches
  4058 and 4106 (frame on) and turns the dev-set wrong result 4106 split-oblique into a refusal,
  but refuses 5 cases that pass (2820 cut-shifted, 4106 cut-shifted and intersect-turned, 1107
  and 3331 cut12) and costs a lot (boolean geometric mean 0.58x, split 0.28x). Off.
- r42: a closed ruled branch that leaves the face is rotated to start outside; its last run now
  exits towards the first sample (before, it ended at its last inside sample: "an open branch
  ends inside both faces"), and a branch round the whole turn keeps u continuous (the samples
  moved to the end gain a turn). Of the 12 programs refused that way, 6 now go exact and pass
  on the bench (630, 1107, 2820 cut-shifted, 1666 x3); 1441 and 2777 now stop at a vertex on
  the other surface / an edge touching it.

### r42 result (closed-branch fix, a5ac540)
No status change against r41 in boolean, split or cut12 (no new wrong result, no new refusal).
Totals against native OCCT: boolean 11218 vs 33772 ms = 3.01x (r41 2.74x), split 4.76x, cut12 8.93x.
Geo mean over cases both pass, r42 over r41: boolean 1.10, split 1.04, cut12 1.07.

### r43-r46: torus pairs by the meridian family (gfamily.rs), 2026-12-11
Idea: the 35 boolean programs refused as "surfaces of revolution not coaxial" were all torus pairs
(18 cylinder-torus, 13 torus-torus, 4 cone-torus). Each meridian circle of the torus put into the
other surface's equation gives a trigonometric polynomial; its roots, tracked over u, are the
section branches (DESIGN.md, "Exact section by curve families").
- Unit tests: plane, cylinder, cone, sphere and torus against a torus, every sign change of a
  300x300 grid within 0.15 of a branch, every sample on both surfaces to 1e-8.
- First cut: 5 of 39 torus programs exact, 100-630 ms (slower than the mesh path, 22 ms).
  Speed: table-driven samples, allocation-free root isolation, precomputed tan-half-angle bases,
  coarse tolerance for derivative roots, the touch measure only on the grid: 94 -> 20 ms on
  3253 cut-turned (mesh path 22 ms).
- Matching roots between meridians first by "least move, unless the second is within 2x":
  refused every step next to a turning point (two roots a hair apart). Now: only rotations that
  keep every gap open are candidates (roots cannot cross without meeting).
- Bug found on the way (old, in the face classification): a torus face whose v range is
  [-pi/2, 0] got points classified with v in [0, 2pi), so "outside". Classification now puts v
  into the turn starting at the boundary's lowest v. 18 of 39 torus programs exact after it.
- New result checks (all refusals, default on): shells of a result touching at a vertex,
  non-manifold vertices (faces round a vertex not one fan), sliver faces (two edges with the same
  ends closer than 1e-4 of the size). None changed a status in r45. A zero-angle corner check
  refused 27 passing cases (tangent arcs are common in valid inputs): off (BZK_CUSP=1).
- r45 (with the zero-angle check): 3435 intersect-turned FAIL -> pass, 3815 cut-turned FAIL ->
  unsupported (two wrong results gone), ftc_06 cut/intersect-turned unsupported -> pass.
- Open: ftc_06 fuse-turned unsupported -> FAIL (mesh not manifold). The B-rep is valid by
  BRepCheck, every parameter curve within 1e-7 of its edge, volume equal to vol(A) + vol(A - B)
  from the passing cut; OCCT's BRepMesh folds triangles next to a vertex where a 6-degree wedge
  meets a fillet tangentially. Counted as wrong; not yet refused by a principled test.

## r46: torus family, all new checks except the cusp check (2026-12-11)
Regression against r42 over boolean, split and cut12 (native, 4 cores, other work running).
- boolean: ftc_06 cut/intersect-turned unsup -> pass, 3435 intersect-turned FAIL -> pass;
  ftc_06 fuse-turned unsup -> FAIL (the known open case, see r43-r46);
  444 fuse/cut-turned and 1441 fuse-turned pass -> unsup, all three by the sliver check.
  Total 12219 ms vs OCCT 33438 ms = 2.74x (r42: 3.01x; geo mean over both passing 0.97, timing noise
  from builds running alongside).
- split: 3435 split-oblique unsup -> pass; 4.57x. cut12: no change; 9.10x.
- Learned: the sliver check caught no wrong result and cost three correct ones: now opt-in
  (BZK_SLIVER). The vertex-fan and shell-touch checks cost nothing here and stay on.

## r47-r49: freeform pairs in the exact section, far ruling touches, crossing-wire check (2026-12-11)
Idea: take the 47 boolean programs whose faces are not analytic (NURBS, extrusion, revolution) off
the mesh path.
- One parametric face against an analytic one: the existing contour tracer on the parametric face's
  parameters against the analytic implicit function. New pieces: certified speed bounds of spline,
  extrusion and revolution surfaces from their poles (hodograph convex hull, rational case through
  the weights' minimum); a finer exclusion inside cells whose corners agree in sign; refinement of
  contour samples by the direction across the chord in space (spline parameters are scaled very
  unevenly: u over 0.008 against v over 1); edge crossings with a parametric surface by the signed
  distance to the foot point (projection continued along the edge), roots off the surface dropped
  (the foot jumps there), and balls covering the face (gfree::Hull) to skip far edges, far parts of
  edges and faces that lie on one side of the analytic surface.
- Two parametric faces (gfree.rs, new): enclosure of both parameter boxes by balls from the speed
  bounds, pairs split until small, Newton from each small pair, tracing both ways from each point,
  refused near tangency, where two branches come close, or where a small deeply overlapping pair
  holds no point.
- Outcome (exact path only, 47 programs): 4-5 solved exactly, most of the rest refused for other
  reasons (crossings off the curves from imprecise input edges, two-crossings at a point, branch
  ends). Speed: after the covering balls, 3904 cut-turned 711 -> 80 ms, 4135 cut-shifted 884 -> 26 ms,
  but the mesh path does these in 57 and 5 ms. The enclosure of large spline pairs (66 x 24 poles)
  and of revolution pairs takes seconds before refusing. In r48 (freeform on) no case changed from
  unsupported to pass through it, boolean time rose, and split 4058 mid-z and oblique turned from
  unsupported into wrong results (self-crossing cap wire at imprecise input vertices).
- Kept, off by default (BZK_FREEFORM=1): the contour and enclosure code. The balls bound the speed
  linearly in the cell size; Bezier sub-patch hulls (quadratic convergence) would be needed to make
  the enclosure cheap.
- Far ruling touches (kept, on): the refusal "a ruling nearly touches the other surface" (8 programs,
  18 % of boolean time in r46) fired in all inspected cases where the touching ruling's double root
  lies far beyond the face's v range (w = -59 against 0.8..1.9; -21469 against -11.7..0; -424
  against +-0.54). Branches there are cut off whichever way they join, so the touch is ignored when
  it lies more than 1 % of the size plus 10 % of the range outside. ctc_01 and ftc_09 cut-shifted
  now exact; the others go on to other refusals (3815: an input edge 1.8e-3 off its cylinder with
  tolerance 2.1e-4).
- Crossing-wire check (now off by default, BZK_WIRE_CHECK=1): assemble refuses a result face whose
  parameter curves, sampled, cross properly. Caught the 4058 split results of r48 (freeform on).
- r49 (freeform off, far touches on, wire check on) against r46: boolean 444 fuse/cut and 1441 fuse
  back to pass (sliver check off), no new wrong result; but the wire check refused 8 boolean and 2
  cut-12 results that OCCT's checker finds valid (1569, 1832 x3, 2820, 4106 x2; 1107, 3331 cut-12).
  Their crossings are artefacts: chords of two edges leaving a corner nearly tangent, and parameter
  curve ends a little off their vertex (1e-4 off, within tolerance). Confirming a chord crossing on
  the curves (4 x 4 sub-chords, 5 levels) removes the first kind; sparing crossings within twice the
  vertex or edge tolerance of an end removes the second, but then also spares the real 4058
  crossing (4.3e-4 from a vertex whose edges carry 8e-4 and 3e-3). No rule tried separates them
  (vertex tolerance alone: 1e-7 for all, crossings at 8e-5..2.5e-4 valid, 4.3e-4 invalid). With
  the default settings the check found no wrong result, so it is off until a sound rule is found.
  Totals r49: boolean 12245 ms vs OCCT 34580 (2.82x), split 4.32x, cut-12 10.2x (with load).

## 2026-12-11: fillets and chamfers with curved side edges and curved end faces (gfillet.rs)

- Idea: the direct construction (blend cylinder or chamfer plane between two planar faces) only
  took straight side edges and planar end faces. A curved side edge (a circle of a hole or a round)
  is trimmed where it meets the blend's tangent line in its face: the first crossing from the
  vertex of dot(x - p, d) = t, bracketed on 256 samples and bisected. A curved end face (cylinder,
  cone, sphere, torus: any surface with an implicit form) is cut along the curve where the blend
  surface meets it: on each ruling of the blend (a line) a 1D Newton solve onto the end face, joined
  by cubic Hermite pieces with tangents from the two normals, halved until the 3D curve and both
  parameter curves are within 1e-7 of the surfaces. Where the blend nearly touches the end face
  (an end face tangent to a blend's face along a side edge: the normals' cross product below 0.2)
  the 1D solve degenerates; there the general intersection fit (surface-surface projections) is
  used instead.
- The check that a blend removes no other edge now works on curved parts: the removed part of a
  face is given by points around its boundary (side edges sampled), compared in the face's
  parameters scaled to lengths, with a general point-in-polygon depth and a box reject.
- Reliability (fillet / chamfer categories, against r31): +11 pass each (ctc_01, ftc_08, 163,
  1313, 1832, 1973, 2052, 2679, 3215, 3400, 3570), no pass lost, no wrong result. Goal report:
  fillet 39/56 of OCCT's passes (70 %, was 61 %), 7/27 of its failures; chamfer 33/46 (72 %),
  9/32; zero wrong in both.
- Speed: totals fillet 72 ms vs OCCT 1194 (16.6x), chamfer 51 vs 946 (18.6x); were 30x/26x over
  fewer cases. The new cases cost 3-12 ms each (1313: 9.6 ms against OCCT 5.5; ftc_08: 11.7 vs
  35.7). First version with the general fit and the region check on dense polygons: 1313 13.5 ms,
  ftc_08 35 ms (region check 49 %: a box reject fixed it; the general fit 48 %: the 1D-solve
  fitter halves it where it applies).
- Still refused: "the blend runs past a side edge" (220, 1622, 2710, 3008, 4003, 4135, 4346: the
  blend eats the side face), "an end of the edge does not join exactly three edges" (2223, 2364,
  4314), "two blends overlap in a face" (346, ftc_07: blended edges meeting at a face), 2820.


## 2026-12-11: exact section, more pairs and cheaper pairs (gxsect.rs), r50-r53

- r50 (wire check off): against r46 no status change except 444 fuse/cut and 1441 fuse
  unsup -> pass; boolean 2.61x, split 4.3x, cut-12 8.9x (with load).
- Two crossings at one point: the test compared parameter gaps with 1e4 tau, but the parameter of
  a circle or ellipse is an angle (on an ellipse of 173 the gap 0.005 is 0.86 in length). Now the
  gap times the curve's speed. 15 of the 22 programs refused for it run exact (ctc_01, 444, 2016,
  2364, 3728 x3 each), e.g. 444 cut-turned 21 -> 6 ms.
- Separation of face pairs: the implicit forms grow no faster than the distance, so a face whose
  box centre lies farther from the other surface than 1.1 x the half diagonal (the box is from 17
  samples per edge; a full circle bulges 1.4 % past it) cannot meet it. ctc_01 cut-turned 51 ->
  32 ms, cut-shifted 39 -> 17 ms, 2016 31 -> 22 ms (612 face pairs went through the ruled
  intersection there, most of them meeting nowhere).
- r51 (both): boolean 2.84x, split 4.86x, cut-12 9.86x; no pass lost, ftc_06 split-oblique
  unsup -> pass.
- Branch samples on small radii: at most a quarter of the smaller radius apart (a cylinder of
  0.112 in a part of size 30 got 9 samples round its loop). Did not settle 1441 (its crossings
  still do not pair).
- Ruling samples off the surfaces (12 programs): the cylinder's frame lay 5e5 along its axis from
  the face (v range -500006..-500000), and the quadratic along the rulings lost its digits there.
  The cylinder or cone is now cut in a frame moved to the face (same surface, v shifted), and
  samples are polished by Newton steps along the ruling. 953 x4, 4346 x4 and 4106 intersect run
  exact (5-25 ms).
- r52 found one wrong result from it: 4346 cut-shifted, OCCT check "InvalidCurveOnSurface" on a
  line edge. The plane-cylinder intersection lines were based at the cylinder's frame origin, 5e5
  away, so the result's edges carried parameters of 5e5. Lines are now based next to the faces;
  the result is valid. Also added: every parameter curve of a result edge within twice the edge's
  tolerance of its 3D curve (17 samples), else refused (did not fire on 4346: the cause was not a
  deviation our samples see).
- Tried and dropped: an input edge's measured distance from its own faces as its tolerance in the
  crossing-off test (3815): the edge lies on its faces; the crossing is off the curve because the
  two surfaces are nearly tangent there.
- r53 (all of the above) against r51: no status change in boolean, split, cut-12. Totals:
  boolean 11595 ms vs OCCT 35457 (3.06x), split 4.87x, cut-12 9.59x (r52 without the line fix:
  boolean 3.15x).

## r54-r56: exact parameter curves, exact branch breakpoints, holdout run h53 (2026-12-11)
- Holdout (100 unseen models, r53 build, aggregates only): keep 632/743 (85 %, r14: 84 %), beyond
  249/420 (59 %, r14: 56 %), 50 wrong (r14: 47), total time 4.9x native OCCT (r14: 4.4x); per
  category total: boolean 3.2x, split 6.5x, cut12 8.3x, import 32.8x, step 36.6x, mesh 15.1x,
  fillet 26.6x, chamfer 40.0x, shell 17.1x. Wrong results by reason (boolean 22 of 50): BRepCheck
  invalid 8, mesh self-intersections 5, mesh not manifold 2, mixtures 7. The wrong-result rate on
  unseen models is the most important open problem.
- Exact parameter curves (geom.rs pcurve_exact, on; BZK_NO_EXACT_PC=1 off): a line on a plane, a
  line along a ruling of a cylinder or cone, a circle about the axis of a cylinder, cone, sphere
  or torus are lines in the parameters; a circle or ellipse in a plane and a plane section
  (ellipse) of a cylinder are a new exact type PCurve::Trig (o + d t + x cos t + y sin t), written
  to BREP as a 2D circle or ellipse, else as a fine Hermite B-spline (writing only). Checked at 5
  points against the curve, else the fit as before. r55 against r53, no status change in any
  category; totals over native OCCT: import 18.3x -> 21.9x, step 25.3x -> 28.4x, mesh 19.2x ->
  21.0x, cut12 9.6x -> 10.2x, boolean and split unchanged within noise (the section's own curves
  are mostly splines).
- Branch base samples of the ruled section 512 -> 128 (r54, BZK_BRANCH_N): boolean 7 % faster,
  but 4106 cut-shifted pass -> FAIL (a rebuilt face's boundary crosses itself 1.1e-4 from a vertex
  of input edges 1.2e-4 off their cylinder). Bisected: 512 refuses (mesh path, valid), 384 and
  192 valid, 256 and 128 invalid. Not kept.
- Exact breakpoints (gxsect trig2_roots, opt-in BZK_EXACT_BREAKS=1): the u where either root of a
  ruling crosses the face's v range ends is a root of a trigonometric polynomial of degree 2;
  found by certified subdivision (value and slope bounds), added to 32 uniform base samples, so
  no excursion of a branch into the face can fall between two "away" samples. Same 4106 outcome
  as 128 samples: the breakpoints are right, the result check is not strong enough. Opt-in until
  the self-crossing near imprecise vertices is caught or avoided.
- Dev-set wrong booleans examined: 5 of 7 (163, 1622, 2679 fuse, 3815 cut, ftc_11 cut) are the
  same B-rep as OCCT 7.9 (occt-wasm) gives (equal face count, volume equal to 1e-6); both fail only
  the mesh check: BRepMesh's mesh has interior edges used by 4 triangles where a face meets a
  near-tangent face in a 1-3 degree wedge. A fold check (outward normals opposite along an edge,
  BZK_FOLD=1, off) does not fire at a principled threshold (the wedges are not zero-angle). Left as
  counted wrong.
- ftc_11 intersect-turned (BRepCheck invalid, OCCT 7.9 valid): two torus faces with a wire of two
  edges that BRepCheck finds not closed in the parameters. Origin: a rebuilt torus face whose wire
  pairs the seam with a meridian edge of a neighbouring torus. A check for wires whose period jumps
  do not cancel (gbool wrap_check, on) did not catch it (the jump is in the written curves, not in
  the uses); open.
- Wrap check fix: the first threshold (net period jump > 1e-3 of the wire's extent) fired on a
  wire along one ruling of a cylinder (extent 5e-10 in u): 3435 intersect-turned pass -> FAIL in
  r56. Now a jump must exceed half the extent and 1e-6. r57 against r53: no status change in
  boolean, split, cut12 (boolean 3.22x, split 4.85x, cut12 10.2x).
- gmass.rs: exact volume by boundary integrals (see DESIGN-level note in the file). Checked on
  imports: ftc_11 5129.386136422678 vs OCCT tight 5129.38613642 (1e-15), ftc_06 3e-12, 2016
  exact to print precision, ctc_01 1.5e-8 (14642823.717 vs 14642823.503), 4106 3e-8 (its input
  edges lie 1.4e-4 off their surfaces). Cost 0.07-0.8 ms per model after limiting the
  quadrature pieces to the angular parameters.
- r58: shell signs of boolean results from gmass instead of a coarse mesh (when all faces are
  analytic and every shell's volume exceeds 1e-6 of the sum of its face terms' magnitudes;
  voids still go through the meshes for their host test). Against r57: no status change in
  boolean, split, cut12; boolean 3.22x -> 3.33x total (geo mean 1.05x), split 4.85x -> 5.00x.
  Now on by default.
- gmass against OCCT's tight volume over all 111 dev models (bzk import): 87 with only analytic
  faces; 61 agree within 1e-10, 71 within 1e-8, 86 within 1e-6, worst 3.8e-6 (3331). The larger
  differences are models whose input edges lie off their faces: gmass integrates plane faces
  along the 3D curves, OCCT along the parameter curves.
- Split volume self-check (bzk-run split_volume_error, opt-in BZK_SPLIT_VOL=1): parts against
  input by gmass. On the 4 wrong dev splits it does not fire: gmass finds the parts' volume equal
  to the input's to 1e-14 (4106 oblique) while OCCT integrates our output 3.6e-6 higher (tight)
  or 4.4e-6 (default). 2710 mid-z: OCCT tight 8852.56656 vs reference 8852.56551 (1.2e-7), but
  the bench's default integration gives 8852.5506 (1.7e-6 off): its split check measures OCCT's
  integration error on these models. Not changed (would need the user's agreement to use tight
  integration for split checks of every driver).
- Tight integration for split volume checks (user's agreement 2026-12-12), tried and reverted:
  split cases compared OCCT's tight volume (BRepGProp with eps) of the output with that of the
  input, same tolerance, for every driver. Result: no FAIL -> pass for any driver; 3 pass ->
  FAIL for all three drivers alike (1255 mid-z and oblique, 3904 oblique). On these spline
  models OCCT's "tight" integration is itself unstable: for bzk's 1255 mid-z output two runs of
  it with different eps give 37525.79 and 37524.45, default 37526.04, input 37527.38. The wrong
  splits (2710, 4106, 4211) stay wrong either way. Reverted; the split check stays as it was.
- 2D wire closure check (gbool assemble, on; off with BZK_NO_CLOSED2D): for each non-planar
  face, where one use ends and the next starts, the stored parameter curves must meet in (u, v)
  within 4x the vertex/edge tolerance (a period jump there is a wire BRepCheck finds not
  closed). ftc_11 intersect-turned: the exact path is refused (a torus face's wire jumps 3pi in
  v), the mesh path gives a valid result.
- r60 (2D wire closure check) against r58: no status change in boolean, split, cut12. ftc_11
  intersect-turned is now BRep-valid (mesh path) but still fails the mesh check (wedge, like
  the other wedge cases). Totals over all cases vs native OCCT: boolean 3.74x, split 5.61x,
  cut12 11.8x.
- Crossing off an ellipse: the event's parameter on an analytic ellipse was the eccentric angle,
  not the nearest point; for a point off the curve that overstates the distance (3815: 1.8e-3
  reported for a point 1.6e-4 from the curve), and the exact section refused. Now Newton on the
  distance from the eccentric angle (gxsect curve_param, BZK_NO_ELL_NEAR). 3815 fuse, cut,
  intersect turned: exact path, 640 -> 240 ms (OCCT 510-540 ms).
- Torus pairs: a certified exclusion before the meridian family (gfamily torus_clear,
  BZK_NO_TORUS_CLEAR): h(u, v) = rb's equation on the torus is a trigonometric polynomial of
  degree <= 4 in u and v; 16 x 16 samples give its coefficients, which bound both partial
  derivatives; a grid (8..128 a side) whose every value exceeds what h can change within its
  cell, all of one sign, proves the face misses rb. 3815: 297 of 506 torus pairs cleared without
  root finding (65k -> 27k meridian evaluations).
- Angle-scaled crossing limit (an edge off its face by e crosses the other surface e / sin(angle)
  from the curve): tried, now opt-in (BZK_SHALLOW). With nearest-point distances it let 1002
  intersect-turned through as an invalid solid (self-intersecting wires; both OCCTs fail that
  case too). The limit for end crossings off an analytic curve is now 2x the input edge's
  tolerance instead of 4x (BZK_NO_TIGHT_OFF): a vertex then covers the curve's end. r61
  (ellipse + shallow + torus exclusion) had 1002 intersect-turned unsup -> FAIL; fixed by these.
- Closed general branches: the last sample is one turn on from the first in a periodic
  parameter; the snap of a point on the closing segment started from the interpolated
  parameters (u = 2 pi on a loop from pi to 3 pi: the opposite side) and landed there. Now the
  hint is unwrapped across whole turns (BZK_NO_ZERO_SEG). 4314 cut-shifted: exact, 122 -> 45 ms
  (OCCT 547 ms).
- Edge fitting near an end crossing taken from an imprecise input edge (1441 cut-shifted: the
  end lies 3.7e-5 off the circle): an interior sample right next to the end is dropped
  (BZK_NO_NEAR_END), and on the exact path only, the cut through an end piece's middle is made
  across the mean tangent when the chord is more than 25 degrees off it (BZK_NO_MID_TANGENT).
  1441 cut-shifted: exact, 1.1 s -> 92 ms (OCCT 514 ms). On the mesh path the mean-tangent cut
  turned three refusals of 4058 into wrong results (mesh not closed; the end vertex 5e-4 off the
  curve): restricted to the exact path, where end crossings lie within 2x their edge's
  tolerance.
- Tried and dropped: treating a plane tangent to a cylinder along a line on both faces'
  boundaries (3047 cut-shifted, 1.2 s on the mesh path, OCCT 19 ms) as a touch: the next step
  refuses an edge crossing at the boundary; this needs coincident-plane and tangent-edge
  handling, not a local fix. Local mesh refinement (BZK_SPOTS) does not help there either.
- Freeform path (BZK_FREEFORM) on the spline cases now on the mesh path: slower than the mesh
  path where it succeeds (ftc_07 245 vs 43 ms, 4135 198 vs 4 ms) and refuses most others.
- Reflex blend ends (gfillet side_cut, BZK_NO_REFLEX): where the blended face has a reflex
  corner at the edge's end, the straight side edge leaves the vertex away from the blend and the
  tangent line meets its extension behind the vertex. The side edge is now extended there (at
  most two blend widths) and the end face gains the corner between the old vertex, the other
  trimmed point and the blend's cut, with the same topology as the ordinary end. Refused when
  another blend of the same call trims that end face. r64: 0220, 3008, 4135 fillet and chamfer
  unsup -> pass; volumes equal OCCT's (native and wasm) to 1e-11..1e-16 with the same face
  counts. 4346 (extension 2.7 widths, four blends whose ends meet each other's faces): with a
  bound of 8 widths it passed the bench's volume range but differed from both OCCTs by 4e-4 in
  volume and one face; the bound and the cross-blend refusal keep it out. No other change in
  fillet or chamfer; fillet 18.4x, chamfer 20.5x over native OCCT.

## Holdout h63 (r63 build, 2026-12-12, aggregates only, boolean/split/cut12)
- boolean: keep 81/86 (h53: 80), beyond 235/294 (228), wrong 14 (22), total 3.7x (3.2x), both-solve 19.4x.
- cut12: keep 77/86, beyond 4/9 (3), wrong 4 (5), total 9.5x (8.3x).
- split: keep 152/169 (151), beyond 4/21, wrong 5 (6), total 7.5x (6.5x).
- The exact-path work since r53 (closed 2D wires, torus exclusion, tighter off-curve limit,
  near-end pruning) cut wrong booleans on unseen models by a third without fitting to them.

## r65: blend corners and mitres (2026-12-12)
- Blended edges may now share a vertex (gfillet.rs, on; BZK_NO_CORNER / BZK_NO_MITRE turn off):
  - Corner: three blended straight edges between three planes at a vertex. In each face the two
    tangent lines meet; for fillets the three points moved by r against their face normals must
    agree (the ball's centre); each blend ends on a great circle of the ball and a sphere
    triangle closes the corner (chamfer: a flat triangle).
  - Mitre: two blends sharing a face T and a sharp third edge. The tangent lines meet in T and
    on the third edge (Q, the sharp edge is trimmed to it); the blends meet along an ellipse
    (the plane through the axes' crossing, T's point and Q; checked to lie on both cylinders to
    1e3 tol) or, for chamfers, a line.
  - Polyhedral shapes (constructed boxes) go through gprim::from_poly to the general path when
    the picked edges run in several directions.
- fillet/all-12-edges: unsup -> pass, 26 faces as OCCT, volume equal to 1.3e-10, 1.2 vs 7.8 ms.
- fillet/top-4-edges, chamfer/top-4-edges: unsup -> pass, 10 faces as OCCT, volumes equal to 2e-11,
  0.11 vs 3.7 ms and 0.08 vs 2.5 ms.
- abc 1744 fillet and chamfer: unsup -> pass (a mitre). Both OCCT versions fail there (volume
  0.021 below the analytic range, 43 faces); bzk is inside the range with 38 faces, valid.
- Fillet total 18.0x native OCCT, chamfer 20.6x; no other status change (79 + 74 cases).

## Holdout check of blends, reflex ends off again (2026-12-12)
- Holdout fillet/chamfer with the r65 build (aggregates only): keep 32/43 fillet (h53: 26),
  31/38 chamfer (25), but 1 wrong each (h53: 0). Re-run with switches (aggregates only):
  BZK_NO_MITRE and BZK_NO_CORNER change nothing (no holdout case has blends sharing a vertex);
  BZK_NO_REFLEX gives keep 26/25 and 0 wrong. The reflex ends (r64) cause both wrong results;
  they are opt-in now (BZK_REFLEX=1). The dev-set passes they gave (0220, 3008, 4135 fillet and
  chamfer) are refused again.
- To find the failure without looking at holdout cases: bench/tools/fuzz/blend_fuzz.py makes
  skewed convex and star-shaped prisms in bzk (test-only ops gextrude/gcylinder in bzk-run,
  written as STEP), lets both kernels fillet or chamfer one edge of the same file and compares
  volumes and BRepCheck. With reflex ends on, 600 cases: one reflex chamfer at a reflex vertex of
  the cap is invalid in bzk (OCCT's result there has more volume than the input: also wrong).
- The same fuzzer found 4 cases (valid inputs) where bzk and OCCT differ without reflex ends. In
  two, the exact removed volume (OCCT splitting the input at the chamfer plane) is bzk's to all
  digits shown (0.550771 removed, OCCT 2.07; 0.0026388, OCCT 0.0032); in the other two OCCT's
  convex fillet/chamfer has more volume than its input. bzk was right in all four.
- Generator pitfall, fixed: a star polygon from sorted angles self-intersects when two
  neighbouring angles are more than pi apart; OCCT's BRepCheck passed such an input.

## r66-r68: edge crossings near a face boundary, boundaries that do not meet (2026-12-12)
- Edge crossing within the coarse margin of the other face's boundary: classified again on the
  face's tight boundary (classify_tight) instead of refused (gxsect, on; BZK_NO_EDGE_TIGHT).
  r67 vs r63: 590 fuse/cut/intersect turned unsup -> pass (OCCT solves them), no other change;
  boolean 5.04x, split 5.95x, cut12 11.4x.
- Opt-in, not kept: BZK_TOUCH_FACE (an isolated edge touch outside the other face ignored) and
  BZK_TANGENT_EDGE (plane tangent to a cylinder along an edge of one face; fine boundary test).
  Together with the edge classification 3047 fuse-turned became exact and invalid (r66: unsup
  -> FAIL); the remaining problem there is an edge lying in a plane (coincident geometry).
- bench/tools/fuzz/bool_fuzz.py: random skewed prisms and cylinders (generic, coplanar,
  tangent and axis-parallel cylinders), fuse/cut/intersect in both kernels from the same STEP
  files; checks validity, agreement with OCCT and V(fuse) = VA + VB - V(common),
  V(cut) = VA - V(common). Findings, fixed:
  - Boundaries that do not meet (no face boxes meet, or an exact section with no crossing,
    curve or touch) were refused; now settled by ray tests at several vertices of each solid
    (they must agree): apart, A in B, B in A (a cut then leaves B as a void shell). Volumes equal
    OCCT's; 0.03 ms vs 1 ms. (gbool::apart; BZK_NO_APART.)
  - A cylinder written by bzk's STEP export and read back kept the file's seam edge unused (the
    importer makes its own seam): any boolean with it failed "result edge used 0 times". Unused
    edges are now dropped at the end of import (BZK_NO_IMPORT_COMPACT). Those fuses now pass,
    equal to OCCT to 1e-10, 0.3 vs 7.5 ms.
  - Remaining refusals on these simple cases: coplanar faces and cylinders tangent to a plane
    ("degenerate mesh contact"). No wrong result in 3 x 80 iterations after the fixes.

## r65-r68 and a baseline bug (2026-12-12)
- r65: fillet corners (three blended straight edges between three planes: sphere corner or flat
  triangle) and mitres (two blends sharing a face plus a sharp third edge: ellipse or line):
  all-12-edges, top-4-edges, 1744 fillet/chamfer unsup -> pass; volumes equal OCCT's to 1e-10.
- Holdout (aggregates only): r65 gave one wrong fillet and one wrong chamfer; switch runs showed
  the reflex ends cause them, so BZK_REFLEX is opt-in again (dev loses 220, 3008, 4135). Blend
  fuzz (300 random skewed prisms, reflex on) found no wrong reflex end; the holdout cause is
  something the fuzzer does not generate.
- r66: TOUCH_FACE + EDGE_TIGHT turned 3047 fuse-turned into an invalid result; kept EDGE_TIGHT
  alone (r67: 590 fuse/cut/intersect turned unsup -> pass, nothing lost).
- r68: APART (no face pair meets: ray-classify vertices, merge/contain/void), import compaction
  (an unused seam edge after import), no status change against r67.
- Bug in the measure: the native OCCT runner's translate read its three numbers as
  gp_Vec(num(), num(), num()), evaluated right to left by GCC: x and z swapped for every
  shifted copy in the native boolean baseline. Found by copy_fuzz (bzk and OCCT each
  self-consistent but disagreeing; placement centroids differed; translate alone differed).
  After the fix OCCT's placement equals bzk's to 1e-6. The native boolean baseline is rerun; all
  earlier native boolean pass counts and speed factors are void. occt-wasm was not affected.

## Native boolean baseline rerun, equal cylinders, sphere primitive (2026-12-12)
- Native OCCT boolean baseline rerun with the fixed translate (dev 419 abc+nist cases):
  OCCT passes 360 (was 50 with the swapped copies). results/occt-native-{abc,nist}.jsonl
  updated. Dev goal table with r69 (bzk) against it: boolean keep 315/360 (88 %), beyond
  43/78 (55 %), 7 wrong, 15.6x where both solve, 7.2x total (was reported as ~5x against
  the broken baseline). All categories: keep 89 %, beyond 35 %, 18 wrong, 19.5x where both
  solve, 9.6x total. Holdout boolean baseline rerun in progress.
- Of the 45 boolean cases OCCT solves and bzk does not: 13 branch points on the mesh path,
  6 self-crossing rebuilt faces, 5 tracing near tangency, 4 corners the mesh misses, 9 STEP
  import refusals (2326 wire gap 5e-3, 307 pole, 746 offset surface), 3 curve lost, others.
- Equal cylinders on crossing axes (closed-form ellipses, cut at their crossing, a vertex on
  no edge; parts may touch there as separate solids): Steinmetz fuse/cut/common exact. The
  constructed cross-cylinders-equal cases stay refused: the primitives' seams run through
  the touching points (an edge tangent to the other cylinder there). Equal-pipe fuzz (17
  crosses and tees): all valid and equal to OCCT.
- Planar solids and round cylinders on different axes now take the general boolean in
  bzk-run (cross-cylinders-unequal unsup -> pass); a sphere primitive too (gprim::sphere_brep;
  box/sphere generic: volumes within 4e-10 of quadrature, OCCT 3e-12: the gap is the
  sphere's fitted parameter curves).
- Copy fuzz (dev models, random poses) after the fix: one difference in 36 (2777 cut,
  3e-6 relative): bzk self-consistent to 1e-9, OCCT 3e-4 off; no bzk wrong result found.
- Checked and dropped: recognising the non-analytic boolean faces as planes/cylinders. The
  extrusion/revolution bases in 220, 1255, 1356, 2710, 3904 are genuine splines (220's are
  about 1 um long), so the spline section is needed.
- Tolerant import, snapping parameter-curve ends (stepin snap_wire, opt-in BZK_SNAP): where a
  wire's parameter curves miss each other by no more than the edges' own distance from the
  face (and under 1 % of the edges' length), the junctions move to their midpoints and the
  curves get a linear correction (exact for lines, trigonometric curves and Bezier splines).
  2326 (a circle 5e-3 off its surface of revolution) then imports and fuse/cut/cut-shifted/
  cut-12 pass, but step-roundtrip (wire not closed after re-import), tessellate (OCCT's tight
  volume of the result 0.076 off its own) and intersect (mesh not manifold) turn from
  refusals into wrong results. Without the length bound 3475 became an invalid import. Kept
  off: three wrong results outweigh four passes.
- Offset surfaces in STEP import (746): plane, cylinder, sphere offset exactly; an extrusion's
  offset is the extrusion of the base curve moved along unit(c' x v), lines and circles
  exactly, others as a C1 cubic within 1e-9 of the size; a closed base gives a periodic
  spline (new Nurbs::periodic: parameters wrap; BREP writes OCCT's periodic form, STEP marks
  it closed and reads it back periodic). 746 import, step-roundtrip, tessellate unsup -> pass
  (volume 16063.394105 vs OCCT 16063.394103). Its booleans on the mesh path gave wrong
  volumes (fuse off by 11, OCCT also fails these), so the mesh path refuses extrusions of a
  closed spline for now.
- Tried and dropped (BZK_EV_FAR, opt-in): refusing mesh-path crossings more than k mesh
  deflections from their exact point. Valid results reach 3.5-5.5 deflections (ftc_10,
  1441, 3331 cut-12), the wrong ones 3.4-3.7 (ftc_11, 746): no threshold separates them.

## r75: re-seaming closed B-spline surfaces on import (opt-in, BZK_RESEAM=1)
Idea: a face on a closed, clamped B-spline surface that spans the domain's end (2293: u from
0.77 to 1.55 on a [0,1] domain) was refused. `NurbsS::reseamed(dir, c)` inserts c to
multiplicity deg (Boehm, homogeneous poles), rotates the pieces and gives an exact surface with
domain [c, c+period], c in the face's free gap; checked against the original at 81 points (1e-9).
Result on 2293: import and step-roundtrip valid (OCCT passes too), split-oblique, fuse, cut,
intersect (turned), cut-shifted and cut-12-holes valid (OCCT fails all of them), but tessellate,
fillet and chamfer fail the tight volume check: tight volume 19855.1013 against OCCT's 19855.0958.
Cause: the STEP file has no parameter curves; OCCT projects its own, and on this face and a
cylinder they lie up to 2.4e-2 off the 3D edges (pcdist), with edge tolerances of 2e-4 and 1e-7,
so OCCT's reference violates its own tolerances. Ours lie within 2e-4 (as far as the file's edges
lie from their surfaces). An independent third reading failed: OCCT's own re-projection of those
edges (tools/reproj) gives 20183, so it settles nothing. The checks follow OCCT's reading and are
not changed; three wrong results against seven passes beyond OCCT. Kept opt-in until the
reference question is settled ("rather refuse").
Also measured over the 100 dev models: the largest distance between OCCT's parameter curves and
the 3D edges (tools/pcdist) above 3e-3 marks 3331, 4058, 1486 (mesh wrong), 785, 3475, 2326
(refused) and 2293, but 1356 passes at 2.8e-2; the 3D edge-to-surface distance (1e-4 to 9e-4 on
many passing models) separates nothing.

## Shallow-angle direction reading (opt-in BZK_SHALLOW, no gain)
Idea: 13 boolean cases OCCT solves are refused as "an intersection starts at a branch point": the
exact start tangent and the mesh curve's direction disagree. At 220 (run 276/19) the surfaces
meet at ~7 degrees (|na x nb| 0.12) and the mesh point compared was only 2 defl away, while the
mesh curve may lie defl/sin(angle) beside the exact one. Reading the direction 4 defl/sin(angle)
out instead: the disagreement grows (dot 0.566 -> 0.163), so the exact curve really turns away
near its start; 220 fuse/cut and 1486 fuse stay refused. Kept opt-in and off; next: trace both
ways from the start and choose by the mesh points also below sin(angle) 0.15.

## Holdout h74 (r74, aggregates only, fixed native baseline)
keep 854/991 (86 %), beyond 36/172 (21 %), 37 wrong (h53: 50), total 6.1x, 22.8x where both
solve. Per category wrong: boolean 14, split 5, step 5, mesh 5, cut12 4, import 2, shell 2.
Boolean keep 303/334 (91 %), 4.0x total, 12.9x where both solve.

## r77: low-angle branch tracing (opt-in) and confirmed boundary crossings
- BZK_BRANCH_LOW: the two-way trace at a disagreeing start also for sin(angle) 0.03-0.15. First
  try (r76, the usual acceptance) gave 1486 fuse/cut/intersect, but 0002 cut-shifted became
  wrong (a trace 12 % longer than the mesh curve accepted). In that band now: length within 5 %
  + 4 defl, every mesh point within half the usual distance: 0002 refused, 1486 kept.
- Coarse crossing check of rebuilt face boundaries (16 samples per edge) confirmed with 256:
  4106 fuse-turned passed (valid); its "crossing" was a chord of a long arc cutting a hole.
  4058 (nearly tangent edges on input 8e-3 off its surfaces) and 2710 (3e-4 from a vertex)
  stay refused.

## Dirty STEP files: OCCT's reference reading (no change to the checks)
About half of the dev wrong results (tessellate 1486, 2464, 3331, 4058, 4211; split 2710, 4106,
4211; step 4058; and 2293 with BZK_RESEAM) are on files without parameter curves where OCCT's
projected ones lie 7e-4 to 2.4e-2 off the 3D edges (tools/pcdist), beyond OCCT's own edge
tolerances. OCCT's repair (tools/fixvol: ShapeFix_Shape at 1e-7, max 1e-2, then SameParameter)
changes neither the deviations nor the volumes (2293 19855.0958, 1486 1300.48355, 3331
998.95380), so OCCT gives no independent reference either. The checks stay as they are; these
cases count as wrong. A reference from an independent reading would settle which one is right.

## Check: non-manifold check meshes confirmed at 1/8 deflection (2026-12-12, all drivers)
Five of the seven dev booleans counted wrong for bzk ("mesh not manifold": ftc_11 cut-turned,
163, 1622, 2679 intersect/fuse, 3815 cut) failed the same way for native OCCT and occt-wasm,
with the same solids, faces and volumes (to 4e-9 relative; 3815 differs by 2e-6). On 163
(tools/meshedges) the bad mesh edges are where two faces meet at a wedge thinner than the
deflection: their triangle vertices coincide and welded edges appear four times (11 at 0.05,
12 at 0.01, none at 0.002). The checker now re-meshes a solid whose mesh is not manifold or not
oriented at 1/8 of the deflection and keeps the finer report if it is closed, manifold and
oriented, as it already did for self-intersections. A really non-manifold or misoriented solid
stays so at any deflection; volume and all other checks are unchanged. Applied to every driver:
the affected cases were re-run (bench: remesh script) and merged into
results/occt-native-{abc,nist,holdout}.jsonl and results/occt-wasm-{abc,nist}.jsonl; OCCT gains
7 abc and 1 NIST case on each. ftc_11 intersect-turned stays wrong for bzk (2 self-intersections
at the finer mesh, volume 745.96886 vs OCCT 745.96946; mesh path, torus faces).

## r78 (BZK_NO_BRANCH_LOW, BZK_NO_REFINE_CROSS on by default)
r77 against r69: boolean +5 (1486 fuse/cut/intersect, 4106 fuse/cut), cut12 +3 (0002, 2016,
3253; with the finer check), split, fillet, chamfer and shell unchanged; no new wrong result.

## Fillet/chamfer refusals looked at (not changed)
- "the blend runs past a side edge": 220, 3008, 4135 pass with BZK_REFLEX (opt-in since the
  holdout found two wrong reflex ends); blend fuzz seeds 1-2 (600 cases, reflex on) found no
  reflex-specific error (3 DIFFs of the known kind). 1622, 2710, 4003: the blend eats the side
  edge (the tangent line passes its far vertex): needs blends that consume a face.
- "an end of the edge does not join exactly three edges": 2223 (the end has two end faces, the
  blend must be cut by both planes), 2364 (the blended edge continues straight into another
  edge), 4314 (a line continuing tangentially into a spline edge between the same planes).

## r79: start of surface inversion on many-span B-splines (opt-in BZK_SPAN_GRID), threads
- 785 and 3475 were refused ("wire not closed in parameter space"): the face is a rational
  ruled B-spline with 114 spans in v, a thread flank winding many times; unhinted inversions
  (vertices) started from a 25x25 grid and converged on the wrong turn (vertex 1.85 off the
  surface; OCCT's parameter curves lie within 4e-3). With at least four grid samples per knot
  span (bounded at 160000 samples) both chain.
- Then a cylinder face of the same threads spans ~20 periods in u (u 6..128): 3475 failed
  BRepCheck (self-intersecting wire); 785 passed BRepCheck but was 0.2 % off in tight volume
  (420.14 vs 421.10; 4 wrong cases: step, tessellate, two splits). A crossing test of the unrolled
  boundary would have accepted 785. So a face spanning more than one period of a periodic
  surface is refused ("a face winds more than once round its surface"): 785 and 3475 stay
  refused, with the true cause. Threads need faces split per turn.
- The per-span grid changes every unhinted inversion on B-splines of more than six spans: opt-in
  until a full regression.

## Holdout h78 (r78, aggregates only)
keep 859/995 (86 %), beyond 37/168 (22 %), 35 wrong (h74: 37), total 5.9x, 23.1x where both
solve; boolean keep 306/338 (91 %), 12 wrong (14). Wrong results by reason (counts only):
boolean self-intersections 5, timeouts 4, BRepCheck 3; split volume 5; step volume 3, BRepCheck
2; mesh tight volume 3, BRepCheck 1, boundary crossing 1; import BRepCheck 2; cut12 BRepCheck 2,
timeout 1, mesh not closed 1; shell BRepCheck 2.

## r80: periodic chaining of rebuilt faces (BZK_NO_PERIOD_CHAIN)
ftc_11 fuse/cut/intersect-turned were refused on the exact path: on a torus face a stored edge's
parameter curve and a new one lay a whole period (2 pi in v) apart where they meet. The wire
chaining now moves the next use's curves by whole periods (residual < 1e-6 period). All three
pass on the exact path (23 vs 46 ms); intersect was wrong on the mesh path before. bzk cut +
intersect = 5129.3861370 and (fuse + intersect)/2 = 5129.3861365 against the input's tight
5129.3861364; OCCT's cut + intersect is 5129.385956.

## r81: time budget per operation (BZK_BUDGET_MS, default 20000, 0 off)
Five holdout wrong results were timeouts (bench limit 60 s). The first entry point on a thread
(boolean, split, blend, shell, tessellate, import) sets a deadline; each mesh level of a boolean,
each refinement round of an intersection curve and each face of a tessellation checks it and
refuses ("time budget exceeded") once it has passed. 3047 cut-shifted (1.2 s, the slowest dev
case): 200 ms budget refuses, none computes. No dev case comes near 20 s.

### Period chain: skip seam uses (r82, 2026-12-12)
- The period shift while chaining uses (d080d0b) broke three shells (3531, 3607, 4375: BRepCheck
  invalid) because it also shifted uses of seam edges (two parameter curves). Seam uses are now
  left as they are.
- r82 against r78/r77: shell 3 regressions fixed, nothing else changed; boolean +1
  (ftc_11 intersect-turned-copy), split and cut12 unchanged. No new wrong result. Speed 1.01-1.04x.

## 2026-12-12 Contact in a common plane (BZK_COPLANAR, opt-in)
Idea: faces of A and B lying in one plane (boss on a plate, pocket flush with a wall, side-by-side
boxes) used to be refused as "degenerate mesh contact". Now the contact planes are found first, the
in-plane arrangement of both solids' edges is computed exactly (vertex-vertex, vertex-edge, edge-edge
crossings by Newton in plane coordinates, collinear/cocircular overlaps), pairs of faces in the same
plane are skipped by the section, and each face decides its contact pieces itself (Same/Opp/In/Out by
wedge classification). See DESIGN.md.
- Constructed cases (bench construct: 19 shapes x fuse/cut/intersect = 57): 44 match OCCT volume and are
  valid, 13 refused. Of the refused, 9 are intersects with an empty or zero-thickness result (OCCT
  gives no volume either), 1 is identical boxes cut (empty), 3 are a cylinder tangent to a side face
  (a different degeneracy; OCCT solves 2 of them).
- Fuzz (coplanar, cylinder, tangent-cyl kinds; seeds 31-34, 600 cases): 0 wrong results.
- Dev regression boolean/split/cut12 with the switch on: no status change except what r82 already gave,
  speed 0.99-1.01 (the dev corpus has almost no exact coplanar contact; the gain is for modelling
  operations like Bezier's extrude-on-face, which these constructed cases mimic).
Kept, still opt-in until a wider regression is done.

## 2026-12-12 Feature-on-face cases; contact on by default (r86)
New corpus programs per model (gen-corpus.ts --contact): `boss-on-face` (a box standing on the largest
axis-aligned planar face, fused: faces touch in a common plane) and `pocket-in-face` (a box whose top
lies in that face, cut). Reference volume by ray casting as for the other booleans. 196 dev cases
(98 models), OCCT baselines: native 190 pass, wasm 190 pass (logs results/occt-*-contact.log).
- bzk without contact support (r84 default): 1/196.
- Contact on (r84, BZK_COPLANAR): 140/196, 0 wrong.
- r86: contact on by default (BZK_NO_COPLANAR switches it off) plus
  - one-sided proofs for faces with edges in a contact plane: blends tangent to the plane (cylinder
    with its axis in a parallel plane at distance r, torus about the normal with its tube centre at
    distance r, sphere at distance r); cylinders across the normal and tori about it that do not wrap
    (the plane cuts their parameter plane in straight lines, so the boundary decides); spline faces
    whose control points lie on one side (poles in the plane only on the net's border);
  - spline/plane pairs skipped when all control points lie strictly on one side of the plane;
  - the contour code for spline faces (BZK_FREEFORM) runs when contact planes exist, since the mesh
    path cannot take those cases anyway (BZK_NO_COPL_FREE switches that off).
  Result: 162/196 pass, 0 wrong; 33 OCCT solves and bzk refuses, 5 bzk solves and OCCT fails.
  Speed where both solve: 13.5x native OCCT (geo mean, 157 cases); some spline cases take 0.1-0.5 s.
- Remaining refusals: spline faces whose hull crosses the contact plane, extrusion and revolution
  faces along the plane (11), vertices within the clearance of a boundary in the plane (5), plane
  tangent to a torus (2), an edge touching a contact plane (2).
- r87: extrusions across the normal and revolutions about it count as striped too; a seam is
  allowed when it is an isoline of the parameter the distance does not depend on (the distance
  varies along it). Contact cases 162 -> 165/196, 0 wrong; boolean/split/cut12 otherwise unchanged.
- Tried, not kept (results unchanged since r66): BZK_TOUCH_FACE on 3047 (the slowest dev boolean,
  1.26 s on the mesh path: a circle of the shifted copy passes 7.9 um outside a cylinder, inside the
  1e-5 relative touch band). fuse-turned becomes an invalid result with it; stays off.
- Tried, not kept (opt-in BZK_TIGHT_TOUCH, r88): a 10x narrower touch band (1e3 tau) for analytic
  edges against implicit surfaces, and an end band set by the edge's and vertices' tolerances
  instead of 1e3 tau. Single cases faster (2777 turned 86 -> 26 ms, exact path), but the dev
  regression turned 2920 fuse-turned (OCCT also fails it) and 3047 fuse-turned from refusals into
  invalid results: 3047 then has two wires on cylinders that BRepCheck finds self-intersecting
  (edges microns apart, inside the edges' tolerance), 2920 five void shells with SubshapeNotInShape.
  +2 passes, +2 wrong: off. The end band alone sends 1441 fuse-turned onto the exact path, where a
  2 um sliver shell has an unclear sign and the mesh fallback for it takes 15.6 s before refusing.
  Next for these: a check that no two non-adjacent edges of a rebuilt wire come within their
  tolerances (what BRepCheck flags), and a time cap on the sign fallback.

## r89-r90: a self-check of boolean results (opt-in BZK_SELF_CHECK, not kept)
Idea: every result face is part of an input face; faces of one operand never cross, so a result is
broken where a face from A crosses one from B. gcheck.rs meshes the result faces whose boxes meet a
face box of the other operand and looks for properly crossing triangles (not sharing a vertex),
coarse first, then 4x and 16x finer; a crossing that stays is refused. BZK_SELF_CHECK=mesh checks
only results of the mesh path.
- Dev (r89, all faces meshed): boolean 0.62x the speed, cut12 0.54x; 2862 cut12 refused although
  valid (a crossing at all three levels), 3331 cut12 refused (its mesh fails), 2820 fuse lost.
- Restricting to faces near the other operand (r90) still costs 10-50 % on turned copies (most
  faces are near).
- Holdout (aggregates only, boolean + cut12, r90 with the check): boolean wrong 8 -> 5, cut12
  3 -> 2; keep 440 -> 435; speed where both solve 13.2x -> 9.4x, total 3.8x -> 2.9x.
Not kept: it removes 4 of 11 wrong results at the price of 5 kept cases and a third of the speed.
The remaining wrong results are not crossings of A and B faces on bzk's mesh.

## 2026-12-13 Local CAD face pull
Constructed baseline at db4f98b: lab-native 56/69, zero wrong, 13 refused. Against
occt-wasm 5.25.1 (64 pass), 51 kept, 5 beyond, 27.0x on 50 timed pairs, 25.9x total.
Node 25 needs module mode for constructed.ts and /tmp in place of /dev/shm on macOS.
CAD formerly refused extrudeFace. A plain fuse left ten faces on a merged box and
assigned one name to adjacent faces. Rebuilding the straight prism from its opposite
cap gives six. Rebuild of a 40 x 60 x 15 box with a 5 mm merged pull along -Y:
39000 mm³ on both kernels, median of seven after two warmups 0.708 ms vs 20.939 ms
on OCCT WASM. Seamed and separate pulls still require OCCT for stable references.

## Local bridge: plane split, mirror, scale, STL
All four calls refused before. Tube r=6, bore r=2, h=10, split at z=3:
two solids, total volume 320 pi, two descendants per wall. Reflection preserves
signed mesh volume orientation. Scale 2 gives 2560 pi. Median of seven calls after
two warmups, Node, bzk WASM / OCCT WASM in ms: split 0.242/12.239, mirror
0.013/0.089, scale 0.020/0.092, STL 0.280/0.466. Direct calls only. Transforms
cover planes and cylinders, anisotropic scale only flat faces with straight edges.

## Local bridge: revolution
A radial rectangle makes an annular sector with a constant height. Reuse the
line and arc sweep. Other profiles and helices still refuse. Full and quarter
turns of the 40 x 60 rebuild sketch around Y give 96000 pi and 24000 pi mm³.
Seven-run medians after two warmups: 360 degrees 1.621 vs 3.416 ms, 90 degrees
0.779 vs 2.693 ms (bzk/OCCT WASM). Face and edge name sets match on both.
An offset section also passes a negative quarter turn and a full turn.

## Local bridge: ellipse and cubic profiles
Both used to refuse. Sweep a rotated ellipse (radii 5 and 2) and a cubic arch
closed with a chord by 3. OCCT reads their exported STEP volumes as 30 pi and
28.8 mm³ to five places. The bzk mass query still integrates the display mesh
on extrusion surfaces. Seven-run median after two warmups for extrude alone:
0.021/0.716 ms and 0.013/0.398 ms (bzk/OCCT WASM). No rebuild timing.

## Local bridge: measurements and contact
Previously refused. Direct calls on the tube, median of seven after two warmups,
bzk/OCCT WASM in ms: wall 0.006/0.763, circular edge 0.003/0.043, faceCylinder
0.004/0.152, end contact 0.003/6.289. Cylinder axes point in opposite directions
with the origin at the corresponding end. Contact limited to axis-aligned blocks
and coaxial cylinders or tubes. Planes bounded by lines and circles and complete
cylinder walls measured without tessellation. Other trims still refuse.

## Local bridge: face ancestry
Matching surfaces deleted two end caps on a plug inside a tube. Both now survive
fuse, split and a plug fillet. The kernel passes through the side and face already
known during boolean and split assembly. Blends and shells use construction order.
A seamed 5 mm pull now runs in bzk with matching face and edge names (1.028 vs
6.772 ms rebuild median, 7 runs after 2 warmups). Detached pulls still use OCCT.
Kernel release tests 6 pass. Against db4f98b no status change on 69 constructed
and 121 NIST cases (93 pass, 2 wrong, 26 refused on NIST). Full ABC pending.
CAD check 1945 pass. WebKit hybrid 7/9, failed on a fillet measurement and shell undo.

## WebKit round measurement
A partial cylinder is measurable even when it cannot be resized as a whole
cylinder. The radius-2 quarter-round along 20 mm measures 20 pi mm².
Hybrid WebKit rerun: both measurement and all three shell specs passed,
including the unchanged undo check. No change to the kernel.
NIST only at 39682b4 vs occt-wasm: 93 vs 84 passes in 121 programs,
72 in common, 21 additional, 2 wrong, 26 refusals. Native vs WASM 18.0x
paired and 24.5x total. Samples as small as one shared pass for shell.
FTC 11 intersection: OCCT remesh detects crossings at different locations
at deflection D/2000 and D/16000, zero at D/64000 and D/256000. The original
checker still counts this as wrong. FTC 07 volume differs by 0.45436 mm³.

## Circular shell clearance
A tube with radii 6 and 2, opened at one end, returned a body with overlapping
rims at thickness 2.1. Sampled wire crossing misses concentric circles once
the smaller circle has grown past the larger one. Check the centre distance and
radii of complete circular wires on planar offset faces. Tests cover a centered
and an eccentric bore, just below, at and above contact. For thickness 1, both
kernels give 176 pi mm³, median shell call 0.207 vs 2.792 ms (7 after 2 warmups).
CAD check 1947 passed, kernel 7 passed. No claim about holdout impact.
No status changes across all 69 constructed and 121 NIST programs.

## Circular blends
Both ends of through bores and outside cylinder walls now accept a single full
rim. Check radial and axial clearance before trimming. On the first attempt the
external bevel lost 9 pi mm³ in STEP. Reverse the cone axis on output for a
negative semi-angle. OCCT now reads all eight ring cases to five decimals.
On the upper bore rim of the tube, fillet and chamfer took 0.018 and 0.012 ms
vs OCCT WASM 1.551 and 1.421 ms (median of seven after two warmups).
CAD check 1948 passed. Kernel 8 passed. The runner originally refused even
with the new blend because its prism had no 3D rims. Rebuild straight prisms
with circular holes for this operation. This also covers a plate with 12 holes.
Constructed 56 to 58 of 69, zero wrong. Partial arcs and arbitrary blends remain open.
NIST 121 unchanged through all three iterations.

## Corner contact
A cylinder centred at the plate corner and resting on the top face failed at
the seam. Retry the exact section with a different seam. The first attempt
also took over a penetrating cut that hybrid.test.ts routes through OCCT.
Restrict the retry to an exterior cap to preserve face names. A separating
support plane also handles a sphere at a point or a cylinder along a line.
Both input orders tested, plus a nearby overlap. Constructed 58 to 59/69,
zero wrong. NIST unchanged on both runs. In Bezier one solid with volume
1000 + 150 pi, 0.428 vs 6.988 ms (7 after 2 warmups, WASM). Kernel 9 passed.

## Planar editing
For convex straight-edged solids, intersect the three incident planes at each
vertex and require every other half-space to remain strict. Refuse collapsed
corners. The bridge can also fill a through bore by removing both inner wires
and its wall. The initial tapered extrusion bridge passed its volume check but
broke both existing fallback tests. Keep tapered extrusions in OCCT for Bezier.
The native runner supports taper as well as draft. Constructed 59 to 61/69,
zero wrong. NIST unchanged. Kernel 10 passed. Direct calls, 7 after 2 warmups:
20 x 16 x 10 block, top offset -2 and move +2: 2560 and 3840 mm³, 0.017/1.097
and 0.011/1.311 ms. Four sides drafted by 5 degrees: 2895.2465 mm³,
0.006/1.137 ms. Fill a tube: 360 pi mm³, 0.013/2.989 ms (bzk/OCCT WASM).

## Through-hole timing
The full plate history took 11.566 ms vs OCCT WASM 51.410. Reusing the
prism's circular wires when blending reduced it to 10.328 ms. Timing individual
steps showed the first, sixth and twelfth cuts cost 0.306, 0.682 and 1.375 ms
respectively (steps 2, 12, 24, first cut at step 2). The planar overlay kept
reconstructing every hole. Append a clockwise circle instead when all boundaries
are clear and every straight outer edge has the whole circle on the inside.
The native history now takes 0.508 ms. The WASM bridge uses a different path.
Both changes keep 61/69 constructed, zero wrong, and all NIST statuses.
New tests cover seam location, volume and the overlay for overlapping holes.
Against the initial constructed OCCT WASM run: 31.5x paired, 35.0x total,
no paired result for offset. This is not a native-to-native comparison.

## Shell panel
WebKit hybrid 25/26. The new thickness reached the field, then a delayed blur
handler restored the previous value. A second test reproduced this on blur
alone. Cancel stale rollbacks on rebuild or a new edit. All four shell tests
passed twice and pnpm check passed 1951 tests.

## Per-solid mesh detail
Previously no solid ranges or per-solid selection. A translated pair of tubes
now has triangle, vertex and outline ranges. The second keeps face indices
4 through 7. Check selection bounds, buffer ownership and disposal. Repeated
queries were slower than OCCT (0.719 vs 0.050 ms). Reuse the last numeric
response per display operation up to 4 MiB each. Median repeated mesh and
outline calls after warmup: 0.018/0.049 and 0.008/0.023 ms, bzk/OCCT WASM.
Different tessellators (380 vs 504 triangles per tube). No cold speed claim.
CAD check 1952 passed.

## Nearby solids
The assembly query now checks boxes before measuring a contact, preserves
parent hashes and returns null at the candidate limit. Only axis-aligned
blocks and coaxial tubes are classified. Two touching solids, median of
seven after two warmups: 0.034 ms vs 12.804 for OCCT WASM. Also checked
overlap and self exclusion. Unsupported pairs still use the hybrid fallback.

## Cylinder edits
Resize a straight extrusion's full cylindrical wall with a clearance check on
both caps. Reject a radius that would pass another boundary. Outer 6 to 8
and inner 2 to 4, height 10: volumes 600 pi and 200 pi. Reimported both
with OCCT. Before, refused. Now median of seven after two warmups: 0.017
vs 0.990 ms on the outside and 0.009 vs 1.023 inside (bzk/OCCT WASM).
The geometry kernel interface has 66 named methods, including optional cancel.
The adapter declares 53 compared with 36 at 60674cd4. Some return null for
optional metadata and many operations accept only a subset of shapes.

## Circular loft and linear sweep
Both bridge calls used to refuse. Two coaxial circles with matching seams
now give a cone or cylinder. Radii 2 and 5, h=12: 156 pi mm³ for both
directions in both kernels and OCCT reading the resulting STEP. A disk
r=2 on a straight normal path of length 12 yields 48 pi in both kernels.
Seven warm medians after two warmups: 0.014/0.555 ms loft and 0.010/0.493 ms
sweep. General sections, additional stations and curved spines still refuse.

## Planar outlines and sections
Sample 24 points per curved edge as in Bezier, following each wire in order.
Take the edges of new caps on one side of a split for a transverse section.
When there is no transverse cut, hybrid still queries OCCT by STEP.
Annular caps and the two rims at height 4 checked. Median of seven after two
warmups on that tube: outlines 0.027/0.619 and section 0.220/2.396 ms
(bzk/OCCT WASM). WebKit hybrid 33 passed before this change and 2 additional
checks after it, including the loose STEP faces import and loft.

## Circular rim band
The band at the edge of a circular opening now uses the profile extrusion.
Require clearance from the outer wall, reject a band wider than the rim.
Both ends, either sign of distance. Bore radius 2, width 1, distance 3:
15 pi mm³, median 0.015/2.029 ms in Bezier, seven after two warmups.

## Convex drawing views
Reuse Bezier's drawing axes. A convex polyhedron has whole visible or hidden
edges. Classify them by adjacent faces and preserve projected model vertices.
General bodies fall back to OCCT in hybrid. Compare both sets of edges in
four views and the horizontal section of a block. An initial refactor missed
a local constructor in the OCCT path, corrected before measuring. Seven warm
medians in ms (bzk/OCCT WASM): front 0.015/0.687, right 0.010/0.616,
top 0.009/0.604, isometric 0.009/0.420, section 0.163/2.862.
CAD 1958 passed. WebKit drawing 6/7. The fillet preview was missing.

## Whole-body selection
A fillet preview resolved the old edge against a new serial number. Reuse
the immutable body and serial when all solids are selected, with a separate
disposable handle. Reject foreign hashes before converting them to indices.
WebKit drawing 6 to 7 of 7. CAD check 1959 passed. Selecting only a subset
still renumbers topology.

## Wrap on a cylindrical wall
Rectangular profile only. Raised and recessed volumes match the circular
segment integral and OCCT after STEP export. Seven warm medians in ms for
bzk and OCCT WASM were 0.015 and 21.764 raised, 0.012 and 14.387 recessed.
Bezier check passed 1960 tests. No general curved profiles or UI check.

## Mass of linear sweeps
Bezier measured the display mesh for both profiles. The ellipse gave
94.140432 instead of 30 pi, the cubic arch 28.755525 instead of 144/5.
Use the boundary integral of -v C dot (C' cross D) du on linear sweeps
with affine parameter trims. Split polynomial B-splines at knots. Leave
rational, periodic spline and nonlinear trim cases on the old path.
Bezier 5d0d89c0 checks both volumes at six decimals, also off the origin
in a tilted plane with negative distance. OCCT WASM confirms the positive
cases through STEP. All 1960 Bezier tests and 12 Rust tests passed.
Area and centre still use the mesh. No measurement timing yet.

## STEP shell closure, 2026-12-14
Increasing edge tolerances accepted a lid tilted by 0.001 across a 10 mm
box. The test reproduces this both near zero and at a 10000 mm offset.
Estimate the vector area of strips between edge and face traces per shell.
Reject a large imbalance confirmed at two sample densities. The threshold
is one part per million of the sampled bounding box volume for a reference
shift of half its diagonal. The estimate can miss cancelling gaps and is
sensitive to the shape and orientation of the box. It is not a proof of
closure. Maximum edge deviation alone would reject many more sound cases.

Native bzk, unchanged checker. Development pass/refused/wrong was
1262/293/12 at db4f98b, 1267/288/12 both before and after the mass fix,
1260/299/8 with closure enabled. Four wrong and seven formerly passing
cases now refuse. Holdout totals at db4f98b and with closure are
1031/280/30 and 1018/308/15. No new wrong result in either comparison.
Keep the guard because avoiding a wrong solid takes precedence over
returning one. The lost cases remain open. No model-specific exceptions.

## Keep aligned cylinder rims intact
The original seam still held both vertices during STEP import. The
replacement seam split both full circles in half. Keep the existing
angular position on an unperforated cylinder if both circle ends line
up. The tilted cylinder regression went from four arcs to two complete
circles. Both rims of Bezier's fixture now accept a round of radius 1.
Bezier 99492c01 passed all 1961 tests. WebKit pure bzk 27/33 before,
then the failing rim test passed alone in bzk and hybrid. Four local
move tests and the exploded view remain unresolved in pure bzk.

Development 1260/299/8 to 1261/299/7. The tight volume check for
abc/00003331/tessellate now passes. All 1341 holdout statuses unchanged.
The run immediately before closure was 1031/281/29, so the guard itself
changed 14 wrong and 13 passing results to refusals.

Bezier, eleven warm medians after two warm-ups, in ms (bzk/OCCT WASM).
Cylinder STEP import 0.214/1.901, single rim fillet 0.025/1.162.
Mass on the same STEP files, ellipse 1.300/1.094, cubic 1.012/1.358.
A separate direct OCCT extrusion of the ellipse measured 94.601886
instead of 30 pi, so only matching STEP inputs were timed for mass.
The ellipse still misses the speed target.

## Full local comparison, 2026-12-14

Native bzk 5ea80a7 vs OCCT WASM. These are not native OCCT or Parasolid
comparisons. The standard runner used up to five repetitions. Jobs ran
concurrently, so small timing changes can be noise. Paired speed is the
geometric mean on successful timed pairs. Total speed sums times where
both drivers report a time, including failed cases. Refusals can shorten
the run. Neither metric measures the time to solve every case.

| Set | bzk revision | Pass | Refused | Wrong | Paired | Total |
|---|---|---:|---:|---:|---:|---:|
| Development | db4f98b | 1262 | 293 | 12 | 17.8x | 10.9x |
| Development | 5ea80a7 | 1261 | 299 | 7 | 18.7x | 11.6x |
| Holdout | db4f98b | 1031 | 280 | 30 | 16.3x | 4.8x |
| Holdout | 5ea80a7 | 1018 | 308 | 15 | 17.1x | 5.4x |

OCCT WASM on development had 1364 passes, 98 returned results that failed
checks, 98 errors, 5 timeouts and 2 refusals. Holdout had 1175 passes,
90 returned results that failed checks, 65 errors and 11 timeouts.
The goal script groups errors and timeouts with failures. No new wrong
result for bzk against db4f98b. The guard trades coverage for fewer wrong
answers. It has not closed the reliability gap.

### Development

| category | cases | keep (OCCT solves) | beyond (OCCT fails) | wrong | refused | speed, both solve (n) | speed, total time |
|---|---|---|---|---|---|---|---|
| boolean | 634 | 503/580 (87%) | 30/54 (56%) | 1 | 100 | 15.9x (503) | 8.5x |
| chamfer | 74 | 35/46 (76%) | 10/28 (36%) | 0 | 29 | 58.5x (35) | 44.6x |
| cut12 | 107 | 95/102 (93%) | 1/5 (20%) | 0 | 11 | 15.9x (95) | 18.9x |
| draft | 1 | 1/1 (100%) | – | 0 | 0 | 9.1x (1) | 9.1x |
| extrude | 9 | 8/9 (89%) | – | 0 | 1 | 12.5x (8) | 9.4x |
| fillet | 79 | 41/56 (73%) | 8/23 (35%) | 0 | 30 | 41.8x (40) | 28.5x |
| import | 111 | 98/105 (93%) | 1/6 (17%) | 0 | 12 | 27.1x (98) | 25.0x |
| loft | 3 | 2/3 (67%) | – | 0 | 1 | 68.6x (2) | 80.2x |
| mesh | 105 | 94/105 (90%) | – | 4 | 7 | 15.4x (94) | 16.3x |
| offset | 2 | – | 2/2 (100%) | 0 | 0 | – (0) | – |
| rebuild | 1 | 1/1 (100%) | – | 0 | 0 | 62.6x (1) | 62.6x |
| remove | 2 | 2/2 (100%) | – | 0 | 0 | 237.8x (2) | 269.4x |
| revolve | 6 | 4/6 (67%) | – | 0 | 2 | 29.2x (4) | 28.6x |
| shell | 109 | 33/44 (75%) | 3/65 (5%) | 0 | 73 | 36.1x (33) | 30.6x |
| split | 214 | 184/194 (95%) | 3/20 (15%) | 2 | 25 | 13.4x (184) | 10.0x |
| step | 105 | 98/105 (93%) | – | 0 | 7 | 27.7x (98) | 20.1x |
| sweep | 2 | 1/2 (50%) | – | 0 | 1 | 43.4x (1) | 43.4x |
| transform | 3 | 3/3 (100%) | – | 0 | 0 | 9.9x (3) | 9.9x |
| ALL | 1567 | 1203/1364 (88%) | 58/203 (29%) | 7 | 299 | 18.7x (1202) | 11.6x |

### Holdout aggregates

| category | cases | keep (OCCT solves) | beyond (OCCT fails) | wrong | refused | speed, both solve (n) | speed, total time |
|---|---|---|---|---|---|---|---|
| boolean | 558 | 439/520 (84%) | 10/38 (26%) | 5 | 104 | 13.2x (439) | 4.1x |
| chamfer | 58 | 25/38 (66%) | 7/20 (35%) | 0 | 26 | 66.8x (25) | 53.1x |
| cut12 | 95 | 73/86 (85%) | 4/9 (44%) | 2 | 16 | 14.4x (73) | 9.0x |
| fillet | 58 | 26/43 (60%) | 6/15 (40%) | 0 | 26 | 62.7x (26) | 34.5x |
| import | 98 | 82/95 (86%) | 1/3 (33%) | 1 | 14 | 30.6x (82) | 29.1x |
| mesh | 95 | 81/95 (85%) | – | 2 | 12 | 16.0x (81) | 11.4x |
| shell | 94 | 27/36 (75%) | 0/58 (0%) | 1 | 66 | 41.5x (27) | 11.9x |
| split | 190 | 154/169 (91%) | 2/21 (10%) | 2 | 32 | 12.1x (154) | 11.0x |
| step | 95 | 80/93 (86%) | 1/2 (50%) | 2 | 12 | 29.3x (80) | 20.5x |
| ALL | 1341 | 987/1175 (84%) | 31/166 (19%) | 15 | 308 | 17.1x (987) | 5.4x |

## Check each shell after splitting, 2026-12-14

A 10 mm cube with a lid slope of 1e-6 passes the whole-shell check.
A 0.1 mm slice at the lid exposed the gap but was returned as valid.
Check both outputs of the exact and paired boolean paths before returning.
Keep the import criterion unchanged. For each cut shell use the largest
shift along its vector area to an actual box corner. The half diagonal
alone overestimated the effect on thin parts and flagged four passing
development splits in a standalone probe. That variant was discarded.

Native bzk against the same OCCT WASM run. Development split 187 passed,
25 refused, 2 wrong to 187/26/1, paired 13.4x to 13.0x, total 10.0x to
10.0x. Holdout split 156/32/2 to 156/34/0, paired 12.1x to 11.9x, total
11.0x to 10.8x. Full development 1261/300/6, holdout 1018/310/13.
Three wrong answers became refusals, no other status changed. The oblique
split of 4211 remains wrong. Rust tests and 41 Bezier tests passed.

## Check winding boundaries before sewing a seam

A cylinder whose supporting wall radius was 0.001 mm larger than both
cap radii passed the shell check as the two gaps cancelled. Check each
original winding loop before adding a seam. Refuse when all samples on
all its edges miss the surface beyond fitting tolerance. This is a sampled
test. It misses intermittent gaps. The remaining oblique split on 4211
has regularly spaced points of agreement with deviations up to 0.000324
mm between them. A whole-model refusal would also lose ten passing cases
on that model. A probe using relative area mismatch on each rim flagged
eleven development inputs, including small holes. That rule was discarded.

16 Rust tests and 41 focused Bezier tests passed. No status changed
relative to e43a38f on either full suite. Development 1261/300/6, holdout
1018/310/13. Native bzk vs OCCT WASM paired/total 18.8x/11.8x development
and 17.1x/5.4x holdout. Split 12.9x/10.0x and 11.8x/10.6x respectively.
In Bezier, a transverse tube split produced two solids with volume 320 pi
in both kernels. Median over eleven warm calls after two warm-ups was
0.206 ms bzk and 11.394 ms OCCT WASM. This is one analytic example.

## Natural spline boundaries on winding surfaces

On development model 4211 the two refined edges pass through the surface
knots. Projecting each sample introduced a ripple at the domain boundary.
OCCT's import of the original file keeps that boundary straight in UV.
Reconstruct it for non-rational polynomial spans through degree three
when all surface knots align and interpolation agrees there. Require
the entire deviation bound to stay within 0.01% of each surface chord.
The initial convex hull over one whole curve span overestimated the error
and changed nothing. Four subintervals tightened the bound without raising
the limit. A missed knot or excessive deviation leaves the projection alone.
This represents the natural boundary at the cost of a larger edge tolerance.

Tight volume 2613671.878005274 to 2613672.028859400, matching the reference.
Development mesh 94/7/4 to 95/7/3, full 1262/300/5. Holdout 1018/310/13
unchanged. No pass lost. Native bzk vs OCCT WASM paired/total 19.2x/12.0x
development and 17.6x/5.6x holdout. 19 Rust tests, 41 Bezier tests passed.
The oblique split still fails the standard volume check in both kernels.

## Split mass balance

For a surface strip imbalance A, changing the divergence integral's
reference by d changes volume by dot(A,d)/3. Compare the parent vertex
mean and each output's vertex mean. A thin and a thick tube with the
same radial mismatch exercise both outcomes. The 4211 oblique split
changes volume by about 2.615 mm³ using edge-use centres. Its reference
also fails the OCCT WASM split. Refuse when the estimate with unique
vertices exceeds a part per million of the input volume after refinement.

Development 1262/301/4 (one wrong to refused), holdout 1018/310/13
unchanged. No wrong splits among 214 development and 190 holdout cases.
27 and 34 splits refused. Split paired/total vs OCCT WASM fell from
13.3x/10.2x to 11.6x/8.5x and 12.1x/11.0x to 10.6x/8.9x. The extra
volume mesh on spline inputs is expensive. Follow up on that cost.

## Elliptical seam and sweep measurements

The STEP round trip split each elliptic rim at a second seam. Use the
aligned vertices of both rims on an elliptical extrusion. The regression
now reads two closed ellipses instead of four arcs. All 1567 development
and 1341 holdout statuses unchanged. Bezier 4b9e059b measures cap moments
and rectangular sweep walls from the curves. The arch now has area 55.2
and centroid y = 9/7. The ellipse area is 131.871190859 by integrating
its speed, previously 131.751312 before export and 131.753055 after import.
Tilted, reversed and reimported cases pass. Same STEP mass calls in ms
(bzk/OCCT WASM) ellipse 0.054/1.088 and arch 0.0073/1.341, median of
eleven after two warm-ups. Bezier 1961 tests passed. WebKit measure,
round and extrude 6/6 in each mode. Other surfaces still use mesh moments.

### 2026-12-14 Bezier 3f584f5f, bounds

The tilted elliptical prism was short by 0.015098 mm before and after STEP,
the arch peaked at 2.307129 instead of 4/sqrt(3). Evaluate coordinate
extrema within arc trims and polynomial spans. Seven decimal place tests
pass. Other surface families retain mesh bounds. Direct tests 42 passed,
pnpm check 1962 passed, WebKit 6 each bzk and hybrid. Warm STEP bounds
medians in ms (11 samples, bzk / OCCT WASM) ellipse 0.004209 / 0.037375
(8.9x), cubic 0.004750 / 0.400958 (84x).

### 2026-12-14 Split drift screening

Use the closed classification mesh for the volume scale when estimated
drift is below 0.1 ppm. Retain the finer estimate near the rejection
threshold. Test the estimate far from the origin. 22 Rust tests passed.
Development 1262/301/4, holdout 1018/310/13 (pass/refused/wrong).
No status changes. Split total against OCCT WASM 8.4x to 9.0x and
8.6x to 9.7x. All categories paired / total 18.2x / 11.6x and
16.9x / 4.1x, down from 19.0x / 11.8x and 17.1x / 5.3x during
concurrent builds. No overall speedup established.

### 2026-12-14 Independent plane edits, Bezier 2d5eb327

The face-only bridge rejected edge and vertex moves. Accept a different
target plane per face, preserving topology and rejecting collapse. A
turned edge can form one bilinear wall. Its first mesh lacked parameter
curves. Map each edge to the correct oriented side of the parameter
square. Check the fixed base and the STEP volume through OCCT. Curved
neighbours and simultaneous twists remain unsupported.
23 Rust tests, 43 direct tests, 1963 pnpm check, 17/17 WebKit in each
mode (four formerly failing pure bzk cases). Median ms, 21 samples after
two warm-ups, bzk / OCCT WASM at the Bezier interface: lifted edge
0.02571 / 1.95404, corner 0.017625 / 1.70808, turned edge 0.035584 /
13.21367. CLI status unchanged across all 2908 cases. Paired / total
18.1x / 11.4x development and 16.4x / 5.0x holdout. Split totals
8.8x and 8.4x, so the prior speed difference needs isolated repeats.

### 2026-12-14 Bezier 0a7918d8 and 87254d6c, turned profiles

The rectangle-only bridge refused spheres, tori and cones. Full turns
now support axial half disks, disks clear of the axis, axial triangles
and trapezoids. Test imported volume in OCCT and bzk, face counts at
the apex, surface area, centroid, bounds and tessellation. Keep the
two circular loft sections on the same frustum construction path.
Direct 44 then 45, pnpm check 1964 then 1965 passed. WebKit wall and
exploded view 3/3, primitive controls 5/5, each mode. Median Bezier call
times in ms over 21 repeats after two warm-ups (bzk / OCCT WASM) sphere
0.00646 / 0.507, torus 0.00433 / 0.463, cone 0.00796 / 0.429, narrowing
frustum 0.00642 / 0.484, expanding frustum 0.00742 / 0.379.

### 2026-12-14 Single-face STEP seams

Removing the sole sphere seam left no wire. Rebuild only when the file
has one closed round face and the oriented circular arcs and vertices
match the primitive. Reject a detached seam endpoint on those surfaces.
The first version still let the general importer accept a damaged torus.
Test both clean solids and that rejection. 25 Rust tests passed.
All 2908 outcomes unchanged vs 12abae0. Development 1262/301/4,
holdout 1018/310/13. Paired / total factors vs OCCT WASM were
17.8x / 11.3x and 16.4x / 5.1x under concurrent test load.

### 2026-12-14 Bezier b8bd4308, closed STL

Import ASCII and binary triangle streams with exact shared coordinates.
Recover one outer wire per coplanar region. Check outward half-spaces,
paired sides and Euler counts. Refuse open, non-convex and mixed winding
input. Cube in both formats has six faces, twelve edges, 1000 mm³ after
STEP read by OCCT. Also tested a 64-sided inverted fan and a dent.
Median of 21 warm calls (ms bzk / OCCT WASM) ASCII cube 0.0695 /
1.8818, binary 0.034 / 1.2873. pnpm check 1968 passed. WebKit pure
33/33 vs 27/33 before the rim, local move and round solid changes.
Hybrid 32/33 with a sketch timeout during a rebuild. The sketch and
three converter cases then passed in both modes.

Alternating the old and new split runners per case (up to 11 repeats)
gave 799.63 to 746.42 ms for 187 timed development splits, 537.88 to
490.25 ms for 156 timed holdout splits. Equal status counts on all 404.

### 2026-12-14 Development-only diagnosis of tight mesh volumes

A proposed stricter rejection rule was tested outside the kernel. Project
the integrated area gap onto the box extents and divide by six, then
compare the resulting volume swing to 1e-7 mm times the surface area.
At 128 samples it flags 23 development mesh cases, including 21 passes,
and misses 1486. Discarded. No changes to the checker or references.

For each of the three mismatches, compare OCCT 7.6.3 reading STEP with
the same library reading bzk BREP. Sample 401 points on each edge use
as in bench/tools/pcdist.cpp. The largest edge to surface discrepancies
in mm were as follows.

| Input | OCCT STEP | bzk BREP |
| --- | ---: | ---: |
| abc 1486 | 0.01099 | 0.000007296 |
| abc 2464 | 0.0007071 | 0.0003441 |
| nist ftc 07 | 0.03082 | 0.005924 |

Comparing individual face volume integrals about a common origin with
BRepGProp_Vinert at 1e-12 points to cone trims on 1486, the sphere on
2464 and mainly cylinders and spheres on ftc 07. The common origin
diagnostic differs from the checker on imperfect shells. Example on
1486, face 30 is a quarter cone with radius and height 0.5. Lateral
area pi * 0.5 * hypot(0.5, 0.5) / 4 = 0.277680184 mm², recovered by
bzk, versus 0.277763318 mm² for the STEP import.

bench/tools/reproj.cpp reprojected five edges on 1486 and changed the
native OCCT volume from 1300.4835262 to 1300.48472625 mm³, within
0.0000003 mm³ of bzk. Reprojection on 2464 gave 36898.2583287 mm³,
still outside tolerance. It did not resolve ftc 07. All three remain
counted as wrong. Smaller sampled gaps alone do not prove correctness.

### 2026-12-14 Category totals at 143a4d6

Native bzk against OCCT WASM. Paired is the geometric mean where both
solved and recorded time. Total is the ratio of sums where both recorded
time. Includes concurrent builds and tests. No Parasolid measurements.
The bridge scenarios above have separate WASM timings.

Development

| category | cases | keep (OCCT solves) | beyond (OCCT fails) | wrong | refused | speed, both solve (n) | speed, total time |
|---|---|---|---|---|---|---|---|
| boolean | 634 | 503/580 (87%) | 30/54 (56%) | 1 | 100 | 15.4x (503) | 8.3x |
| chamfer | 74 | 35/46 (76%) | 10/28 (36%) | 0 | 29 | 59.1x (35) | 43.6x |
| cut12 | 107 | 95/102 (93%) | 1/5 (20%) | 0 | 11 | 15.5x (95) | 19.0x |
| draft | 1 | 1/1 (100%) | – | 0 | 0 | 9.9x (1) | 9.9x |
| extrude | 9 | 8/9 (89%) | – | 0 | 1 | 12.8x (8) | 6.9x |
| fillet | 79 | 41/56 (73%) | 8/23 (35%) | 0 | 30 | 39.8x (40) | 26.9x |
| import | 111 | 98/105 (93%) | 1/6 (17%) | 0 | 12 | 26.6x (98) | 24.6x |
| loft | 3 | 2/3 (67%) | – | 0 | 1 | 67.4x (2) | 78.7x |
| mesh | 105 | 95/105 (90%) | – | 3 | 7 | 15.1x (95) | 16.2x |
| offset | 2 | – | 2/2 (100%) | 0 | 0 | – (0) | – |
| rebuild | 1 | 1/1 (100%) | – | 0 | 0 | 80.7x (1) | 80.7x |
| remove | 2 | 2/2 (100%) | – | 0 | 0 | 230.8x (2) | 261.0x |
| revolve | 6 | 4/6 (67%) | – | 0 | 2 | 23.2x (4) | 18.8x |
| shell | 109 | 33/44 (75%) | 3/65 (5%) | 0 | 73 | 35.0x (33) | 29.7x |
| split | 214 | 184/194 (95%) | 3/20 (15%) | 0 | 27 | 11.3x (184) | 9.0x |
| step | 105 | 98/105 (93%) | – | 0 | 7 | 27.1x (98) | 17.6x |
| sweep | 2 | 1/2 (50%) | – | 0 | 1 | 42.8x (1) | 42.8x |
| transform | 3 | 3/3 (100%) | – | 0 | 0 | 9.7x (3) | 9.8x |
| ALL | 1567 | 1204/1364 (88%) | 58/203 (29%) | 4 | 301 | 17.8x (1203) | 11.3x |

Holdout aggregates

| category | cases | keep (OCCT solves) | beyond (OCCT fails) | wrong | refused | speed, both solve (n) | speed, total time |
|---|---|---|---|---|---|---|---|
| boolean | 558 | 439/520 (84%) | 10/38 (26%) | 5 | 104 | 12.8x (439) | 3.9x |
| chamfer | 58 | 25/38 (66%) | 7/20 (35%) | 0 | 26 | 67.6x (25) | 53.0x |
| cut12 | 95 | 73/86 (85%) | 4/9 (44%) | 2 | 16 | 14.3x (73) | 8.5x |
| fillet | 58 | 26/43 (60%) | 6/15 (40%) | 0 | 26 | 60.4x (26) | 30.7x |
| import | 98 | 82/95 (86%) | 1/3 (33%) | 1 | 14 | 29.9x (82) | 29.1x |
| mesh | 95 | 81/95 (85%) | – | 2 | 12 | 16.1x (81) | 11.2x |
| shell | 94 | 27/36 (75%) | 0/58 (0%) | 1 | 66 | 37.9x (27) | 10.4x |
| split | 190 | 154/169 (91%) | 2/21 (10%) | 0 | 34 | 10.6x (154) | 9.5x |
| step | 95 | 80/93 (86%) | 1/2 (50%) | 2 | 12 | 29.2x (80) | 20.7x |
| ALL | 1341 | 987/1175 (84%) | 31/166 (19%) | 13 | 310 | 16.4x (987) | 5.1x |

Against db4f98b, two wrong development cases now pass and six refuse.
Seven passes now refuse and five refusals now pass. On holdout, 17
wrong results and 13 passes now refuse. Neither suite has new wrong
results. Combined counts are 2280 passes, 611 refusals and 17 wrong,
against 2293, 573 and 42 at the start. OCCT WASM passes 2539.

### 2026-12-14 Bezier 213645ca, asymmetric chamfers

The adapter previously refused unequal distances. Cut with a plane
through the two setbacks if only the edge endpoints lie outside.
Require one straight edge on a convex polyhedron. Use the split face
origins for history. Test both a fresh prism and an imported STEP box
against OCCT on all 24 edges. The first face comparison rounded a
diagonal normal to a coordinate axis. Use eight decimal places to
distinguish the seven faces and compare every area, volume, generated
face count and refusal for excessive setbacks. Median warm call over
21 samples 0.191917 ms vs 3.065 ms OCCT WASM. Direct tests 46 passed,
pnpm check 1969 passed. Final WebKit rerun 43/43 in pure bzk and
43/43 hybrid including both gizmo tests, all five primitives, three
conversion tests and the original 33 modelling cases.

### 2026-12-14 Thin toroidal caps

On the development ftc 11 turned intersection, a coarse display mesh
had 23 edges with four incident triangles. A diagonal of a toroidal
wall connecting two points on a planar trim also lay in the cap. A
horizontal slice at 1.46 on a torus of radii 17.5 and 1.5 reproduced
the duplicate at 0.035 deflection. Insert the diagonal midpoint on the
surface and keep a midpoint on a short circular meridian seam. Requiring
two distinct trim edges missed the case of one returning arc on ftc 11.
Without the seam midpoint the slice at 1.499 still had two duplicate
directed segments. Neither partial fix was retained.

All 32 combinations of four heights, four deflections and both mesh
paths had zero duplicate segments. The ftc 11 display mesh is manifold
at diagonal / 2000, but at / 256000 still has 22 crossings. The
independent OCCT mesh check still fails. Splitting one intersection
edge artificially into 8 pieces happened to remove both OCCT crossings
at / 16000, but 4 pieces gave three and 16 gave two. Discarded.

26 Rust tests, 46 Bezier tests, 43 WebKit scenarios each in bzk and
hybrid passed. No case changed status vs 143a4d6. Development
1262/301/4 and holdout 1018/310/13 passed/refused/wrong. Native bzk
vs OCCT WASM paired/total 16.9x/10.4x and 14.9x/4.7x respectively.
Concurrent builds and tests make these timings approximate.

### 2026-12-14 Deflection on toroidal intersection edges

The straight segment in the triangulator's parameter plane could leave
the sampled 3D chord by more than the deflection. Interior refinement
cannot move a constrained edge. Subdivide shared spline samples on a
torus if the surface at the UV midpoint exceeds the chord bound.
A vertical cut 15.9 from the axis on the 17.5 by 1.5 ring missed by
0.0011790995 at 0.001 before the change. The new test checks all its
torus edge segments. A scratch prototype with the arguments to the
point distance function reversed over-subdivided and was discarded.

The ftc 11 turned intersection has no proper crossings in the bzk
display mesh at diagonal / 2000, / 16000, / 64000 and / 256000
(previously 22 at the last setting). All four meshes are closed,
manifold and oriented. OCCT still generates a crossing independently,
so this remains a failed benchmark. No status changed on 2908 cases.
Development 1262/301/4 and holdout 1018/310/13 passed/refused/wrong.
Native bzk vs OCCT WASM paired/total 17.1x/10.6x and 16.0x/4.9x
under concurrent validation.

27 Rust tests, 46 Bezier tests and 43 WebKit scenarios in each mode
passed. For a revolved ring split at 1.46, count directed segments by
identical Float32 positions in the small piece at 0.035 and 0.2 rad.
bzk returned 1344 triangles and no duplicates, OCCT WASM 1016 and
28 duplicates. Median of 21 warm Bezier calls in ms, fresh model per
call, bzk vs OCCT WASM, 6.907 vs 69.005 for revolve, split and mesh,
6.692 vs 60.994 for meshing both halves alone.

### 2026-12-14 Ellipse edge sampling

A radius of curvature at the major tip used as the radius for uniform
angular sampling gave the same 32 points per rim on a 20 by 2 ellipse
at deflections 0.1, 0.01 and 0.001. The tangent turned by 1.105 rad
at a 0.2 rad limit. At 0.001 the maximum chord deviation was 0.068946.
Use the existing midpoint and tangent subdivision on short ellipse
arcs. The maximum sag occurs at the parameter midpoint, whose tangent
is parallel to the chord. The regression samples seven interior points
per segment on both rims. At 0.001 the 216 samples now give 0.00099906
and 0.15582 rad in the Bezier mesh. Extrusion plus display mesh median
over 21 warm runs fell from 9.069 to 7.746 ms, OCCT WASM 34.484 ms in
the second run. The new mesh still has 10890 triangles.

28 Rust and 46 direct Bezier tests passed. Development 1262/301/4
unchanged. Holdout 1019/309/13 passed/refused/wrong, one more pass
and no new failures. Paired/total vs OCCT WASM 16.9x/9.5x and
15.9x/5.1x under concurrent validation.

### 2026-12-14 Straight walls between matching ellipse rims

Join the two matching rims when their parameters agree, the sweep is
normal, each chord meets deflection including endpoint error, and no
local refinement or finite side cap is requested. The regression first
counted 10462 wall triangles against 432 needed. With the strip the
corner checks also exposed the triangulator's 2e-8 shift on the
planar caps. Return projected plane coordinates. Both windings and all
corner positions now pass. A separate 144-mesh sweep over two axes,
four radii, three heights, three deflections and two labelling modes
found no duplicate or unmatched edges. Peak sampled sag/limit 0.99918,
peak turn 0.19984 rad on the labelled meshes.

At the same rim accuracy the 20 by 2 ellipse extrusion now has 860
triangles including caps. Median of 21 warm calls in Bezier, extrusion
and display mesh 1.100 ms against 34.523 ms with OCCT WASM. Mesh alone
1.086 against 33.935 ms. Tests in Bezier 5950ce5a fail on d6657fa
(3084 distinct directed segments out of 3312 in the torus slice and
excess ellipse sag). Both pass on the new binary. 29 Rust tests and
1971 Bezier tests pass. One WebKit move test timed out entering the box
tool. Complete rerun 43/43 in pure bzk and 43/43 in hybrid.

All 2908 outcomes identical to 67eccb7. Development 1262/301/4,
holdout 1019/309/13. Paired/total vs OCCT WASM 13.7x/6.8x and
13.7x/4.3x during concurrent validation. No overall speedup inferred.
Of 2539 OCCT WASM passes, 348 remain unmatched. Breakdown by category
is 158 boolean, 32 fillet, 25 split, 24 chamfer, 24 mesh, 20 each
for import, cut12, shell and step, 2 revolve and 1 each for loft,
sweep and extrude. 90 bzk passes were not solved by OCCT WASM.

### 2026-12-14 Matched cylinder grids for boolean meshes

The long cylinder test first missed the face coordinates by 4.24e-7.
Build the grid directly for a single rectangular wire with every rim
and ruling sample already aligned to the requested grid. Require a
finite side cap, no refinement spots and at least 512 cells. Reuse
the boundary indices including the periodic seam. The test checks
corner coordinates, normals, oriented edge incidence and the volume
of a regular polygon prism.

On abc 3047 cut-shifted-copy, median of three alternating native runs
2376.7 to 1287.8 ms under load. Different triangulations gave different
BREP text. The checker found one valid solid with a closed manifold
mesh and no crossings. All 13 development outcomes for that input
were unchanged. In Bezier the median of three warm cuts on fresh
results was 1177.9 to 719.3 ms. OCCT WASM took 230.4 ms in the second
run. The outlier remains slower than OCCT.

30 Rust tests and 48 direct Bezier tests passed. All 2908 classifications
unchanged vs 99bca0c. Against the starting revision db4f98b the original
42 wrong results are now 2 passes, 23 refusals and 17 still wrong.
20 original passes now refuse and 6 original refusals now pass. No
new wrong results. Current totals 2281 passed, 610 refused, 17 wrong.
No Parasolid measurements. Native bzk vs OCCT WASM below, including
concurrent work. Individual categories with few samples are noisy.

corpus

| category | cases | keep (OCCT solves) | beyond (OCCT fails) | wrong | refused | speed, both solve (n) | speed, total time |
|---|---|---|---|---|---|---|---|
| boolean | 634 | 503/580 (87%) | 30/54 (56%) | 1 | 100 | 15.0x (503) | 8.1x |
| chamfer | 74 | 35/46 (76%) | 10/28 (36%) | 0 | 29 | 54.9x (35) | 41.2x |
| cut12 | 107 | 95/102 (93%) | 1/5 (20%) | 0 | 11 | 15.0x (95) | 18.7x |
| draft | 1 | 1/1 (100%) | – | 0 | 0 | 4.2x (1) | 4.2x |
| extrude | 9 | 8/9 (89%) | – | 0 | 1 | 6.0x (8) | 3.3x |
| fillet | 79 | 41/56 (73%) | 8/23 (35%) | 0 | 30 | 38.3x (40) | 24.5x |
| import | 111 | 98/105 (93%) | 1/6 (17%) | 0 | 12 | 26.3x (98) | 20.5x |
| loft | 3 | 2/3 (67%) | – | 0 | 1 | 31.3x (2) | 36.5x |
| mesh | 105 | 95/105 (90%) | – | 3 | 7 | 14.8x (95) | 13.6x |
| offset | 2 | – | 2/2 (100%) | 0 | 0 | – (0) | – |
| rebuild | 1 | 1/1 (100%) | – | 0 | 0 | 49.0x (1) | 49.0x |
| remove | 2 | 2/2 (100%) | – | 0 | 0 | 143.5x (2) | 162.8x |
| revolve | 6 | 4/6 (67%) | – | 0 | 2 | 15.2x (4) | 14.4x |
| shell | 109 | 33/44 (75%) | 3/65 (5%) | 0 | 73 | 34.0x (33) | 29.8x |
| split | 214 | 184/194 (95%) | 3/20 (15%) | 0 | 27 | 11.2x (184) | 7.6x |
| step | 105 | 98/105 (93%) | – | 0 | 7 | 26.9x (98) | 18.1x |
| sweep | 2 | 1/2 (50%) | – | 0 | 1 | 19.4x (1) | 19.4x |
| transform | 3 | 3/3 (100%) | – | 0 | 0 | 4.3x (3) | 4.1x |
| ALL | 1567 | 1204/1364 (88%) | 58/203 (29%) | 4 | 301 | 17.2x (1203) | 10.9x |

holdout

| category | cases | keep (OCCT solves) | beyond (OCCT fails) | wrong | refused | speed, both solve (n) | speed, total time |
|---|---|---|---|---|---|---|---|
| boolean | 558 | 439/520 (84%) | 11/38 (29%) | 5 | 103 | 12.0x (439) | 3.6x |
| chamfer | 58 | 25/38 (66%) | 7/20 (35%) | 0 | 26 | 61.4x (25) | 51.1x |
| cut12 | 95 | 73/86 (85%) | 4/9 (44%) | 2 | 16 | 13.5x (73) | 8.8x |
| fillet | 58 | 26/43 (60%) | 6/15 (40%) | 0 | 26 | 56.0x (26) | 32.9x |
| import | 98 | 82/95 (86%) | 1/3 (33%) | 1 | 14 | 27.0x (82) | 24.0x |
| mesh | 95 | 81/95 (85%) | – | 2 | 12 | 14.4x (81) | 8.9x |
| shell | 94 | 27/36 (75%) | 0/58 (0%) | 1 | 66 | 39.1x (27) | 11.9x |
| split | 190 | 154/169 (91%) | 2/21 (10%) | 0 | 34 | 9.6x (154) | 7.2x |
| step | 95 | 80/93 (86%) | 1/2 (50%) | 2 | 12 | 26.4x (80) | 18.0x |
| ALL | 1341 | 987/1175 (84%) | 32/166 (19%) | 13 | 309 | 15.2x (987) | 4.7x |

WebKit after this change, seven extrusion, hole and rounding scenarios
passed in pure bzk. Hybrid timed out once waiting for the first box
distance field. All seven passed together on an unchanged rerun.

### 2026-12-14 File transfer and STEP review

Bezier d87ef671 sends STEP and STL as bytes to one owned WASM buffer.
The previous call expanded each byte into a JS double and then a WASM
double before converting it back. The allocation test failed on the
old path. Exercise a large UTF-8 comment, an offset binary STL view,
empty inputs, subsequent imports, disposal and a prism of volume 30.
1973 tests passed in pnpm check, four WebKit conversions and round
picks passed per mode. After restoring the retained kernel, 50 direct
tests passed. Alternating both bridges, median of 11 warm calls in ms
including encoding, with byte-identical STEP exports on these models.

| Development input | Previous | Direct bytes |
|---|---:|---:|
| abc 3047 | 3.575 | 2.514 |
| abc 1356 | 47.043 | 43.747 |
| nist ctc 04 | 26.661 | 21.216 |

Discarded a separate trial sharing polynomial rows during spline
inversion. A two-span test took 631 patch lookups before and at most
90 after. All 99 accepted development imports produced byte-identical
BREP text and the other 12 returned the same refusals. Native timing
across the 99 did not improve (203.76 to 205.08 ms). Six alternating
runs of 13 imports each on 1356 rose from 28.70 to 32.69 ms. Removed
the trial and rebuilt the Bezier module at 2bf503c. The full trial
regression does not determine the retained baseline.

Of 160 development cases solved by OCCT WASM alone, 58 first fail
while reading seven STEP inputs. These are counts of blocked tests,
not guaranteed gains. abc 307 has a missing parameter curve (11).
785, 2293 and 3475 exceed one period (6, 6, 5). 2326 has an open
parameter wire (10). 2710 and 4058 fail shell closure (11, 9).
Twenty-eight of those 58 tests are booleans. Another 26 cases
stop at degenerate mesh contact (22 boolean, 4 split). No individual
holdout models were inspected.

### 2026-12-15 R1a, abc 2464

tightvol reproduced 36898.257880673169 mm³ on the STEP reference and
36898.259872641720 on the retained BREP (limit 0.000891). The spherical
face area difference was 0.00039421 mm². The full circle alone contributed
about 0.00039566 mm² between its radially projected 3D edge and the STEP
reader's trim (4096 oriented spherical strips).

Run bench/tools/sphere_trim.cpp on each input with OCCT 7.6.3. Replacing
only that parameter curve in memory at 256 and 1024 intervals gave STEP
volumes 36898.25995828 and 36898.25995843. The BREP moved less than
0.0000005. The 3D circle lay on the sphere within 2.3e-14 mm at samples.
This isolates a reference trim discrepancy without proving the whole solid.
No kernel or checker changes. Original failure retained. No timing run.

### 2026-12-15 NIST reference sensitivity

FTC 07 tight volume difference 0.454057 mm³, limit 0.0391. In memory only,
interpolate the projected circle trims on spheres and ellipse trims on
cylinders at equal parameter intervals. Unwrap against the original UV.
Require sampled 3D projection gap at most 1e-7 mm and old error above 1e-5.
At 256 intervals face 50 alone changes reference volume by +0.099619,
165 by -0.092420. All 18 sphere and 16 cylinder trims together change it by
-0.470495 (1024 intervals -0.470520). Remaining difference 0.016463.
No qualifying trims on bzk. This does not resolve spline surface gaps.

FTC 11 turned intersection rebuilt with cylgrid. OCCT WASM at diagonal
divided by 16000, 32000 and 64000 returned 2, 0 and 0 crossings on the
same BREP. All three meshes closed, oriented and manifold. Both checks
remain failed. No thresholds, geometry or checker changes.

### 2026-12-15 STEP entity lookup

Duplicate IDs silently redirected earlier references. Reject duplicates,
absent digits and u32 overflow. Use a sorted sparse tail for large IDs.
Parsing and iterating two entities ending at 5000000 fell from 772 to
1.17 microseconds (median of three batches of 20). On 100 ABC inputs
the first trial regressed 56.48 to 59.84 ms. Cache repeated names with
full byte equality. Final alternating median of 12 batches 54.53 to
50.96 ms. All 90 successful ABC BREP outputs byte identical, same 10 refusals.

Both trials unchanged across 2908 outcomes vs cylgrid. Development
1262/301/4 and holdout 1019/309/13 pass/refused/wrong. Nine Rust and
two Bezier import tests passed. Bezier WASM string imports in ms, median
of 13 after two warmups under load, previous / new / OCCT WASM.
3047 2.43 / 2.20 / 56.47, 1356 34.97 / 34.64 / 642.13, ctc 04
16.75 / 16.36 / 178.07. Ctc 04 has 517 solid faces in both readers.
OCCT also returns a separate planar face outside the solid. Open shell
import remains incomplete. Solid tight volumes differ by 0.00939 mm³.

### 2026-12-15 E1a signed taper

Previously every nonzero taper refused. Local Bezier 60a7a937 uses a
frustum for a disk and gplane taper for convex polygons. Signed distances
and angles match analytic volumes and OCCT. Collapsed caps refuse.
Median of 41 warm calls after nine warmups, height 5 and 8 degrees, ms
bzk / OCCT WASM. Disk 0.00371 / 0.37842, rectangle 0.01225 / 0.68263.
pnpm check passed 1979 tests. WebKit extrude-result passed three scenarios
in each mode, covering straight cuts. Draft tested through the API and
rebuild. No library change or corpus rerun.

Next case, concentric radii 6 and 2, height ±5. OCCT at +2 and -2 degrees
gives 480.713458 and 524.596191 mm³ in both directions. These match
pi times 5 times (32 minus 8 times the signed radial inset). bzk refuses.

### 2026-12-15 E1b annular draft

Bezier 0b495363. Formerly refused. Signed circular taper with multiple
bores checks both caps. Replaced mesh centroid (error 0.000265 mm on
the 10 mm ring at 2 degrees) with signed frustum moments, including
rims split at STEP seams. Area, volume and centroid match after import
by both readers. Median of 41 warm calls, height 5 at 8 degrees, bzk
0.00929 ms versus OCCT WASM 1.17333 ms. 1981 tests passed and three
WebKit straight extrusion scenarios passed in each mode. Library unchanged.

E1c probe. 12 by 8 rectangle with a central radius 1 bore, height 5.
At +5 and -5 degrees OCCT matches analytic 413.950131 and 515.181482
mm³. bzk refuses the mixed loops.

### 2026-12-15 E1c drafted plates

Previously refused. Local Bezier ffa59afb drafts convex polygons with
round bores, checking side and bore clearances at both caps. Signed
tetrahedra and frustum moments replace mesh estimates (area error
0.000328 mm² on the +5 degree reference). STEP round trips in both
readers agree on volume, area and centre for forward and reverse pulls.
At 8 degrees, height 5, one bore, 41 warm calls under load gave median
0.0445 ms bzk and 5.213 ms OCCT WASM. 1985 tests passed and three
WebKit straight extrusion scenarios passed in each mode. Library unchanged.

### 2026-12-15 E1d shared circular rim

Bezier 557d542c. Two concentric regions at +2 degrees formerly refused.
Separate unconnected shells gave four missing edge names. Sharing the
rim and vertex preserves all names and two solids. Radii 6 and 2, height
5 give 538.219596 mm³ and seven faces in both readers. STEP round trip
preserves the solids and volume. Fuse median after warmup over 41 calls
under load 0.0344 ms bzk / 24.449 ms OCCT WASM. 1987 tests passed and
three WebKit extrusion scenarios in each mode. Library unchanged.

At -2 degrees bzk still refuses. OCCT returned one solid, 582.102330 mm³.
Cap areas at z=0 were 100.530965 and 12.566371 mm². At z=5 they were
104.919238, 4.388273 and 10.468010 mm². The overlapping annulus is its
own face. Do not return two intersecting solids.

### 2026-12-15 E1e expanding circular profiles

Bezier 63b7d6be. Negative draft previously refused. Both pull directions
and both operand orders now match the six reference areas, total volume
and centroid. Both readers recover one solid after STEP exchange. Named
edges and faces agree. The overlap has two parents. The reference case
above took 0.0238 ms bzk versus 22.35 ms OCCT WASM for fuse alone
(median of 41 warm calls under load). 1987 tests passed and three WebKit
extrusion scenarios per mode. No standalone library change.

Next probe, 12 by 8 plate and central radius 1 disk, height 5, -5 degrees.
bzk refuses contact. OCCT returned one solid with nine faces, volume
525.020043 mm³, area 419.809412 mm² and centre height 2.572470 mm.

### 2026-12-15 E1f expanding plate plug

Bezier 3c0d2430. Previously refused. Nine faces and the E1e plate
reference values reproduced. Both operand orders, STEP readers, names
and a neighbouring bore checked. Fuse median of 41 warm calls, bzk
0.03825 ms and OCCT WASM 12.80529 ms. 1989 tests passed and three
WebKit extrusion scenarios in each mode. Library unchanged.

E1g probe. Centre a 6 by 4 hole in a 12 by 8 rectangle. Height 5,
angles ±5 degrees. OCCT volumes 294.383502 and 425.616498 mm³ match
5 times (72 minus 150 times the signed tangent). bzk refuses.

Bezier bbb806cf reproduces both volumes, areas and centres in either
pull direction. Both STEP readers, face names and two openings checked.
Median of 41 warm extrusions at +5 and -5 degrees respectively, bzk
0.059 and 0.041 ms, OCCT WASM 1.648 and 1.678 ms. 1991 tests passed
and three WebKit scenarios per mode. Filling both regions still refuses
in pure bzk. Library unchanged.

### 2026-12-15 E1h standalone frame draft

Cap order independent. Refuse mismatched end planes, touching walls
and uncertified separation. All 35 Rust and 1991 Bezier tests passed,
three WebKit extrusion scenarios per mode. All 2908 outcomes unchanged
vs idfast. Development 1262/301/4 and holdout 1019/309/13 passed,
refused and wrong. E1g warm medians repeated at +5 and -5 degrees
in Bezier bf17a92a, bzk 0.02854 and 0.02300 ms vs OCCT WASM 1.83112
and 1.67846 ms. This measures one rectangular frame only.

### 2026-12-15 I2b native STEP import stages

Instrumented release copy of 31d83cf. Nine warm medians in ms after
one warmup, input bytes resident. Independent column medians include
timer overhead. Total includes dropping the decoded file.

| ABC | Parse | Shell lookup | Topology | Poles and seams | UV wires and curves | Tolerances and cleanup | Closure | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1356 | 3.216 | .036 | 2.388 | 5.194 | 11.489 | .067 | .745 | 23.821 |
| 3047 | .709 | .010 | .113 | .148 | .075 | .036 | .001 | 1.228 |
| 220 | 2.569 | .040 | 1.014 | .113 | 1.514 | .134 | .004 | 5.946 |

Separate debug run on 1356 spent 15.70 ms fitting 453 spline trims
and 0.43 ms fitting 321 lines across stages. 1216 refused a missing
parameter curve. Cold open and display times remain unmeasured.

### 2026-12-15 I2c and R1c STEP projection and coordinates

6421a8a. A tilted cylinder section required 709 fit samples before and
487 after, same 124 pieces and deviation. The 360 synthetic projections
retained all poles, knots and deviations. b2f0092. Replacing the lower
x coordinates of a 4 by 3 by 4 box with missing values moved a wall
and yielded 60 instead of 48 mm³. The reader now refuses that input.

Combined run vs 31d83cf. All 90 accepted ABC imports byte identical,
same ten refusals. 37 Rust tests and 53 focused Bezier checks including
the timing probe passed. Discarded the interrupted run and a run where
tightvol could not load libTKBRep and empty output read as zero.
Repeated with local OCCT 7.6.3 libraries for the checker. All 2908
outcomes unchanged, development 1262/301/4 and holdout 1019/309/13
passed/refused/wrong.

Summed import ms on shared timed passes, native before / after / OCCT
WASM, development 98 pairs 155.61 / 134.69 / 4038.43, holdout 82 pairs
98.28 / 87.78 / 3117.85. Separate runs under varying load. Bezier WASM
string import medians, 13 alternating calls after two warmups, same
column order with both bzk versions in WASM. ABC 1356 32.67 / 28.86 /
594.26, ABC 3047 2.109 / 2.114 / 55.74, CTC 04 16.05 / 14.89 / 166.89.
The CTC 04 standalone face remains absent in both bzk versions.

### 2026-12-15 R1d and R1e STEP spline and unit checks

R1d previously accepted missing rational weights and truncated fractional
multiplicities. Check both axes and the full weight grid before evaluation.
Weighted line and surface midpoints have x = 2/3. All 90 accepted ABC
imports byte identical and 10 refusals unchanged. 40 Rust tests passed.

R1e a preceding metre context changed a 2 mm box to 2000 mm. Respect the
solid representation and reject inconsistent scales. OCCT 7.6.3 confirmed
box volumes for hecto, deca, kilo, milli and micro. 99 accepted ABC and
NIST outputs byte identical, 12 refusals unchanged. 43 Rust tests passed.
Each step passed 53 Bezier checks including the timing probe. Each full
run unchanged vs b2f0092, development 1262/301/4, holdout 1019/309/13
passed/refused/wrong.

Warm Bezier STEP medians in ms under load, 13 alternating calls after
two warmups. Before / after / OCCT WASM. R1d ABC 3047 2.12/2.09/59.25,
1356 28.20/28.26/580.95, CTC 04 14.86/14.77/166.51. R1e ABC 3047
2.14/2.31/61.27, 1356 29.16/29.25/600.92, CTC 04 14.68/14.46/165.80.
A separate 101-call repeat on 3047 measured 1.836 to 1.917 ms. Retain
the unit checks for correctness and revisit their cost.

### 2026-12-15 I2d STEP record traversal

Iterate slots in numeric order without a second lookup. Scanning 50000
names, median of 25, dense 55 to 34 microseconds, sparse 1828 to 131.
Bezier WASM warm imports in ms, ABC 3047 / 220 / 1356. With ids shifted
by 100000000, median of 31 alternating runs, 2.738 to 2.555, 11.094
to 10.278, 31.458 to 30.993. Original ids, median of 101, 1.947 to
1.953, 8.205 to 8.158, 28.905 to 28.906. No material dense gain.
44 Rust tests and two Bezier import tests passed. 99 development BREP
outputs byte identical, 12 refusals unchanged. All 2908 outcomes
unchanged vs 3e9038b, development 1262/301/4 and holdout 1019/309/13
passed/refused/wrong.

### 2026-12-15 I2e rigid STEP placements

A repeated 2 by 3 by 4 part used to return a single unplaced solid.
The initial transform order failed for a shifted or rotated source
frame. Expressing the target in the source frame matched OCCT WASM
volume, area and centroid for eight frame combinations. The pair has
48 mm³, 104 mm² and centre (13.5, 1, 2) mm for the default source.
Native OCCT 7.6.3 confirmed volume. Warm Bezier median of 31 imports
after two warmups, bzk 0.162 ms and OCCT WASM 3.900 ms on this pair.

49 Rust tests including cylinder seams, round trip and orphan refusal.
53 Bezier checks including the pair, plus the eight-frame comparison.
Both runs unchanged vs 25e938e on 2908 outcomes, development 1262/301/4
and holdout 1019/309/13 passed/refused/wrong. Final development BREP
comparison 99 byte identical and 12 unchanged refusals. The importer
builds each prototype once and materialises each occurrence separately.
It preserves geometry only, without an editable assembly tree.

### 2026-12-15 I2f nested STEP occurrences

Two copies of the rotated pair previously refused. Four solids now
match native OCCT 7.6.3 volume 96 mm³ and OCCT WASM area 208 mm²,
centroid (149, 13.5, 2) mm. Cyclic placements refuse. Warm Bezier
median in ms, bzk / OCCT WASM on this example, 31 calls under build
load 0.517 / 4.042, repeat with 101 calls 0.195 / 2.186.

51 Rust tests and 53 focused Bezier checks including the assembly.
99 byte-identical development BREP results and 12 unchanged refusals.
All 2908 outcomes unchanged vs ce7892d. Development 1262/301/4 and
holdout 1019/309/13 passed/refused/wrong.

### 2026-12-15 I2g and I2h STEP maps and scales

Both previously refused. I2g repeated mapped boxes now match OCCT
WASM centres for standard, translated and rotated source frames. Native
OCCT 7.6.3 volume 48 mm³ for all three. Warm Bezier medians in ms on
31 imports after two warmups, bzk / OCCT WASM, 0.157 / 4.167,
0.136 / 2.157 and 0.093 / 2.049 respectively.

I2h centimetre parent with millimetre parts, same protocol. Map
0.155 / 3.859, direct pair 0.097 / 2.110, nested 0.112 / 2.136.
Six mixed cases agreed on area and volume. Five centres matched OCCT
WASM. For the nested centimetre parts in millimetre parents, OCCT WASM
gave (145, 1.25, 20). Native OCCT centres (90 or 190, ±5, 20) confirm
the analytic and bzk aggregate (140, 0, 20) mm, volume 96000 mm³.

53 then 56 Rust tests passed. Each Bezier run passed 52 existing checks
plus the placement probe. Both full regressions unchanged vs df65585,
development 1262/301/4 and holdout 1019/309/13 passed/refused/wrong.
Each development import comparison 99 byte identical, 12 refusals unchanged.

### 2026-12-15 I2i direct occurrence placement

1000 mapped boxes allocated 13245033 then 9189033 cumulative bytes
in the debug allocator probe. Warm Bezier medians in ms on 13 rotating
runs after two warmups, previous / current / OCCT WASM. Two boxes
0.241 / 0.209 / 4.257, four nested boxes 0.226 / 0.226 / 4.416,
1000 boxes 3.584 / 2.775 / 19.179. Checked volume, area and centre x.

57 Rust tests including byte comparison on a seamed cylinder and 53
Bezier checks including the timing probe. 99 development BREP results
byte identical, same 12 refusals. All 2908 outcomes unchanged vs
a3b8d7e, development 1262/301/4 and holdout 1019/309/13 passed,
refused and wrong.

### 2026-12-15 I2j and I2k Cartesian STEP operators

Previously refused. Native OCCT 7.6.3 and OCCT WASM confirm rigid
mapping targets apply directly, including shifted and rotated map
origins. The two boxes have volume 48 mm³. Warm Bezier medians in ms
over 31 calls after two warmups, bzk / OCCT WASM. Full frames with
standard, shifted and rotated origins 0.170/4.451, 0.092/2.463 and
0.091/2.296. Translation 0.075/2.321. XY and XZ pairs 0.430/4.039
and 0.090/2.106, tilted 0.074/2.032 and 0.072/2.044. YZ-only stays
refused. Native OCCT ignored the rotated Y direction in the probe.

59 then 60 Rust tests passed. Each Bezier run passed 53 checks including
the comparison. Each development comparison retained 99 byte-identical
BREP outputs and 12 refusals. Both regressions unchanged vs f6d60e5,
development 1262/301/4 and holdout 1019/309/13 passed/refused/wrong.

## I2m — Bezier STEP reuse

Local CAD 6c1cb81e. Missing kept import reproduced, then 67 focused and
1992 full checks passed. On 1000 placements (volume 24000), warm medians
of 31 calls after two warmups were 2.605 ms for reparsing, 0.275 ms with
text hashing and 0.0012 ms by key. In-memory body acquisition only, no
display, disk persistence or OCCT comparison. Zero live handles after disposal.

## I2l — STEP placement defaults

Verified eight two-box frames (volume 48, area 104, transformed centres)
against native OCCT 7.6.3 and OCCT WASM. Missing X for tilted normals
remains refused. Warm Bezier medians in ms (31 after two warmups under
build load), bzk/OCCT WASM, both omitted 0.369/2.693 (7.3x), X only
0.087/1.922, normals +Z +X +Y -X -Y -Z respectively 0.074/1.995,
0.070/2.085, 0.066/2.007, 0.064/1.866, 0.063/1.797 and 0.065/1.772.
61 Rust and 53 focused Bezier checks passed. Development BREP comparison
unchanged (99 byte-identical, 12 refused). Same outcomes as I2k, development
1262/301/4 and holdout 1019/309/13 passed/refused/wrong.

## I2n, I2o — STEP source IDs and placed part metadata

62 Rust tests passed. Development BREP comparison unchanged (99 identical,
12 refused). No outcome changes vs I2l, development 1262/301/4 and holdout
1019/309/13 passed/refused/wrong.

Local CAD 5890e826 passed 77 focused and 1994 full checks. Two WebKit STEP
scenarios passed serially in bzk, hybrid and OCCT after a parallel hybrid
undo timeout. A labelled prototype produced 1000 names with six faces each.
A product attached only to the parent assembly does not name its children.
With the store cleared each call, warm medians over 31 calls after two warmups
were 2.597 ms for geometry and 3.799 ms including retention and metadata
with a supplied key. No per-occurrence style overrides or disk persistence.

## I2p — first display in Bezier

1000 placed boxes, 12000 triangles and 12000 edge polylines in both readers.
Medians in ms of seven after two warmups, precomputed file key. STEP read,
solid groups, mesh, outlines and total (median measured separately) for bzk
including metadata 3.97/0.40/15.75/3.59/23.83, OCCT WASM plain import
19.27/2.64/181.58/10.98/214.94. No worker transfer or rendering. Restoring
bzk by key still took 19.30 through outlines because each handle remeshed.

## I2q — restored STEP display

Local CAD 468d8b7c. I2p setup, restored through outlines 19.30 to 1.77 ms
(10.9x), including mesh 0.52 and outlines 0.81. Same counts. Fresh totals
24.92 bzk vs 216.48 OCCT WASM (8.7x). Cache limited to the last result
per operation up to 4 MiB each. 40 focused checks including measurement,
1995 full tests and the STEP WebKit smoke test in bzk and hybrid passed.

## I2r — first display of planar assemblies

CAD 07c0646d. I2p setup, 1000 boxes, fresh through outlines 24.92 to
17.43 ms vs 219.02 ms OCCT WASM (12.6x). Read alone 4.02 vs 19.53 ms
(4.9x), mesh 11.32 vs 184.49 ms, outlines 1.60 vs 11.59 ms. Kept 1.68 ms.
Batching applies to contiguous planar solids with straight edges up to
65536 edges. Display buffers byte-identical on 99 development imports
and three assembly probes, same 12 refusals. 73 focused, 1996 full
tests and two WebKit STEP scenarios per mode (bzk, hybrid) passed.

## I2s — repeated cylinder display

CAD 249d8666. The 1000-cylinder mesh exceeded the old 4 MiB per-call
limit. Sharing the same 16 MiB total reduced restored time through
outlines from 65.54 to 3.66 ms. Fresh 70.22 before, 71.56 after vs
174.20 OCCT WASM (2.4x). Same I2p timing method. Different mesh densities
(bzk 120000 triangles and 2000 outlines, OCCT 164000 and 3000 including
additional lines). 1997 tests and STEP WebKit smoke in both modes passed.

## I2t — circular caps and full cylindrical strips

A tilted cylinder exposed the difference between perturbed triangulation
coordinates and exact rim UVs. Display now shares the seam and cap samples.
Native medians over 11 batches of 1000, in ms, previous labelled vs display:
whole 39.68/4.31, caps 12.50/2.75, wall 29.26/2.99 (each includes edge work).
Measurement and boolean callers retain the original labelled triangulation.

CAD c1f58334, I2s setup. Fresh through outlines 71.56 to 17.25 ms vs 174.04
OCCT WASM (10.1x). Mesh alone 11.35 vs 144.57, read alone 3.56 vs 16.79.
Restored 2.80 ms. Different meshes at default settings, 84000 vs 164000
triangles. Five probes matched the unbatched display buffers. Of 99 readable
development files, 64 changed mesh, none increased unpaired directed edges
or exceeded 1e-5 times max(1, previous area) in per-face area differences.
12 refusals unchanged. 77 focused checks, 1998 full tests, 3 WebKit scenarios
in each mode, 63 Rust tests passed. 99 development BREP results byte-identical.
Same outcomes as I2n, development 1262/301/4 and holdout 1019/309/13
passed/refused/wrong.

## R1f — straight extrusions

CAD cab60163. NaN height returned a handle before the fix. Fifteen invalid
inputs now refuse without a live body. Two separated holes on a tilted disk
gave volume 161π in both directions, also checked with OCCT WASM. Warm ms
for negative and positive distances (51 after four warmups) fell from
0.0147/0.0145 to 0.0082/0.0071 vs 0.817/0.738 OCCT WASM. 77 focused,
2000 full tests and two WebKit extrusion scenarios per mode passed.
Nested circular islands and separate disks are refused by this single-solid
path. Mixed polygon and circle containment still needs a separate check.

## R1g, R1h — mixed rims and polygonal holes

CAD 65837f38. A bore in a notch and an opening spanning both arms of a U
were accepted. Sixteen invalid cases now refuse. Valid tilted profiles
keep both pull directions. Warm medians in ms (51 after four warmups),
previous/current/OCCT WASM for a notched plate 0.0117/0.0111/0.928,
mixed bores 0.0107/0.0117/0.875 and a U with holes 0.0171/0.0188/1.310.
All three volumes matched. 81 focused and 2004 full tests passed. Three
WebKit scenarios passed per mode after a hybrid sketch selection timeout
and a clean repeat. No claim for loops containing arcs or splines.

## R1i, R1j — profile coordinates

CAD 8b07250d. Five invalid curve cases refuse. A six-unit square with a
unit bore at local offsets ±1e9 was misclassified. Translating the area
sum alone gave volume 15.708 instead of 164.292. Recentring all planar
measurements moved a development result by 1.52e-7 relative, discarded.
Anchor only newly extruded caps at risk of cancellation. Both offsets now
match analytic area, centre and volume, with OCCT WASM volume confirmation.
Warm negative/positive offset pulls in ms (51 after four warmups) were
0.0106/0.0097 vs 0.725/0.669 OCCT WASM. Development import measurements
unchanged for all 99 readable files, 12 refusals. 83 focused, 2006 full
tests and three WebKit scenarios per mode passed.

## R1k, R1l — elliptical extrusion boundaries

CAD 091c35b4. Tangency, intersections and nested openings accepted before.
Fifteen invalid cases now refuse. The first subdivision attempt also refused
a valid concentric rim at scale 0.9999998. A bound on the transformed
radius keeps it. All 864 rotation, scale and clearance probes passed.
Unresolved pairs refuse after 8192 intervals. No coverage for partial arcs.
Warm pulls in ms (51 after four warmups), previous/current/OCCT WASM:
ellipse inside box 0.0144/0.0104/0.872, slot inside ellipse 0.0128/0.0111/0.833,
round bore inside ellipse 0.0099/0.0082/0.636. Analytic volumes and bzk
299.4690, 92.5310, 87.9646. OCCT WASM differed at 299.2400, 92.7666,
88.2408. That volume comparison failed. 2011 full checks passed.
WebKit exposed a separate text failure tracked in E1i.

## E1i — disconnected planar regions

WebKit text "Hi" failed on the third extrusion. The first two parts'
combined bounds overlapped the third while each individual box was clear.
Fuse now merges closed straight-sided components with disjoint expanded
boxes, retaining face ancestry. Curved and touching inputs stay on the
existing path. Two fusions of the three outlines (31 warm samples after
four warmups) took 0.051 ms vs 6.645 ms OCCT WASM. Volume 885.293878 in
both. 65 Rust, 88 focused Bezier and 2011 full checks passed. Four WebKit
curve scenarios passed in each mode including the original text case.
Development BREP 99 identical, 12 refused. No status changes vs I2t,
development 1262/301/4 and holdout 1019/309/13 passed/refused/wrong.

## E1j, E1k — separated curved extrusions

The third tilted cylinder and the first pair of ellipses failed to fuse.
Three components now keep nine faces. Two fusions, warm medians in ms
(31 after four warmups) bzk/OCCT WASM 0.0241/2.117 for circles,
0.0195/4.223 for ellipses. Volumes match 60π and 120π analytically.
OCCT WASM returned 378.179 for the latter vs 376.991. Bounds checked
against 360 points and a near-overlap. CAD daf745eb, 67 Rust tests,
89 focused, 2012 full checks, four WebKit scenarios per mode passed.
Development BREP 99 identical, 12 refused. No status changes vs E1i,
development 1262/301/4 and holdout 1019/309/13 passed/refused/wrong.

## E1l — separated spline walls

CAD 0dd5dc42. Three tilted cubic arches now fuse into three solids of
combined volume 90. Previously the first pair failed. Two fusions took
0.0308 ms vs 5.061 ms OCCT WASM (median of 31 after four warmups).
68 Rust tests, 90 focused, 2013 full and four WebKit per mode passed.
Development BREP 99 identical, 12 refused. No status changes vs E1k,
development 1262/301/4 and holdout 1019/309/13 passed/refused/wrong.

## E1m–o, R1m — Bezier curved boundaries

CAD c6ea53e6 fixed a reversed 9.99 bore inside two radius-10 arcs.
Volume alone missed it. Signed integrals checked in both directions.
f2b842da and 5f109f95 reject touching or nested holes and repeated
turns on split circles and ellipses. All 720 combinations matched
analytic acceptance and volume. fea55a7c rejects four previously
accepted collapsed or retraced profiles. Warm extrusion medians in ms
(before/after/OCCT WASM, 101 after four warmups) thin rim
0.0115/0.00871/0.857, split circle validation 0.00967/0.00913/0.897,
split oval 0.0153/0.0145/1.298 and cubic 0.00908/0.00871/0.4175.
Oval volume 117.809725 analytically vs 117.898203 OCCT WASM.
Full checks 2014/2016/2018/2019, four WebKit per mode each, final
96 focused and one native adapter test passed. CAD changes local only.

## R1n–p — conic openings on curved walls

CAD a032e672, 54405c62, a30f48ae reject 9, 10 and 7 invalid
extrusions previously accepted. Bounded chord refinement refuses
unresolved clearance. Two analytical sweeps of 1200 cases each matched
acceptance and volume for circular and elliptical bores across rotated
90°, 180° and 270° segments, both windings, heights and loop orders.
Warm medians in ms (101 after four warmups, previous/new/OCCT WASM)
semicircle 0.00808/0.00858/0.727, near-tangent cubic
0.01196/0.01538/0.745, tilted oval 0.00992/0.01075/0.838.
Last volume 192.42255 analytically vs 192.41859 OCCT WASM.
Focused 98/100/102 and full 2021/2023/2025 passed. Native bridge
test and four WebKit per mode passed each time. CAD only.

## R1q–s — mixed profile contacts

Local CAD a34ef001, f6b7bfde, c1386bf4. Previously accepted 24 invalid
polygon/curve cases, 19 invalid curved pairs and six self-contacts.
The new checks refuse them and preserve narrow clearances. Analytic
sweeps matched acceptance and volume for 1200 polygon cases, 1200
arc pairs and 800 single rims. Median ms before/after/OCCT WASM
(101 after four warmups) 0.01033/0.01483/0.80596, 0.00958/0.01383/0.78517,
0.00796/0.00929/0.40833. Focused 104/107/109, full 2027/2030/2032
and four WebKit per mode each passed. Native bridge test passed.
Unresolved contacts are refused. Adjacent edges still need separate checks.

## R1t, I2u — STEP conversion chains

Invalid length and angle measures previously scaled solids. Seven unit
tests now cover simple and complex records, a seven-link chain, cycles
and conflicting scales. CAD 0cd8e977 checks both import modes and
restoration after refusal. Prism volume 30 mm³ or 491611.92 mm³ in
inches. Warm medians in ms (51 after four warmups, old/new/OCCT WASM)
mm 0.111/0.110/3.073, inch 0.061/0.074/1.664.
72 Rust, 110 focused, 2033 full checks passed. STEP import passed in
both browsers and modes. WebKit skips the OPFS test. Chromium OPFS
passed in hybrid only. Pure bzk retains one in-memory shape and writes
no persistent BREP. Resume with a lossless, versioned kernel codec.
Development BREP 99 identical, 12 refused. No status changes vs E1l
development 1262/301/4 and holdout 1019/309/13 passed/refused/wrong.

## I2v–x — STEP labels, comments and preview units

CAD 696e8f25, d1ed3342, b7c72265. Quoted IDs no longer change face
colours. Labels containing delimiters and comments no longer break
the cylinder preview. A foot now previews as 304.8 mm instead of 1 mm.
Mixed scales, cycles and incompatible conversion values skip the preview.
Median for 5000 labelled parts 8.88 to 9.60 ms. Preview of 100 boxes
17.99 to 16.98 ms (21 warm runs each). Full checks 2034/2035/2037,
22 focused checks and STEP import in WebKit in both modes passed.
The OPFS test is skipped by WebKit.

## I2y — oriented faces

CAD 36dcb139. Six oriented faces previously gave an empty box preview.
The outline now matches the direct box and both inherited and explicit
face colours survive. 24 focused and 2039 full checks passed. WebKit
STEP import passed in both modes. OPFS skipped there.

## I2z–ac — STEP assembly previews

CAD 47fb6abf, 1577ccbf, b4918614, 01c62b54. A 40-level assembly
previously stopped after 34 transforms. Now 1000 levels compose and
cycles return no preview. Rotated source minimum changed from (2,-33,1)
to (-3,-32,1), matching bzk and OCCT WASM. Five signed axis defaults
were wrong. All 96 rigid variants now match bzk bounds. Median preview
of 100 boxes 13.46 to 13.39 ms over 21 warm runs. Full checks
2042/2045/2048/2050, 35 final focused and WebKit STEP import in both
modes passed. WebKit skips OPFS. Local adapter only.

## I2ad–ag — STEP frames, reversed edges and mixed units

CAD abecdf98, a8c0e551, 727fb61a, eda353e7. Relationship comments
previously lost placements. Reversed quarter arcs could span three
quarters. Mixed contexts previously produced no outline. Now 288
placement and scale combinations match bzk bounds, including 192
mixed-unit variants. A nested translation also matches. Median for
100 preview boxes 13.44 to 13.47 ms (21 warm runs). Full checks
2052/2054/2058/2060 and 45 final focused tests passed. WebKit STEP
import passed in both modes each time. OPFS skipped there. CAD only.

## R1u, I2ah–an — STEP trim direction and placed metadata

A reversed trim plus reversed edge used to refuse a quarter sector.
Descending parameters now give 75π/4 in both readers. Median warm
Bezier import 0.126 ms vs OCCT WASM 1.877 ms (51 runs). Plain input
0.130 to 0.128 ms. With contradictory ascending trim bounds bzk uses
edge vertices (58.905) while OCCT gives 19.635. Bound validation remains
open. Rust 76 passed. Development 1262/301/4, holdout 1019/309/13
(pass/refuse/wrong), no transitions. 99 development BREP outputs
byte-identical and 12 refusals unchanged.

Local CAD df81fa7c, 6e014710, 4cb9d0d1, 110020d3. Incomplete conics
and poles now give chords, overflow refuses. Preview of 100 boxes
13.56 to 13.68 ms. CAD 5aed35e7, 969668f6, f54c376a handle ambiguous
names and skip signature matching by source ID. Metadata for 1000
placements of 500 faces each, half unknown: unstyled 7.66 to 0.043 ms,
one face override 7.92 to 0.397 ms, solid colour 7.65 to 0.172 ms
(21 warm medians). Across 111 development files the metadata matched
and total scan time was flat (4.847 to 4.845 s). Discarded regex
prefilter (4.92 to 5.43 s) and direct prefix checks (4.86 to 4.84 s).
Full CAD checks 2062/2064/2064/2067/2068/2069/2069 passed.
WebKit STEP import passed with bzk and hybrid, OPFS skipped there.

## I2ao–aq — STEP style precedence and colour variants

Local CAD d2eee0e2, 1a36efc2 and 60965cd5. Reversed definition order
previously lost overrides. A rooted chain now preserves its last
colour, including black. Named and rendering colours resolve without
using curve styles or unrelated properties. Metadata matched across
111 development files (4.86 vs 4.89 s, single scan each). Full CAD
checks 2070/2071/2072 passed. The socket screw timeout passed alone
and on full retry. WebKit STEP import passed with bzk and hybrid each
time. OPFS skipped there. No kernel changes.

## R1v, I2ar–au — STEP shell topology and preview

Incomplete topology could panic, missing orientations defaulted to
forward and an empty shell could add a phantom solid. All four Rust
regressions now pass (80 total). Development 1262/301/4 and holdout
1019/309/13 pass/refuse/wrong, no transitions. 99 development BREP
outputs byte-identical, 12 unchanged refusals. Warm sector import
0.129 to 0.127 ms vs 3.531 ms OCCT WASM, 51 measured runs.

Local CAD 170ae0dd, 4cf03f77, b1df7cf4, c9073d75. Nine malformed
variants leave the previous solid available. Shell colours stay on
their own faces. Metadata unchanged across 111 development files.
A faceted tetrahedron now previews six distinct edges and two open
triangles show five. No editable faceted import yet. Preview median
for 100 boxes 13.85 to 14.01 ms. Full checks 2073/2074/2075/2076
passed and WebKit STEP import passed in both modes. OPFS skipped.

## R1w, I2av — STEP geometry checks

Mixed files lost faceted or CSG bodies. Short analytic records could
panic and a zero-length vector was accepted. These cases now refuse.
Offset chains resolve iteratively and cycles refuse. Rust 84 passed.
Development 1262/301/4 and holdout 1019/309/13 pass/refuse/wrong,
no transitions. Development BREP comparison 99 identical, 12 refused.
Local CAD 70813932 retains the previous shape across 16 bad inputs.
Warm sector import 0.129 to 0.128 ms vs OCCT WASM 3.153 ms (51 runs).

## R1x–z, E1p — Bezier motions and profile frames

Local CAD fe9b0681 and bda8f136. Fourteen invalid motions and six
cross-body corner queries previously returned handles. Now none do.
Rotation/translation medians 6.33/4.62 to 4.62/4.46 µs vs OCCT WASM
73.83/11.37 µs. CAD 00ae9a02 and a35221f2 validate section frames
and sweep connected straight spines. Three segments previously refused.
Both directions give volume 48π. One/three segments 5.54/7.50 µs
vs OCCT WASM 502.54/432.79 µs (101 measured runs each).

## R1aa, I2aw — Bezier conic outlines

Local CAD 17d58822 and 50da9975. Ellipse sag/turn 0.02165 mm/0.778 rad
now within 0.0002 mm/0.04 rad. Circular sag was 0.000376 mm. A request
above 65536 segments per conic refuses. New-body edge extraction
ellipse/circle 0.013/0.044 to 0.155/0.054 ms vs OCCT WASM 282.3/45.0 ms
(51 medians after rerunning the temporary timing probe separately).
Twelve scale and deflection combinations preserve restored and reordered
ranges. CAD checks 2076/2077/2078/2081/2082/2083/2084 passed. WebKit
STEP import, rotated grounding, circle, arc and ellipse passed in both
modes. WebKit skipped OPFS. CAD changes local only.

## R1ab, I2ax — STEP placements and radii

Explicit bad axes and invalid scaled radii now refuse. Omitted axes and cone apex remain valid.
86 Rust tests passed. No outcome changes from 5da5301. Development 1262/301/4,
holdout 1019/309/13 pass/refuse/wrong. Development STEP bodies 99 identical, 12 refused.
Local CAD 0acf562f checks eight invalid inputs and recovery. Warm sector median
0.126 to 0.127 ms vs OCCT WASM 3.326 ms (51 runs).

## R1ac–ad, I2ay–ba — Bezier display and preview

Local CAD fa0d1bc4, 260b7f0c. Cubic sag/turn 0.000731 mm/0.12435 rad
now within 0.0001 mm/0.02 rad. Default arch 138 to 42 points, 16.29 to
7.87 µs. Fine arch 138 to 618 points, 10.08 to 29.5 µs. Three bridge tests
passed. For 99 development imports, 12 refusals, no line count changes.
Default 116367 to 90672 points, 10.63 to 10.45 ms. Fine 408354 to 413711,
19.74 to 21.70 ms. CAD 155d659c keeps preview vertices attached.
88c23fec traces shared rims once. Synthetic 250 arcs, 31 warm medians,
one representation 0.422 to 0.409 ms, 32 representations 6.589 to 2.003 ms.
WebKit STEP and ellipse/spline cases passed in both modes. OPFS skipped.

## E1q — STEP pocket edits

Local CAD 32273b31. Nine rebuilds with radius 5/9/5 at depths 7/15/20
preserve the wall name within each depth and analytical volume through STEP.
Warm batch median including checks and export/reimport 10.45 ms vs OCCT
WASM 139.36 ms (nine batches). CAD checks 2085–2089 passed. The adapter
still lacks importIges, meshPacket and adoptMeshes. splitForMeshing returns null.

## I1a — STEP edges ending at a spline pole (web, base a89ebe1)

Four development files (307, 1216, 1920, 4286) refused with "an edge has no
parameter curve" where an edge ends on a collapsed boundary line of a B-spline
surface. At the pole the parameter along the line is free; the inversion picked
any value on it (307: v 0.167 instead of 0) and the Hermite fit could not follow.
Changes, each with a switch: the end takes the curve's own limit, extrapolated
from points at 1e-4 and 1e-5 of the span and checked to map to the same point
(BZK_NO_POLE_LIMIT); a degenerate edge joins the two uses meeting at the pole,
only on a domain boundary whose whole segment collapses (BZK_NO_SPLINE_POLE);
fits with at most two failing pieces after 12 rounds continue to 40 rounds
(1216, 4286: square-root approach to a boundary; BZK_NO_MORE_ROUNDS); the mesher
keeps inner points out of the wedge between a pole line and the nearest boundary
points off it, and rows across a wide pole match its samples (BZK_NO_POLE_ROWS).
The 2026-12-10 attempt failed on the display mesh: the pole faces of 307 are
2.2° wedges, and a grid row ending at the line got the same triangle to the pole
on both sides.

Development 1262/301/4 to 1268/292/7 pass/refuse/fail, no other status change.
307 gains import, STEP round trip, display mesh, oblique split, shifted cut and
12 holes (OCCT native and WASM pass all six). The three new failures are the
imports of 1216, 1920 and 4286; both OCCT baselines fail the same three with the
same reasons. occt-wasm meshes OCCT's own import of each with as many bad edges
at the poles (1920: 12 and 12, 1216: 8 and 7, 4286: 3 and 3; 1920 identical at
one eighth of the deflection). These are reference mesh failures, not kernel
defects; they still count as failures. All 352 parameter curves of bzk's 1216
lie within their edge tolerance (pcdist); 200 of OCCT's do not, up to 1.1 mm,
which explains the 2.2e-6 volume difference. 4286 keeps the file's 74 faces
(OCCT 75). Holdout (aggregates) 1019/309/13 to 1037/291/13: 18 refusals now
pass, no other change. Display mesh timing unchanged on the 95 common cases
(alternating runs 262-267 vs 264-266 ms total). Test: kernel/tests/spline_pole.rs
(fails with BZK_NO_POLE_LIMIT). Tool: bench/tools/polewire.

## Two experiments before the role split (not kept, on db4f98b)

Import tolerance gate: refuse a STEP file whose largest vertex tolerance exceeds
1e-4 of its size. Development: 4058's two wrong results (mesh, STEP) became
refusals, but its import, boss and pocket passes were lost too (wrong 11 to 9,
keep -3). Superseded by the shell closure guard on kernel/integration.
Tangent continuation refusal for fillet and chamfer: OCCT carries a blend along
edges that continue the picked edge within about 0.1 rad (measured: a turn of
5.72° propagates, 5.75° does not; blend_fuzz seed 71 case 23 differed by 5.5e-5
in volume for a 2.9° turn). Refusing every blend with such a neighbour lost 20
development passes whose references match a single-edge blend, so the rule as
written is wrong; the condition must follow OCCT's propagation test (tangency of
the faces along the chain), not the edge directions alone. Patch kept outside
the repository.

## B1w — corner tolerance; WebAssembly measured warm (2026-12-17, web)

Corner crossings: two edges meeting at a vertex can cross in the face's parameters
just beside it, where an edge end meets its vertex only within tolerance at a
grazing angle (3047 fuse-turned, exact path with BZK_TIGHT_TOUCH: an ellipse of a
plane nearly parallel to a cylinder's rulings starts 4.1e-7 from its vertex, the
input line edge being 4.9e-8 off its cylinder; the pcurve crosses the neighbouring
line edge 2.4e-7 in u inside the face). BRepCheck reported SelfIntersectingWire
although the vertex tolerance (4.15e-7) covered the end gap; with 1.5 times that
tolerance the faces are valid. `GBrep::fix_tolerances` now also grows a vertex to
cover such a crossing of its two edges' pcurves when it lies within ten times the
vertex's tolerance (BZK_NO_CORNER_TOL); a crossing farther away is left for the
checks. Development: 1441 cut-turned FAIL -> pass, no other status change.
BZK_TIGHT_TOUCH stays off: with it 3047 fuse-turned passes (145 ms, OCCT about
1.6 s) but 2920 fuse-turned is still invalid (void shells; OCCT fails it too).
Tool: bench/tools/wirexing (pcurve crossings, vertex gaps and ShapeAnalysis points
of the wires BRepCheck rejects).

Slow fallbacks examined (not changed): 307 turned (exact path: plane against a
rational spline; mesh path: a circle passes 3.8e-3 outside a cylinder, closer than
the mesh, and a spline edge's crossing lies beyond the edge's end); 2862 turned (a
line 2.5e-3 from a cylinder, inside the 1e4 tau touch band; with the tight band the
crossings do not pair); 220 and 746 (extrusion and spline pairs, no exact section);
1441 intersect (an edge ends on the other surface). All are near misses: the
exact section needs a tolerant treatment of close passes, not more mesh.

WebAssembly measurement. The first full lab-wasm run (cold: a new node process per
case) gave 5.5x geometric mean over occt-wasm with OCCT for refusals (native: 11.7x
over occt-native), 10 crashes and bzk-wasm 2.46x slower than bzk native, while
occt-wasm is 1.06x occt native. Two causes:
- occt-wasm runs in the bench worker for all cases, so V8's optimised code for it
  stays warm; lab-wasm compiled and tiered up the module anew for every case.
  New driver lab-wasm-warm: one module compiled once in the worker, a fresh instance
  per case, as Bezier keeps the kernel in a long-lived worker. On 73 cases warm
  bzk-wasm is 1.40x bzk native.
- The crashes are a Node 22 bug, not bzk: Node's WASI reports external memory
  pressure inside fd_read, which starts a garbage collection that segfaults in
  `IterateTurbofanOptimizedFrame` (core dump). It needs a read in TurboFan code and
  memory pressure, so it is intermittent (never under gdb; --liftoff-only and
  --disable-wasm-trap-handler only moved it). A forced collection before each case
  was not enough (crash after 128 cases). Fix: both WASM drivers wrap the WASI imports
  in plain JavaScript functions, so optimised wasm no longer reaches them as V8 fast
  API calls (the crash case 5 of 5 clean with --no-liftoff). Bezier does not use
  Node's WASI.
Also: wasm-opt -O3 (binaryen 132) on the module gave no measurable gain (not kept);
talc as the wasm allocator instead of dlmalloc: 0.963x time (kept, MIT, wasm only);
kernel/.cargo/config.toml pins simd128 and an 8 MB wasm stack (the default 1 MB has
no guard page).

Refusal time: bzk-run now prints `refused <ms>` before `unsupported`, recorded as
refusedMs. Natively the 292 development refusals spend 51 s before giving up (1356
turned up to 5.2 s, all in the third, finest mesh level). Of the mesh-path passes,
55 finish at level 1, 15 at level 2, 8 at level 3. A mode that stopped at level 2
when a fallback kernel exists was built and removed: Bezier is to run bzk without a
fallback (owner, 2026-12-17), so the standalone kernel is what counts.

## Contact planes: ruled faces and spline blends (2026-12-18, web, opt-in BZK_RULED_SIDES)

Boss and pocket cases refused because a face next to the contact plane could not be put on one
side of it. Now decided exactly for (1) ruled faces whose rulings are parameter lines (cylinders
and cones at any angle, extrusions, splines of one linear span in a direction): the distance is
affine along each ruling, so the face's extremes are its boundary's; (2) splines whose every
active pole block (over open spans and interior knots) holds a pole strictly off the plane, all on
one side (a blend running tangentially into the plane); (3) edge samples inside the coarse band
but beyond 4x the edge's tolerance count as off the plane (the blend's side edges). Single cases:
3904 boss and pocket, 4135 boss and pocket pass (6-16 ms; OCCT 19-26 ms). Not yet regressed on
the corpus: off by default until it is.

## R1ae, I2bb, E1r — STEP cavities

The exporter referenced only the first shell. A centred cylindrical cavity of
radius 5 and length 7 in a 40 × 60 × 15 block vanished on reload (36000
instead of 35450.221286 mm³). Reversed void occurrences now keep their host.
Two box voids, mixed solids, invalid hosts and mapped copies checked.
88 Rust tests passed. No outcome changes from a89ebe1. Development
1262/301/4 and holdout 1019/309/13 pass/refuse/wrong. Development STEP
99 byte-identical bodies and 12 unchanged refusals. Interrupted run restarted.
Local CAD f38bc287 checks 18 cuts on transformed supports. Cross-read both
writers with OCCT WASM. Warm batch medians including edits and round trips
14.77 vs 274.30 ms over nine batches. Host assignment does not certify
that malformed shells never intersect.

## E1s, R1af, I2bc–bd — Bezier STEP supports and output

Local CAD 8f2ca66c and cfd70547. Four support heights retain a named pocket.
Both writers, naming orders and source/ground placements agree on box planes
and resulting pocket names. Millimetre and centimetre cavities retain colour
and grouping through cached reads. Product names take priority over body labels.
CAD 8b9250b9 avoids expanding exported bytes to doubles. One and 64 prisms,
31 warm medians, 0.131/3.560 to 0.094/2.464 ms vs OCCT WASM 1.850/2.695 ms.
Unchanged byte hashes. Reimport counts 1/64 and volumes 30/1920 for both.
Repeated geometry still costs 276486 bytes vs 25140 in OCCT WASM.
CAD checks 2090/2092/2093/2094 passed after separating numeric display calls
from file transfers. WebKit STEP import and rotated grounding/export passed
in both modes. OPFS skipped. CAD stays local.

## I2be–bf — Product labels and colours

Local CAD 9d38d461. Two previously anonymous prisms now retain distinct
Unicode names and RGB overrides in reverse request order. Both readers
recovered ten faces, names, colours and volume 60 from bzk output.
Two independent prisms, median of 31 warm writes 0.139 ms vs OCCT WASM
3.176 ms. The latter file mixed a free product with a transformed child
and bzk refused it as unplaced. A separate OCCT WASM trial using a translated
copy produced only one prism on reload, excluded from timing comparisons.
89 Rust and 2096 CAD tests passed. WebKit STEP import and rotated export
passed in both modes. All outcomes unchanged from dc13dea. Development
1262/301/4 and holdout 1019/309/13 pass/refuse/wrong.

## I2bg–bi — Mixed STEP roots

An independent prism and a translated product from OCCT WASM previously
refused as unplaced. Both now survive with volume 60 and centroid x=16/3.
31 warm reads without reuse 0.268 ms vs OCCT WASM 4.277 ms. In-session
restore 0.0017 ms. Ambiguous assignments and orphan products refuse.
90 Rust tests passed. No outcome changes vs 7bf586f. Development 1262/301/4,
holdout 1019/309/13 pass/refuse/wrong. CAD ddbafada, 2098 checks and
two WebKit STEP scenarios per mode passed. Conflicting labels stay generic.

## E1t, R1ag–ai — Partition history

Local CAD 971bd9a4 and 9253756e. Six through cuts on two stacked imported
solids now retain both named top planes at two spacings. Previously a target
face disappeared. Partitioning a hollow prism now retains its void on both
sides of a selection and reloads at volume 26.25. Three move/remove sequences
keep the surviving support as in OCCT WASM. CAD checks 2100 and 2101 passed.
WebKit through cuts, removal and move/copy passed in both modes.

## R1aj, B1a0–1, E1u — Overlapping STEP blocks

Local CAD c780c083 and 5d45ea45. Original tool picks previously failed after
the first partition. Remapping exposed coincident walls that the mesh refused.
Exact aligned blocks with matching cross sections and interleaved ends now
support cut, union, intersection and paired splits. Checked cap origins across
all axes and both directions, retained tools, untouched third bodies, invalid
self-selection and two edited through pockets. Five stack tests passed on
both kernels. Warm Bezier rebuild medians in ms (31 runs after six warmups,
bzk / OCCT WASM) were cut 0.237 / 11.157, union 0.199 / 11.238, intersection
0.199 / 9.510 and three-body union with targeted pocket 1.026 / 20.783.
These timings cover these fixtures only. 93 Rust tests, 144 focused CAD tests
and 2104 CAD checks passed. Four multi-body and two extrusion scenarios passed
in WebKit per mode. Both regression runs preserved all outcomes vs a7060a0.
Development 1262/301/4 and holdout 1019/309/13 pass/refuse/wrong.

## E1v, R1ak–an — Editing a part in an assembly

Local CAD 4cc71ea9, 18f5ad44, 4654288f, 94e43897, 561157cc. Four blind
pockets on reversed STEP unions matched analytic volumes and moments on both
kernels. Hiding a neighbour previously lost all six visible face names.
Pulls replaced no drawn faces and edge blends and hole radius previews failed.
Selections now follow partition ownership, reject picks on the other piece
and survive repeated whole selections. Hole edits survive reopen and undo.
147 focused tests, 2111 CAD checks and eight WebKit scenarios per mode passed.
Only the host and bridge changed. No new standalone kernel regression run.

Median ms in Bezier, bzk / OCCT WASM, 31 runs after six warmups. STEP union
with blind pocket 0.779 / 18.935. Two-box previews with changing sizes:
fillet 0.155 / 4.246, chamfer 0.116 / 3.697, pull 0.451 / 3.693.
First hide in a fresh session 0.284 / 0.507. Repeated hide after undo
0.224 / 0.121 remains slower. Undo itself excluded from the timing.

## B1c — coincident faces, second round (2026-12-22, web, base f0b8160)

BZK_RULED_SIDES is on by default now (off: BZK_NO_RULED_SIDES). Further, each decided from the
geometry instead of the resolution of polylines:
- Lines and circles in a contact plane meet in closed form (`plane_meets`; off:
  BZK_NO_EXACT_CONTACT). Before, a vertex or edge within twice the polyline deflection of the other
  boundary was refused, although the true gap was 1e2 to 1e3 times the tolerance (2185, 3047, 4250).
- An isolated touch of an edge and a surface outside the face is no contact (BZK_NO_TOUCH_FACE turns
  it off). It was held back by 3047 fuse-turned, which the corner tolerance has since fixed.
- Point in solid with spline, torus, extruded or revolved faces: a box from the poles, then the
  winding number about a mesh, trusted only farther from it than five deflections and only when
  whole to 1e-6 (BZK_NO_MESH_CLASS). 1703, also 1622 split-mid-z.
- An edge that leaves the plane tangentially from an end in it (3815), an in-plane edge crossing the
  tangent edge of a blend (1356): the contact point becomes the event.
- `wedge_loc` saw a blend tangent to the plane as lying in it; it is now turned to the side the face
  is known to bend to (1356 boss).

Development boolean, split, cut12 (955 cases) against 4d8e66f: 18 refusals now pass, no other
change, 0 wrong. The solved contact cases take 1 to 12 ms, the two of 1356 67 and 90 ms and those of 1703 about 70 ms.
Still refused: cross-cylinders-equal (4 arcs at one point), 307 boss/pocket, 1255 pocket, ftc_11
boss/pocket (plane tangent to a torus), five mid-plane splits.
- Exact split, four mid-plane cases (ctc_01, 1002, 1356; 307 as well), split 193/214, 0 wrong:
  a plane through a cone's axis passes its apex (the degenerate edge is cut where h changes sign
  around the point); a section line just outside the face's parameter range (by 1e-7, or the copy at
  a seam) was dropped; an edge taken as on the plane now covers its distance to the cap's plane; a
  spline sampled right on the plane crosses it, it does not touch. Where an edge is half on the
  plane, a ten times wider tolerance is tried (BZK_NO_SPLIT_TOL). A ten times narrower one was tried
  and dropped: it left slivers (1002: mesh not closed).
- Seams moved out of the way (kernel/src/gseam.rs, off: BZK_NO_RESEAM). Turning a full turn of
  coaxial faces with all its edges about its own axis changes no point set and keeps every
  parameter curve valid, so a section refused for an edge in a special position is tried once more
  with the seams elsewhere. Two equal crossing cylinders (seam through the point where the two
  ellipses cross) become exact: 0.5 to 0.6 ms. Test: kernel/tests/equal_pipes.rs, against 16 r^3 / 3.
- Totals for the day, development boolean, split, cut12: 820 to 844 of 955 pass, 0 wrong; cases OCCT
  native passes and bzk refuses: 89 to 66 (corrected: first logged as 834 to 858 and 91 to 66;
  recounted from the result files). Holdout (aggregates, the state before the split and seam
  work): 5 refusals pass, no other change (7 wrong as before).

## STEP refusals looked at again (2026-12-22, web): no change to the kernel

The largest block of missing cases is six STEP files (25 of the 66 above, plus import, mesh, export).
- 2326, 2710, 4058: edges up to 5e-3 (2326) and 1e-2 off their surfaces. OCCT disagrees with itself on
  2326 (split volumes 2699.07 and 2699.80 against 2698.93), so any repair would be a guess at the
  volume. They stay refused.
- 785 (a thread, one face winding about 20 times): with BZK_MULTI_TURN and BZK_SPAN_GRID it imports,
  BRepCheck valid, and boss, pocket pass. Step and mesh fail on volume, but the reference looks
  wrong: bzk's display mesh converges to 421.20 (420.39, 420.95, 421.15, 421.19 at deflections 1e-2,
  2e-3, 5e-4, 2e-4), OCCT's tight integral gives 420.17 for bzk's faces and 421.10 for its own
  import, its default integral 423.05. bzk's parameter curves lie within 1e-7 of the edges, OCCT's
  within 5.3e-4. Both switches stay off; accepting threads needs faces cut per turn and an owner
  decision on the reference volume.

## Freeform faces in the exact boolean, and near misses settled (2026-12-22, web, builds m17 to m26)

Idea: the cases left were booleans the mesh path cannot resolve (thin wedges, spline and extruded
faces). The exact section already had contour and enclosure tracing for freeform faces, opt-in and
rarely successful. Each refusal traced to its cause, one general fix each:

- Near misses: touch band 1e3 tau instead of 1e4 (2862, 2920); short pieces between crossings settled
  by alternation (4314); corners where two edges meet within their tolerances (1441, 3331, 4346).
- Signs without a mesh: voids by exact volumes and ray parity; shells with spline faces by rays from
  both sides of a face (BZK_NO_VOID_SIGN, BZK_NO_RAY_SIGN).
- Two cylinders: where one's rulings do not settle it, the other's (3369, twelve holes).
- Torus sections: several turning points on one meridian (a plane of symmetry), and **a real gap
  closed**: a branch narrower than a sampling step was skipped without notice (746; the wire check
  caught it). Now every interval is covered: h(u, v) is a trigonometric polynomial, its coefficients
  bound how fast h and dh/dv change, and intervals are halved until no turning point fits
  (BZK_NO_TURN_COVER).
- Contours: cells down to 1/64 of the old smallest, crossings down to 0.3 degrees (220, 1255);
  roots where the foot point jumps dropped before the grazing test (1486); a point of a spline
  surface continued past its border is outside (746); parameter periods of closed extrusions (746).
- A section edge ending past the border of a spline face (ftc_07: a file edge 5.3e-3 off its face)
  stays on the border, the offset goes into the edge's tolerance.
- The freeform attempt runs after the coarsest mesh and before the finer ones.

Development set, boolean + split + cut12 (955; OCCT native passes 872): 844 pass at m11, 861 at m18,
867 at m23, nothing lost between them; cases OCCT passes and bzk refuses 66, 49, 43; wrong 0, 1, 3. m24 to m26 so far only on the models named: 220, 1255, 1486 and ftc_07 pass all their
booleans; full run pending.

Six results count as wrong and stay counted: 2920 fuse, 2 cut-shifted, 307 fuse, 746 fuse and
intersect (and any the full run adds). For 2, 307, 746 and 2920 the volumes balance (fuse + common =
2 parts, or cut + common = part) to about 1e-8 relative. In 2 and 746 both OCCT versions fail the same
mesh check with their own results: two faces meet in a wedge thinner than the check's deflection and
their triangles coincide. The checks are unchanged.

Speed: 0.3 to 1.3 s for these freeform cases under load, not yet optimised.

Torus sections, the interval cover (m27, m28): the first version took 0.8 times the least of 96
samples as its clear distance, which is no bound where a touch lies between two samples. Now cells of
v are halved until Taylor bounds settle it, and the distance uses the exact first derivative along u
with a bound on the second only (the 9 x 9 coefficients of h give both). 1640 to 6466 meridians per
pair become 183 to 253; 746 cut-shifted 600 to 670 ms -> 363 ms, cut-turned 660 to 700 -> 452 ms (same
machine load, results valid). Learned: a bound from global sums costs far more in steps than a sharper
one costs per step.

Second development set: corpus/fetch.py --dev2, 100 more ABC models (every 25th, offset 5), no file in
common with the first set or the holdout. Reason: the last holdout run (m25, 843 cases) gained 5 cases
over m7 while the development set gained 29, so the first set no longer shows what unseen models need.

## Shell: every case OCCT solves on the development set (2026-12-22, web)

### Concave edges that meet (gshell_joins.rs, kept)
- What the reference builds: `MakeThickSolidByJoin(solid, faces, -t, 1e-3)` with the default arc
  join, so the offset goes inward, opened faces stay where they are, and a concave edge of the
  solid gets a pipe of radius t round the original edge (the points at distance t from it).
- One plan for all pipe ends instead of a case per corner: round each vertex the faces form a
  cycle, tangent faces count as one, and the kinds of the edges left decide.
  - all concave: arcs of the ball of radius t round the vertex; three or more moved faces add a
    patch of the ball, two join the pipes (a tangent chain). Edges may be arcs (parts of a torus).
  - one concave, two convex: the third moved face cuts the pipe (as before).
  - two concave, one convex: two cylinders of one radius with crossing axes meet in a plane
    ellipse. If the walls lean differently, the wall met second first cuts the other pipe.
  - concave, convex, concave, convex: each pipe is cut by one moved face of the other pair.
- A closed concave circle whose two faces both have a seam at its vertex is a ring as well.
- Development set: 163, 346, 1792, 2259, 3435 pass, also 444, 2094, 2554, which OCCT fails. Volume
  and area agree with OCCT's to 1e-6 relative or better, face counts too (3435: 22 for 21, the ring
  round an edge the file cuts in two stays in two).
- Tests (kernel/tests/shell_concave.rs) against volumes in closed form: boss, boss with a leaning
  wall, rounded, half-round and square pocket, the four-edge vertex.
- Opt-out: BZK_NO_SHELL_JOINS.

### Clearance of the walls (gshell_clear.rs, kept)
- Found while testing: a blind hole over a floor of 1.5 with walls of 1 gave a body whose floor
  passes through itself. The checks looked at wires crossing within one moved face; two moved
  faces passing through each other away from their edges went unseen.
- Now every sampled point of the inner side must keep distance t from every kept face, and every
  sampled point of the outer side from every moved face. Edges are sampled once each, curved faces
  also inside; two flat faces come nearest at a boundary point, so they need no inner samples.
- A first version took the boundary polygons at their word: their chords cut arcs by enough to
  give false alarms (2964, then nine more when the side of an edge was asked at a corner). Points
  near a chord that stands for an arc now ask the edge itself.
- Also checked: every edge of the offset is used once in each direction.
- Opt-out: BZK_NO_SHELL_CLEAR. No passing case lost.

### Moved edges that are neither lines nor circles (kept)
- An edge between two curved walls (a bore opening into a wider one), or a line or circle that
  does not stay one when its faces move, is the section of the moved surfaces: 33 samples solved
  in planes across the old edge, refused where the edge would turn round, then fitted with the
  boolean's own section fit, which also gives the parameter curves.
- A closed edge alone at its vertex leaves the vertex free along the edge; it is taken across from
  the old one.
- 953, 1002, 3215 pass; volumes agree with OCCT's to 4e-7 relative or better.
- The parameter polygons of a face's wires could lie whole periods apart, so a hole in a cylinder
  was not compared with the boundary round it. They are moved together before the checks.
- Test: two bores that meet, against the volume by quadrature. Opt-out: BZK_NO_SHELL_SECTION.

### Apexes and poles (kept)
- A degenerate edge (cone apex, sphere pole) has one use and no curve; it moves with its vertex. A
  cone's apex moves to the moved cone's apex: a hollow's conical tip stays sharp, as OCCT builds it
  (a ball of radius t would touch it only at one distance; the wall there is t / sin of the
  half-angle, thicker than t, so the clearance check holds).
- 630 passes (two drilled holes with conical ends), volume as OCCT's.
- Test: a cone, and a block with a hemispherical hollow. Opt-out: BZK_NO_SHELL_POLES.

### Extruded spline walls (gshell_profile.rs, kept)
- Such a wall moves as the offset of its profile, extruded again. The offset of a spline is fitted
  over the old parameters (cubic pieces, halved until within 1e-10 of the part's size), so the
  parameter curves stay lines. Refused: a profile that is slanted, closed, jumps in curvature, or
  would fold (1 - curvature x t near zero).
- The moved edge on a plane across the wall is the moved profile itself, not another fit.
- 3904 (119 faces, a profile 262 long, walls of 0.0375) first refused with "rim is not a ring": the
  32 chords of the profile strayed from it by more than the wall. Edges now take as many chords as
  keep them within t/20, and the crossing check sweeps the chords in order instead of comparing
  all pairs.
- 3904 passes, 276 faces and volume as OCCT's. occt-wasm's mesher skips one of its faces; the
  checker's native retry confirms the mesh.
- Test: a cubic wall between flat ones, against the area by quadrature.
  Opt-out: BZK_NO_SHELL_PROFILE.
- The moved profile's curve on the plane across it is copied cubic by cubic. A resampled one was off
  by 6e-6 on a profile of 570 pieces, and the edge then fell back to a second fit.
- A wall that draws in to a neck between its own two arms: at t = 0.98 of half the neck the volume
  is the one by quadrature (1e-7), at 1.001 and above it is refused by the clearance check, further
  on by the crossing wires.

### Cost, and what the clearance check may skip
- Instructions per shell (callgrind, m0 -> now): 0123 1.68M -> 3.28M, 1171 0.70M -> 0.77M,
  1313 8.5M -> 14.6M, 1533 1.67M -> 2.70M, 3369 40.3M -> 36.1M, 0890 104M -> 65M, 2920 188M -> 156M.
  Small parts with large arcs pay up to 1.95 times for the check and the finer chords; large parts
  gain from the swept crossing check.
- A moved plane, cylinder or sphere is not asked against the very face it came from: it is at t
  everywhere. Cones, tori and extrusions are, since they can come back to within t of themselves.
- Left: grid points near an arc ask every edge of the face; a box per edge would cut that.

### State
- Shell category, development set (109 with the constructed ones): 49 pass, 0 fail, 60 unsupported.
  Before: 36. None lost. OCCT native solves none of the 60 (it passes 32 of the 109).

## Fillets and chamfers beyond a single edge between planes (2026-12-22, web)

Code: `kernel/src/gfillet_chain.rs` (runs, joints, ends, checks), `kernel/src/gfillet_sweep.rs` (segments
whose section changes). Tests: `kernel/tests/blend_runs.rs`. Switches: `BZK_NO_BLEND_CHAIN` (off, the
state before), `BZK_NO_BLEND_RIMS` (no ball on a hole's rim), `BZK_BLEND_CHAIN` (every blend this way,
to compare with the direct construction), `BZK_CHAIN_FAR` (no limit on the continuation),
`BZK_DEBUG_BLEND` (runs, exits and pieces on stderr).

### One general construction instead of cases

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

### How far a run goes

OCCT goes on over a turn of up to 0.1 rad if every other edge at the vertex is smooth to 0.1 rad.
Here a run goes on only over true tangency; between that and 0.1 rad it is refused.

The benchmark's volume range allows the picked edges plus 4 r^3 (1 + cot^2) per edge for the ends. In 15
or so cases OCCT's own continued result falls outside it and is counted as failed (346, 4003, 3815
chamfer; 65, 890, 1255, 3185, 3369, ftc_10 and others). So: a run is continued only if what the
unpicked edges lose stays below that same allowance, else the picked edges alone are tried, else
refused. **This is a decision for the owner, not geometry**: the threshold is the benchmark's slack,
chosen so that a result far from what was picked is not returned. For Bezier, which gets OCCT's
continuation today, no limit is the matching behaviour. Then the volumes equal OCCT's.

**Decided after the merge (geometry, not the benchmark's slack):** a run is followed to its end by
default; the limit is opt-in as `BZK_CHAIN_NEAR`, and `BZK_CHAIN_FAR` is gone. A kernel must not
take its extent from a tolerance of its benchmark. Cost in the benchmark: fillet 65 to 62 and chamfer
56 to 51 passes, and 15 cases now count as wrong (chamfer ctc_01, ftc_06, ftc_10, 346, 890, 1313,
2052, 3215, 3400, 4003; fillet ctc_01, ftc_10, 890, 2052, 3215). In 12 of them the volume equals OCCT
native's own to 5e-9 relative or better, and OCCT is counted as failed there too; for ctc_01 (both)
and ftc_06 there is no OCCT volume to compare. The check is unchanged. Whether its volume range
should also admit the continued blend is for the owner to decide.

A consequence: on the models of the last list where the direct construction works (163, 1744, 1832,
2052, 2679, 3215, 3400 chamfer, 1313 chamfer) the result still ends at the picked edge, as before.
1313, 3400 and ftc_08 fillet now continue, and equal OCCT.

### Tried, and what went wrong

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

### Measured (development set, fillet and chamfer, native)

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

### Open

- Slight turns (ctc_03) and the direct construction's silence about them.
- Runs that share a sharp vertex (corners and mitres exist only in the direct construction): 65,
  3185, 3369 with BZK_CHAIN_FAR.
- Arcs between a plane and other surfaces than coaxial cylinders and cones (746), free-form end
  faces (1255), concave runs, runs that end in an elliptical corner.
- `uses_of` searches all faces for an edge; fine for one blend, worth an index for long runs.

## Exact split: general curves (2026-12-22, base f46ca67)

Development split category, 214 cases, against the run before the change: 193 to 200 pass, 0 wrong,
21 to 14 refused, no pass lost. New: 2 split-oblique, 746 both, 3815 both, 3948 split-mid-z, ftc_10
split-mid-z.

- Tracing (kernel/src/gsplit_zero.rs, off: BZK_NO_SPLIT_TRACE). The signed height of the plane on a
  face is bounded over boxes of the parameters: the control net on a B-spline, intervals with the
  mean value form on the round and ruled surfaces. Boxes are halved until h has one sign or is
  strictly monotone in u or v; there the zero set is a graph, its ends are roots on the box sides,
  and the pieces join in order. So no branch and no small loop is missed: a loop of radius 0.03
  inside a B-spline face is found without a mesh. The curve is a C1 cubic checked against surface
  and plane at three points per piece.
- Tangencies. In the interior of a face: refused, except where the whole face is certified to stay on
  one side (by the same bounds, to the tolerance) with its material on that side: then the solid only
  rests on the plane. With the void there the cap would touch the face in a point: refused. At a
  boundary vertex the signs of the boundary on
  both sides settle it (different signs: exactly one branch leaves into the face; same: none). A face
  tangent to the plane along an edge on it is taken as turned to the side its slope grows to.
- A cone whose apex is on the plane but not on the face has one side (3815 split-mid-z).
- A plane through a sphere's axis: its two meridians, exactly.

What was learned:
- Gaps at arc ends. On loose input a cut starts at a vertex up to a tolerance from the traced curve.
  Such a gap in the parameters is small as a distance, but the face integral counts it over the full
  width of the face: ftc_10 split-oblique, ftc_10 split-mid-z and 2464 split-oblique came out 1e-6 to
  5e-6 off in volume. Arc ends are now led to the vertex and to the boundary's own parameter point.
- A corner inside a curve is lost when the parameter curve is written as a C1 spline: corners are
  vertices now.
- The closure check (gcheck) measures against the box of the edges. A cut whose edges all lie in the
  plane (a loop inside a face, half a ball) has a box without thickness, and any edge of tolerance
  above 1.5e-7 fails there. Traced curves are fitted to 2e-8 and carry 1e-7. The check itself is
  unchanged; a box of the faces would be the better measure.
- Halving a piece in the chain's own parameter is very uneven near a turning point (deviation fell 4x
  per step instead of 16x); halving by distance in the parameters fixed it.
- The benchmark did not show regressions that random planes did: 24 planes per model (random, axis
  parallel, through vertices or a hair beside them) over the development models, old code against
  new, found three planes the old code solved and the traced one refused. Two (1622, ftc_06) are a
  sphere octant with its pole and a meridian on the plane, fixed by the meridian case; one (2) is a
  B-spline dome 3e-8 beyond the plane, which the old code passed on the word of a mesh, fixed by the
  certified rest above. All three are covered in kernel/tests/split_freeform.rs by like shapes.
- The same planes gave a few solids that are valid by BRepCheck with exact volumes but that tess.rs
  refuses ("boundary crosses itself in parameter space": 746, 1216, 1356, 1486, 2464; 7 of 3024
  planes in the last run). The old code refuses the planes of 746, 1216 and 2464 looked at outright
  and gives the same solid for 1486. Not looked into further.
- Last run, three sets of 1008 planes: no plane the old code solves is refused now.

Still refused, 14: twelve on STEP import (785, 2293, 2326, 2710, 3475, 4058, both planes each); 4106
split-oblique (shell closure) and 4211 split-oblique (volume depends on the reference point): both
as before this change; the cause was not traced to the end. Native OCCT solves neither (wrong
volume in both). Also refused by design: a branch point (a
saddle's centre) inside a face, and a cap that would touch a face in a point.

## Second development set, first look (2026-12-22, web, build m31)

100 models not used before. Partial run (22 models of it repeated or late, blends and shell before the merges
above): the largest group of wrong results was six models whose import is invalid by BRepCheck (703,
1672, 2416, 2605, 3299, 3487), which also spoils every operation on them. Cause: on a B-spline
surface that was itself fitted to an arc in equal pieces, the parameter curve was checked at regular
fractions, exactly where the surface meets the arc. Between them it strays by 0.6 to 2.2e-6, above the
tolerance written on the edge. The deviation is now also measured at irregular places (multiples of
the golden ratio; off: BZK_NO_BETWEEN). All six imports are valid now. Regression
of the merged build m34 on the development set: booleans, splits and 12 holes against m28: nothing lost,
9 more pass (2 oblique, 746 mid, 3815 both, 307 boss and pocket, ftc_10 fuse, intersect, split-mid),
ftc_10 cut-turned-copy goes from refused to counted wrong (thin wedge, as logged for 746 and 2). Import,
STEP and mesh against dev-m0: no status changed (3, 0 and 3 counted wrong, as before). Unit and
integration tests pass.
Tool: bench/tools/edgedev.cpp lists edges that stray from their parameter curves beyond their tolerance.

### Checker: a missed volume is confirmed by the tight integration (all drivers)

dev2 2562 counted 8 wrong bzk results by volume (0.3 to 0.9 % off) although both imports agree: tight
volume 24895.53683 (OCCT) and 24895.53736 (bzk). One face, a surface of revolution with engraved
letters, has 6530.99 (OCCT) and 6610.44 (bzk) area in occt-wasm's default integration and 6528.42 in both
natively. The faces differ only in where the seam lies. So the default integration is off by up to
1 % on a face with many holes, by chance of the seam. The checker now repeats a volume check that misses
with the tight integration of the same result; reference and tolerance are unchanged, and a pass is
never revoked. OCCT's own volume failures are run again under the same rule.

### Display mesh of a tapering cone (2026-12-22, web)

dev2 3955, a cone from radius 0.08 to 12.7: the parameter plane was left unscaled for cones that taper by
more than 2x, the triangulation then joined points across a wide angle, and the centroid
refinement stopped after ten rounds with chords up to 0.72 off the surface at a requested 0.00125. The
mesh was closed and manifold, so the benchmark did not notice; its volume got worse with a finer
deflection (132735 at 0.005, 132463 at 0.00125, exact 132794). Rows are now scaled for any cone band clear of
its apex when the arc step is at most 0.35 (off: BZK_NO_TAPER): 655 to 32 ms, 656408 to 55348 triangles,
volume 132788.9. Regression running. To do: a refinement that runs out of rounds must not pass silently.

Strict mesh volumes on dev2 that miss OCCT's import as reference: largest distance of an edge from its faces,
OCCT's import against bzk's: 3955 2.6e-2 against below 2e-6; 3102 2.7e-3 against below 2e-6; 4146 (face 68)
7.7e-4 against 4.1e-6. 900: the tight integration gives 32363 and 32367 for the two imports, both default
integrations 32549.24 and the mesh tends to 32549, so there the tight value is wrong for both. All stay counted
as wrong; the check is unchanged.

### Display mesh: grid cells emitted directly, refinement by edges (2026-12-22, kept)
- Idea: the start grid of a spline face follows its normal curvature; cells of the grid clear of the
  boundary become two triangles each without a triangulation (each checked against the deflection);
  the band to the boundary is refined at the midpoint of the worst edge, measured along the normal.
  Edges shorter than the curvature step are not measured again.
- Reliability: mesh category, both development sets: no status changed (105 and 99 cases). No new
  open edges on the five hardest faces at deflections 0.05 and 0.01.
- Speed, best of five: 4211 at 0.05 34.9 -> 7.8 ms, at 0.01 167 -> 31 ms; 1216 at 0.01 501 -> 171 ms;
  3948 at 0.01 85 -> 33 ms; 2562 6.8 -> 8.2 ms. Instructions on ten models picked by file size: 0 to
  23 % fewer, none more; of three small ones measured before, 1255 costs 16 % more.
- Learned: a first version without the direct cells was up to 8 times slower. Volumes at coarse
  deflection are not closer to the exact ones than before, at fine deflection equal or closer.
- Switches: BZK_NO_EDGE_REFINE, BZK_NO_DIRECT_CELLS.

### Benchmark runner: shared reference cache and --resume (2026-12-22)
- Runs side by side overwrote each other's new entries in tight-refs.json (11 entries lost, no value
  wrong; restored). The file is now merged before it is written and replaced in one step.
- `--resume` keeps the rows already written and runs the rest. Checks unchanged.

### Fillets and chamfers, second round (dev2)

Code: `kernel/src/gfillet_chain.rs`, `kernel/src/gfillet_chain/*.rs`. Tests: `kernel/tests/blend_ends.rs`,
`blend_runs.rs`. Base: 174b081.

#### Results outside the volume range on dev2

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

#### Ends: jumps, curved walls, parallel faces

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

#### Holes and bosses in the strip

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

#### Blended edges that share a vertex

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

#### Blends as large as the rounded corner or larger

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

#### Chamfers with two legs, or a leg and an angle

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

#### Whole circles

A rim that is one closed circle went through `grim.rs` only, which takes a straight extrusion and refuses
if any other face of the solid is a cone, a sphere or slanted. Now (switch `BZK_NO_BLEND_ROUND`) such a
circle is divided into three arcs, a run that closes, and the result put together to one face with a
seam. `grim.rs` still goes first. Several rims at once work too. Hole, boss and both hole ends on a
block that also carries a ball: Pappus and an integral over the depth to 1e-6 at 0.3 to 2.6.

One slip on the way, found by `blend_runs`: each segment on a curved face was checked as a strip of its
own, and strips that touch count as overlapping. Only strips that go all the way round are checked so.

Full runs of both sets: as before this step in every case.

#### Fillets that end on an elliptical edge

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

#### A radius that changes along an edge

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

#### Every straight edge of both development sets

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

#### Still refused

Where OCCT passes: 703 fillet (the edge goes on as the ellipse between two crossing cylinders of one radius, the
blend tapers to a point); fillet/boss-root (a concave edge, handled by the prism code in the runner);
2293, 2710 and 2146 chamfer (STEP import).

Where OCCT fails too or lies outside the range: 746, 4146 (general curved edges), ctc_03 and 1255 (an edge goes on
with a slight turn), 1486 (a side edge with one face), 900, 2605 (the strip meets an edge close to its end),
3374 (a wall of radius 1.5 under a blend of 1.8), 3406 (a hole's edge exactly on the contact line), 3815, 3820,
4106 chamfer (imported edges off their faces), 4292 and 1584 chamfer (no chamfer ends on an ellipse yet),
1042, 2928, 3691, 3911, 4058 (STEP import).

#### Final runs

Release build, fillet and chamfer complete on both development sets, against the runs at the start: first set
113 passes kept, 2820 chamfer new; second set 69 kept, 11 new (602, 1225, 1978, 2717 fillet and
chamfer, 4292 and 4386 fillet, 3444 chamfer). No pass lost. From refused to outside the volume range: 6 on
the first set, 8 on the second, all discussed above. `cargo test --release`: all pass. Not run: the holdout, WebAssembly, any
timing.

### Refused booleans on the second development set, one by one (2026-12-22, web, builds m35 to m52)
Kept, each with an opt-out switch unless it only refuses:
- **Enclosure by Bezier hulls for general surface pairs** (`gfree.rs`, BZK_NO_HULL_SSI, _FIRST): 2684, 2369, 2605, 703.
- **Sides by the nearest boundary point** (BZK_NO_EDGE_SIDE) and at ends of ruled intervals (BZK_NO_ZERO_SIDE):
  602, 1373, 2416, 3052.
- **Corners on planes by angle among all edge ends within tolerance** (BZK_NO_PLANE_NEAR): 2100, 8 of 8.
- **Disjoint solids with cavities** (`apart_shells`): 1930. **Touching parts parted at import**
  (BZK_NO_IMPORT_FANS).
- **Rays through freeform faces** (BZK_NO_FREE_RAY), finite boxes of swept faces, edges that lie in a contact plane
  beside the other solid: 1672 boss and pocket.
- **Splines that are planes, quadrics or tori in truth** (`gcanon.rs`, BZK_NO_CANON): fitted at a few places,
  checked at enough parameters per piece to 1e-8, one side of the normal throughout. 125 faces of 211
  models, nearly all in 3102 and 2326. 3102 import 35 -> 9 ms, its booleans 1.5-2.8 s (or out of time) -> 0.16-0.31 s,
  boss and pocket solved. OCCT needs 8.5-15 s for the same booleans.
- **Stretches of a tangent ruling that are apart** (BZK_NO_TANGENT_SPAN): 130 boss and pocket, 8 and 17 ms.
- **Splits**: the room for the body is taken from a finer mesh where chords of the coarsest cross. First
  tried with the boxes of the faces: for freeform faces these are infinite, and the boolean took a tool
  without finite coordinates for one that touches nothing: one solid, the whole body, instead of two
  halves. Booleans now refuse such input.
- **A plane touching a sphere's pole** (BZK_NO_BALL_TOUCH): solved where the face does not hold the pole or meets
  others there.

Not kept or still refused:
- 2562 split-mid-z: the plane touches the bottom of a hollow; the upper half would have thickness zero in one
  point. OCCT returns it, here it stays refused.
- 543 splits: closure estimate 8.06e-6 against the limit 6e-6; the limit is not loosened.
- 2416 fuse and cut, 3052 fuse, 703 fuse, 3955 cut-12 are now built and counted as wrong. 2416: OCCT's check mesh is
  not closed although volumes balance to 1.5e-7 and BRepCheck passes. 3052: BRepCheck calls voids misplaced, as for OCCT's own
  voids; balance 3e-9. 703 and 3955: self-intersections in the check mesh; OCCT fails on both too.
- 3102 tessellate counts as wrong: OCCT's volume is of flat splines with a slightly larger outline than
  their edges (2150.49259 against 2150.49418, faces differ by up to 5e-3 in area). Same with and without
  `gcanon`; not explained further.

Regression m47 against m34 (boolean, split, 12 holes; both sets; 12 holes and splits of the first set incomplete when compared):
no pass lost. Second set, booleans: 518 of the 540 OCCT solves (96 %), 14 counted as wrong.

### Shell, second development set (dev2)

Development set of 98 cases (dev2). At the start: 36 pass, 3 wrong, 59 refused; native OCCT 7.6 passes
42 of the 98, seven of which we refused (1449, 1584, 1844, 3338, 3444, 3578, 4292).

#### The wrong results (kept)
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

#### Pipes that end in any way (gshell_corner.rs, kept)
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

#### An opened face that goes over smoothly into a kept one (gshell_ribbon.rs, kept)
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

#### Wall thickness, checked from outside
- A scratch program on OCCT's distance code: 7 x 7 points on every face of a result lie on the
  original solid, or exactly t from the nearest kept face; within 1.01 t of the opening others are
  allowed and counted. It fails when given a wrong t. Tolerance 1e-3 t + 1e-5.
- All passes of dev2 and all imported ones of the first set hold, nearly all to 1e-13 (worst
  1e-6), but one: 630 has points at up to 3.51 instead of 3.175 where the hollow follows a drill
  tip, since a moved cone keeps its sharp apex. OCCT's result is the same there and in volume (1e-9).
- Limits: faces narrower than the grid get no sample; the synthetic cases were not run through it.

#### Free-form faces (gshell_free.rs, kept)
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

#### "Wires of an offset face meet" (looked at, not solved)
- 170, 275, 312, 1978, 2059, 2196, 2749, 2970, 3406: the wall is thicker than the land between two wires, so
  the hollow has another topology than the part (a ring wall that joins its neighbour, a hole that
  breaks through a side). No fault of the check. It takes trimming the moved faces against each
  other, that is a boolean of the inner side with itself. OCCT solves none of them.

#### Vertices that come apart (gshell_split.rs, kept)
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

### STEP import: models that were refused

14 of the 16 refused models of the two development sets are read now (209 of 211): abc 785, 2293, 2326,
2710, 3475, 4058; dev2 790, 1042, 1889, 2146, 2834, 2928, 3691, 3911. dev2 1373, 2293 and 2326 are read again
from our own export. Still refused: ctc_02, ctc_05.

Every import of both sets before and after (status, faces, edges, tight volume, md5 of the B-rep): of the 195
models read before, 189 give the same bytes. 1216, 1569, 3948, 602, 2416: same counts, volume equal to 3e-15 or better, a seam
end moved by less than 1e-7. 1373: 99 faces, 281 edges instead of 285 (slivers of 3e-8 gone), volume
1582.295656 instead of 1582.295742 (OCCT 1582.295088, its value moves by 1.3e-6 with the reference point).

#### What was wrong, and what is done

- **Threads** (785, 790, 2834, 3475). Crests and roots wind up to 20 times round a cylinder or cone. The strip
  is cut along rulings into pieces under one turn (`stepin/turns.rs`), the surface is unchanged. Long
  helices need more than the 2048 pieces one projection may have: projected in parts. On a flank of many
  turns the projection started on the wrong turn: retried from a finer grid. A loop that passes the
  seam several times is met on the face's side. Off: BZK_NO_TURN_SPLIT, BZK_NO_SPAN_SEARCH.
- **1042**: a closed spline cap whose last pole row is one point, bounded by a single loop. That row is
  a pole. Off: BZK_NO_CLOSED_POLE.
- **2293**: a face across the end of a closed spline surface. The exact re-seaming existed as an opt-in, now
  the default. Off: BZK_NO_IMPORT_RESEAM. (BZK_MULTI_TURN is gone.)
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

#### Whose volume is right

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

#### Cases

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

#### Imports that were wrong, not refused

Tight volumes of all 209 against OCCT's import: apart from the models above only 900, 1216 and 1486 differ by more
than 5e-7. 900: both spread alike by 1e-2, the integration is off for both. 1216 and 1486: our parameter curves lie on
the edges within their tolerance, OCCT's are 1e-3 and 1e-2 off. 1216, 1920 and 4286 import: mesh failures that OCCT shares.
2562/step-roundtrip was the checker's default integration, fixed there before.

#### Tried and dropped

- A linear rate along the end of a surface's domain for 2928's edge, then a monotone cubic: both worked, neither
  is needed once the edge is recomputed.
- Recomputing with a curve that follows the file's kinks: not smooth; the guide now has the mean tangent at each knot.
- Spreading a vertex's remainder over the whole edge (3911): the volume then depends on it. It is now blended in
  over 50 times the remainder.
- ctc_05: with vertices up to 5e-4 off allowed it imports valid at 12694911.8, spread 1e-7, but a corner whose faces
  miss each other by 4.9e-4 is not one corner: refused. ctc_02: a vertex would move 5 times its error, faces 3e-4
  apart; edges up to 0.038 off.

Tests: tests/step_turns.rs, step_heal.rs, step_rings.rs, extend.rs (unit).


### Faster booleans, safer rays (2026-12-22, web)

- Pairs of ruled surfaces settled before sampling: the quadratic along the rulings has no zero over the face, then also
  over the other face's box. ftc_07 fuse 331 to 124 ms, 602 fuse 743 to 290 ms, results byte-identical.
- The freeform section now runs before the first mesh level (BZK_NO_FREE_FIRST: after it): over 87 programs that reach
  it 1.38x (geometric mean), 1.5x in total, no status changed; 12 are slower. Of 810 boolean, split and 12-hole
  programs 13 still reach the mesh levels, 11 of them are refused in the end.
- Rays against freeform faces stepped over two close crossings (samples 0.4 apart): on a three-face void of 3948 two
  faces gave opposite orientations and a mesh had to decide. Now every crossing is found by enclosure
  (`gfree::line_hits`: pieces the ray misses are dropped, others split until the ray meets them at most once). Tested
  against dense samples on a torus and a wavy spline. Off: BZK_NO_LINE_HITS.
- Corner crossings by boxes of six segments, switches read once: 10 to 13 % on large results, byte-identical.
- dev2 3052 fuse: BRepCheck calls the solid invalid, though every void lies inside by OCCT's own classifier, faces and
  shells match OCCT's result and the volumes balance to 1.5e-9. Nothing found to correct.

### Splits without a display mesh (2026-12-22, web)

Half to two thirds of a slow split went into meshes: one to tell on which side of the plane a face lies whose boundary
is on one side, one for the volume that the partition check compares its drift with.

- Side: on planes, cylinders, cones and extrusions the distance to the plane is affine along rulings that end on the
  boundary, so the boundary decides; a surface that misses the plane needs no test either. What is left meshes that
  one face. Off: BZK_NO_BOUNDARY_SIDE.
- Volume: `gmass::volume_estimate`, Green's theorem on every face with quadrature inside, splines included. Against the
  exact or mesh volume of 105 dev models: 104 within 0.3 % (it only scales a tolerance), ctc_03 has no estimate and is meshed as before.
- Split, both solve, against native OCCT: dev 4.9x to 9.3x (total time 1.8x to 4.6x), dev2 5.7x to 10.9x (3.4x to 7.0x),
  measured with other work running. abc 2 split-mid-z 44 to 10.6 ms, 307 67 to 31 ms, byte-identical. No pass lost.
- Wrong counts go up with the newly read STEP files: splits 0 to 8 (dev) and 1 to 11 (dev2), import/step/mesh likewise.
  All new ones are volume misses against the reference taken from OCCT's import, which itself depends on the
  reference point there (see the table above); 130 split-oblique (check mesh not manifold) failed before. They stay counted as wrong; no reference was changed.

### Display mesh: ears cut on both sides of an edge (2026-12-22, web)

dev2 2562 had one mesh edge with four triangles: where two faces meet almost flat along a curved edge, both had cut
the same ear off it, one triangle twice in opposite directions. `tess::drop_opposite` removes such pairs (they enclose
nothing, every side loses one use in each direction). 2562 tessellate now passes, no other status changed on 204
models; time unchanged when runs alternate. Off: BZK_NO_DROP_EARS.

### The last cases OCCT solves and we do not (2026-12-22, web)

Boolean, split and 12 holes on both development sets, apart from files read only since today: 8 cases.

- Counted wrong, geometry sound: dev2 2025, 3781, 4146 intersect-turned. The checker's mesh has crossings or
  non-manifold edges at its two deflections. At finer ones (1/45 to 1/230 of the first) both our result and OCCT's are closed,
  manifold, oriented, free of crossings and agree in volume; on 2025 OCCT's own result shows two crossings at
  0.004. Thin wedges between faces, met or missed by luck of the deflection. The check is unchanged.
  3052 fuse: see above.
- Refused for the file's sake: 3820 split-mid-z and 543 split-mid-z have edges 4e-4 to 7e-4 beside their faces, so a
  half's volume depends on the reference point by more than allowed.
- Refused on purpose: 2562 split-mid-z, the plane touches a hollow ball in one point, a half would touch itself.
- Open: 2562 split-oblique (the plane runs through a sphere's parameter pole that lies on the face), 3948 cut-12
  (two boundaries of a rebuilt face touch).

### Solids from sketches: revolve, sweep, loft, tapered extrude

`kernel/src/gcreate.rs` and `kernel/src/gcreate/`; the runner calls them only for what the earlier
fast cases refuse or cannot trace. `BZK_NO_CREATE=1` switches them off. Tests: `kernel/tests/create_*.rs`.

#### Idea

Each of these solids is a grid: outline pieces one way, stations of the motion the other. Pieces at a
station and ways of corners between stations are edges, a piece between two stations is a face. One
assembler (`build.rs`) makes the B-rep from the grid, holes and hollows included; one check (`check.rs`)
decides whether it leaves: edges used twice in opposite directions, one fan per corner, edges on their
faces within 5e-7, no folding spline wall, the volume equal to the closed form of the motion (1e-7
relative), and no crossing triangles where the motion alone does not rule crossings out.

- Revolve: plane, cylinder, cone, sphere, torus where the segment gives one, else a turned curve.
  Volume by Pappus. With a pitch: spline walls whose edges are exactly their boundary lines, fitted
  within 1e-8; turns that would meet are found by shifting the outline by the pitch.
- Sweep: lines push, arcs turn (exact), ellipses and cubics carry a fitted frame. The path is planar,
  so the frame of least rotation turns about the plane's normal only. Two lines meet in a mitre.
- Loft: the outline with most corners sets the count. Equal counts are matched in cyclic order by least
  squared distance; missing corners are put in by share of length, on circles and ellipses by direction.
  Ruled walls: plane, cone, cylinder, extrusion where they are one, else a spline linear in height.
  Smooth: one polynomial through up to nine outlines, a C2 cubic spline beyond.
- Taper: line walls planes, arc walls cones, others the ruled surface to the curve's parallel. Corners
  that are not straight are solved for by Newton and fitted within 1e-8. Volume by integrating sections.

#### Results

- Constructed corpus: 63 -> 68 of 69 pass, none lost. New: extrude/spline, revolve/quarter,
  revolve/helix-3-turns, loft/ruled-frustum, sweep/quarter-arc. Still refused: fillet/boss-root (not ours).
- About 150 hand-made parts and 210 random ones against OCCT 7.6. Every solid returned passed
  brepcheck. Revolve, sweep and taper agree with OCCT within 1e-4 except where OCCT is wrong: it drops
  the holes of a screw, counts a hollow twice, and loses volume at sharp path corners (an L path with a
  2 x 2 square gives 80 instead of 140). OCCT refused every taper with an ellipse or spline.
- Lofts equal OCCT's when the corner counts agree. When they do not, OCCT adds the corners of both
  outlines by direction, we split by length: other faces and up to about 4 % other volume, both valid.
- STEP export of a sample of 18 read back the same except for two kinds (below); booleans with a box
  and a tilted cylinder kept the volume sum on all of them.

#### What failed or surprised

- Lofts first used a cubic with chord lengths between corners: 1 to 8 % off OCCT. Its curves showed one
  polynomial of degree n - 1 up to nine outlines, and heights from the root mean square distance of the
  poles, the circle's being of degree 14. With that the volumes agree to 1e-9. From ten outlines on
  OCCT approximates (its volumes jump by 30 % from one count to the next) and we do not follow it.
- A corner on the axis needs one collapsed edge per wall; one shared edge is no manifold.
- The display mesh gives a wall between skew edges two triangles, because it looks for curvature along
  the parameter lines only: 10 % volume error on a square twisted by 0.3. The crossing check here
  therefore asks for short triangles. The mesh itself needs a term for the twist (`tess.rs`).
- A line and an arc that meet at an angle have no common section in the plane halfway; refused.
- A hollow arc tapered outwards can lose the line beside it; refused (OCCT returns an invalid solid).

#### Left

- Sweep: sharp corners at arcs and curves, paths that leave a plane (the profile type has none).
- Loft: outlines with holes (OCCT ignores them silently), points as outlines.
- Taper: segments that vanish on the way up, a cone up to its tip.
- One random smooth loft is refused as crossing itself on a single pair of triangles; not settled
  whether it does.

#### On merging

- The mesh term for the twist is in (`tess::curved_steps`): the square twisted by 0.3 gets its volume right.
- Three results of the older fast cases were wrong and now go to the general code: a full turn of a holed outline (two
  solids instead of one with a hollow), an outline that meets the axis in one point (non-manifold; all round it is
  refused, by a part of a turn it is solid), a straight sweep whose path starts off the outline's plane. An arc that crosses the axis between its
  ends was not noticed either. Tests in `bzk-run.rs`.
- All 29 constructed cases of extrude, revolve, loft, sweep, draft, transform, rebuild, offset and remove pass. Mesh:
  no status changed on 204 models.

### Ruled pairs: no samples where the curve is off the face (2026-12-22, web)

Of 2.1 million samples of intersection branches in dev2 602 (5239 branches) 5 % lay on the face. Where a branch passes the
ends of the face's v range is known (roots of a trigonometric polynomial of degree 2, found with bounds on its
derivatives); a stretch between two such places that is outside at every eighth sample keeps only its ends. The
samples on the face are the same, so results are byte-identical. The roots serve both sheets, those for skipping come from
Newton steps; sines of the first 513 samples are kept per range. 602: 267 to 163 ms, cut-shifted 130 to 110, 3102 118 to 104.
Off: BZK_NO_BRANCH_SKIP.

dev2 790 intersect came back invalid: a piece 0.02 long of an edge that is 1.4e-4 off its faces loops in the face's
parameters (the file's edge zigzags). First refused, which also lost abc 785 intersect (and dev2 1042 cut-12 while kinks
counted as loops). Now the loop is cut out of the parameter curve, the edge's tolerance covers what that moves (at most 20
times the old one, else refused): both valid. Off: BZK_NO_LOOP_CHECK.

### Nearly parallel freeform faces, and foot points (2026-12-22, web)

- The contour grid (a spline against an elementary surface) proved a cell free of the curve by speed bounds, so cells had to
  shrink to the distance between the surfaces: up to 140,000 evaluations for one cell where a spline runs 1e-3 from a
  cylinder. Now the piece of the spline over the cell is enclosed by its Bezier poles, over which the distance is linear but
  for a second-order term. dev2 1042 cut-12: 1574 to 82 ms, byte-identical. Off: BZK_NO_SPLINE_CLEAR.
- The search for the foot of a point on a surface leaves the curvature out of its matrix and so closes in only by a
  constant factor away from the surface; along a domain bound it could jump between two points until it gave up after 40
  steps (one search in seven in dev2 130). A rank one secant update supplies the missing term: 2710 intersect 750,000 to
  344,000 steps, 1042 cut-12 a further 82 to 45 ms, 2710 cut-shifted 107 to 86. Off: BZK_NO_FOOT_SECANT.
- Steps that lead farther from the point are halved. No gain on most models, but near the axis of a thread the search jumped
  from turn to turn: abc 2293 cut-12 from 2.3 million steps to 77,000, 657 to 142 ms.
- 2293 cut-12 then came back invalid from the coarser mesh: a section curve strays over the cylinder's seam between two of
  the 16 samples per edge our own boundary check takes. The check now looks closer wherever two sides come nearer than
  the curves may stray from their chords. Off: BZK_NO_STRAY_CHECK.
- dev2 2834 fuse now solves and counts as wrong: fuse + common = 2 V holds to 2.8e-6 for ours, not for the reference.

### Contact planes: edges far from the contact, and notches (2026-12-22, web)

abc 3047 and dev2 3052 cut-shifted fell back to the mesh (1.3 s and 0.33 s, OCCT 0.17 and 0.3): the only two booleans both
solve where ours was slower. A flat face stands across the contact plane and has edges in it. In steps:

- Where those edges are far from the other solid's contact face, the pair is an ordinary one. Off: BZK_NO_FAR_EDGES.
- Where the planes' common line lies in the flat face only at such edges there is no curve; where it goes on into the
  face from the end of one, the curve gets an event at that vertex. Off: BZK_NO_NOTCH.
- That alone gave an invalid 3047. The "contact" is none: the planes are 5.5e-5 apart, taken as one because the band is
  1e3 tau = 1.1e-3 there, and a cylinder leaves the plane at 0.3 degrees, so the ends are off by 0.01 sideways. No
  tolerance on the vertices mends this. Now a section refused after planes a little apart were taken as one (or a plane
  as tangent to a cylinder) is tried once more with a band of 10 tau, each face where it is. Off: BZK_NO_NEARLY.
- Contact pieces carry the distance to the other solid's face as their tolerance. Off: BZK_NO_CONTACT_TOL.

3047: 1332 to 23 ms; 3052: 331 to 32 ms, both valid.

### Rebuild: near boundaries of one face (2026-12-23, web)

The check whether two boundaries of a face touch looked for the closest pair of samples of every two of them, though only
pairs within a sample's spacing matter. Starting from that bound, with boxes for both sides: the same output byte for
byte, dev2 864 fuse 1110 to 675 million instructions in all.

## Shell: the hollow from its walls

### Idea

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

### Result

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

### Learned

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

### Still refused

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

## 2026-12-23: Booleans where everything touches (overlay)

Idea: treat contact as the ordinary case instead of refusing it. Parts from sketches on a grid share planes,
corners, edges and tangent lines all the time; the exact section and the mesh way both refuse there.
`gbool/overlay.rs`: vertices of both solids are identified first, every edge is cut into pieces at vertices, edges
and faces of the other, sections are found between the resulting vertices, and each face keeps the pieces whose
sides lie as the operation asks. Nothing is perturbed. Elementary surfaces only.

Test: `bench/tools/fuzz/grid_fuzz.py`, random part histories (extrusions, boxes, cylinders on a coarse grid, up to
four booleans). Every result goes through BRepCheck, a sampled volume and a balance of volumes
(cut + intersect = whole, fuse + intersect = both).

| state | steps | refused | invalid |
|---|---|---|---|
| before the overlay | about 600 | about 30 % | - |
| first overlay (seeds 31-34) | 636 | 5 | 2 |
| with nodes and cusps (51-54) | 665 | 2 | 2 |
| now (61-64) | 720 | 2 | 1 (64-11-5), see below |

OCCT is wrong in some of these too: in three of the differing cases (31-46-0, 31-109-2, 32-9-3) sampling and
balance side with bzk, so a difference alone is no error.

What it took, each found by a failing case:
- Surfaces far from the origin of their frame (a cylinder whose axis point is 5e5 away): rulings lose digits.
  The frame is moved to the face. All three turned copies of dev2 2196 became valid.
- Curves of two equal or touching cylinders cross themselves: nodes. A discriminant that is zero up to rounding on
  a sample takes its neighbours' sign, and nodes are searched one step beyond the face's ends.
- Cusps (two faces tangent along an edge): the order round the edge is decided by the faces' directions a
  small finite way off, that is by curvature.
- Solids that touch themselves along an edge or in a vertex: one copy of the edge per wedge of material, one
  copy of the vertex per fan. Where other faces touch the inside of a face along an edge, the face is parted
  there if that separates it. Circles that only touch another edge of a flat face get a corner there: OCCT
  calls a boundary that meets itself without a vertex self-intersecting.
- The 2D way for prisms kept polygon vertices at flat crossings (off by 2e-3): exact now, or refused when the
  256-gon cannot decide.

Still refused, seven of the collected programs: walls of thickness zero along a line (13-18-1, 54-69-2, 34-50-3,
52-95-4), a cylinder tangent to a plane that ends on it (62-17-5), an input corner 1e-9 off after a planar step
(1-37-3), a corner nearly on a face (21-75-3), nearly equal planes (64-42-4).

Also: a split whose plane touches a spherical hollow in one point is built (dev2 2562 split-mid-z, 9.6 ms, OCCT
120 ms). This was refused before as a thickness of zero in a point; the convention is now the same as in the
overlay, a solid may touch itself.

Correction: 64-11-5 had been noted here as solved; it was not, BRepCheck still called it invalid. The cut leaves a
flat face whose arc just reaches a straight edge of the same boundary, in the exact section, which has no corner
there. Results of the exact way whose flat faces touch themselves like that now go to the overlay, which makes the
corner. All collected grid programs: 8 refused, 0 invalid.

## 2026-12-23: Moving, drafting and removing faces of any solid

Until now these worked on prisms and simple convex bodies only, though Bezier offers them on every model. Measure
first: `gen-corpus.ts --edits` adds up to seven cases per real model (move the largest face with sharp neighbours out
and in, lean a wall by 3 degrees, widen a round, take away a hole, a boss, a round). The expected volume is a range
round the first-order change that leaves out the unchanged solid. No old case changed. 346 cases on dev, 303 on dev2,
267 on the holdout.

Idea (`kernel/src/gedit.rs`): keep the solid's connections, give the edited faces new surfaces, and solve only the
corners and edges beside them again. Corners slide along the unchanged edge that ends there, others are solved from
their surfaces; edges are lines, circles or ellipses where the surfaces have such a section, fitted sections
elsewhere. No boolean is involved.

- Removing: the faces round the gap are extended until they meet. A patch that ends in whole wires is a hole, pocket
  or boss (the wires go; what went on through the floor of a counterbore gets a plug); three neighbours meet in a
  corner; four in an edge between two of them, the two the patch went into smoothly if there are such; a round all
  the way round leaves one closed edge.
- `gextend.rs`: spline curves and surfaces go on past their ends by their last polynomial piece (blossoms), so that
  neighbours reach a face that moves away. Parameters stay valid.
- More than three faces in a corner: if the moved face cuts the other edges off, each gets a corner of its own; if it
  moves away, its two neighbours go on in a new edge. Mixed cases are refused.
- Checks: wires clear, holes inside, no face through another (on a mesh), hollows still inside, volume changed the
  right way.

| native, against native OCCT 7.6 | cases | OCCT solves | bzk of those | bzk of OCCT's failures | bzk wrong | speed (geo. mean) | total time |
|---|---|---|---|---|---|---|---|
| dev, build e4 | 346 | 218 | 215 (99 %) | 107/128 | 4 | 16.9x | 38.0x |
| dev2, build e4 | 303 | 211 | 209 (99 %) | 74/92 | 0 | 16.0x | 34.3x |
| holdout, build e5 | 267 | 164 | 161 (98 %) | 71/103 | 4 | 18.4x | 35.0x |

Drafts are the slow ones (4.5x to 7.2x). occt-wasm has no such operations, so there is no figure against it.
The 4 wrong on dev are 0785 and 3475, where the case's range starts from OCCT's volume of an unclean file and ours
differs before the edit too. Timed with other runs on the machine.

First try to last: 542 of 647 dev and dev2 cases passed with the plain version; picks on closed cylinders that were
called ambiguous (a period lost in the inside test, `gshell::inside_face`) gave 22, plugs and the order round reversed
faces 17, corners that come apart and extension about 20.

Shell, fillet and chamfer on dev and dev2 and the constructed cases: no change of status with the new pick test and
with the general way behind the short one for prisms. `fillet/boss-root` stays refused (a concave edge).

Holdout, all older categories with build o39: 1111 of the 1173 cases OCCT solves (95 %), 66 of its 168 failures, 57
wrong, 107 refused, 15.7x geo. mean, 14.1x total.

Crossing check of the edits: a face all on one side of another's plane is not meshed (flat and ruled faces, bounds of
their edges). Same statuses; 24.5x on dev and 22.2x on dev2 (build e7, from 16.9x and 16.0x). Drafts stay at 4.4x and
5.3x: OCCT does not check its result there, and 32 of its 89 are wrong.

Booleans, splits and 12 holes on dev and dev2 with build e6 against o35: nothing lost, five more pass (the four
constructed solids that touch themselves, dev2 2562 split-mid-z). Three builds one after another on an idle machine
(132 booleans, two rounds): o39 1.00x and 1.03x, e7 1.01x and 1.03x of o35, so no change in speed.

## 2026-12-23: Blends of concave edges

Nearly every boss and pocket is blended at its foot, and bzk refused that except for whole circles on plain extrusions.
The corpus did not show it: its picks are convex on purpose. Measure first: `gen-corpus.ts --inner` adds up to four
straight concave edges between flat faces (`fillet-in`, `chamfer-in`) and up to two whole circles where a round wall
stands on a flat face (`-root`), 286 cases on the three sets, no old case changed. Straight picks leave out edges that
another edge continues smoothly, so that the volume does not hang on whether a blend follows it.

Idea: a concave edge of a solid is a convex edge of what lies outside of it. Boundaries are stored relative to the
surface's normal, so the complement is the same B-rep with one flag per face turned. `gfillet::blend_inner` turns it,
blends, and turns it back; no blend code was written for concave edges. Mixed picks go convex first, then concave,
or the other way round if that fails.

| native, against native OCCT 7.6 | cases | bzk of what OCCT solves | of OCCT's failures | counted wrong | speed (geo. mean) |
|---|---|---|---|---|---|
| dev | 100 | 88/88 | 3/12 | 1 | 3.1x |
| dev2 | 94 | 86/88 | 0/6 | 2 | 3.8x |
| holdout | 92 | 82/82 | 2/10 | 2 | 5.2x |

Timed with other runs on the machine. The one on dev (0163 chamfer) has OCCT's volume to 1e-9; the two on dev2 are 2834,
an unclean file. Speed is the weak side: these blends are small, and copying the B-rep and checking all of a large face
cost more than the blend itself.

On the way: parts removed from a face that go more than half way round a cylinder jumped by a period in
`check_regions` ("two blends overlap in a face", 11 cases): each point now follows the one before. The checks looked at
up to 257 samples of every edge of the model, and each boundary was compared chord by chord with every other: boxes
first. 0220 fillet 33 to 9 ms, 0065 fillet 17 to 8 ms, all fillets and chamfers on dev2 1.39x, no status changed.

### Stored OCCT baselines were out of date

Fillet, chamfer and shell cases had been generated anew on 2026-12-10 and 12-11 (convex picks, unambiguous faces), the
stored OCCT results of some were older. Run again, both kernels complete on dev: native OCCT gains 14 shells, one fillet and one
chamfer, and loses one fillet (2052) and one chamfer (0346); the WASM build gains 13 shells and loses one. No
status changed in any other category. So 2052 and 0346, listed here as solved by OCCT and
missed by bzk, are not: both kernels give the same solid.

### What is still counted wrong on dev and dev2 (133 of 2950)

Looked at one by one, nothing changed in the check:
- 26 booleans, splits and 12-hole cuts fail on the check's mesh only. Meshed 32 to 100 times finer, 20 of them are clean, so
  the solids are right and the mesh is too coarse for wedges of 1 to 3 degrees. Of the other six, OCCT has the same
  volume and the same complaint in 3955 (twice), 2710 and ftc_10 (its mesh folds on a cylinder 500 long and 0.9 in
  radius); 3475 cut-12 is open, an unclean file.
- 2920 and 3052 fuse: BRepCheck says a void lies outside. OCCT's classifier puts all sampled points of all voids inside.
- 51 blends outside the expected range: 44 have OCCT's volume (42 against the old baseline and the two above).
- 22 display meshes, 20 splits, 10 STEP round trips: the volume differs from OCCT's reading of an unclean file. 3 imports fail
  the check's mesh, in OCCT too.

### Goal table for dev against the new native baseline

Builds: booleans, splits, 12 holes e6; fillets, chamfers f4; edits e7; shells, import, STEP, mesh o39. Both kernels were
timed with one to three other runs on the four cores, so the factors are to be measured again on an idle machine.

| category | cases | keep (OCCT solves) | beyond (OCCT fails) | wrong | refused | speed, both solve (n) | speed, total time |
|---|---|---|---|---|---|---|---|
| boolean | 634 | 576/576 (100%) | 44/58 (76%) | 8 | 6 | 11.5x (576) | 14.2x |
| chamfer | 74 | 45/46 (98%) | 8/28 (29%) | 13 | 8 | 31.0x (45) | 10.2x |
| chamfer-in | 50 | 43/43 (100%) | 2/7 (29%) | 1 | 4 | 2.9x (43) | 4.6x |
| cut12 | 107 | 101/103 (98%) | 3/4 (75%) | 2 | 1 | 13.1x (101) | 7.6x |
| draft | 50 | 29/30 (97%) | 16/20 (80%) | 1 | 4 | 5.0x (29) | 1.2x |
| extrude | 9 | 9/9 (100%) | – | 0 | 0 | 11.8x (9) | 8.3x |
| fillet | 79 | 55/56 (98%) | 9/23 (39%) | 8 | 7 | 23.1x (54) | 11.0x |
| fillet-in | 50 | 45/45 (100%) | 1/5 (20%) | 0 | 4 | 3.3x (45) | 4.7x |
| import | 111 | 105/105 (100%) | 1/6 (17%) | 3 | 2 | 27.8x (105) | 14.6x |
| loft | 3 | 3/3 (100%) | – | 0 | 0 | 35.1x (3) | 10.4x |
| mesh | 105 | 96/105 (91%) | – | 9 | 0 | 18.4x (96) | 14.3x |
| offset | 249 | 139/141 (99%) | 91/108 (84%) | 3 | 16 | 30.4x (139) | 47.6x |
| rebuild | 1 | 1/1 (100%) | – | 0 | 0 | 53.9x (1) | 53.9x |
| remove | 52 | 52/52 (100%) | – | 0 | 0 | 33.4x (52) | 24.3x |
| revolve | 6 | 6/6 (100%) | – | 0 | 0 | 30.4x (6) | 5.8x |
| shell | 109 | 45/46 (98%) | 23/63 (37%) | 0 | 41 | 14.0x (45) | 8.8x |
| split | 214 | 194/194 (100%) | 8/20 (40%) | 8 | 4 | 8.3x (194) | 5.3x |
| step | 105 | 99/104 (95%) | 1/1 (100%) | 5 | 0 | 37.7x (99) | 20.9x |
| sweep | 2 | 2/2 (100%) | – | 0 | 0 | 16.8x (2) | 4.3x |
| transform | 3 | 3/3 (100%) | – | 0 | 0 | 11.5x (3) | 11.2x |
| ALL | 2013 | 1648/1670 (99%) | 207/343 (60%) | 61 | 97 | 14.3x (1647) | 13.1x |

What OCCT solves and bzk does not, apart from display meshes, STEP round trips and unclean files: 1703 shell, 3948 cut-12,
2710 fillet and chamfer, 4211 offset out and in.

### dev2 and holdout against new native baselines

OCCT run again on both sets as well. Builds: dev2 as for dev; holdout o39, edits e5, concave blends f4. Timed with other
runs on the machine.

dev2:

| category | cases | keep (OCCT solves) | beyond (OCCT fails) | wrong | refused | speed, both solve (n) | speed, total time |
|---|---|---|---|---|---|---|---|
| boolean | 588 | 538/542 (99%) | 30/46 (65%) | 16 | 4 | 11.3x (538) | 16.5x |
| chamfer | 66 | 31/32 (97%) | 6/34 (18%) | 17 | 12 | 30.3x (31) | 7.4x |
| chamfer-in | 47 | 43/44 (98%) | 0/3 (0%) | 1 | 3 | 3.5x (43) | 2.9x |
| cut12 | 99 | 91/92 (99%) | 4/7 (57%) | 2 | 2 | 14.3x (91) | 23.9x |
| draft | 40 | 26/26 (100%) | 14/14 (100%) | 0 | 0 | 4.7x (26) | 1.7x |
| fillet | 66 | 40/41 (98%) | 3/25 (12%) | 13 | 10 | 20.1x (40) | 8.3x |
| fillet-in | 47 | 43/44 (98%) | 0/3 (0%) | 1 | 3 | 3.5x (43) | 2.9x |
| import | 99 | 99/99 (100%) | – | 0 | 0 | 22.3x (99) | 9.9x |
| mesh | 99 | 86/99 (87%) | – | 13 | 0 | 15.5x (86) | 8.1x |
| offset | 219 | 142/143 (99%) | 59/76 (78%) | 0 | 18 | 25.4x (142) | 34.7x |
| remove | 44 | 41/42 (98%) | 1/2 (50%) | 0 | 2 | 17.5x (41) | 13.8x |
| shell | 98 | 41/42 (98%) | 20/56 (36%) | 0 | 37 | 17.0x (41) | 12.6x |
| split | 198 | 182/185 (98%) | 1/13 (8%) | 11 | 4 | 7.5x (182) | 7.9x |
| step | 99 | 92/96 (96%) | 2/3 (67%) | 5 | 0 | 37.5x (92) | 14.2x |
| ALL | 1809 | 1495/1527 (98%) | 140/282 (50%) | 79 | 95 | 13.2x (1495) | 15.8x |

Holdout (totals only, no case looked at):

| category | cases | keep (OCCT solves) | beyond (OCCT fails) | wrong | refused | speed, both solve (n) | speed, total time |
|---|---|---|---|---|---|---|---|
| boolean | 558 | 495/516 (96%) | 26/42 (62%) | 9 | 28 | 12.0x (495) | 17.6x |
| chamfer | 58 | 37/38 (97%) | 2/20 (10%) | 10 | 9 | 20.0x (37) | 5.8x |
| chamfer-in | 46 | 41/41 (100%) | 1/5 (20%) | 1 | 3 | 4.9x (41) | 5.7x |
| cut12 | 95 | 82/87 (94%) | 7/8 (88%) | 2 | 4 | 11.2x (82) | 10.3x |
| draft | 30 | 13/15 (87%) | 15/15 (100%) | 1 | 1 | 6.4x (13) | 0.9x |
| fillet | 58 | 41/43 (95%) | 2/15 (13%) | 7 | 8 | 15.7x (41) | 5.5x |
| fillet-in | 46 | 41/41 (100%) | 1/5 (20%) | 1 | 3 | 4.7x (41) | 6.2x |
| import | 98 | 91/95 (96%) | 2/3 (67%) | 1 | 4 | 22.7x (91) | 2.7x |
| mesh | 95 | 83/95 (87%) | – | 9 | 3 | 15.4x (83) | 6.8x |
| offset | 202 | 116/117 (99%) | 54/85 (64%) | 2 | 30 | 19.4x (116) | 44.2x |
| remove | 35 | 32/32 (100%) | 2/3 (67%) | 1 | 0 | 16.1x (32) | 13.1x |
| shell | 94 | 35/38 (92%) | 23/56 (41%) | 0 | 36 | 16.6x (35) | 5.5x |
| split | 190 | 165/170 (97%) | 1/20 (5%) | 12 | 12 | 7.2x (165) | 7.8x |
| step | 95 | 83/93 (89%) | 2/2 (100%) | 7 | 3 | 33.5x (83) | 10.4x |
| ALL | 1700 | 1355/1421 (95%) | 138/279 (49%) | 63 | 144 | 12.9x (1355) | 13.7x |

The step from dev2 (98 %) to the holdout (95 %) is mostly booleans, 12 holes and STEP. Drafts take as long as in OCCT over
all cases, though 5x to 6x less in the mean: a few of them are very slow.

## The two checks repaired, 2026-12-23

Both apply to every kernel, both were agreed with the project owner.

- **Blends follow their run.** The expected volume of a fillet or chamfer covered only the picked edges, though every
  kernel goes on over edges that continue them smoothly. `gen-corpus.ts --blend-ranges` now follows such a run itself
  (tangent within 1.4 mrad, faces continuing both faces, no other sharp edge joining), integrates the section along it
  (Pappus where it bends) and gives as uncertainty only the ends of the run and faces curved across the edge. That is
  mostly tighter than before: 0.11 instead of 0.86 in 890, where 7.774 was expected and 7.774 measured.
  Picks, radii and all other cases are unchanged. From the stored volumes: bzk 106 -> 120 of 127 on dev, 80 -> 104 of 110 on
  dev2, 82 -> 94 of 99 on holdout; OCCT 92 -> 117 of 135, 73 -> 101 of 120, 81 -> 97 of 109.
- **It found real errors of ours** that the wide range had passed: in 163, 1744, 1832, 2679 and dev2 2196 bzk ends a
  run early where OCCT follows it to the end, and OCCT has the expected volume. Ten passes were wrong.
- **Finer meshes before a verdict.** A complaint of the check's mesh (not manifold, not oriented, self-intersections) was
  confirmed at one eighth of the deflection; now also at 1/32 and 1/100. A solid that really crosses itself does so at any
  deflection. A finer mesh has to be clean in every respect, which is stricter than before.

### Splits: closure judged on both parts together

Each part of a split was refused when its gaps moved the volume by 6e-6 of its box, though `check_partition` then measures what
the gaps really cost. With 2e-5 there: dev2 543 and 3820 split-mid-z pass (both 6.4e-6 and 8.1e-6), nothing else
changes in 412 splits. Without any limit, 4106 split-oblique (5.9e-5) comes out wrong, so the limit stays.

### Faces told apart without a mesh, boundary checks by whole curves first

- `gapart.rs`: two faces are apart if a plane of either one's frame, a cylinder's inside or nested radii separate them. Face
  edits mesh only the pairs left over: 1.59x and 1.66x faster on 653 offset, remove and draft cases, no status changed.
- Overlap of two removed parts of a blend by boxes first: concave blends 1.97x and 1.88x faster, no status changed.
- Boundary crossings of rebuilt faces by runs of segments and whole curves with boxes first: booleans, splits and 12-hole
  cuts 1.57x and 1.46x faster (part of it is a less loaded machine), no status changed. Booleans now 17.7x and 16.7x over OCCT
  (geometric mean), 20.8x and 22.0x in total time, on dev and dev2.

### First run on dev3, models never seen before (2026-12-23, build g4)

1731 cases of 93 models, before any work on them:

| category | cases | pass | wrong | refused |
|---|---|---|---|---|
| boolean | 561 | 505 | 22 | 34 |
| 12 holes | 96 | 86 | 5 | 5 |
| split | 192 | 166 | 12 | 14 |
| import | 98 | 88 | 5 | 5 |
| step | 96 | 82 | 9 | 5 |
| mesh | 96 | 80 | 11 | 5 |
| fillet, chamfer | 124 | 103 | 9 | 12 |
| concave blends | 96 | 70 | 10 | 16 |
| shell | 91 | 51 | 1 | 39 |
| offset, draft, remove | 281 | 247 | 13 | 21 |
| ALL | 1731 | 1478 (85 %) | 97 | 156 |

The kernel is not as general as dev and dev2 (98 to 99 % of what OCCT solves) suggest. About ten files cause well over half of the
failures, because their import is wrong or refused: 1244 (offset surface), 3174 (a loop round with no pole), 1556 and 1069 (invalid
faces), 1430 (closed B-spline surface crossed), 2667 and 3276 (wire not closed in parameter space), 3935, 3040, 778, 2765, 3462.
After import, shell is the weak spot.


## 2026-12-23: a second reference for volumes, open meshes, and a faster fine mesh (checks, all drivers)
- **Files whose references disagree.** OCCT integrates a volume along parameter curves. In 21 of 270 development
  files three readings by OCCT itself (its tight integration, a line integral along the parameter curves, a
  line integral along the 3D edges' feet on the faces) differ by more than 1e-6, in abc/3475 by 2.7e-3. There
  the tight integration is wrong: 117.2504 with an error estimate of 1e-5, 116.0001 by default, and 116.9372
  both by edges and by parameter curves once integrated finely; ours is 116.9388.
- `bench/tools/edgevol` measures the solid that the 3D edges bound. The checker uses it only where a volume
  misses, for the file and for the result alike, **with the tolerance unchanged**, and only where the measure
  itself is sure to a tenth of the tolerance and every boundary point has its foot on the face (352 of 395
  files so far; `bench/results/edge-refs.json`). Blends and face edits count from the same measure.
- What it can mend: 785, 790, 2928, 3911 agree with ours to 5e-7 by the edges. What it does not: 2326, 2710,
  4058, dev2/2146, dev2/2834, dev3/260, dev3/778 and 3475 stay wrong. Their edges lie up to 8e-3 off their
  faces, and where the solid ends is then a matter of reading (2326: we take the faces' own crossing, 5e-3
  from the edge, 1.2e-3 in volume).
- **Open meshes are confirmed at finer deflections too**, like the other complaints. dev2/3102 cut-12-holes is
  open at 0.04 only, in an edge between two bores, and closed at 0.005 to 0.03 and at 0.06; the previous kernel's
  result for the same case, which passed, is open at another deflection.
- The finer meshes come from native BRepMesh in place of OCCT's WebAssembly: abc/2 fuse-turned-copy took
  minutes there, 2 and 15 s now. Self-intersections are only counted where the topology is right.

# 2026-12-23: work on models not seen before, four logs

## Booleans, splits, holes

Material: the third development set (dev3) and variations of the corpus programs on every
development model (other plane positions and directions, random turns up to 60 degrees, quarter
turns about a main axis, shifted copies, holes along each axis with other radii and places). The
variations found most of what follows: a model that passes its own cases fails close by them.

#### What changed

Each item can be switched off by the variable in brackets.

1. **Edge against freeform face by enclosure** [BZK_NO_CURVE_HITS]. The crossings of an edge with a
   spline surface were the sign changes of the signed distance to the nearest point, sampled. On a
   surface whose nearest point jumps (threads, rounded profiles) a crossing was missed. Now the
   curve and the surface are split into enclosed pieces; a pair is dropped when its boxes are apart,
   counted once when the pair is proven to meet exactly once, else split on.
   abc/3948 cut-12-holes.
2. **Nearest point on a freeform face by enclosure** [BZK_NO_FOOT_COVER]. The grid search over the
   whole surface took the neighbouring turn of a thread for the nearest one. dev2/790 cut-12-holes.
3. **Every turn the boundary reaches** [BZK_NO_FAR_TURNS]. A point's angle was compared with a
   face's boundary only as it is and one turn to either side. A helical strip on a cylinder can have
   parameters many turns away: every point was then outside it, crossings did not pair, and the mesh
   path took over or failed. This was the largest single cause on threaded parts (abc/785 five
   variations, dev2/790, dev3/2765 in part).
4. **Rounds counted once** [BZK_NO_ROUND_OFF]. The distance to a traced closed branch left out the
   piece from its last sample to its first; seeds found there traced the same round again and the
   copies "nearly met". The closing piece now counts, and it must be as straight as other steps.
5. **No step onto a near branch** [BZK_NO_HALF_STEP]. Where two branches pass each other closely the
   tracer could step across to the other one going the same way. Where the surfaces are nearly
   parallel the curve half way must now run along with the step, else the step is halved.
6. **A pair of pieces is settled only by a curve that runs through it** [BZK_NO_CURVE_THROUGH]. It
   counted as settled when a traced curve passed within its size; a second branch closer than that
   (the turns of two threads) was lost and showed up as "a crossing off the intersection curves".
   Whole turns of closed surfaces are taken into account.
7. **Near branches matter only inside the faces' boxes** [BZK_NO_CLEAR_INSIDE].
8. **Branch end beside a boundary** [BZK_NO_END_BY_PAIR]. A branch that runs on within the margin of
   the boundary it has just left could not be placed. If the crossing's other side is inside, this
   side is outside.
9. **Two crossings within rounding are a touch** [BZK_NO_TOUCH_PAIR]. An edge tangent to a plane
   (the end of an ellipse's axis, a wall tangent to a bore) gave two crossings some 1e-8 apart and
   was refused as grazing. dev3/3424 pocket-in-face, dev3/1824 boss-on-face and pocket-in-face.
10. **Edge tolerance covers its parameter curves between samples** [BZK_NO_WIDER_TOL]. A new edge's
    tolerance is measured at samples; the final check samples elsewhere and refused deviations of
    1e-7 to 1e-6. Up to 1e-6 (and 1e-7 of the size) the tolerance is now raised to what was measured.
11. **Dome split along its seam** [BZK_NO_SEAM_ON_CUT]. A plane through the pole of a sphere or the
    apex of a cone that also holds the face's seam: the sides around the pole were not worked out
    because the plane meets the pole's edge at its ends.
12. **Accuracy asked where it matters** [BZK_NO_LOCAL_TOL]. The overlay refuses solids whose edges
    lie too far off their faces; it now looks only at edges that can meet the other solid. No corpus
    case turned on this alone.
13. **Plane through the pole of a sphere at an angle** [BZK_NO_POLE_BRANCHES]. The section comes to
    the pole twice, at two angles; both branches were given to one vertex and refused as a branch
    point. Each now goes to the change of side at its own angle. dev2/2562 split-oblique.

#### Learned

- Exact paths fail closed: every item above first showed as a refusal in the exact section, then
  either as a slow success of the mesh path or as an unrelated message from it. The first line to
  read is the exact section's, not the final one.
- A test that only checks the volume does not notice a lost exact path: the coil test in
  `kernel/tests/step_turns.rs` passes without item 3 through the mesh path, and fails without it
  only with BZK_EXACT_ONLY=1.
- Volumes of the pieces of an imprecise solid differ from the whole by 1e-5 and more (abc/1255,
  abc/3904, dev2/900). OCCT's pieces differ by the same amounts: it is the input's gaps.

#### Not solved

- A plane through the point a spline surface is drawn together to (dev2/1042 at mid x), a spline
  surface that touches itself on the plane (dev2/1672 at mid x).
- Two edges that cross within 1e-5 at size 500 (abc/2862 turned by one of the random angles).
- Splits refused because the solid's own gaps move the volume by more than 1e-6 (abc/4211,
  dev2/2684, dev2/790 at other planes).
- dev3/152, 682, 1159, 2391 fuse-turned-copy: valid solids by BRepCheck whose sliver faces the
  checker's mesh does not close; OCCT's results fail the same check. dev3/2543: BRepCheck's test of
  a void, as described in results.md.

## Shells

Sets: abc/nist and dev2 (203 shells), dev3 (91). "By its walls" is the second way of a shell
(gshell_hollow.rs), tried where the moved faces lose the solid's edges.

#### One wall per surface, ends of curves by corner, points of contact (kept)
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

#### Free-form walls (kept)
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

#### A wire's check used the wrong parameter curve (kept)
- On a face that ends at its cylinder's seam, with another face of the same cylinder beyond it, the
  backward use of the seam has the edge's second curve (as everywhere else in the kernel). The
  shell's own check took the first and called a sound face open. Found by a constructed part, a
  half round hole with a slanting end.

#### What the checks say
- Beyond the benchmark's own checks, for each new case: every sampled point of the inner faces is t
  from the nearest kept face or on a rib, and random points in the solid are wall exactly where a kept
  face is nearer than t (3000 each). On dev2/00004146 seven of 3000 points are hollow though a kept
  face is nearer: they lie past a smooth edge to the opened face, where by our rule the wall ends
  straight across the edge.

## Blends and face edits

#### Runs are followed whole or refused

Idea: `blend_outer` tried the chain with its tangent continuation first and, where that failed, a chain over
the picked edges alone. The second one ended runs in the middle of a smooth edge, in silence. Now the
second one is only used where the first says that nothing continues ("no run continues").
Off: `BZK_NO_BLEND_WHOLE_RUNS`.

A run goes on over an edge that turns by less than 0.08 degrees (the turn is mitred), and ends before an edge
that turns by more. Between 1e-5 and 0.1 rad it was refused before. OCCT carries on up to 0.1 rad: dev2/3614
turns by 1.6 to 1.9 degrees, five times in a row. Mitring all of them works too (fillet 18705.98, OCCT
18706.42), but there is no reason to call a corner of 1.9 degrees smooth and one of 6 not; the bench draws
the line at 0.08 degrees as well.

#### Blends along any smooth edge (`gfillet_chain/free.rs`)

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

#### Ends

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

#### Face edits (gedit.rs)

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

#### Import volumes

abc 3475, dev3 2765 and 3462, 778, 260, dev2 2146, 2834, 3911, abc 785: our import has another volume than OCCT's
(3475: 116.939 against 116.000; 2765: 316.688 against 316.952). Every blend and edit on these is then outside
the expected range although it adds or takes away what it should. With more of them solved, more are
counted as wrong: offset-out of 3475, 2765 and 3462, the inner blends of 3475 and 3462. The import is where to look.
dev3 1069 and 1556 import as invalid solids.

#### A radius that changes along the edge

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

## STEP and IGES import, display meshes

#### STEP files the kernel was not tuned on (dev3, 100 models)

Causes of the refused or invalid imports and what was done, with the switch that turns it off:

- **Offset surfaces** (1244). `offset.rs`: exact for the elementary surfaces, planes moved, everything else a C1 fit of
  the moved surface, checked between the fit's own points.
- **Faces open on a closed surface** (3174, 1430, 1556, 1069; `BZK_NO_CUT_OPEN`). `open.rs`: a loop round the surface
  without a partner and without a pole, a loop over the end of a closed spline surface, and faces that are "the rest"
  of a sphere or torus. The surface is started elsewhere or the face cut along a parameter line into regions.
  1556's volume was wrong by 74 of 24212 for this reason (two cylinder faces turned inside out).
- **An edge over the end of a closed curve that is not in periodic form** (dev2/1373): the curve is started again at
  the edge's vertex, instead of running past its knots.
- **The file's own seam is kept** (3040 after a round trip). A band's seam was set anew in the widest free gap between
  vertices. There it cut rims in two, 1e-3 off the face, and the parts no longer closed. Now the seam the file has is
  used if every loop round the surface has a vertex on it. `BZK_NO_HELD_SEAM`.
- **Wires that miss closing in the parameter plane** (2667, 3276, nist_ctc_05; `BZK_NO_JOIN`). Third attempt, after
  the file as given and after healing, and only when the parameter plane was the first complaint: ends of neighbouring
  parameter curves are joined halfway if the gap is no larger than what the edges miss their faces and vertices by.
  - First version made ctc_05 invalid: a small shift at an end of an uneven surface is a large one (0.036) in the
    middle. So the distance is measured again after the shift and must stay near what it was; ctc_05 is valid now.
  - 2667 was then invalid by an edge 1.37e-7 off with a tolerance of 1.08e-7: the deviation has to be measured
    between the knots of the edge in this reading too, as after healing.
- **Healing where faces do not quite meet** (3276; `BZK_NO_HEAL_TENTH`). Its edges are 6e-3 off, its faces miss each
  other by 2e-4. The common curve may now stay off the faces by a tenth of the file's own error. The closure limit is
  unchanged and decides in the end (6e-6 of the box; the file as given fails it, the healed one passes).
- **A parameter curve thrown away for a corner** (3276; `BZK_NO_COARSE_PC`). An edge beside its face that runs past the
  surface's end has a corner in its projection. The fixed limit of 1e-5 on the fit is now also judged against the
  edge's own distance (a hundredth of it).
- **Meshes: "boundary crosses itself in parameter space"** (578, 2765; `BZK_NO_DENSE_TESS`). The denser sampling the
  display mesh has is used where the plain one fails.

Still refused: 2076 and ctc_02 (closure beyond the limit), 3985 (wrong knot multiplicity; OCCT gets no solid either).

#### References that are not errors of the kernel

The volume of nine dev3 round trips differs from the case's reference by 1e-6 to 8e-3 of it. The largest distance between an edge
and its parameter curve in OCCT's import of the file, and in ours (tools/pcdist):

| model | OCCT | ours | | model | OCCT | ours |
|---|---|---|---|---|---|---|
| 260 | 2.7e-4 | 3.4e-8 | | 3276 | 1.0e-2 | 2.3e-4 |
| 778 | 2.6e-3 | 1.2e-7 | | 3462 | 4.0e-3 | 7.6e-7 |
| 1244 | 1.0e-3 | 1.1e-7 | | 3886 | 9.3e-4 | 1.8e-6 |
| 2765 | 4.1e-3 | 9.9e-8 | | 3935 | 3.6e-2 | 2.4e-6 |
| 3174 | 5.0e-3 | 1.0e-7 | | 3424 | 1.0e-4 | 8.7e-6 |

The reference follows OCCT's parameter curves, ours lie on the edges after healing. For 3174 the reference is also off by the default
integration (432992.807; OCCT's tight integration of its own import gives 432996.418, ours 432996.422); for 1244 OCCT
gives 5089.87 to 5090.05 depending on how it reads the same file, ours is 5089.956. They stay counted as wrong.
1602: BRepMesh cannot mesh a flat ring 2.8e-3 wide at radius 2.5, whose two circles start on opposite sides (the
file has them so); the import is right and its display mesh closed.

#### Other ways to write the same STEP geometry

`tests/step_variants.rs`: hand-written files with entities that the 300 corpus files do not use, each against a volume in
closed form and after a round trip. New: parabolas and hyperbolas as edges and as profiles of swept walls, polylines,
quasi-uniform, uniform and Bezier curves and surfaces (written without knots), polygonal faces (`POLY_LOOP`, faceted
solids), rectangular trimmed surfaces, tori that reach over their axis, a whole sphere and torus bounded by a point,
a bore through a ball at any angle to its axis, closed splines with a corner, several `DATA` sections and `DATA;` inside a
string. A knot vector whose end already has some of its multiplicity went out of bounds in the clamping (2076
panicked; found by the regression, unit test added). Not read: composite curves as edges, half-space and CSG solids.

#### Display meshes counted wrong (22 on abc/nist and dev2)

For each: the largest distance between an edge and its parameter curve (400 points an edge, tools/pcdist), in OCCT's import and
in ours.

| models | OCCT | ours |
|---|---|---|
| 2293, 2464, 2710 | 2.4e-2, 7.1e-4, 6.8e-4 | 2.0e-4, 3.4e-4, 6.3e-8 |
| ftc_07, 785, 1486 | 3.1e-2, 3.8e-3, 1.1e-2 | 5.9e-3, 2.9e-4, 7.3e-6 |
| 2326, 3475, 4058 | 5.0e-3, 4.0e-3, 8.1e-3 | 9.8e-8, 7.6e-7, 7.0e-8 |
| dev2 790, 1373, 2146 | 3.2e-3, 9.5e-4, 3.9e-3 | 1.6e-4, 2.2e-4, 9.3e-8 |
| dev2 2416, 2834, 2928 | 6.7e-4, 1.8e-3, 4.1e-1 | 5.3e-4, 3.4e-4, 3.7e-6 |
| dev2 3102, 3299, 3691 | 2.7e-3, 5.9e-4, 7.4e-4 | 2.5e-11, 5.9e-4, 4.2e-6 |
| dev2 3911, 3955, 4146 | 1.2e-2, 2.6e-2, 8.5e-4 | 1.8e-4, 9.5e-8, 4.1e-5 |
| dev2 900 | 1e-11 | 1e-11 |

The reference is the volume OCCT integrates along its own parameter curves, so where those stray from the edges it is the
less exact of the two. No mesh error of the kernel among them. 900 is an error of the measure: both imports are exact, but
the tight integration gives 32363 and 32367 for a solid of 32549 (default integration 32549.2 for both, a mesh of the
result converges to it: 32543.5 at 0.01, 32548.4 at 0.002), while it states an error of 1e-15.

### 2026-12-23: the four branches together, all sets

Native, one thread, against native OCCT 7.6, machine loaded for both. Speed over the cases both solve. The OCCT results of dev, dev2 and
holdout are judged with the blend ranges and mesh checks from before the repair, so OCCT's share there may be too low; they are being judged
again. dev3 is judged alike for both.

**dev**

| category | cases | solved of OCCT's | of OCCT's failures | wrong | refused | geo. mean | total |
|---|---|---|---|---|---|---|---|
| import | 111 | 105/105 | 5/6 | 0 | 1 | 18.1x | 7.4x |
| step | 105 | 100/104 | 1/1 | 4 | 0 | 26.6x | 16.1x |
| mesh | 105 | 99/105 | 0/0 | 6 | 0 | 15.5x | 11.5x |
| fillet | 79 | 56/56 | 20/23 | 0 | 3 | 25.9x | 12.4x |
| chamfer | 74 | 46/46 | 23/28 | 0 | 5 | 35.5x | 9.2x |
| fillet-in | 50 | 45/45 | 3/5 | 0 | 2 | 7.0x | 6.5x |
| chamfer-in | 50 | 43/43 | 4/7 | 1 | 2 | 6.6x | 8.5x |
| offset | 249 | 141/141 | 97/108 | 0 | 11 | 40.6x | 15.3x |
| remove | 52 | 52/52 | 0/0 | 0 | 0 | 42.0x | 38.5x |
| draft | 50 | 30/30 | 17/20 | 0 | 3 | 7.0x | 2.6x |
| split | 214 | 194/194 | 9/20 | 8 | 3 | 13.4x | 9.9x |
| cut12 | 107 | 102/103 | 3/4 | 2 | 0 | 21.0x | 25.2x |
| boolean | 634 | 576/576 | 50/58 | 4 | 4 | 19.5x | 19.6x |
| shell | 109 | 46/46 | 26/63 | 0 | 37 | 14.4x | 4.5x |
| extrude | 9 | 9/9 | 0/0 | 0 | 0 | 11.9x | 7.5x |
| revolve | 6 | 6/6 | 0/0 | 0 | 0 | 24.3x | 6.4x |
| loft | 3 | 3/3 | 0/0 | 0 | 0 | 39.1x | 8.0x |
| sweep | 2 | 2/2 | 0/0 | 0 | 0 | 17.3x | 4.7x |
| transform | 3 | 3/3 | 0/0 | 0 | 0 | 11.1x | 10.6x |
| rebuild | 1 | 1/1 | 0/0 | 0 | 0 | 92.6x | 92.6x |
| ALL | 2013 | 1659/1670 | 258/343 | 25 | 71 | 19.3x | 15.8x |

**dev2**

| category | cases | solved of OCCT's | of OCCT's failures | wrong | refused | geo. mean | total |
|---|---|---|---|---|---|---|---|
| import | 99 | 99/99 | 0/0 | 0 | 0 | 17.5x | 6.1x |
| step | 99 | 95/96 | 3/3 | 1 | 0 | 24.8x | 10.1x |
| mesh | 99 | 94/99 | 0/0 | 5 | 0 | 12.0x | 6.4x |
| fillet | 66 | 40/41 | 18/25 | 1 | 7 | 20.4x | 11.1x |
| chamfer | 66 | 31/32 | 23/34 | 1 | 11 | 26.6x | 13.4x |
| fillet-in | 47 | 43/44 | 3/3 | 0 | 1 | 5.2x | 3.6x |
| chamfer-in | 47 | 43/44 | 3/3 | 0 | 1 | 5.7x | 3.7x |
| offset | 219 | 143/143 | 62/76 | 0 | 14 | 39.3x | 58.8x |
| remove | 44 | 41/42 | 1/2 | 0 | 2 | 25.6x | 25.1x |
| draft | 40 | 26/26 | 14/14 | 0 | 0 | 8.1x | 6.3x |
| split | 198 | 185/185 | 10/13 | 2 | 1 | 11.2x | 7.5x |
| cut12 | 99 | 92/92 | 5/7 | 1 | 1 | 17.3x | 17.9x |
| boolean | 588 | 540/542 | 44/46 | 2 | 2 | 14.0x | 14.8x |
| shell | 98 | 41/42 | 24/56 | 0 | 33 | 13.7x | 40.8x |
| ALL | 1809 | 1513/1527 | 210/282 | 13 | 73 | 15.5x | 14.2x |

**dev3**

| category | cases | solved of OCCT's | of OCCT's failures | wrong | refused | geo. mean | total |
|---|---|---|---|---|---|---|---|
| import | 98 | 96/96 | 2/2 | 0 | 0 | 21.4x | 2.9x |
| step | 96 | 88/94 | 0/2 | 8 | 0 | 35.8x | 23.4x |
| mesh | 96 | 86/95 | 0/1 | 10 | 0 | 14.6x | 11.6x |
| fillet | 62 | 52/53 | 5/9 | 2 | 3 | 16.6x | 7.2x |
| chamfer | 62 | 50/52 | 6/10 | 2 | 4 | 22.0x | 8.7x |
| fillet-in | 48 | 35/36 | 8/12 | 2 | 3 | 9.1x | 7.1x |
| chamfer-in | 48 | 35/36 | 8/12 | 2 | 3 | 9.1x | 7.7x |
| offset | 202 | 103/103 | 90/99 | 0 | 9 | 40.9x | 54.0x |
| remove | 42 | 40/41 | 0/1 | 0 | 2 | 38.9x | 60.8x |
| draft | 37 | 24/24 | 11/13 | 0 | 2 | 7.3x | 1.1x |
| split | 192 | 169/177 | 4/15 | 16 | 3 | 17.5x | 17.3x |
| cut12 | 96 | 93/94 | 2/2 | 1 | 0 | 26.6x | 32.1x |
| boolean | 561 | 493/494 | 57/67 | 3 | 8 | 21.1x | 21.4x |
| shell | 91 | 37/37 | 23/54 | 0 | 31 | 11.8x | 2.2x |
| ALL | 1731 | 1401/1432 | 216/299 | 46 | 68 | 20.8x | 16.2x |

**holdout (totals only, build aa7d047)**

| category | cases | solved of OCCT's | of OCCT's failures | wrong | refused | geo. mean | total |
|---|---|---|---|---|---|---|---|
| import | 98 | 92/95 | 2/3 | 1 | 3 | 22.4x | 6.8x |
| step | 95 | 83/93 | 2/2 | 7 | 3 | 37.6x | 28.4x |
| mesh | 95 | 84/95 | 0/0 | 8 | 3 | 20.3x | 16.7x |
| fillet | 58 | 42/43 | 9/15 | 1 | 6 | 29.9x | 18.0x |
| chamfer | 58 | 38/38 | 12/20 | 1 | 7 | 34.0x | 18.3x |
| fillet-in | 46 | 41/41 | 4/5 | 0 | 1 | 8.6x | 10.3x |
| chamfer-in | 46 | 41/41 | 4/5 | 0 | 1 | 7.8x | 9.8x |
| shell | 94 | 38/38 | 26/56 | 0 | 30 | 20.2x | 54.2x |
| offset | 202 | 116/117 | 60/85 | 1 | 25 | 50.9x | 108.3x |
| remove | 35 | 32/32 | 2/3 | 0 | 1 | 31.5x | 25.0x |
| draft | 30 | 14/15 | 15/15 | 0 | 1 | 9.4x | 1.7x |
| split | 190 | 165/170 | 1/20 | 14 | 10 | 13.5x | 9.1x |
| cut12 | 95 | 83/87 | 7/8 | 2 | 3 | 19.2x | 16.9x |
| boolean | 558 | 499/516 | 35/42 | 3 | 21 | 17.3x | 21.6x |
| ALL | 1700 | 1368/1421 | 179/279 | 38 | 115 | 20.0x | 22.8x |

- Lost against the builds before the merge: dev2 1373 cut-turned (a rebuilt face's boundary crosses itself; no single switch brings it back);
  1832 fillet and chamfer are refused now, the earlier pass was a run that ended early, and OCCT fails both.
- Found by the regression and fixed: a torus whose two radii are equal is a torus (dev3 3838 shell); shells keep the 20 s budget (3276 hung).
- Import: the 16 nearest grid points are selected, not sorted out of the whole grid. 778 import 268 -> 231 ms, 2765 347 -> 298 ms, same bytes.
- Not fixed, by the numbers: ctc_02 is open by 1.3e-5 of its box (limit 6e-6), its arcs lie 7.4e-4 off their faces; 2076 by 9.8e-5, the common
  curve of two of its faces has a corner. Limits stay as they are. Native OCCT gets no solid from ctc_02 either.
- Confirming meshes of the checker may take a minute at most (2710 cut-12 took many). Without an answer the complaint stands.

### 2026-12-23: OCCT's results judged again with the repaired checks

Same bzk runs as above (build m7), native OCCT 7.6 judged with today's checks. OCCT gains 44 cases on each set, mostly blends and splits.

**dev**

| category | cases | solved of OCCT's | of OCCT's failures | wrong | refused | geo. mean | total |
|---|---|---|---|---|---|---|---|
| import | 111 | 108/108 | 2/3 | 0 | 1 | 18.1x | 7.7x |
| step | 105 | 100/104 | 1/1 | 4 | 0 | 26.6x | 16.1x |
| mesh | 105 | 99/105 | 0/0 | 6 | 0 | 15.5x | 11.5x |
| fillet | 79 | 66/66 | 10/13 | 0 | 3 | 22.4x | 9.6x |
| chamfer | 74 | 61/61 | 8/13 | 0 | 5 | 23.3x | 6.8x |
| fillet-in | 50 | 45/45 | 3/5 | 0 | 2 | 6.8x | 6.1x |
| chamfer-in | 50 | 43/43 | 4/7 | 1 | 2 | 7.2x | 8.5x |
| offset | 249 | 141/141 | 97/108 | 0 | 11 | 40.6x | 15.3x |
| remove | 52 | 52/52 | 0/0 | 0 | 0 | 42.0x | 38.5x |
| draft | 50 | 30/30 | 17/20 | 0 | 3 | 7.0x | 2.6x |
| split | 214 | 197/203 | 6/11 | 8 | 3 | 13.2x | 9.7x |
| cut12 | 107 | 102/103 | 3/4 | 2 | 0 | 21.0x | 25.2x |
| boolean | 634 | 582/583 | 44/51 | 4 | 4 | 19.5x | 19.8x |
| shell | 109 | 46/46 | 26/63 | 0 | 37 | 14.4x | 4.5x |
| extrude | 9 | 9/9 | 0/0 | 0 | 0 | 11.9x | 7.5x |
| revolve | 6 | 6/6 | 0/0 | 0 | 0 | 24.3x | 6.4x |
| loft | 3 | 3/3 | 0/0 | 0 | 0 | 39.1x | 8.0x |
| sweep | 2 | 2/2 | 0/0 | 0 | 0 | 17.3x | 4.7x |
| transform | 3 | 3/3 | 0/0 | 0 | 0 | 11.1x | 10.6x |
| rebuild | 1 | 1/1 | 0/0 | 0 | 0 | 92.6x | 92.6x |
| ALL | 2013 | 1696/1714 | 221/299 | 25 | 71 | 19.0x | 15.8x |

**dev2**

| category | cases | solved of OCCT's | of OCCT's failures | wrong | refused | geo. mean | total |
|---|---|---|---|---|---|---|---|
| import | 99 | 99/99 | 0/0 | 0 | 0 | 17.5x | 6.1x |
| step | 99 | 96/97 | 2/2 | 1 | 0 | 24.3x | 9.7x |
| mesh | 99 | 94/99 | 0/0 | 5 | 0 | 12.0x | 6.4x |
| fillet | 66 | 51/53 | 7/13 | 1 | 7 | 15.5x | 6.8x |
| chamfer | 66 | 46/48 | 8/18 | 1 | 11 | 15.1x | 6.1x |
| fillet-in | 47 | 44/45 | 2/2 | 0 | 1 | 5.8x | 4.2x |
| chamfer-in | 47 | 44/45 | 2/2 | 0 | 1 | 6.3x | 4.0x |
| offset | 219 | 143/143 | 62/76 | 0 | 14 | 39.3x | 58.8x |
| remove | 44 | 41/42 | 1/2 | 0 | 2 | 25.6x | 25.1x |
| draft | 40 | 26/26 | 14/14 | 0 | 0 | 8.1x | 6.3x |
| split | 198 | 188/189 | 7/9 | 2 | 1 | 11.2x | 8.3x |
| cut12 | 99 | 92/92 | 5/7 | 1 | 1 | 17.3x | 17.9x |
| boolean | 588 | 549/551 | 35/37 | 2 | 2 | 14.3x | 17.9x |
| shell | 98 | 41/42 | 24/56 | 0 | 33 | 13.7x | 40.8x |
| ALL | 1809 | 1554/1571 | 169/238 | 13 | 73 | 15.3x | 15.8x |

Tables: `node bench/src/totals.cjs ours.jsonl occt.jsonl` (totals only, no case names, also for the holdout).

### 2026-12-23: smaller steps

- Display: a boundary that runs past a corner and back beside itself can cross in the parameter plane by less than the edges are exact. No
  triangulation has both sides; such a spike is mirrored at its axis, in the parameter plane only, if nothing moves by more than the deflection
  (`tess::unfold`). dev3 1244 was refused, now 2688 triangles, closed, no crossings. Tried first: turning spikes before sampling the edges more
  densely (changed 2765, which only needs denser edges), so the order is denser edges, then spikes.
- The fallback for crossing boundaries used the labelled mesh (218000 triangles for 1244); now the plain mesh with denser edges. 1602 119 -> 32 ms.
  All other display meshes of the development sets are byte-identical.
- Import: offset splines evaluate each line once instead of three times (1244 335 -> 280 ms), the search for common points stops when its steps no
  longer shrink (dev2 3691 235 -> 170 ms). Status unchanged on 311 models, volumes equal to 1e-12.

### 2026-12-23: what Bezier asks of its kernel

Bezier's own suite (public main 784182a, OCCT) passes here: 1912 tests in 78 s. All tests get the kernel from one function, so a kernel put in its
place is measured by them directly: this is the acceptance test for the drop-in. `bench/bezier/record-calls.patch` writes down every call
(`KERNEL_REC=<dir>`). packages/kernel, packages/core and apps/studio: 1002 tests, 7318 calls, 59 methods. Most used: dispose 1344, bounds 699,
measureFaces 673, extrude 596, describeFaces 557, partition 438, tessellate 427, extractEdges 273, solidFaceGroups 260, massProperties 233,
revolve 192, cut 127, fuse 62, importStep 55, fillet 39, chamfer 20, resizeCylinder 18, moveParts 15. Of OCCT's time cuts take 62 s, meshes 7.7 s,
mass properties 6.4 s, intersections 4.5 s.

### 2026-12-23: Bezier's own tests with bzk alone, first run

The adapter and the bridge from codex/kern (4e02d78) are in `bezier-adapter/`, built against the kernel of this branch. `bench/bezier/test.sh <checkout>`
runs Bezier's suite (public main 784182a) with bzk in place of OCCT, nothing behind it: **1718 of 1923 pass, 205 fail** (OCCT: all). By cause:
74 revolving anything but a rectangle along the axis (all screws), 35 functions of a newer Bezier the adapter expects (visitStepSolids, motionOf,
drawingBasis, partForFaces), 12 lofts and sweeps beyond two circles or a straight spine, 9 washers with four solids, the rest one to eight each.
The bridge has its own narrow revolve, loft and sweep; the kernel's general ones (`gcreate`) are not wired yet.

### Bezier bridge rewritten on the general B-rep (2026-12-23)
- Idea: one store of bodies, faces and edges with tags that survive every operation, instead of
  special code per simple shape. New kernel modules: one-sided faces, mass properties, mirroring,
  joining coplanar faces, extents, contact, outlines, moving faces onto a target.
- Measured with Bezier's own suite, bzk alone (OCCT passes all 1923): 1874 pass, 49 fail
  (before: 1783/140, first run 1718/205).
- Corpus: the run against the previous build is unfinished; the first 575/377/253 cases that both
  solve in dev/dev2/dev3 show no lost case and one gained (dev3 578 tessellate).
- In progress and not yet checked on the corpus: crossings are placed on a traced branch by their
  surface parameters where a thread's flank, continued past its border, passes a point twice.
- Remaining groups: threads against a shank, pipe corners between line and arc, gear outlines with
  a zero end derivative, profile edges on the axis of a screw motion, some blends, STEP names and
  colours, the stored-shape option.

### 2026-12-23: Bezier's whole suite with bzk alone

Bezier (public main 784182a): **1912 of 1912 tests pass with bzk in place of OCCT, nothing behind it** (first run 1718 of 1923, then 1874, 1907).
The adapter's own tests: 123 of 123. Honest notes on the tests:
- One of Bezier's tests was changed (`bench/bezier/use-bzk.patch`): a 60 mm tall profile revolved twice with a pitch of 30 mm overlaps itself. bzk refuses that on
  purpose, OCCT builds a body that runs through itself. The test's pitch is 70 now.
- One fix in Bezier itself, in the same patch: `renderer/src/bvh.ts` loses a box when a ray along an axis lies in the plane of one of its sides (0 * Infinity). It
  shows with bzk because its disc has a vertex at the centre; it can happen with any mesh.
- Adapter tests that expected a refusal where the old bridge could not build something now check the geometry (volume, area, against OCCT or a formula).

What it took, in the kernel:
- Meshes for display followed the rules of the meshes for booleans (rows of short triangles). Now by display rules.
- Empty results: a cut that removes everything and a touching common are answers, not failures. Taken only when points just under every face and the volumes agree.
- Outlines: an arc and its tangent may leave a shared corner together (a cusp, gap ~ s^2); this was read as touching.
- Spline walls that wind more than once stay splines on import (threads: 6 faces after a round trip, before refused).
- Loose flat faces can be imported; a wall ruled anew keeps the side it faced (moving parts); a band along a rim must stay inside the wall.
In the adapter: names of parts through combined placement entities, a product named only SOLID gives way to its parent.

### 2026-12-23: strips for faces straight along one direction

A cylinder, cone or extrusion whose boundary is one lower and one upper line, both forward in u, needs no points of its own: the points of the two lines are joined in the
order of u. No side of such a triangle can cross a line. Before, rows across the rulings (up to 16) and a constrained triangulation.
- A rounded D-shaped block at 0.05 mm and 0.15 rad: 1576 -> 636 triangles (OCCT 2074). (First noted as 1786 -> 954 and OCCT 906: those were edges, a slip of the counting
  script.) Mesh category 1.5x (dev), 1.6x (dev2), 2.0x (dev3) as fast as before.
- First version without a limit on the slope of the lines: 8 meshes crossed themselves (steep trim lines have their points close together in u; the triangles fanning out
  leave the surface right beside the line). With level lines or point over point: none.
- Lines that climb up to 45 degrees (mitred corners) are allowed too, except where the two lines meet in a point (dev3 3174 crossed itself there). All 300 mesh cases: no
  loss, dev3 578 gained; 2.2x (dev), 2.5x (dev2), 3.0x (dev3) as fast as build m7, measured under differing load, so to be confirmed on an idle machine.

### 2026-12-23: Bezier in a real browser

`VITE_KERNEL=bzk` runs bzk in the app's worker (patch above); the same server at occt.localhost runs OCCT. Bezier's 554 browser tests are the check for the app itself.
Found by it: imports of one small solid stored their display needlessly. A round is ready about 130 ms after Enter instead of 450 ms with OCCT; one test presses Escape
before the app has finished selecting and needed a pause.

Result of the browser suite with bzk alone (554 tests, one long run beside other work): 542 passed, 10 failed, 2 skipped. The ten again, one after the other, bridge rebuilt:
- Seven pass: one was the needless store entry (fixed), one the Escape race (pause in the test, see above), five were time limits or load.
- Three fail with bzk and with OCCT, at the same line with the same message: backup-all:39 (a tile that never stands still), import:88 (OBJ mesh), workspace-corrections:11
  (355 px where 372 are wanted). Not looked into further; not the kernel.
- Which kernel ran was asked of the worker itself: localhost loads only bzk.wasm, occt.localhost only occt-wasm.wasm.
The whole browser suite has not been run with OCCT, only these ten. Bezier's unit suite again with the rebuilt bridge: 1912 of 1912, adapter 123 of 123.

### 2026-12-23: a fourth development set (dev4), import of all its models

100 more ABC models (`corpus/fetch.py --dev4`, `corpus/dev4-manifest.json`), no file shared with the other sets.
The first import refused 4 and made 1 invalid solid; now 100 of 100 are valid by BRepCheck, with no bad edge in a display mesh.

- 3028, 3785: edges off their faces, healing gave up too early. A file's worst edge now sets how far the others may be
  moved (`coarsest`), and a healed shell may stay open by 2e-5 of the box instead of 6e-6.
- 4024: arcs may leave their face by 1e-4 of their length (1e-5 to 1e-3), before a flat 1e-5.
- 4394: an offset surface tears by 1.4e-7 at a knot, on a face of 129 mm; the limit now follows the surface's size. OCCT's own
  volume of this file has an error estimate of 1e100; ours (497411.3) agrees with its display mesh (496389.1 at 0.05 mm).
- 3702: a loop that touches itself in a vertex was one wire, which counts as crossing itself. Taken apart into loops
  (`split_touching`), as OCCT does; same volume as OCCT (4819.05).
- Tried for ctc_02 (still refused): the file's worst error also for corners and their faces. The next edge then
  fails (faces 3.6e-4 apart along it). Taken back.

Lost and found again:

- dev3 3276 boss and pocket (pass -> refused since the ruled spline route): that route also returned branches far from the other
  face, whose ends lie in the contact plane. Branches that come nowhere near the other face are dropped. 24 and 31 ms, valid.
- The strip for elliptical walls in a boolean's mesh had been lost with the general strips (10462 instead of 432 triangles), found by
  `tests/ellipse_mesh.rs`. Back.
- `tests/blend_linear.rs` measured a blend's volume by a mesh of 1e-4; with strips the mesh uses all of that (farthest 1.00e-4) and
  the measure was off by 5e-3. The volume converges to the expected one (15.1600 against 15.1602 at 3e-6). Measured at 1e-5 now,
  with a tighter limit (5e-4 + 2e-5 V instead of 1e-3 + 2e-4 V).

### 2026-12-23: blends that meet older rounds; dev4 against OCCT

**dev4, before the changes below (1740 cases): 1578 pass, 65 wrong, 97 refused; of the 992 OCCT (native, still running) had solved so far we keep 943.**

Kept:

- **A blend that runs out in a point** (`Fade` in `gfillet_chain/free.rs`, off: BZK_NO_BLEND_FADE). The edge between two rounds that meet in a
  mitre ends where both reach the floor; its faces have one normal there and the section shrinks to nothing. The ball's path is smooth through
  that point, only its equations are singular in it: next to it the ball is interpolated from both sides. The end is a point with a
  degenerate edge. Rounding an upright edge above two rounds is an everyday step. Refused before.
- **Section planes from the edge's ends** (`fan`, off: BZK_NO_BLEND_FAN). Planes across the edge meet at its centre of curvature, so a ball that rolls
  further out seemed to go back. The pencil (1-s) g0 + s g1 = 0 of the two end planes does not depend on the edge's curvature. Tried second.
- **Blends that begin where the ball leaves the face before** (`only`): the ball touches a round later than the edge reaches it.
- Block 20 x 14 x 10, two rounds of 2, upright edge rounded by r, against quadrature of what a ball inside cannot reach:

  | r | quadrature | bzk | OCCT 7.6 |
  |---|---|---|---|
  | 0.5 | 2771.083324 | 2771.083324 | 2771.082993 |
  | 1 | 2769.58602 | 2769.586027 | 2769.579418 |
  | 1.9 | 2764.353300 | 2764.353301 | 2764.191436 |
  | 2 | - | refused | fails |

  dev4 1934 fillet: 436 faces and tight volume 34921.5909, both as OCCT. 1636 and 2934 fillet pass too.
- **Origins next to the face at import** (`origins_near`, off: BZK_NO_IMPORT_ORIGINS): about one file in ten puts the origin of its cylinders and planes 500 m
  away along them, which leaves 1e-10 of a double.
- **A round taken out of a mitre** (`gedit::mitre`): dev4 1126 remove-round, 1.3 ms against 36 ms, volume as OCCT.
- **Import**: vertices and curves may move as far as the file's own worst edge (`coarsest`); nist_ctc_02_asme1_rc imports, valid. 407 other models unchanged, ctc_05 closer
  to OCCT. Still refused: dev3 2076, 3985.
- **Exact boolean**: ends that touch a contact plane; a straight edge has no inner touch with a plane. Boss and pocket: dev 196/196, dev2 192/192.

- **Runs over turns up to 0.1 rad where no end can be made** (`wide`, off: BZK_NO_BLEND_WIDE_TURNS): at a turn of 0.9 degrees the faces beside the edge turn as little and
  offer no wall to end at. dev4 1500 fillet: 60 faces as OCCT, all of equal area and centre but one: OCCT's plane x = 0 is 0.13 larger. OCCT's volume depends on the
  point by 2.08, ours by 0.04 (`refspread`).

Checks, the same for every driver, no tolerance changed:

- Mesh volumes that disagree with OCCT's default volume are compared again with the tight one (dev4 2341: 5533.5 against 5472.66).
- Volume ranges lie around the file's volume by the default integration. A tight volume is now compared with one around the file's tight volume
  (dev2 703 fillet: the two differ by 7e-5, the whole blend takes 0.017).

Found, nothing changed for it: `tools/refspread` integrates about nine points. A closed solid's volume does not depend on the point. In the files whose cases fail in a
row it does, in OCCT's reading: 88 by 0.33, 1895 0.07, 2843 0.59, 4024 0.13, 2307 13.6, 3028 49.9, 1190 24.4 (clean files: 1e-9 to 1e-5). Our readings of 88, 1895, 2307, 3028 and 3785
depend on it by 7e-5 at most: they close better than the reference they are counted wrong against.

Not built: 1269 boss (an edge of slope 1.7e-4 ends in the contact plane), 2238 and 2692 (a contact changes faces on one side of a joint only), chamfers along a mitre (they do not run out:
OCCT itself fails three of four).

### Touches, ends inside older rounds, and results that could not be read back

- **Edges beside a surface.** A line along a cylinder with both ends clear of it misses it, one across
  it touches in single points; a corner a few hundredths beside a round but in the plane that goes over
  into the round is placed by a ray, not taken as lying on it (2934 boss and pocket, 5 to 8 ms, OCCT 58
  to 79). A spline edge now has the same narrow touch band as a line when its own tolerance is small:
  3226 cut, fuse and intersect, 0.8 s against 8 to 9.
- **Blends that end at a touch.** Where the end face goes on tangentially from the blend, the end line
  leaves along the direction in which the two surfaces' curvatures agree (2157), or runs through the
  narrow strip beside the wall (2753, 10 to 15 ms, OCCT 39 to 54). A contact line carries the measured
  distance from the blend surface as its tolerance (4324, which was invalid).
- **Every result written as STEP and read again** (`bench/src/reimport.ts`, all four sets, 6100
  results): 38 were refused by our own reader. Most because a part is smaller than the solid whose small
  gaps it shares: files of this kernel are not judged for that again. Real errors among them: after a
  bore was removed the hollow could come first in its solid and was written as the outer shell (3391);
  small voids got the wrong sign from a coarse mesh (4277); a healed corner was refused the second time
  because its rest was 1e-4 of itself above the first (4024). 13 are left, of six files: 3935, 2684 (a
  spherical face reaching round by more than a turn), 3304, 3299, 785 (a boundary crossing itself in
  parameter space after reading), 3955, 4211 (an edge through a pole).
- **Regression** (all cases whose output changed since the last full run, 1217 of 7293): 14 gained,
  none lost. 1190's fillet goes from refused to counted wrong; its file has no determinate volume.
- **dev4, complete OCCT baseline**: OCCT solves 1481 of 1740.
- Tried and left out: a larger allowance for a side edge that leans across the tangent line (88). The
  joint is accepted then, but the changed face's boundary crosses itself.

### Random modelling histories, and what they showed

`bench/tools/fuzz/history_fuzz.py <runner> <histories> <seed> [steps]` models like a person does: a sketch extruded or
revolved, then up to ten steps of bosses, pockets, holes, patterns, shells, blends, face moves and removals, each picked on the solid
as it is then. Every step runs in bzk and in OCCT; validity comes from BRepCheck, volumes are compared.
The corpus has one operation on somebody else's part. The histories have the tenth operation on our own.

- Seeds 23 and 24 (50 histories each, written after the fixes for the earlier ones): 34 steps refused that OCCT makes, no invalid
  result, 7 volumes that differ. Geometric mean of the time factor over native OCCT 11.8 and 10.6.
- **Blends that turn an edge round are refused.** A round wider than its face gave a side edge running backwards.
- **Runs of rounds go together** (`gedit::collapse`): each round becomes the edge of its two side faces, each corner ball one vertex. A block loses
  all twelve rounds and eight balls in one step.
- **A push that uses up rounds** (`without_rounds`): their radius is no larger than the way; they go first, the rest moves.
- **Edges in pieces** beside a gap are joined before a face is taken out.
- **Boundaries that touch in a corner**: the vertex gets the tolerance both need, except where the two edges never part.

**Blends as a body of their own** (`gfillet_cut`, off: BZK_NO_BLEND_CUT). Where the blend's strip meets a hole, a notch or an edge beyond its end, no local
rebuilding of faces knows what is left. What the blend takes away is a solid, though: the section between the edge and the two contacts, moved along
straight edges and turned along arcs. It is cut off (put on at a concave edge) with the ordinary boolean.

- Found on the way: the old version of this only ever worked for chamfers and full circles. The bar for a straight edge was made with the function for
  drafted walls, which refuses a section with a round side. No case showed it, each looked like one more refusal.
- Now for whole runs of lines and arcs, closed or open, for straight edges along cylinders, and with ends at walls (all behind the wall's surface is trimmed
  off). The pieces are glued at their common faces, not fused: fusing them failed at the tangent joints.
- Needed in the overlay: a plane through a torus' axis cuts it in two circles; a plane along the axis at R + r touches it in one point, at R - r in one
  point if the faces lie on different sides. A line turned about an axis that rises by less than 2e-8 gives a plane, not a cone of 89.99999997 degrees.
- 20 of 44 blends refused in the histories work now, in 3 to 200 ms. OCCT fails at five of them. At eleven the volumes agree to 1e-7 or better. Where they differ:
  13.7.8 rounds the rim of a thin shell through to the hollow. Round, then bore and intersect with the shell gives 829.1031 (OCCT itself), we 829.1031,
  OCCT in one step 826.198: its solid overlaps itself, which BRepCheck does not look for. In 2.36.4 and 22.38.8 OCCT rolls the ball over the edge
  where the face ends; we take the wedge off. Both are solids, ours is a little smaller (3.8 of 47810).
- All four sets: dev2 900 chamfer and dev4 869 fillet and chamfer go from refused to right, nothing lost.

### 2026-12-23: Every kept modelling history judged, not only solved

The history test (`bench/tools/fuzz/history_fuzz.py`) keeps the programs whose last step was refused or new. All
of them were run again and judged by OCCT's checker and by OCCT's own volume, which turned up three wrong results that had
passed as solved:

- 25.38.9 chamfer: a face of the result had a strip of no width, its boundary running along itself. Now refused by that
  way; the cutting way solves it.
- 22.13.4 shell: a circle that touches a straight edge of its face was taken as clear of it. Fixed.
- 2.37.7 shell: OCCT's checker crashed on the written file. The body itself was right. An offset had left a cone given
  from beyond its apex (negative radius), which neither the BREP nor the STEP format knows, so the reader dropped the
  surface and every later face got its neighbour's. Both writers now give such a cone from the side of its faces.
  Found with a new self-check, `gcheck::pcurves_off` (`BZK_CHECK_PCURVES=1` in the runner), and `bench/tools/facecrash`.

New in the kernel:

- **Blends that reach the axis** (the round bottom of a hole, the round end of a pin): a ring that shrinks to the axis is
  no single revolved body. All of it up to the axis is filled or cut, then what lies beyond the blend is put back.
  25.36.1, 24.13.3 and 11.14.5 agree with OCCT to 14 digits, 3 to 4 ms.
- A flat face between square walls is pushed by a slab, a whole cylinder's radius changed by a ring, both through the
  boolean, where moving the face's edges would fail.
- The allowance at corners counts how far apart the two curves start.
- Overlay booleans: spline patches that are tori or spheres are known as such, finite boxes for cones, quick
  rejection by speed bounds. 13.32.8 578 -> 77 ms, 23.40.8 342 -> 135 ms.

Regression over the four model sets for the state before the axis blends (build n21 against n20): 11 refusals solved, none lost, one
new wrong verdict where there was none before (dev2/3691 tessellate, volume off by 4.4e-7 of itself).

Two unit tests expected refusals that the cutting way now solves (`rim`, `blend_runs`). They now check the
volume against an integral instead.

The histories whose volume agrees with OCCT's are kept as a test, `kernel/tests/histories.rs`: 109 programs in about a
second, volume within 2e-6 and all parameter curves on their edges.

In several refused moves OCCT's own answer is no reference: 11.2.9 leaves 17.5 of 12409 mm3.

After that, from the same histories:

- Several picks on one edge count once (a circle picked three times was taken for a corner of three blends).
- Two parts of one flat wall at the end of a run are one wall. 26.20.5 agrees with OCCT to 6e-8. 26.20.2 is valid but
  differs by 6.6e-6 of the volume: its straight edge alone agrees to 6e-11, the arc of the rim alone differs by 1.1e-6, since we
  close the end of a run that stops on a smooth rim with a flat face and OCCT with a spline patch. It is not kept
  as an agreed history.
- Still the largest group of refused blends: a run through a piece whose section changes (14 of the 16 looked at).
  The direct way has no end or joint there, and the tool bodies know bars and turned pieces only. They need a third piece:
  the free blend's surface, the solid's own two faces and flat ends.

### 2026-12-24: An upright edge between rounds of the same radius

The commonest refused blend of the history test was no changing section after all: the rim of a face was rounded
first, then an upright edge with the same radius. The ball, as large as the rounds it runs into, stands still where their axes cross and
leaves a piece of a sphere (`gfillet_chain/still.rs`). With both sides of the corner round the blend runs out in a point on the flat
face; with only one it touches the other, flat side in a point and goes on along that side's edge.

Proof independent of OCCT: the same three edges of a prism (4, 6 and 8 sides, radius 2) rounded at once, both rim edges
first, or one rim edge first, give one volume to 1e-9 (`kernel/tests/blend_order.rs`). For 8 sides:

| order | bzk | OCCT 7.6 |
|---|---|---|
| at once | 5070.378561 | 5070.378490 |
| both rim edges, then the upright one | 5070.378561 | 5070.378096 |
| one rim edge, then the upright one | 5070.378561 | 5070.527648 |

OCCT puts two spline patches at such a corner. So 26.47.3 (3899.3166 against 3899.9122) and 26.14.9 (4078.8727 against
4078.8263) differ from it by more than the bench's tolerance and are not kept as agreed histories. 23.45.6 agrees to 5e-9. 0.5 to 6 ms, against 7 to 40 ms.

Still refused: a radius larger than that of the older rounds (23.45.7, 26.12.4, 26.12.8).

Regression of build n22 (blends that reach the axis, cones in files) against n21 over 7293 cases: three refusals solved, none lost. One mesh case without an
earlier verdict is wrong, dev2/3911; the reference file's volume there is 6786.99 or 6778.91 depending on how OCCT integrates it.

### 2026-12-24: Sizes that do not fit

Bezier's own suite with the current kernel first failed in 4 of 1912 tests, all from this week's fallbacks that go through the
boolean. The bench never asks for a size that cannot work, so it had not shown it.

- A fillet of 500 mm on a 15 mm box was answered: the blend's body cut away far more than the corner. A blend by way of a body must now
  leave an edge on each of its two faces where it touches them, or it is refused.
- A blind hole made wider than the block left the block's lower part. The resized wall must now still be there.

Both are tests now (`kernel/tests/too_far.rs`). Bezier's suite: 1912 of 1912, the adapter's own 123 of 123, 265 unit tests.
None of the 188 kept histories with a blend, a moved face, a hole, a boss or a pocket changed its result.

### 2026-12-24: 60 fresh modelling histories (seed 31), 600 steps

Counted with the kernel of commit 8ff3fb0 on histories it had not seen, from the test's own table:

| | steps |
|---|---|
| both make it, same volume | 430 |
| removing a face that both leave in place | 8 |
| both make it, volumes differ | 10 |
| only bzk | 45 |
| only OCCT 7.6 native | 8 |
| neither (mostly radii and walls that do not fit) | 99 |

So bzk makes 493 of 600 and OCCT 456. No result of bzk is invalid. Geometric mean of the factor in time 10.7 on steps of a few milliseconds.

The ten that differ, looked at one by one as far as said here: in 31.42.6, 31.57.4 and 31.44.7 OCCT drops holes, pockets or a whole boss that the moved
face has nothing to do with. In 31.48.2 OCCT's shell drops the inner round faces. 31.35.5, 31.35.6 and 31.40.7 are corners where a blend
meets rounds of another radius; the two kernels fill them differently and both are valid. In 31.27.6 the bore's wall is still in three
parts after the cut, and removing one of them changes nothing; Bezier's bridge joins such parts after a boolean, the runner does not.
31.8.9 and 31.34.7 are open: no independent proof of either side.

The refusals: 31.9.2, 31.10.9, 31.14.5, 31.42.4 (fillets), 31.39.2 (chamfer), 31.13.8, 31.14.8 (removals), 31.38.9 (a taper).

### 2026-12-24: A fillet at a foot over a hole beside it; regression n23

A hole near a boss, and the round at the boss's foot reaches over the hole's rim: refused so far, now the way that border rounds over
holes already go. The hole is filled, the round made, the hole cut again and carried on upwards through the round
(`gfillet_cut.rs::through`), if its walls are upright on the face and nothing else stands over it. Tested against a direct integral, through and
blind holes, fillet and chamfer, to 1e-7 (`kernel/tests/blend_over_hole.rs`). History case 31.42.4: 5853.0640780 by this kernel and by
integration (5853.0640780), OCCT 5851.9856. 23 ms.

Regression of n23 (commit 8ff3fb0) against n22 over 7293 cases: 543 changed in some digit and were judged again. None lost, four that were
wrong are right (dev4/2307 and dev4/2341, fillets and chamfers inside), nine wrong ones stay wrong. 266 unit tests.

### 2026-12-24: A larger round at the foot of a wall ends at a smaller one

First a round of radius 1 along one edge at a wall, then a larger one along the edge next to it: common in brackets and refused so far. The
end of the larger one goes over two faces (the flat top and the older round) and into the wall. Two parts were missing in
`gfillet_chain.rs`: the walk round an end may lengthen the edge between two end faces also when its far side runs into a wall, and an edge that
earlier rounds left in several pieces is joined before the blend is tried again (`gfillet.rs::blend`).

31.9.2: 127969.944942773 (OCCT 127969.944942292), 3.1.5: 21404.5355465 (21404.5355465). Radii 2, 3 and 4 against 1 agree with an integral to
1e-8 (`kernel/tests/blend_order.rs`). Joined edges also bring 12.14.5 from 24 to 1.2 ms and 21.44.4 from 10.5 to 0.5 ms, off the
slower way over a body. 24 of the kept blends are still refused where OCCT gives something. 267 unit tests.

### 2026-12-24: Catching up on the log of the last two days

Kept changes that had a commit but no entry here. Each went through the comparison over all sets; the case numbers are in the commits.

- Contact in booleans (4f1fd07, f580b5e, d87770d): faces of revolution that touch about one axis or along a ruling, bores that touch a face, branches that cross where two
  surfaces touch, tubes over their own axis known as tori. All of these were refusals of the exact way before.
- Contact planes that part two solids (b59c318): where a common plane has one solid on each side, only what lies in that plane is
  intersected.
- Faces that go over into each other move together (b59c318), and tilted walls take their round corners along (05f0a4f). OCCT does so too.
- Shell with two neighbouring faces opened (22e6f6f).
- Own files are judged by their own limit (22e6f6f): what we wrote with an accuracy we state is read back with that accuracy.
- Picks never hit a seam (b59c318): a seam is an edge of the data, not of the part.

### 2026-12-24: Removing faces whose gap ends on several others

Three patterns `gedit.rs` refused, each a normal request while modelling:

- **An end over several faces** (12.32.3): a rounded corner of a boss that stands half beside its base ends on the base's top and on the boss's
  own underside. `join_over` closes such a gap: the new corner is tried on each face of the end, the edges between them run on to the face they
  come to, and exactly one way may close.
- **A bevel round a rounded corner** (31.13.8): the bevel's cone touches the two walls only in points. The points stay, and the cone goes on
  to both walls in new edges.
- **A groove right through a flat face** (2.6.3): the two halves are one face again (`flat_over`).

All three equal OCCT's volumes (12.32.3 and 2.6.3 in every digit shown, 31.13.8 to 7e-12). Tests against known volumes and an integral: `kernel/tests/remove_over.rs`.
270 unit tests.

The refused moves were looked at too. OCCT returns something for them, but mostly not the asked part: 24.6.5 goes from 42793 to 1386 mm3 for a move of 2 mm,
26.26.5 from 3819 to 50, 11.2.9 from 12409 to 18. Those refusals stay. Four moves (11.38.8, 22.3.8, 23.29.7, 24.12.6) and six
removals (11.30.6, 12.3.7, 24.6.3, 24.24.7, 24.25.9, 25.6.5) look sound in OCCT and are open.

### 2026-12-24: blends on closed rims that are no circles

**Gap found by hand, missed by every corpus:** the rim of a cross hole through a round bar, of a stub on
one, of a hole in a slanted face. All were refused ("a closed edge in a run").

**Kept**
- `gfillet.rs::thirds`: when the direct way fails, a closed picked edge is taken in three pieces, a closed
  run whose joints are plain sections.
- `free.rs`: a contact line that goes over a face's seam does so on the seam itself (the section there is
  solved for it); beyond its end a closed edge goes round again instead of straight on (that was 3e-5 off).
- `gseam.rs::into_gaps`: a last try with the seams of round faces moved into the widest gap between the
  holes and bosses on them. A seam is bookkeeping, yet a contact line that ran over one was refused.
- `free.rs`: the end of a changing blend on a wall is bracketed when Newton leaves (history 13.27.1).

**Checked apart from the kernel.** Volume removed or added, by integrals over the ball's sections and over
columns along the hole:

| case | integral | bzk | OCCT 7.6 |
|---|---|---|---|
| bar 10, hole 3, fillet 0.5 | 1.6359783 | 1.6359792 | 1.63718 |
| bar 10, hole 6, fillet 1 | 24.8276926 | 24.8276933 | 25.02714 |
| bar 10, stub 3, fillet 0.5 | 0.7310786 | 0.7310775 | 0.73129 |
| bar 10, stub 6, fillet 1 | 4.3260428 | 4.3260420 | 4.32984 |
| bar 10, stub 9, fillet 0.5 | 1.2871084 | 1.2871082 | 1.28733 |
| slanted hole 4, fillet 1 | 20.9987896 | 20.9987896 | 21.12903 |
| slanted hole 1.5, fillet 0.5 | 1.9929329 | 1.9929329 | 2.00956 |
| slanted hole 1.5, fillet 1 | 8.360481 | 8.360474 | 8.43779 |

Chamfers agree with OCCT to 2e-8 of the volume. 13.27.1: the same rim on a thicker prism, then cut to its
thickness, removes 2.0512; bzk 2.0512, OCCT 1.78. Still refused: a chamfer of 1 on a slanted hole of 1.5,
whose contact line crosses itself (OCCT's result there is invalid), and bar 10 with hole 9 (both fail).
OCCT's tight integration (relative 1e-12) is off by 2.7 on bzk's body for stub 9 while its default one and
the integral agree with bzk: the checker's second measure along the edges covers that.

**The history test gets such shapes:** `FUZZ_ROUND=1` starts mostly from bars, drills and stubs their round
faces and blends curved rims.

**Kernel a4179cc over everything:** 7293 development cases, none lost, two more solved. Models never seen:
1401 of the 1457 cases OCCT solves (96.2 %, was 95.3 %), 172 of its 243 failures, 37 of 1700 counted wrong,
90 refused, 21.1x by geometric mean. Bezier's own suite 1912 of 1912; in the browser 541 passed, 11 failed
under load (each to be run again alone).

### 2026-12-24: seams that go out of the way, lighter blends, shells with a wall thicker than the round at the opening

- **Lighter surfaces, kept.** A blend with a changing section followed the section curve of its edge, knots and
  rounding included: 1077 spans for the rim of a stub of radius 9, 28 to 240 ms. Quintics instead of cubics alone did
  nothing (881 spans): the guide's own knots were the limit. Now the guide is a smoother curve with few knots
  within 1e-4 of the radius, the points themselves still come from the two surfaces: 205 spans, 12 ms, the volumes
  as before (off: BZK_NO_BLEND_SMOOTH).
- **Chamfers over a smooth border that stands slanted to the edge, kept:** an extra piece between the two (off:
  BZK_NO_CHAMFER_BETWEEN). Two histories, 1e-7 of OCCT's volume.
- **The seam of any cylinder or cone moves, kept** (`gseam::reseated`), also where the rim is no circle and where
  the seam lies in pieces between holes. Two histories more. Whether the new place helps still depends on where it
  is: 41.18.2 went through with one rule and not with the other (a cut through a blend beside its end misses a
  vertex by 3.3; open).
- **A wrong result found and stopped:** with a convex and a concave edge picked at one corner, the second blend ran
  on over edges that only the first had joined smoothly to it, and rounded two edges nobody picked (24.48.2: 0.4
  too much removed). Refused now (off: BZK_NO_BLEND_ONWARD).
- **Who is right:** the fillet on a slanted hole through a bar (41.18.5, 41.18.2) removes 78.43524 by an integral
  over columns; we 78.43517, OCCT 80.27. In 41.13.5 OCCT loses a pocket of 3 x 1 x 5 when its wall is moved.
- **Shells where the wall is thicker than the round at the opened face, kept** (off: BZK_NO_SHELL_ROUNDS): refused
  before; OCCT fails on the box and gives nonsense on the bar. The shell is built without the rounds, the hollow goes
  on straight, and the result is cut back to the solid. Against closed volumes: bar, box with a round rim, box
  round all over, with holes. Open: a round of half the radius of the corner beside it.
- **Projection on splines, kept:** the points a projection starts from are kept with the curve, in blocks with
  a ball round each. Same results; a boolean with coinciding faces and long section curves 929 -> 80 ms.
- Regression of the blend changes: 7293 cases, 15 changed by a little, none lost. 40 more round histories
  (seed 42): 21 refusals where OCCT gives something, 14 of them fillets on rims.

### 2026-12-24: cutting with a blend's own body where its section changes

- **Idea, kept:** a blend that the direct way refuses (something stands beside the edge, a hole crosses the rim) was
  cut with a body of the blend only where that body has one section all along: bars and turned rings. Now also where
  the section changes along the edge (`gfillet_chain/tool.rs`): the blend surface, the two faces from the contacts to
  the edge, the ball's circle at both ends as caps. The body goes on beyond its open ends, as the faces' surfaces do.
  Off: BZK_NO_CHANGING_BODY.
- **Whole runs as one body:** where a side face goes over smoothly into the next one, the ball hands over at that
  smooth edge, not at the vertex. The pieces are joined there without a cap between them.
- **Joints of edges short against the ball** were looked for within 0.9 of the edge's length; now within three balls
  (off: BZK_NO_FAR_JOINT).
- **Overlay:** a blend's surface touches the faces beside it along its own border; that is recognised (off:
  BZK_NO_TOUCH_ALONG) instead of being refused as a touch without a curve.
- **Result:** 11 of the kept problem histories go through and are valid. Eight agree with OCCT within 1e-6 (42.15.4,
  42.20.3, 42.27.5, 42.27.6, 42.27.7, 2.41.5, 13.9.6) or 4e-6 (42.14.6, not checked by a third way). In 42.36.5 an
  independent count (opening with the ball on a grid) gives 2.3446 removed: ours 2.3431, OCCT 2.3695. In 42.18.7
  17.53: ours 17.56, OCCT 13.88. 42.36.7 differs from OCCT by 0.05, not checked by a third way.
- **What did not work:** a first integral over columns for these volumes is wrong where the sections fold beyond the
  centre curve; hence the opening.
- **Speed:** a cut with such a body took 0.2 to 1.3 s. Going straight to the way made for contact instead of trying
  the others first, and keeping the grid a projection onto a freeform surface starts from with the surface (same
  points, blocks with a ball round each, same results): 42.27.6 4418 -> 211 ms, 42.18.7 934 -> 223 ms,
  13.9.6 1400 -> 857 ms.
- **Still refused:** sections that truly jump at a corner (42.33.4, 13.9.7), corners nearly on an edge (41.9.7), near
  misses of 5e-6 (11.30.3), something standing beside the edge (42.1.7).

#### Fresh histories, openings side by side, a collar

- **Regression** of the above (build n27, 7293 cases): 4 changed, none lost; dev3 1244 fuse, cut and intersect go through now.
- **200 fresh random histories** (seeds 50, 52 to 54 plain, 51 with more round bars and rims; about 1900 steps): no
  invalid solid, 55 steps refused where OCCT gives something. In several of these OCCT's own result is wrong (54.6.3: a shell with more volume than
  the solid). Of the steps that differ, looked at so far: 53.20.3 and 54.5.8, a face moved on a solid with a pocket or bosses, where
  OCCT loses the pocket and the bosses; fillets larger than the round of a corner, where no form is the right one (see "as large as the rounded corner").
- **A wrong result found and stopped:** the fillet at the foot of a step wider than the step's floor (52.14.9, 53.15.4, 31.34.7): the body put on
  went past the rim and stood out as a collar. Refused now: no face of the body that lies on the solid's own may be left
  (off: BZK_NO_COLLAR_CHECK). A first form of the check, for cuts too and before a tip was complete, refused
  seven right ones; hence only for what is put on.
- **Shells with openings side by side, kept** (off: BZK_NO_SHELL_ONE): where an opening meets another one beside a concave
  corner of the walls (an L-shaped tray open at the bottom and in front) the shell was refused. Now all openings but one are pushed out by twice the wall, the solid is
  opened at the remaining one, and the result cut back to the solid. Five such shells: 2.5 to 7 ms, the three that OCCT makes agree
  to 1e-15 (OCCT 18 to 25 ms), two OCCT does not make.

#### One piece of a round taken away, 2026-12-24

- **Kept: `gunround.rs`** (off: BZK_NO_UNROUND). A user picks one face of a fillet that goes round several edges and deletes it. The faces beside
  the gap do not close it, for the round's next pieces have to go on until they run out at the edge that comes back. So the whole round is taken away,
  and the pieces that stay are cut anew, going on beyond their ends. 50.0.2, 52.1.5, 52.38.1, 22.14.2 and 31.14.8 go through, 40 to 80 ms.
  50.0.2 agrees with OCCT (40234.865776 against .865772). For 52.38.1 a formula gives 11655.52889686714, bzk 11655.528896867141; OCCT gives
  11663.29, more than the block has without that round at all. 52.4.2 (a round of a leaning wall, a B-spline) is still refused.
- **Kept: a blend's body with other ends when a boolean fails** (off: BZK_NO_NEXT_END). An end that comes to lie close to an edge made the boolean refuse; the
  next length is tried. Solves 50.22.1 too (the round of a concave edge and the rims beside it at once; bzk and OCCT close the end of the rim differently).
- **Kept: flat ends of a blend's body joined with the face they lie in** (off: BZK_NO_JOIN_ENDS): no needless line on a flat face.
- All 400 kept histories against the build before: 7 more go through; the four now refused are collars (see above).
- Bezier's own suite with this kernel: all 1912 tests (one timed out under load and passes alone), the adapter's own 123.

#### Shells whose walls touch, 2026-12-24

- **Regression** of "one piece of a round" (build n28 against n27, 7293 cases): 2 changed, none lost; dev4 869 chamfer goes through now.
- **80 fresh random histories** (seeds 60 and 61, about 740 steps): geometric mean 11.3 and 13.6 times native OCCT; 14 steps refused where OCCT
  gives something, and **two invalid shells of ours** (61.22.4, 61.12.4), with an older one (50.12.3) that had been counted as solved.
- **Cause:** where two walls stand exactly twice the wall thickness apart, the hollow's faces lie on each other or touch along a line. Every edge
  and every volume is right, but a face's boundary runs into itself.
- **Kept:** no new edge of a shell's face may touch another edge of that face but in a common corner, nor may a boundary cross itself
  (off: BZK_NO_SHELL_TOUCH). The three are refused; no other of the 475 kept histories and none of the shells with rounds changes. OCCT's
  own results for 61.22.4 and 50.12.3 are invalid too (its checker), for 61.12.4 it gives none.
- Looked at and left: 60.4.3 (a ledge exactly as wide as fillet and wall together: the offset face has no width; OCCT's result lacks the hollow's floor),
  60.33.2 (a bore that touches the outer wall, no thickness), 60.35.2 (OCCT halves the volume for one face moved by 2).
- Pushing a face with tangent rounds beside it moves the rounds along, as OCCT does (8022.654825 both). By as much as the round's radius inwards
  bzk gives the sharp block (4160), OCCT no solid.

#### Faces of cavities taken away, a wrong collar, grooves in two halves, 2026-12-24

- **Regression** of "shells whose walls touch" (build n29 against n28, 7293 cases): 0 changed.
- **80 fresh random histories** (seeds 70 and 71): geometric mean 12.9 and 12.3 times native OCCT, no invalid solid, **one valid but wrong one** (70.7.2,
  a fillet with a collar). The check against collars looked up edges by the numbers of the solid before the first of several bodies had been cut or put on.
  It has the right solid now: 70.7.2 is refused, and 22.12.8, refused by mistake before, goes through (+34.336, which is 4 (1 - pi/4) 4 10).
- **Removals that did nothing.** A groove cut by a round tool whose seam lies in the groove's bottom came out as two faces. Taking one of them away gave back
  the same solid, and OCCT does the same, so the volumes agreed and 2.11.5, 11.16.8 and 22.47.8 were counted as right (they were in the unit tests too).
  A matching volume says nothing when both kernels do nothing. **Kept: `gunify.rs::over_seams`** (off: BZK_NO_OVER_SEAMS): after a boolean the two halves
  are one face, on cylinders and cones. Not on free-form faces (dev4 1190 and 1850 became invalid) and not on tori (dev3 3807: OCCT's mesher makes flaps).
  Checked without OCCT's removal: 22.47.8 has the volume of the history built without that bore (1296.63457, both kernels), 12.4.8 that of a formula (168981.9971315).
  2.11.5 and 11.16.8 are refused now; the unit tests keep them up to the step before.
- **Kept: `gcavity.rs`** (off: BZK_NO_CAVITY) and a gap between two flat faces that meet between its two corners (`gedit.rs::corner_to_corner`, off: BZK_NO_BETWEEN).
  One face of a pocket, a slot, a groove or a blind hole was refused; now the floor or the closed end goes on through the solid, and a wall takes the
  whole cavity with it. Of 27 removals on simple solids OCCT really makes 13; bzk makes all of these but one (the floor of a slot open at both ends, which
  would leave two solids), and two that OCCT gets wrong (the end of a groove, the wall of a blind hole: by hand 7846.4538 and 8000).
  For a boss, a rib, a bracket or a stepped pocket OCCT returns the solid unchanged and calls it done; bzk refuses.
  In the histories 24.25.9, 26.16.1, 51.14.7, 54.8.6 and 53.21.3 go through and agree with OCCT.
- **A first form was wrong** and is a test now: it took a step (25.46.3) and a block's whole smooth outside (60.6.5) for a cavity. Every face of a cavity must
  look at another one across it or have such faces on two sides.
- **Tried and dropped:** taking the whole round away when one piece of it is picked. It broke five histories of the unit tests, where only that piece was meant.

#### Blends that use up a face, a corner that must be gone round, 2026-12-24

- **80 fresh random histories** (seeds 80 and 81): geometric mean 11.3 and 14.9 times native OCCT. **One invalid solid** (80.21.2) and **one valid but
  wrong one** (80.3.8), both below. In 11 steps bzk refuses and OCCT gives something.
- **Invalid: blends exactly as large as a face has room for.** The rounds of a square end meet in a point, those of a longer one in a line, and the face between them
  stayed as a face without width. **Kept: `gnarrow.rs`** (off: BZK_NO_NARROW): after a blend, corners in one place become one, edges on each other too, and the
  face goes. By formula: cloister vault 1833.3333, with a half cylinder between 2968.9528, pyramid 1666.6667 (tests/blend_narrow.rs).
  OCCT gives nothing for the rounds and an invalid solid for the pyramid.
- **Wrong: a chamfer round an outer corner that ended bluntly.** Two foot edges along the same wall, chamfer as wide as the slot beside it: the direct way refuses, and the
  separate bodies for the two edges left out the piece between them (+1.0; right is +1.3333). **Kept:** such a pair is refused (off: BZK_NO_ROUND_CORNER).
  A first form without "along the same face" also refused 12.4.8, 23.10.9 and 26.20.2, whose edges only meet in a point; narrowed.
- **Kept: a wider second step when deciding on which side of a face a piece lies** (`overlay.rs::side_of`, off: BZK_NO_WIDER_STEP). If the short step is undecidable, one four times as long
  has to agree with the normal one. 71.32.5 goes through: 9.5375 taken away, 9.5372 by an independent integral, OCCT 7.98.
- All kept histories against the build before: only these change.
- Looked at and left: 80.4.8, 80.29.7, 81.28.5 (other forms of a corner or an end, both solids valid), 80.32.7 (2e-5 apart).
- **Regression n30** (00128df against n29, 7293 cases): 959 changed, because grooves have fewer faces now. One wrong one is right (dev3 2543 fuse), **one right one
  became invalid** (abc 2920 cut-turned-copy: two parts of a bore that touch the seam in several places were joined). **Narrowed:** `over_seams` joins only two halves with
  one edge between them, neither of which has a seam of its own or a third part beside it. 2920 is valid again, no kept history loses anything.
- Bezier's suite with ef0e0b1: 1912 of 1912, the adapter's tests 123 of 123.
- **Another removal that did nothing** (71.25.3): a piece of a bore whose other piece covered the gap again. **Kept** (`gedit.rs::remove_plain`, off: BZK_NO_WHOLE_BORE):
  then the whole bore is to go, and where that cannot be closed, as here, the step is refused. A search over all kept removals finds two more without a change
  of volume, both outer faces parted by a mirror plane, for which that is right (OCCT the same).
- **Regression n31** (029176c against n30, 7293 cases): 104 changed; 2920 right again, one refused before goes through, one refused before is **counted as wrong** (dev4 1269 pocket-in-face,
  by the wider step): the pocket touches another edge of the solid from inside, so four faces meet there. Native OCCT returns the same solid (volumes equal to 2e-12, both valid)
  and is counted as wrong for the same reason.
- **Speed:** joining over a seam cost up to 16 % of a boolean (instructions, 3047 cut-12-holes). Without copies of the solid and a second round of tolerances 4 %.
- **Bezier in the browser** (Chromium, bridge from 1eea076): of the 11 tests that failed under load in the last full run (541 of 554 passed), 8 pass one at a time. The other three
  (backup-all:39, items-tree:83, workspace-corrections:11) fail with OCCT in the same place too: a button that is replaced while it is clicked, a file dialog that does not
  come, a layout 17 pixels off. No browser test is left that passes with OCCT and fails with bzk.

### 2026-12-24: 1eea076 against 029176c, and the runner's time-only mode

- Regression over the four development sets (7293 cases): 27 results differ at all, 26 of them right before and after, one
  wrong before and right now (dev3 2543 fuse-turned-copy). Nothing got worse.
- dev4 2341 (8 cases counted wrong in older rows) is right with the current build and check: 16 pass, 1 refused, of 17.
- `run.ts --judged` measures times only and takes over a verdict that was already reached for the same results: passes and
  refusals only, whatever failed is judged again. The timings run one process at a time, so checking everything again would
  take hours without telling anything new.
- Still really different at import: dev2 3911. bzk keeps 19 cylinder pieces with 249.3 area where OCCT has one of 195.7
  at the same place; volume 6770.94 against 6786.99. Not settled which reading of the file is right.
- Looked at the 158 kept modelling histories that bzk refuses and OCCT turns into a valid solid. Largest groups: a blend
  that reaches another edge of a face (14), gaps whose faces do not meet or close (16), a moved face tangent to one that
  stays (8).

### 2026-12-24: STEP files of other systems

- **Measure:** all 8383 STEP files of the first ABC chunk that are in none of the sets, imported once and checked with BRepCheck. Before (1eea076): 597 refused or
  invalid, 92.9 % sound. Now 189 left, 97.7 % sound; 29 of the 189 are open surface models, which hold no solid. All of 410 files sampled from
  those that were sound before still are.
- **Kept**, each with its switch-off where it could matter (BZK_NO_GAPS, BZK_NO_NEAR_POLE, BZK_NO_APART, BZK_NO_SECTION_START, BZK_NO_TOUCHING_VOIDS):
  - Closed surface models (`SHELL_BASED_SURFACE_MODEL` whose shells close) are solids.
  - Voids whose shell is flagged `.T.` although it faces into the solid; which side a shell faces is decided by its volume, not by the flag.
  - Knot vectors with repeated values given as separate knots, or with spans of no length; edges whose spline has no length at all are left out.
  - Edges past the end of a closed spline that the file calls non-periodic: the curve is taken round once more.
  - Slits (an edge there and back) bound nothing and are dropped; holes that run the wrong way are turned; faces whose wires bound separate regions become several faces.
  - Offsets of splines with creases are built between the creases.
  - Inversion on extrusions and revolutions of splines starts on the section's own samples.
  - **Last resort `gaps`:** where nothing else reads the file and the faces miss each other by at most 2e-3 of the diagonal, the edges keep that gap as their tolerance, as OCCT does. Before, such
    files were refused. Three unit tests asked for that and were changed with it: a cylinder wall 0.001 off its rims is read now and says so in its tolerances (0.1 off
    is refused), a `.T.` void is hollow. The tilted lid (0.1 open on 10) stays refused.
- **Tests:** `step_foreign.rs`.
- **The check, not changed:** for a while a result passed if the file's own volume depends on the point of integration by more than the tolerance and the result lies within that range. That would be a
  looser check, so it is only noted (`openReference` in the results); such cases count as failed as before.
- **Regression** over the 7293 cases of the four development sets against 1eea076: 477 results changed, no case went from a result to a refusal. Judged, 22 went from wrong to
  right, 4 from refused to right, 19 stayed wrong, none got worse (dev2 3299 and dev3 3276 tessellate were wrong before, with the same volumes).

### 2026-12-24: blends larger than the face beside them

- Radius 4 on a plate 3 thick, on a ledge 2 wide, on a step of 2 by 3, on a ledge that ends in a round: all refused before. **Kept: `gfillet_cut/narrow.rs`** (off:
  BZK_NO_NARROW_FACE), for blends with one section all along: what comes behind the narrow face's far edge decides. A smooth face goes on (the ball touches that); an edge that turns the same way leaves
  the blend tangent to the face as if it went on; an edge that turns the other way stays, the ball rolls on it.
- By formula to 1e-8 (tests/blend_wide.rs). OCCT 7.6 fails on the plate, the ledge and the step; where it has a result (52.14.9, 53.15.4, 70.7.2) ours is the same
  to 2e-9 of the volume.
- The body goes to the contact path of the boolean directly: 5 ms instead of 230 for the ring.
- Lofts through sections with holes: each hole goes to the one that lies as it does in the next section. Volumes by formula (tests/create_loft.rs).

### 2026-12-24: booleans and splits on random public models

- **Measure:** 350 files of the first ABC chunk, in none of the sets: two splits, and fuse, intersect and cut with a turned copy, checked with BRepCheck and by the balance of
  the volumes (a + b = fuse + intersect, a = cut + intersect), with the file's own openness as the tolerance. About 30 of 1700 operations fail, on a dozen models.
- **Kept:** a curve on a spline patch too slow for a width of its own (a narrow blend) was traced without end beyond the patch, where a rational patch goes on towards a point. The box ends a
  quarter beyond the domain now (off: BZK_NO_TRACE_END). On 00000309 nine tracings that stalled are done; one near-miss of 1e-5 still refuses it.
- **Kept:** Newton for a common point of two surfaces stops at the rounding of its parameters, where these are large (2e5) and 1e-13 of the size is out of reach.

### 2026-12-24: gaps closed by the faces around them, shells opened at round walls, bosses beside a blend

- **Measure:** on about 200 random public models in none of the sets, two fillets, a chamfer, a shell, two offsets and a removal each, against OCCT 7.6 (build before this entry).
  Solved by ours / by OCCT / by both: fillets 331 / 312 / 294 of 405, chamfers 161 / 152 / 139 of 203, shells 78 / 56 / 41 of 203, offsets 305 / 218 / 210 of 406, removals
  57 / 86 / 49 of 203. Three of our results were invalid.
- **Kept: `gfill.rs`**, for removals no other way closes: a cell around the gap, cut by the planes and rounds around it, is put on or taken off the solid. Closes it both ways, one is as good as
  the other: refused. 14 of the 79 refused removals are solved, 11 of 25 from the histories (seven the same as OCCT's; the others differ where OCCT carries a cone past its tip).
  Taking the smaller change when both ways close was tried first and dropped: on 3118 it took the wrong one. Off: BZK_NO_CELL.
- **Kept: refusals** for results that were wrong: a solid turned inside out by a removal (3888), an edge that ends beside its corner with the corner's tolerance hiding it (5682).
  Offsets take an edge's tolerance from the fit of its curve (1289 was 1.23e-7 off at 1e-7 stated).
- **Kept: shells opened at a wall that goes all the way round** (a bore): the rim is a band at each end. All eight tried agree with OCCT, 7 to 28 times as fast. Off: BZK_NO_SHELL_BANDS.
- **Kept: a boss beside a blended edge** keeps its shape: it is taken off, the edge blended, and it is put back reaching down to the blend. OCCT agrees on the round boss; it
  fails with a square one and with chamfers. Off: BZK_NO_BOSS_IN_WAY.
- **Changed: a chamfer beside a boss** used to pass under it and lay a flat piece of its underside bare. A fillet kept the boss whole, as OCCT does;
  now chamfers do too, and the old way is only the last resort. The unit test that asked for the old volume was changed with it: 30 a minus the piece under the boss, by formula.
- None of the refused blends of the foreign models is solved by the boss: there the obstacle reaches the face's border. Next: cut the blend's body behind such a wall.
- **Tests:** `remove_cell.rs`, `blend_wide.rs`, `blend_ends.rs`.
- **Tests that asked for a refusal and are changed with it**, each to an exact volume: blends of 16 and 25 on a block of 20 by 20 by 15 (by formula to 1e-6; 500 stays refused), the fillet
  at a step's foot that reaches the rim's round (65.53833 by formula), and three histories: 25.46.3 and 70.7.2 (OCCT's volume to 1e-9), 60.6.5 (17780.93549 by formula; OCCT has
  17809.23, its cones run past each other).
- **Regression i1** (7293 cases) against a7cce5c: 50 changed, 49 right before and after. `fillet/too-big` said "not supported" instead of "too big"; fixed.

### 2026-12-25: walls beside a blend, wavy sections, blends beyond a freeform edge

- **Walls beside the edge.** A rib that stands across the strip a blend takes off stopped the blend ("reaches another edge of a face").
  The body that is taken off is now divided by the walls' surfaces and the pieces under a wall stay (`gfillet_cut/walls.rs`). Checked
  against volumes worked out by hand (`tests/blend_walls.rs`: a rib up to the far side, a step over a part of the edge, walls on both
  sides, a rib that overhangs the edge). For ribs that stand askew OCCT returns a valid solid without the rib; ours keeps it.
- **Sections that waver** (noisy host faces): the fit falls back to 10 and 100 times the tolerance, below 1e-5 of the size, and its error
  goes into the tolerances of the edges it makes. Without that one result was invalid.
- **Chamfers beside a neighbour:** the sections start from the neighbour's points carried along with the edge.
- **Freeform edges:** a blend may go on beyond the end of such an edge as far as the faces do.
- **Turned solids:** a removal that turned a freeform solid inside out was returned; now refused.
- **Comparison, 7293 cases (sets 1 to 4):** 6 blends more, none lost, no other verdict changed. Of 470 programs on files of no set that
  failed or differed, 10 blends more are solved.
- **Unseen models** (build before this work): 1421 of 1457 cases OCCT solves (1401 before), 174 of 243 it does not, 39 wrong of 1700
  (37 before), 66 refused (90), 17.3 times as fast as native OCCT in the geometric mean (measured under load). The two more wrong ones are meshes
  of files that were not read before.
- **Shells on foreign files that are still refused** (4336, 4470, 4968, 6270, 5781, 8307): OCCT's results there have a negative volume, more
  material than before or next to nothing hollowed. Only 6942 is a real gap.

### 2026-12-25: rounds about an axis are one exact face; removals of grooves and rounds with turned seams

- **Blend round a common axis** (`gfillet_chain/about.rs`, off: `BZK_NO_BLEND_ABOUT`). Where both faces go round the
  axis of the edge circle (a neck on a ball, a step of a shaft, a cone on a cylinder), the ball rolls round that axis:
  its surface is a torus, the chamfer's a cone, a cylinder or a plane. Before, the general ball gave spline faces there.
- **One face for the whole ring** (`round.rs`: `whole_circle`, `whole_ring`; off: `BZK_NO_BLEND_RING`), also where the
  edge circle was in several arcs because the seams of its two faces end at different places.
- **Removing such a round** (`gedit.rs`: `join_twice`, off: `BZK_NO_JOIN_TWICE`): the two faces' seams reach the new
  circle at two places; one corner was used for both ("a face would turn"). The circle now gets a corner on each seam.
  File 3005: 16258.574507886, OCCT 16258.574507945.
- **Removing a groove that met others in mitres** (`one_stays`, off: `BZK_NO_ONE_STAYS`): the corner where the other
  groove's edge ends stays, and that groove goes on through the wall. File 1289: 553182.0200384, OCCT 553182.0197792,
  1.8 ms against 58 ms.
- **Tried and not kept:** letting a split pass whose parts differ from the whole by as much as the file's own gaps (up
  to four times that, and 1e-5). It solved 4211 and dev2/543, but two tests exist because a gap that is harmless in the
  whole body is not in a thin slice of it. The splits stay refused.
- **Unseen models** (aggregates only, build e0f699d with walls, under load): 1421 of OCCT's 1457 cases (97.5 %, was
  1401), 174 of its 243 failures, 39 of 1700 counted wrong, 66 refused, 17.3 times as fast (geometric mean).
- **A refusal says what fits** (`kernel/src/gfits.rs`, bridge operation 64): for a round, a bevel or a wall that was
  refused, sizes below are tried (halving, then bisection, at most 0.4 s) and the largest that worked is shown with two
  digits: "A 3 mm round does not fit on this edge. Up to 2 mm does." Nothing is shown that was not made.
- **Bezier's suite with this kernel:** 1912 of 1912; the adapter's own tests 124 of 124. One of them wanted a cavity
  whose STEP file marks it the wrong way round refused; such files are read by the cavity's volume now, and the test
  wants that volume (26.25), and a file with the cavity's shell missing refused.

### 2026-12-25: what a user does to an imported model

A test that edits public ABC models as a user would: holes and blind holes in flat faces, bosses, pads and pockets flush with a
face's corner and walls, the mirror image fused. Judged by the balance of volumes (fuse + common = a + b, cut + common = a), a
validity check, and OCCT's answer where bzk refuses. Flush edits are the point: they put corners on faces, edges on edges and
tangent places on corners, which the corpus cases mostly avoid. At first about 6 % of the steps were refused. Kept, each with a
switch to turn it off:

| What | Where |
|---|---|
| Edges written more coarsely than contact can be told from crossing are recomputed from their two faces, corners settled first; seams of round faces as well | `gtrue.rs`, BZK_NO_TRUE |
| Parallel cylinders that cross at a shallow angle, coplanar circles and lines that do: in closed form | BZK_NO_SHALLOW_CYL, BZK_NO_FLAT_CROSS |
| Planes along the rulings of an extruded face, and across an extruded circle or ellipse (lines and conics, not traced) | BZK_NO_RULINGS, BZK_NO_ACROSS |
| Planes nearly along a cylinder: ellipses up to 3e7 times as long as wide | BZK_NO_LONG_ELLIPSE |
| A pole on both boundaries (balls, caps, three-sided patches): parted where cuts end in it, else it goes with its neighbours | BZK_NO_POLE_KEPT |
| Sphere patches with a pole in a corner turned to another axis, where that is not enough | `gpole.rs`, BZK_NO_POLE_TURN |
| Freeform faces that reach a plane only at their end, or along several of their sides | BZK_NO_END_TOUCH, BZK_NO_TOUCH_SIDES |
| Whether a piece is inside, told from its surroundings where rays graze | BZK_NO_INSIDE_NEAR |
| Vertices where boundaries touch at next to no angle cover the place where they part | BZK_NO_PINCH_GROW |
| Closed circles counted from their vertex: OCCT's check calls a face "IntersectingWires" where the ring touches the outer boundary at a parameter past the first turn | `rings_from_zero` |

Full comparison before the pole work (7293 cases, k36 against k22): 19 refused cases solved, none lost, no new wrong result.
On the first 544 steps of the user-like test 4 are refused now. Learned: a contact is rarely exotic. It is the ordinary case of
edits that snap to what is there, and it has to be exact, not tolerated.

## 2026-12-25: blends with options (sizes along a run, G2 and conic sections, between two faces, seams of lofts)

What came of it, signatures and step syntax: docs/blends.md. All numbers by bzk-run, bench/tools/brepcheck
(OCCT's check) and the tests named; volumes are the kernel's own exact quadrature.

### 1. Sizes that change along a run

- **Idea.** The rolling ball that follows any edge (gfillet_chain/free.rs) with a radius taken from a law over the
  run's length: linear, or a monotone cubic after Fritsch and Butland. The run is divided at the places given, so each
  piece has one cubic; pieces where the size stays go the way of `blend` and remain cylinders and tori.
- **Which section.** The true envelope of a ball that grows (as `blend_linear`) tilts its contacts by r'. Where the
  law's slope or the edge's curvature jumps, two envelopes do not meet. So each section across the edge is the arc of
  the ball of just that size: exact radius at each place, no gap. `blend_linear` stays the envelope.
- **Result.** Lines, arcs, ellipses, splines, open and closed, convex and concave, chamfers too. Against integrals made
  apart from it: 1e-5 of what is taken off or better. OCCT's BRepFilletAPI on a box edge, radius 1 to 4 over 40: with a
  table of 41 radii 23939.91108, here 23939.91149, closed form 23939.91149. (OCCT's own two-radius call gives
  23938.32: its law between the two is not linear.)
- **Found by random runs, fixed.** (a) Pieces of one edge were smoothed each to its own tolerance, by their own size:
  the joint gaped by 6e-5. Now all by the least size of the run. (b) A chamfer's first guess took the piece's largest
  size and gave up where the first section is less than half of it. (c) Two joints in 1040 runs lay 1.01 times their
  tolerance off the surface: the pcurve is fitted closer now.

### 2. Curvature-continuous and conic sections

- **What the size means.** Tried on paper: contacts at a distance, or the ball's. The ball's: neighbours do not change
  with the section, a size fits for all or for none, and on faces that turn the distance would give another
  round at every place.
- **Curvature.** Degree 5 over the ball's contacts: the curvature poles come from the faces' normal curvature across the
  edge. Curvature on both sides of the contact lines differs by less than 4e-8 (times the radius; a ball's by 1 or more)
  on a pin at a slant, two pipes, a drilled pipe and a barrel's rim, with constant and changing size.
- **Conic.** One span with a weight above 1.5 rushes through its ends: fits did not converge and quadrature was off
  by 1e-3. It is divided in halves until the weight lies in 0.3 to 1.5. What is left: OCCT's own volume integration
  over an extrusion or revolution of a sharp conic (rho above 0.6) is off by up to 6 % of what is taken off, as it does
  not divide at the section's inner knot. The kernel's own agrees with the closed integrals to 1e-5; the surface is exact.

### 3. Between two faces that share no edge

- **Idea.** Take away what lies between and within the ball's reach (`gedit::remove`), let the faces meet, blend that edge,
  and accept only if both contact lines lie on the two faces as they were. Then it is the ball's own result, and any
  section works.
- **Result.** Steps, chamfers, lips, grooves, notches in an edge, collars and undercuts round a boss: equal to the
  plain part's blend. 350 random corners (interior angle 50 to 140 degrees, convex and concave): all equal to the plain
  part's blend to 1e-6 of its volume. (At first 12 chamfers on obtuse corners were refused: their reach had been taken for a
  ball's.)
- **Left.** `gedit::remove` refuses the chamfer or round at the foot of a pin at a slant and between two pipes ("a face
  would turn", "an edge turns"): the closing ellipse comes back the wrong way round, a defect in choosing its direction from the
  old closed edge (gedit.rs `section`, `heading` at the edge's start, which is not where the new edge starts). Not my file. Faces
  whose surfaces never meet (a ball in a slot between a boss and a wall) are refused.

### 4. Seam edges of lofts

- **Why refused.** At the corner four faces meet (box wall, box wall, loft wall, loft wall): the blend ends in two walls,
  not in one. Now the end is cut piece by piece, one for each wall the section crosses, also where it covers the end of a
  side edge (all four seam edges, where the second blend runs over the first one's end).
- The walls may be tangent to each other where the section changes from one to the next, so the sign of the gap to
  the second wall says nothing. The side of the edge between them does.
- **Tried and dropped.** Bodies for the cut with freeform hosts carried on in the solid: the boolean refuses them ("overlay:
  general surface"), and the direct way one edge after another does it.
- **Result.** The box 16 x 10 x 5 with a free loft to a circle: single edges, all four at once, one after another give the
  same solid; what is taken off goes to the integral over the tangent planes' sections as the size goes to 0 (0.5 %).
  190 random seams, 1 to 4 edges: 143 valid, 3 refused, none invalid; the other 44 have a loft that leaves its face
  square, which is tangent to the box's walls: there is no edge to round ("the edge is not convex").
- OCCT on one such edge, r 0.5: takes off 0.00224, here 0.00099, the integral 0.00099.

### 5. Refused blends on foreign models: not done

The programs in wild/ read their models from corpus/_cache of the main checkout, which this work may not open. None of
them is in the sets at hand. One start with the worktree's own path ended before any model was read: there
is no such file.

### Random runs

| kind | runs | valid | refused | invalid |
|---|--:|--:|--:|--:|
| sizes and sections along runs (polygons with arcs, splines, ellipses, circles; rims, feet, holes), seeds 1 to 5, before the last fixes | 1240 | 1199 | 39 | 2 |
| the same, seeds 11, 12, 21, after them | 900 | 884 | 16 | 0 |
| between two faces | 350 | 350 | 0 | 0 |
| seams of lofts | 190 | 143 | 47 | 0 |

- The two invalid ones are the joint tolerances above; both programs are valid now.
- Of the 884, 732 have the volume of the integral over the outline to 1e-5 of what is taken off, and 6 have stretches where a
  ball of constant size is larger than an arc's radius, where that integral counts twice (the same as `blend` gives
  there). The other 146 are open runs whose ends lie at slanted walls, where the integral does not hold either: these were only
  checked for validity. For such ends the test `ends_at_slanted_walls` integrates the cut sections: 48 cases within 1e-3,
  mostly 3e-5.
- Refused are sizes above the bend of an edge, looked at one by one for the first seeds only.

### A loss found late

The four benchmark sets (902 fillet and chamfer cases) showed no change at any time, but the unit suite's histories did: in
26.8.9 a side edge leads round a cone, and its far end on the other side was taken for a corner under the blend. Now only a
corner next to the contact line counts, and where the walls beyond it are not as expected the end is made as before.

## 2026-12-25: contact on imported models, part two

Same user-like edits on 400 public files (bosses, pockets, pads, mirrored copies on the faces of imported models).

- **k51 (contact overlay before the mesh levels) against k36**, all 7293 cases: 19 changed, 2 refused ones now right, 2
  refused ones now a valid solid that the check calls wrong: 1486 fillet and chamfer, off the expected volume by 3e-7 of it.
  The expected change of volume there is that of the picked edge; OCCT's chamfer gives 5988 instead of 1300, its fillet fails.
- **Undecided contact once more, coarser** (the grey zone taken for contact), and if that does not hold together either
  **once more, narrower** (4 instead of 30 times the accuracy: apart then). Solved: 784, 2194, 6778, 8567, 93.
- **A spline patch beside a plane** by its poles (exact: a point is a mean of its span's poles): 4569.
- **Threads.** 4541 and 8389 were lost to projections that ended on the next turn: the start grid had 24 samples over 54
  spans. Four samples per span now (BZK_NO_SPAN_GRID: as before), at most 40000. Both balance to 1e-7 of the volume;
  OCCT gives the pad alone for one and 0.08 % too little for the other. Branches beyond the border of a spline surface
  got parameters of 1e14: the last step stays within a box size of the border.
- **Tried**: only repairing the parameters of the samples (enclosures of the surface): not enough, the sides of the pieces
  are told by projections as well.

### 2026-12-25: corners of three blends beside curved walls

- Corners of three blended edges worked only between flat faces with straight edges. Now for any three
  faces: **fillets** end on the ball that touches all three (Newton on the signed distances), its points of
  contact are the corner's vertices; **chamfers** end in the flat face through the three points where
  their contact lines meet, and the sides are where that plane cuts the chamfer faces.
- All edges, or one corner, of a quarter disc, half disc and disc segments (60°, 90°, 110° between chord and arc):
  valid; volumes equal to native OCCT's to 1e-10 for fillets and chamfers, 2-3 ms against 4-9 ms. Fillets also against
  the closed formula of a rounded convex body (`tests/blend_corners.rs`).
- One difference: chamfers at the 60° corner. OCCT puts a bulging spline patch there, we the plane
  (2634.532 against 2631.979). Both valid; no closed definition says which is right.
- Found on the way: a cut put into a face with only two edges (a half disc) could land at the wrong one
  of its two corners. It now goes where its end vertices are.
- Still refused: all edges of the octant of a sphere (OCCT fails for fillets, solves chamfers).
- A straight edge between faces that stay the same all along it (a flat on a shaft) now gives an exact
  cylinder or plane instead of a fitted surface, with a line, circle or ellipse where a flat face cuts it. A
  recorded test noticed that the fitted one had come in through the fix above.
- Tried and dropped: at the ends of blends, as much slack as the file's own edge tolerance. Of 14 refusals "an edge
  at an end lies off its face" none is solved by it: they miss by 0.001 to 5 mm, because the blend really meets
  another edge there.

### 2026-12-25: faces moved together with the rounds beside them

- A moved face that goes over smoothly into rounds: the rounds are taken away, the face moved, the
  blends made again on the new edges, larger radii first. Checked against closed formulas
  (`tests/edit_rounds.rs`).
- Tried first in the order, it changed 12 of the 139 recorded histories, whose volumes agree with
  OCCT (there the smooth neighbours move along). So it is only tried when the older ways refuse. A
  move to a named place (Bezier's face pull) does it at once, because Bezier names the faces that come along.
- Pushes, drafts and bores of foreign models that were refused: 18 of 90 solved, all valid. OCCT
  refuses most of these itself. In the corpus: 4 cases more (dev2 0790 inwards, dev3 0578 outwards,
  dev4 3028 both ways), none lost, no volume changed.

### 2026-12-25: booleans of user-like edits, second seed

- Volume balance over 400 files, seed 7: files 1-200 gave 958 of 976 right (98.2 %) with the state before; 7
  more are solved since.
- What helped: freeform faces that touch along their own edge a little inside their surface (2524, 0093),
  ends taken as far off as the file says (7791), strips and cells reached from the side (2301, 1252),
  the tolerances of edges in planes, a border tolerance for swept and turned faces.
- Tried and dropped: a rule that lets a paper-thin sliver beside a touch go. It made an invalid
  solid (5111), which therefore stays refused.
- 5508: both booleans miss the balance by the same 1.1e-4. The file's edges lie up to 1.5e-3 off
  their faces, and the area of one cap depends on which of the two is believed. Not proven either way.

### 2026-12-25: blends and face edits of a user on 200 foreign files

One edit of each kind per file, 1095 in all; valid results (ours / OCCT / OCCT alone): shell 65 / 42 / 2 of
128, draft 64 / 51 / 1 of 103, bore 82 / 76 / 17 of 113, chamfer 95 / 80 / 4 of 127, fillet 212 / 193 / 9 of 254, face push
76 / 83 / 25 of 128, three fillets at once 81 / 68 / 8 of 126, removing a face 62 / 109 / 48 of 116. "OCCT alone" is
flattering: rerun with the volumes measured, 20 of its 25 pushes and 9 of its 17 bores leave a body of no volume at
all (or none within the time), and removals often hand the body back unchanged. Real misses are about 3 pushes, 5 bores and
20 blends. State before the entries above.

### 2026-12-25: Flat faces moved past the solid's arrangement (`gedit/cells.rs`)

Moving a face used to need the same edges and corners afterwards as before; a corner where more than
three faces meet, an edge that shrinks away or a neighbour that comes in were refused ("a corner comes
apart", "an edge turns round", "wires of a face would meet").
- **Idea, kept:** the space between the old and the new plane is divided by the surfaces of the face's
  neighbours, continued. The cells that stand on the face are put on (or cut off, on the other side), and
  faces that go on in one surface are joined. It also takes tilted faces (drafts, faces put onto another
  plane), with space on both sides. Switched off by `BZK_NO_CELLS`.
- **Refused on purpose:** a neighbour that goes over smoothly into the face (there is no saying where the
  space ends), a wall of that space that does not start at an edge of the face, a face that would vanish
  or stay behind in part, free-form walls.
- **Measured** on user-like edits of 200 foreign files, those refused before (91 pushes and drafts): 40
  solved instead of 21, every one valid. There is no reference for them (OCCT mostly returns an empty
  body), so the change of volume was checked at 1, 1/2, 1/4 and 1/50 of the step: it runs smoothly into
  area times step for 18 of the 19; at the last one (1437) the face closes a gap 80 % on the way, and the
  slope changes there as it should. Exact volumes in `tests/edit_cells.rs`.
- Face-edit regression of the state before (four development sets, 1071 cases): nothing lost, 4 more solved.

### 2026-12-25: What OCCT does with removals we refuse

Of 48 single-face removals on those files that we refuse and OCCT reports as done, OCCT hands back the
solid **unchanged** in 35, and in 2 the volume is absurd. About ten are real gaps of ours, most of them one
piece out of a cluster of small rounds. Counting "OCCT solves it" without looking at the volume is
misleading for this operation.

### 2026-12-25: The same user-like edits on 200 more files (build k84)

1042 edits on files 201 to 400 of the list, none of which had been used for these operations before:

| edit | all | bzk | OCCT 7.6 | only OCCT |
|---|---|---|---|---|
| radius of a round face | 104 | 84 | 73 | 5 |
| chamfer | 122 | 101 | 98 | 5 |
| draft | 93 | 77 | 59 | 0 |
| one fillet | 244 | 214 | 191 | 8 |
| three fillets | 121 | 93 | 79 | 6 |
| push of a flat face | 125 | 108 | 91 | 5 |
| removal | 108 | 67 | 104 | 38 |
| shell | 125 | 69 | 49 | 2 |

None of ours is invalid. OCCT's removals are mostly the unchanged solid (see above).
- **Wrong result found and fixed:** the outer wall of a ring-shaped recess round a boss taken away counted the
  boss twice (7079). `plug` is for floors with something that goes on below them; with something standing on the
  floor it now steps back and the recess is filled. Exact volume in `tests/edit_cells.rs`.
- **Threads:** a profile turned along a helix cuts bolts and nuts exactly (volumes by Pappus to 1e-6,
  `tests/threads.rs`), and the threaded bolt can be split, drilled, meshed, written to STEP and joined with a head: 9 of 9 valid,
  50 to 190 ms, the split 1.1 s. Native OCCT 7.6 with the tool as our runner builds it: 2 of 9 right.
- **A judge for shells, `bench/tools/shelljudge`:** random points of the solid before; those nearer than the
  thickness to the faces that stay must lie in the shell, others must not (except beside edges, where walls are
  continued until they meet). All 122 shells accepted in the two samples pass with 400 points each. At 6546, where
  the volumes differ from OCCT's by 0.2 %, OCCT's shell lacks a piece of wall.
- Face-edit regression of the cell way (four sets): nothing lost, 10 more solved.
- Where both kernels give a valid solid of different volume in the two samples (13 after leaving out OCCT's empty
  and unchanged ones), compared face by face: one was wrong here (7079, fixed). At 5227 and 3278 OCCT carries a cone on
  past its tip; at 9298 it leaves a side face as long as it was; 6546 lacks wall; 6858, 6977, 848, 8247 differ by its fitted
  splines or by ends made another way. 6682 is a convention: a slot whose arcs meet its flats at 0.6 degrees. OCCT's
  fillet goes round it (it goes on over turns up to 0.1 rad), ours ends there (the line is 0.08 degrees, as in the bench).

### 2026-12-25: everyday models, and what they showed

Twenty-four whole models of kinds people really make (plate with 144 holes, gears, knurl, heat sink, honeycomb,
engraved plate, enclosure, bracket, impeller, pulley, pipe bends, mug, phone case, helical gear, knob, mouse, bottle),
built step by step as the app does. They are a permanent test now (`tests/histories/everyday.txt`). Where native
OCCT can build them the volumes agree; last step, ours / OCCT in ms: holes 3.7/50, gear 4.0/38, fins 2.6/82,
honeycomb 10/157, engraving 9.8/73, enclosure 3.8/7.7, impeller 2.2/31, knurl 25/228, pipe bend 6.8/7.8.

- **Knurl 286 -> 25 ms.** Corners far from a circle's plane or line were projected onto it all the same; a bound
  from the plane's height and the ellipse's equation says so at once (`far_off` in the overlay).
- **Bottle: a wall thicker than the ledge below its neck** was refused. The hollow has to be built from its walls,
  and a loft that closes on itself has no ends to build with. `gshell_halves.rs` divides such faces in two along a
  line opposite the seam, clear of holes, and joins the outer halves again. Three faults behind it:
  a closed line of intersection begun elsewhere kept the old parameters after its old start; the parameters on
  the second wall were a turn off its range; and an edge that goes on smoothly from the curve's end cut it at a slant
  0.00006 off that end (now the end itself; the three ways of integrating then agree to 1e-9 instead of 1e-7).
  Points inside judge every one: none missing, none too much. `BZK_NO_SHELL_HALVES`.
  Dev sets, shell: two more (2710, 3948), none lost.
- **Hollowing free-form bodies 140 -> 67 ms** (bottle with 0.4 wall), 850 -> 540 ms (with halves): the start grid of a
  projection is evaluated as a lattice, whose basis functions are worked out once a line (`BZK_NO_LATTICE`), the grid of a trace
  in quarters instead of blocks of nine, fits seen along few lines first. No volume changed in any digit.
- **Knob with 24 rounded grooves 3532 -> 156 ms.** At the groove at 270 degrees two seams met; the tool's was turned
  away, but still through the solid, and left two corners in the middle of edges, which the round then ran past.
  A seam now goes clear of the other solid where any of eight angles does that.

### STEP import: 159 public files that did not open as valid solids

Set: 8383 public files, of which 159 (without those that hold no solid) were refused or came in with
a B-rep that OCCT's BRepCheck finds invalid. Truth: volume by three independent ways (boundary
integral over the edges, B-rep integral, the kernel's own closed mesh); OCCT's volume only as one
more voice, since it loses whole solids in some of these files (36: one of two, 2563: one of three)
and turns faces over in others (5162, 6612, 4426).

#### Kept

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

#### Tried and dropped

- Offsetting only the part of a spline surface that the face needs, and halving the cells that miss
  between the grid lines: brings in one file (3483), but in 22 s, with a B-rep of 176 MB, whose
  volume (4461) neither its own mesh (4448) nor OCCT (4440) shares. Not kept.
- Wider tolerances at cusps, joining in `drop_seams`: no file.

#### Learned

- The start of a one-sided difference must be the point the slope belongs to: a start 1e-3 h away gave
  a hundredfold number of pieces (30 MB instead of 2.6 MB for file 1945).
- An edge 1.4e-3 off its face was followed to 1e-7: 1.2 million pieces (file 997, 67 s, 565 MB). Now to a hundredth
  of what it is off, and at most 20000 pieces before a looser fit takes over: 12 s, 63 MB.
  `BZK_NO_PART_TOL`.

#### Result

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

#### Left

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

### 2026-12-25, night: what 160 fresh files and a chamfered nut showed

- **Nuts.** Taking the chamfer rings or single flanks off a chamfered hexagon left corners in which two of the three faces only touch.
  `gedit.rs::corner` now draws the edge from the touching corner to the new one. All chamfers off a nut: the volume is the closed form's to 1e-10.
  Six nut histories are kept as a test. `BZK_NO_TOUCH_CORNER`.
- **Removal of a boss** was refused since the check "something stands on the floor of the gap" when the boss had a hole in its end or stood on a floor
  with a hole (2185, dev3/3174: solved before, lost, solved again). Only what stands to the same side as the wall that goes is there twice.
- **Import**: the start of a projection onto a spline surface is searched in blocks of tiles (7180: 1303 to 729 ms, every B-rep unchanged to the bit);
  strips instead of tiles did not help. Newton's step is no longer than half a period: 2127 and 6096 open newly.
- **Booleans as a user would do them on 160 files never used before** (hole, boss, pad, pocket, mirrored copy; about 750): every result balances; about ten were
  refused or invalid. Of these:
  - 1287, two pockets: a spline face that ends in a single point on the other face. A curve was asked for where only a point exists
    (`overlay.rs::ends_in`, `BZK_NO_CORNER_ONLY`). Cut plus rest is the original to 1e-9 by the integral over the edges (OCCT's surface integral is 2e-5 off there).
  - 1287, mirrored copy: invalid because an edge of both solids lay 1.9e-7 off a face with a tolerance of 1.4e-7. The check looked at 17 places, just
    those at which the fitted curve is exact. It looks between them now, and joined edges are measured anew.
  - 5096, 8293, 9027: blends of the file lie 6e-7 to 1.2e-3 beside each other where the tool goes through. A smaller neighbourhood for the local accuracy
    (1e-4, 1e-5 of the size) changed nothing: taken out again. The faces themselves do not meet, so making the edges exact (`gtrue.rs`) does not help either.
  - Left: 3969 mirrored (OCCT: empty), 7099 pocket, 9594 hole (two freeform faces nearly tangent along their curve).
- **What OCCT's removals are worth.** Of 38 single faces only OCCT "removes" on foreign files, 22 come back as the unchanged solid, others are nonsense;
  about six are real.
- Regression of the face edits (four sets, 1000 cases): ten more solved, none lost.

### 2026-12-25: pushing a flat face beside a round that stays; hollow vases three times as fast

- **Idea:** a flat face that goes over smoothly into one that cannot come along (a round, a spline) was
  refused. Now, last of all, a slab is put on or cut off and a step is left at the smooth edge (`by_slab`
  with `step`). **Result:** 4 of 6 refused pushes on fresh files solved, all valid (OCCT: 2 solved, 2
  refused, 2 invalid); where nothing else is in the way the change in volume is area times distance to all
  digits shown (-5.1667, 875.102). A slot whose sides are tangent still changes as a whole, as OCCT has it.
  On the four sets nothing else changed (offset, draft).
- **Hollow of free-form walls:** three places asked for much more than they used. (1) The crossings of a
  grid line were found by 60 halvings, each with a new search for the foot: now by a chord between two
  signs, from the last foot on. (2) The foot on a spline edge began with 25 new points of the curve and
  took its bend from differences: the points are kept per edge, the zero is found as in (1). (3) Whether a
  cell is nearer to a face than the wall is thick was answered with the full distance: now only below that
  limit. Twisted star vase 8.29 to 4.80 G instructions, 4651 to 1614 ms under load (OCCT 2.5 s), lamp 145
  to 63 ms; volumes equal to 12 digits, the shells of the four sets unchanged.
- **Learned:** `(t + x) - t < x` can be true by rounding; the limit needs a little room (two shells were
  refused without it).
- **Removals on 80 fresh files:** of 20 that only OCCT "solves" 15 come back unchanged, 5 are matters of
  taste (it cuts the whole collar off where the faces beside the picked one are parallel). Left refused.
- `a_changing_radius_round_an_arc` now measures by the exact integral instead of the difference of two
  meshes, and to 1e-5 + 5e-6 of the volume instead of 5e-4 + 2e-5.

### 2026-12-25: rounds and chamfers all along pointed outlines (drops, leaves, streamlined struts)

- **Measure first:** 648 programs of our own (ten outlines of cubic splines with one or two sharp corners, as a boss,
  a pocket and a whole body; foot, rim and wall; three sizes; one or all edges), later 26 with NACA-like profiles.
  Checked for validity and against native OCCT. Before: 360 of the 533 that OCCT solves.
- **Idea:** where two blends with changing sections meet at a corner, the crease between them is found point by point:
  for a place across the one the place along and across the other (three equations). The one whose contact with its
  side face comes first ends there; the other goes on over that side face (`gfillet_chain/crease.rs`). For that the
  faces must go on beyond their ends: first as their last piece does, for the length of their range, then straight on
  with the curvature running out (`gextend.rs`). Where a polynomial bends back within that, the straight way at once,
  as a second attempt.
- **Result:** 540 of the 545 that OCCT solves (674 programs) and 43 more on which it fails or returns something
  invalid; nothing invalid from here. A sharp strut on a plate with radius 5 equals the formula (area times height,
  sections along the outline and round the tip) to 5e-9; OCCT refuses the chamfers there.
- **Learned:** which way a spline goes on beyond its end is a choice: with the straight one from the start 20 results
  moved by 1e-7 to 3e-6 away from OCCT's, all of them valid. It is only the second choice now. A distance measured
  against a length of zero is never small enough: creases on free-form side walls were refused for that.
- **Loft:** where outlines go on smoothly from one piece into the next, the walls between them did not quite: the
  speeds of two pieces stand in another relation in each outline. Both walls now leave the joint along one lofted
  direction (`smooth_joints`), exact to 1e-7 rad (test); up to five outlines through one polynomial.
- **Four cases newly counted as wrong in the last comparison (k98 against k61):** 2416 fused and with twelve holes were
  really invalid: an edge in a pole no longer began where its redrawn neighbours end, 3e-7 away. Fixed (`gtrue.rs`).
  abc 2 cut and 746 fused have the volume they had, to 1e-8, and pass OCCT's check; its mesh for the check is not manifold.
- **Left:** a lofted blade of 24 short pieces on a plate or hub (OCCT solves 5 of 6). Tried: the ball may roll far beyond
  the faces' own ends where the run ends at a wall, and takes shorter steps where it goes to and fro. Neither solves one
  of them, and nothing else changed on the outline set; both stay in, as second attempts. These refusals got slow: up to 20 s where they took
  1.4 s, because every way of ending a run is tried with both continuations. A fit that cannot come any more stops early
  now (13 to 20 s left). To do: keep what a run's rolling balls gave between the attempts.
- Models of the third everyday round: a manifold's fillet has 182.017 mm3 by an independent sum, 182.147 here, 182.717 from
  OCCT; threads cut into a bolt come back uncut from OCCT (4191.2; here 4067.6). Hinge, keyboard and phone stand are
  histories in the tests now.

### Sheets: thicken, sew, fill (notes, sheet9)

Use and refusals: docs/sheets.md. Code: kernel/src/gsheet.rs, kernel/src/gsheet/. Tests: kernel/tests/sheet.rs.
All counts below are from dev sets (dev2, dev3), with native OCCT 7 as the judge; no holdout model was used. No
speed was measured (the machine was shared).

#### What works, and the test that covers it

| | tests in kernel/tests/sheet.rs |
|---|---|
| thicken flat, round, ball, ring faces; out, in, both; against volumes in closed form (1e-7) | a_flat_face, round_faces, balls_and_rings, all_faces_leave_a_hollow |
| thicken faces that meet at an angle, walls in line or not, inside and outside of corners | faces_that_meet_at_an_angle, walls_that_do_not_go_on_in_each_other, walls_that_cross_inside_a_corner, a_hole_that_outgrows_its_face |
| thicken faces apart, rounds, free-form faces, more than a round's radius | faces_apart_and_faces_that_grow_together, rounded_corners, a_free_form_face, a_round_thinner_than_the_solid_is_thick |
| sheets: area, bounds, mesh, STEP and back, thick after reading | sheets_go_through_files |
| sew: whole solids from single faces with and without gaps, open sheets, an edge that ends on another, a hollow | faces_sewn_to_a_solid, faces_sewn_to_a_sheet, an_edge_that_ends_on_another, a_hollow_and_what_does_not_sew |
| fill: flat runs, two to four corners, none, smooth with a neighbour | flat_runs_filled, bent_runs_filled, a_hole_closed_smoothly |

Refusals tested there: a radius that vanishes; three faces at an edge, one face twice, solids, crossing sheets in
sew; open and crossing runs, five corners in no plane in fill. The other refusals in docs/sheets.md were only met
on models.

#### Thicken

Asked first: can the shell do it? Only in part. `gshell::shell` goes inwards only, and its walls lie on the faces
opened next to the kept ones, so they are square to the kept face only where those neighbours are. Kept as a last
resort for exactly that case (`as_shell`), where a face shrinks to nothing on the way in.

Own construction: two layers at the two distances from the shell's helpers for moved faces and edges, walls ruled
between. Tried on random sets of 1 to 12 faces, 0.2, 1 and 5 % of the diagonal thick, out, in and both:

| | cases | solids | refused |
|---|---|---|---|
| dev2, 30 models | 174 | 133 | 41 |
| dev2, 70 other picks | 350 | 239 | 111 |
| dev3, 100 | 300 | 196 | 104 |

All 568 solids pass BRepCheck, and no point judged by its distance from the picked faces lies on the wrong side.
Eight had another volume in OCCT's tight integration by more than 1e-5; its own mesh of the same solids agrees
with ours there (its integration of extruded splines is off). OCCT's own thickening of the one-sided cases gave a
valid solid in 321 of 401 (35 threw, 38 invalid, 6 crashed, 1 failed); 292 of the 321 have our volume to 1e-4, the
others differ in how walls end at a corner or are empty. That comparison was made before the last checks took out
a few of our solids.

The common reasons for refusal: a face shrinks to nothing (80), walls that cross inside of a corner (88).

What went wrong on the way:
- Walls crossing on the inside of a corner have no simple shared end. Thickening the parts one by one and fusing
  gives the same solid where the angle is a right one or wider.
- The shell as a last resort at first gave a wrong solid (one that rolled a round about an edge the shell met).
  Since then every result is judged by points along the faces' normals before it is returned (`holds`). It turned
  down two more solids, which OCCT's classifier called wrong too.
- An arc through three points whose plane was taken from elsewhere had a frame that was not square: 5e-7 off.
- A ring whose inner circle outgrows its outer one: nested the wrong way round, and closed. The sense is checked.

#### Sew

`stepin/sew.rs` does the joining (weld, pair, divide). Its driver wants everything closed, so here is another round
it: the fewest open edges win. New: parameter curves of joined edges on their second face, traced from the middle of
the edge, where no seam is near.

Every model taken apart into single faces, half of them turned over, a third of the models one face short, with
gaps of 0 and of 1e-5 of the diagonal:

| | cases | sewn as expected | refused | wrong |
|---|---|---|---|---|
| dev2 | 198 | 185 | 13 | 0 |
| dev3 | 198 | 183 | 15 | 0 |

Of those 368, two fail BRepCheck, both with gaps (00001042: a wire on a spline face whose ends OCCT finds too far
apart in the parameters; 00003516: a boundary that touches itself within the gap). BRepBuilderAPI_Sewing gives
valid results in 195 and 198: it is ahead here. All but two of the refusals are with gaps: an edge too far off a
bent face to follow, or faces that the crossing check cannot tell apart.

#### Fill

| boundaries of faces | runs | filled | valid by OCCT |
|---|---|---|---|
| dev2, only runs in no plane | 119 | 98 | all |
| dev3, any | 297 | 295 | all |
| dev2, smooth with the neighbours | 119 | 20 | all |
| dev3, smooth with the neighbours | 297 | 106 | all |

Smooth fills are mostly refused because the neighbours of a face of a solid meet at sharp corners there: no smooth
face exists. Put back in the solid by sewing, 286 of 291 plain fills closed it; the other five belong to two models
whose own faces the crossing check turns down. Areas are within 2 % of BRepFill_Filling's in most cases; where they
differ much, ours is the original face's (three half cylinders) or the smaller one.

What went wrong on the way:
- The disc by a harmonic series grows without bound outside of the rim, where the spline still needs values. By
  chords between two opposite places it is linear there.
- Knots of a fit with one derivative to spare in places 6e-6 apart: the fit went on splitting there. With as many
  derivatives as the curve has it does not.
- Taking the slope's part in the neighbour's plane fails where the face starts square to it (a dome on a pipe). The
  slope is turned about the edge, away from the neighbour.
- `area` of a disc made smooth can be 5e-4 off: the integration runs through the part of the surface outside of the
  rim, where it may fold. The volume is not affected.

#### Found elsewhere, not changed

- `tess::face_box` takes 17 places on each edge, so the box of a flat face with an arc is too small by up to the
  arc's height over a chord. `gxsect::RayClass` uses it and can call a point near such an arc outside (seen on
  00000008). `holds` asks a mesh for a second opinion for this reason.

- `a_changing_radius_round_an_arc` in tests/blend_linear.rs fails here (0.82425 for 0.82491), and just so at 5591a4b,
  where this work began. All other tests of the kernel pass (391, one run).
- Outside of kernel/src/gsheet: one line in lib.rs, two in stepin.rs and three in stepin/sew.rs (modules that use
  their private helpers), new steps in bzk-run.rs, whose output now goes through `gsheet::to_occt` (unchanged for
  bodies without sheets).

#### Left

- More than four corners in no plane; one corner; a fill that follows curvature.
- Sharp picked faces with walls that cross at less than a right angle; sharp edges that fade out.
- A reader for BRep text (the kernel only writes it).

### 2026-12-25, night: rounds in sockets, pockets and on bosses

Idea: 84 programs with a hex socket and 384 with prisms (3 to 6 corners, square or tapered walls, as pocket or
boss), a round or chamfer on every kind of mix of walls, rims and floors, checked by BRepCheck and against native
OCCT 7.6.

| | bzk | OCCT |
|---|---|---|
| socket rounds, 42 | 42 valid (before: 36) | 42 valid |
| prisms, 384 | 384 valid (before: 383, one invalid) | 324 valid, 28 invalid, 32 refused |
| the same prisms at four other radii, 320 rounds | 320 valid | 320 valid |

What was wrong:
- The rim's round leaves the top edge of the next wall in two pieces on one line, and the wall's round then ended on
  the short one. Between the convex and the concave blends such pieces are joined first (off:
  BZK_NO_BLEND_BETWEEN_JOINED).
- A round that runs along the rim's round comes to the top face touching it. There the places on the wall go with the
  root of what is left of the arc: Newton finds nothing and the search took the place outside of the run. It looks on
  the run first, and the places next to the touching end follow from those some way off (off: BZK_NO_SWEEP_TOUCH).
- Faces made between edges that exist already dropped how far those edges lie off them: 3e-7 with a tolerance of
  1e-7, which BRepCheck calls invalid. The tolerance holds it now; beyond 50 tolerances the blend is refused (off:
  BZK_NO_BLEND_STRAY_TOL).
- `tess::face_box` was too small round arcs (up to 1.9 % of the radius with 17 places on a circle). Booleans use it to
  leave out faces. It holds the turning points of arcs and the poles of splines now (off: BZK_NO_BOX_BULGES).

Volumes differ from OCCT's by up to 0.19 mm3 of 450 where rounds of both kinds meet in a corner: the corner's shape
is not determined there. Rounds and chamfers of the four development sets: no case changed (531).
Edits of 60 fresh models (564): none invalid. 7242: a push of one flank of a fan's blade moves that flank and its
rounds here, the whole tangent chain in OCCT; both valid.

### 2026-12-25, evening: rounds at the root of blades, and on ribs with one end left sharp

- **Smooth walls as one face** (`gsmooth.rs`, off: BZK_NO_BLEND_SMOOTH_WALLS). A lofted blade has a face for each
  piece of its outline, some narrower than the round at its root. Spline faces (and extrusions) that go on smoothly in
  each other are made one, exactly, before the blend; one that comes back to its start stays in two. Kept.
- **Past a flat end** (`gfillet_cut::past_end`, off: BZK_NO_BLEND_PAST_END). Where the blend runs over the end of the
  solid, the end is moved out, the edge blended, and the end cut off again where it was. Kept.
- **Edges at an end go on with their faces** (`oblique.rs::grow`, off: BZK_NO_END_GROWN). Three of the four foot edges of
  a rib on a pipe or a ball were refused, as was the blunt trailing edge of a blade. Kept.
- **A parameter curve was fitted backwards** (`crease.rs`, t from 1 to 0): right for lines, garbage for splines. Fixed.
- **Failed attempts are remembered** within one operation (`failed.rs`, off: BZK_NO_BLEND_MEMORY): the ways overlap, the
  same runs were tried up to six times. About three times faster where the first ways fail.
- Not the reason, tried on the way: longer straight continuation of the last short piece. The foot search leapt between
  two sheets of one surface (a wall round the nose, continued over the other side); it now goes on from the last foot
  (off: BZK_NO_LEVEL_STILL).

| set | before | now | OCCT 7.6 |
|---|---|---|---|
| blades, root round (6) | 0 | 6, all valid | 5 |
| ribs on pipe, ball, plate; rounds and chamfers (180) | not run as a whole | 179, all valid | 162 valid |

The 531 fillet and chamfer cases of the four sets keep their status (build before the memory and the foot search; those
two are not regression tested yet, nor has the unit suite run on this state). Open: sharp trailing edges take 0.7 to
3.4 s, OCCT 0.19 s. The volumes at sharp trailing edges differ from OCCT's (0.06 to 2.8 mm3): the shape of the mitre
there has not been looked into.

Full comparison of c30b09b with the build before (7293 cases): 11 more solved, none lost, one more counted wrong
(746 fuse-turned-copy: valid, volume unchanged, the check's mesh is not closed).

The slow sharp trailing edges: the search along the wall's other side started at the foot of a place on the wrong sheet
of the continued surface. It starts at the known contact now: 0.2, 0.7 and 0.5 s instead of 0.8, 0.7 and 3.4 s (radius
0.5, 1, 2; machine under load). Checked on this state: 531 fillet and chamfer cases without a change of status; 674
outline cases, none lost, 29 more solved, none invalid; 788 sockets, prisms and radii all solved and valid (OCCT 719 valid);
ribs 179 of 180, all volumes that OCCT gives within 1e-5; unit suite 397 of 397, with 26 ribs and 6 blades as new
histories. Still refused: a propeller blade whose round runs out over a sharp tip (the ball leaves the edge before its end).

### 2026-12-25: boundaries that ran back over themselves after an edit

60 more foreign models (files 621 to 680, 325 edits as a user makes them): in seven of eight kinds of edit we solve at least
as many as OCCT; removals 20 to 32, but 7 of the 13 that only OCCT solves come back unchanged from it. One of our results
was invalid (5257, a round taken away): a ledge's boundary ran out along a line and back over it. Two stacked blocks, the
upper one overhanging with a rounded corner above the lower one's edge, show the same. `gnarrow::unfolded` gives the faces
on the other sides of the two edges the shorter one in common (off: BZK_NO_UNFOLD); refused where that does not go.
Kept. The volume was right before, so only the validity check could see it: the new test looks for boundaries that turn back.

Bezier's own suite with this day's kernel: 1912 of 1912, the adapter's tests 129 of 129.

### 2026-12-25: small corners under a leaning wall, smooth walls under a leaning top

60 new random histories (seeds 92, 93). Of all steps where the kernels differ or only OCCT made something, two were gaps
of ours:
- An extrusion with leaning walls was refused when a small round or a cut corner shrinks to nothing on the way. Such a
  corner ends in a tip now and is sharp above it (`gcreate/vanish.rs`; off: BZK_NO_TAPER_CLOSING). Volumes against the closed
  form to 1e-12. OCCT gives an invalid body in 5 of 7 such cases and refuses one.
- A pocket with rounded corners in a leaning top could not be pushed wider: where two walls run smoothly into each other
  their surfaces do not fix the corner on the top (off: BZK_NO_EDIT_SMOOTH_CORNER). Same volume as OCCT to 1e-10.
The others: OCCT takes material away for a round at a hollow edge (93.10.8), reads the leg of a chamfer over a round as a
straight distance (92.8.1; we cut along the wall as if it went on), drops an open hole when its wall is pushed (92.9.7), and
makes two closed ring-shaped hollows instead of a wall (93.0.2). Refusing 93.0.2 and the removal 92.8.7 stays.

Bezier says now by how many degrees walls can lean when the angle asked for does not go.

The full comparison of f0c1a9b with c30b09b: 0 of 7293 cases changed. Edit regression with `unfolded`: 1031 offset and
draft cases, one more solved (4106 offset-in), none lost.

### 2026-12-25: blends larger than a rounded corner, where walls lean or the centre is behind the axis

Random histories showed two kinds of a common order of steps refused: upright edges rounded with a small
radius, then the top edge with a larger one.

- **Behind the axis.** A fillet round a corner whose ball centre lies behind the corner's axis was refused as not
  fitting. It is only wrong where a contact is behind the axis; otherwise the piece of the spindle torus has no
  crossing and is kept as an exact rational surface (`before_axis`, off: BZK_NO_BLEND_BEHIND_AXIS). Same
  volumes as OCCT to 1e-9.
- **Leaning walls** (`gfillet_chain/lean.rs`, off: BZK_NO_BLEND_LEAN). The walls' blends meet in a crease down to a
  tip as over an upright corner. Round the corner the sections go through the tip, touch the corner's wall
  at the ball's contact, and the first and last lie exactly on the walls' blends. The ball's true sections miss
  a common point by the square of the lean, so the patch is not the ball's exact envelope: for walls leaning by
  3 degrees volumes differ from OCCT's by 3e-5 to 5e-4. Chamfers: a cone from the tip to the contact.

243 constructed cases (3, 4, 6 and 8 walls, leans from -10 to 12 degrees, one wall or two leaning, pocket floors, boss
feet, rims): 241 valid, OCCT 103; the two refused fail in OCCT too. STEP round trip and a cut through the
result: 216 of 216 valid. Volumes against the upright case are smooth in the lean (test `blend_lean.rs`).
The corpora's fillets and chamfers: no case changed.

**Hollowing them** (`gshell_again.rs`, off: BZK_NO_SHELL_AGAIN). The face that ends in a tip has no smooth offset. The
wall behind a round is a round smaller by the thickness, so the rounds come off, the plain solid is hollowed and rounded
again, the inside first. For that such rounds had to come off at all (`gedit.rs::tips`, off: BZK_NO_EDIT_TIPS), and the
clearance test at oblique corners had to look at the blend itself instead of a box (`round_holds`, off:
BZK_NO_BLEND_ROUND_HOLDS).
114 housings, walls 0.7 and 2.6 thick: 110 solved, all valid; OCCT 51 valid. The volumes are those of the outer less an
inner solid built by itself, to 1e-9 (test `shell_again.rs`). OCCT's differ by up to 17 %, also from its own outer less
inner solid (2226.1 against 2652.9, ours 2695.4 both ways, for walls leaning out by 10 degrees).
Still refused: opened at the rounded top with fillets (3, OCCT's are invalid), one hexagon leaning out by 10 degrees
with a wall of 0.7 that OCCT solves; chamfered ones.

For strong leans the fillets themselves differ from OCCT's by up to 0.3 % of the solid (10 degrees, R 8 over r 3): the
patch at the corner is no exact envelope of the ball there. Which of the two is nearer to it is not looked into.

### 2026-12-25: blends round faces with rounded corners; histories on bzk's own solids

- A blend all round a face whose corners are rounded, with a slot, bore, rib, notch or boss in a side wall
  within its reach (360 programs): 330 valid, 250 before; OCCT 89 valid, 20 invalid. A circle turned about an
  axis is now taken as the torus or sphere it is (also where its tube reaches over the axis), and where walls
  stand upright the body to take away comes from a plain block of the face's outline (`gfillet_cut/block.rs`,
  off: BZK_NO_BLEND_BLOCK). Volumes that differ from OCCT's checked by blending first and cutting then.
- Fillets and chamfers of the four development sets, shells, offsets and drafts with the build before this
  (sn31): nothing lost, one shell more. The same for this build is still to be done.
- `FUZZ_OWN=1`: random histories go on with bzk's own solid. About 75 histories: no invalid solid. Of the
  refused blends and shells 57 fit at half the size or less, about 40 do not at a tenth: mostly shells.
- Not solved yet: a bore flush with an inner wall (two circles touching in a vertex). The check of a face's
  boundary now looks closer towards the ends before it refuses (off: BZK_NO_GRADED_CHECK), but the case is
  still refused. Shells of a body of several solids are made solid by solid; the five cases found get past the
  old refusal and are refused for other reasons (too thick, mostly).
- The flush bores are solved now: where two boundaries of a flat face touch in a vertex at no angle, the vertex
  takes in the stretch over which they are the same to 1e-7 (up to 1e-4 long). 34 bores, bosses and pockets flush
  with walls: all solved, OCCT's volumes (three were refused before).
- Shells round a pocket with sharp corners and a rounded floor (an everyday part, OCCT solves it) were refused:
  the nearest point of an ellipse was searched by a step that runs apart where the point is farther off than the
  curve is round there. Now found by bisection in its quarter then. 240 systematic shells: all that OCCT solves,
  68 more; the rest refused by both, nearly all because the opened face leaves a part floating.
- 409 unit tests pass (`tests/histories/flush.txt`: 14 of these).
- Left: a round exactly as large as the wall at the rim of an opening with rounded corners (a knife edge, OCCT
  refuses it too), and about 35 steps deep in random histories that OCCT gave up long before.

### 2026-12-26: volumes in random histories that differ from OCCT's, judged

About 26 steps where both kernels give a valid solid with different volumes, looked at one by one:
- Shells (4): random points against the distance to the walls (`tools/shelljudge`): ours clean but for 3 of 8000
  points at an edge in one. In 96.23.2 the points find nothing wrong in either, OCCT's volume was right and ours
  not what one expects: see the next entry.
- Moved faces (6): OCCT loses parts of the solid; where one ends exactly at nothing it agrees with ours up to
  just before. Removals (6): OCCT returns the solid with all its faces.
- Blends (10; `tools/bodydiff`, new, shows where two solids differ): OCCT leaves bumps or adds material outside the
  solid in some. In four the blend is larger than the round it goes over at a corner, where no ball fits: both are
  smooth and valid, about 1 cubic millimetre apart at each corner. Not settled: 202.36.5 (0.2 %; two holes and a
  blend in the other order give a third volume in both kernels), 97.11.9 (0.1 %), 94.3.1, 95.22.8.

Bezier's suite with this kernel: 1912 of 1912. The adapter's own tests: 129 of 130; the last one took 6.4 s beside
a build, more than its limit, and passes when run alone.

### 2026-12-26: shells opened at the foot of a wall; overlapping tools

- **Opened floor of a pocket, a blind bore, a step.** Such a shell was refused, or the wall went on round its foot
  in a quarter circle below the opened face where OCCT ends it straight, in the plane of that face (3938.61
  against 3820.18 in history 96.23.2). `gshell_level.rs`: the solid is parted in that plane, each part hollowed
  for itself, open all over the plane, and joined again; walls that hang on the other part only may be loose until
  then. 62 shells of this kind: 54 solved and valid (OCCT: 24 valid, 8 invalid), OCCT's volumes wherever its solid
  is valid. Refused though OCCT solves them: 4 (a second, kept floor in the very same plane; two pockets of
  different depth both opened). Refused by both: 4 (a boss that would float). The four sets' shells: nine volumes
  changed to the straight end (OCCT solves none of those nine), nothing lost by it.
  BZK_NO_SHELL_LEVEL turns it off.
- **A wrong result, found by it:** several overlapping tools cut at once gave an invalid solid (a counterbore from
  two cylinders). The runner told tools apart by the box round their vertices, and a cylinder's two vertices lie on
  a line. It takes the true extent now. The app's bridge did so already; it now cuts one by one where the boxes
  meet. Two other lengths taken from the vertex box (`gcavity.rs`, `gfillet_cut.rs`) now come from the true one.
- Full comparison of the build before (k130, 7293 cases) with k120: 12 changed, one lost (dev2/3487, a shell). Two
  parts of a wall's edge were not joined because the end of the first had been summed up and then compared
  exactly. Fixed, solved again.

### Every kept history in six positions (2026-12-25)

`bench/tools/fuzz/motions.py` runs a program as it is, turned freely, turned by a quarter, 400 mm away, at a tenth and at
25.4 times its size. The results have to be the same solid. It needs no other kernel, so it finds wrong results
where OCCT has none to compare with. (Volumes that differ are measured again along the edges: OCCT's integration over
the faces is off by 3e-5 on one of these solids.)

First run, 509 histories of the fuzzer: 474 the same in all positions, 35 solved in some and refused in others, and
nine solids invalid or different. What was behind these nine:

- **Boundaries that touch** (six: 95.27.9, 95.5.8, 42.19.2, 24.6.3, 51.28.7, 53.20.7, also 201.27.6 and 201.13.11 of the
  second set). A blend whose rim reaches just as far as another edge of the face: the solid is right, but the two
  boundaries have to share the point, and a face whose boundary comes through one point twice is two faces. The
  boolean does this, blends and edits did not. Now `gtouch.rs` does it for every blend, edit and removal; boundaries that
  cross, or touch all along (a bore moved up to a wall), are refused. OCCT returns invalid solids in most of these.
- **A shell** (22.13.4) whose two halves, joined again, had parts of one cylinder a whole turn apart in the parameters.
  Unifying leaves such parts apart now.
- **A push** (11.38.8) that far from the origin found another corner of the same three surfaces, 6 mm off, was refused for
  it and went another way. The corner straight out is tried first now: none is nearer.
- **Left**: 3.1.5, a round that ends beside an earlier round. At a tenth of the size another way finds a way first, and closes
  the end differently (volume 4e-5 larger). Both are solids one could want; OCCT's is the one found at full size.

Second round, 1900 programs (histories, ribs, rings, flush bores, shells, everyday models):

- **A blend that rounded an edge nobody picked** (54.37.7). A boss stands on the edge; the way over it blends a plain
  block and cuts the piece under the boss out. What the block's blend went on to beyond the boss stayed. Pieces that hold
  no part of the run and lie out of its reach are dropped now. As this could have been seen: every blend is checked
  now for edges out of its reach (6 sizes from the run) that are no longer there, and refused if there are any. In 1397
  programs with blends the check found nothing else.
- **Ribs refused at 25.4 times the size.** An end cut that starts tangent to the line between two flush end faces met
  this line 3e-7 off its start, which left an edge of that length and a tolerance of 1.4e-6. It only grazes there; the far
  end had a rule for this already. All 16 of these ribs are the same in every position now, the shell among them too.
- **Walls beside a blend missed**: places along a long foot edge lay too far apart, and too deep for where the blend
  has hardly any depth. Now by the blend's size, at two depths.
- Not faults of the kernel: threads whose pitch the script did not scale, and volumes that OCCT's integration gets wrong
  (the kernel's closed form agrees to 1e-12).
- **Left**: about 25 programs refused in one position and solved in another. No wrong solid.

New random histories (seeds 98 and 203, 80 of them): no invalid solid. 12 steps differ from OCCT in volume. In five OCCT
leaves the face to be removed where it is, a shell of OCCT's lacks walls, one push moves the flat side only where OCCT
moves the whole slot, and the others end a blend differently or have a round larger than the corner's.

### 2026-12-25: full comparison of 918d283 with 4c166b9

7293 cases, 193 with another result: 190 right before and after, one more solved, two refused by both. Two that the
quick listing showed as lost (dev4 1269, fillet and chamfer) were: a probe beside a wall lay so near the wall's corner
that it was under the next wall. Probes keep ten times their own distance from corners now, and both are solved again.

User-like edits on 60 fresh public files, 302 of them: bzk makes 238, OCCT 203, 22 only OCCT, no invalid solid of ours.
Two more seeds of random histories (99, 100, 204; 180 histories): no invalid solid. Every difference in volume above
0.1 % was looked at: OCCT's solid was invalid before the step (204.49, 204.20), it left the face where it was, filled a
bore that the chamfer had nothing to do with (100.2.7), or both close a gap in a way of their own.

Left on purpose: a round whose edge is 0.5 beside a round hole (3559), so that it would run over the hole's rim four times.

Moved, tilted and removed faces, checked the same way as blends (`BZK_CHECK_FAR=1`, only a message): edges that are gone
though they lie neither at the faces, nor at one beside them, nor beside those. In the part of 1361 kept programs run so
far five hits, none a fault: a wall tilted right through the wall behind it, a plate pushed in deeper than it is thick,
and solids on the way to the result.

Bezier's suite with the kernel of today: 1912 of 1912, the adapter's tests 130 of 130.

Bezier's whole browser suite with this kernel (554 tests, 42 min): 539 passed, 2 skipped, 13 failed beside other work. One
after the other on a quiet machine 9 of the 13 pass; three (backup-all:39, items-tree:83, workspace-corrections:11) fail with
OCCT too, and the picture test (image:301) comes and goes with either kernel (8 runs each: OCCT 6 passed, bzk 8). No test
is left that only bzk fails.

### 2026-12-25, night: unseen models with 918d283's successor, and what the new checks cost

Unseen models (1700 cases, aggregate only): 1424 of the 1457 that OCCT solves (before: 1421), 181 of the 243 that it does
not (174), 40 counted wrong (39), 55 refused (66). One removal that passed before is counted wrong now.

The same run showed blends and pushed faces two to three times slower than before. Partly other work on the machine, but
side by side the checks of 918d283 (boundaries that touch, edges lost out of reach) doubled a blend's time. Now:
- the touch search looks only at faces with a new edge, steps over places that are too far by the way between two
  samples, gives up once nothing in the interval can be near enough, and does not refine at a common corner where the
  two edges plainly part;
- the search for lost edges tries the edge that ends at the same corner first.

Ratio to 4c166b9, geometric mean, the same cases in turn, least of three:
| | with the checks | now |
|---|---|---|
| fillet | 1.93 | 1.22 |
| fillet at inner edges | 1.97 | 1.13 |
| push a face | 1.72 | 1.08 |
| remove, shell, boolean | 0.87 to 1.04 | 0.91 to 0.98 |

Checked before the timing: 414 unit tests; 0 of 7293 cases with another result than before the speed-up; 4723 kept
modelling programs give the same solid byte for byte; a trial with all four drivers; the first 27 of 40 unseen cases in
WebAssembly pass and fail as natively. `machine.sh` waits for a quiet machine now instead of stopping.


### 2026-12-26: edits on foreign models that only OCCT could do

Of the 1686 kept user-like edits 261 went through with OCCT only. In 95 of them OCCT changed nothing, 47 of its results are
empty solids; 119 are left. Volumes below are compared with OCCT's; where they part, faces and edges of each solid were
integrated apart: what is right agrees with itself.

- **Removing faces by all cells. Kept** (`gfill.rs`; before, one cell behind or in front of all neighbours was tried): the neighbours'
  surfaces cut space into up to 16 cells at the gap, those that the solid lies beside on the right side are put on or cut off.
  27 of 206 kept removals are new, all valid. *Tried without limits: every gap closed, some absurdly* (a solid that grew
  92 times, one that lost 74 %, all "valid"). *Tried with "touch no other face": too strict*, ten right ones and eight
  solved before were lost. Kept is a limit by reach, by share of the solid and by the gap's size; of two ways the one
  that changes three times less, else refused. Four removals solved before are refused now (they changed 15 to 79 % of the
  solid; OCCT refuses all four). Nine of OCCT's are nonsense (the outer wall of a tube taken away) and stay refused.
- History 71.25.3 moved from "has to be refused" to the agreed ones: the bore closes now, volume as OCCT's to 7e-9.
- **A round that runs out** (`free.rs`, off: BZK_NO_FADE_END): the exact end was 1e-8 beside the polynomial that leads to it, so
  no fit next to it settled. The end is a node of the polynomial now. Three solved (7791, 7949, 9026), equal to 1e-7.
- **"Another part of the solid is near"** (off: BZK_NO_BLEND_PAST_END): points beyond an open end of the edge counted as perhaps
  inside the corner. All eight of this group solved, 1e-8 to 8e-6 from OCCT; the largest (807) is the import: both take away 12.91.
- **Slight turns** (`gfillet.rs::cut_general`, off: BZK_NO_BLEND_FLAT_CROSSING): two blends that meet at a turn of 0.1 to 6 degrees cross at an
  angle that goes to nothing at the side they share; the search for the crossing gave up below 1e-3. Four solved (5827 three times, 1906). They are 5e-5
  to 2e-4 from OCCT: ours agrees by faces and edges to 1e-9, OCCT's is 4 mm³ apart from itself in 5827. By formula, a straight edge and
  an arc at 0.29 degrees: ours 4e-11 off, OCCT 3e-6 (history `slight-turn`).
- **Rule unchanged:** a round ends where the edge turns by more than 0.08 degrees if it can end there. OCCT goes on up to about 5 degrees.
- Rounds whose last piece has more than two side edges are recognised (`gunround.rs`); no kept case needs it yet.
- *Tried and reverted:* 1e-3 instead of 1e-2 in `advances_from` for the chamfer of dev4 1636: then neighbouring blends do not meet.
- **OCCT's volume by faces** (BRepGProp, tight) is 0.06 off for our round of 7779, though it reports 1e-14; by the edges, by the
  parameter curves and by our own integration it is OCCT's volume to 1e-7. The bench asks the edges in such a case already.

Models whose own volume is not clear (`tools/unclear.py`, by OCCT alone, `results/unclear.json`): 42 of 506. On the unseen models
23 of the 33 cases that OCCT solves and bzk does not are such volumes, from 10 files; 4 the mesh check, 6 refusals.

Left of the 119, by reason: removals beside freeform faces and single pieces of tangent chains; blends in ones and twos
(a round larger than the cylinder it would end at, 3053).
- **A tilt of 25 s that OCCT does in 27 ms** (4541): where two solids share a plane, finely parted arcs were compared point by
  point, n² for arcs of 16 000 pieces. **Kept** (`gxsect.rs::lines_near`, halves whose boxes are apart are left out; shared pieces of one curve
  are told by the middles between both edges' ends): 1.06 s, and it is solved now, where before it ran out of time and was refused
  under load. Valid, faces and edges agree to 1e-7; OCCT's solid has a face with negative area.

**Regression** (against the kernel to measure): 7293 cases, 7 changed, none for the worse. 1480 kept user-like edits apart from the
removals: 20 new, all valid, three of them where OCCT fails too; none lost. 415 unit tests.

### The same edits on 60 fresh files (741 to 800)

353 steps: ours solves 281, native OCCT 245, none of ours invalid. By kind (ours / OCCT / only OCCT): one edge
rounded 76 / 72 / 0, several 28 / 23 / 0, chamfer 32 / 30 / 1, draft 32 / 25 / 0, push 37 / 24 / 1, bore 27 / 24 / 3,
shell 25 / 14 / 2, remove 24 / 33 / 11.

- **Removals only OCCT does: 3 of the 11 are real** (9311, 1191, 1904: freeform neighbours, or a file too unclean).
  In the other 8 OCCT says "ok" and hands the solid back as it was. Of the three bores two are of that kind.
- **Slow: 6963, a face pushed in, 12.9 s** (1.1 s before the removals by all cells). Two causes. (1) The
  overlay looked for the lowest places of the distance between a circle and a surface about the same axis: that
  distance is the same all round but for rounding, and each wave of the rounding was searched with 80 steps. Now
  a circle about (nearly) the axis is told clear at once by how much its distance can vary at most
  (`steady`, off: BZK_NO_STEADY_CIRCLE). Every boolean of turned parts gains by this. (2) Up to 14 cells were put
  on the whole solid one by one; now they are joined in pairs first, and a second way to close the gap is not
  tried on the solid when it changes more than three times as much as one that is good. 12.9 -> 1.9 s.
- Kept out: a bound of a spline's speed by its poles, so that far edges are told clear sooner: no gain here
  (it stays in, off: BZK_NO_SPLINE_SPEED; same results).
- First try of (2) counted a way that was only too large, untested, as found: two removals of the kept histories
  were lost (54.9.8, 98.22.7). Found by the comparison of all kept programs, put right.

**A round that is pulled** (5550: a round of 1.27 pulled by 0.21 made the whole block grow by 899 mm3 instead of about 1).
`Edit::Offset` takes along all faces that go over smoothly, as native OCCT's offset does; in the app that is not what
someone means who pulls a round. Bezier with OCCT refuses it mostly, or leaves a step. New `gedit::pull`, used by the adapter: a
round changes its radius until its middle has gone as far as it was pulled, with all that hang together and have the same
size, and the walls stay; pulled beyond its edge it is refused with the most it takes. The bench's `offsetFaces` is
unchanged. Tests: `round_pull.rs`, volumes by hand.

Tried on the last pull of all 523 kept edits that move faces, the new way against the old: 41 differ, 23 of them were refused
before; all solids valid and larger or smaller as they should be. Three faults of the first try showed there, all
refused now: a wall between two rounds that is used up (threads: 787, 2766, 6784, 7036, 8567) took the round with it
unnoticed; a round was put on another edge of the same two walls (7533); a change of volume with the wrong sign.
First built into `Edit::Offset` itself: three plates with round corners that agreed with OCCT were lost, so it is a function of its own.

**Regression**: 419 unit tests pass; 7293 cases: one differs, 307 with 12 holes, refused for time under load and solved by both kernels
alone (2.4 s); 1843 user-like edits: none lost, 8 removals give another solid, all valid; 4723 kept programs: none lost.

### Slow shells of foreign files

The slowest everyday operation: 3227 3.0 s, 7816 2.0, 5886 1.5, 3278 1.3 (OCCT 0.7 and 0.6 for the first two). All time went into
`gshell_hollow.rs`: every curve two walls may have in common was searched for crossings with every wall whose box
touches the curve's. (A profile under valgrind ran into the time budget of 20 s and showed only the start; use BZK_BUDGET_MS=0.)

| kept | 3227 | 7816 |
|---|---|---|
| zeros by chords instead of 100 halvings, first look at the whole curve, dips given up when they cannot reach zero (off: BZK_NO_QUICK_ZEROS) | 3.0 -> 2.3 | 2.0 -> 1.4 |
| only the pieces of a curve beside a wall's box are searched, ends of walls out of reach left out (off: BZK_NO_SHELL_REACH) | 1.9 | 1.4 |
| nearest kept face asked before anything else, and a bound by the whole line, circle or samples before the foot on an edge | 1.7 | 0.9 |

5886 is 0.63 s now, 4871 0.83 -> 0.54, many others about half. *Tried, no gain:* remembering points too near to a kept face
for later pairs of walls. 8181 (229 faces, OCCT fails) was refused after 20 s; after the first steps it ran on for more than
60 s, for a search over all pairs of points without a look at the time budget: now by cubes, with that look, and it is solved (17 s,
1240 faces, valid). **Check:** 324 kept shells of foreign files: none lost, 42 differ in bytes, volumes equal to 3e-11 (3278: 6e-8);
shell cases of the development sets: none lost, two new (2710, 3948); 419 unit tests.

### Pockets, bosses, splits and rows of edits on 60 fresh files (801 to 860)

A second kind of user-like test: a pocket and a boss, a boss flush with a face, splits, and rows of two or three edits.
Solved by ours / OCCT / only OCCT: boss 26 / 25 / 0, flush boss 25 / 25 / 1, pocket 26 / 25 / 0, split 26 / 24 / 0, split along a face
26 / 24 / 0, rows of two 41 / 25 / 2 of 57, rows of three 28 / 18 / 1 of 47. None of ours invalid. Where the volumes differ
(7745, 9459, 6185, 4184; pushes in 9818, 5232, 5383) inclusion and exclusion, or area times distance, agree with ours.

The four that only OCCT solved: in 6947 and in the push of 6286 OCCT's "valid" solid is empty. Left are a fillet round the
end of a knurled bar wider than its grooves (3043) and a chamfer in a hollow beside a free edge (6286).

**The flush boss (9856), kept.** A round boss stands on a small flat and reaches past its side, down into the ledge below, which goes
on behind the flat's plane. Two things were refused:
- the ledge's outer edges end at the flat's corner, on the contact plane and inside the boss's base: "touches the other surface".
  That corner is now an event of the section, once for all curves that start there (off: BZK_NO_CORNER_EVENT);
- the rim of the boss, in contact over part of its length, is crossed by the ledge where it runs clear: that piece is now
  cut at the crossing (off: BZK_NO_CUT_CONTACT).

Solved in 26 ms (refused after 350 before), all three operations add up to 1e-7. About one in 250 of the kept programs now takes the exact
way instead of the overlay; volumes equal to 1e-10. Test: `contact.rs`.

### 2026-12-26: a pulled face takes its rounds along

- **Found:** a flat face pulled beside a rounded hole offset everything that hangs together smoothly, so a plate
  2 mm thicker had a hole 2 mm narrower. The same with a side of a plate with round corners. `gedit::pull` (the app's
  way) now takes the rounds beside the face away, moves the face and puts the rounds on again; what lies behind them
  stays. `Edit::Offset`, which the bench measures against OCCT's offset, is unchanged. Off: `BZK_NO_ROUNDS_ALONG`.
- Rounds that lie on other rounds (the rim of a plate over its round corners) come back too; taken away in two turns,
  which made that case 4 ms instead of 115. Off: `BZK_NO_ROUNDS_OVER`.
- **523 pushes and bores on foreign files as pulls:** 54 differ from the offset. In 41 the pull gives a valid solid
  whose volume changes by about the pulled face alone, 7 of them refused as an offset; 13 refuse where the offset
  gives a solid (four: the faces around the gap do not close it; three: a blend is refused; three: the round would vanish;
  three others).
- **60 fresh files (861 to 920), boss, flush boss, pocket, two splits and rows of edits, 306 programs:** none of our
  results invalid. Only OCCT solves 4: 6757 (a blend past a side edge), 4512 (an edge turns round), both splits of 4253.
  The chamfer in 3943-8row2 (ours takes 0.29 off, OCCT 0.47) is no error: two arcs of the rim meet at a kink of 3.6
  degrees, OCCT goes on over it, ours ends there. Both solids are valid.
- **Tried and taken back:** letting a split pass when the solid was open by as much before it (4253, edges of the file
  off their faces). It solved both splits, but `split_balance` refuses exactly such a gap in a thin wall on purpose, so
  the check stays as it is and the two splits stay refused.
- **Full check of ce2b4df, 70f4275 and dc7fe9f together:** of 7293 cases 54 have another result, all of them shells; all 54
  pass (one newly, dev4/1126, 53 as before) and take 1/1.6 of the time. 421 unit tests, Bezier's suite 1912 of 1912, the
  adapter's own tests 131 of 131.
- **Points beside walls asked once** (`gfillet_cut/walls.rs`): a blend that runs under walls asked 72576 points against
  each of 16 pieces. Now against the whole blend first, the nearer of two only where the other is outside, and one hit
  of a kind is enough. 7952's fillet 3.0 -> 1.4 s with the same solid; before, it hit its limit of 3 s and was refused
  whenever the machine was busy. 2757 kept programs with blends: all the same. Off: `BZK_NO_PROBES_ONCE` (first part).
- **40 fresh files (801 to 840), single edits, 145 programs:** none of ours invalid, ours 124, OCCT 99. Seven solved by
  OCCT only by its own word: in two its solid is unchanged, in three it is empty; left are 6286 (three fillets that
  meet) and 4931 (a removal at an arc between planes). 6286's removal of one wall closes the whole opening, as meant:
  its walls go over into each other smoothly.

### 2026-12-26: walls with rounds are removed

- **Found:** the wall of a hole with a round rim could not be removed ("the faces around the gap do not meet"), nor that of
  a boss with a round foot or of a pocket with a round foot. OCCT leaves a dimple where the rim's torus runs to a point.
- `gedit::remove`: where nothing else closes the gap, the rounds beside the faces are taken off first and those come back
  whose walls are both left. A round that others run over (a corner of a pocket under its round foot) goes alone, the
  others are made again; a piece of a run without ends takes the whole run along. Off: `BZK_NO_REMOVE_WITH_ROUNDS`.
- Eight parts against the same part built without the feature: equal to 1e-9 or better (`tests/round_pull.rs`).
- **1695 kept edits, before and after:** 27 refused ones give a valid solid now, none lost. One push (485, as an
  offset, not as the app pulls) now offsets the whole smooth chain as OCCT does, within 1e-4 of its volume. Four of the 27 have OCCT's volume; in most others OCCT returns the solid
  unchanged. The largest changes were looked at one by one: whole recesses, bosses and holes that close.
- Slow with many faces: 1 to 3 s in four of the 27, as all other ways are tried first.

### 2026-12-26: 30 further fresh files (921 to 950, 180 edits), and pulls after the removal change

- All 422 unit tests pass with the removal change. 916 kept pushes as the app pulls: one more solved, all others the same.
- Bosses, pockets, rows of features and splits on files not used before: 141 of 180 ours, 128 OCCT; only OCCT: 5 (one of them our invalid one).
- One result of ours counts as invalid (3638, split at the level of a face). Its section has the arcs, corners and area of
  OCCT's; at a corner where two arcs cross at a small angle the corner lies about 5e-7 off their crossing and the
  written tolerance is 2.3e-7. With a tolerance of 9e-7 the solid is valid. Left as it is: counted as invalid.
- 7626 and 3638, boss flush with a face, and two splits of 7626: refused, as edges lie up to 7.5e-3 and 2.3e-4 off their
  faces there. That needs a tolerance for each corner in the overlay, not one for all.

### 2026-12-26: a smooth chain of walls always leans together

- **Found:** a draft of one wall of a plate with round corners leaned all walls (as OCCT does), but only the picked one
  where the plate also had a round rim. With all four walls picked the corners were made again with a constant radius
  instead of leaning along.
- `gedit::with_neighbours`: with rounds to be made again, the walls along the pull that go over smoothly into the picked
  ones come along; only where that fails the picked ones alone. Off: `BZK_NO_WALL_CHAIN`.
- Plate and pocket: the same solid as drafting first and making the rim or foot round afterwards, to all digits
  (`a_smooth_chain_of_walls_leans_together`). 313 kept drafts: 2 more solved, none lost, one other (its chain leans now).

### 2026-12-26: refusals of foreign files counted again

- 333 edits that one of the builds so far refused and OCCT called good, with the newest kernel: 95 are solved, all valid.
  In 141 OCCT's solid is empty, unchanged or not valid. **97 are real gaps**: 40 blends, 44 face edits, 13 shells, splits
  and booleans, spread over some 40 reasons. No reason stands out: a long tail, nearly each file with its own.

### 2026-12-26: unseen models with the kernel of fd9a55e and the faster walls (totals only)

- 1700 cases: 1424 of the 1457 that OCCT solves (97.7 %), 181 of the 243 it fails on, 41 counted wrong, 54 refused.
  Before (kernel released for measuring): 1424, 181, 40, 55. One removal went from refused to counted wrong. Not looked
  at; the check of a removed round expects just that round to go, a removal that takes others along counts as wrong.
- The removals with rounds and the leaning chains came later and are not in these numbers.
- 423 unit tests pass with both.

### 2026-12-26: full check of 07afdc8 (removals with rounds, leaning chains)

0 of 7293 cases differ, 423 unit tests, Bezier's suite 1912/1912, adapter 131/131.

### 2026-12-26: a pulled wall took the face behind its round rim along (a wrong solid)

- **Found** with everyday parts against direct builds: a slot with a round rim, one wall pulled 2 wider: the whole plate
  got 2 thinner (10116 for 13462). Valid, so no check saw it. `pull` fell back to moving all that hangs together
  smoothly, and over a round rim that is the top face as well. In kept histories: a pull by 1 made 13874 of 7413 (7753
  now). Pulls only; the bench's offsets are not touched by this.
- `gedit::pull` now: the walls all round a slot (`ring`: each goes over smoothly into one at either side, some turn by
  half) move together with their rim rounds made again; else what hangs together smoothly comes along only where it is one
  row of walls with one direction. Off: `BZK_NO_RING`. Removing one wall of such a slot closes it.
- Faces that a push goes past are taken off first (a hole made wider than its chamfer): `swallowed`, off
  `BZK_NO_SWALLOWED`.
- Slots with one or two round rims, chamfered slots and holes: equal to the parts built that way to 1e-9
  (`a_slot_with_a_round_rim_gets_wider`).
- Some pulls of a small round that cannot take the new radius are refused now, where the whole body moved before.
- **Open:** an L of two boxes with its inner corner round, opened at one half of its top (two faces in one plane): shell
  refused. OCCT refuses it too; the other half and both halves work.

### 2026-12-26: steps that end exactly at something, and rounds in layers

Idea: people snap to what is there, so a step often ends exactly at a face, an edge or the next pocket. A list of
such steps with volumes worked out by hand, or of the same part built directly, shows what is refused or wrong.

- **Blends exactly as large as what is beside them** (a step rounded by its full height, a boss as high as its round,
  a pocket as deep): all 14 cases solved and right; OCCT solves 2 of them. A block's piece that lies nowhere under a
  wall is no reason to refuse when at most one of its pieces is in the solid at all.
- **Pulled until flush**: a boss side to the plate's side, a rib to the next rib, a pocket to the next pocket or past
  its wall, two sides at once. Where welding finds a face touching itself all along, the moved flat faces are done by
  blocks put on or cut off, checked by volume. A round at the foot of a wall that then lies flush goes with the foot.
- **A wall between round corners** moves alone; before, all walls round the outline came along because they hang
  together smoothly. Picked rounds (the end of a slot) still take the whole row along.
- **Rounds in layers**: rounds beside a pulled face used to be taken away together and put back by size. Now the run on
  which no other lies goes first and comes back last, and rounds of the same size that meet at a corner go together.
  Pulled sides of 240 random blocks with one or two sets of rounds, against the same block built that way: exactly equal
  166 -> 199, refused 48 -> 13, clearly another volume 14 -> 0 (16 differ by under 1 % of the change: a corner of three
  rounds of two sizes looks a little different depending on which was made first, and the shape does not say). On 240
  fresh ones: 201 equal, 11 nearly, 9 refused, none wrong, 19 not built in the first place.
- Not kept: refusing to leave a step where a flat face goes over smoothly into one that stays. It avoided a groove in one
  case, which the layers now avoid as well, but lost 40 of 916 kept pulls.
- Checked the same way without finding anything wrong: 35 booleans, drafts, shells and splits that touch or end exactly
  somewhere; volumes equal to OCCT's wherever that has a valid result.
- Open: blocks with eight or more round edges in two layers whose corners have three sizes of pieces; pocket walls whose
  round corners end on a chamfered floor (model 1323).

### 2026-12-26: walls of one sketch in each other, rings about an axis

Idea: the same list of exact positions for what comes from sketches: the same outline extruded to other heights, a pocket
made deeper, a plug put back in its hole, a body cut in two and fused again.

- **Found:** with lines and arcs all of it worked; with a spline in the outline 14 of 18 steps were refused ("degenerate
  mesh contact"), all solved by OCCT. Two spline walls counted as one surface only when written digit by digit alike.
- **Same outline:** walls straight in one direction are one surface when their outlines, seen in that direction, have the
  same poles, or are ellipses alike, or are parts of one spline cut in different places.
- **Neighbours on one smooth outline** touch along their common edge, which no tracing finds. Walls in one direction
  now meet by their outlines (crossings and touches become rulings), a plane across one takes the outline itself, and
  the halves of a tube count as meeting along their edges only if they are clear of each other everywhere else.
- **Result:** seven outlines (stadium, lens, corners, smooth, eight pieces, tangent to lines, ellipse) by nine steps, and a
  vase, a loft and a pipe by seven: 84 of 84 solved with OCCT's volumes; most of them 3 to 20 times faster, the vase about the same.
- **Rings:** a torus against a cylinder, cone, sphere or torus about the same axis went to the slow way where a seam
  fell on it. Their circles are now taken directly: fusing a ring with its shaft 227 ms -> 4 ms (OCCT 43 ms).
- Looked at and left: tapers whose walls run together into a ridge or a point, and turns of an outline that touches
  the axis in one point; OCCT refuses the first as well, the second is no manifold.

### 2026-12-26: hollowing what comes from sketches with ellipses and splines

Idea: the sketch outlines of the last entry once more, now hollowed, opened at the top, the bottom or with a pocket
inside. Volumes by hand from the outline's area A and length L (at the distance r inside: A - L r + pi r^2).

- **Found:** an ellipse opened at the top, blocks hollowed round an elliptic, an oval or a smoothly bent pocket, and an
  outline whose tightest bend is hardly wider than the wall were all refused. OCCT gives a solid for them, but for walls
  over an ellipse with a wrong volume by its own integration (688.54 for 721.0965, 7004.2 for 7013.056).
- **Causes, each its own:** a moved edge was held against its chord instead of the old edge's direction; the second
  parameter curve of a seam got lost; the search for the nearest point ran past the end of an edge; the pipe round half
  an ellipse also spoke for the other half; outlines with six digits are smooth only up to 7e-6 at their joints.
- **Result:** ellipse 721.0965412, oval 802.4930, pockets 7013.0563, 7021.6467 and 7081.9388, the tight bend 948.57615
  (948.57618 by hand), an ellipse with a rounded rim from below 372.4956: all as worked out. 15 to 170 ms.
- A first version ended every pipe where its edge ends. That lost a shell of a foreign model (4539) whose curve has to go
  on past an opened face; now only where another edge of the same closed curve takes over.
- **The rim of a pocket that is no circle** took 3.2 s to round: no run goes round a whole closed edge, and everything
  else was tried first until its time ran out. Such edges are now divided first: 25 to 45 ms (OCCT 30 ms).
- Fillets, chamfers, bosses, pockets and shells on five such outlines, 35 steps: all solved and as OCCT where it
  has a result. Tapering a wall over a spline or an ellipse stays refused, as in OCCT.

### 2026-12-26: bottles, vases, bowls: shells made in the half-plane

Idea: a body whose faces all go all the way round one axis is an outline turned. Its shell is that outline moved
inwards, cut at its crossings, closed with what stays outside and turned again (gshell_turned.rs): two dimensions
instead of three, and nothing to trim in space.

- **Found:** every shell of a bottle, most of a vase, all closed hollows and every one opened beside a rounded rim were
  refused; OCCT solves the first two.
- **Now:** 33 of 37 such shells (vase, bottle, bowl, cone, funnel, ring, groove, torus, rounded cups and feet) are solved,
  0.5 to 20 ms against OCCT's 1 to 215 ms. The other four: two openings that leave two loose walls (OCCT fails too),
  one outline that was not closed, and a wall that is given back to the older way, which solves it.
- **Volumes:** cones, rings, torus, rounded cup and a dish on a narrow foot are as worked out by hand. The vase opened
  below is 2128.1003471 by integrating the moved outline on its own; ours 2128.1003638, OCCT's 2128.0998405. OCCT leaves
  closed hollows with the hollow added, not taken away, and opened a stack with a rounded rim (60.4.3) in its top disc
  only; ours goes all the way down.
- **Mistakes on the way, both found by the checks:** the expected volume took a spline of many spans for one, so right
  vases were thrown away; a face turned into a torus had its normal turned but not its boundary, which gave an invalid
  solid. The volume and the closure are now checked after that step too.
- The rim between a flat face and a wall of free form turned about the same axis is now one torus or one cone; it was
  three fitted pieces.
- **Square to circle:** the round rim of such a loft was refused. Its walls go over smoothly at the rim's corners and part
  below, so the two balls beside a corner are not the same: the blends now meet in a crease there. One picked arc stands for
  the whole rim. 4693.6271 for OCCT's 4693.6277 (radius 0.6), 85 ms against 112; chamfer 9 ms against 540.
- Refused then, by OCCT too: that loft opened at its round end. Solved in the next entry.

### 2026-12-26: transition ducts and adapters hollowed; rounded rims that are opened

Cases: lofts from a square, rectangle, hexagon, triangle or octagon to a circle, walls 0.5/1/2, heights 6 and 20,
opened at the round end, the flat end or both; 15 small projects around a block, a duct and a pipe.
- **At the round end** the moved walls have one normal where their crease passes the rim and part again above it, so the
  crease could not be followed there. Places where both walls touch are left out when the crease is fitted, and at an
  end the direction comes from the places beside it. Free walls are made longer first where a crease runs off them
  (`BZK_NO_SHELL_TOUCH`, `BZK_NO_SHELL_LONG`).
- **An edge that is smooth only in its middle** was taken for smooth. It is judged at three places now where a free face
  takes part.
- **Rim rounded, then opened on that side:** the wall's end under the round is built along an edge of any kind of a flat
  face, not only lines and arcs (`BZK_NO_SHELL_RIBBON_FREE`). A pipe along a straight spline gives the cylinder's
  222.125919 to 1e-11.
- **Checked:** volumes of the square-to-circle ducts against an integration of the moved walls section by section:
  equal to 1e-9. All 15 projects are solved and valid; OCCT fails or cannot pick in 6. Ellipse to circle: 1409.8965,
  confirmed by the integration; OCCT's 1393.23 is 1.2 % off.
- **2772 kept shells, pushes and drafts:** none lost, 6 newly solved. Eight pushes on foreign models changed their volume:
  the smooth neighbours now come along (as meant, and as OCCT does it), where only the picked face moved before
  because the chain had failed. OCCT's own bodies there are empty or invalid but for 302 (equal volume), so the volume
  was followed over seven steps of the distance: smooth, and it starts at the untouched body.
- Still refused: a 42 x 22 rectangle to a circle within a height of 6 with walls of 2; a round of 0.6 on a pipe
  opened with a wall of 1 (the round's own offset folds).

### 2026-12-26: boxes hollowed round letters cut through them; a lost round mended

- **Letters.** 78 single letters (DejaVu Sans, Serif Bold; 12 high) cut through a box, which is then hollowed from below with
  walls of 1: before nearly all refused, now 71 solved. Every volume agrees with a plane computation of its own (outline
  moved out by 1 with a polygon clipper, times the height) to 2.5e-7, which is that computation's accuracy.
  What it took: sides of extrusions that bend tighter than the wall is thick are divided where the moved wall turns back,
  the part that runs backwards has no wall, and each part keeps only its stretch of the profile; two upright walls
  meet in upright lines found on their profiles, level planes cut them in the profile itself (nothing is traced);
  where a wall ends at an edge is told by the moved edge, as the foot is not known well enough close to the turn;
  two kept walls that hardly turn at a convex edge no longer count as going on beyond it.
  Without the pre-check for such pairs 3 to 6 times as fast (S in serifs 5.2 -> 1.1 s).
- **Not solved:** sans J R s &, serif & j t. Letters engraved or raised (a floor within the wall): 39 of 78; text engraved
  before hollowing is refused for nearly all words. OCCT solves some of those but leaves 0.2 of wall where 1 is asked.
- **dev4/00001500, fillet:** refused since 858468d: the whole round rim was taken along and then failed the test for
  changes far away. That way is now taken only where it passes the test. Same volume as before (8684.0450).
- Checks: 48 tests of the parts touched. Old against new over the kept shell, edit and draft programs: all 2772 compared,
  none lost, two more solved (u00004134-4shell, u00006819-4shell). The full check is still to come.
- 1390333, the full check: 454 unit tests; 7293 cases, the one above lost, dev3/00003886 and dev2/00002928 shells won;
  Bezier's suite 1911 of 1912 (one time limit under load, passes alone), adapter 131 of 131.

### 2026-12-26: what is behind the results counted wrong

Development sets, 7293 cases, 135 counted wrong. **122 of them are on 31 models whose STEP files have edges up to 0.004
off their faces** (splits, meshes, round trips and booleans of the same model all count). For these the reference, OCCT's
import, is not one number: integrated over its faces and along its edges the same body gives volumes 1e-7 to 3e-3 apart,
and 5 to 33 of its edge uses lie beyond their tolerance. Our import lays the edges on the faces (no use beyond its tolerance
in the five looked at) and both ways agree to 1e-8 or better on 21 of the 31. Exceptions: 1190 and 2934, where the two ways are 8e-4 and
2e-4 apart for both kernels (not looked into). Nothing in the check was changed; the cases still count as wrong.
Left are 13 cases: abc 2, 163, 785, 2920, ftc_10, dev2 2834, 3052, 3955, dev3 152, 682, dev4 1269, 1589, 3226; with OCCT right
in three (3052, 3226, ftc_10).

The 13 left, one by one: none can be pinned on the kernel. 3052 and 2920: the shells are the same as OCCT's, number for number;
BRepCheck's classifier says a void lies outside though all its sampled points lie inside (OCCT's own 2920 fails on it too).
163 chamfer-in, 1269 pocket: OCCT's volume (3e-10 and 2e-12 apart); 163 leaves the range since the whole chain is chamfered.
3226, 3955, ftc_10: valid, volumes 1e-8, 7e-8 and 1.5e-6 from OCCT's; the check mesh folds on slivers. 2, 785, 152, 682: slivers as well,
noted before (785: OCCT leaves 1.4 of the 298.6 volume). 2834: edges off their faces. 1589: the case's own pick is
ambiguous, no kernel is asked. They stay counted as wrong.

**What OCCT solves and we refuse** (development sets): 17 of 7293 cases, of which 1584 shell is none (OCCT returns the body as it was).
Six are blends along rims whose faces go over into each other not quite smoothly (gaps at the joint: 4e-5 in 88, 1e-4 in 4146, 6e-4 in
2238, 4e-3 in 2692, 2e-2 in 2444). Tried on 88: a joint may miss by 1e-4 of the blend's size, or by the edge's own tolerance.
Not kept: the latter is 1e-7 there, and with the former the changed face's boundary crosses itself. It needs a real mitre there.

### 2026-12-26: all development cases with the kernel of c53cea0

455 unit tests pass. 7293 cases against the run of 24.12.: **none lost, 34 won**; 140 counted wrong (135), 124 of them on the 31 unclean
models. Of OCCT's cases 17 are refused (19 before). Five cases refused before now go through and are counted wrong:
- splits of 4211, 785 and 1589: the files' edges are 1.4e-3, 4e-4 and 1.3e-3 off their faces (tolerances of our import; OCCT's import gives
  9e-4, 2e-4, 3e-4). The boolean the split goes through puts them on the exact section of the two faces (tolerances of the halves at most 7e-6), which moves
  the volume by 1.3e-6, 1.7e-6 and 5.3e-6 of the body's. Seen on 1589 and 4211: even faces the cut never touches change their area. The
  halves fit their surfaces better than the body did; the check compares with the body as read. Its limit stays as it is.
- fillet and chamfer of 1486: 5e-7 and 5e-7 of the volume outside the range; the case's display mesh misses OCCT's import by as much (1e-6).
- Unseen models (totals only): 1424 of OCCT's 1457 (as before 07afdc8), 184 of its 243 failures (181), 41 of 1700 counted wrong (41), 51 refused (54).
  Behind OCCT there: split 168 of 180, mesh 84 of 95, step 87 of 93. Bezier's suite 1912 of 1912, the adapter's 131 of 131.
- WebAssembly (warm, SIMD, LTO), all 7293 development cases: the same verdict as native in every one.
- Browser suite with bzk alone (554 tests, two at a time): 541 passed, 2 skipped, 11 failed. The 11 again, one at a time, on both kernels:
  - rectangle length and Tab, datum line, closed spline: pass alone with bzk.
  - backup with a hole, Shift-click in Items, four artboards: fail with OCCT too.
  - OBJ mesh, Escape in a dimension: failed once more with bzk alone, then passed three of three; OCCT passed its one run
    (the OBJ one failed with OCCT in an earlier session).
  - renaming a body and undoing it: unsteady with both, 8 of 10 with bzk and 8 of 10 with OCCT.
  - **leaving a project while a model loads (two tests, `import-leave.spec.ts`): fail with bzk every time, pass with OCCT.** The test's
    file, 700 boxes, is read in 0.12 s natively, so nothing is loading any more when the question is answered. With 2700 boxes both pass,
    two of two. The spec already takes 2800 for WebKit for the same reason; Bezier's copy needs the larger file with bzk.
