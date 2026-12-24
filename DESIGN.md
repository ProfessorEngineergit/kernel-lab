# Design: bzk, a solid modelling kernel for Bezier

Status: first sketch, written before the kernel. Everything here is a bet to be tested against
`bench/`; where a bet fails, `results.md` says so and this file changes.

## What we are up against

OCCT is the open baseline. Where it breaks (our first run, `results.md`): fillets that consume a
face, shells thicker than a fillet, seam edges that split faces for no geometric reason, many
small failures on imported models. Where it is slow: a box-minus-cylinder takes ~3 ms in its
WebAssembly build, a 12-hole plate ~19 ms, a two-box union ~5 ms. Those are the operations a
parametric rebuild repeats hundreds of times.

The root causes, as far as the public record and our own runs show:

1. **Tolerance-driven decisions.** OCCT decides "is this point on that face" with per-entity
   tolerances that grow as operations chain. Two decisions about the same configuration, made in
   different places with different tolerances, can disagree, and the topology built from them is
   then inconsistent. Most boolean and fillet failures we see trace back to this.
2. **Everything is general.** Planes and cylinders go through the same surface-surface
   intersection machinery as freeform NURBS, with iterative solvers and approximations, though
   most faces in mechanical parts are planes, cylinders, cones, spheres and tori with closed-form
   intersections.
3. **Data structures built for a 1990s CPU**: pointer-heavy handles, reference counting, virtual
   dispatch, and no plan for threads or for WebAssembly.

## The thesis

> Make every *combinatorial* decision exactly, make *geometry* fast, and specialise for the
> surfaces mechanical parts are made of.

### 1. Exact decisions, approximate constructions

Every branch the topology depends on (which side of a plane a point lies, whether two edges
cross, the order of points along a line, whether two planes coincide) is a **predicate**: the
sign of a polynomial in the input numbers. Inputs are f64. A predicate is evaluated:

1. with interval arithmetic in f64 (outward-rounded): almost always the interval excludes zero
   and we are done in a few nanoseconds;
2. otherwise exactly, with dyadic big integers (every f64 is m·2^e, so sums and products of
   f64s are exact integers times a power of two; no division is ever needed because points are
   kept in homogeneous form).

Points created by operations are never rounded for decisions. A vertex where three planes meet is
stored as *those three planes* (and a cached f64 position for output). An intersection of an edge
with a face is computed once and referred to by every face that needs it. A decision made in one
place therefore cannot disagree with the same decision made elsewhere: there is only one answer.
This is the plane-based geometry of Campen & Kobbelt (2010) and Trettner et al. (EMBER, 2022),
and the indirect predicates of Attene (2020) and Cherchi et al. (2020), carried into a B-rep.

Constructed geometry (an f64 vertex position, a fillet surface, a mesh) can be approximate;
that is fine as long as no decision is taken from it.

**There is no tolerance in the core.** Coincidence is exact: two planes coincide when their
equations are proportional. Bezier builds coplanar faces by construction (a sketch on a face, an
extrude up to a face), so they coincide exactly and the boolean sees it. Inexact data (STEP
imports with gaps) is healed *once*, at import, into an exact model; inside the kernel nothing
grows.

### 2. Specialise for the surfaces that matter

Surface kinds, in the order we implement them: plane, cylinder, cone, sphere, torus, then
B-spline. Intersections between the analytic kinds have closed forms (lines, circles, ellipses,
and for cylinder/cylinder and the like, curves we can represent exactly as the pair of surfaces
plus a certified approximation). The general SSI (marching with certified step control, then a
B-spline fit) is the fallback, not the default.

Predicates on quadrics are polynomials too (higher degree); the same interval-then-exact engine
evaluates them. Points on curved intersections are algebraic, not rational; for those we isolate
roots with intervals and fall back to exact root isolation (Sturm/Descartes) only in the rare
ambiguous case. This is where the design is least proven; see Risks.

### 3. Booleans: sections, arrangements, propagation

For A op B:

1. **Pairs.** A bounding-volume hierarchy over faces gives candidate (face of A, face of B) pairs.
2. **Sections.** For each pair, the intersection of the two surfaces clipped to the *other* face
   gives section segments on each face. Each segment knows its supporting surface.
3. **Arrangement per face.** In each face, the face boundary, the section segments and the
   outlines of exactly coplanar faces of the other solid form a 2D arrangement, built with exact
   predicates. Every crossing of two segments in face f is the meeting point of f with the two
   supporting surfaces: for planes, exactly the three-plane point, so the same point is found from
   every face that sees it.
4. **Classification.** Regions next to a section know locally, exactly, which side is inside
   the other solid (from the other solid's faces at that section, including its edge wedges).
   The rest inherits across uncut edges; a whole untouched shell gets one exact ray test.
5. **Assembly.** Each input face keeps the union of its kept regions; edges are matched by exact
   vertex identity; vertices where only two faces meet are dropped.

Degenerate configurations (coplanar faces, touching edges and vertices, slivers) are not
perturbed away; they are decided exactly and handled by the same arrangement, which is why
"two boxes sharing a face" or "a pocket flush with the top" are ordinary cases, not special ones.

Work is per face and per face pair: it parallelises without locks, natively with threads and in
WebAssembly with workers on a shared memory.

### 4. Topology and history

- Arena storage (struct of arrays, u32 indices): faces, loops, half-edges, vertices,
  surfaces, curves. No pointers, no reference counts; a solid is a value that can be shared
  between versions (structural sharing) so history and undo are cheap.
- Every face carries the id of the input face it came from. Evolution data (modified,
  generated, deleted, unchanged) falls out of the operation directly instead of being
  reconstructed by hashing afterwards, which costs OCCT-based Bezier a noticeable part of each
  rebuild.
- Rebuilding a feature history after a small change: operations are pure functions of their
  inputs, so a content hash of (operation, inputs) memoises them. The bench times rebuilds both
  with and without this cache and reports them separately, never mixed.

### 5. Fillets and chamfers

Rolling-ball fillets with closed forms where they exist: plane/plane gives a cylinder,
plane/cylinder (axis normal to the plane) a torus, cylinder/cylinder coaxial a torus. Corners
where three or more fillets meet get setback patches; fillets that consume a face are handled by
letting the ball's contact curves run into the neighbouring face (the case OCCT refuses in
`fillet/eats-top-face`). Variable and freeform cases fall back to marching contact curves and a
B-spline fit. Chamfers are the same machinery with a ruled surface.

### 6. Meshing for display

Per face: boundary edges are discretised once and shared, so the mesh is watertight by
construction; the face interior is a constrained Delaunay triangulation in its parameter space,
refined to the requested deflection. Planar faces need no refinement. Faces are independent, so
meshing runs on all threads, and the output is the flat typed arrays Bezier's `Mesh` wants.

### 7. Language, threads, WebAssembly

Rust: no garbage collector, compiles to small wasm32 with SIMD, safe concurrency, and the
ecosystem has what we need (pure-Rust big integers: `num-bigint`, MIT/Apache-2.0). The kernel
core has no I/O and no global state; a thin C ABI serves both the wasm build and native callers.
Threads natively through a work-stealing pool; in the browser through Web Workers over a
SharedArrayBuffer where the page is cross-origin isolated, single-threaded otherwise.

### 8. Living next to OCCT

Bezier keeps OCCT for everything bzk does not cover yet. The bridge is a shape exchange in OCCT's
BREP text format (bzk writes it already, the bench uses it) and later a direct in-memory
conversion. An operation bzk cannot do with certainty, it refuses with a reason; the caller then
asks OCCT. Refusing is always allowed; returning a wrong solid never is.

## How we measure

`bench/` runs every operation on every corpus model through each driver (OCCT wasm, OCCT native,
bzk wasm, bzk native) and judges all results with one checker, independent of the kernel that
produced them: number of solids, BRepCheck, exact volume/area/face count against analytic answers
for constructed cases, ray-cast reference volumes for booleans on corpus models, and a
tessellation-based check for closedness, manifoldness, orientation, self-intersection and genus.
Speed is the median time of the operation itself; we report the geometric mean of the speedup per
category, only over cases both kernels get right.

## Risks

- **Curved exactness.** Exact predicates on planes are cheap and well understood. On quadrics,
  intersection points are algebraic of degree up to 4; certified evaluation is harder and slower.
  If the exact fallback fires often on curved cases, speed suffers. Mitigation: closed forms per
  surface pair; exact fallback rare by construction; measure how often it fires.
- **Degenerate vertices after rotation.** A rotated plane is rounded. Four planes that met in
  one point may no longer do so, which changes the exact topology. Our first answer is to detect
  it exactly and repair locally; if this proves common, we keep rigid transforms symbolic
  (shape + exact transform) until an operation needs coordinates.
- **Fillets.** The hardest part of any kernel, and where OCCT fails most. Our analytic fast
  paths cover the common cases; the general case will take long.
- **Import.** Real STEP files carry gaps and overlaps up to 1e-3 or more. Healing them into an
  exact model is a project of its own; until it is done, imported models go to OCCT.
- **Scope.** A kernel is decades of work. The plan is to own the operations Bezier runs most
  (extrude, booleans, holes, fillets on prismatic parts, meshing) and to be measurably better at
  those, with OCCT behind for the rest.

## Order of work

1. Harness, corpus, OCCT baselines (done in session 1).
2. Exact predicate engine; polyhedral B-rep; extrude of line profiles; booleans with exact
   coplanar handling; split; transforms; mass properties; meshing; BREP output; wasm build.
   Measure against OCCT on planar cases.
3. Cylinders and circles: extrude of arc/circle profiles, plane/cylinder and coaxial
   cylinder intersections. Holes and bosses: most of Bezier's booleans.
4. Fillets and chamfers on plane/plane and plane/cylinder edges.
5. Cones, spheres, tori, revolve; general SSI fallback; STEP import with healing.

## What the first prototypes taught (2026-12-06)

The measured path so far (results.md) favours **section-domain kernels**: represent a solid in a
lower-dimensional domain where the operation is a 2D boolean, and build the exact B-rep from it.

- *Prisms* (`prism.rs`): slabs × 2D regions of lines and arcs. Booleans on a shared axis, splits,
  fillets/chamfers of axis edges, shells with an open cap, face offsets and removals are all 2D.
- *Solids of revolution* (`lathe.rs`): a region in (r, h). Coaxial booleans and fillets of
  circular edges are 2D; every face is a parameter rectangle, so parameter curves are exact.
- *2D booleans with exact arcs* (`geom2.rs`): topology from a robust polygon overlay of fixed
  N-gons, exact geometry rebuilt from the carriers (lines/circles) of each output edge. The
  pattern generalises: any curve with exact evaluation can be a carrier, vertices are carrier
  intersections refined from the overlay's approximate point.

Why it is fast: no surface-surface intersection, no tolerance-driven face splitting, few
allocations; the work is a handful of 2D overlays plus B-rep assembly. It covers much of what a
parametric history of sketch-extrude-pocket-hole-fillet produces along one or two axes, which is
where Bezier spends most rebuild time.

What it does not cover, and the plan:

1. *Local turned features on prisms* (countersinks, hole-edge chamfers, boss-root fillets): split
   the solid at a cylinder of radius R around the feature axis; prism outside, revolution inside;
   glue by dropping the shared interface faces and merging coplanar neighbours in the B-rep.
2. *Booleans across axes and of general (imported) solids*: the per-face approach of prototype 1
   lifted to curved faces. For each face of A, B's trace on A's surface is computed in A's
   parameter space (plane–cylinder traces are lines/ellipses or sinusoids in (u, v); others are
   marched curves), overlaid in 2D with carrier reconstruction, kept or dropped by the same
   coplanar-shift rules, then assembled. Exact predicates decide containment and ordering;
   carriers keep geometry exact where closed forms exist, B-spline fits elsewhere.
3. *STEP import/export* into this B-rep (planes, quadrics, tori, B-splines), so the corpus runs
   through bzk rather than through the OCCT fallback.

Until (2) and (3) exist, the corpus runs on OCCT in the hybrid drivers, and speedups there are 1x.

## Booleans on general B-reps: topology from a mesh, geometry exact (2026-12-06)

OCCT's general fuse computes every interference (vertex/edge/face against vertex/edge/face) with
tolerances, then splits and classifies. Most of its time and most of its failures sit in deciding
*topology* with floating-point geometry: which curves meet where, which pieces connect. The plan
here separates the two questions.

1. **Topology from the display meshes, decided exactly.** Both solids are tessellated (watertight,
   shared vertices along edges, every triangle tagged with its face, every mesh edge on a B-rep
   edge tagged with that edge). Crossings of mesh edges of one solid with triangles of the other
   are decided with exact orientation predicates (Shewchuk's adaptive orient3d, `robust` crate).
   Every crossing point is shared by exactly two triangle pairs, so the crossings chain into
   closed loops by construction: no gaps, no dangling ends, whatever the geometry does. An exact
   zero (a mesh vertex exactly on the other mesh) is reported as unsupported rather than guessed.
2. **Labels give the B-rep events.** A loop point where a mesh edge lying on B-rep edge e of A
   crosses face g of B is an edge-face event: an exact vertex there (Newton on curve(t) = S(u,v)).
   Between two events a loop runs on one face pair (f, g): an exact intersection edge. Its points
   are the mesh points refined onto both surfaces (4x4 Newton: S_f = S_g plus a plane across the
   tangent), joined by cubic Hermite pieces refined until the curve stays within tolerance of both
   surfaces, with parameter curves on both faces.
3. **Classification is local.** At an edge-face event the edge's direction against the face's
   outward normal says which side of the event is inside; edges and faces without events take
   the state of their neighbours, and only components without any event need a point-in-solid
   test (ray parity on the other mesh).
4. **Faces are rebuilt in their own parameter space.** Kept pieces of the old wires and the new
   intersection edges, oriented by the kept side (direction ±(n_g × n_f)), chain at shared
   vertices (matching parameter positions at seams); outer loops and holes are sorted by signed
   area. Surfaces never change, so faces keep their exact geometry.

Why it can be fast: the expensive, fragile part of a boolean (finding and connecting all
intersection branches) becomes integer-exact work on triangles, which is cheap and cannot
disagree with itself; floating-point geometry is only ever asked to refine something whose
topology is already known.

Risks, written down before trying: the mesh may miss an intersection smaller than its
deflection (two surfaces that barely touch) or see one too many near tangency; coincident faces
(same surface, overlapping) give exact zeros; edges of A and B that cross each other exactly
need merged events. The kernel detects these (exact zero, Newton failing to converge, a refined
curve leaving its mesh loop by more than the deflection, a non-manifold result) and answers
"unsupported", so the hybrid driver hands the case to OCCT. Coincident faces and edge-edge
events are the next step after the generic case works.

## Exact section before the mesh (2026-12-11)

The mesh front end spends most of a boolean's time meshing both solids finely enough that the
crossings chain correctly. For the faces that dominate mechanical parts (planes, cylinders,
cones, spheres, tori) the section can be found without any mesh. `gxsect.rs` tries that first;
the mesh path stays as the fallback.

1. **Face pairs** whose boxes overlap; every face must be analytic.
2. **Curves of each pair in closed form** where one exists: plane-plane line, plane-cylinder
   circle/lines/ellipse, plane-sphere circle, plane across the axis of a cone or torus, sphere-
   sphere, parallel cylinders, coaxial surfaces of revolution. Each curve is checked on both
   implicit equations.
3. **General pairs of a ruled surface (cylinder, cone) and a quadric**: along each ruling the
   quadric is a quadratic in the ruling parameter, so the section is the two root branches over
   u, with turning points where the discriminant changes sign (bisection). Branches are sampled
   to a spacing bound, clipped to the face's v range at exact exit points, and every sample is on
   both surfaces. Pairs where the leading coefficient changes sign (a ruling parallel to an
   asymptote) or the discriminant nearly touches zero are refused.
4. **Events**: roots of the other surface's implicit function along each edge (sampling, sign
   changes, bisection; a touching minimum or an end on the surface refuses), kept if inside the
   other face (classification against the face's boundary polygon in parameter space, refused
   within a margin of the boundary).
5. **Arcs**: each event belongs to exactly one curve; between consecutive events the piece is
   kept if its middle is inside both faces; every crossing must bound as many pieces as its edge
   has uses in the face (a seam two). Closed curves without events are checked all round.
6. **Edges** are the closed-form curve itself where its ends meet the vertices, else exact
   samples ending at the vertices (input edges lie off their surfaces by up to their tolerance,
   so the curve can miss the vertex by that much). Parameter curves start from parameters in the
   face's own range (whole turns matter on periodic surfaces).

The rest (classification, rebuilding faces, assembling shells) is shared with the mesh path.
Refusal is cheap: when any step cannot decide, the mesh path runs.

## Exact section by curve families (2026-12-11)

A torus is a family of circles (its meridians). On the meridian at angle u, the other surface's
polynomial equation (plane degree 1, cylinder/cone/sphere degree 2, torus degree 4) becomes a
trigonometric polynomial h_u(v) of the same degree, exact from 16 samples. Its real roots are the
section's points on that meridian: h_u is turned into an ordinary polynomial in t = tan((v - v0)/2)
(v0 + pi where |h_u| is largest, so no root sits at infinity) and its roots are isolated between
those of its derivatives (degree at most 8, no allocation). Roots keep their cyclic order while u
moves, except where two meet (a meridian tangent to the other surface): a step pairs the roots of
two meridians by the rotation that keeps every gap open and moves least, refined where that is
ambiguous; a change of the root count is located by bisection and joins the two branches there.
A critical value of h_u near zero without a count change (a near touch, or a small loop between
samples) is examined by golden section, and a tangent contact (critical value below 1e-9 of the
largest) is refused. Code: `kernel/src/gfamily.rs`, tests against a dense brute-force grid.

The same scheme fits every surface that is a family of simple curves: B-spline faces through
their isoparametric curves against a plane or quadric (polynomial of degree q or 2q per knot
span), extrusions through their rulings. That is the next step for the freeform pairs.

## Contact in a common plane (2026-12-12)

Faces of both solids on one plane are the most common boolean in parametric CAD: a boss
extruded from a face and fused touches the body along that face, a pocket or a blind hole cut
from a face has its top on it, two parts drawn on one sketch plane share their base. The exact
section refused all of them ("coincident planes"), and the mesh path cannot decide them either.

The approach (`BZK_COPLANAR`, gxsect `copl_setup`, gbool rebuild):

- **Contact planes.** Planes on which faces of both solids lie (within 1e3 tau). Every edge of
  a face on such a plane is an in-plane edge.
- **Arrangement in the plane.** In-plane edges of a and b are sampled to the section's coarse
  deflection; where two come within twice that plus the margin, Newton's method on the two
  curves in the plane's coordinates finds their crossing. A close pair that leads to no
  crossing (a near miss or a touch), a crossing at less than 1e-3 rad, next to a vertex, or two
  crossings close together: refused. Each in-plane edge is cut at its crossings, and each piece
  lies inside one face of the other solid on the plane or outside all of them (its middle,
  classified on that face's domain; undecided: refused).
- **No section along the plane.** Pairs of faces on one contact plane are skipped; so is a face
  on it against a face of the other solid that touches the plane only along its own in-plane
  edges (a plane, or a cylinder or cone whose axis is the plane's normal, with its boundary on
  one side). Their contact is the arrangement. A curve between two walls that leave the plane
  on the same side starts at a crossing of their in-plane edges: the root search of one of
  those edges on the other wall meets the crossing, which becomes one event for both.
- **Faces decide their own pieces.** An in-plane edge piece is not In or Out of the other
  solid: it is on its boundary. Every piece becomes a result edge, and each face that could use
  it decides, from where it lies next to the piece: a face on the plane, on a face of the other
  solid there, is on it with outward normals alike or opposite; a face leaving the plane is
  inside the other solid where it leaves toward that face's inside; a piece outside the other
  solid's faces is In or Out by a ray. Across a piece of the other solid's edge inside one of
  its faces, a face on the plane is on the other solid's face on one side and, on the other,
  inside it exactly where that edge is concave. A face uses a piece where it is kept on one
  side only, with that side on its left.
- **Keep rules.** Fuse keeps a's faces outside b or on b's faces with alike normals, b's
  outside a; common keeps both inside, and a's on alike; a cut keeps a's outside and a's on
  opposite normals, and b's inside (reversed). Pieces used by no face are dropped.

What it covers: a boss, pocket or blind hole inside a face or past its edge, a cap over a whole
face, two parts on a common base, cylinders stacked on their end faces. What it does not yet:
boundaries that touch or overlap in the plane (two walls flush), a vertex on the other solid's
boundary, an empty common (opposite normals only), contact on curved surfaces (coaxial
cylinders of one radius), and a tool whose wall crosses the contact plane next to its face
there.

## Contact as the ordinary case (2026-12-23)

Parts drawn on a grid touch in most of their booleans: equal planes, corners on edges, tangent cylinders. The exact
section treats contact as an exception and refuses many kinds of it. `gbool/overlay.rs` starts from the other end, for
elementary surfaces:

1. Vertices of both solids are one set. A corner on an edge or in a face of the other solid belongs to that too.
2. Edges are cut at the vertices. Two pieces in one place are one edge.
3. Where two faces' surfaces meet, the curve is cut at the vertices on both faces. A part inside both is a new edge
   unless a piece runs there already.
4. Each side of each piece on each face is inside, outside or on the other solid: next to its boundary by the angles
   (and the curvature, for tangent faces), elsewhere by a ray. The operation keeps or drops sides, and the
   kept ones chain into faces.

Every decision is made once, for a vertex or an edge both solids share, so the faces cannot disagree about it. Nothing
is perturbed. Between the identification distance and 30 times it nothing is decided: refused.

A result may touch itself along an edge or in a point. It is stored as a manifold: one copy of the edge per wedge of
material, one copy of the vertex per fan of faces. The next boolean gets such a solid through this way first.

Order of the ways: short cuts for prisms and turned solids, the exact section, the overlay, the exact section with
freeform faces, the mesh-guided boolean. Risk: the overlay's cost grows with the number of face pairs that nearly
meet, and inputs whose edges lie off their faces by more than the identification distance are refused.

## Face edits and blends without a global mesh (2026-12-23)

**Is the edited solid sound?** Moving, drafting or removing a face changes a few faces; the rest stay as they were. The new
solid is sound if no changed face meets another one except along their common edges. That was asked of a mesh
of everything. Now it is asked of pairs, cheapest proof first (`gapart.rs`): boxes; a plane of either face's own frame
with all of one face on one side and all of the other beyond it; the inside of a cylinder; nested radii for parallel
cylinders and coaxial cones; a torus by its parameter patch. The extents are exact for lines, arcs and patches of
spheres and tori, so each proof holds without a tolerance on a mesh. Only pairs with no proof are meshed, the two
faces alone. A missing proof never accepts anything, it only costs time.

**Concave edges by the complement.** A blend of a concave edge adds material exactly where the blend of the same edge
on the complement (the solid turned inside out) takes it away. `gfillet::blend_inner` turns the faces round, runs the
convex method and turns the result back, so runs, corners and ends have one implementation.

**What a run is.** A blend goes on over every edge that continues it smoothly between faces that continue its two faces,
and ends where another sharp edge joins. The benchmark now holds both kernels to this definition.


## Free-form neighbours: walk the edge, do not intersect surfaces (2026-12-23)
Three operations needed a curve or surface that has no closed form beside free-form faces. They share one
pattern: the old edge says which place is meant, a small Newton system says exactly where it is, an
adaptive cubic fit writes it down, and the deviation is measured between the fit's own points.
- **Blends along any smooth edge** (`gfillet_chain/free.rs`): in the plane across the edge at x, the centre of the
  ball that touches both faces. The contacts and the arc between them are the sections of the blend; spans are halved
  only where the fit misses. A radius r(x) tilts the sections by the centre's own motion. Elementary
  faces keep their exact planes, cylinders and tori.
- **Moved faces beside splines** (`gedit.rs`): the new edge is the point on both surfaces in planes across the
  old one, each found from its neighbour's.
- **Shells by their walls** (`gshell_hollow.rs`): the hollow of a solid is the set of points at least t from every kept face.
  Each kept face, concave edge and concave corner gives a wall (moved face, pipe, ball); walls meet in curves, and a
  piece of a curve is an edge of the hollow exactly where no other kept face is nearer than t. Nothing depends on the
  solid's arrangement of edges, so faces may vanish or be cut in two. A free-form wall keeps the face it
  came from: distances are asked of that face, never of the fitted offset. Used where moving the faces
  one by one fails, being slower.

## Reading files as they are (2026-12-23)
STEP files disagree with themselves: edges lie up to 1e-2 off their faces. The order of attempts is
(1) as written, (2) edges recomputed as the faces' common curve where the faces do meet, (3) ends of parameter curves
joined where only the wire in the parameter plane misses. The closure test at the end is the same for
all three and is never widened. Volumes of such files are a matter of reading; `bench/tools/edgevol` tells
a reading that follows the edges from one that follows OCCT's parameter curves.
IGES (`iges.rs`, `stepin/iges*.rs`) goes the same way after sewing: free edges of trimmed surfaces are paired
by their course in space, the rest is the STEP reader's own machinery.

## Blends: several exact ways, in order (2026-12-24)

No single construction covers what people round in practice, so `gfillet.rs::blend` tries them from the cheapest to the most general, and each
one either gives a closed solid or refuses:

1. **A plain rim** (`grim.rs`): one circle between coaxial faces.
2. **Runs** (`gfillet_chain.rs`): the edge with its smooth continuation, one piece of surface per segment. The two faces are trimmed at the
   contact lines, the ends walk over the faces that stand there. Where a ball cannot roll it may stand still: between older rounds of its own
   radius the piece is part of a sphere (`still.rs`), and an end may run out in a point.
3. **The same with edges in pieces joined**, since older rounds leave a straight edge in several parts.
4. **Fill, blend, cut again** (`gfillet_cut.rs`): a hole in the way is filled, the blend made, the hole cut again; at a foot the hole goes on
   up through the round.
5. **The blend as a body** (`gfillet_cut.rs`, `gfillet_chain/body.rs`): the ring or the chain of bars that the blend takes away or adds, by the
   ordinary boolean. Slower, but whatever stands in the way is the boolean's matter.

The last two trust the boolean, and the boolean answers any question it is given, also a wrong one. So a blend by way of a body has to leave
an edge on both of its faces where it should touch them. Without that check a radius of 500 on a box of 15 gave a solid.
The proof used for new cases, where OCCT differs or fails: the same edges in another order, or all at once, must give the same solid, or a
direct integral must give the volume.

Moved faces work alike (`gedit.rs`): neighbours extended and trimmed first, then smooth neighbours taken along, then a slab or a ring put on or
cut off by the boolean, with the check that the moved wall is still there.

