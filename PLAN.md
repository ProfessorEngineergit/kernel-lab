# Standalone CAD kernel development plan

Effective 2026-12-14. Follow the active item in STATE.md. The earlier design proposals
below are background. This order takes precedence over their phase order.

The deliverable is an independent Rust geometry kernel usable by Bezier and other
desktop applications. Keep model operations, tolerances, topology and history in
the library. Keep units, data conversion and host handles explicit at the boundary.
No production path may invoke OCCT, including file readers and mesh generation.
Use public OCCT and FreeCAD sources to understand semantics and difficult inputs.
Record the revision and design choice for each comparison. Implement independently.

## Bar for shipping in Bezier (owner, 2026-12-23)

bzk goes into Bezier when modelling with it just works: nobody should have to think about which operation the kernel can do.
A switch back to OCCT may stay in the settings, but must not be needed. In numbers:
- unseen models: at least 99 % of what OCCT solves, in every category, and next to no wrong results;
- all 65 methods of the `Kernel` interface answer for the inputs Bezier gives them, none with an empty result;
- Bezier's own test suite and real part histories pass with bzk alone.
The web role also does the connectors. The settings page, the results page and posts are the owner's.
At the end: `BENCHMARKS.md`, one table per category (speed native and WebAssembly, solved, wrong, machine, versions, how to repeat it),
measured on an idle machine and fit to be quoted. Only against OCCT, never against Parasolid.

## Work order

Take the first actionable item. When blocked, record the precise obstacle and the
condition for resuming, then take the next independent item. Revisit wrong answers
first whenever new evidence is available. Do not repeat a discarded experiment.

1. **R1 — wrong answers.** Start with development abc/00002464. Compare the STEP
   sphere's surface integral with its oriented trim loops and the reference volume.
   Isolate the first divergence in import, trimming or integration. Reprojection
   alone did not settle it. Then isolate the cone in abc/00001486, the cylinder
   and sphere trims in nist_ftc_07_asme1_rd and intersect-turned-copy in
   nist_ftc_11_asme1_rb. Distinguish reference mesh failures from kernel defects.
   Correct or narrowly refuse unsupported geometry. A refusal remains a feature gap.
   Use only aggregate holdout outcomes. Develop related cases independently.
2. **I1 — unblock STEP.** Start with abc/00000307. Derive a missing parameter curve
   on the supporting surface and verify the lifted curve, orientation and endpoints.
   Next unwrap periodic trims in 785, 2293 and 3475, resolve the open UV wire in
   2326 and isolate shell closure in 2710 and 4058. These seven files block 58
   development cases including 28 booleans. Track downstream outcomes separately.
3. **I2 — fast file opening.** Profile bytes to entities, references, topology,
   first display and first editable solid separately. Reuse shared geometry and
   assembly instances, avoid repeated parsing and transfers, then parallelise
   independent bodies where useful. Preserve names, colours, units and placements.
   Compare cold file opens and warm in-memory reads separately.
4. **E1 — general extrusion.** Audit existing support first. Cover vertices, edges,
   open wires, planar faces with inner loops, nested profiles and multiple islands.
   Support oblique vectors, reversed and symmetric extents, taper and termination
   at a face or the next solid. Preserve analytic lines, arcs, ellipses and splines.
   Return generated side faces and cap ancestry. Use the same primitive for pad,
   pocket, additive and subtractive edits. Carry a pocket through a profile edit.
5. **B1 — intersections and topology.** Start with the 26 development cases blocked
   by degenerate contact. Classify tangent, coincident and crossing regions before
   splitting. Share intersection curves and vertices. Handle seams and cavities.
   Reuse this for split, cut, fuse, common, fragments and partitions.
6. **F1 — finishing and direct edits.** Resolve hole rims and curved edge chains,
   corner transitions, variable fillets, asymmetric chamfers, face offsets,
   thickening, shell openings, face removal, cylinder resize and neutral-plane draft.
7. **A1 — close the Bezier contract.** Implement absent readers and mesh transport,
   replace unconditional nulls, then close partial input families in every row below.
   Carry stable face and edge references through rebuild, save and reopen. Check
   stored names against the reference host. Wire each earlier feature as it lands.
8. **G1–G6 — extend beyond Bezier.** Add each missing family below to the public
   library. Start a second caller as soon as E1 is usable. Use it throughout.
9. **P1 — remove remaining slow paths.** Rank by total time and worst cases per
   category. Prioritise repeated intersections, rebuilds and meshing. Measure the
   cost of conversions and host transfers. Apply speed work throughout I1–G6.

## Bezier contract

Reconcile against the live GeometryKernel interface after changes. At entry,
importIges, meshPacket and adoptMeshes are absent. splitForMeshing, importKept,
importNames and importColours always return null. The other 58 have varying
coverage. Track supported inputs, outstanding restrictions and evidence per row.
Optional cancellation must release temporary work without invalidating live shapes.

| Family | Required methods |
| --- | --- |
| Drawing | sectionDrawing sectionByPlane projectDrawing flatOutlines |
| Construction | extrude extrudeFace loft sweep wrapTool revolve |
| Set operations | fuse partition partitionByHashes solidFaceGroups compound combine duplicate contact contactsNear splitByPlane cut intersect |
| Placement | translate rotate moveParts scale mirror |
| Editing | offsetFaces draftFaces rimBand fillet removeFaces chamfer shell resizeCylinder |
| Identity and queries | faceCylinder subShapes describeFaces faceHashes measureFaces measureShape massProperties bounds sharedEdge sharedVertex facePlane |
| Display | tessellate extractEdges tessellateSolids extractSolidEdges splitForMeshing meshPacket adoptMeshes |
| Exchange | exportStep exportStepFile exportStl importStep importIges importMesh importKept importNames importColours |
| Lifetime | dispose liveShapeCount flushStore |

## General kernel coverage

Keep an expandable inventory in STATE.md. Pin the FreeCAD and OCCT revisions used
for the inventory. Map each geometry-dependent command and underlying public
operation to inputs, outputs, history, implementation and remaining restrictions.
Include capabilities absent from both hosts by surveying OCCT modules separately.
Mark application-only responsibilities explicitly. The following groups seed
that inventory. Neither these examples nor the Bezier method count prove parity.

- **G1 Geometry and topology.** 2D and 3D primitives, conics, rational and periodic
  curves and surfaces, knots, interpolation, approximation, continuity, derivatives,
  projection, extrema and intersections. Oriented uses, trims, seams, tolerances,
  sewing, classification, containment, shape validity and generated or deleted IDs.
- **G2 Part and Part Design.** Primitives, partial and full revolutions, grooves,
  ruled surfaces, multisection lofts, guide paths, pipe frames, helices, threads,
  holes, ribs, tapers, patterns, transformed copies and dependent feature rebuilds.
- **G3 Surface and wire tools.** Sketch geometry conversion, offsets, trimming,
  extension, splitting, joining, boundary fills, patches, continuity constraints,
  curve networks and solidification. Leave the host constraint solver untouched.
- **G4 Drawing, assembly and analysis.** Hidden lines, silhouettes, sections,
  projected curves, dimension references, instances, nested placements, linked
  parts, interference, clearance, closest points, curvature and inertia.
- **G5 Exchange and display.** STEP assemblies and attributes, IGES, B-rep
  persistence, mesh formats, adaptive watertight tessellation, normals, edge
  selection, incremental updates and mapped identities across round trips.
- **G6 Independent integration.** Expose a versioned native API with explicit
  ownership, errors and cancellation. Build a small external caller without
  Bezier or OCCT. Open a part, add a pad, cut a pocket, round an edge, change
  a dimension, resolve references, mesh and export. Cover Windows, Linux,
  macOS and the WebAssembly bridge. Track FreeCAD adapter work separately.

## Completion and handoff

- Count usable operations and input families. An API stub, fallback, incorrect
  solid or blanket refusal earns no credit. Preserve exact geometry where possible.
  Full ABI emulation, automatic repair, documentation and extensive certification
  are outside this first functional milestone.
- Reproduce a defect, add a focused failing case, implement the smallest general
  fix and run the existing regression gates. Record passes, refusals, wrong answers
  and lost passes separately. Never change baselines or inspect holdout models.
  Keep a feature open if slower in Bezier than OCCT or if evidence is missing.
- Aim for zero wrong results, every OCCT success and at least half its failures
  solved. Target at least 10× per category and 20× overall on matched work.
  Report native against native and WASM against WASM separately. Mixed runs are
  diagnostic only. A Parasolid lead requires a direct comparable measurement.
- End each step with results.md evidence and one current STATE.md entry giving
  item, change, limitations and the next reproducible action. Commit locally by
  concern. Preserve unrelated work and never run competing writers.

---

# Earlier plan and design notes

Goal: faster than OCCT by a margin that is safe against published claims about Parasolid
(Parasolid itself cannot be run here), and at least as reliable as OCCT in every category.
Working target per category: >= 10x native OCCT over all cases (20x as reserve), every case OCCT
solves also solved, at least half of OCCT's failures solved, zero wrong results, the same on the
holdout set.

Order: open-ended work first (new designs with uncertain outcome), then missing features, then
reliability, and speed optimisation last. Each phase lists its exit criterion. Results of every
step go to `results.md`, the current step to `STATE.md`.

Status at the start (r42, native, dev set): boolean 3.0x, split 4.8x, cut12 8.9x, import ~16x,
STEP round trip ~23x, mesh ~19x, fillet/chamfer/shell 23-34x where solved but only 61-67% of the
cases OCCT solves; 18 wrong results on the dev set, 47 on the holdout set (older build).

## Phase 1: open-ended designs

### 1.1 Boolean without the auxiliary mesh
Today the topology of a boolean is read off a triangle mesh; that mesh path costs about 80% of the
boolean time and is the source of most wrong results (self-crossing wires on coarse levels).
- Exact closed-form intersection curves for quadric pairs (plane, cylinder, cone, sphere, torus
  where possible): general position, tangent, coaxial and degenerate cases, as parametrised curves
  instead of traced points.
- B-spline faces: intersection by subdivision with certified bounds (bounding boxes and normal
  cones) instead of marching from mesh seeds.
- Face splitting and classification purely in parameter space with exact predicates.
- Exit: the exact path takes >= 90% of the boolean programs of the dev set, no new wrong result;
  the mesh path stays only as a refusal guard.

### 1.2 Fillet as a shape operation
Constant-radius fillets as a local morphological opening/closing (shrink by r, grow by r) limited
to the chosen edges, built on exact offsets and the boolean of 1.1. Should handle fillets that eat
a face, vertex blends and curved edges by construction.
- Exit: fillet solves every dev case OCCT solves, or the experiment is written down as failed with
  the reason.

### 1.3 Shell as offset plus boolean
Shell = body minus its inward offset, with exact offsets for analytic faces and certified
approximations for B-splines; faces removed by the boolean against open walls.
- Exit: as 1.2 for shell, offsetFaces, removeFaces.

### 1.4 Incremental history rebuild
For Bezier: rebuild only the features and faces a change touches, with stable face and edge names
across rebuilds. Benchmark: rebuild of a whole feature history after a small change.
- Exit: history-rebuild category in the bench, measured against a full OCCT rebuild.

### 1.5 Tolerant import
Edges and vertices of dirty STEP files get honest local tolerances and a controlled repair instead
of a refusal or a wrong result.
- Exit: no wrong result in import, STEP round trip and mesh on the dev set.

## Phase 2: missing features (by importance for Bezier)
1. Draft (`draftFaces`).
2. Section by plane, section and projected drawings with hidden lines.
3. STL export, mesh import, IGES import.
4. Fillet: variable radius, setbacks; chamfer: distance-angle, two distances; shell with
   different thicknesses.
5. Loft and sweep with general profiles, guide curves, twist.
6. Partition, contact and distance queries, resizeCylinder, moveParts, wrapTool, STEP colours
   and names.
7. Later: sheet bodies, sewing and healing, mesh-against-B-rep booleans, multi-threading inside
   the algorithms.
- Exit per feature: a bench category with corpus cases and an OCCT baseline where OCCT has it.

## Phase 3: reliability
- Zero wrong results on the dev set: boolean (163, 1622, 2679, 3435, 3815, ftc_11), split (2710 x2,
  4106 oblique, 4211), import/mesh/STEP.
- Fillet, chamfer, shell: every case OCCT solves.
- Holdout run with the current build; any wrong result there becomes a refusal or a fix, never a
  loosened check.
- WASM run on the whole corpus.

## Phase 4: speed
- Boolean and split to >= 10x (20x reserve), then cut12.
- Profile every category in native and WASM, on a weak machine profile (single thread), and with
  threads.
- Only categories below target; import, STEP and mesh are already fast enough.

## Phase 5 (last, only when everything above is done): a readable repository
- Clean module structure, documentation, examples, contribution guide, licence overview.
- Name proposals for the kernel and the repository.

## Added 2026-12-24: the breadth of Shapr3D and Fusion (the owner's wish)
1. Foreign STEP files open reliably (scan of all unused ABC files: about one in ten was refused).
2. Loft: sections with holes, to a point, tangent to neighbouring faces, guide curves, centre line, closed: done (`docs/loft-sweep.md`),
   in the adapter as `loftWith`.
3. Sweep: paths in space, twist and scale on the way, a guide curve: done, in the adapter as `sweepWith`.
4. Fillets with a changing radius; between two faces; curvature-continuous.
5. Faces without volume: fill a gap, thicken, sew.
2 to 5 need new commands in Bezier as well: its kernel interface has none for them today.

Better than the others, not only as good:
- A refusal says why and what would work ("radius too large, up to 3.2 fits"): done for fillet, chamfer and shell.
- Live preview while dragging: only what a changed step touches is made again.
- Threads for meshing and import of large models.
- Meshes (STL) in booleans with solids; thin walls found before printing.
