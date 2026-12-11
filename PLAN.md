# Plan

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
