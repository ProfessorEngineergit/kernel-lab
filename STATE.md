# State

## Works
- `corpus/fetch.py --write-manifest` (or without flag to verify): NIST (11) + ABC sample (100), manifest committed.
- `corpus/constructed.ts`: 69 hand-built cases with analytic answers.
- `bench/`: `npm install`, then `node src/run.ts --driver occt-wasm|occt-native [--source constructed] [--filter re]`.
  Native runner: `bench/occt-native/build.sh` (needs Ubuntu libocct-*-dev 7.6).
- `node src/gen-corpus.ts` writes `bench/cases/corpus.json` (~30 s per model, ray-cast references).

## Baseline (constructed cases)
- occt-wasm 5.25.1: 62/67 pass (2 unsupported: per-face offset).
- occt-native 7.6.3: 64/69 pass.

## Kernel (kernel/, Rust crate bzk)
- `cargo build --release` → `target/release/bzk-run` (same text protocol as the native OCCT runner).
- Bench: `node src/run.ts --driver lab-native --source constructed`, then
  `node src/report.ts results/lab-native.jsonl results/occt-native.jsonl results/occt-wasm.jsonl`.
- WASM: `RUSTFLAGS="-C target-feature=+simd128" cargo build --release --target wasm32-wasip1 --bin bzk-run`,
  driver `lab-wasm` (runs the .wasm in Node through bench/src/drivers/wasi-run.mjs).
- One case's program as text: `node bench/src/dump.ts boolean/box-union-generic 2000 | kernel/target/release/bzk-run x /dev/null`
  (for profiling: callgrind with `CARGO_PROFILE_RELEASE_DEBUG=true`).
- Modules: poly.rs (planar face lists, prototype 1), geom2.rs (2D regions with exact arcs,
  booleans), prism.rs (slab stacks: booleans, split, transforms, faces), cbrep.rs (B-rep with
  planes/cylinders, assembly, BREP text), brep.rs (planar B-rep). Runner picks prism path when
  axes are parallel, else planar path, else "unsupported".
- lathe.rs: solids of revolution (region in (r, h)); faces with given parameter lines.
- 52/69 constructed cases pass, 0 fail. Best: 14.4x over occt-wasm (wasm vs wasm, 46 cases),
  40.2x native vs native. Timing includes B-rep assembly. Fillet/chamfer/shell/offset/remove are
  2D edits of prism regions or revolution profiles (bzk-run.rs: corner_op, face_op).
- Target (results.md, "What is published about Parasolid"): no public Parasolid timings exist;
  aim for >=10x over OCCT at equal or better reliability in every category.

## General B-rep (gbrep.rs, stepin.rs, stepout.rs, tess.rs)
- Steps `import`, `stepRoundtrip`, `tessellate` on STEP files work natively in bzk-run (shape kind G).
- Check all corpus imports: `cd bench && BZK_BREPCHECK=<native brepcheck tool> node src/try-import.ts [re]`
  (`BZK_RUNNER=` selects another bzk-run build). 97/111 valid, 2 volume differences that are OCCT's
  inaccurate references (results.md), 12 unsupported.
- Native OCCT diagnostics: small C++ tools built against /usr/include/opencascade (7.6):
  BRepCheck status per subshape, per-face area/volume, edge curve-vs-surface deviation (not in repo;
  build line `g++ -O1 -std=c++17 x.cpp -I/usr/include/opencascade -lTKBRep -lTKTopAlgo -lTKG3d -lTKG2d -lTKMath -lTKernel -lTKGeomBase -lTKSTEP -lTKXSBase -lTKGeomAlgo -lTKShHealing -lTKSTEPBase -lTKSTEPAttr -lTKSTEP209`).
- Booleans on G shapes (gbool.rs; DESIGN.md "Booleans on general B-reps"): fuse/cut/common,
  split (half-space box), cutMany (merged disjoint tools); rigid transforms. Refuses with
  "unsupported" when exact and mesh topology could differ (retries at 4x, 16x finer meshes).
  Corpus boolean category: ~330 of 438 pass (results.md 2026-12-10); remaining fails are cases
  OCCT also gets wrong. Debug: BZK_DEBUG=1 (events, refusals), BZK_DEBUG2=1 (result face wires).
- OCCT diagnostics now in bench/tools (build.sh): brepcheck, badface, shells, shellcontact.
- Fillet/chamfer/shell on G shapes: not yet (go to OCCT).

## Corpus status (2026-12-10, build 2ddae34, native, 1310 cases)
| category | n | bzk alone | OCCT 7.6 native | occt-wasm | hybrid (bzk, else occt-wasm) | speedup vs OCCT native (n) |
|---|---|---|---|---|---|---|
| boolean | 419 | 318 | 50 | 364 | 378 | 2.0x (40) |
| cut12 | 105 | 82 | 100 | 100 | 99 | 0.7x (82) |
| split | 210 | 113 | 190 | 190 | 191 | 1.2x (111) |
| import | 111 | 100 | 105 | 105 | 107 | 24.9x (98) |
| step | 105 | 97 | 104 | 105 | 104 | 31.4x (96) |
| mesh | 105 | 73 | 103 | 103 | 79 | 2.5x (73) |
| fillet/chamfer/shell | 255 | 0 | 106 | 106 | 106 | - |
| ALL | 1310 | 783 | 758 | 1073 | 1064 | 4.3x (500) |
- 24 of the mesh fails are reference-volume differences of 1e-9..1e-8 (results.md 2026-12-10).
- Timings before the tessellation speedups of 24ba12f/4092d73 and with background load.

## Goal now: a standalone kernel (no OCCT fallback)
The owner's direction (2026-12-10): bzk must stand on its own, with every feature OCCT offers and
more. OCCT stays only as the measure and, until then, as the hybrid fallback. A category drops
the fallback when bzk alone is at least as reliable as occt-wasm on it (the stronger baseline).
Gap per category (bzk alone vs occt-wasm, 2ddae34): boolean -46 (318 vs 364), cut12 -18,
split -77, import -5, step -8, mesh -30 (24 of them the reference-volume question),
fillet/chamfer/shell -106 (not implemented on general B-reps).
Order of work:
1. Booleans/split/cut12 without refusals: the unsupported reasons (corners, traces not reaching
   their end, tangent and coincident contact) need exact handling, not refusal. Coincident
   planar faces and tangent cylinder-plane contact first (most frequent in split and cut12).
   Analytic intersection curves for elementary pairs (plane/plane, plane/cylinder, plane/cone,
   plane/sphere, coaxial) remove tracing there entirely.
2. Import/step/mesh: trace the remaining 13 import/step differences one by one.
3. Fillet and chamfer on general B-reps (rolling ball between two faces, then chains and
   vertex blends), shell/offset, draft, face removal and moving (Kernel: removeFaces etc.).
4. Remaining Kernel calls (loft, sweep, wrapTool, sectionDrawing, IGES, mesh import, STL).
5. Speed: labelled-mesh cost (see below), threads, WASM corpus run.

## Exact plane split (kernel/src/gsplit.rs)
- `bzk::gsplit::split_plane(g, o, n)` -> (below, above); used first by bzk-run's split
  (`BZK_NO_GSPLIT=1` disables, `BZK_DEBUG_SPLIT=1` prints its refusal). Split category: 183/214
  pass (OCCT native 190/210), 7.0x faster than OCCT native. See results.md 2026-12-10.
- Shared from gbool.rs: `faces_from_uses` (wires from edge uses, angle rule at touching
  vertices) and `assemble` (shells, solids, voids).

## Next
- gsplit: general intersection curves (sphere, torus, revolution, B-spline faces crossed
  obliquely): trace h = 0 between the boundary events with the exact walk order.
- STEP import: "wire not closed in parameter space" refuses 35 cases across categories.
- Cylinder aspect (BZK_CYL_ASPECT): 12 is 1.40x faster on booleans than 3; two cut12 refusals at
  12 came from grid rows lying exactly on a symmetry plane, fixed by an irrational grid shift
  (labelled meshes only). Re-run of the 335-case comparison decides the default.
