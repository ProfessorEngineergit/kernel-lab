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

## Next
- Hybrid drivers (hybrid-native, hybrid-wasm): 69/69 both (OCCT 66 and 64); 14.1x and 6.8x
  over OCCT across all cases both pass.
- Next: local turned features on prisms (countersink/chamfer of a hole edge, boss-root fillet:
  prism outside a radius + revolution inside, glue coplanar faces), partial revolve, ruled
  polygon lofts, booleans across axes (needs real 3D surface intersection), corpus baselines
  (generation: `sh bench/gen-corpus.sh`, resumable).
- Corpus: gen-corpus still running in background (bench/cases/gen.log); then OCCT baselines on it.
