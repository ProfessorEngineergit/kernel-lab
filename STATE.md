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
- Prototype 1: planar only. 15/15 supported constructed cases pass. Timing includes B-rep assembly.
  Best: booleans 25.5x over occt-wasm (wasm vs wasm), 77x native vs native; split 13.4x / 30.6x.
  54 of 69 constructed cases still unsupported (everything curved, fillets, shell, ...).
- Target (results.md, "What is published about Parasolid"): no public Parasolid timings exist;
  aim for >=10x over OCCT at equal or better reliability in every category.

## Next
- Hybrid driver: bzk where it supports the case, native/wasm OCCT otherwise, so the whole corpus
  runs at OCCT reliability or better (the useful-to-Bezier shape of the kernel).
- Curves: circles/cylinders (holes) — the per-face 2D overlay needs arcs; decide how.
- Corpus: gen-corpus still running in background (bench/cases/gen.log); then OCCT baselines on it.
