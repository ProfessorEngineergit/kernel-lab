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
- Prototype 1: planar only. 15/15 supported constructed cases pass; booleans 14.6x over native OCCT.

## Next
- wasm build of bzk and a lab-wasm driver (fair wasm-vs-wasm number).
- Curves: circles/cylinders (holes) — the per-face 2D overlay needs arcs; decide how.
