# The measure

Every operation runs on every model, the result is checked, and the time is taken: the same cases, checks and tolerances
for bzk and for OCCT.

## Set up

    python3 ../corpus/fetch.py            # NIST models and the first ABC sample; also --dev2 --dev3 --dev4 --holdout
    npm install                           # the runner and the occt-wasm baseline
    sh gen-corpus.sh                      # cases for the models (BENCH_SET=dev2|dev3|dev4|holdout for the other sets)
    sh tools/build.sh                     # check tools (Ubuntu: libocct-*-dev 7.6)
    sh occt-native/build.sh               # the native OCCT runner
    (cd ../kernel && cargo build --release)
    (cd ../kernel && cargo build --release --target wasm32-wasip1 --bin bzk-run)

On a machine that is there for measuring only, `bash machine.sh` does all of this: `setup`, `try` (a few cases with every
driver), `measure` (all sets, one case after another, goes on where it stopped), `report`.

When the NYU archive is down, fetch.py takes the ABC models from a second source that holds about half of them, and says which
are missing. Run with `--ids ../corpus/_cache/<set>-cases.txt` then (set: corpus, dev2, ...), or the others count as failed.
`machine.sh` does so by itself.

## Run

    node src/run.ts --driver lab-native  --out ours.jsonl
    node src/run.ts --driver occt-native --out occt.jsonl
    node src/benchmarks.cjs "Development set 1" ours.jsonl occt.jsonl

`BENCH_SET` picks the models (`corpus` by default). Drivers: `lab-native`, `lab-wasm-warm` (one running WebAssembly
instance, as in a worker), `occt-native`, `occt-wasm`. `--filter`, `--category` and `--ids` choose cases, `--resume` goes on
where a run stopped, `--judged` measures times only. `BZK_RUNNER` and `BZK_WASM` name another build.

The holdout is read in totals only: nobody looks at a single one of its cases while working on the kernel.
