#!/bin/bash
# Clean timings on a machine that does nothing else. From bench/:
#   bash machine.sh setup     fetch models, build everything (needs network)
#   bash machine.sh try       a few cases with every driver
#   bash machine.sh occt      OCCT's half, which no change of the kernel makes old; goes on where it stopped
#   bash machine.sh measure   the kernel's half (and what is left of OCCT's): all sets, one case after another; goes on where it stopped
#   bash machine.sh report    tables from what is measured so far
# Results go to machine/<date of the commit>-<commit>/, OCCT's to machine/occt/, and are not under version control.
set -u
cd "$(dirname "$0")"
# The kernel to measure, whatever has been committed since.
kernel=4e011ed
commit=$(git log -1 --format=%cs-%h $kernel) || { echo "fetch the branch first"; exit 1; }
out=machine/$commit
occt=machine/occt
mkdir -p "$out" $occt
sets="corpus holdout dev2 dev3 dev4"

about() { # directory
  {
    echo "commit $commit"; date -u; uname -sr; lscpu | grep -E "^(Model name|CPU\(s\)|Core|Thread|CPU max)"
    free -g | sed -n 2p; grep -h . /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2>/dev/null
    rustc --version; node --version; dpkg-query -W 'libocct-foundation-dev' 2>/dev/null
  } > "$1/machine.txt"
}

idle() { # wait up to a quarter of an hour for a quiet machine
  local load
  for _ in $(seq 90); do
    load=$(cut -d' ' -f1 /proc/loadavg)
    if awk "BEGIN{exit !($load <= ${1:-0.5})}"; then return; fi
    sleep 10
  done
  echo "load is still $load: close other programs, start again"; exit 1
}

run() { # set driver
  local dir=$out
  case $2 in occt-*) dir=$occt ;; esac
  local file="$dir/$1-$2.jsonl"
  [ -e "$file.done" ] && return
  echo "$1 $2 $(date +%T)"
  if whole $1; then
    BENCH_SET=$1 node --expose-gc src/run.ts --resume --driver "$2" --out "$file" > "$file.log" 2>&1 && touch "$file.done"
  else
    # Cases of models that are not here would be kept as failures. Not done: with all models, the same call runs the rest.
    echo "  models are missing: only the cases in corpus/_cache/$1-cases.txt"
    BENCH_SET=$1 node --expose-gc src/run.ts --resume --driver "$2" --ids "../corpus/_cache/$1-cases.txt" --out "$file" > "$file.log" 2>&1
  fi
}

whole() { # set: are all its models here?
  python3 - "$1" <<'EOF'
import json, os, sys
name = "manifest" if sys.argv[1] == "corpus" else sys.argv[1] + "-manifest"
models = json.load(open(f"../corpus/{name}.json"))["models"]
sys.exit(any(not os.path.exists("../corpus/" + m["file"]) for m in models))
EOF
}

case "${1:-}" in
  setup)
    set -e
    # Missing models (NYU down, see fetch.py) stop neither the build nor the cases whose models are here.
    python3 ../corpus/fetch.py || true; for s in dev2 dev3 dev4 holdout; do python3 ../corpus/fetch.py --$s || true; done
    npm install; sh tools/build.sh; sh occt-native/build.sh
    rm -rf machine/source; mkdir -p machine/source
    git -C .. archive $kernel:kernel | tar -x -C machine/source
    (export CARGO_TARGET_DIR="$(cd ../kernel; pwd)/target"; cd machine/source
     cargo build --release; cargo build --release --target wasm32-wasip1 --bin bzk-run)
    # The checked-in cases stay until the measurement is complete: generated anew, some fillets and chamfers come out different.
    for s in $sets; do [ -e cases/$s.json ] || BENCH_SET=$s sh gen-corpus.sh; done ;;
  try)
    about "$out"; cat "$out/machine.txt"
    for d in lab-native occt-native lab-wasm-warm occt-wasm; do
      echo "== $d"; node --expose-gc src/run.ts --driver $d --category fillet --filter 'abc/000000' --out "$out/try-$d.jsonl" | tail -2 | cut -c1-160
    done ;;
  occt)
    about $occt; idle
    for s in $sets; do run $s occt-native; done
    run corpus occt-wasm; run holdout occt-wasm ;;
  measure)
    about "$out"; idle
    for s in $sets; do run $s lab-native; done
    run corpus lab-wasm-warm; run holdout lab-wasm-warm
    for s in $sets; do run $s occt-native; done
    run corpus occt-wasm; run holdout occt-wasm ;;
  report)
    cat "$out/machine.txt"
    for s in $sets; do
      [ -e "$occt/$s-occt-native.jsonl" ] && node src/benchmarks.cjs "$s, native" "$out/$s-lab-native.jsonl" "$occt/$s-occt-native.jsonl"
      [ -e "$occt/$s-occt-wasm.jsonl" ] && node src/benchmarks.cjs "$s, WebAssembly" "$out/$s-lab-wasm-warm.jsonl" "$occt/$s-occt-wasm.jsonl"
    done ;;
  *) sed -n 2,8p "$0" ;;
esac
