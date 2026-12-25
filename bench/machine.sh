#!/bin/bash
# Clean timings on a machine that does nothing else. From bench/:
#   bash machine.sh setup     fetch models, build everything (needs network)
#   bash machine.sh try       a few cases with every driver
#   bash machine.sh measure   all sets, one case after another; goes on where it stopped
#   bash machine.sh report    tables from what is measured so far
# Results go to machine/<date of the commit>-<commit>/ and are not under version control.
set -u
cd "$(dirname "$0")"
commit=$(git log -1 --format=%cs-%h)
out=machine/$commit
mkdir -p "$out"
sets="corpus holdout dev2 dev3 dev4"

about() {
  {
    echo "commit $commit"; date -u; uname -sr; lscpu | grep -E "^(Model name|CPU\(s\)|Core|Thread|CPU max)"
    free -g | sed -n 2p; grep -h . /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2>/dev/null
    rustc --version; node --version; dpkg-query -W 'libocct-foundation-dev' 2>/dev/null
  } > "$out/machine.txt"
}

run() { # set driver
  local file="$out/$1-$2.jsonl"
  [ -e "$file.done" ] && return
  echo "$1 $2 $(date +%T)"
  BENCH_SET=$1 node --expose-gc src/run.ts --resume --driver "$2" --out "$file" > "$file.log" 2>&1 && touch "$file.done"
}

case "${1:-}" in
  setup)
    set -e
    python3 ../corpus/fetch.py; for s in dev2 dev3 dev4 holdout; do python3 ../corpus/fetch.py --$s; done
    npm install; sh tools/build.sh; sh occt-native/build.sh
    (cd ../kernel; cargo build --release; cargo build --release --target wasm32-wasip1 --bin bzk-run)
    for s in $sets; do BENCH_SET=$s sh gen-corpus.sh; done ;;
  try)
    about; cat "$out/machine.txt"
    for d in lab-native occt-native lab-wasm-warm occt-wasm; do
      echo "== $d"; node --expose-gc src/run.ts --driver $d --category fillet --filter 'abc/000000' --out "$out/try-$d.jsonl" | tail -2 | cut -c1-160
    done ;;
  measure)
    about
    load=$(cut -d' ' -f1 /proc/loadavg)
    awk "BEGIN{exit !($load > 0.5)}" && { echo "load is $load: close other programs, wait a minute, start again"; exit 1; }
    for s in $sets; do run $s lab-native; run $s occt-native; done
    for d in lab-wasm-warm occt-wasm; do run corpus $d; run holdout $d; done ;;
  report)
    cat "$out/machine.txt"
    for s in $sets; do
      [ -e "$out/$s-occt-native.jsonl" ] && node src/benchmarks.cjs "$s, native" "$out/$s-lab-native.jsonl" "$out/$s-occt-native.jsonl"
      [ -e "$out/$s-occt-wasm.jsonl" ] && node src/benchmarks.cjs "$s, WebAssembly" "$out/$s-lab-wasm-warm.jsonl" "$out/$s-occt-wasm.jsonl"
    done ;;
  *) sed -n 2,7p "$0" ;;
esac
