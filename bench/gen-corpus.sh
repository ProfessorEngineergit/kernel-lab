#!/bin/sh
# Generates bench/cases/corpus.json in batches (occt-wasm keeps memory between models), resuming
# from bench/cases/corpus-parts/. Usage: sh gen-corpus.sh [batch size]
cd "$(dirname "$0")"
while :; do
  node src/gen-corpus.ts --max-new "${1:-8}"
  [ $? -eq 3 ] || break
done
