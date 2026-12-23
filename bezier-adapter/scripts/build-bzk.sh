#!/usr/bin/env bash
#
# Builds the bzk kernel and its bridge to WebAssembly for this local branch. The kernel is the
# private checkout beside this repository (../bzk-bezier); the commit used is written next to the
# binary. Then start the app with: VITE_KERNEL=bzk pnpm dev
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

kernel=../bzk-bezier
[ -d "$kernel/kernel" ] || { echo "build-bzk: no kernel checkout at $kernel" >&2; exit 1; }

RUSTFLAGS="-C target-feature=+simd128 -C link-arg=--export=__stack_pointer -C link-arg=-zstack-size=8388608" \
  cargo build --release --manifest-path native/bzk-glue/Cargo.toml --target wasm32-wasip1
mkdir -p vendor/bzk
cp native/bzk-glue/target/wasm32-wasip1/release/bzk_glue.wasm vendor/bzk/bzk.wasm
git -C "$kernel" log -1 --format='%H %ci %s' > vendor/bzk/VERSION
echo "build-bzk: vendor/bzk/bzk.wasm from kernel $(cut -c1-8 vendor/bzk/VERSION)"
