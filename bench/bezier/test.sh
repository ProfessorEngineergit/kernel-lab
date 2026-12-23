#!/usr/bin/env bash
# Bezier's own test suite with bzk in place of OCCT.
#   bench/bezier/test.sh <bezier checkout> [vitest arguments]
# Needs a Bezier checkout with `pnpm install` done and use-bzk.patch applied. Builds the bridge, copies the adapter
# into the checkout and runs the tests there. KERNEL=occt runs the reference; KERNEL_REC=<dir> writes down
# every call. NOBUILD=1 keeps the last bridge.
set -euo pipefail
here=$(cd "$(dirname "$0")/../.." && pwd); bezier=$(cd "$1" && pwd); shift
glue=$here/bezier-adapter/native/bzk-glue; target=${CARGO_TARGET_DIR:-$glue/target}
if [ -z "${NOBUILD:-}" ]; then
  (cd "$glue" && CARGO_TARGET_DIR=$target RUSTFLAGS="-C target-feature=+simd128 -C link-arg=--export=__stack_pointer -C link-arg=-zstack-size=8388608" \
    cargo build --release --target wasm32-wasip1)
fi
mkdir -p "$bezier/packages/kernel/src/bzk"
cp "$here"/bezier-adapter/packages/kernel/src/bzk/*.ts "$bezier/packages/kernel/src/bzk/"
# The adapter's own tests look for the kernel where the app ships it.
mkdir -p "$bezier/vendor/bzk"; cp "$target/wasm32-wasip1/release/bzk_glue.wasm" "$bezier/vendor/bzk/bzk.wasm"
export BZK_GLUE=$target/wasm32-wasip1/release/bzk_glue.wasm KERNEL=${KERNEL:-bzk}
cd "$bezier" && npx vitest run "$@"
