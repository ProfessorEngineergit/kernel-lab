# gq.sh: quick build of the bridge with the suite's flags, and of the lab bundle
S=/tmp/kl
export CARGO_PROFILE_RELEASE_LTO=false CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_TARGET_DIR=$S/tgt-gq
export RUSTFLAGS="-C target-feature=+simd128 -C link-arg=--export=__stack_pointer -C link-arg=-zstack-size=8388608"
cd /opt/kernel-lab/bezier-adapter/native/bzk-glue && cargo build --release --target wasm32-wasip1 2>&1 | grep -E "^error|Finished" -A8
bash $S/lab/build.sh
