# unit tests, LTO, WASM, all sets (four at a time), unseen models, Bezier
S=/tmp/kl
while [ ! -e $S/ut.log ]; do sleep 5; done
sed -i 's/k151/k152/g' $S/final5.sh; bash $S/final5.sh; grep -q built $S/lto.out || { touch $S/chain52.failed; exit; }
cd /opt/kernel-lab/kernel; CARGO_PROFILE_RELEASE_LTO=true CARGO_TARGET_DIR=$S/tgt-w nice cargo build --release --target wasm32-wasip1 --bin bzk-run > $S/wasm52.out 2>&1
cd ../bench
for x in corpus dev2 dev3 dev4; do BENCH_SET=$x BZK_RUNNER=$S/bzk-run-k152 nice node src/run.ts --driver lab-native --out $S/k152-$x.jsonl > $S/k152-$x.log 2>&1 & done; wait; touch $S/k152.sets
BENCH_SET=holdout BZK_RUNNER=$S/bzk-run-k152 nice node src/run.ts --driver lab-native --out $S/k152-holdout.jsonl > $S/k152-holdout.log 2>&1
bash $S/bz.sh bz52 > $S/bz52.out 2>&1
touch $S/chain52.done
