S=/tmp/kl
while [ ! -e $S/ut.log ]; do sleep 5; done
sed -i 's/k150/k151/g' $S/final5.sh; bash $S/final5.sh; grep -q built $S/lto.out || { touch $S/chain51.failed; exit; }
cd /opt/kernel-lab/kernel; CARGO_PROFILE_RELEASE_LTO=true CARGO_TARGET_DIR=$S/tgt-w nice cargo build --release --target wasm32-wasip1 --bin bzk-run > $S/wasm51.out 2>&1
sed -i 's/N=k150; O=k147/N=k151; O=k150/' $S/after7.sh; bash $S/after7.sh
bash $S/bz.sh bz51 > $S/bz51.out 2>&1
touch $S/chain51.done
