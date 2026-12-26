S=/tmp/kl; cd /opt/kernel-lab/kernel
CARGO_TARGET_DIR=$S/tgt-m cargo build --release --bin bzk-run > $S/lto.out 2>&1 && cp $S/tgt-m/release/bzk-run $S/bzk-run-k151 && echo built >> $S/lto.out
