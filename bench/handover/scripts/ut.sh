#!/bin/bash
# ut.sh [test file…]: unit tests, detached; result in ut.log
S=/tmp/kl; cd /opt/kernel-lab/kernel; rm -f $S/ut.log
A=""; for t in "$@"; do A="$A --test $t"; done
(CARGO_PROFILE_RELEASE_LTO=false CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_TARGET_DIR=$S/tgt-t setsid nohup nice cargo test --release --no-fail-fast $A > $S/ut.log.part 2>&1; mv $S/ut.log.part $S/ut.log) &
