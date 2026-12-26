#!/bin/bash
# tx.sh <tag> <prog>: both kernels, volume and validity
S=/tmp/kl; cd /opt/kernel-lab/bench; n=$(basename $2 .in); o="$n"
for w in $S/bzk-run-$1 occt-native/runner; do b=/dev/shm/tx-$n-$1.b; rm -f $b; r=$(BZK_APP=1 timeout 30 $w ../corpus $b < $2 2>/dev/null | tail -1 | cut -c1-90)
if [ -e $b ]; then o="$o | $r $(timeout 20 tools/brepcheck $b | head -1) $(timeout 20 tools/edgevol $b | cut -d' ' -f1)"; else o="$o | ${r:-crash}"; fi; done; echo "$o"
