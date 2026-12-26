#!/bin/bash
# g1.sh <tag> <prog>: ours only, with the reason of the hollow way
S=/tmp/kl; cd /opt/kernel-lab/bench; n=$(basename $2 .in); b=/dev/shm/g1-$n-$1.b; rm -f $b
r=$(BZK_DEBUG_SHELL=1 BZK_APP=1 timeout 40 $S/bzk-run-$1 ../corpus $b < $2 2>&1 | grep -aE "^by its|^ok|^unsup|^error" | cut -c1-110 | tr '\n' ';')
[ -e $b ] && r="$r $(timeout 20 tools/brepcheck $b | head -1) $(timeout 20 tools/edgevol $b | cut -d' ' -f1)"; echo "$n | ${r:-timeout}"
