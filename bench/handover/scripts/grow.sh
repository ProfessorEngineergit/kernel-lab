#!/bin/bash
# grow.sh <tag> <prog>: volume after k/6 of the last push, k = 0..6
S=/tmp/kl; cd /opt/kernel-lab/bench; f=$2; id=$(basename $f .in); n=$(wc -l < $f); out=
for k in 0 1 2 3 4 5 6; do p=/dev/shm/gr-$id-$1.in; b=/dev/shm/gr-$id-$1.b; rm -f $b
 awk -v k=$k -v n=$n 'NR==n{$3=$3*k/6} {print}' $f > $p
 [ $k = 0 ] && head -$((n-1)) $f | sed "1s/.*/1 1e12 $((n-3)) $((n-2))/" > $p
 BZK_APP=1 timeout 20 $S/bzk-run-$1 ../corpus $b < $p >/dev/null 2>&1; out="$out $(timeout 15 tools/edgevol $b 2>/dev/null | cut -d' ' -f1)"; done
echo "$id $1$out"
