# vol2.sh <old> <new> <prog>: relative change of the volume along the edges, validity of both
S=/tmp/kl; cd /opt/kernel-lab/bench; b=/dev/shm/v2.$$; n=$(basename $3)
for x in $1 $2; do BZK_APP=1 timeout 60 $S/bzk-run-$x ../corpus $b.$x < $3 > /dev/null 2>&1; done
v() { timeout 25 tools/edgevol $1 2>/dev/null | cut -d' ' -f1; }
a=$(v $b.$1); c=$(v $b.$2); f() { tools/shells $1 1 | grep -c '  face'; }
echo "$(python3 -c "a,c=float('${a:-nan}'),float('${c:-nan}');print('%.2e'%(abs(a-c)/abs(a) if a else 9))") $n $a $c $(tools/brepcheck $b.$1 | head -1) $(tools/brepcheck $b.$2 | head -1) f$(f $b.$1) f$(f $b.$2)"; rm -f $b.*
