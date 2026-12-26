# two.sh <old> <new> <program>: volume before the last step, after it on both builds, validity, faces
S=/tmp/kl; cd /opt/kernel-lab/bench; f=$3; p=/dev/shm/tw$$; k=$(($(wc -l < $f)-2)); [ $k -gt 0 ] && (echo "1 1e12 $((k-1)) $k"; sed -n "2,$((k+1))p" $f) > $p.in
t() { [ -e $1 ] && timeout 30 tools/tightvol $1 2>/dev/null | tail -1 | cut -d' ' -f1; }; c() { timeout 20 tools/shells $1 1 2>/dev/null | grep -c "  face"; }
BZK_APP=1 timeout 40 $S/bzk-run-$2 ../corpus $p.0 < $p.in >/dev/null 2>&1; BZK_APP=1 timeout 40 $S/bzk-run-$1 ../corpus $p.1 < $f >/dev/null 2>&1; BZK_APP=1 timeout 40 $S/bzk-run-$2 ../corpus $p.2 < $f >/dev/null 2>&1
echo "$(basename $f) [$(tail -1 $f | cut -d' ' -f1-4)] before $(t $p.0) f$(c $p.0) | old $(t $p.1) f$(c $p.1) $(tools/brepcheck $p.1 | head -1) | new $(t $p.2) f$(c $p.2) $(tools/brepcheck $p.2 | head -1)"; rm -f $p.*
