S=/tmp/kl; cd /opt/kernel-lab/bench; N=k151; O=k150
for x in dev4 dev3 dev2 corpus; do
  BENCH_SET=$x nice node src/changed.ts $S/bzk-run-$O $S/bzk-run-$N --out $S/ch-$N-$x.txt > $S/ch-$N-$x.log 2>&1 &
done; wait; touch $S/ch-$N.changed
