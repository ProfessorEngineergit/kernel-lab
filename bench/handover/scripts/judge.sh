# judge.sh <old> <new>: the changed cases on both builds, checked by the bench
S=/tmp/kl; cd /opt/kernel-lab/bench
for x in dev4 dev3 dev2 corpus; do for t in $1 $2; do
 BENCH_SET=$x BZK_RUNNER=$S/bzk-run-$t nice node src/run.ts --driver lab-native --ids $S/ch-$2-$x.txt --out $S/jd-$2-$x-$t.jsonl > $S/jd-$2-$x-$t.log 2>&1 & done; wait; done; touch $S/jd-$2.done
