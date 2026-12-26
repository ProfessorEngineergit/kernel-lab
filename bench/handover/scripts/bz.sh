#!/bin/bash
# bz.sh <tag> [vitest args]: quick build of the bridge, Bezier's suite, the adapter's own tests
# (against real OCCT), summaries. NOB=1: no build.
S=/tmp/kl; T=$1; shift
[ -z "$NOB" ] && bash $S/gq.sh
export CARGO_TARGET_DIR=$S/tgt-gq
cd /opt/kernel-lab
A="$@"; [ -z "$A" ] && A="packages apps/studio"
B=/opt/bezier
timeout 580 env NOBUILD=1 bash bench/bezier/test.sh $B $A --exclude '**/bzk/**' --reporter=json --outputFile=$S/$T.json > $S/$T.log 2>&1
[ -f $S/$T.json ] && node $S/bzsum.cjs $S/$T.json | cut -c1-330
timeout 300 env NOBUILD=1 KERNEL=occt bash bench/bezier/test.sh $B packages/kernel/src/bzk --reporter=json --outputFile=$S/$T-own.json > $S/$T-own.log 2>&1
[ -f $S/$T-own.json ] && node $S/bzsum.cjs $S/$T-own.json | cut -c1-330
