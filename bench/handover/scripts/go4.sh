#!/bin/bash
# go.sh <tag> <from> <to> <jobs>: w3 over lines of files.txt
S=/tmp/kl; cd /dev/shm
sed -n "$2,$3p" $S/user/files.txt | xargs -P $4 -L 1 timeout 120 python3 -I $S/user/w4.py $S/bzk-run-$1 > $S/user/f-$1-$2.txt 2>&1; touch $S/user/f-$1-$2.done
