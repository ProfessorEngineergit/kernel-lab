#!/bin/bash
# e2e1.sh <tag> <file:line>…: browser tests one after another
S=/tmp/kl; cd /opt/bezier; T=$1; shift
rm -f $S/$T.done
E2E_BASE=http://localhost:5174 E2E_PORT=5174 npx playwright test "$@" -c playwright.lab.config.ts --project=chromium --workers=1 --output=$S/$T-out --reporter=list > $S/$T.log 2>&1; touch $S/$T.done
