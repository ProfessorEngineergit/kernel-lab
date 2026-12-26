# e2e2.sh <tag> <kernel> <port> <file:line>…: browser tests one after another, own server
S=/tmp/kl; cd /opt/bezier; T=$1; K=$2; P=$3; shift 3; rm -f $S/$T.done
[ $K = bzk ] && export VITE_KERNEL=bzk
E2E_PORT=$P npx playwright test "$@" -c playwright.lab.config.ts --project=chromium --workers=1 --trace off --output=$S/$T-out --reporter=list > $S/$T.log 2>&1; touch $S/$T.done
