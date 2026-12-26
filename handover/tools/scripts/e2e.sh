S=/tmp/kl; cd /opt/bezier
env ${3:+E2E_BASE=$3} E2E_PORT=$2 PLAYWRIGHT_JSON_OUTPUT_NAME=$S/$1.json npx playwright test ${SPEC:-} -c playwright.lab.config.ts --project=chromium --workers=2 --output=$S/$1-out --reporter=json,list > $S/$1.log 2>&1; touch $S/$1.done
