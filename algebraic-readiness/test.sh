#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp="$(mktemp -d .test-XXXXXX)"
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
python3 -B fundamentals-prior/verify.py > "$tmp/prior.json"
cmp fundamentals-prior/results.json "$tmp/prior.json"
python3 -B fundamentals-core/check.py > "$tmp/core.json"
cmp fundamentals-core/results.json "$tmp/core.json"
python3 -B fundamentals-replay/replay.py > "$tmp/replay.json" 2> "$tmp/replay.log"
cmp fundamentals-replay/results.json "$tmp/replay.json"
cmp fundamentals-replay/results.log "$tmp/replay.log"
python3 -B fundamentals-replay/core_check.py > "$tmp/core-replay.json"
cmp fundamentals-replay/core_check.json "$tmp/core-replay.json"
python3 -B fundamentals-replay/receipt_control.py > "$tmp/receipt.json"
cmp fundamentals-replay/receipt_control.json "$tmp/receipt.json"
python3 -B fundamentals-parametric/check.py > "$tmp/parametric.json"
cmp fundamentals-parametric/results.json "$tmp/parametric.json"
python3 -B fundamentals-monomial/check.py > "$tmp/monomial.json"
cmp fundamentals-monomial/results.json "$tmp/monomial.json"
python3 -B fundamentals-monomial/replay_frontier.py > "$tmp/monomial-replay.json" 2> "$tmp/monomial-replay.log"
cmp fundamentals-monomial/replay.json "$tmp/monomial-replay.json"
cmp fundamentals-monomial/replay.log "$tmp/monomial-replay.log"
printf '%s\n' 'PASS: exact gate/evidence, forced core, public structural input replay and negative receipt control'
