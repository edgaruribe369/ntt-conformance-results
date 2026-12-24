#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp="$(mktemp -d .test-XXXXXX)"
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
python3 -B replay.py > "$tmp/replay.json" 2> "$tmp/replay.log"
cmp replay.json "$tmp/replay.json"
cmp replay.log "$tmp/replay.log"
python3 -B independent/test_order.py > "$tmp/order.json"
cmp independent/test-results.json "$tmp/order.json"
python3 -B independent/test_pending.py > "$tmp/pending.json"
cmp independent/pending-results.json "$tmp/pending.json"
python3 -B independent/test_hypercells.py > "$tmp/hypercells.json"
cmp independent/hypercell-results.json "$tmp/hypercells.json"
python3 -B gate/gate_oracle.py > "$tmp/gate.json"
cmp gate/results.json "$tmp/gate.json"
printf '%s\n' 'PASS: topology, order, pending evidence, workflow, and gate tests match artifacts'
