#!/bin/sh
set -eu
cd "$(dirname "$0")"
work="$(mktemp -d .replay-XXXXXX)"
trap 'rm -rf "$work"' EXIT HUP INT TERM
python3 -B test_compiler.py > "$work/compiler.json"
cmp "$work/compiler.json" compiler-results.json
python3 -B independent/check.py > "$work/independent.json"
cmp "$work/independent.json" independent/results.json
python3 -B fixture/replay.py
printf '%s\n' 'PASS: compiler, independent finite-field model checks, and local ML-KEM replay'
