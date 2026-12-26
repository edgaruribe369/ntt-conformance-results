#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 -c 'if not __debug__: raise SystemExit("Enable assertions")'
tmp=$(mktemp -d ./run.XXXXXXXX)
trap 'rm -rf "$tmp"' EXIT
if [[ ${TLS:-0} == 1 ]]; then
    cc -O2 -Wall -Wextra -Wno-unused-parameter -Werror measure.c -lssl -lcrypto -o "$tmp/measure"
    for i in 1 2 3; do "$tmp/measure" | cmp - flights.csv; done
fi
if [[ $# -eq 1 ]]; then
    python3 inputs/chains.py "$1" | cmp - inputs/chains.csv
    python3 inputs/metadata.py "$1" | cmp - inputs/metadata.csv
    python3 inputs/metadata.py --terms "$1" | cmp - inputs/terms.csv
fi
python3 paths.py | cmp - paths.csv
python3 validation/validate_paths.py
python3 validation/check_layout.py
python3 validation/check_game.py
python3 verify.py
cp study.py paths.py policy.py flights.csv "$tmp/"
mkdir "$tmp/inputs"
cp inputs/metadata.csv "$tmp/inputs/"
(cd "$tmp" && python3 study.py)
cmp "$tmp/games.csv" games.csv
cmp "$tmp/layout.csv" layout.csv
python3 report.py | cmp - report.txt
python3 compare.py 1263 2400
python3 compare.py 1263 2400 --server 11336 11391
echo "All selected checks passed."
