#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
cd "$(dirname "$0")"
python3 -B -c 'if not __debug__: raise SystemExit("Enable Python assertions")'
python3 -B verify.py
python3 -B validation/counts.py
python3 -B validation/exhaustive.py
python3 -B validation/pairs.py
python3 -B sweep.py | cmp - sweep.txt
python3 -B replay.py | cmp - replay.csv
python3 -B validation/check_replay.py
python3 -B summary.py | cmp - summary.txt
if [[ ${FULL:-0} == 1 ]]; then
    python3 -B validation/transfer_check.py sweep.txt
    python3 -B validation/pairs.py --encode
    python3 -B measure.py | cmp - measurements.csv
fi
if [[ $# -eq 2 ]]; then
    python3 -B extract.py enron "$1" --check inputs/enron.csv
    python3 -B extract.py eu "$2" --check inputs/eu.csv
elif [[ $# -ne 0 ]]; then
    echo "Supply both numeric source paths, or neither" >&2
    exit 1
fi
echo 'Selected checks passed.'
