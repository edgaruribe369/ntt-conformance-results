#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
cd "$(dirname "$0")"
python3 -B -c 'if not __debug__: raise SystemExit("Enable Python assertions")'
scratch=$(mktemp -d ./checks.XXXXXXXX)
trap 'rm -rf "$scratch"' EXIT
if [[ $# -gt 0 ]]; then
    python3 -B validation/verify_inputs.py "$1" inputs
fi
if [[ ${SIGN:-0} == 1 ]]; then
    cc -Wall -Wextra -Werror -O2 measure.c -lcrypto -o "$scratch/measure"
    cc -Wall -Wextra -Werror -O2 -DPUBLIC_STREAM measure.c -lcrypto -o "$scratch/public"
fi
for name in thawte incommon symantec; do
    input="inputs/$name.csv"
    output="measurements/$name.csv"
    python3 -B validation/audit.py "$output" "$input"
    if [[ $# -gt 0 ]]; then
        python3 -B extract.py "$1" "$name" | cmp - "$input"
    fi
    if [[ ${SIGN:-0} == 1 ]]; then
        "$scratch/measure" "$input" | cmp - "$output"
        "$scratch/public" "$input" | python3 -B validation/read_stream.py "$output"
    fi
done
python3 -B validation/direct_check.py .
python3 -B study.py | cmp - results.json
python3 -B validation/menu_check.py .
python3 -B validation/shift_check.py . | cmp - shifts.txt
python3 -B stress.py | cmp - stress.txt
python3 -B validation/stress_check.py . | cmp - stress.txt
python3 -B edits.py | cmp - edits.txt
python3 -B validation/edit_check.py . | cmp - edits.txt
python3 -B report.py | cmp - report.txt
if [[ ${DENSE:-0} == 1 ]]; then
    python3 -B dense.py | cmp - dense.json
    python3 -B validation/dense_check.py .
fi
echo "All selected checks passed."
