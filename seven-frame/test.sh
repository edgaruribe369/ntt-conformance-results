#!/bin/sh
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 -c 'if not __debug__: raise SystemExit("Enable assertions")'
for program in wheel certify basis seven packing; do
    result=$(python3 "$program.py")
    printf '%s\n' "$result"
    printf '%s\n' "$result" | cmp - "$program.txt"
done
