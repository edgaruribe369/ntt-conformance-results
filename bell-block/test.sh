#!/bin/sh
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 -c 'if not __debug__: raise SystemExit("Enable assertions")'
first=$(python3 verify.py)
second=$(python3 seven.py)
printf '%s\n' "$first" "$second" | cmp - results.txt
echo "Exact results reproduced"
python3 qubit.py
