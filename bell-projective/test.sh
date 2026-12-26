#!/bin/sh
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 -c 'if not __debug__: raise SystemExit("Enable assertions")'
sectors=$(python3 rotations.py)
printf '%s\n' "$sectors" | cmp - sectors.txt
traces=$(python3 check.py)
printf '%s\n' "$traces" | head -4 | cmp - sectors.txt
printf '%s\n' "$traces" | tail -4
python3 direct.py
python3 choice.py
python3 simulate.py
