#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 -c 'if not __debug__: raise SystemExit("Enable assertions")'
python3 fleet_oracle.py
python3 robust.py
python3 inverse.py
python3 plan.py 3540 3600 3599 120 | grep -qx "minimum V 7080"
python3 check.py | cmp - summary.txt
if [[ ${REPLAY:-0} == 1 ]]; then python3 experiment.py | cmp - stress.csv; python3 independent_stress.py; fi
if [[ ${SIGN:-0} == 1 ]]; then python3 measure.py | cmp - sizes.csv; fi
if [[ $# -eq 1 ]]; then python3 inputs/extract.py "$1" | cmp - inputs/observations.csv; fi
echo "All selected checks passed."
