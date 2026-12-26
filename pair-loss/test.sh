#!/bin/sh
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
python3 -c 'if not __debug__: raise SystemExit("Enable assertions")'
python3 validate.py
python3 independent.py
python3 layout.py path.csv path.csv --cycles 60000
python3 layout.py path.csv shift.csv
