#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
python3 -c 'if not __debug__: raise SystemExit("Enable assertions")'
python3 certificate.py | cmp - exact.csv
python3 interval.py
python3 tail.py
python3 validate.py
python3 graph.py
python3 memory.py
python3 check.py
