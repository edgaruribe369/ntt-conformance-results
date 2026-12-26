#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
python3 -c 'if not __debug__: raise SystemExit("Enable assertions")'
python3 million.py | cmp - million.csv
python3 figure.py | cmp - paper/area.tex
python3 check.py
