#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
python3 -c 'if not __debug__: raise SystemExit("Enable assertions")'
python3 list_check.py | cmp - early.csv
python3 list_check.py --late | cmp - late.csv
python3 profile.py | cmp - paper/profile.tex
python3 memory.py
python3 audit.py
