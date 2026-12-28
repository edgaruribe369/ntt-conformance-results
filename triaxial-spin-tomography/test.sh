#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m unittest discover -s tests -p 'check_*.py' -v
if [ "$#" -eq 1 ] && [ "$1" = --examples ]; then
    python3 -u tests/check_triaxial_spin.py --examples
fi
if [ "$#" -eq 1 ] && [ "$1" = --large ]; then
    python3 -u tests/check_triaxial_spin.py --large
fi
