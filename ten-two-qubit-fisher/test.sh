#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 -m unittest discover -s tests -p 'check_*.py' -v
if [ "$#" -eq 1 ] && [ "$1" = --examples ]; then
    python3 tests/check_ten_scores.py --examples
    python3 tests/check_pauli_census_independent.py --examples
fi
