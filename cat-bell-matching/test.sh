#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")/tests"
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 validate_broadcast.py
python3 validate_matching.py
python3 check_pentagon_constants.py
python3 check_shifted_random.py
python3 check_quartic_independent.py
python3 fidelity_seven.py --full-state
