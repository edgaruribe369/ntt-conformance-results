#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
python3 tests/check_joint_meter.py
python3 tests/check_adaptive_three.py
python3 tests/check_schur.py
