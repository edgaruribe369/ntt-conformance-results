#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
python3 tests/check_unflagged_endpoints.py
python3 tests/check_hidden_reference.py
python3 tests/check_hidden_joint.py
