#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
python3 tests/check_shape_information.py
python3 tests/check_independent.py
python3 tests/check_poisson_erasure.py
python3 tests/check_covariant_seeds.py
