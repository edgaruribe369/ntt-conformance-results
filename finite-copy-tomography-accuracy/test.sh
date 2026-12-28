#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
python3 tests/check_fejer_readout.py
python3 tests/check_certified_grid.py
python3 tests/check_residual_sparsification.py
