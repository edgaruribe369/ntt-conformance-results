#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
python3 tests/check_coherent_obstruction.py
python3 tests/check_berezin_witness.py
python3 tests/check_integrated_caps.py
python3 tests/check_band_witness.py
