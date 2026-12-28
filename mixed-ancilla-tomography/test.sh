#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
python3 tests/check_flag_obstruction.py
python3 tests/check_qutrit_certificate.py
python3 tests/check_ancilla_layers.py
