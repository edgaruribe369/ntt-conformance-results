#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python tests/check_collective_fisher.py
python tests/check_dimension_interval.py
python tests/check_product_probes.py
