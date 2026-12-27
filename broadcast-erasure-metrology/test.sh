#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python tests/check_flagged_rank.py
python tests/check_multiparameter_erasure.py
python tests/check_joint_erasure.py
