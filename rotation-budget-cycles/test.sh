#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d ./test-output.XXXXXXXX)
trap 'rm -rf "$tmp"' EXIT
python3 check_rotation_budget.py > "$tmp/check_rotation_budget.txt"
diff -u check_rotation_budget.txt "$tmp/check_rotation_budget.txt"
cat "$tmp/check_rotation_budget.txt"

