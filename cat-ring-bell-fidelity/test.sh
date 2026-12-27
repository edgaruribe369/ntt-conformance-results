#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d ./test-output.XXXXXXXX)
trap 'rm -rf "$tmp"' EXIT
python3 check_fidelity_cycle.py > "$tmp/check_fidelity_cycle.txt"
diff -u check_fidelity_cycle.txt "$tmp/check_fidelity_cycle.txt"
cat "$tmp/check_fidelity_cycle.txt"

