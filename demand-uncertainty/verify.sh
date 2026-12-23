#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
set -euo pipefail
cd "$(dirname "$0")"
python3 -B test_meter.py | cmp - meter_checks.json
python3 -B test_joint.py | cmp - joint_checks.json
python3 -B test_independent.py | cmp - independent_checks.json
python3 -B - <<'PYTEST'
import json, feedback, burst
from pathlib import Path
if burst.oracle()!=json.loads(Path('burst.json').read_text())['cases']:
    raise ArithmeticError('burst test count')
if feedback.tests()!=json.loads(Path('feedback.json').read_text())['tests']:
    raise ArithmeticError('feedback test count')
PYTEST
echo "All generated cases passed"
if [[ "$#" == 0 ]]; then exit 0; fi
if [[ "$#" != 1 ]]; then echo 'Usage: bash verify.sh [input-directory]' >&2;exit 2;fi
for test in cambridge cam_bounds meter_rail study resolution phase burst feedback; do
  python3 -B "$test.py" "$1" | cmp - "$test.json"
  echo "$test passed"
done
