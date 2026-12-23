#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
set -euo pipefail
cd "$(dirname "$0")"
python3 -B test_frontier.py | cmp - tests.json
python3 -B test_secondary.py | cmp - secondary.json
test "$(python3 -B guard_single.py)" = 37282
echo "Generated checks passed"
if [[ $# -eq 0 ]]; then exit 0; fi
python3 -B replay.py "$1" | cmp - replay.json
python3 -B guards.py "$1" | cmp - guards.json
python3 -B test_field_secondary.py "$1" | cmp - field_secondary.json
python3 -B single_field.py "$1" | cmp - single_field.json
echo "Both field replays and guards passed"
