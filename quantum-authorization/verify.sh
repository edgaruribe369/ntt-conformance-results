#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
set -euo pipefail
cd "$(dirname "$0")"
python3 -B test_budget.py | cmp - budget.json
echo "Generated cases passed"
if [[ $# -eq 0 ]]; then exit 0; fi
python3 -B link_trace.py "$1" | cmp - link_trace.json
python3 -B lead.py "$1" | cmp - lead.json
python3 -B independent.py "$1" | cmp - independent.json
echo "Source and independent checks passed"
python3 -B experiment.py "$1" | cmp - experiment.json
echo "Timing and budget replay passed"
