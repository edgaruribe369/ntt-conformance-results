#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
set -euo pipefail
cd "$(dirname "$0")"
python3 -B test_pace.py | cmp - tests.json
if [ "$#" -gt 0 ]; then
  python3 -B field.py "$1" | cmp - field.json
  python3 -B tradeoff.py "$1" | cmp - tradeoff.json
  python3 -B witness.py "$1" | cmp - witness.json
fi
if [ "${REMEASURE:-0}" = 1 ]; then
  d=$(mktemp -d)
  trap 'rm -f "$d/measure"; rmdir "$d"' EXIT
  cc -O2 -Wall -Wextra handshake.c -lssl -lcrypto -o "$d/measure"
  "$d/measure" | cmp - handshake.csv
fi
printf '%s\n' 'Selected checks passed.'
