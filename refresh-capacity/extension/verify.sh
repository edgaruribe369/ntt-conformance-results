#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
set -euo pipefail
cd "$(dirname "$0")"
python3 -B test_reserve.py | cmp - tests.json
if [ "${REMEASURE:-0}" = 1 ]; then
    d=$(mktemp -d)
    trap 'rm -f "$d/offer"; rmdir "$d"' EXIT
    cc -O2 -Wall -Wextra offer.c -lssl -lcrypto -o "$d/offer"
    "$d/offer" | cmp - offer.csv
fi
if [ "$#" -gt 0 ]; then
    for name in replay second saturation spacing; do
        target="$name.json"
        if [ "$name" = replay ]; then target=results.json; fi
        python3 -B "$name.py" "$1" | cmp - "$target"
    done
fi
printf '%s\n' 'Selected checks passed.'
