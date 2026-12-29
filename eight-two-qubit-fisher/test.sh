#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 -m unittest discover -s tests -p 'check_eight*.py' -v
if [ "$#" -eq 1 ] && [ "$1" = --examples ]; then
    python3 tests/check_eight_scores.py --examples
fi
