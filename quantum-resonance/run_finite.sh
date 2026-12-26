#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
# Run from the directory containing finite.py.
set -eu
python3 check_finite.py
python3 finite.py > sums.csv
python3 contrast.py > contrast.csv
