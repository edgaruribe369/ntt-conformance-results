#!/bin/sh
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d ./local-build.XXXXXXXX)
trap 'rm -rf "$work"' EXIT INT TERM
cc -O2 -Wall -Wextra -Werror fixture.c $(pkg-config --cflags --libs openssl) -o "$work/fixture"
"$work/fixture" 5 > "$work/observations.csv" 2> "$work/run.log"
python3 verify.py "$work/observations.csv" > "$work/matrix.json"
cmp observations.csv "$work/observations.csv"
cmp run.log "$work/run.log"
cmp matrix.json "$work/matrix.json"
"$work/fixture" 5 priority > "$work/priority_observations.csv" 2> "$work/priority_run.log"
python3 verify.py "$work/priority_observations.csv" > "$work/priority_matrix.json"
cmp priority_observations.csv "$work/priority_observations.csv"
cmp priority_run.log "$work/priority_run.log"
cmp priority_matrix.json "$work/priority_matrix.json"
echo 'PASS: fresh randomized credentials; observations, matrix and run log reproduce bit-for-bit.'
