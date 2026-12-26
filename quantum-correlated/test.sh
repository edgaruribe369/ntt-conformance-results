#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
tmp=$(mktemp -d ./correlated-test.XXXXXXXX)
trap 'rm -rf "$tmp"' EXIT
for name in subtrees cycles coherent certificates penalty
do
    echo "Checking $name"
    python3 "$name.py" > "$tmp/$name.txt"
    diff -u "$name.txt" "$tmp/$name.txt"
done
mkdir "$tmp/paper"
cp figures.py coherent.py certificates.py "$tmp/"
(cd "$tmp" && python3 -B figures.py)
for name in cycles
do
    echo "Checking $name"
    diff -u "paper/$name.tex" "$tmp/paper/$name.tex"
done
echo "All checks passed."
