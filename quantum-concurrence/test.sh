#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d ./cc-check.XXXXXXXX)
trap 'rm -rf "$tmp"' EXIT
for name in envelope axial quadratic joint witness memory shared
do
    echo "Checking $name"
    python3 "$name.py" > "$tmp/$name.txt"
    diff -u "$name.txt" "$tmp/$name.txt"
done
mkdir "$tmp/paper"
cp figures.py envelope.py "$tmp/"
(cd "$tmp" && python3 -B figures.py)
for name in scale_plot memory_plot
do
    echo "Checking $name"
    diff -u "paper/$name.tex" "$tmp/paper/$name.tex"
done
echo "All checks passed."
