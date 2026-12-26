#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d ./flags-check.XXXXXXXX)
trap 'rm -rf "$tmp"' EXIT
for s in checks three count_budget count_lp weyl_lp affine weak; do
    echo "Running $s"
    python3 "$s.py" > "$tmp/$s"
    case "$s" in
        count_lp|weak)
            python3 - "$s" "$tmp/$s" <<'PY'
import csv, sys
from pathlib import Path
name, path = sys.argv[1:]
new = Path(path).read_text().splitlines()
old = Path(name + ('.csv' if name=='weak' else '.txt')).read_text().splitlines()
assert len(new)==len(old)
if name=='weak':
    assert new[0]==old[0]
    for a,b in zip(csv.reader(new[1:]),csv.reader(old[1:])):
        assert a[:4]==b[:4] and len(a)==len(b)==10
        assert max(abs(float(x)-float(y)) for x,y in zip(a[4:],b[4:]))<3e-8
else:
    assert new[-1]==old[-1]
    for a,b in zip(new[:-1],old[:-1]):
        label,x=a.rsplit(' ',1)
        expected,y=b.rsplit(' ',1)
        assert label==expected and abs(float(x)-float(y))<3e-10
PY
            ;;
        *) diff -u "$s.txt" "$tmp/$s" ;;
    esac
done
for name in curves phases; do
    python3 "$name.py" > "$tmp/$name.tex"
    diff -u "paper/$name.tex" "$tmp/$name.tex"
done
echo "All checks and figure comparisons passed."
