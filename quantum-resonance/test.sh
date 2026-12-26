#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d ./reproduce.XXXXXXXXXX)
trap 'rm -rf "$tmp"' EXIT
python3 sharp.py
for name in small_counts certify jitter
do
    python3 "$name.py" > "$tmp/actual"
    if [ "$name" = "certify" ]; then table=certificate; else table=$name; fi
    diff -u "$table.txt" "$tmp/actual"
    cat "$tmp/actual"
done
cp finite.py check_finite.py contrast.py run_finite.sh profile.py figure.py count_law.py "$tmp/"
(cd "$tmp" && sh run_finite.sh && python3 profile.py && python3 count_law.py > counts.csv && python3 figure.py > phase.tex)
python3 - "$tmp" <<'PY'
import csv, sys, re
from pathlib import Path
data = Path(sys.argv[1])
for name in ['sums.csv','contrast.csv','predictions.csv','counts.csv']:
    def rows(p):
        with p.open() as f:
            return list(csv.reader(f))
    a,b = rows(data/name), rows(Path(name))
    assert len(a)==len(b) and a[0]==b[0],name
    for x, y in zip(a[1:],b[1:]):
        assert len(x)==len(y) and x[0]==y[0],(name,x,y)
        for i,(p,q) in enumerate(zip(x[1:],y[1:]),1):
            tol = 2e-8 if name=="counts.csv" or 'scaled' in a[0][i] or 'residual' in a[0][i] else 5e-11
            assert abs(float(p)-float(q)) < tol,(name,i,p,q)
    print(name, len(a)-1,'replicated rows')
def points(path):
    return [float(x) for x in re.findall(r'-?\d+(?:\.\d+)?',path.read_text())]
a,b = points(data/'phase.tex'), points(Path('paper/phase.tex'))
assert len(a)==len(b) and max(abs(p-q) for p,q in zip(a,b)) < .002
print('Figure coordinates and all tests passed.')
PY
