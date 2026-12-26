#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 -c 'if not __debug__: raise SystemExit("Enable assertions")'
python3 verify.py | cmp - catalogue.txt
echo "Exact catalogue check passed"
python3 validation/check_arithmetic.py
python3 validation/check_ring.py
python3 - <<'PY'
from limits import limits
from fractions import Fraction as Q
from score import score
assert [score(4,[x])[0] for x in range(4)]==[1,Q(-1,8),Q(-1,2),Q(-1,8)]
assert limits(4,1,4)==(2,6,Q(1,4),448)
assert limits(2,2,2)==(4,5,Q(1,4),373)
assert limits(6,1,6)==(2,12,Q(1,12),448)
assert limits(4,2,2)==(4,20,Q(1,4),373)
assert limits(4,2,4)==(4,20,Q(1,16),373)
for d,m in [(4,1),(2,2),(6,1),(4,2),(2,4),(16,1),(6,2)]:
    print(d,m,*limits(d,m,d))
PY
if [[ ${FULL:-0} == 1 ]]; then
    python3 validation/check_blocks.py --lp
    for f in dense memory rank_dense witness; do
        python3 validation/"$f".py --residuals
    done
else
    python3 validation/check_blocks.py
fi
echo "All selected checks passed"
