"""Deadline, delay, erasure and overload sensitivity in the slot model."""
import csv
from math import ceil, exp, expm1, fsum, inf, isclose, log, log1p
from pathlib import Path
import sys
from schedules import grid


def report(k, ts, loss):
    survival, total = 1., 0.
    for t in ts:
        total += survival
        q = -expm1(-t)
        if k > 1:
            q *= k*exp(-(k-1)*t)
        survival *= 1-(1-loss)*q
    return survival, total


def mid(n, m, B):
    return [exp(B-(j+.5)*(log(n)+2*B)/m) for j in range(m)]


def reorder(ts):
    # Bit reversal of indices, skipping positions beyond the schedule length.
    b = (len(ts)-1).bit_length()
    return [ts[i] for i in sorted(range(len(ts)), key=lambda i: f"{i:0{b}b}"[::-1])]


def main():
    n, L, loss = 4096, log(1e6), .05
    base = mid(n, 165, 1.5)
    protected = [inf]*ceil(L/-log(loss)) + list(reversed(grid(n, L/(1-2*loss))))
    balanced = reorder(base)
    assert sorted(balanced) == sorted(base)
    cases = [("descending", base), ("ascending", base[::-1]),
             ("bit_reversed", balanced), ("protected", protected)]
    rows = []
    for name, ts in cases:
        for r in (0., loss):
            worst, kstar = max((report(k, ts, r)[0], k) for k in range(1, n+1))
            row = [name, len(ts), r, kstar, worst, report(2*n, ts, r)[0]]
            row += [report(k, ts, r)[1] for k in (1, 64, n)]
            rows.append(row)
            if r == 0 or name == "protected":
                assert worst <= 1e-6
            else:
                assert worst > 1e-6
            if name in ("ascending", "bit_reversed"):
                assert isclose(rows[int(r>0)][4], worst, rel_tol=1e-10)
    fields = "order slots loss worst_k worst_failure overload_failure delay_1 delay_64 delay_4096".split()
    path = Path(__file__).with_suffix(".csv")
    if "--check" in sys.argv:
        with path.open(encoding="utf-8") as f:
            records = list(csv.reader(f))
        assert records[0] == fields
        for a, b in zip(rows, records[1:], strict=True):
            assert a[0] == b[0]
            assert all(isclose(float(x), float(y), rel_tol=1e-10)
                       for x, y in zip(a[1:], b[1:], strict=True))
    else:
        with path.open("w", encoding="utf-8", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([fields]+rows)


if __name__ == "__main__":
    main()
