"""Worst-case consistency margins. Hypothetical, simultaneous trace bounds."""
import csv
import math
import sys
from pathlib import Path


def entropy(probs):
    return sum(-p*math.log2(p) for p in probs if p > 0)


def continuity(t, r):
    d = 2**r
    x = min(t, 1-1/d)
    return entropy([x, 1-x]) + x*math.log2(d-1)


def margins(t):
    s1, s2, s3 = (continuity(t, r) for r in (1, 2, 3))
    z = 5*s1 + 12*s2 + 5*s3
    h = s1+s2
    return (z, h, z+17200000*h, z+35696*h, z+35801*h, z+151*h)


def solve(j, y):
    a, b = 0., .5
    for _ in range(110):
        c = (a+b)/2
        if margins(c)[j] > y:
            b = c
        else:
            a = c
    return a, b


def main():
    a, b = (1/2, 1/2, 0), (2/3, 1/6, 1/6)
    for spec in (a, b):
        assert math.isclose(sum(p*p for p in spec), .5)
    assert entropy(a) == 1 and math.isclose(entropy(b), 1.2516291673878228)
    assert all(abs(continuity(1, r)-r) < 1e-14 for r in (1, 2, 3))
    assert margins(0) == (0,)*6
    header = ["trace_cap", "ZY", "directed", "note", "Lean_max", "Lean_avg", "Peng_cond"]
    rows = []
    for t in (1e-3, 1e-4, 1e-5, 1e-6, 1e-8, 1e-10, 1e-12):
        rows.append([format(v, ".10g") for v in (t, *margins(t))])
    for j in (2, 3, 4, 5):
        lo, hi = solve(j, .01)
        assert margins(lo)[j] <= .01 <= margins(hi)[j]
        print(header[j+1], "trace cap for 0.01 bit", format(lo, ".6g"))
    target = Path(__file__).with_suffix(".csv")
    if "--check" in sys.argv:
        with target.open(encoding="utf-8") as f:
            given = list(csv.reader(f))
        assert given[0] == header and len(given) == len(rows)+1
        for a, b in zip(given[1:], rows, strict=True):
            assert all(math.isclose(float(x), float(y), rel_tol=1e-9)
                       for x, y in zip(a, b, strict=True))
    else:
        with target.open("w", encoding="utf-8", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([header]+rows)


if __name__ == "__main__":
    main()
