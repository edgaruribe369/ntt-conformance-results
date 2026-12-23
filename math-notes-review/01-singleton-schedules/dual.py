"""Finite lower bounds via an interval dual. Python 3.10+, integers only."""
from fractions import Fraction
from functools import lru_cache
from math import ceil
from pathlib import Path
import csv
import sys

S = 1 << 60
GRID = 1 << 19
R = 26


def up(a, b):
    return (a+b-1)//b


@lru_cache(maxsize=None)
def f_upper(u):
    """Round -log(1-u/GRID) upward in units of 1/S, for 0 <= u/GRID <= .5."""
    assert 0 <= u <= GRID//2
    if not u:
        return 0
    power, result = S, 0
    for r in range(1, R+1):
        power = up(power*u, GRID)
        result += up(power, r)
    return result + up(S, (R+1) << R)


def log10_lower():
    # log(10) = 3 log(2) + log(5/4) and log(x) = 2 atanh((x-1)/(x+1)).
    return sum(2*Fraction(3*9**r + 3**r, (3*9)**r*r) for r in range(1, 42, 2))


def cells(n, resolution):
    # All k in [2,n] have a unimodal success law with maximum at p=1/k.
    a = 0
    b = S//n
    while True:
        yield a, b
        if b == S//2:
            break
        a, b = b, min(S//2, up(b*(resolution+1), resolution))


def dual(n, resolution=128):
    """Return an upper bound on max_p sum_{k>=2} f_k(p)/k, scaled by S."""
    assert 2 <= n <= S and resolution > 0
    maximum = 0
    count = 0
    for a, b in cells(n, resolution):
        count += 1
        # Each row starts at k=1 with the endpoint probabilities p.
        left, right = a, b
        score = 0
        for k in range(2, n+1):
            left = up(left*(S-a), S)
            right = up(right*(S-b), S)
            if k*b <= S:
                q = k*right
            elif k*a >= S:
                q = k*left
            else:
                # Peak attained inside this cell. Round each multiplication up.
                q = S
                for _ in range(k-1):
                    q = up(q*(k-1), k)
            # The exact peak is at most 1/2 since (1+1/(k-1))**(k-1) >= 2.
            u = min(GRID//2, up(q*GRID, S))
            score += up(f_upper(u), k)
        maximum = max(maximum, score)
    return maximum, count


def rows():
    z = log10_lower()
    assert Fraction("2.302585092994") < z < Fraction("2.302585092995")
    for n in (64, 1024, 4096):
        bound, count = dual(n)
        # Check an independent, coarse analytic bound for consistency.
        assert bound < Fraction(1387, 1000)*S
        for d in (2, 6, 12):
            h = sum(S//k for k in range(2, n+1))
            yield n, d, count, bound, S, ceil(d*z*h/bound)


if __name__ == "__main__":
    result = list(rows())
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["n", "decimal_digits", "cells", "upper_units", "scale", "slot_floor"])
    writer.writerows(result)
    expected = Path(__file__).with_name("dual.csv")
    if "--check" in sys.argv:
        with expected.open(encoding="utf-8") as f:
            records = [tuple(map(int, row)) for row in list(csv.reader(f))[1:]]
        if records != result:
            raise SystemExit("Recomputed rows disagree with dual.csv")
