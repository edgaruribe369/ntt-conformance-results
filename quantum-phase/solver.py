"""Certified branch values for W-state phase runs, with no external packages.

All returned intervals enclose G - n(n-2), in units of 10^(-30).
Use python3 solver.py to reproduce the full scan.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction
from functools import lru_cache

R = 10**30


def check(ok):
    if not ok:
        raise ArithmeticError("Phase certificate failed")


def atan_bounds(x):
    a = sum(Fraction((-1)**j, (2*j+1)*x**(2*j+1)) for j in range(30))
    return a, a + Fraction(1, 61*x**61)


lo, hi = atan_bounds(5)
a, b = atan_bounds(239)
PI = (16*lo - 4*b)*R // 1
check((16*hi - 4*a)*R < PI+1)


@lru_cache(maxsize=512)
def trig(x):
    # Sine and cosine at x/R, Taylor series through degree 30.
    check(abs(x)+2 <= R)
    s, c, term = 0, R, R
    for j in range(1, 31):
        term = (term*x)//(R*j)
        if j % 4 < 2:
            if j % 2:
                s += term
            else:
                c += term
        elif j % 2:
            s -= term
        else:
            c -= term
    return s, c


def run(length, sign, radius):
    # Omit identical copies at the center of a long constant run.
    size = min(length, 2*radius+1)
    copies = [1]*size
    copies[size//2] += length-size
    return [sign]*size, copies


def certify(n, m):
    """One branch, with m plus signs followed by n-m minus signs."""
    check(n > 10 and 0 < m < n)
    k = n-2
    w = PI if n % 2 else 0
    steps = 24 if n < 100 else 5 if n < 1000 else 2
    plus, left = run(m, 1, steps+2)
    minus, right = run(n-m, -1, steps+2)
    s, weight = plus+minus, left+right
    size = len(s)
    q = [2*R*(i+j)//k for i, j in zip(s, s[1:]+s[:1])]

    def total(v):
        return sum(x*y for x, y in zip(weight, v))

    for iteration in range(steps+1):
        # Exact centered d_i is q_i/R + (w_exact - sum(q)/R)/n.
        offset = w-total(q)
        d = [n*x+offset for x in q]
        angle = [trig(x//n) for x in d]
        half = [trig((d[i]+d[i-1])//(2*n)) for i in range(size)]
        z = [2*sign*y for sign, (_, y) in zip(s, half)]
        grad = [-k*x+y+v for (x, _), y, v in zip(angle, z, z[1:]+z[:1])]
        if iteration < steps:
            q = [x+g//k for x, g in zip(q, grad)]

    # At the final iterate every repeated coordinate has the recorded
    # two neighbors. No assumption about the convergence rate is needed.
    for i, count in enumerate(weight):
        if count > 1:
            check(0 < i < size-1 and s[i-1] == s[i] == s[i+1]
                  and q[i-1] == q[i] == q[i+1])
    value = total([k*(c-R)+4*sign*y for (_, c), sign, (y, _) in zip(angle, s, half)])
    err = 40*(k+4)
    gsum = total(grad)
    numerator = total([(abs(n*g-gsum)+2*n*err)**2 for g in grad])
    denom = n*n*R*(k-8)
    tail = (numerator + denom-1)//denom
    return value-n*err, value+n*err+tail


def branches(n):
    if n % 2 == 0:
        check(n >= 14)
        return n//2, [n//2]
    check(n >= 29)
    x = 4*n*R + (n-2)*PI
    check(x//(4*R) == (x+n-2)//(4*R))
    m = x//(8*R)
    return (x+4*R)//(8*R), [m, m+1]


def main():
    lengths = list(range(14, 101, 2)) + list(range(29, 20001, 2))
    flips = []
    count = 0
    width = 0
    for n in lengths:
        rounded, candidates = branches(n)
        intervals = {m: certify(n, m) for m in candidates}
        width = max(width, max(hi-lo for lo, hi in intervals.values()))
        count += len(intervals)
        if n in (14, 35):
            for m, (lo, hi) in intervals.items():
                print(n, "m", m, "gain over nk x 10^15 in", lo//10**15, -(-hi//10**15))
        winner = max(intervals, key=lambda m: intervals[m][0])
        for m in intervals:
            if winner != m:
                check(intervals[winner][0] > intervals[m][1])
        if winner != rounded:
            flips.append(n)
            low = intervals[winner][0]-intervals[rounded][1]
            high = intervals[winner][1]-intervals[rounded][0]
            # Round outward to units of 10^(-15).
            print(n, "rounded", rounded, "winner", winner,
                  "gain difference x 10^15 in", low//10**15, -(-high//10**15))
    check(flips == [35, 249, 687, 1591])
    check(width < 10**12)
    print(len(lengths), "lengths,", count, "branches, all widths below 1e-18")


if __name__ == "__main__":
    main()
