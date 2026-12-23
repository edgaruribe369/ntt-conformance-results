# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent exact tests for a marginal cap on exogenous reset probabilities."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from json import dumps


def mixture_checks():
    """Enumerate joint reset laws with denominators 2, 3 and 4 on small grids.

    Each fresh target is one of n equally likely cells. Count all outcomes
    using integer multiplicities, including unused draws after the first attempt.
    """
    calendars = laws = visits = sharp = 0
    for n in range(1, 7):
        for grid in range(1 << (n-1)):
            calendars += 1
            q = [0] + [i for i in range(1, n) if grid >> (i-1) & 1] + [n]
            m = len(q)-1
            patterns = range(1 << (m-1))   # first draw is always fresh
            counts = []
            for mask in patterns:
                remaining = [1] * n
                row = []
                for i in range(1, m+1):
                    if i > 1:
                        if mask & (1 << (i-2)):
                            remaining = [sum(remaining)] * n
                        else:
                            remaining = [v*n for v in remaining]
                    row.append(sum(remaining[:q[i]]) * n**(m-i))
                    remaining[:q[i]] = [0] * q[i]
                assert sum(row) == n**m
                counts.append(row)
            for den in (2, 3, 4):
                for law in combinations_with_replacement(patterns, den):
                    laws += 1
                    for i, (x, y) in enumerate(zip(q, q[1:])):
                        # Use the actual reset probability at this visit.
                        num = sum(bool(mask & (1 << (i-1))) for mask in law) if i else 0
                        predicted = den * (y-x) * n + num * x * (n-y)
                        observed = sum(counts[mask][i] for mask in law)
                        assert observed*n*n <= predicted*n**m
                        visits += 1
                # Put all allowed reset probability on a single designated visit.
                for num in range(1, den+1):
                    for i, (x, y) in enumerate(zip(q, q[1:])):
                        mask = (1 << (i-1)) if i else 0
                        total = (den-num)*counts[0][i] + num*counts[mask][i]
                        target = den*(y-x)*n + num*x*(n-y)
                        assert total*n*n == target*n**m
                        sharp += 1
    return dict(calendars=calendars, joint_laws_with_repetitions=laws,
                visit_bounds=visits, equality_cases=sharp)


def reachable(m, gap, alpha, peak):
    """Forward maximal step, in original coordinates using integer ratios."""
    a, b = alpha.numerator, alpha.denominator
    g, h = gap.numerator, gap.denominator
    k, t = peak.numerator, peak.denominator
    x, y = 0, 1
    for _ in range(m):
        # (c+(1-alpha)*u)/(1-alpha*u), with u = x/y
        top = k*b*y + t*(b-a)*x
        bottom = t*(b*y - a*x)
        if top*y*h <= (x*h + g*y)*bottom:
            x, y = top, bottom
        else:
            x, y = x*h + g*y, y*h
        if x >= y:
            return True
    return False


def spectral_exclusion(m, gap, alpha, peak):
    """True if any weighted path certifies that peak is too small.

    Leading minors test positive definiteness of D - sqrt(c') A.
    Scale the matrix by (2-alpha)*b*h*t to use only integers.
    """
    a, b = alpha.numerator, alpha.denominator
    g, h = gap.numerator, gap.denominator
    k, t = peak.numerator, peak.denominator
    interior = (2*b - a)*h*t
    off_squared = ((b-a)*t + a*k)*b*h*h*t
    for j in range((m+1)//2):
        if 2*j*g >= h:
            break
        boundary = (b*h - a*j*g)*t
        left, right = 1, boundary
        edges = m - 2*j
        for i in range(1, edges+1):
            diag = boundary if i == edges else interior
            left, right = right, diag*right - off_squared*left
            if right <= 0:
                break
        else:
            return True
    return False


def compare(m, gap, alpha, bits=44):
    n = 1 << bits
    a, b = 0, n
    while b-a > 1:
        k = (a+b)//2
        if reachable(m, gap, alpha, F(k, n)):
            b = k
        else:
            a = k
    lo, hi = F(a, n), F(b, n)
    assert not reachable(m, gap, alpha, lo)
    assert reachable(m, gap, alpha, hi)
    assert spectral_exclusion(m, gap, alpha, lo)
    assert not spectral_exclusion(m, gap, alpha, hi)
    assert F(1, m) <= hi and lo < F(1, m) + alpha/4
    if gap*m == 1:
        exact = F(1, m) + alpha * F((m-1)**2//4, m*m)
        assert lo < exact <= hi
    return lo, hi


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    limits = (F(1, 10**6), F(1, 100), F(1, 9), F(1, 4), F(1, 2),
              F(7, 10), F(9, 10), F(1))
    gaps = {F(i, n) for n in range(1, 12) for i in range(1, n+1)}
    cases = {(m, d) for m in range(1, 20) for d in gaps if d*m >= 1}
    cases.update((m, F(1, m)) for m in range(1, 49))
    cases.update({(24, F(1, 12)), (48, F(1, 24))})
    examples = []
    for m, gap in sorted(cases):
        last = F(0)
        for alpha in limits:
            lo, hi = compare(m, gap, alpha)
            assert last <= lo
            last = lo
            if m == 24 and gap == F(1, 12):
                examples.append(dict(alpha=str(alpha), open_lower=str(lo), upper=str(hi)))
    print(dumps(dict(**mixture_checks(), limits=list(map(str, limits)),
                     gap_count_pairs=len(cases), dyadic_brackets=len(cases)*len(limits),
                     bracket_width="2^-44", forced=len(limits)*48,
                     examples_m24_gap_one_twelfth=examples), indent=2))


if __name__ == "__main__":
    main()
