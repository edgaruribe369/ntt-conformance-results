# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Run beside minimax.py. Only cosine comparisons use floating point."""
from fractions import Fraction as F
from itertools import product
from json import dumps
from math import cos, pi, sqrt
from minimax import synchronized


def literal_tests():
    """Each integer draw labels a uniform cell with fixed decisions."""
    grids = pairs = scenarios = 0
    for n in range(1, 12):
        for mask in range(1 << (n - 1)):
            q = [0] + [k for k in range(1, n) if mask >> (k-1) & 1] + [n]
            worst = [0] * len(q)
            # r = len(q) means no reset. Otherwise reset before visit r.
            for r in range(1, len(q) + 1):
                counts = [0] * len(q)
                for old, fresh in product(range(n), repeat=2):
                    for i in range(1, len(q)):
                        if (old if i < r else fresh) < q[i]:
                            counts[i] += 1
                            break
                assert sum(counts) == n * n
                if r == len(q):
                    assert counts[1:] == [n * (b - a) for a, b in zip(q, q[1:])]
                worst = list(map(max, worst, counts))
                pairs += n * n
                scenarios += 1
            assert worst[1:] == [(n - a) * b for a, b in zip(q, q[1:])]
            grids += 1
    return dict(grids=grids, reset_or_hold_calendars=scenarios, draw_pairs=pairs)


def reset_patterns():
    """Count the surviving clients by cell, over every exogenous reset pattern."""
    patterns = 0
    for n in range(1, 12):
        for mask in range(1 << (n-1)):
            q = [k for k in range(1, n) if mask >> (k-1) & 1] + [n]
            for refresh in range(1 << (len(q)-1)):
                alive = [1] * n
                scale, prev = n, 0
                for i, u in enumerate(q):
                    if i and refresh >> (i-1) & 1:
                        alive = [sum(alive)] * n
                        scale *= n
                    attempts = sum(alive[:u])
                    assert attempts * n * n <= scale * (n-prev) * u
                    alive[:u] = [0] * u
                    prev = u
                assert sum(alive) == 0
                patterns += 1
    return patterns


def path_lower_excludes(m, d, cap):
    """Is cap strictly below any weighted-path spectral bound?

    Test positive definiteness of D - sqrt(cap)*A by leading minors.
    For d = g/h and cap = a/b scale the kth minor by (h*b)**k.
    """
    g, h = d.numerator, d.denominator
    a, b = cap.numerator, cap.denominator
    offsq = h * h * a * b
    for j in range((m + 1) // 2):
        if 2 * j * g >= h:
            break
        vertices = m - 2 * j + 1
        boundary = (h - j * g) * b
        older, last = 1, boundary
        for size in range(2, vertices + 1):
            diagonal = boundary if size == vertices else h * b
            older, last = last, diagonal * last - offsq * older
            if last <= 0:
                break
        else:
            return True
    return False


def bracket(m, d, bits=44):
    """Bracket the spectral maximum in (lo, hi]."""
    n = 1 << bits
    lo, hi = 0, n
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if path_lower_excludes(m, d, F(mid, n)):
            lo = mid
        else:
            hi = mid
    lower, upper = F(lo, n), F(hi, n)
    assert path_lower_excludes(m, d, lower)
    assert not path_lower_excludes(m, d, upper)
    return lower, upper


def reset_feasible(m, d, cap):
    x = F(0)
    for _ in range(m):
        x = min(x + d, cap / (1 - x))
        if x >= 1:
            return True
    return False


def check_fresh(m, d):
    """Validate the full-redraw construction by every endpoint-pair bound."""
    reported, q, _, _ = synchronized(m, d)
    assert len(q) == m and q[-1] == 1
    prev, survival, peak = F(0), F(1), F(0)
    for u in q:
        assert 0 < u - prev <= d
        peak = max(peak, u * survival)
        survival *= 1 - u
        prev = u
    assert peak == reported
    # Even if adjacent-gap constraints are relaxed to pointwise envelopes,
    # survival at k >= prod_{i<=k} (1 - min(1,i*d)). At most (j-k-1)
    # times the peak can be spent before j, where hazard >= 1 - (m-j)*d.
    bound, residual = F(0), F(1)
    for k in range(m):
        if not residual:
            break
        for j in range(k+1, m+1):
            required = 1 - (m-j)*d
            if required > 0:
                bound = max(bound, residual * required / (1 + (j-k-1)*required))
        residual *= max(F(0), 1 - (k+1)*d)
    assert bound == peak
    return peak


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    gaps = {F(i, n) for n in range(1, 14) for i in range(1, n+1)}
    cases = {(m, d) for m in range(1, 25) for d in gaps if m*d >= 1}
    cases.update((m, F(1, m)) for m in range(1, 65))
    cases.update((m, F(1)) for m in range(1, 65))
    cases.add((48, F(1, 24)))
    examples = []
    for m, d in sorted(cases):
        lo, hi = bracket(m, d)
        assert not reset_feasible(m, d, lo) and reset_feasible(m, d, hi)
        if d == 1:
            trig = 1 / (4*cos(pi/(m+2))**2)
            assert float(lo) - 1e-14 <= trig <= float(hi) + 1e-14
        if d < 1:
            spare = m - float(1/d)
            L = spare + 3 / sqrt(float(d)) + 2
            low = 1 / (4*cos(pi/L)**2)
            assert low <= float(hi) + 1e-14
            if spare > 0:
                high = 1 / (4*cos(pi/(spare + 2))**2)
                assert float(lo) <= high + 1e-14
        if m*d == 1:
            forced = max((1-(i-1)*d)*i*d for i in range(1, m+1))
            assert lo < forced <= hi
        fresh = check_fresh(m, d)
        assert fresh <= hi
        if (m, d) in {(5, F(1, 4)), (24, F(1, 12)), (48, F(1, 24))}:
            examples.append(dict(visits=m, maximum_gap=str(d),
                                 reset_peak_open_lower=str(lo), reset_peak_upper=str(hi),
                                 fresh_peak=str(fresh)))
    print(dumps(dict(**literal_tests(), exogenous_patterns=reset_patterns(),
                     reset_brackets=len(cases),
                     fresh_certificates=len(cases), bracket_width="2^-44",
                     forced_grids=sum(m*d == 1 for m, d in cases),
                     cosine_comparisons=sum(d == 1 for _, d in cases),
                     examples=examples), indent=2))


if __name__ == "__main__":
    main()
