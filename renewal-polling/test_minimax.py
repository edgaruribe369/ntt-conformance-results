# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Independent small-grid enumeration and exact greedy checks of minimax.py."""
from fractions import Fraction as F
from itertools import combinations
from json import dumps
from minimax import attempt_mass, density_chain, gaps, synchronized


def cap_test(m, delta, cap):
    """Largest possible next threshold, repeated m times.

    Larger current threshold and smaller surviving mass both expand this
    one-step bound. Thus if any grid can finish by m, this recursion can.
    """
    q, S = F(0), F(1)
    for i in range(m):
        q = min(F(1), q + delta, cap/S)
        if q == 1:
            return True
        S *= 1 - q
    return False


def exact_optimum():
    checked = 0
    tied = 0
    for d in sorted({F(i,n) for n in range(1,16) for i in range(1,n+1)}):
        for m in range(1,26):
            if m*d < 1:
                continue
            c, q, ell, j = synchronized(m,d)
            p = attempt_mass(q)
            assert sum(p) == 1 and max(p) == c
            assert max(gaps(q)) <= d and q[j-1] == 1-(m-j)*d
            assert all(v == c for v in p[ell:j])
            assert cap_test(m,d,c)
            assert not cap_test(m,d,c-F(1,10**9))
            checked += 1
            tied += p.count(c) >= 2
    return dict(exact_optima=checked, multiple_peak_slots=tied)


def exhaustive():
    tested = equality = densities = 0
    for n in range(1,14):
        for m in range(1,n+1):
            lookup = {}
            for ticks in combinations(range(1,n),m-1):
                q = tuple(F(i,n) for i in ticks+(n,))
                p = attempt_mass(q)
                d = max(gaps(q))
                if d not in lookup:
                    lookup[d] = synchronized(m,d)
                c, unique, _, _ = lookup[d]
                assert max(p) >= c
                if c == max(p):
                    assert q == unique
                    equality += 1
                M = max(v/w for v,w in zip(p,gaps(q)))
                # 1/(2 M) < r iff 1/(2 M)*(1/(2 M)+d)<d.
                x = 1/(2*M)
                if d < F(1,2):
                    assert x*(x+d) < d,(x,d,q,p,M)
                    densities += 1
                else:
                    assert (M == 1) == (m <= 2)
                tested += 1
    return dict(integer_grids=tested, attained_synchronous=equality,
                strict_density_below_half_gap=densities)


def density():
    checked = cases = 0
    for r in sorted({F(i,n) for n in range(3,25) for i in range(1,n) if 2*i<n}):
        cases += 1
        dmin = 1
        x = r
        while x > r*r/(1-r):
            x *= (1-2*r)/(1-x)
            dmin += 1
        old = None
        for depth in (dmin-1,dmin,dmin+3,dmin+12):
            d, M, q, C = density_chain(r,depth)
            p = attempt_mass(q)
            ratios = [v/h for v,h in zip(p,gaps(q))]
            assert max(gaps(q)) <= d
            assert max(ratios) == M*C and C > 1
            assert old is None or C < old
            assert all(v == M*C for v in ratios[1:depth+1])
            old = C
            checked += 1
    return dict(rational_pivots=cases, truncated_chains=checked)


def summary(q):
    p = attempt_mass(q)
    return dict(peak=str(max(p)), minimum_gap=str(min(gaps(q))),
                maximum_mass_per_width=str(max(v/h for v,h in zip(p,gaps(q)))),
                expected_visits=str(sum(i*v for i,v in enumerate(p,1))))


def table():
    rows = []
    for n,m in [(4,5),(12,24),(24,48)]:
        c,q,k,j = synchronized(m,F(1,n))
        periodic = tuple(F(i,m) for i in range(1,m+1))
        rows.append(dict(m=m, maximum_gap=str(F(1,n)), prefix=k,
                         pivot=j, optimal=summary(q), periodic=summary(periodic)))
    return rows


if __name__ == "__main__":
    print(dumps({**exact_optimum(), **exhaustive(), **density(), "examples": table()},indent=2))
