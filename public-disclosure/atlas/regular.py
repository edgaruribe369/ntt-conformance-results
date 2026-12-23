# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Fixed equitable menu under a mean budget and a hard one-bit radius.

Run python3 regular.py > regular-results.json. Only the layout Y is observed.
Inputs X are uniform on N=2^b words. A fixed menu S has density q in (0,1),
lambda > 0 neighbors in S per member, and mu > 0 per nonmember. Count edges
across the cut to obtain q*(b-lambda) = (1-q)*mu. Write e = Pr[X != Y].

For fixed e, classify X given Y into the center, other members and nonmembers.
The average masses are (1-e, e-1+q, 1-q), on classes of sizes (1, lambda,
b-lambda). Entropy is at most the entropy of the three masses plus their
weighted log2 class sizes, by concavity and uniformity within each class.
Necessarily e >= 1-q. This upper bound increases up to e*=1-q/(1+lambda).
For a budget in [1-q,e*], set e equal to the budget. For larger budgets use
e*. To attain the bound, stay at a member with probability (1-e)/q, otherwise
sample a member neighbor uniformly. A nonmember always samples uniformly
among its mu eligible neighbors. The cut identity gives a uniform output
on S and the stated posterior masses separately for every output.

Subtract the unrestricted optimum b-h2(e)-e*log2(b) (valid at e <= b/(b+1)).
For e in [1-q,min(e*,b/(b+1))] the exact excess in bits for S is
    e D_2(Bern((1-q)/e) || Bern((b-lambda)/b)).
Here D_2 denotes KL divergence with base-two logarithms. It vanishes at
e0 = b/(b-lambda+mu) when this point is in the budget interval. Taylor
expansion of binary KL there gives coefficient
    (1-q)/(2 ln(2) e0 (e0-1+q))
times (e-e0)^2, with cubic remainder. At an endpoint use the one-sided limit.
These are fixed-menu optima, hence upper bounds for unrestricted choices
of a menu with that cardinality. All checks on probabilities are rational.
"""
from fractions import Fraction as F
import json
from math import fsum, isclose, log, log2


def require(ok):
    if not ok:
        raise AssertionError("equitable menu check failed")


def kl(p, q):
    return fsum(float(x) * log2(x/y) for x, y in ((p, q), (1-p, 1-q)) if x)


def check_point(b, neighbors, menu, lam, mu, e, e0):
    n, m = 1 << b, len(menu)
    q = F(m, n)
    require(1-q <= e <= min(1-q/(1+lam), F(b, b+1)))
    target = (1-e, e-1+q, 1-q)
    sizes = (1, lam, b-lam)
    py = {y: F(0) for y in menu}
    masses = {y: [F(0)] * 3 for y in menu}
    distortion, terms = F(0), []
    for x, allowed in enumerate(neighbors):
        stay = (1-e)/q if x in menu else F(0)
        row = {y: (1-stay)/len(allowed) for y in allowed}
        if x in menu:
            row[x] = stay
        require(sum(row.values()) == 1 and min(row.values()) >= 0)
        for y, p in row.items():
            distance = (x ^ y).bit_count()
            require(distance <= 1 and y in menu)
            joint = p/n
            group = 0 if not distance else 1 if x in menu else 2
            py[y] += joint
            distortion += distance * joint
            masses[y][group] += joint
            require(m * joint * sizes[group] == target[group])
            if p:
                terms.append(float(joint) * log2(m*p))
    require(distortion == e)
    for y in menu:
        require(m*py[y] == 1 and tuple(m*v for v in masses[y]) == target)
    info = fsum(terms)
    lower = b - fsum(float(p)*log2(1/p) for p in (e, 1-e) if p) - float(e)*log2(b)
    gap = float(e) * kl((1-q)/e, F(b-lam, b))
    require(isclose(info-lower, gap, rel_tol=0, abs_tol=1e-12))
    return dict(e=str(e), stay_if_member=str((1-e)/q), information_bits=round(info, 12),
                unrestricted_bits=round(lower, 12), excess_bits=round(gap, 12),
                excess_over_squared_offset=round(gap/float((e-e0)**2), 9) if e != e0 else None)


def verify(label, b, menu):
    n = 1 << b
    q = F(len(menu), n)
    adjacent = [[x ^ (1 << i) for i in range(b) if (x ^ (1 << i)) in menu]
                for x in range(n)]
    lam, = {len(adjacent[x]) for x in range(n) if x in menu}
    mu, = {len(adjacent[x]) for x in range(n) if x not in menu}
    require(lam > 0 and mu > 0 and q*(b-lam) == (1-q)*mu)
    e0, upper = F(b, b-lam+mu), 1-q/(lam+1)
    require(1-q < e0 <= min(upper, F(b, b+1)))
    coefficient = float((1-q)/(e0*(e0-1+q))) / (2*log(2))
    points = {1-q, e0, upper, F(43, 50), F(3, 5)}
    points.update(e0 + F(sign, d) for sign in (-1, 1) for d in (100, 1000, 10000))
    results = [check_point(b, adjacent, menu, lam, mu, e, e0) for e in sorted(points)
               if 1-q <= e <= min(upper, F(b, b+1))]
    return dict(menu=label, b=b, layouts=len(menu), q=str(q), inside_neighbors=lam,
                outside_to_inside_neighbors=mu, minimum_e=str(1-q), saturation_e=str(upper),
                equality_e=str(e0), quadratic_coefficient=round(coefficient, 9), cases=results)


def syndrome(x):
    s = 0
    for i in range(7):
        if x & (1 << i):
            s ^= i+1
    return s


def report():
    groups = [verify(f"Hamming syndromes 0 through {m-1}", 7,
                     {x for x in range(128) if syndrome(x) < m}) for m in range(2, 8)]
    groups.append(verify("Even parity on low six bits", 7,
                         {x for x in range(128) if (x & 63).bit_count() % 2 == 0}))
    return dict(scope="Uniform seven-bit inputs, radius at most one, hidden distance. "
                      "Optimum for each specified fixed menu.",
                arithmetic="Rational kernel and marginals, base-two log identities checked "
                           "to 1e-12 bits before rounding.",
                checked_cases=sum(len(g['cases']) for g in groups), groups=groups)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
