# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Exact finite checks for binary layout menus. Run python3 menus.py > menus-results.json.

X is uniform on b bits. Only the layout Y or (Y, D) is visible, D = d_H(X,Y) <= 1.
Counts and probabilities use integers or fractions. Only logs use floating point.
The lower bounds are analytic. This verifies their conditions and matching witnesses,
without enumerating all menus or optimizing numerically over random encoders.
"""
import json
from fractions import Fraction as F
from math import comb, fsum, isclose, log, log2


def require(ok):
    if not ok:
        raise AssertionError("finite check failed")


def entropy(p):
    return -fsum(float(q) * log2(q) for q in p if q)


def eigen(b, e, j):
    return 1 - 2 * F(j, b) * e


def centers(b, e):
    """Return a uniform witness, the matching support bound, and its justification."""
    n = 1 << b
    zero = [j for j in range(1, b + 1) if eigen(b, e, j) == 0]
    if not zero:
        return list(range(n)), n, "invertible", None
    t, = zero
    if t == 4 and b in (7, 8):
        # At these two endpoints the neighborhoods have equal nonzero masses.
        # Counting covered inputs gives N/8. Hamming(7,4) with an optional free bit.
        require(max(1-e, e/b) == F(1, 8))
        layout = []
        for y in range(n):
            syndrome = 0
            for i in range(7):
                if y & (1 << i):
                    syndrome ^= i + 1
            if syndrome == 0:
                layout.append(y)
        return layout, n // 8, "eight equiprobable inputs", t
    if t % 2:
        bound = "antipodal pairs"
    else:
        # A triple of level-t characters cannot multiply to 1 when 3t > 2b.
        # For normalized density 1+g this gives E[g^3]=0. Nonnegativity of
        # (1+g)(1-g)^2 gives E[g^2]<=1. Cauchy-Schwarz gives support >= N/2.
        require(3*t > 2*b)
        level = [i for i in range(n) if i.bit_count() == t]
        require(all((i ^ j).bit_count() != t for i in level for j in level))
        bound = "zero third moment"
    mask = (1 << t) - 1
    return [y for y in range(n) if (y & mask).bit_count() % 2 == 0], n // 2, bound, t


def check(b, e, kind):
    """Verify Bayes consistency and information directly from the joint law."""
    n = 1 << b
    shell = kind == "public distance, shell 1"
    require(e == 1 if shell else 0 <= e <= F(b, b+1))
    menu, lower, bound, level = centers(b, e)
    m = len(menu)
    require(len(set(menu)) == m == lower)
    posterior = [1-e] + [e/b] * b
    require(sum(posterior) == 1 and min(posterior) >= 0)
    px = [F(0)] * n
    distortion = F(0)
    hidden_terms, public_terms = [], []
    for y in menu:
        py = F(1, m)
        pd = [F(0), F(0)]
        for i, q in enumerate(posterior):
            if not q:
                continue
            x = y if i == 0 else y ^ (1 << (i-1))
            d = (x ^ y).bit_count()
            joint = py * q
            px[x] += joint
            pd[d] += joint
            distortion += d * joint
            # MI contribution log2(P(X|observation)/P(X)).
            hidden_terms.append(float(joint) * log2(n * q))
            conditional = q / (e if d else 1-e)
            require(conditional == (F(1, b) if d else 1))
            public_terms.append(float(joint) * log2(n * conditional))
        require(pd == [py * (1-e), py * e])
    # Multiplying each joint probability by N gives a feasible forward encoder.
    require(all(n * p == 1 for p in px) and distortion == e)
    hidden, public = fsum(hidden_terms), fsum(public_terms)
    require(isclose(hidden, b-entropy(posterior), abs_tol=1e-12, rel_tol=0))
    require(isclose(public, b-float(e)*log2(b), abs_tol=1e-12, rel_tol=0))
    require(isclose(public-hidden, entropy([e, 1-e]), abs_tol=1e-12, rel_tol=0))
    return dict(b=b, kind=kind, mean_distance=str(e), zero_level=level,
                minimum_layouts=m, certificate=bound,
                posterior_center=str(1-e), posterior_each_neighbor=str(e/b),
                checked_inputs=n, layout_bits=round(hidden, 12),
                layout_and_distance_bits=round(public, 12))


def kraw(b, t, j):
    return sum((-1)**i * comb(j, i) * comb(b-j, t-i) for i in range(t+1))


def stability(b, e):
    # Row at distance j of the inverse convolution, checked via a direct product.
    n = 1 << b
    row = [sum(F(kraw(b, t, j), n) / eigen(b, e, t)
               for t in range(b+1)) for j in range(b+1)]
    for j, a in enumerate(row):
        adj = (j * row[j-1] if j else 0) + ((b-j) * row[j+1] if j < b else 0)
        require((1-e) * a + e/b * adj == int(j == 0))
    c = sum(comb(b, j) * abs(a) for j, a in enumerate(row))
    # Pinsker, then inverse convolution: 1-M/N <= C sqrt(ln(2) delta_bits/2).
    # A matching cap is feasible. For e=1/4 omit words starting with 00,
    # otherwise omit words starting with 0. Flip the first bit only on omission.
    free = 2 if e == F(1, 4) else 1
    first_bit = n // 2
    omit = n >> free
    image = {x ^ first_bit if x < omit else x for x in range(n)}
    require(len(image) == n-omit and F(omit, n) <= e)
    return dict(b=b, mean_distance_budget=str(e), inverse_l1_norm=str(c),
                maximum_layouts=n-omit,
                excess_bits_lower_bound=round(2*(omit/n)**2/(log(2)*float(c)**2), 12))


def report():
    cases, bounds = [], []
    for b in (7, 8):
        endpoint = F(b, b+1)
        knots = sorted({F(0), endpoint} |
                       {F(b, 2*t) for t in range(1, b+1) if F(b, 2*t) <= endpoint})
        for e in knots:
            cases.append(check(b, e, "hidden distance, boundary"))
        for a, z in zip(knots, knots[1:]):
            cases.append(check(b, (a+z)/2, "hidden distance, interval sample"))
        cases.append(check(b, F(1), "public distance, shell 1"))
        bounds.extend(stability(b, e) for e in [F(1, 4), F(3, 5)])
    require([c["minimum_layouts"] for c in cases if c["kind"].endswith("boundary")] ==
            [128, 64, 64, 64, 16, 256, 128, 128, 128, 128, 256])
    require([c["minimum_layouts"] for c in cases if c["kind"].endswith("shell 1")] == [128, 32])
    return dict(assumptions="Uniform inputs, one fixed layout per output, distance at most one.",
                scope="Minimum support for equality in the indicated observation model. "
                      "Both information columns use the same witness in each row.",
                checks="Exact posterior, joint marginals, forward normalization and mean distance. "
                       "Log identities checked within 1e-12 bits before rounding.",
                cases=cases, inverse_checks=bounds)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
