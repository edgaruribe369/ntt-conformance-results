# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Verify Theorem 3 and the uniform identification identity for three label laws.

A prefix of the stream is sampled without access to x. There is no cryptographic
implementation here. Rationals represent finite probability distributions.
"""
from fractions import Fraction as F
from itertools import product, permutations
from collections import Counter
from repeat import causal
import json


def check(q, r, law):
    # "frozen" repeats a single uniform name. "cycle" repeats an initially
    # shuffled list. "sticky" repeats with probability 2/3 at each transition.
    labels = range(q)
    mu = Counter()
    if law == "frozen":
        for j in labels:
            mu[(j,)*r] = F(1, q)
    elif law == "cycle":
        for order in permutations(labels):
            mu[tuple(order[i % q] for i in range(r))] += 1
        denom = mu.total()
        mu = Counter({j:F(c, denom) for j, c in mu.items()})
    elif law == "sticky":
        for j in product(labels, repeat=r):
            mass = F(1, q)
            for u, v in zip(j, j[1:]):
                mass *= F(2, 3) if u == v else F(1, 3*(q-1))
            mu[j] = mass
    else:
        raise ValueError(law)
    sim = Counter()
    rows = [Counter() for _ in labels]
    bound = F(1)
    for j, mass in mu.items():
        sim[tuple(causal(q, j))] += mass
        for x in labels:
            rows[x][tuple((i, 0 if i == x else 2) for i in j)] += mass
        bound -= mass * max(1, q-len(set(j))) / q
    union = set(sim)
    for row in rows:
        union.update(row)
    radii = [sum(abs(p[w]-sim[w]) for w in union) / 2 for p in rows]
    correct = sum(max(p[w] for p in rows) for w in union) / q
    if mu.total() != 1 or sim.total() != 1 or radii != [bound]*q or correct != bound + F(1,q):
        raise ArithmeticError((q, r, law, bound, radii, correct))
    return [law, q, r, len(mu), str(bound), str(correct)]


if __name__ == "__main__":
    rows = [check(q,r,law) for law in ("frozen", "cycle", "sticky")
            for q in (3,4) for r in range(1,6)]
    print(json.dumps({"columns":["stream","q","r","prefixes","radius","identification"],
                      "checked":len(rows), "cases":rows}, indent=2))
