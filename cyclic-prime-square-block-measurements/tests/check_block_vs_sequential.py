# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Compare the block and sequential cyclic p² measurement laws exactly."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from math import prod


def add(target, key, probability):
    if probability:
        target[key] += probability


def support_and_defect_kernel(p, n, k):
    """Return transitions indexed by outgoing defect and log_p outcome count."""
    f = n - k
    res_space = p**(2*n) - 1
    within_u = F(p**f - 1, res_space)
    return {
        (k, 2): F(p**(2*n) - p**(2*n - f), res_space),
        (k, 0): within_u / p**f,
        (k, 1): within_u * (1 - F(1, p)),
        (k + 1, 1): within_u * (F(1, p) - F(1, p**f)),
        (k - 1, 1): F(p**(2*n - f) - p**f, res_space),
    }


def sequential_law(p, n, m):
    result = {(0, 0): F(1)}
    for width in range(n, m, -1):
        next_law = defaultdict(F)
        for (k, support), mass in result.items():
            for (next_k, exponent), transition in support_and_defect_kernel(p, width, k).items():
                add(next_law, (next_k, support + exponent), mass * transition)
        assert sum(next_law.values()) == 1
        result = next_law
    return result


def overlap_law(p, n, m):
    result = {0: F(1)}
    for j in range(m + 1, n + 1):
        next_law = defaultdict(F)
        for ell, mass in result.items():
            next_law[ell] += mass * F(p**j, p**j + 1)
            next_law[ell + 1] += mass * F(1, p**j + 1)
        result = next_law
    return result


@cache
def symmetric_nullity_law(p, ell):
    if ell == 0:
        return {0: F(1)}
    result = defaultdict(F)
    for r, mass in symmetric_nullity_law(p, ell - 1).items():
        zero_projection = F(1, p**r)
        add(result, r - 1, mass * (1 - zero_projection))
        add(result, r, mass * zero_projection * (1 - F(1, p)))
        add(result, r + 1, mass * zero_projection / p)
    return result


@cache
def rectangular_rank_law(p, r, m):
    result = {}
    for k in range(min(r, m) + 1):
        choices = prod(F((p**r - p**i) * (p**m - p**i), p**k - p**i)
                       for i in range(k))
        result[k] = choices / F(p**(r*m))
    assert sum(result.values()) == 1
    return result


def block_law(p, n, m):
    result = defaultdict(F)
    for ell, a in overlap_law(p, n, m).items():
        for r, b in symmetric_nullity_law(p, ell).items():
            for k, c in rectangular_rank_law(p, r, m).items():
                result[k, 2*(n-m) - ell - r + k] += a*b*c
    assert sum(result.values()) == 1
    return result


if __name__ == "__main__":
    cases = 0
    for p in (2, 3, 5):
        for n in range(1, 10):
            for m in range(n + 1):
                law = block_law(p, n, m)
                assert sequential_law(p, n, m) == law, (p, n, m)
                h = n - m
                expected_support = {
                    (k, 2*h - deficit)
                    for deficit in range(2*h + 1)
                    for k in range(min(m, deficit, 2*h - deficit) + 1)
                }
                assert set(law) == expected_support
                expected_collision = (
                    (1 + F(1, p**m))**2 / (1 + F(1, p**n)) - F(1, p**m)
                ) / p**(2*h)
                assert sum(probability / p**exponent
                           for (_, exponent), probability in law.items()) == expected_collision
                cases += 1
    exact_law = block_law(2, 4, 2)
    defects = defaultdict(F)
    for (k, _), probability in exact_law.items():
        defects[k] += probability
    assert defects == {0: F(6127, 6528), 1: F(133, 2176), 2: F(1, 3264)}
    print(f"PASS {cases} exact joint laws, support constraints, and collision probabilities")
    print(sorted(exact_law.items()))
