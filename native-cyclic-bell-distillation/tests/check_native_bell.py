# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent exact checks of the critical native Bell yield and examples."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import prod


@cache
def phi(p, n):
    q = Fraction(1, p)
    return prod(1 - q**i for i in range(1, n + 1))


@cache
def rank_transition(p, delta, n, r):
    return (
        Fraction(1, p**(r * (r + delta)))
        * phi(p, n)
        * phi(p, n + delta)
        / (phi(p, n - r) * phi(p, r) * phi(p, r + delta))
    )


def height_by_rank_paths(p, delta, depth, max_rank, product_terms):
    """Column count via the rectangular Smith Markov chain."""
    probabilities = [
        Fraction(1, p**(r * (r + delta)))
        * phi(p, product_terms)
        / (phi(p, r) * phi(p, r + delta))
        for r in range(max_rank + 1)
    ]
    for _ in range(depth - 1):
        probabilities = [
            sum(
                probabilities[n] * rank_transition(p, delta, n, r)
                for n in range(r, max_rank + 1)
            )
            for r in range(max_rank + 1)
        ]
    return probabilities


def lower_product(p, product_terms):
    q = Fraction(1, p)
    return phi(p, product_terms) * (1 - q ** (product_terms + 1) / (1 - q))


def tail_bound(p, delta, max_rank):
    q = Fraction(1, p)
    first = max_rank + 1
    denominator = lower_product(p, 4)**2
    ratio = q ** (2 * first + delta + 1)
    return q ** (first * (first + delta)) / (denominator * (1 - ratio))


def height_by_partition_split(p, delta, depth, r, max_rank, product_terms):
    q = Fraction(1, p)
    adjusted_delta = delta + 2*r
    smaller_heights = height_by_rank_paths(
        p, adjusted_delta, depth, max_rank, product_terms
    )
    constant = phi(p, delta + 2*r) / (phi(p, r) * phi(p, delta + r))
    # The residual condition is maximal part strictly less than depth,
    # i.e. height zero at level depth.
    prefactor = q ** (r * (r + delta) * depth) * constant
    return prefactor * smaller_heights[0]


def check_height_formula():
    max_rank, product_terms = 8, 80
    for p in (2, 3, 5):
        for delta in (0, 1, 3):
            for depth in (1, 2, 3, 5):
                direct = height_by_rank_paths(p, delta, depth, max_rank, product_terms)
                error = tail_bound(p, delta, max_rank)
                for r in (0, 1, 2, 4):
                    formula = height_by_partition_split(
                        p, delta, depth, r, max_rank, product_terms
                    )
                    # Both formulas use the same approximate infinite product.
                    assert abs(direct[r] - formula) <= 4 * error
    print("PASS exact height formula in 144 rank-path comparisons")


def alternating_rank_probability(p, size, half_rank):
    q = Fraction(1, p)
    radical = size - 2*half_rank
    if radical < 0:
        return 0
    number_radicals = (
        p**(radical * (size - radical)) * phi(p, size)
        / (phi(p, radical) * phi(p, size - radical))
    )
    nonsingular_fraction = prod(1 - q**(2*i-1) for i in range(1, half_rank + 1))
    return number_radicals * p**(half_rank * (2*half_rank - 1)) * nonsingular_fraction / p**(size*(size-1)//2)


def check_yield_tail():
    max_rank, product_terms = 14, 192
    for p, delta, j in ((2, 0, 1), (2, 1, 1), (3, 0, 1), (2, 0, 2)):
        r = 2*j
        observed = []
        q = Fraction(1, p)
        constant = (
            phi(p, delta + 2*r) /
            (phi(p, delta + r) * prod(1 - q**(2*i) for i in range(1, j+1)))
        )
        for depth in (2, 3, 4, 6):
            heights = height_by_rank_paths(p, delta, depth, max_rank, product_terms)
            scale = p ** (r * (r + delta) * depth)
            scaled = scale * sum(
                heights[n] * sum(
                    alternating_rank_probability(p, n, t)
                    for t in range(j, n//2 + 1)
                )
                for n in range(r, max_rank + 1)
            )
            error = scale * (
                tail_bound(p, delta, max_rank) + q ** (product_terms + 1) / (1 - q)
            )
            assert error < q ** ((delta + 2*r + 1) * depth)
            assert abs(scaled - constant) <= 16*q ** ((delta + 2*r + 1) * depth) + error
            observed.append(float(scaled))
        print(f"p={p}, delta={delta}, j={j}: scaled paths {observed}, limit {constant}")
    assert Fraction(1 - Fraction(1, 8)) * (1 - Fraction(1, 16)) / (1 - Fraction(1, 4)) == Fraction(35, 32)



def check_fixed_receiver():
    p, delta = 2, 0
    q = Fraction(1, p)
    max_rank, product_terms = 12, 96
    constant = Fraction(105, 128)
    for depth in (2, 3, 4, 6):
        heights = height_by_rank_paths(p, delta, depth, max_rank, product_terms)
        scale = p ** (4*depth)
        scaled = scale * sum(
            heights[n] * (1-q**n) * (1-q**(n-1))
            for n in range(2, max_rank + 1)
        )
        error = scale * (
            tail_bound(p, delta, max_rank) + q ** (product_terms + 1) / (1 - q)
        )
        assert abs(scaled - constant) <= 16*q**(5*depth) + error
        print(f"fixed binary receiver, depth={depth}: scaled probability {float(scaled):.12f}")

def group(generators, dimension):
    terms = set()
    for coefficients in product(range(dimension), repeat=len(generators)):
        terms.add(tuple(sum(c*x for c, x in zip(coefficients, coordinates)) % dimension
                        for coordinates in zip(*generators)))
    return terms


def pairing(u, v, dimension):
    return sum(u[i]*v[i+1]-u[i+1]*v[i] for i in range(0, len(u), 2)) % dimension


def local_image(group_labels, a, d):
    left = [v[:2*a] for v in sorted(group_labels)]
    return {tuple(pairing(u, v, d) for v in left) for u in left}


def check_equal_negativity():
    d = 4
    full_bell = group(((1, 0, 1, 0), (0, 1, 0, -1)), d)
    encoded_bell = group(((2, 0, 2, 0), (0, 1, 0, -1), (0, 2, 0, 0)), d)
    one_full = local_image(full_bell, 1, d)
    one_encoded = local_image(encoded_bell, 1, d)
    two_encoded = {u + v for u in one_encoded for v in one_encoded}
    assert len(one_full) == len(two_encoded) == 16
    assert len({tuple(2*x % d for x in u) for u in one_full}) == 4
    assert len({tuple(2*x % d for x in u) for u in two_encoded}) == 1
    print("PASS Bell_4 and two encoded Bell_2 pairs have equal negativity, distinct native yield")


if __name__ == "__main__":
    check_height_formula()
    check_yield_tail()
    check_fixed_receiver()
    check_equal_negativity()
