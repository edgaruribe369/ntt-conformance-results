# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Reproduce the depth trend of the width-limit NPT law using exact fractions."""

from fractions import Fraction
from functools import cache
from math import prod


@cache
def phi(p, n):
    return prod(1 - Fraction(1, p**j) for j in range(1, n + 1))


@cache
def rank_step(p, delta, columns, deficiency):
    return (
        Fraction(1, p**(deficiency * (deficiency + delta)))
        * phi(p, columns) * phi(p, columns + delta)
        / (
            phi(p, columns - deficiency)
            * phi(p, deficiency)
            * phi(p, deficiency + delta)
        )
    )


def profile_tail(p, delta, depth, max_rank, product_terms):
    """Sum the conditional NPT probability over clipped column-count paths."""

    def descend(columns, mass):
        if columns[-1] == 0 or len(columns) == depth:
            lengths = [sum(i < count for count in columns)
                       for i in range(columns[0])]
            pairing_digits = sum(
                max(0, left + right - depth)
                for i, left in enumerate(lengths)
                for right in lengths[i + 1:]
            )
            return mass * (1 - Fraction(1, p**pairing_digits))
        return sum(
            descend(columns + [next_count],
                    mass * rank_step(p, delta, columns[-1], next_count))
            for next_count in range(columns[-1] + 1)
        )

    total = Fraction(0)
    for r in range(max_rank + 1):
        mass = (
            Fraction(1, p**(r * (r + delta))) * phi(p, product_terms)
            / (phi(p, r) * phi(p, r + delta))
        )
        total += descend([r], mass)
    return total


def error_bound(p, delta, max_rank, product_terms):
    q = Fraction(1, p)
    phi_lower = phi(p, 2) * (1 - q**3 / (1 - q))
    rank_tail = (
        q**((max_rank + 1) * (max_rank + 1 + delta))
        / ((1 - q**(2 * max_rank + 3 + delta)) * phi_lower**2)
    )
    product_tail = q**(product_terms + 1) / (1 - q)
    return rank_tail + product_tail / (1 - product_tail)


def limiting_constant(p, delta):
    q = Fraction(1, p)
    return q**(delta + 3) * (1 - q**(delta + 2)) * (1 - q**(delta + 3)) / phi(p, 2)


def check_depth_trends():
    max_rank = 6
    product_terms = 64
    for p in (2, 3, 5):
        for delta in (0, 1):
            predicted = limiting_constant(p, delta)
            observed = []
            for depth in (2, 4, 6, 8):
                value = profile_tail(p, delta, depth, max_rank, product_terms)
                scaled = p**((delta + 1) * depth) * value
                error = p**((delta + 1) * depth) * error_bound(
                    p, delta, max_rank, product_terms
                )
                assert error < Fraction(1, p**(depth + 4))
                assert 0 < predicted - scaled < p**(-depth)
                observed.append(float(scaled))
            assert observed == sorted(observed)
            print(p, delta, observed, "limit", predicted)


if __name__ == "__main__":
    check_depth_trends()
