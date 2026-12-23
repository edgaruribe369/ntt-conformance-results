# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe
"""Sharp mean Bell overlap from one aggregate lower bound and a count floor."""
from fractions import Fraction
from itertools import product
from math import ceil


def lower_mean(size, guaranteed, mean_floor):
    """Use exact fractions or decimal strings for the cohort floor."""
    if type(size) is not int or type(guaranteed) is not int or not 1 <= guaranteed <= size:
        raise ValueError("a positive subset floor within the cohort is required")
    if isinstance(mean_floor, (bool, float)):
        raise TypeError("use a decimal string or fraction")
    f = Fraction(mean_floor)
    if not 0 <= f <= 1:
        raise ValueError("mean floor outside [0,1]")
    return max(Fraction(0), 1 - size * (1 - f) / guaranteed)


def test():
    # Enumerate a grid of overlap values and all possible accepted counts.
    # Sorting the chosen records first loses no cases because every ordered
    # sequence of overlap values is enumerated.
    trials = 0
    for n in range(1, 8):
        by_mass = [[None] * (2*n + 1) for _ in range(n + 1)]
        for values in product(range(3), repeat=n):
            total = sum(values)
            for g in range(1, n+1):
                smallest = min(Fraction(sum(values[:m]), 2*m) for m in range(g, n+1))
                old = by_mass[g][total]
                if old is None or smallest < old:
                    by_mass[g][total] = smallest
        for g in range(1, n+1):
            for k in range(2*n + 1):
                f = Fraction(k, 2*n)
                expected = min(by_mass[g][k:])
                if lower_mean(n, g, f) != expected:
                    raise ArithmeticError((n, g, f, expected))
                trials += 1
    return trials


if __name__ == "__main__":
    print("Exact grid comparisons:", test())
    print("N = 1000, g = 900, F = 0.90:", lower_mean(1000, 900, "0.90"))
    print("Smallest timely count for 0.89 at that F:", ceil(1000 * Fraction(10, 11)))
