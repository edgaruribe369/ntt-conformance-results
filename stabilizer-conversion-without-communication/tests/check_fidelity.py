# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact finite-grid and constructive checks for product-channel fidelity."""

from fractions import Fraction
from itertools import product
from math import isqrt


def compositions(total, bins):
    """All ways to place a small number of identical tokens."""
    if bins == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, bins - 1):
            yield (first, *rest)


def canonical_radicals(weights):
    """Write a sum of square roots as a map of squarefree radicands."""
    terms = {}
    for weight in weights:
        if weight == 0:
            continue
        for factor in range(isqrt(weight), 0, -1):
            if weight % (factor * factor) == 0:
                radical = weight // (factor * factor)
                terms[radical] = terms.get(radical, 0) + factor
                break
    return terms


def compare_radicals(left, right):
    if canonical_radicals(left) == canonical_radicals(right):
        return 0
    # Distinct squarefree radical sums are distinct real numbers.
    scale = 100
    while True:
        lo_l = sum(isqrt(scale**2 * value) for value in left)
        lo_r = sum(isqrt(scale**2 * value) for value in right)
        if lo_l >= lo_r + len(right):
            return 1
        if lo_r >= lo_l + len(left):
            return -1
        scale *= scale


def max_radical_sum(candidates):
    maximum = None
    for weights in candidates:
        weights = tuple(weights)
        if maximum is None or compare_radicals(weights, maximum) > 0:
            maximum = weights
    return maximum


def integer_candidates(source, target, source_flags, target_flags):
    full, leftover = divmod(source, target)
    for primary in compositions(source_flags * full, target_flags):
        for residual in compositions(source_flags, target_flags):
            yield tuple(target**2 * k + leftover**2 * ell
                        for k, ell in zip(primary, residual))


def grid_candidates(source, target, source_flags, target_flags, scale):
    """Enumerate all row traces on a rational grid before using vertices."""
    unit = target * scale
    choices = []
    for row in compositions(source * scale, target_flags):
        stops = tuple(divmod(value, unit) for value in row)
        choices.append(tuple(unit**2 * count + residue**2
                             for count, residue in stops))
    for rows in product(choices, repeat=source_flags):
        yield tuple(sum(column) for column in zip(*rows))


def check_grid():
    cases = [(d, e, f, h) for d in range(1, 5) for e in range(1, 5)
             for f in (1, 2) for h in (1, 2, 3)]
    for d, e, f, h in cases:
        expected = max_radical_sum(integer_candidates(d, e, f, h))
        for scale in (2, 3):
            observed = max_radical_sum(grid_candidates(d, e, f, h, scale))
            scaled_expected = tuple(value * scale**2 for value in expected)
            assert compare_radicals(observed, scaled_expected) == 0
    print(f"PASS exact rational grid upper bound matches block optimum ({len(cases)} cases)")


def squared_rational_fidelity(weights, denominator):
    terms = canonical_radicals(weights)
    if not terms:
        return Fraction(0)
    assert len(terms) == 1
    radical, coefficient = next(iter(terms.items()))
    return Fraction(radical * coefficient**2, denominator)


def check_examples():
    cases = [
        (4, 3, 1, 1, Fraction(5, 6)),
        (4, 3, 1, 2, Fraction(2, 3)),
        (4, 3, 2, 2, Fraction(5, 6)),
        (3, 4, 2, 3, Fraction(1, 2)),
        (1, 1, 2, 5, Fraction(2, 5)),
    ]
    for d, e, f, h, expected in cases:
        weights = max_radical_sum(integer_candidates(d, e, f, h))
        assert squared_rational_fidelity(weights, h * f * d * e) == expected
    # The quantum Bell input of dimension three supplies three uniform labels.
    weights = max_radical_sum(integer_candidates(3, 1, 1, 2))
    assert canonical_radicals(weights) == {1: 1, 2: 1}
    assert compare_radicals(weights, (1, 2)) == 0
    print("PASS pure, flagged, and classical fidelity examples")


if __name__ == "__main__":
    check_grid()
    check_examples()
