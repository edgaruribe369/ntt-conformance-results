# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact rational certificate for the dimension-27 cycle defect."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial
import unittest


SCALE = 10**9


def arctan_interval(denominator, nterms):
    """Alternating-series bounds for arctan(1 / denominator)."""
    partial = sum(
        Fraction((-1)**j, (2*j+1)*denominator**(2*j+1))
        for j in range(nterms)
    )
    other = partial + Fraction(
        (-1)**nterms, (2*nterms+1)*denominator**(2*nterms+1)
    )
    return min(partial, other), max(partial, other)


def pi_interval():
    first_lower, first_upper = arctan_interval(5, 22)
    second_lower, second_upper = arctan_interval(239, 10)
    return 16*first_lower-4*second_upper, 16*first_upper-4*second_lower


def trig_intervals(exponent, order):
    """Enclose coordinates of a root of unity on an integer grid."""
    pi_lower, pi_upper = pi_interval()
    signed_exponent = (exponent + order//2) % order - order//2
    factor = Fraction(2*signed_exponent, order)
    # The argument interval permits signed factors. Each trigonometric function
    # is 1-Lipschitz, so the width bounds substitution error at the midpoint.
    angle = factor*(pi_lower + pi_upper)/2
    width = abs(factor)*(pi_upper-pi_lower)
    assert abs(angle) < 4
    error = width + Fraction(4**27, factorial(27))
    intervals = []
    for parity in (0, 1):
        coordinate = sum(
            (-1)**j * angle**(2*j+parity) / factorial(2*j+parity)
            for j in range(13)
        )
        # The cosine has vanishing coefficient of degree 25 and its next
        # nonzero term is degree 26. Add its magnitude before taking the
        # common degree-26 remainder bound.
        if parity == 0:
            coordinate += angle**26 * Fraction(-1, factorial(26))
        left = (coordinate-error)*SCALE
        right = (coordinate+error)*SCALE
        intervals.append((left.__floor__(), right.__ceil__()))
    return intervals


def distance_component(left, right):
    """Distance from the origin to a closed interval on the real line."""
    return max(0, left, -right)


def cycle_gap_certificate():
    dimension, size = 27, 9
    inverse = pow(4, -1, dimension)
    multiplicities = Counter((-inverse*y*y) % dimension for y in range(dimension))
    entries = sorted(multiplicities.items())
    coords = [trig_intervals(exponent, dimension) for exponent, _ in entries]
    minimum_squared = None
    total = 0
    for counts in product(*(range(m+1) for _, m in entries)):
        if sum(counts) != size:
            continue
        total += 1
        min_re = sum(c*x[0][0] for c, x in zip(counts, coords))
        max_re = sum(c*x[0][1] for c, x in zip(counts, coords))
        min_im = 3*SCALE + sum(c*x[1][0] for c, x in zip(counts, coords))
        max_im = 3*SCALE + sum(c*x[1][1] for c, x in zip(counts, coords))
        d_re = distance_component(min_re, max_re)
        d_im = distance_component(min_im, max_im)
        squared = d_re*d_re + d_im*d_im
        if minimum_squared is None or squared < minimum_squared:
            minimum_squared = squared
    return minimum_squared, total


class CyclicGapChecks(unittest.TestCase):
    def test_d27_uniform_gauss_cycle_defect(self):
        squared, total = cycle_gap_certificate()
        self.assertEqual(total, 28043)
        self.assertGreater(squared * 1000**2, (47*SCALE)**2)

    def test_scalar_holonomy_example(self):
        digit_maps = ((0, 0, 0), (0, 1, 0), (1, 0, 2))
        low_labels = [tuple(u+3*digits[u] for u in range(3)) for digits in digit_maps]
        position, fourier, chirp = low_labels
        for x, z in product(position, chirp):
            target = z+2*x
            difference = fourier[target % 3] - target
            self.assertEqual(difference % 3, 0)
            self.assertIn((difference // 3) % 3, (1, 2))


if __name__ == "__main__":
    unittest.main()
