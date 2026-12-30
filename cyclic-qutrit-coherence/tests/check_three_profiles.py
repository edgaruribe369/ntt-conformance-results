"""Exact tests of cyclic qutrit broadcast support and a loop-phase depth split."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from unittest import TestCase, main


def profiles(receivers):
    total = receivers + 2
    return (
        tuple((total + offset) // 3 for offset in range(3)),
        (1, (receivers + 1) // 2, (receivers + 2) // 2),
        (1, 1, receivers),
    )


def compositions(receivers):
    total = receivers + 2
    for first in range(1, total // 3 + 1):
        for second in range(first, (total - first) // 2 + 1):
            yield first, second, total - first - second


def leading_minors(counts, diagonal, loop_cosine, point):
    """Leading principal minors of point I minus the weighted Hermitian block."""
    x, y, z = counts
    pair_sum = x*y + y*z + z*x
    triple_product = x*y*z
    trace = diagonal * (x+y+z)
    quadratic = (diagonal**2 - 1) * pair_sum
    constant = (diagonal**3 - 3*diagonal + 2*loop_cosine) * triple_product
    return (
        point - diagonal*x,
        (point - diagonal*x) * (point - diagonal*y) - x*y,
        point**3 - trace*point**2 + quadratic*point - constant,
    )


def strictly_above(counts, diagonal, loop_cosine, point):
    return all(minor > 0 for minor in leading_minors(counts, diagonal, loop_cosine, point))


def top_eigenvalue_bounds(counts, diagonal, loop_cosine, steps=23):
    """Bound the top eigenvalue with exact Sylvester tests and dyadic bisection."""
    edge = sum(counts) * (abs(diagonal) + 2)
    low, high = -edge, edge
    for _ in range(steps):
        middle = (low + high) / 2
        if strictly_above(counts, diagonal, loop_cosine, middle):
            high = middle
        else:
            low = middle
    return low, high


class CyclicQutritChecks(TestCase):
    def test_reduced_support_matches_exhaustive_blocks(self):
        for receivers in range(2, 13):
            reduced = profiles(receivers)
            all_blocks = tuple(compositions(receivers))
            for diagonal in map(Fraction, (-2, -1, 0, 1, 2)):
                for loop_cosine in (Fraction(-1), Fraction(-2, 5), Fraction(0),
                                    Fraction(3, 7), Fraction(1)):
                    common = dict(diagonal=diagonal, loop_cosine=loop_cosine)
                    exhaustive = max(top_eigenvalue_bounds(n, **common) for n in all_blocks)
                    selected = max(top_eigenvalue_bounds(n, **common) for n in reduced)
                    self.assertEqual(exhaustive, selected)

    def test_intermediate_profile_is_strictly_needed(self):
        diagonal, point = Fraction(3, 4), Fraction(5)
        balanced, pair, extreme = profiles(4)
        self.assertTrue(strictly_above(balanced, diagonal, 0, point))
        self.assertTrue(strictly_above(extreme, diagonal, 0, point))
        self.assertEqual(leading_minors(balanced, diagonal, 0, point)[-1], Fraction(7, 8))
        self.assertEqual(leading_minors(pair, diagonal, 0, point)[-1], Fraction(-19, 32))
        self.assertEqual(leading_minors(extreme, diagonal, 0, point)[-1], Fraction(1, 8))

    def test_rational_depth_separation_certificate(self):
        # For the complex depth-2 construction, the three-receiver score in
        # direction pi/6 is 51/32 + 3*(sqrt(2)+sqrt(6))/4.
        lower_target = Fraction(51, 32) + Fraction(3, 4) * (
            Fraction(7, 5) + Fraction(61, 25))
        self.assertLess(Fraction(7, 5)**2, 2)
        self.assertLess(Fraction(61, 25)**2, 6)
        self.assertGreater(lower_target, Fraction(89, 20))
        for counts, expected in (((1, 1, 3), Fraction(3177, 64000)),
                                 ((1, 2, 2), Fraction(3847, 4000))):
            minors = leading_minors(counts, Fraction(7, 8), 0, Fraction(89, 20))
            self.assertTrue(all(minor > 0 for minor in minors))
            self.assertEqual(minors[-1], expected)

        # |z|^2 = 17/64 - sqrt(2)/16 lies between (3/8)^2 and (7/16)^2.
        self.assertGreater(Fraction(3, 2)**2, 2)
        self.assertGreater(Fraction(17, 64)-Fraction(3, 32), Fraction(3, 8)**2)
        self.assertLess(Fraction(17, 64)-Fraction(7, 80), Fraction(7, 16)**2)
        # The three-receiver positive construction exceeds 7/16.
        self.assertGreater(Fraction(5, 32), Fraction(3, 8)**2)
        # With four receivers, lambda=1 and theta=0 give support 6.
        self.assertEqual(3 + 8*Fraction(3, 8), 6)


if __name__ == "__main__":
    main()
