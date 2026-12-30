"""Independent checks of noisy modular-measurement compatibility."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from itertools import product
from math import acos, gcd, isclose, sqrt
from unittest import TestCase, main


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def as_gaussian(value, power=0):
    return (
        (value, F(0)),
        (F(0), value),
        (-value, F(0)),
        (F(0), -value),
    )[power % 4]


def covariance_parent(outcome_a, outcome_b, row, col):
    """Return a Gaussian rational matrix element for one joint effect."""
    n = 4
    flag = n
    if outcome_a != flag and outcome_b != flag:
        x, y = (row - outcome_a) % n, (col - outcome_a) % n
        if x == 0 and y == 0:
            seed = F(3, 4)
        elif x == 0 or y == 0:
            seed = F(1, 4)
        else:
            seed = F(1, 12)
        return as_gaussian(F(3, 20) * seed, outcome_b * (row - col))
    if outcome_a != flag:
        return as_gaussian(F(1, 5) if row == col == outcome_a else F(0))
    if outcome_b != flag:
        return as_gaussian(F(1, 20), outcome_b * (row - col))
    return as_gaussian(F(0))


class ModularParentTests(TestCase):
    def test_rational_boundary_parent_has_the_desired_marginals(self):
        for target, row, col in product(range(5), range(4), range(4)):
            a = b = as_gaussian(F(0))
            for other in range(5):
                a = add(a, covariance_parent(target, other, row, col))
                b = add(b, covariance_parent(other, target, row, col))
            if target == 4:
                expected_a = expected_b = as_gaussian(F(1, 5) if row == col else F(0))
            else:
                white = F(1, 20) if row == col else F(0)
                expected_a = as_gaussian(white + (F(3, 5) if row == col == target else F(0)))
                expected_b = add(as_gaussian(white),
                                 as_gaussian(F(3, 20), target * (row - col)))
            self.assertEqual(a, expected_a)
            self.assertEqual(b, expected_b)

    def test_sector_arithmetic_for_all_pairs_of_divisors(self):
        for d in range(2, 86):
            divisors = [a for a in range(1, d + 1) if d % a == 0]
            for a, b in product(divisors, repeat=2):
                g = gcd(a * b, d)
                n = a * b // g
                self.assertEqual(a % n, 0)
                self.assertEqual(b % n, 0)
                self.assertEqual((a // n) * (b // n) * n * (d // g), d)
                visited = set()
                for j in range(d):
                    if j in visited:
                        continue
                    orbit = {(j + r * n * d // b) % d for r in range(b // n)}
                    self.assertEqual(len(orbit), b // n)
                    self.assertTrue(all(i % a == j % a for i in orbit))
                    visited |= orbit
                self.assertEqual(len(visited), d)

    def test_seed_angle_and_gcd_bounds_agree_on_parameter_grid(self):
        for a, b, d in ((8, 8, 16), (6, 6, 12), (2, 3, 6),
                        (4, 6, 12), (3, 9, 9), (12, 8, 24), (6, 10, 30)):
            g = gcd(a * b, d)
            n = a * b // g
            if n == 1:
                continue
            for ia, ib in product(range(21), repeat=2):
                alpha, beta = ia / 20, ib / 20
                ea, eb = (1 - alpha) / a, (1 - beta) / b
                both = max(0, alpha + beta + n * (ea + eb) - 1)
                if both == 0:
                    angle_feasible = True
                else:
                    ra = max(1 / n, 1 - (n - 1) * ea / both)
                    rb = max(1 / n, 1 - (n - 1) * eb / both)
                    angle = acos(sqrt(ra)) + acos(sqrt(rb))
                    cutoff = acos(1 / sqrt(n))
                    angle_feasible = angle >= cutoff or isclose(angle, cutoff, abs_tol=1e-12)
                reduced_rhs = 1 + 2 * sqrt((1 - alpha) * (1 - beta) / g)
                reduced_feasible = alpha + beta <= reduced_rhs + 1e-12
                self.assertEqual(angle_feasible, reduced_feasible)

    def test_exact_equal_visibility_at_rational_example(self):
        for eta, expected in ((F(59, 100), True), (F(3, 5), True), (F(61, 100), False)):
            self.assertEqual(2 * eta <= 1 + (1 - eta) / 2, expected)


if __name__ == "__main__":
    main()
