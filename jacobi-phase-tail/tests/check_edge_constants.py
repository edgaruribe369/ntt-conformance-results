"""Independent exact checks of the real and complex angular tail constants."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from math import asin, factorial, log, pi, sqrt
import unittest


def real_sphere_survival(threshold, fixed_mark=1.0, moving_mark=1.0):
    inverse = pi * moving_mark / 2
    direct = pi * (fixed_mark - moving_mark / 2) / 2
    radius = 2 * inverse / (threshold + sqrt(threshold**2 - 4 * inverse * direct))
    return (2 / pi) * (asin(radius) - radius * sqrt(1 - radius**2))


def product_probability(cutoff):
    """P(A T < cutoff), A~Beta(2,2), T~Beta(2,1), independent."""
    return cutoff**2 * (6 * log(1 / cutoff) - 3 + 4 * cutoff)


def edge_fourth_moment(ambient):
    """Fourth moment of the complex full-sphere edge for unit mark."""
    dimension = ambient - 2
    denominator = 1
    for shift in range(4):
        denominator *= dimension + shift
    complete_homogeneous = sum(F(2, 3) ** (4 - j) * F(4, 3) ** j for j in range(5))
    return factorial(4) * complete_homogeneous / denominator


class AngularEdgeConstants(unittest.TestCase):
    def test_real_sphere_moments(self):
        inverse, direct = pi / 2, pi / 4
        mean = inverse * 4 / pi + direct * 8 / (3 * pi)
        second = 2 * inverse**2 + 2 * inverse * direct + 3 * direct**2 / 4
        self.assertAlmostEqual(mean, 8 / 3)
        self.assertAlmostEqual(second, 51 * pi**2 / 64)

    def test_real_sphere_tail_coefficient(self):
        for fixed, moving in ((1, 1), (0, 2), (2, 1)):
            threshold = 1000
            scaled = threshold**3 * real_sphere_survival(threshold, fixed, moving)
            self.assertAlmostEqual(scaled / (pi**2 * moving**3 / 6), 1, places=4)

    def test_double_beta_product(self):
        self.assertEqual(product_probability(1), 1)
        for threshold in (10, 1000, 1e12):
            cutoff = threshold**-2
            exact = product_probability(cutoff)
            regular_part = exact / cutoff**2 - 12 * log(threshold)
            self.assertAlmostEqual(regular_part, -3 + 4 * cutoff, places=11)

    def test_complex_full_sphere_edge(self):
        n = 4
        # For m=2 the edge value is uniform on [2/3, 4/3].
        direct = ((F(4, 3) ** 5 - F(2, 3) ** 5) / 5) / F(2, 3)
        self.assertEqual(edge_fourth_moment(n), direct)
        for n in (4, 5, 9, 20):
            beta_inverse = (n - 1) * (n - 2)**2 * (n - 3)
            constant = beta_inverse * edge_fourth_moment(n)
            self.assertEqual(constant, F(3968 * (n - 2) * (n - 3), 27 * n * (n + 1)))


if __name__ == "__main__":
    unittest.main()
