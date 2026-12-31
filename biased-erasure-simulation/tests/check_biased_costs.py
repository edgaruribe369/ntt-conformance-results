# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Rational checks for the biased erasure simulation formulas."""

from fractions import Fraction as F
from math import sqrt
import unittest


def determinant_root(trace_sqrt, first, second):
    """Reconstruct sqrt(det G) from the first two coefficients and trace sqrt."""
    return ((trace_sqrt**2 - first)**2 / 4 - second) / (2 * trace_sqrt)


class BiasedCosts(unittest.TestCase):
    def test_unequal_effect_phase_order_with_rational_root_enclosures(self):
        # D^2=diag(1,2,3), k=12. Only the determinant depends on the loop phase.
        for lower, upper, determinant in (
            (F(40428, 10000), F(40429, 10000), F(17, 4)),
            (F(40555, 10000), F(40557, 10000), F(18, 4)),
            (F(40679, 10000), F(40680, 10000), F(19, 4)),
        ):
            r0 = determinant_root(lower, 6, F(121, 12))
            r1 = determinant_root(upper, 6, F(121, 12))
            self.assertGreater(r0, 0)
            self.assertLess(r0**2, determinant)
            self.assertGreater(r1**2, determinant)

    def test_balanced_mixed_pair_beats_two_dimensional_threshold(self):
        sqrt23over12_upper = F(138444, 100000)
        self.assertGreater(sqrt23over12_upper**2, F(23, 12))
        eta_mixed_lower = 1 / (F(5, 4) + sqrt23over12_upper / 2)
        s_lower = F(95742, 100000)
        self.assertLess(s_lower**2, F(11, 12))
        eta_two_upper = 1 / (1 + s_lower)
        self.assertGreater(eta_mixed_lower, eta_two_upper)
        self.assertGreater(eta_mixed_lower, F(5148, 10000))

    def test_two_setting_rank_three_optimal_boundary(self):
        k = 12
        u = F(1, k)
        a, b = 1 + 16 * u, 2 + 8 * u
        self.assertEqual(b**2 - 4 * a * (F(1, 2) + u), 2 - 4 * u)
        self.assertEqual(4*a - b**2, 32*u*(1-2*u))
        low, high = F(1290994448, 10**9), F(1290994449, 10**9)
        self.assertLess(low**2, F(5, 3))
        self.assertGreater(high**2, F(5, 3))
        eta_lo = 1 / (1 + (b+(a-1)*high)/(2*a))
        eta_hi = 1 / (1 + (b+(a-1)*low)/(2*a))
        self.assertGreater(eta_lo, F(5153884, 10**7))
        self.assertLess(eta_hi, F(5153885, 10**7))
        self.assertAlmostEqual(7/(11+2*sqrt(5/3)), (eta_lo+eta_hi)/2, places=7)


if __name__ == "__main__":
    unittest.main()
