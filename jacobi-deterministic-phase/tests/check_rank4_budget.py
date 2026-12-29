"""Independent checks for the unit-mark four-dimensional phase benchmark."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import math
import unittest


def elliptic_unit_phase(log_inverse_complement):
    """Return normalized complete elliptic K and E via AGM."""
    complement = math.exp(-log_inverse_complement)
    a, b = 1.0, complement
    correction, weight = 0.5 * (1 - complement**2), 1.0
    while abs(a - b) > 8e-16 * a:
        half_diff = (a - b) / 2
        correction += weight * half_diff**2
        a, b = (a + b) / 2, math.sqrt(a * b)
        weight *= 2
    return 1 / a, (1 - correction) / a


def exact_phase_variance(panels):
    """Integrate known beta moments times the two elliptic integrals."""
    width = 45 / panels
    weighted = []
    for i in range(panels + 1):
        coordinate = i * width
        first, second = elliptic_unit_phase(coordinate)
        value = math.exp(-coordinate) * (
            2 * first**2 + 2 * first * second + 0.75 * second**2
        )
        multiplier = 1 if i in (0, panels) else 4 if i % 2 else 2
        weighted.append(multiplier * value)
    return math.fsum(weighted) * width / 3 - (8 / 3)**2


def exact_cap_moments(bound):
    ratio = 2 / (bound + math.sqrt(bound**2 - 4))
    mean = 8 / 3 - ratio + ratio**3 / 3
    second = 3.5 + ratio**4 / 2 - 2 * math.log(ratio)
    return mean, second


class RankFourBudgetTests(unittest.TestCase):
    def test_exact_phase_variance_converges(self):
        v1 = exact_phase_variance(4096)
        self.assertAlmostEqual(v1, exact_phase_variance(8192), places=8)
        self.assertGreater(v1, 0)

    def test_cap_variance_and_bias_finite_parts(self):
        bound = 2.0**23
        mean, second = exact_cap_moments(bound)
        variance = second - mean**2
        self.assertAlmostEqual(variance - 2 * math.log(bound), -65 / 18, places=5)
        self.assertAlmostEqual(bound * (8 / 3 - mean), 1.0, places=8)


if __name__ == "__main__":
    unittest.main()
