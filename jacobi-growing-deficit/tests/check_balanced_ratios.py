"""Independent exact-product checks of the sparse-deficit centering."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from decimal import Decimal, localcontext
import unittest


def balanced_inputs(ambient, deficit):
    """Compute the Schur scale and beta moments without subtracting lgamma terms."""
    m = Decimal(ambient)
    p = Decimal(ambient - deficit)
    if ambient % 2 or deficit % 2 or not 2 < deficit < ambient - 2:
        raise ValueError("this product check needs even dimensions and deficit above two")
    one = Decimal(1)
    half = one / 2
    schur = (m - 1) / m
    for step in range(0, deficit, 2):
        row = p + step
        schur *= (row - 1) / row
    inverse_root, root = one, one
    for step in range(deficit - 2):
        row = p + step
        inverse_root *= row / (row - half)
        root *= row / (row + half)
    return m, p, schur, inverse_root, root


def balanced_statistics(ambient, deficit, common, moving):
    with localcontext() as ctx:
        ctx.prec = 45
        m, p, schur, inverse_root, root = balanced_inputs(ambient, deficit)
        scale_inverse = schur * (2 * common + moving)
        scale_root = schur * (m - 1) / (p - 1) * moving
        mean = 2 * (m - 1) / m * (common + moving)
        baseline = scale_inverse * inverse_root + scale_root * root
        trace_fraction = p / (m - 2)
        trace_slope = (scale_inverse / trace_fraction - scale_root) / (
            2 * m * trace_fraction.sqrt()
        )
        return mean - baseline, trace_slope


class BalancedRatioChecks(unittest.TestCase):
    def test_common_axis_centering_without_a_power_separation_assumption(self):
        m, q = 2_000_000, 40
        center, slope = balanced_statistics(m, q, Decimal(1), Decimal(1))
        self.assertAlmostEqual(float(m * center), 2, delta=0.0001)
        self.assertAlmostEqual(float(m * slope), 1, delta=0.0001)

    def test_moving_axis_centering_across_deficit_scales(self):
        for m, q in ((2_000_000, 80), (2_000_000, 2000), (200_000, 4000)):
            with self.subTest(ambient=m, deficit=q):
                center, _ = balanced_statistics(m, q, Decimal(0), Decimal(1))
                observed = center * m**2 / q
                self.assertAlmostEqual(float(observed), 0.25, delta=0.011)

    def test_crossover_radial_slope_and_centering(self):
        m, q = 2_000_000, 600
        kappa = Decimal("1.25")
        center, slope = balanced_statistics(m, q, kappa * Decimal(q) / m, Decimal(2))
        self.assertAlmostEqual(float(center * m**2 / q), 3, delta=0.01)
        self.assertAlmostEqual(float(slope * m**2 / q), 1.25, delta=0.01)


if __name__ == "__main__":
    unittest.main()
