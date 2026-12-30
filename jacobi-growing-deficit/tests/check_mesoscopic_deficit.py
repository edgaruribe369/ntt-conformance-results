"""Deterministic quadrature checks for the simultaneous sparse deficit."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import math
import unittest


def simpson(function, lower, upper, panels=1536):
    step = (upper - lower) / panels
    return step / 3 * math.fsum(
        (1 if i in (0, panels) else 4 if i % 2 else 2)
        * function(lower + i * step)
        for i in range(panels + 1)
    )


def conditional_trace_moments(m, deficit, squared_gap, powers, relative_mass=False):
    """Integrate in centered trace coordinates with a relative beta kernel."""
    p = m - deficit
    center = m * (deficit - 2) / (m - 2)
    width = math.sqrt(deficit)
    gap = math.sqrt(squared_gap)
    edge = gap / (1 + gap / m)
    lower = max(-12.0, (edge - center) / width)
    upper = min(24.0, (m - center) / width)

    def kernel(z, power):
        change = width * z
        v = center + change
        if not edge < v < m:
            return 0.0
        tilt = squared_gap * ((1 - v / m) / v) ** 2
        if tilt >= 1:
            return 0.0
        exponent = (
            (deficit - 3) * math.log1p(change / center)
            + (p - 1) * math.log1p(-change / (m - center))
            + (deficit - 3) / 2 * math.log1p(-tilt)
        )
        return math.exp(exponent) * power(v)

    normalizer = simpson(lambda z: kernel(z, lambda _: 1.0), lower, upper)
    if relative_mass:
        return normalizer
    return tuple(
        simpson(lambda z: kernel(z, power), lower, upper) / normalizer
        for power in powers
    )


def conditioned_estimator(m, deficit, squared_gap, common, moving):
    p = m - deficit
    if deficit % 2:
        raise ValueError("This gamma product evaluation uses even deficits")
    radial_scale = (1 - 1 / m) * math.exp(
        -math.fsum(math.log1p(1 / (j - 1)) for j in range(p, m, 2))
    )
    first = (2 * common + moving) * radial_scale
    second = moving * radial_scale * (m - 1) / (p - 1)
    negative, positive = conditional_trace_moments(
        m, deficit, squared_gap,
        (lambda v: (1 - v / m) ** -0.5, lambda v: (1 - v / m) ** 0.5),
    )
    w = math.sqrt(squared_gap) / m
    negative_angle, positive_angle = [
        (2 / math.pi) * simpson(
            lambda theta: (1 + w * math.cos(2 * theta)) ** power,
            0, math.pi / 2, 128,
        )
        for power in (-0.5, 0.5)
    ]
    return first * negative * negative_angle + second * positive * positive_angle


def marked_mean(m, common, moving):
    return 2 * (1 - 1 / m) * (common + moving)


class MesoscopicDeficitChecks(unittest.TestCase):
    def test_conditional_trace_shift(self):
        for d in (0.3, 2, 4.5):
            errors = []
            for m, deficit in ((3600, 60), (14400, 120), (57600, 240)):
                (observed,) = conditional_trace_moments(
                    m, deficit, d * deficit, (float,),
                )
                balanced = m * (deficit - 2) / (m - 2)
                errors.append(abs(observed - balanced - d))
            self.assertLess(errors[-1], 0.05)
            self.assertLess(errors[-1], errors[0])

    def test_gap_density_ratio(self):
        m, deficit = 57600, 240
        p = m - deficit
        reference = conditional_trace_moments(m, deficit, 0, (), relative_mass=True)
        for d in (0.3, 2, 4.5, 8):
            mass = conditional_trace_moments(m, deficit, d * deficit, (), relative_mass=True)
            gap_factor = math.exp((p - 3) / 2 * math.log1p(-d * deficit / (m * m)))
            self.assertAlmostEqual(gap_factor * mass / reference,
                                   math.exp(-d / 2), delta=0.007)

    def test_fixed_common_mark(self):
        for d in (0.3, 2, 4.5):
            m, deficit = 57600, 240
            common, moving = 0.7, 1.2
            exact = conditioned_estimator(m, deficit, d * deficit, common, moving)
            self.assertAlmostEqual(
                m * (exact - marked_mean(m, common, moving)),
                common * (d - 2), delta=0.035,
            )

    def test_single_normalization_across_three_aspect_ratios(self):
        for p, deficit in ((240, 57360), (28800, 28800), (57360, 240)):
            m = p + deficit
            eta = deficit / (m * p)
            for common, moving in ((0.0, 1.0), (0.7, 1.2)):
                scale = 2 * common / m + (3 * common + moving) * eta / 4
                for u in (0.2, 1.0, 2.25):
                    gap_square = 2 * m * m * eta * u
                    z = conditioned_estimator(m, deficit, gap_square, common, moving)
                    centered = (z - marked_mean(m, common, moving)) / scale
                    self.assertAlmostEqual(centered, u - 1, delta=0.035)

    def test_small_common_mark_crossover(self):
        for d in (0.3, 2, 4.5):
            for kappa in (0, 0.4, 1.1):
                m, deficit = 57600, 240
                common, moving = kappa * deficit / m, 1.2
                exact = conditioned_estimator(m, deficit, d * deficit, common, moving)
                self.assertAlmostEqual(
                    (m * m / deficit) * (exact - marked_mean(m, common, moving)),
                    (kappa + moving / 8) * (d - 2), delta=0.055,
                )


if __name__ == "__main__":
    unittest.main()
