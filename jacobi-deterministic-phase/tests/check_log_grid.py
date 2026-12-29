"""Deterministic checks of the cyclic logarithmic cross-moment correction."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import math
import unittest


def periodic_log_sum(count):
    return math.fsum(
        -math.log(math.sin(math.pi * j / count))
        for j in range(1, count)
    ) / count


def simpson(function, upper, panels):
    spacing = upper / panels
    return spacing * (
        function(0.0) + function(upper)
        + math.fsum(
            (4 if j % 2 else 2) * function(j * spacing)
            for j in range(1, panels)
        )
    ) / 3


def k_lag_regularizer(complement):
    if complement == 0:
        return 0.0
    arithmetic, geometric = 1.0, complement
    while arithmetic - geometric > 1e-15 * arithmetic:
        arithmetic, geometric = (
            (arithmetic + geometric) / 2,
            math.sqrt(arithmetic * geometric),
        )
    return math.pi / (2 * arithmetic) - math.log(4 / complement)


def averaged_regularizer(delta, panels=256):
    angular_mean = simpson(
        lambda angle: k_lag_regularizer(delta * math.sin(angle)),
        math.pi / 2,
        panels,
    )
    return (2 / math.pi) * angular_mean


class LogarithmicGridTests(unittest.TestCase):
    def test_exact_sine_product_correction(self):
        for count in (3, 8, 17, 128, 1024):
            actual = periodic_log_sum(count)
            expected = ((count - 1) * math.log(2) - math.log(count)) / count
            self.assertAlmostEqual(actual, expected, places=14)

    def test_angle_integral_regularizer_refinement(self):
        for delta in (1, .25, 1 / 64):
            self.assertAlmostEqual(
                averaged_regularizer(delta, 256),
                averaged_regularizer(delta, 512),
                places=8,
            )

    def test_inverse_product_component_second_term(self):
        reference = (2 / math.pi) * simpson(
            lambda angle: averaged_regularizer(math.sin(angle), 512),
            math.pi / 2,
            512,
        )
        scaled_errors = []
        for count in (16, 32, 64):
            lag_sum = math.fsum(
                averaged_regularizer(math.sin(math.pi * j / count), 256)
                for j in range(1, count)
            ) / count
            full_lag_sum = (
                (count - 1) / count * math.log(8)
                + periodic_log_sum(count) + lag_sum
            )
            full_integral = math.log(16) + reference
            correction = count * (full_lag_sum - full_integral) + math.log(count)
            scaled_errors.append(abs(correction + math.log(16)))
        self.assertLess(scaled_errors[-1], scaled_errors[0] / 12)
        self.assertLess(scaled_errors[-1], 1e-4)


if __name__ == "__main__":
    unittest.main()
