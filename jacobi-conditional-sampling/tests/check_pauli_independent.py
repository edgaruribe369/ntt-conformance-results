# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

"""Independent quadrature for marked and orientation-averaged Pauli sampling."""

import math
import unittest


def simpson(function, lower=0.0, upper=1.0, panels=256):
    step = (upper - lower) / panels
    return step / 3 * math.fsum(
        function(lower + step * i)
        * (1 if i in (0, panels) else 4 if i % 2 else 2)
        for i in range(panels + 1)
    )


def conditional_coefficients(y, panels):
    def measure(s):
        return 2 * (1 - s * s) * (1 - y * s * s) ** 1.5
    denominator = simpson(lambda s: s * measure(s), panels=panels)
    inverse_root = simpson(measure, panels=panels) / denominator
    root = simpson(lambda s: s * s * measure(s), panels=panels) / denominator
    return denominator, root, inverse_root


def variance_components(panels):
    trace_mean = 2 / math.pi * simpson(
        lambda angle: (8 + math.cos(angle) ** 2) / math.sqrt(1 + math.cos(angle) ** 2),
        upper=math.pi / 2,
        panels=panels,
    )
    trace_second = 15.5 + 49 / math.sqrt(2)
    gap_second = 9 * (1 / math.sqrt(2) - 0.5)
    weights = [[], [], [], []]
    for index in range(panels + 1):
        t = index / panels
        y = 1 - t * t
        normalizer, root, inverse_root = conditional_coefficients(y, panels)
        density = 105 * t**4 * y**2 * normalizer
        simpson_weight = 1 if index in (0, panels) else 4 if index % 2 else 2
        weight = density * simpson_weight / (3 * panels)
        coefficient = (root + inverse_root) / 2
        conditional_mean = coefficient * trace_mean
        conditional_second = (
            coefficient**2 * trace_second
            + (root - inverse_root) ** 2 * gap_second / 8
        )
        for terms, value in zip(weights, (1, conditional_mean, conditional_second, conditional_mean**2)):
            terms.append(weight * value)
    mass, mean, second, averaged_second = map(math.fsum, weights)
    return mass, mean, second - mean**2, averaged_second - mean**2


class PauliConditionalTests(unittest.TestCase):
    def test_real_uniform_rank_three_closed_form(self):
        denominator, root, inverse_root = conditional_coefficients(0.0, 2048)
        self.assertAlmostEqual(denominator, 1 / 2, places=12)
        self.assertAlmostEqual(root, 8 / 15, places=12)
        self.assertAlmostEqual(inverse_root, 8 / 3, places=12)
        self.assertAlmostEqual((inverse_root - root) ** 2 / 8, 128 / 225, places=12)

    def test_marked_variances_and_mass(self):
        coarse = variance_components(256)
        fine = variance_components(512)
        self.assertAlmostEqual(fine[0], 1.0, places=7)
        for old, new in zip(coarse, fine):
            self.assertAlmostEqual(old, new, places=5)
        self.assertGreater(fine[2], fine[3])
        self.assertGreater(fine[3], 0)


if __name__ == "__main__":
    print("mass, mean, marked variance, orientation-and-mark averaged variance")
    print(", ".join(f"{result:.10f}" for result in variance_components(512)))
    unittest.main()
