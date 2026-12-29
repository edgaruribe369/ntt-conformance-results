"""Independent deterministic checks for the shared-line angular kernel."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import asinh, fsum, gamma, log, pi, sin, sinh, sqrt
import unittest


def simpson(integrand, lower, upper, panels=4096):
    step = (upper - lower) / panels
    weighted = fsum(
        (4 if index % 2 else 2) * integrand(lower + index * step)
        for index in range(1, panels)
    )
    return step / 3 * (integrand(lower) + weighted + integrand(upper))


def elliptic_from_complement(complement):
    """Complete elliptic K via the arithmetic-geometric mean."""
    arithmetic, geometric = 1.0, complement
    while abs(arithmetic - geometric) > 8e-16 * arithmetic:
        arithmetic, geometric = (arithmetic + geometric) / 2, sqrt(arithmetic * geometric)
    return pi / (2 * arithmetic)


def laplace_kernel_from_complement(complement):
    """Transformed inverse-root Laplace integral with endpoint subtraction."""
    c = complement**2 / 4
    endpoint = asinh(1 / sqrt(c))

    def correction(t):
        q = sqrt(c) * sinh(t)
        ratio = c * (2 * q * q - q**4) / (q * q + c)
        root = sqrt(1 - ratio)
        return ratio / (root * (1 + root))

    return endpoint + simpson(correction, 0, endpoint)


def angular_kernel(delta):
    """Mean K after removing the exactly integrable logarithmic part."""
    def correction(theta):
        complement = delta * sin(theta)
        if complement == 0:
            return 0.0
        return elliptic_from_complement(complement) - log(4 / complement)

    return log(8 / delta) + (2 / pi) * simpson(correction, 0, pi / 2)


class SharedAngleTests(unittest.TestCase):
    def test_independent_laplace_and_elliptic_kernels(self):
        for complement in (1.0, .72, .13, .013, .00013):
            self.assertAlmostEqual(
                laplace_kernel_from_complement(complement),
                elliptic_from_complement(complement),
                places=11,
            )

    def test_right_angle_dixon_value(self):
        exact = gamma(.25)**4 / (8 * pi**2)
        self.assertAlmostEqual(angular_kernel(1), exact, places=11)

    def test_angular_logarithm_with_error_bounds(self):
        for delta in (1.0, .4, .09, .009, .0009):
            leading = log(8 / delta)
            scale = delta**2 * (leading / 2 - .25)
            remainder = angular_kernel(delta) - leading
            self.assertGreater(remainder, scale / 8)
            self.assertLess(remainder, scale / 4)


if __name__ == "__main__":
    unittest.main()
