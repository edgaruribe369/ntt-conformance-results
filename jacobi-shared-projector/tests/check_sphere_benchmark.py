"""Validate the rank-three, four-dimensional angular benchmark."""

from math import cos, fsum, log, pi, sin, sqrt
import unittest


def integrate(function, panels=10000):
    step = pi / (2 * panels)
    return step * fsum(function((j + .5) * step) for j in range(panels))


def beta_expectation(function):
    # A=sin²t has beta(3/2,1/2) density when t has density 4 sin²t/π.
    return integrate(lambda t: 4 / pi * sin(t)**2 * function(sin(t)**2))


class SphereBenchmarkTests(unittest.TestCase):
    def test_moments(self):
        self.assertAlmostEqual(beta_expectation(lambda a: 1), 1)
        self.assertAlmostEqual(beta_expectation(lambda a: a), .75)
        self.assertAlmostEqual(beta_expectation(sqrt), 8 / (3 * pi))
        self.assertAlmostEqual(beta_expectation(lambda a: a * log(a)),
                               .75 * (7 / 6 - 2 * log(2)))

    def test_exact_tail_expansion(self):
        cutoff = 1000
        # Rationalization keeps the conditional survival accurate.
        scaled_tail = beta_expectation(lambda a: a / (1 + sqrt(1 - a / cutoff**2)))
        self.assertLess(abs(scaled_tail - 3 / 8), 1.0e-7)

    def test_truncated_moment_finite_part(self):
        cutoff = 1000
        finite_part = beta_expectation(
            lambda a: a * log((1 + sqrt(1 - a / cutoff**2)) / sqrt(a))
        )
        self.assertLess(abs(finite_part - (1.5 * log(2) - 7 / 16)), 2.0e-7)

    def test_phase_mean_variance(self):
        angular_mean = beta_expectation(lambda a: pi / 2 * sqrt(a))
        angular_second = beta_expectation(lambda a: pi**2 / 4 * a)
        self.assertAlmostEqual(angular_mean, 4 / 3)
        self.assertAlmostEqual(
            angular_second - angular_mean**2, 3 * pi**2 / 16 - 16 / 9
        )


if __name__ == "__main__":
    unittest.main()
