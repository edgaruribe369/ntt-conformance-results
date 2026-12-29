"""Independent standard-library quadrature of three phase-tail constants."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import cos, exp, fsum, pi, sin, sqrt
import unittest


def elliptic_pair(complement):
    """Return complete K and E using their complementary modulus."""
    arithmetic, geometric = 1.0, complement
    correction, weight = (1.0 - complement**2) / 2.0, 1.0
    while abs(arithmetic - geometric) > 8e-16 * arithmetic:
        difference = (arithmetic - geometric) / 2.0
        correction += weight * difference**2
        arithmetic, geometric = (
            (arithmetic + geometric) / 2.0,
            sqrt(arithmetic * geometric),
        )
        weight *= 2.0
    first = pi / (2.0 * arithmetic)
    return first, first * (1.0 - correction)


def simpson(f, end, panels):
    step = end / panels
    terms = ((4 if index % 2 else 2) * f(index * step)
             for index in range(1, panels))
    return step / 3.0 * (f(0.0) + f(end) + fsum(terms))


def complex_kernel_eigenvalues(q):
    high = (1.0 + sqrt(1.0 - q**2)) / 2.0
    low = q**2 / (4.0 * high)
    complement = sqrt(low / high)
    if complement == 1:
        return 1.0 / sqrt(2.0), 1.0 / sqrt(2.0)
    first, second = elliptic_pair(complement)
    factor = 2.0 / (pi * sqrt(high) * (1.0 - complement**2))
    return factor * (second - complement**2 * first), factor * (first - second)


def tail_constants(panels=16384):
    """Unweighted R4 cubic, C3 quartic, and C4 quartic-log constants."""
    def real(t):
        q = exp(-t)
        return q * (2.0 * elliptic_pair(q)[0] / pi)**3

    def complex_three(t):
        q = exp(-t)
        return q * sum(complex_kernel_eigenvalues(q))**4

    def complex_four(t):
        q = exp(-t)
        first, second = complex_kernel_eigenvalues(q)
        return q * sum(first**j * second**(4-j) for j in range(5))

    return (
        4.0 / (3.0 * pi) * simpson(real, 48.0, panels),
        simpson(complex_three, 48.0, panels),
        12.0 / 5.0 * simpson(complex_four, 48.0, panels),
    )


class PhaseTailConstantTests(unittest.TestCase):
    def test_complex_kernel_against_direct_phase_integrals(self):
        for q in (0.1, 0.5, 0.9, 1.0):
            high = (1.0 + sqrt(1.0 - q*q)) / 2.0
            low = q*q / (4.0 * high)

            def kernel(theta, phase_coordinate):
                cosine, sine = cos(theta), sin(theta)
                return phase_coordinate(theta)**2 / sqrt(high*cosine**2 + low*sine**2)

            first, second = complex_kernel_eigenvalues(q)
            direct_first = 2/pi * simpson(lambda t: kernel(t, cos), pi/2, 2048)
            direct_second = 2/pi * simpson(lambda t: kernel(t, sin), pi/2, 2048)
            self.assertAlmostEqual(first, direct_first, places=11)
            self.assertAlmostEqual(second, direct_second, places=11)

    def test_three_tail_constants(self):
        reference = (2.588022919589, 30.368640721182, 38.606599579533)
        for actual, target in zip(tail_constants(), reference):
            self.assertAlmostEqual(actual, target, places=7)

    def test_quadrature_refinement(self):
        for low, high in zip(tail_constants(8192), tail_constants(16384)):
            self.assertAlmostEqual(low, high, places=7)


if __name__ == "__main__":
    unittest.main()
