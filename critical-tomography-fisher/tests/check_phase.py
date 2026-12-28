"""Numerically verify the coefficient driving the critical logarithm."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import cos, log, pi, sin

import numpy as np
from scipy.integrate import quad


def third_derivative(s):
    def integrand(theta):
        # Write the denominator in noncancelling form near pi.
        radius_sq = (s - 1)**2 + 4 * s * cos(theta / 2)**2
        return sin(theta)**5 / radius_sq**2
    return 16 * quad(integrand, 0, pi, epsabs=1e-12, epsrel=1e-12, limit=200)[0] / pi**2


def nonlogarithmic_part(s):
    a, b = (s - 1)**2, (s + 1)**2
    def polynomial(x):
        return x**3 / 3 - (a + b) * x**2 + (a*a + b*b + 4*a*b)*x
    result = polynomial(b) - polynomial(a) + a*b*(b - a)
    result -= 2*a*b*(a + b)*log(b)
    return result / (2*pi**2 * s**5)


def main():
    target = 32 / pi**2
    for offset in (.03, .01, .001):
        estimated = []
        for direction in (-1, +1):
            s = 1 + direction * offset
            residual = third_derivative(s) - nonlogarithmic_part(s)
            estimated.append(residual / (offset**2 * log(offset)))
        print(f"|s-1|={offset:g}: h''' logarithm coefficients: "
              f"{estimated[0]:.8f}, {estimated[1]:.8f}; limit {target:.8f}")
    np.testing.assert_allclose(estimated, [target, target], rtol=.004)


if __name__ == "__main__":
    main()
