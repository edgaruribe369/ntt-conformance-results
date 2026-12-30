"""Finite Jacobi score checks at the second radius-calibration crossover."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from math import exp, fsum, log1p, sqrt
from unittest import TestCase, main


def marks(m, p, r):
    """Common marks at fixed moving mark one, all as exact rationals."""
    alpha = F(r * p, 2)
    zeta = F(r * (m - p - r - 1), 2) + 1
    gamma = F(p, m)
    beta = 1 - gamma
    minus = F(3, r + 2) + (2 * alpha + F(1, 2)) / (zeta - 2)
    plus = F(1, r + 2) + (2 * alpha + F(3, 2)) / (zeta - 2)
    geometry = F(m - 1, p - 1)
    balanced_a = geometry * (alpha - F(1, 2)) / (alpha + zeta - F(1, 2)) * plus / minus
    typical_a = geometry * gamma * (
        (2 * gamma * (r + 2) + beta) / (2 * gamma * (r + 2) + 3 * beta)
    )
    balanced = ((r - 1) * balanced_a - 1) / r
    typical = ((r - 1) * typical_a - 1) / r
    return balanced, balanced - F(r, m), typical


def angular_average(r, radius_squared, exponent):
    """Spherical average at symmetric shape with equal multiplicities."""
    term = 1.0
    terms = [term]
    for j in range(1, 21):
        term *= (exponent - (2*j - 2)) * (exponent - (2*j - 1))
        term *= (j - 0.5) * radius_squared
        term /= (2*j - 1) * (2*j) * (r/4 + j - 0.5)
        terms.append(term)
    return fsum(terms)


def log1pmx(value):
    """Evaluate log(1+x)-x stably near zero."""
    if abs(value) > 0.025:
        return log1p(value) - value
    return value*value * fsum((-value)**(j-2) * (-1)/j for j in range(2, 15))


def radial_averages(m, p, r, radius_squared, panels=800):
    """Centered Simpson quadrature about the exact conditional density mode."""
    exponent = r*p/2 - 1
    upper = r*(m-p-r-1)/4
    # The log derivative is zero at the smaller root of a quadratic.
    edge = 2*upper
    discriminant = edge**2 + 4*exponent*(exponent+edge)*radius_squared
    mode = 2*exponent/(2*exponent + edge + sqrt(discriminant))
    amplitude = sqrt(radius_squared)
    low, high = 1-amplitude, 1+amplitude
    low_ratio = low/(1-mode*low)
    high_ratio = high/(1-mode*high)
    sd = 1/sqrt(exponent/mode**2 + upper*(low_ratio**2 + high_ratio**2))
    rows = []
    for index in range(panels + 1):
        dt = sd * (24*index/panels - 12)
        log_density = exponent*log1pmx(dt/mode)
        log_density += upper*(log1pmx(-dt*low_ratio) + log1pmx(-dt*high_ratio))
        weight = (1 if index in (0, panels) else 4 if index % 2 else 2)*exp(log_density)
        root = sqrt(mode+dt)
        rows.append((weight, weight/root, weight*root))
    mass, inverse, direct = map(fsum, zip(*rows))
    return inverse/mass, direct/mass


def score_terms(m, p, r, radius_squared):
    """Inverse/root terms in units of the moving amplitude at t=gamma."""
    inverse, direct = radial_averages(m, p, r, radius_squared)
    gamma_root = sqrt(p/m)
    return (
        gamma_root*inverse*angular_average(r, radius_squared, -0.5),
        direct*angular_average(r, radius_squared, 0.5)/gamma_root,
    )


def scaled_radius_secants(k):
    """m=k^5, r=k^3. The radii straddle the profile with mode exactly p/m."""
    r, m = k**3, k**5
    p = m//2
    alpha_minus_one = F(r*p, 2) - 1
    edge = F(r*(m-p-r-1), 2)
    center = (alpha_minus_one-edge)/(alpha_minus_one+edge)
    low = score_terms(m, p, r, float(center-F(1, m)))
    high = score_terms(m, p, r, float(center+F(1, m)))
    inverse_difference = high[0]-low[0]
    root_difference = high[1]-low[1]
    scale = m**1.5*sqrt(r)
    results = []
    for common in marks(m, p, r):
        inverse_to_direct = ((r*common+1)/(r-1))/(F(m-1, p-1)*F(p, m))
        results.append(scale*fsum((float(inverse_to_direct)*inverse_difference, root_difference)))
    return results


class TypicalSaddleChecks(TestCase):
    def test_rational_adjustment_cancels_typical_quadratic_coefficient(self):
        for gamma in (F(1, 4), F(1, 2), F(3, 4)):
            m, r = 16384, 256
            p = int(m*gamma)
            _, _, common = marks(m, p, r)
            inverse = ((r*common+1)/(r-1))/(F(m-1, p-1)*gamma)
            beta = 1-gamma
            slope = -gamma*(1-inverse)/(2*beta) + (3*inverse-1)/(4*(r+2))
            self.assertEqual(slope, 0)

    def test_second_crossover_mark_gap(self):
        for k in (16, 32, 64):
            m, r = k**5, k**3
            _, first_order, typical = marks(m, m//2, r)
            # sqrt(m*r) = k^4, so the rescaling is exact.
            self.assertLess(abs(k**4*(first_order-typical)-1), F(1, 10))

    def test_direct_conditional_score_near_typical_radius(self):
        for k in (8, 16, 24):
            balanced, first_order, typical = scaled_radius_secants(k)
            self.assertGreater(balanced, 0.9*k*k)
            self.assertLess(abs(first_order-1), 6.0/k)
            self.assertLess(abs(typical), 5.0/k)


if __name__ == "__main__":
    main()
