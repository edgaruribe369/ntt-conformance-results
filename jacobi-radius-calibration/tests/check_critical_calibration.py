"""Exact finite Jacobi expansions and centered beta/sphere quadrature checks."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from math import exp, expm1, fsum, isqrt, log1p, prod, sqrt
from unittest import TestCase, main


def beta_parameters(m, p, r):
    alpha = F(r * p, 2)
    edge = F(m - p - r - 1, 2)
    return alpha, r * edge + 1, edge


def finite_coefficients(m, p, r, delta=F(0)):
    """Taylor coefficients in units of the balanced moving contribution v.

    The moving mark is one. The common mark is the exact Hessian mark plus
    delta; in particular delta=-r/m is the first-order radius compensation.
    """
    alpha, zeta, edge = beta_parameters(m, p, r)
    geometry = F(m - 1, p - 1) * (alpha - F(1, 2)) / (alpha + zeta - F(1, 2))
    inverse_hessian = F(3, r + 2) + (2 * alpha + F(1, 2)) / (zeta - 2)
    moving_hessian = F(1, r + 2) + (2 * alpha + F(3, 2)) / (zeta - 2)
    radius_free_ratio = moving_hessian / inverse_hessian
    common_mark = (geometry * radius_free_ratio * (r - 1) - 1) / r
    ratio = radius_free_ratio + F(r, r - 1) * delta / geometry
    sphere_den = r * (r + 2) * (r + 4) * (r + 6)

    def tilt_moment(z, degree):
        return prod((alpha + z + i) / (zeta - 1 - i) for i in range(degree))

    coefficients = [F(0)] * 4
    for z, mark, angle2, angle3, angle4 in (
        (F(-1, 2), ratio, F(3, 4 * r * (r + 2)), F(-5, 2 * r * (r + 2) * (r + 4)), F(105, 8 * sphere_den)),
        (F(1, 2), F(1), F(-1, 4 * r * (r + 2)), F(1, 2 * r * (r + 2) * (r + 4)), F(-15, 8 * sphere_den)),
    ):
        change2 = tilt_moment(z, 2) - tilt_moment(0, 2)
        change4 = tilt_moment(z, 4) - tilt_moment(0, 4)
        radial2 = -edge * change2 / 2
        radial3 = -edge * (tilt_moment(z, 3) - tilt_moment(0, 3)) / 3
        radial4 = -edge * change4 / 4
        radial22 = edge**2 * (change4 - 2 * tilt_moment(0, 2) * change2) / 8
        for index, coefficient in enumerate((
            radial2 + angle2, radial3 + angle3, radial4 + angle4,
            radial22 + radial2 * angle2 + angle4 / 4,
        )):
            coefficients[index] += mark * coefficient
    return common_mark + delta, ratio, tuple(coefficients)


def angular_shift(shape, exponent, degree=14):
    """Evaluate the Dirichlet angular moment expansion minus one."""
    rank = len(shape)
    powers = [0.0, 0.0] + [fsum(value**j for value in shape) for j in range(2, degree + 1)]
    generating = [1.0]
    falling = rising = 1.0
    terms = []
    for j in range(1, degree + 1):
        generating.append(fsum(powers[i]*generating[j-i] for i in range(1, j+1)) / (2*j))
        falling *= exponent - j + 1
        rising *= rank / 2 + j - 1
        terms.append(falling * generating[j] / rising)
    return fsum(terms)


def log1pmx(value):
    """Stable log(1+x)-x for the centered beta density and tilt."""
    if abs(value) > 0.025:
        return log1p(value) - value
    return value**2 * fsum((-value)**(j-2) * (-1) / j for j in range(2, 13))


def score_increment(m, p, shape, delta=F(0)):
    """Evaluate [Z(d)-Z(0)]/v by centered beta Simpson quadrature."""
    rank = len(shape)
    alpha, zeta, upper = map(float, beta_parameters(m, p, rank))
    _, inverse_ratio, _ = finite_coefficients(m, p, rank, delta)
    odds = alpha / zeta
    relative_sd = sqrt(zeta / (alpha * (alpha + zeta + 1)))
    slope = odds * fsum(d*d/(1-odds*d) for d in shape)
    transformed = [d/(1-odds*d) for d in shape]
    nodes = []
    for i in range(1201):
        rel = relative_sd * (i/30 - 20)
        log_beta = (alpha - 1)*log1pmx(rel) + (zeta - 1)*log1pmx(-odds*rel)
        log_beta += (odds - 1)*rel
        mass = exp(log_beta) * (1 if i in (0, 1200) else (4 if i % 2 else 2))
        change_odds = odds*rel*(1+odds)/(1-odds*rel)
        log_tilt = fsum(log1pmx(-d*change_odds) for d in transformed) - slope*change_odds
        change = expm1(upper*log_tilt)
        root = expm1(0.5*log1p(rel))
        inverse = -root/(1+root)
        nodes.append((mass, mass*change, mass*root, mass*inverse,
                      mass*change*root, mass*change*inverse))
    mass, change, root, inverse, tilted_root, tilted_inverse = map(fsum, zip(*nodes))
    shifts = []
    for raw, tilt, expo in ((inverse, tilted_inverse, -0.5), (root, tilted_root, 0.5)):
        baseline = raw / mass
        radial = (tilt-change*baseline) / ((mass+change)*(1+baseline))
        angular = angular_shift(shape, expo)
        shifts.append(fsum((radial, angular, radial*angular)))
    return fsum((float(inverse_ratio)*shifts[0], shifts[1]))


def score_proxy(m, p, shape, delta=F(0)):
    """Use the degree-four Taylor score in the same units as quadrature."""
    _, _, (g2, g3, g4, g22) = finite_coefficients(m, p, len(shape), delta)
    h2, h3, h4 = (fsum(d**j for d in shape) for j in (2, 3, 4))
    return fsum((float(g2)*h2, float(g3)*h3, float(g4)*h4, float(g22)*h2*h2))


def nearby_radius_increments(r, delta):
    """Two zero-cubic directions whose H2 differ by order r/m at r³/m=1."""
    m, p = r**3, r**3//2
    evaluate = lambda spread: tuple(
        side*sqrt(1 + spread/r)/r for side in ([1, -1] * (r//2))
    )
    low, high = evaluate(-1), evaluate(1)
    actual = score_increment(m, p, high, delta) - score_increment(m, p, low, delta)
    proxy = score_proxy(m, p, high, delta) - score_proxy(m, p, low, delta)
    return m**1.5*sqrt(r)*actual, m**1.5*sqrt(r)*proxy


def tridiagonal_moment_sums(m, p, r):
    """Exact Jacobi mean trace and variance sums of the leading trace terms."""
    gamma = F(p, m)
    beta = 1 - gamma
    odd = [(F(p - i + 1, 2), F(m - p - i + 1, 2)) for i in range(1, r+1)]
    even = [(F(r - i, 2), F(m - r - i + 1, 2)) for i in range(1, r)]

    def mean(params):
        left, right = params
        return left/(left+right)

    def variance(params):
        left, right = params
        return left*right/((left+right)**2*(left+right+1))

    o, e = list(map(mean, odd)), list(map(mean, even))
    trace = sum(o) + sum((1-o[i]-o[i+1])*e[i] for i in range(r-1))
    quadratic_variance = 4*F(m, r)**2*sum(map(variance, even))
    tau = [F(0)] + [F(r-i,r) for i in range(1,r)] + [F(0)]
    cubic_variance = F(m, r)/(gamma*beta)*sum(
        (3*(tau[i]+tau[i+1]-1))**2*variance(par) for i, par in enumerate(odd)
    )
    return trace, quadratic_variance, cubic_variance


class CriticalCalibrationChecks(TestCase):
    def test_exact_quadratic_and_critical_quartic(self):
        for gamma in (F(1, 4), F(1, 2), F(3, 4)):
            with self.subTest(gamma=gamma):
                r, m = 4096, 4096**3
                p = int(m*gamma)
                _, _, (g2, g3, g4, g22) = finite_coefficients(m, p, r)
                self.assertEqual(g2, 0)
                self.assertAlmostEqual(float(r*r*g22), float((gamma/(1-gamma))**2/4), delta=0.004)
                self.assertAlmostEqual(float(r*r*g3), float(-gamma/(2*(1-gamma))), delta=0.02)
                self.assertLess(abs(g4), F(5, r*r))

    def test_compensated_quadratic_coefficient(self):
        for gamma in (F(1, 4), F(1, 2), F(3, 4)):
            r, m = 256, 256**3
            p = int(m*gamma)
            _, _, (g2, _, _, g22) = finite_coefficients(m, p, r, -F(r,m))
            radius = (1-gamma)/gamma * F(r*r,m)
            scale = m**1.5*r**0.5 * float((1-gamma)/gamma*F(r,m))
            self.assertLess(abs(scale*float(g2+2*g22*radius)), 0.025)

    def test_independent_beta_trace_moments_above_critical_rank(self):
        for gamma in (F(1, 4), F(1, 2), F(3, 4)):
            with self.subTest(gamma=gamma):
                r = 1024
                m = 4*r*r*(1 + isqrt(isqrt(r)))  # r³/m grows and r²/m vanishes.
                p = int(m*gamma)
                trace, quad_variance, cubic_variance = tridiagonal_moment_sums(m, p, r)
                self.assertEqual(trace, r*gamma)
                self.assertAlmostEqual(float(quad_variance), 4, delta=0.005)
                self.assertAlmostEqual(float(cubic_variance), 6, delta=0.03)

    def test_paired_conditional_quadrature_sees_radius_response(self):
        rows = []
        for r in (24, 48, 96):
            plain, plain_proxy = nearby_radius_increments(r, F(0))
            corrected, corrected_proxy = nearby_radius_increments(r, -F(1,r*r))
            self.assertAlmostEqual(plain, plain_proxy, delta=10/r**2)
            self.assertAlmostEqual(corrected, corrected_proxy, delta=10/r**2)
            rows.append((plain, corrected))
        self.assertAlmostEqual(rows[-1][0], 1, delta=0.07)
        self.assertLess(abs(rows[-1][1]), 0.045)


if __name__ == "__main__":
    main()
