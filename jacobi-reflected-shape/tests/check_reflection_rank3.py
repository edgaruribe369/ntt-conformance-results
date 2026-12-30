"""Independent deterministic validation for reflected rank-three Jacobi shapes."""

# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import acos, cos, exp, expm1, fsum, lgamma, log1p, pi, prod, sqrt, tanh
import unittest


@lru_cache(maxsize=None)
def legendre_unit(order):
    """Gauss-Legendre nodes and weights on the unit interval."""
    nodes = []
    for index in range((order + 1) // 2):
        root = cos(pi * (index + 0.75) / (order + 0.5))
        for _ in range(20):
            prev, value = 1.0, root
            for degree in range(2, order + 1):
                prev, value = value, ((2 * degree - 1) * root * value
                                      - (degree - 1) * prev) / degree
            derivative = order * (prev - root * value) / (1 - root * root)
            change = value / derivative
            root -= change
            if abs(change) < 1e-15:
                break
        weight = 1 / ((1 - root * root) * derivative**2)
        nodes.append(((1 - root) / 2, weight))
        if order % 2 == 0 or index < order // 2:
            nodes.append(((1 + root) / 2, weight))
    return nodes


def angular_changes(shape):
    """Integrate the root and inverse-root shifts on the sphere."""
    plane_x, plane_y, axis = shape
    rows = []
    count = 32
    circle = [cos(2 * pi * index / count)**2 for index in range(count)]
    for vertical, weight in legendre_unit(32):
        height2 = vertical**2
        for plane_fraction in circle:
            project = (plane_x * plane_fraction + plane_y * (1 - plane_fraction))
            perturbation = (1 - height2) * project + height2 * axis
            radial = expm1(0.5 * log1p(perturbation))
            rows.append((weight * radial / count, -weight * radial / ((1 + radial) * count)))
    return tuple(map(fsum, zip(*rows)))


def beta_pair_shifts(ambient, moving, shape):
    """Return log shape odds and radial powers for each sign by Simpson quadrature.

    The interval is cut at sixteen baseline standard deviations. All benchmarks
    have interior means and enough beta degrees of freedom for this interval.
    Each integral tracks the change from the balanced law without subtracting
    the near-unit root moments.
    """
    lower = (moving - 4) / 2
    upper = (ambient - moving - 4) / 2
    alpha, beta = 1.5 * moving, 3 * upper + 1
    trace = alpha / (alpha + beta)
    deviation = sqrt(beta / (alpha * (alpha + beta + 1)))

    def tilt(ratio):
        return upper * fsum(log1p(-ratio * d) for d in shape)

    def delta_tilt(ratio, center, sign):
        return upper * fsum(
            log1p(-sign * d * (ratio - center) / (1 - sign * d * center))
            for d in shape
        )

    baseline_ratio = trace / (1 - trace)
    panels = 3200
    rows = []
    for index in range(panels + 1):
        step = deviation * (-16 + 32 * index / panels)
        # No unscaled beta density, which would underflow for these dimensions.
        mass = exp((alpha - 1) * log1p(step) + (beta - 1) * log1p(-baseline_ratio * step))
        mass *= 1 if index in (0, panels) else 4 if index % 2 else 2
        ratio = trace * (1 + step) / (1 - trace * (1 + step))
        positive = expm1(delta_tilt(ratio, baseline_ratio, 1))
        negative = expm1(delta_tilt(ratio, baseline_ratio, -1))
        power = expm1(0.5 * log1p(step))
        inverse = -power / (1 + power)
        rows.append((mass, mass * power, mass * inverse,
                     mass * positive, mass * negative,
                     mass * positive * power, mass * positive * inverse,
                     mass * negative * power, mass * negative * inverse))

    mass, power, inverse, pos, neg, pos_p, pos_i, neg_p, neg_i = map(fsum, zip(*rows))
    root0, inverse0 = power / mass, inverse / mass

    def shifted(change, changed_root, changed_inv):
        root = (changed_root - change * root0) / (mass + change)
        inv = (changed_inv - change * inverse0) / (mass + change)
        return root, inv

    opposite_center = upper * fsum(log1p(baseline_ratio * d) for d in shape)
    log_odds = (lower * fsum(log1p(2 * d / (1 - d)) for d in shape)
                + tilt(baseline_ratio) - opposite_center
                + log1p(pos / mass) - log1p(neg / mass))
    log_positive_mass = lower * fsum(log1p(d) for d in shape) + tilt(baseline_ratio) + log1p(pos / mass)
    log_pair_mass = log_positive_mass + log1p(exp(-log_odds))
    return (trace, log_odds, (1 + root0, 1 + inverse0),
            shifted(pos, pos_p, pos_i), shifted(neg, neg_p, neg_i), log_pair_mass)


def folded_changes(ambient, moving, direction, common=0.0, moving_mark=1.0):
    """Compute paired conditional means minus the balanced conditional mean."""
    shape = tuple(value / sqrt(ambient) for value in direction)
    trace, odds, roots, plus, minus, log_mass = beta_pair_shifts(ambient, moving, shape)
    factor = (1 - 1 / ambient) * exp(
        (lgamma(moving / 2) - lgamma((moving - 1) / 2))
        + (lgamma((ambient - 1) / 2) - lgamma(ambient / 2))
    )
    root_mark = moving_mark * factor * (ambient - 1) / (moving - 1) * sqrt(trace)
    inverse_mark = (3 * common + moving_mark) * factor / (2 * sqrt(trace))

    def score_shift(angles, shifts):
        delta_root, delta_inv = shifts
        ang_root, ang_inv = angles
        return root_mark * (delta_root + ang_root * (roots[0] + delta_root)) + inverse_mark * (
            delta_inv + ang_inv * (roots[1] + delta_inv)
        )

    positive = score_shift(angular_changes(shape), plus)
    negative = score_shift(angular_changes(tuple(-d for d in shape)), minus)
    equal = (positive + negative) / 2
    excess = (positive - negative) * tanh(odds / 2) / 2
    return equal, excess, odds, log_mass


def radius_conditioned(ambient, radius_square, common=0.0, moving_offset=0):
    """Integrate |U| on [0,1] with the exact reflected shape density.

    Here radius_square is the GOE-normalized radius at p/m tending to 1/11.
    The Vandermonde weights on the Weyl chamber are absorbed by the change
    of variable from polar angle theta to U=cos(3 theta).
    """
    rows = []
    amplitude = sqrt(20 * radius_square / 3)
    for u, weight in legendre_unit(16):
        angle = acos(u) / 3
        direction = tuple(amplitude * cos(angle + 2 * pi * j / 3) for j in range(3))
        equal, excess, _, log_mass = folded_changes(
            ambient, ambient // 11 + moving_offset, direction, common=common
        )
        weight *= exp(log_mass)
        cubic_square = radius_square**3 * u**2 / 6
        rows.append((weight, weight * cubic_square, weight * (equal + excess)))
    normalizer, angular, score = map(fsum, zip(*rows))
    return angular / normalizer, ambient**2 * score / normalizer


def rank_three_moment(radius_power, cubic_square_power):
    """Moment of X^radius_power (Y^2)^cubic_square_power for traceless GOE3."""
    k = radius_power + 3 * cubic_square_power
    return Fraction(4**k, 6**cubic_square_power * (2*cubic_square_power + 1)) * prod(
        Fraction(5, 2) + index for index in range(k)
    )


def quartic_prediction(direction, linear=Fraction(-181, 400)):
    h2 = fsum(value**2 for value in direction)
    h3 = fsum(value**3 for value in direction)
    return float(linear) * h2 + 283 * h2**2 / 56000, -67 * h3**2 / 560000


class ReflectedRankThreeChecks(unittest.TestCase):
    def test_separate_even_and_density_bias_components(self):
        direction = (2.0, -0.5, -1.5)
        expected_even, expected_excess = quartic_prediction(direction)
        errors = []
        for ambient, density_tol in ((11000, 1.2e-5), (44000, 4e-6), (176000, 1e-6)):
            equal, excess, odds, _ = folded_changes(ambient, ambient // 11, direction)
            errors.append(abs(ambient**2 * equal - expected_even))
            self.assertAlmostEqual(ambient**2 * excess, expected_excess, delta=density_tol)
            self.assertAlmostEqual(sqrt(ambient) * odds,
                                   3 * fsum(value**3 for value in direction) / 100, delta=0.0007)
        self.assertLess(errors[-1], 0.0003)
        self.assertLess(errors[-1], errors[0] / 5)

    def test_exact_curvature_calibration_and_reflection_fixed_point(self):
        ambient = 44000
        moving = ambient // 11
        direction = (1.7, 0.0, -1.7)
        calibration = Fraction(1629 * moving - 409, 33 * (moving - 1) * (120 * moving - 37))
        equal, excess, odds, _ = folded_changes(ambient, moving, direction, common=float(calibration))
        expected_even, _ = quartic_prediction(direction, linear=Fraction(0))
        self.assertAlmostEqual(ambient**2 * equal, expected_even, delta=0.0002)
        self.assertAlmostEqual(excess, 0, places=15)
        self.assertAlmostEqual(odds, 0, places=15)

    def test_half_aspect_ratio_removes_leading_density_imbalance(self):
        direction = (2.0, -0.5, -1.5)
        target = float(Fraction(109, 1820)) * fsum(value**2 for value in direction)**2
        ambient = 176000
        moving = ambient // 2
        alpha, beta = Fraction(3 * moving, 2), Fraction(3 * (ambient - moving - 4), 2) + 1
        tuned_ratio = (
            Fraction(ambient - 1, moving - 1) * (alpha - Fraction(1, 2))
            / (alpha + beta - Fraction(1, 2))
            * (Fraction(1, 5) + (2 * alpha + Fraction(3, 2)) / (beta - 2))
            / (Fraction(3, 5) + (2 * alpha + Fraction(1, 2)) / (beta - 2))
        )
        equal, excess, odds, _ = folded_changes(
            ambient, moving, direction, common=float((2 * tuned_ratio - 1) / 3)
        )
        self.assertAlmostEqual(ambient**2 * (equal + excess), target, delta=0.0003)
        self.assertAlmostEqual(ambient**2 * excess, 0, delta=1e-5)
        self.assertAlmostEqual(sqrt(ambient) * odds, 0, delta=0.0001)

    def test_detuning_can_attain_the_minimum_variance(self):
        ambient = 176000
        direction = (2.0, -0.5, -1.5)
        expected_even, expected_excess = quartic_prediction(direction, linear=Fraction(-73, 80))
        equal, excess, _, _ = folded_changes(ambient, ambient // 11 + 5, direction,
                                          common=53 / (120 * ambient))
        self.assertAlmostEqual(ambient**2 * equal, expected_even, delta=0.0015)
        self.assertAlmostEqual(ambient**2 * excess, expected_excess, delta=1e-5)

    def test_radius_conditioning_uses_exact_angular_weights(self):
        radius = 10.0
        target_cubic_square = radius**3 / 18
        target = -181 * radius / 40 + 283 * radius**2 / 560 - 67 * radius**3 / 10080
        first = radius_conditioned(11000, radius)
        last = radius_conditioned(176000, radius)
        self.assertLess(abs(last[0] - target_cubic_square),
                        abs(first[0] - target_cubic_square) / 5)
        self.assertAlmostEqual(last[0], target_cubic_square, delta=0.002)
        self.assertLess(abs(last[1] - target), abs(first[1] - target) / 5)
        self.assertAlmostEqual(last[1], target, delta=0.004)
        tuned = radius_conditioned(176000, radius, common=53 / (120 * 176000), moving_offset=5)
        tuned_limit = target + (-73 / 8 + 181 / 40) * radius
        self.assertAlmostEqual(tuned[1], tuned_limit, delta=0.01)

    def test_exact_radius_conditioned_variances(self):
        angular_variance = Fraction(67, 560)**2 * rank_three_moment(6, 0) / 405
        self.assertEqual(angular_variance, Fraction(641927, 420))
        for linear, target_variance in ((Fraction(-181, 40), Fraction(103447, 105)),
                                        (Fraction(-73, 8), Fraction(2915, 21))):
            terms = ((linear, 1), (Fraction(283, 560), 2), (Fraction(-67, 10080), 3))
            mean = sum(c * rank_three_moment(k, 0) for c, k in terms)
            variance = sum(c * d * rank_three_moment(k + l, 0)
                           for (c, k), (d, l) in product(terms, repeat=2)) - mean**2
            self.assertEqual(variance, target_variance)

    def test_exact_limit_moments_and_optimal_linear_coefficient(self):
        square, cubic_square = Fraction(283, 560), Fraction(-67, 560)
        for linear, target_mean, target_variance in (
            (Fraction(-181, 40), Fraction(35, 4), Fraction(70381, 28)),
            (Fraction(0), Fraction(54), Fraction(1399393, 280)),
            (Fraction(-73, 8), Fraction(-149, 4), Fraction(233409, 140)),
        ):
            terms = [(linear, 1, 0), (square, 2, 0), (cubic_square, 0, 1)]
            mean = sum(c * rank_three_moment(k, h) for c, k, h in terms)
            variance = sum(c * d * rank_three_moment(k + l, h + j)
                           for (c, k, h), (d, l, j) in product(terms, repeat=2)) - mean**2
            self.assertEqual(mean, target_mean)
            self.assertEqual(variance, target_variance)
        covariance = (square * (rank_three_moment(3, 0) - 10 * rank_three_moment(2, 0))
                      + cubic_square * (rank_three_moment(1, 1) - 10 * rank_three_moment(0, 1)))
        self.assertEqual(covariance / 40, Fraction(73, 8))


if __name__ == "__main__":
    unittest.main()
