# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent checks for the compressed four-setting ternary experiment."""

from cmath import exp
from fractions import Fraction
from math import ceil, comb, isqrt, log, pi, sqrt
from unittest import TestCase, main


ORDER = 12
DIMENSION = 3**11
BETA = Fraction(2, 243)
EFFICIENCY = Fraction(83, 324)
FIRST = "011022101000"
SECOND = "020211022000"
FOURTH = (
    "000000111111", "000022222200", "001111110000", "002200220022",
    "010212010212", "011202102120", "012021012021", "012120101202",
    "020112201021", "021021200112", "021201021201", "022110022110",
)


def inner(left, right):
    return sum(x.conjugate() * y for x, y in zip(left, right))


def norm(vector):
    return sqrt(inner(vector, vector).real)


def add_columns(columns, coefficients):
    return tuple(sum(c * v for c, v in zip(coefficients, row)) for row in zip(*columns))


def hadamards():
    root = exp(2j * pi / 3)
    eye = tuple(tuple(int(i == j) for i in range(ORDER)) for j in range(ORDER))
    old = [
        tuple(tuple(root**int(word[2 * ((j//2-i//2) % 6) + ((j-i) % 2)])
                    / sqrt(ORDER) for i in range(ORDER)) for j in range(ORDER))
        for word in (FIRST, SECOND)
    ]
    fourth = tuple(tuple(root**int(a) / sqrt(ORDER) for a in word) for word in FOURTH)
    return (eye, *old, fourth)


def isoclinic_directions(n, beta):
    """Canonical realization with Gram (1-beta)I + beta J."""
    return tuple((sqrt(beta),) + tuple(sqrt(1-beta) * int(i == j) for j in range(n))
                 for i in range(n))


def selected_efficiencies(weights, beta):
    # Normalize each power iteration. The worked weights are far from degenerate.
    n = len(weights)
    w = tuple(sqrt(x) for x in weights)
    gram = tuple(tuple((1-beta) * int(i == j) + beta for j in range(n))
                 for i in range(n))
    weighted = tuple(tuple(w[i] * gram[i][j] * w[j] for j in range(n))
                     for i in range(n))
    z = tuple(1 / sqrt(n) for _ in range(n))
    for _ in range(230):
        trial = add_columns(weighted, z)
        root = norm(trial)
        z = tuple(x / root for x in trial)
    coefficients = tuple(weight * x / sqrt(root) for weight, x in zip(w, z))
    return root, z, coefficients


def sqrt_interval(a, digits=15):
    """Outward rational bounds, using only integer arithmetic."""
    scale = 10**digits
    p = isqrt(a.numerator * scale**2 // a.denominator)
    return Fraction(p, scale), Fraction(p+1, scale)


class OperationalCompressionChecks(TestCase):
    def test_reconstructed_four_measurements_and_weighted_perron_source(self):
        bases = hadamards()
        for basis_index, basis in enumerate(bases):
            for i, left in enumerate(basis):
                for j, right in enumerate(basis):
                    self.assertAlmostEqual(abs(inner(left, right)), float(i == j), places=13)
                for other in bases[basis_index+1:]:
                    for right in other:
                        self.assertAlmostEqual(abs(inner(left, right)), 1 / sqrt(ORDER), places=13)
        for weights in ((0.25,) * 4, (0.4, 0.3, 0.2, 0.1)):
            directions = isoclinic_directions(4, float(BETA))
            root, z, coefficients = selected_efficiencies(weights, float(BETA))
            source = add_columns(directions, coefficients)
            self.assertAlmostEqual(norm(source), 1, places=13)
            score = 0
            for i, (direction, basis) in enumerate(zip(directions, bases)):
                amplitude = inner(source, direction)
                efficiency = root * z[i]**2 / weights[i]
                self.assertAlmostEqual(amplitude**2, efficiency, places=13)
                # On the normalized |Phi>, Alice and Bob probabilities for
                # outcomes (a,b) are eta_i |<R_ia,R_ib>|² / k.
                correct = sum(abs(amplitude * inner(right, right))**2 / ORDER
                              for right in basis)
                self.assertAlmostEqual(correct, efficiency, places=13)
                self.assertAlmostEqual(weights[i] * correct / root, z[i]**2, places=13)
                score += weights[i] * correct
            self.assertAlmostEqual(score, root, places=13)
            if weights[0] == 0.25:
                self.assertAlmostEqual(score, float(EFFICIENCY), places=14)

    def test_efficiency_region_construction_and_small_complement(self):
        beta = 0.5
        n = 2
        directions = isoclinic_directions(n, beta)
        kappa = beta / (1 + (n-1) * beta)
        for efficiencies, phases, expected in (
                ((0.2, 0.1), (1, 1), 0.4 - 4 * sqrt(0.02) / 3),
                ((0.5, 0.5), (1, exp(pi * 1j / 3)), 1)):
            selected = tuple(sqrt(t) * phase for t, phase in zip(efficiencies, phases))
            total = sum(selected)
            coefficients = tuple((a-kappa*total) / (1-beta) for a in selected)
            vector = add_columns(directions, coefficients)
            self.assertAlmostEqual(norm(vector)**2, expected, places=13)
            if expected < 1:
                # Add a new orthogonal direction for the unused component.
                vector = vector + (sqrt(1-expected),)
                directions_here = tuple(v + (0,) for v in directions)
            else:
                directions_here = directions
            self.assertAlmostEqual(norm(vector), 1, places=13)
            for direction, eta in zip(directions_here, efficiencies):
                self.assertAlmostEqual(abs(inner(direction, vector))**2, eta, places=13)

    def test_schmidt_caps_and_robust_trial_budget(self):
        q = (1 + 3 * sqrt(11/12)) / 4
        raw_cap = float(EFFICIENCY) * q
        old_cap = (1 + 3 * sqrt(11/DIMENSION)) / 4
        self.assertAlmostEqual(raw_cap, 0.24799332548713598, places=14)
        self.assertAlmostEqual(old_cap, 0.25591004387503913, places=14)
        for cap, delta, expected in ((raw_cap, 0, 89553),
                                    (old_cap, 0, 86755440),
                                    (raw_cap, 0.001, 156901)):
            gap = float(EFFICIENCY) - cap - 2 * delta
            self.assertEqual(ceil(2 * log(20) / gap**2), expected)

    def test_exact_first_click_protocol(self):
        lo, hi = sqrt_interval(Fraction(11, 12))
        lo, hi = (1 + 3*lo)/4, (1 + 3*hi)/4
        self.assertLess(hi**93, Fraction(1, 20))
        self.assertGreater(lo**92, Fraction(1, 20))

        def insufficient_clicks(n):
            numer = sum(comb(n, j) * 83**j * 241**(n-j) for j in range(93))
            return Fraction(numer, 324**n)

        self.assertLess(insufficient_clicks(418), Fraction(1, 20))
        self.assertGreater(insufficient_clicks(417), Fraction(1, 20))


    def test_click_envelope_endpoints_and_concavity(self):
        lam = float(EFFICIENCY)
        lam2 = (1-float(BETA))/4
        p = (1 + 3*sqrt(11/12))/4

        def envelope(tau):
            if tau == 0:
                return 0
            u = lam * max(0, tau-lam2) / ((lam-lam2)*tau)
            if u <= p:
                return tau
            return tau * (sqrt(p*u) + sqrt((1-p)*max(0, 1-u)))**2

        self.assertAlmostEqual(envelope(lam), lam*p, places=14)
        self.assertAlmostEqual(envelope(lam2), lam2, places=14)
        cutoff = lam*lam2/(lam-(lam-lam2)*p)
        self.assertAlmostEqual(envelope(cutoff), cutoff, places=14)
        # Sample in the narrow nontrivial branch and on both sides of the join.
        samples = sorted({lam*i/250 for i in range(251)} |
                         {cutoff + (lam-cutoff)*i/250 for i in range(251)})
        for left, mid, right in zip(samples, samples[1:], samples[2:]):
            t = (mid-left)/(right-left)
            self.assertGreaterEqual(envelope(mid) + 1e-14,
                                    (1-t)*envelope(left) + t*envelope(right))
        gap = lam - lam*p
        self.assertAlmostEqual(gap, 0.008179514019036882, places=14)

    def test_exact_noisy_conditional_protocol(self):
        def at_most_ten_errors(success):
            a, b = success.numerator, success.denominator
            numerator = sum(comb(700,j)*a**(700-j)*(b-a)**j for j in range(11))
            return Fraction(numerator, b**700)

        delta = Fraction(1, 1_000)
        _, sqrt_hi = sqrt_interval(Fraction(11, 12))
        ideal_null_hi = (1+3*sqrt_hi)/4
        null_cap = (EFFICIENCY*ideal_null_hi+delta)/(EFFICIENCY-delta)
        target_floor = (EFFICIENCY-delta)/(EFFICIENCY+delta)
        self.assertLess(null_cap, Fraction(9758, 10_000))
        self.assertGreater(target_floor, Fraction(9922, 10_000))
        null_probability = at_most_ten_errors(Fraction(9758, 10_000))
        target_probability = at_most_ten_errors(Fraction(9922, 10_000))
        self.assertLess(null_probability, Fraction(1,20))
        self.assertGreater(target_probability, Fraction(95,100))



if __name__ == "__main__":
    main()
