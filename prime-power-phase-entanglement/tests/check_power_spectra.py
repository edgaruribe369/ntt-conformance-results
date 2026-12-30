"""Independent checks for arithmetic entanglement of power-controlled phases."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from cmath import exp
from collections import Counter
from fractions import Fraction
from math import gcd, pi, prod
from unittest import TestCase


def kernel_size(prime, depth, exponent):
    if prime != 2:
        return gcd(exponent, (prime - 1) * prime ** (depth - 1))
    if depth == 1:
        return 1
    return gcd(exponent, 2) * gcd(exponent, 2 ** (depth - 2))


def prime_power_profile(prime, depth, exponent):
    """Return a histogram mapping fiber size to the number of those fibers."""
    profile = Counter({prime ** (depth - (depth + exponent - 1) // exponent): 1})
    for valuation in range((depth - 1) // exponent + 1):
        residual_depth = depth - exponent * valuation
        unit_kernel = kernel_size(prime, residual_depth, exponent)
        size = prime ** ((exponent - 1) * valuation) * unit_kernel
        multiplicity = (prime - 1) * prime ** (residual_depth - 1) // unit_kernel
        profile[size] += multiplicity
    return profile


def direct_profile(modulus, exponent):
    fibers = Counter(pow(value, exponent, modulus) for value in range(modulus))
    return Counter(fibers.values())


def tensor_profiles(first, second):
    profile = Counter()
    for left_size, left_count in first.items():
        for right_size, right_count in second.items():
            profile[left_size * right_size] += left_count * right_count
    return profile


def concentration_probability(profile, modulus, target_rank):
    sizes = sorted(profile.elements(), reverse=True)
    if target_rank > len(sizes):
        return Fraction(0)
    return min(
        Fraction(target_rank * sum(sizes[prefix:]),
                 modulus * (target_rank - prefix))
        for prefix in range(target_rank)
    )


class PowerPhaseChecks(TestCase):
    def test_analytic_fibers_match_exact_enumeration_at_prime_powers(self):
        exponents = (1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 24, 27, 81)
        for prime, max_depth in ((2, 9), (3, 6), (5, 4), (7, 3), (11, 3)):
            for depth in range(1, max_depth + 1):
                modulus = prime ** depth
                for exponent in exponents:
                    expected = direct_profile(modulus, exponent)
                    actual = prime_power_profile(prime, depth, exponent)
                    self.assertEqual(actual, expected, (prime, depth, exponent))
                    self.assertEqual(sum(size * count for size, count in actual.items()), modulus)

    def test_crt_multiplies_fibers_at_mixed_prime_powers(self):
        factors = ((2, 4), (3, 3), (5, 1))
        modulus = 16 * 27 * 5
        for exponent in (2, 3, 4, 6, 12, 18, 121):
            profile = Counter({1: 1})
            for prime, depth in factors:
                profile = tensor_profiles(profile, prime_power_profile(prime, depth, exponent))
            self.assertEqual(profile, direct_profile(modulus, exponent))

    def test_fourier_readout_recovers_fiber_weights(self):
        for modulus, exponent in ((4, 2), (8, 3), (9, 4), (10, 2)):
            for value in range(modulus):
                # A Fourier transform on the control selects its residue label.
                coefficients = [
                    sum(exp(2j * pi * x * (pow(value, exponent, modulus) - label) / modulus)
                        for x in range(modulus)) / modulus
                    for label in range(modulus)
                ]
                for label, actual in enumerate(coefficients):
                    expected = 1 if label == pow(value, exponent, modulus) else 0
                    self.assertAlmostEqual(abs(actual - expected), 0)

    def test_equal_rank_concentration_probabilities_cross(self):
        first = direct_profile(155, 10)
        second = direct_profile(155, 12)
        self.assertEqual(first, Counter({20: 6, 10: 3, 2: 2, 1: 1}))
        self.assertEqual(second, Counter({24: 5, 6: 5, 4: 1, 1: 1}))
        self.assertEqual(sum(first.values()), sum(second.values()))
        self.assertEqual(concentration_probability(first, 155, 7), 1)
        self.assertEqual(concentration_probability(second, 155, 7), Fraction(49, 62))
        self.assertEqual(concentration_probability(first, 155, 10), Fraction(10, 31))
        self.assertEqual(concentration_probability(second, 155, 10), Fraction(14, 31))
        self.assertEqual(concentration_probability(first, 155, 13), 0)

    def test_dyadic_last_valuation_can_be_smaller_than_an_earlier_one(self):
        # For k=2 and a=5, t=2 and the zero fiber have four roots,
        # while t=1 contributes eight.
        self.assertEqual(prime_power_profile(2, 5, 2), Counter({4: 6, 8: 1}))

    def test_general_peak_formula_matches_all_valuation_classes(self):
        for prime in (2, 3, 5, 7, 11, 13):
            for depth in range(1, 22):
                for exponent in range(2, 31):
                    quotient, residue = divmod(depth - 1, exponent)
                    residue += 1
                    peak = max(prime ** (depth - quotient - 1),
                               prime ** ((exponent - 1) * quotient)
                               * kernel_size(prime, residue, exponent))
                    if prime == exponent == 2 and residue == 1 and quotient:
                        peak = 2 ** (quotient + 1)
                    self.assertEqual(max(prime_power_profile(prime, depth, exponent)), peak)

    def test_square_peak_and_deterministic_rank_at_composite_moduli(self):
        for factors in (((2, 1), (3, 2)), ((2, 5), (3, 3)),
                        ((3, 3), (5, 1)), ((5, 2), (7, 2))):
            modulus = prod(p ** depth for p, depth in factors)
            peak_size = 1
            for prime, depth in factors:
                if (prime, depth) == (2, 1):
                    factor = 1
                elif depth % 2 == 0:
                    factor = prime ** (depth // 2)
                else:
                    factor = 2 * prime ** (depth // 2)
                peak_size *= factor
            profile = direct_profile(modulus, 2)
            self.assertEqual(max(profile), peak_size)
            deterministic_rank = modulus // peak_size
            self.assertEqual(concentration_probability(profile, modulus, deterministic_rank), 1)
            self.assertLess(concentration_probability(profile, modulus, deterministic_rank + 1), 1)
