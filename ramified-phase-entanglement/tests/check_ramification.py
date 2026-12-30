"""Exact checks of local p-adic normal forms and collision-enhanced purity."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from collections import Counter
from fractions import Fraction
from unittest import TestCase


def transformed_distribution(prime, depth, branches):
    """Weights from (center value, ball depth, order, Taylor coefficient)."""
    modulus = prime ** depth
    distribution = Counter()
    for value, ball_depth, order, coefficient in branches:
        multiplier = coefficient * prime ** (ball_depth * order)
        shifted_modulus = modulus
        factor = multiplier
        while shifted_modulus > 1 and factor % prime == 0:
            shifted_modulus //= prime
            factor //= prime
        mass = Fraction(1, prime ** ball_depth * shifted_modulus)
        for coordinate in range(shifted_modulus):
            output = (value + multiplier * pow(coordinate, order, shifted_modulus)) % modulus
            distribution[output] += mass
    return distribution


def exact_distribution(polynomial, prime, depth):
    modulus = prime ** depth
    counts = Counter(polynomial(x) % modulus for x in range(modulus))
    return Counter({output: Fraction(count, modulus) for output, count in counts.items()})


def purity(distribution):
    return sum(weight * weight for weight in distribution.values())


class RamificationChecks(TestCase):
    def test_wild_deep_ball_preserves_the_power_histogram(self):
        for prime, order, valuation in ((2, 2, 0), (3, 3, 0), (2, 4, 1), (3, 6, 2)):
            exponent = order
            ramification = 0
            while exponent % prime == 0:
                exponent //= prime
                ramification += 1
            ball_depth = valuation + 2 * ramification + 1
            for reduced_depth in range(1, 6):
                modulus = prime ** reduced_depth
                perturbed = Counter(
                    pow(u, order, modulus) * (1 + prime ** (ball_depth - valuation) * u) % modulus
                    for u in range(modulus)
                )
                pure = Counter(pow(u, order, modulus) for u in range(modulus))
                self.assertEqual(perturbed, pure)

    def test_quartic_collision_matches_each_congruence_output(self):
        branches = [(0, 1, 2, 4), (0, 1, 2, 4), (1, 1, 2, -2),
                    (9, 1, 1, 24), (9, 1, 1, -24)]
        for depth in range(1, 7):
            actual = exact_distribution(lambda x: (x * x - 1) ** 2, 5, depth)
            self.assertEqual(transformed_distribution(5, depth, branches), actual)
            if depth >= 2:
                self.assertEqual(purity(actual) * 5 ** depth,
                                 4 * depth - Fraction(11, 5))

    def test_cubic_ramification_plus_regular_complement(self):
        def polynomial(x):
            return x ** 3 - 3 * x

        branches = [(polynomial(c), 2, 2, 3 * c) for c in (-1, 1)]
        branches += [(polynomial(c), 2, 1, 3 * (c * c - 1)) for c in (0, 3, 6)]
        branches += [(polynomial(c + 9 * k), 3, 1, 3 * ((c + 9 * k) ** 2 - 1))
                     for c in (2, 4, 5, 7) for k in range(3)]
        for depth in range(1, 7):
            self.assertEqual(transformed_distribution(3, depth, branches),
                             exact_distribution(polynomial, 3, depth))

    def test_wild_cubic_singular_images_overlap_a_regular_image(self):
        def polynomial(x):
            return x ** 3 - 3 * x

        branches = [(polynomial(c), 3, 2, 3 * c) for c in (-1, 1)]
        branches.append((0, 1, 1, -3))
        branches += [(polynomial(c), 4, 1, 3 * (c * c - 1)) for c in (3, 5, 11, 13)]
        for depth in range(1, 12):
            expected = exact_distribution(polynomial, 2, depth)
            self.assertEqual(transformed_distribution(2, depth, branches), expected)
            self.assertTrue(all(output % 2 == 0 for output in expected))

    def test_nominal_degree_does_not_determine_deterministic_rank(self):
        squared_square = exact_distribution(lambda x: (x * x - 1) ** 2, 5, 4)
        monomial = exact_distribution(lambda x: x ** 4, 5, 4)
        self.assertEqual(purity(squared_square), Fraction(69, 3125))
        self.assertEqual(max(squared_square.values()), Fraction(2, 25))
        self.assertEqual(max(monomial.values()), Fraction(1, 5))
        self.assertEqual(1 // max(squared_square.values()), 12)
        self.assertEqual(1 // max(monomial.values()), 5)


if __name__ == "__main__":
    import unittest
    unittest.main()
