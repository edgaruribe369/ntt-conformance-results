"""Exact checks of the weighted-valuation law and worked products."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from unittest import TestCase


def grouped_weights(prime, depth, powers):
    q = [F(0)] * depth
    q[0] = F(1)
    for power in powers:
        q = [sum(q[t - power * v] * F(prime - 1, prime ** (v + 1))
                 for v in range(t // power + 1)) for t in range(depth)]
    weights = Counter({1 - sum(q): 1})
    modulus = prime ** depth
    degree = gcd(*powers)
    for t, mass in enumerate(q):
        if not mass:
            continue
        units = [(x % (modulus // prime ** t)) for x in range(modulus // prime ** t)
                 if x % prime != 0]
        images = {pow(x, degree, modulus // prime ** t) for x in units}
        weights[mass / len(images)] += len(images)
    return weights


def purity(weights):
    return sum(value * value * count for value, count in weights.items())


def vidal(weights, target):
    ordered = sorted(weights.elements(), reverse=True)
    prefix = F(0)
    constraints = []
    for j in range(target):
        constraints.append((1 - prefix) / (1 - F(j, target)))
        if j < len(ordered):
            prefix += ordered[j]
    return min(constraints)


class WeightedProducts(TestCase):
    def test_small_product_histograms_match_exact_valuation_convolution(self):
        for prime, depth, powers in ((2, 4, (2, 2)), (3, 3, (2, 3)),
                                      (3, 2, (1, 2, 4)), (5, 2, (4, 2))):
            modulus = prime ** depth
            histogram = Counter(prod(pow(v, k, modulus) for v, k in zip(values, powers)) % modulus
                                for values in product(range(modulus), repeat=len(powers)))
            weights = Counter(F(n, modulus ** len(powers)) for n in histogram.values())
            self.assertEqual(weights, grouped_weights(prime, depth, powers))

    def test_product_squares_purity_and_nonunit_concentration(self):
        single = grouped_weights(3, 4, (2,))
        double = grouped_weights(3, 4, (2, 2))
        self.assertEqual(sum(single.values()), 31)
        self.assertEqual(sum(double.values()), 31)
        self.assertEqual(purity(single), F(11, 243))
        self.assertEqual(purity(double), F(227, 2187))
        self.assertEqual(vidal(single, 9), 1)
        self.assertEqual(vidal(double, 9), F(4, 5))
        for half_depth in range(1, 6):
            c = F(2, 3)
            predicted = ((1 + c * half_depth) ** 2
                         + 2 * c ** 3 * sum(x * x for x in range(1, half_depth + 1)))
            predicted /= 3 ** (2 * half_depth)
            self.assertEqual(purity(grouped_weights(3, 2 * half_depth, (2, 2))), predicted)
