"""Checks the noncyclic witness construction and its modeled readout."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from itertools import product
from math import log, sqrt
from unittest import TestCase


def character(a, b):
    return (-1) ** ((a & b).bit_count() % 2)


def sector_effect(x, y, j, k):
    flag = 4
    if x == flag and y == flag:
        return F(0)
    if x == flag:
        return F(character(y, j ^ k), 20)
    if y == flag:
        return F(1, 5) if x == j == k else F(0)
    left = 3 if j == x else 1
    right = 3 if k == x else 1
    return F(left * right * character(y, j ^ k), 80)


class AbelianExamples(TestCase):
    def test_noncyclic_central_pair_and_boundary_parent(self):
        a_group = set(range(8))
        b_group = {0, 1, 2, 3, 8, 9, 10, 11}
        self.assertEqual({a for a in a_group if all(character(a, b) == 1 for b in b_group)}, {0, 4})
        self.assertEqual({b for b in b_group if all(character(a, b) == 1 for a in a_group)}, {0, 8})
        for label, j, k in product(range(5), range(4), range(4)):
            a_effect = sum(sector_effect(label, y, j, k) for y in range(5))
            b_effect = sum(sector_effect(x, label, j, k) for x in range(5))
            if label == 4:
                target_a = target_b = F(j == k, 5)
            else:
                uniform = F(j == k, 20)
                target_a = uniform + F(3, 5) * (j == k == label)
                target_b = uniform + F(3, 20) * character(label, j ^ k)
            self.assertEqual(a_effect, target_a)
            self.assertEqual(b_effect, target_b)

    def test_unequal_replacement_budget_and_modeled_sampling_gap(self):
        eta = F(3, 5)
        difference_squared = (2 * eta - 1) ** 2
        biased_budget_squared = 4 * (1 - eta) ** 2 * F(1, 4) * F(1, 2) / 4
        uniform_budget_squared = 4 * (1 - eta) ** 2 * F(1, 2) ** 2 / 4
        self.assertLess(biased_budget_squared, difference_squared)
        self.assertEqual(uniform_budget_squared, difference_squared)
        gap = F(1, 2) * (2 * F(5, 6) - 1) - 2 * F(1, 8)
        self.assertEqual(gap, F(1, 12))
        self.assertGreater(gap, 2 * sqrt(log(20) / 2000))
