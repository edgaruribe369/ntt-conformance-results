# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Reproduce exact minima and check loss operators on the Fock basis."""

from fractions import Fraction
from itertools import combinations, product
from cmath import exp
from math import comb, gcd, sin, sqrt
import unittest


def moment_families(bound):
    """Enumerate every family of at least two distinct equal-moment pairs."""
    groups = {}
    for left, next_left, right, next_right in combinations(range(bound + 1), 4):
        numerator = next_left * next_right - left * right
        denominator = next_left + next_right - left - right
        if not next_left * denominator < numerator < right * denominator:
            continue
        common = gcd(numerator, denominator)
        numerator //= common
        denominator //= common
        product_of_distances = ((numerator - denominator * left)
                                * (denominator * right - numerator))
        key = numerator, denominator, product_of_distances
        groups.setdefault(key, set()).update(((left, right), (next_left, next_right)))
    return groups


def loss_images(total, pairs, mean, lost, first):
    """Return pattern outputs with exact squared coefficients and upper-site labels."""
    rows = []
    for left, right in pairs:
        images = {}
        for is_high, n in enumerate((left, right)):
            second = lost - first
            if n < first or total - n < second:
                continue
            weight = Fraction(mean - left if is_high else right - mean, right - left)
            weight *= comb(n, first) * comb(total - n, second)
            images[n - first] = weight, is_high
        rows.append(images)
    return rows


def raw_corrects(total, pairs, mean, signs):
    """Check the scalar Knill--Laflamme compressions for all six loss patterns.

    The Kraus coefficients are proportional to the annihilation coefficients
    by factors constant within a loss pattern. Different total losses give
    orthogonal output. Within one pattern diagonal norms are rational.
    Between distinct patterns at the same total there are at most two
    signed square roots in any logical matrix entry, permitting exact tests.
    """
    for lost in range(3):
        patterns = [loss_images(total, pairs, mean, lost, first)
                    for first in range(lost + 1)]
        for rows in patterns:
            norms = [sum(weight for weight, _ in row.values()) for row in rows]
            if len(set(norms)) != 1:
                return False
            for a, b in combinations(rows, 2):
                if a.keys() & b.keys():
                    return False
        for left, right in combinations(patterns, 2):
            diagonal = []
            for i in range(len(pairs)):
                hits = left[i].keys() & right[i].keys()
                if not hits:
                    diagonal.append((0, 0))
                    continue
                occupation, = hits
                left_weight, left_high = left[i][occupation]
                right_weight, right_high = right[i][occupation]
                diagonal.append((left_weight * right_weight,
                                 signs[i]**(left_high + right_high)))
            if len(set(diagonal)) != 1:
                return False
            for i, j in product(range(len(pairs)), repeat=2):
                if i == j:
                    continue
                hits = left[i].keys() & right[j].keys()
                if not hits:
                    continue
                if len(hits) == 1:
                    return False
                terms = []
                for occupation in hits:
                    left_weight, left_high = left[i][occupation]
                    right_weight, right_high = right[j][occupation]
                    terms.append((left_weight * right_weight,
                                  signs[i]**left_high * signs[j]**right_high))
                if terms[0][0] != terms[1][0] or terms[0][1] == terms[1][1]:
                    return False
    return True


def overlap_screen(pairs):
    """Reject single overlaps and report whether any signed test is needed."""
    assisted = False
    supports = [set(pair) for pair in pairs]
    for i, j in product(range(len(supports)), repeat=2):
        if i == j:
            continue
        source, target = supports[i], supports[j]
        for shift in (1, 2):
            hits = sum(n + shift in target for n in source)
            if hits == 1:
                return None
            assisted |= hits == 2
    for shift in (1, 2):
        same_word_hits = sum(high - low == shift for low, high in pairs)
        if same_word_hits not in (0, len(pairs)):
            return None
        assisted |= same_word_hits != 0
    return assisted


def exact_minima(bound, dimensions):
    """Exhaust equal-moment families and raw moments for potentially aided words."""
    allowed, separated = {}, {}
    for (numerator, denominator, _), family in moment_families(bound).items():
        if len(family) < min(dimensions):
            continue
        for dimension in dimensions:
            if len(family) < dimension:
                break
            for pairs in combinations(sorted(family), dimension):
                number = pairs[-1][1]
                baseline = separated.get(dimension, (bound + 1,))[0]
                incumbent = allowed.get(dimension, (bound + 1,))[0]
                if number >= max(baseline, incumbent):
                    continue
                screen = overlap_screen(pairs)
                if screen is None:
                    continue
                mean = Fraction(numerator, denominator)
                if not screen:
                    signs = (1,) * dimension
                    if number < baseline:
                        separated[dimension] = number, pairs, mean
                    if number < incumbent:
                        allowed[dimension] = number, pairs, mean, signs
                    continue
                for total in range(number, incumbent):
                    for tail in product((1, -1), repeat=dimension - 1):
                        signs = (1,) + tail
                        if raw_corrects(total, pairs, mean, signs):
                            allowed[dimension] = total, pairs, mean, signs
                            break
                    else:
                        continue
                    break
    return allowed, separated


class PhaseAssistedLossTests(unittest.TestCase):
    def test_exact_minima(self):
        assisted, separated = exact_minima(48, (2, 3, 4, 5))
        self.assertEqual({k: result[0] for k, result in assisted.items()},
                         {2: 7, 3: 24, 4: 32, 5: 48})
        self.assertEqual({k: result[0] for k, result in separated.items()},
                         {2: 9, 3: 24, 4: 35, 5: 48})
        for total, pairs, mean, signs in assisted.values():
            self.assertTrue(raw_corrects(total, pairs, mean, signs))
        for total, pairs, mean in separated.values():
            self.assertTrue(raw_corrects(total, pairs, mean, (1,) * len(pairs)))

    def test_ququart_requires_phase_and_center(self):
        pairs = ((0, 19), (8, 22), (10, 24), (13, 32))
        mean = Fraction(16)
        self.assertTrue(raw_corrects(32, pairs, mean, (1, 1, -1, 1)))
        self.assertFalse(raw_corrects(32, pairs, mean, (1, 1, 1, 1)))
        self.assertFalse(raw_corrects(33, pairs, mean, (1, 1, -1, 1)))

    def test_phase_overlap_and_helstrom_coefficient(self):
        total, dimension = 32, 4
        low, high = 8, 22
        left = Fraction(3, 7)
        first = left * comb(total - low, 2)
        second = (1 - left) * comb(total - high, 2)
        norm = first + second
        self.assertEqual((first, second, norm),
                         (Fraction(828, 7), Fraction(180, 7), 144))
        self.assertEqual(first * second / (2 * dimension * norm),
                         Fraction(1035, 392))
        for error in (0., 0.1, 1., 3.141592653589793):
            u = (sqrt(first / norm), sqrt(second / norm))
            v = (sqrt(second / norm), -exp(1j * error) * sqrt(first / norm))
            overlap = abs(sum(x.conjugate() * y for x, y in zip(u, v)))
            self.assertAlmostEqual(overlap, sqrt(115) / 14 * abs(sin(error / 2)))
            # The eigenprojection of |u><u|−|v><v| with positive eigenvalue.
            gap = sqrt(1 - overlap**2)
            projection = [
                [(int(i == j) + (u[i] * u[j].conjugate()
                                  - v[i] * v[j].conjugate()) / gap) / 2
                 for j in range(2)]
                for i in range(2)
            ]
            successes = []
            for vector in (u, v):
                successes.append(sum(vector[i].conjugate() * projection[i][j]
                                     * vector[j] for i in range(2) for j in range(2)).real)
            self.assertAlmostEqual(successes[0], (1 + gap) / 2)
            self.assertAlmostEqual(1 - successes[1], (1 + gap) / 2)

    def test_classification_against_raw_operators(self):
        for (numerator, denominator, _), family in moment_families(14).items():
            mean = Fraction(numerator, denominator)
            for pairs in combinations(sorted(family), 2):
                for total in range(pairs[-1][1], 15):
                    low, high = zip(*pairs)
                    gaps = [b - a for a, b in zip(low + high, (low + high)[1:])]
                    separated = min(gaps) >= 3
                    mirrored = (gaps[0] == gaps[2] == 2 and gaps[1] >= 3
                                and 2 * mean == total)
                    for sign in (-1, 1):
                        self.assertEqual(raw_corrects(total, pairs, mean, (1, sign)),
                                         separated or (mirrored and sign == -1))


if __name__ == "__main__":
    unittest.main()
