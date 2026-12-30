"""Independent stdlib checks of cubic and quartic phase spectra."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from collections import Counter
from fractions import Fraction
from unittest import TestCase, main


def histogram(function, modulus):
    return Counter(function(x) % modulus for x in range(modulus))


def spectrum(function, modulus):
    return Counter(Fraction(weight, modulus) for weight in histogram(function, modulus).values())


def tensor_histogram(first, second):
    output = Counter()
    for weight_a, copies_a in first.items():
        for weight_b, copies_b in second.items():
            output[weight_a * weight_b] += copies_a * copies_b
    return output


def vidal_success(weights, target):
    if sum(weights.values()) < target:
        return Fraction(0)
    success = Fraction(1)
    prefix = Fraction(0)
    position = 0
    for weight, count in sorted(weights.items(), reverse=True):
        # The linear-fractional Vidal expression is monotone within each plateau.
        end = min(position + count, target - 1)
        for j in (position, end):
            success = min(success, (1 - prefix - (j - position) * weight) * target / (target - j))
        prefix += count * weight
        position += count
        if position >= target:
            break
    return success


def square_spectrum(depth):
    output = Counter({Fraction(1, 3 ** ((depth + 1) // 2)): 1})
    for valuation in range((depth + 1) // 2):
        output[Fraction(2 * 3 ** valuation, 3 ** depth)] += 3 ** (depth - 2 * valuation - 1)
    return output


class PolynomialCharts(TestCase):
    def test_critical_value_collision_exact_factorization(self):
        base = lambda x: (x * x - 1) ** 2
        split = lambda x: (x * x - 1) ** 2 + 3 * x
        for depth in range(2, 9):
            with self.subTest(depth=depth):
                modulus = 3 ** depth
                square = spectrum(lambda x: x * x, modulus // 9)
                merged_branches = Counter({Fraction(2, 3): 1, Fraction(1, 3): 1})
                split_branches = Counter({Fraction(1, 3): 3})
                self.assertEqual(spectrum(base, modulus), tensor_histogram(square, merged_branches))
                self.assertEqual(spectrum(split, modulus), tensor_histogram(square, split_branches))
                self.assertEqual({v % 9 for v in histogram(base, modulus)}, {0, 1})
                self.assertEqual({v % 9 for v in histogram(split, modulus)}, {1, 3, 6})

    def test_collision_changes_purity_and_when_rank_four_is_deterministic(self):
        base = spectrum(lambda x: (x * x - 1) ** 2, 81)
        split = spectrum(lambda x: (x * x - 1) ** 2 + 3 * x, 81)
        pure = spectrum(lambda x: x ** 4, 81)
        self.assertEqual(base, Counter({Fraction(2, 9): 1, Fraction(1, 9): 1,
                                       Fraction(4, 27): 3, Fraction(2, 27): 3}))
        self.assertEqual(split, Counter({Fraction(1, 9): 3, Fraction(2, 27): 9}))
        self.assertEqual(pure, Counter({Fraction(1, 3): 1, Fraction(2, 81): 27}))
        self.assertEqual(vidal_success(base, 4), 1)
        self.assertEqual(vidal_success(base, 5), Fraction(35, 36))
        self.assertEqual(vidal_success(split, 9), 1)
        self.assertEqual(vidal_success(pure, 4), Fraction(8, 9))
        self.assertEqual(sum(w * w * count for w, count in base.items()), Fraction(35, 243))
        self.assertEqual(sum(w * w * count for w, count in split.items()), Fraction(7, 81))

    def test_collision_changes_the_exact_vidal_failure_prefactor(self):
        merged = Counter({Fraction(2, 3): 1, Fraction(1, 3): 1})
        split = Counter({Fraction(1, 3): 3})
        for t in range(3, 21):
            size = 3 ** t
            theory = (
                (merged, Fraction(13, 4), Fraction(15, 4), Fraction(5, 4)),
                (split, Fraction(15, 8), Fraction(9, 8), Fraction(15, 8)),
            )
            for branches, leading_loss, leading_count, tail in theory:
                with self.subTest(t=t, branches=branches):
                    law = tensor_histogram(square_spectrum(4 * t - 2), branches)
                    mass_excess = leading_loss / size - tail / size ** 3
                    normalized_count = leading_count / size + tail / size ** 3
                    self.assertEqual(1 - vidal_success(law, size ** 3),
                                     mass_excess / (1 - normalized_count))

    def test_no_adic_critical_point_but_derivative_has_positive_valuation(self):
        for depth in range(2, 9):
            modulus = 3 ** depth
            function = lambda x: x ** 3 + 3 * x
            self.assertEqual(spectrum(function, modulus),
                             Counter({Fraction(3, modulus): modulus // 3}))
            for residue in range(3):
                chart = {(function(residue + 3 * u) - function(residue)) // 9
                         % (modulus // 9) for u in range(modulus // 3)}
                self.assertEqual(chart, set(range(modulus // 9)))

    def test_wild_local_change_is_a_congruence_isometry(self):
        for depth in range(2, 7):
            modulus = 3 ** depth
            target_modulus = 3 * modulus
            cube_roots = {pow(eta, 3, target_modulus): eta
                          for eta in range(1, modulus, 9)}
            change = [(x * cube_roots[(1 + 27 * x) % target_modulus]) % modulus
                      for x in range(modulus)]
            self.assertEqual(len(set(change)), modulus)
            for k in range(1, depth):
                period = 3 ** k
                self.assertTrue(all(change[x] % period == change[x % period] % period
                                    for x in range(modulus)))
            for x, h in enumerate(change):
                self.assertEqual(pow(h, 3, modulus), x ** 3 * (1 + 27 * x) % modulus)
            self.assertEqual(spectrum(lambda x: x ** 3 * (1 + 27 * x), modulus),
                             spectrum(lambda x: x ** 3, modulus))


if __name__ == "__main__":
    main()
