"""Independent checks of skew-conference ququart support."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from itertools import combinations, product
from math import prod, sqrt
from unittest import TestCase, main


def partitions(total, count, minimum=1):
    if count == 1:
        if total >= minimum:
            yield (total,)
        return
    for first in range(minimum, total // count + 1):
        for tail in partitions(total - first, count - 1, first):
            yield (first,) + tail


def profile(total, survivors):
    quotient, remainder = divmod(total - (4 - survivors), survivors)
    return (1,) * (4 - survivors) + tuple(
        quotient + (index >= survivors - remainder) for index in range(survivors)
    )


def leading_minors_positive(occupations, shift, test_level):
    common = (1, shift, shift * shift - 1, shift**3 - 3 * shift, (shift * shift - 3)**2)
    for order in range(1, 5):
        principal = occupations[:order]
        determinant = sum(
            (-1) ** j * test_level ** (order - j) * common[j]
            * sum(prod(indices) for indices in combinations(principal, j))
            for j in range(order + 1)
        )
        if determinant <= 0:
            return False
    return True


def bracket(occupations, shift, rounds=32):
    radius = max(occupations) * (abs(shift) + 2)
    low, high = -radius, radius
    for _ in range(rounds):
        mid = (low + high) / 2
        if leading_minors_positive(occupations, shift, mid):
            high = mid
        else:
            low = mid
    return low, high


class ConferenceChecks(TestCase):
    def test_three_profiles_capture_upper_eigenvalue(self):
        shifts = list(map(F, (-2, -1, 0, 1, 2))) + [F(-5, 3), F(3, 4)]
        for total, shift in product(range(4, 17), shifts):
            all_bounds = [bracket(n, shift) for n in partitions(total, 4)]
            reduced_bounds = [bracket(profile(total, j), shift) for j in (1, 2, 3)]
            self.assertLess(max(low for low, _ in all_bounds),
                            max(high for _, high in reduced_bounds), (total, shift))

    def test_all_three_profiles_can_win(self):
        total = 160
        for survivor_count, shift in [(1, F(2)), (2, F(3, 4)), (3, F(0))]:
            bounds = {j: bracket(profile(total, j), shift) for j in (1, 2, 3, 4)}
            self.assertGreater(bounds[survivor_count][0],
                               max(high for j, (_, high) in bounds.items() if j != survivor_count))

    def test_worked_depth_exclusions(self):
        # Conference target kP+3kz at k=3 and lambda=1.
        conference = F(3) * F(3, 4) + 9 * F(2, 5)
        self.assertEqual(conference, F(117, 20))
        for occupancy in partitions(6, 4):
            self.assertTrue(leading_minors_positive(occupancy, F(1), conference))
        # At lambda=1 the positive real witness has a rank-one all-ones core.
        self.assertGreater(F(4) * F(3, 4) + 12 * F(2, 5), 7)
        self.assertLess(F(2, 5) ** 2, F(1, 6))
        self.assertLess((12 * F(2, 5) - 1) ** 2, 15)

    def test_character_difference_set(self):
        labels = (0, 1, 3, 9)
        differences = sorted((i - j) % 13 for i in labels for j in labels if i != j)
        self.assertEqual(differences, list(range(1, 13)))

    def test_exceptional_conference_matrix(self):
        skew = [[0, 1, 1, 1], [-1, 0, 1, -1],
                [-1, -1, 0, 1], [-1, 1, -1, 0]]
        for i, j in product(range(4), repeat=2):
            square = sum(skew[i][h] * skew[h][j] for h in range(4))
            self.assertEqual(square, -3 * (i == j))
        # Fixed return p*=9/4 gives attainable z=√15/12 at k=3.
        self.assertAlmostEqual(2 * sqrt(9 * F(5, 8) * F(3, 8)) / 9, sqrt(15) / 12)


if __name__ == "__main__":
    main()
