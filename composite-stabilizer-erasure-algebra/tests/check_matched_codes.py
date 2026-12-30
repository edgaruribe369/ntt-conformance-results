"""Exact arithmetic checks for codes with identical projection sizes."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from itertools import product
from unittest import TestCase

from check_local_logicals import localized_dimensions, pairing, projected_image_size, subgroup


class MatchedErasureCodes(TestCase):
    def test_four_ququarts_matched_sizes_and_different_commutators(self):
        common = (0, 1, 0, 0, 0, 3, 0, 0)
        distinct = ((0, 0, 0, 2, 0, 0, 0, 2), (2, 0, 0, 0, 2, 0, 0, 0))
        side_a = {coords + (0, 0, 0, 0) for coords in product(range(4), repeat=4)}
        side_b = {(0, 0, 0, 0) + coords for coords in product(range(4), repeat=4)}
        for second, gram_size, center, keep in zip(distinct, (1, 4), (8, 2), (2, 4)):
            generators = (common, second)
            stabilizers = subgroup(generators, 4)
            self.assertTrue(all(pairing(x, y, 4) == 0
                                for x, y in product(stabilizers, repeat=2)))
            for indices in (range(8), range(4), range(4, 8)):
                self.assertEqual(projected_image_size(generators, indices, 4), 8)
            projected = [g[:4] for g in generators]
            gram_columns = [tuple(pairing(a, b, 4) for a in projected) for b in projected]
            self.assertEqual(projected_image_size(gram_columns, range(2), 4), gram_size)
            self.assertEqual(center * gram_size, 8)
            for side in (side_a, side_b):
                self.assertEqual(localized_dimensions(stabilizers, side, 4), (32, center))
            self.assertEqual(center * keep * keep, 32)
            self.assertEqual(center * (keep // 2), 8 if gram_size == 1 else 4)
            self.assertEqual(center * (keep // 4), 0 if gram_size == 1 else 2)
