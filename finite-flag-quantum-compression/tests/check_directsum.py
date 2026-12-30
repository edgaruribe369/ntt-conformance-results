"""Independent exact checks for finite sector-channel fidelity."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from itertools import product
from math import gcd, sqrt
from unittest import TestCase, main


class FidelityChecks(TestCase):
    def test_qutrit_qubit_two_flag_encoder_and_decoder(self):
        # K_1=diag(1,1/sqrt(2),0), K_2=diag(0,1/sqrt(2),1).
        # Entries are nonnegative square roots of these exact fractions.
        diagonal_squares = ((F(1), F(1, 2), F(0)), (F(0), F(1, 2), F(1)))
        self.assertEqual(tuple(map(sum, zip(*diagonal_squares))), (1, 1, 1))
        trace_square_rational_part = sum(sum(row) for row in diagonal_squares)
        self.assertEqual(trace_square_rational_part, 3)
        for row in diagonal_squares:
            nonzero = tuple(v for v in row if v)
            self.assertEqual(len(nonzero), 2)
            self.assertEqual(4 * nonzero[0] * nonzero[1], 2)
        score = (trace_square_rational_part + 2 * sqrt(2)) / 9
        self.assertAlmostEqual(score, 0.6476030138606878)
        self.assertLess(score, F(2, 3))

    def test_exact_complement_projection_for_near_packing(self):
        for z, b in product(range(2, 7), range(1, 8)):
            for deficiency in range(b + 1):
                # Rows are labeled (sector, within-block). The complement
                # projects onto vectors uniform in sector at each of r rows.
                side = z * b
                labels = tuple(product(range(z), range(b)))

                def deficit(i, j):
                    return F(1, z) if labels[i][1] == labels[j][1] < deficiency else F(0)

                gram = tuple(tuple(deficit(i, j) for j in range(side)) for i in range(side))
                self.assertEqual(sum(gram[i][i] for i in range(side)), deficiency)
                # The only possible nonzero entries are identical r rank-one
                # projectors on the disjoint sets of equal local index.
                for j in range(side):
                    index_j = labels[j][1]
                    if index_j < deficiency:
                        self.assertEqual(sum(gram[j]), 1)
                    else:
                        self.assertEqual(sum(gram[j]), 0)
                for sector in range(z):
                    first = sector * b
                    diagonal = tuple(1 - gram[first + i][first + i] for i in range(b))
                    self.assertEqual(diagonal, (1 - F(1, z),) * deficiency
                                     + (1,) * (b - deficiency))
                    self.assertEqual(sum(diagonal), F(z * b - deficiency, z))

    def test_rational_unequal_sector_spectral_normal_form(self):
        # b_1=4, b_2=5, m=8 uses one discarded vector with
        # sector lengths 4/5 and 3/5. The deficit is rank one.
        lengths = (F(4, 5), F(3, 5))
        trace_square = sum(v * v for v in lengths)
        self.assertEqual(trace_square, 1)
        kept_singulars = (F(3, 5), F(4, 5))
        for deficit, kept in zip(lengths, kept_singulars):
            self.assertEqual(kept ** 2 + deficit ** 2, 1)
        scores = tuple((b - 1 + s) ** 2 for b, s in zip((4, 5), kept_singulars))
        self.assertEqual(sum(scores), 36)
        self.assertEqual(sum(scores) / 64, F(9, 16))
        # The allocation achieves the directional Cauchy bound.
        self.assertEqual(3 * kept_singulars[0] + 4 * kept_singulars[1], 5)

    def test_cyclic_rank_b_frames_at_reduced_numerator_flag_count(self):
        for m, b in product(range(1, 25), repeat=2):
            if b > m:
                continue
            g = gcd(m, b)
            flags = m // g
            blocks_per_sector = b // g
            sectors = [
                {(i + offset) % flags for offset in range(blocks_per_sector)}
                for i in range(flags)
            ]
            self.assertTrue(all(len(sector) * g == b for sector in sectors))
            self.assertEqual(tuple(sum(j in sector for sector in sectors)
                                   for j in range(flags)), (blocks_per_sector,) * flags)
            self.assertEqual(F(flags, blocks_per_sector), F(m, b))


if __name__ == "__main__":
    main()
