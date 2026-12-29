# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe

"""Check the conditional soft covariance of the cubed-log Pauli orbit."""

from itertools import product
from unittest import TestCase


RETAINED = (1, 2, 4, 5, 6, 8, 9, 10)
OMITTED = (3, 7, 11, 12, 13, 14, 15)
PHASE_EXPONENT = (
    (0, 0, 0, 0),
    (0, 0, 1, -1),
    (0, -1, 0, 1),
    (0, 1, -1, 0),
)


def bracket(left, right):
    """Evaluate [P_left, P_right]/(2i) by Pauli multiplication."""
    low = PHASE_EXPONENT[left % 4][right % 4]
    high = PHASE_EXPONENT[left // 4][right // 4]
    return (0, 1, 0, -1)[(low + high) % 4], left ^ right


def commutator_block(columns, marks):
    block = []
    for left in RETAINED:
        row = []
        for right in columns:
            sign, label = bracket(left, right)
            row.append(sign * marks.get(label, 0))
        block.append(row)
    return block


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def projected_gram(plane, block):
    columns = tuple(zip(*block))
    first, second = (tuple(dot(vector, column) for column in columns) for vector in plane)
    return dot(first, first), dot(second, second), dot(first, second)


class EightScoreTests(TestCase):
    def test_kernel_and_gaussian_moments_as_polynomial_identities(self):
        # Each expression has degree at most four in each variable. An
        # identity on this Cartesian grid therefore holds over the reals.
        mark_labels = (13, 14, 7, 11)
        gaussian_labels = set(range(1, 16)) - {*mark_labels, 3, 12}
        gaussian_blocks = [
            commutator_block(OMITTED, {label: 1}) for label in gaussian_labels
        ]
        for a, b, c, d in product(range(5), repeat=4):
            marks = dict(zip(mark_labels, (a, b, c, d)))
            plane = (
                (b, -a, -d, 0, 0, c, 0, 0),
                (0, 0, 0, b * d, -a * d, 0, -b * c, a * c),
            )
            K = commutator_block(RETAINED, marks)
            for vector in plane:
                self.assertEqual(tuple(dot(row, vector) for row in K), (0,) * 8)

            # For a linear Gaussian row, the Gram mean sums the constant
            # contribution and one contribution per independent unit noise.
            mark_block = commutator_block(OMITTED, marks)
            pieces = (
                projected_gram(plane, block) for block in (mark_block, *gaussian_blocks)
            )
            means = tuple(map(sum, zip(*pieces)))
            plus, minus = a * a + b * b, c * c + d * d
            self.assertEqual(
                means, ((plus - minus) ** 2 + 4 * (plus + minus), 4 * plus * minus, 0)
            )
