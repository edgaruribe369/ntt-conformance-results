"""Exact Gaussian-moment checks for the symmetric two-control benchmark."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction as F
from functools import cache
from itertools import chain
import unittest


# The first and third Fourier modes have a factor sqrt(3), extracted below.
MODES = (
    (F(5, 72), -F(1, 18), -F(1, 54), -F(1, 54)),
    (-F(1, 8), F(3, 16), 0, 0),
    (-F(3, 64), 0, F(3, 64), 0),
    (-F(7, 64), F(9, 64), 0, F(9, 256)),
)


def covariance_matrix():
    weights = (3, 2, 9, 4)
    result = [[2 * sum(w * x * y for w, x, y in zip(weights, a, b))
               for b in MODES] for a in MODES]
    # X also has a geometric Fourier tail from its resolvent term.
    result[0][0] += (F(1, 18) * (F(1, 3) / (1 - F(1, 3))**2
                     - sum(k * F(1, 3)**k for k in range(1, 5))))
    return tuple(map(tuple, result))


COVARIANCE = covariance_matrix()


@cache
def gaussian_moment(indices):
    if not indices:
        return F(1)
    if len(indices) % 2:
        return F(0)
    first, *rest = indices
    return sum(COVARIANCE[first][index]
               * gaussian_moment(tuple(rest[:j] + rest[j+1:]))
               for j, index in enumerate(rest))


def mean(poly):
    return sum(coef * gaussian_moment(term) for coef, term in poly)


def cross(first, second):
    product = [(a*b, tuple(sorted(i+j))) for a, i in first for b, j in second]
    return mean(product) - mean(first) * mean(second)


def solve(matrix, right):
    rows = [list(row) + [value] for row, value in zip(matrix, right)]
    for i, row in enumerate(rows):
        pivot = row[i]
        rows[i] = row = [entry / pivot for entry in row]
        for j, other in enumerate(rows):
            if j != i:
                rows[j] = [entry - other[i] * value for entry, value in zip(other, row)]
    return [row[-1] for row in rows]


def residual_variance(score, controls):
    gram = [[cross(a, b) for b in controls] for a in controls]
    rhs = [cross(score, control) for control in controls]
    weights = solve(gram, rhs)
    return cross(score, score)-sum(a*b for a, b in zip(weights, rhs))


# Terms are (coefficient, indices of the Gaussian factors), in order
# X, Y, T3, T4. Constants are unnecessary for covariance calculations.
FIRST = [(1, (0,))]
SECOND = [(1, (0, 0)), (F(1, 2), (0,)), (F(1, 2), (1,))]
CUBIC = [(1, (2,)), (1, (0, 0, 0)), (F(3, 2), (0, 0)),
         (F(3, 2), (0, 1)), (-F(5, 32), (0,))]
K4 = [(4, (0, 2)), (3, (3,)), (1, (0, 0, 0, 0)), (3, (0, 0, 0)),
      (3, (0, 0, 1)), (F(7, 16), (0, 0)), (F(3, 2), (0, 1)),
      (-F(9, 32), (0,)), (F(3, 4), (1, 1)), (-F(101, 32), (1,))]
K5 = [(F(5, 4), (2,)), (F(5, 4), (0, 0, 0)), (F(15, 8), (0, 0)),
      (F(15, 8), (0, 1)), (-F(55, 128), (0,))]
K6 = [(F(45, 64), (0, 0)), (F(45, 128), (0,)), (F(45, 128), (1,))]
K7 = [(F(105, 512), (0,))]
COEFFS = (F(5, 24), -F(7, 12), F(21, 16), -F(11, 4))
SCORE = list(chain.from_iterable([(weight*a, term) for a, term in poly]
                                 for weight, poly in zip(COEFFS, (K4, K5, K6, K7))))


class SymmetricSpecialMarkChecks(unittest.TestCase):
    def test_gaussian_fourier_matrix(self):
        expected = (
            (F(5, 96), -F(3, 32), -F(9, 256), -F(21, 256)),
            (-F(3, 32), F(15, 64), F(9, 256), F(3, 16)),
            (-F(9, 256), F(9, 256), F(27, 512), F(63, 2048)),
            (-F(21, 256), F(3, 16), F(63, 2048), F(1317, 8192)),
        )
        self.assertEqual(COVARIANCE, expected)

    def test_fixed_and_optimized_mark_variances(self):
        self.assertEqual(residual_variance(SCORE, (FIRST, SECOND)),
                         F(32006434325, 1025331167232))
        self.assertEqual(residual_variance(SCORE, (FIRST, SECOND, CUBIC)),
                         F(10535376254725, 3926094960918528))

    def test_fourth_chaos_irreducible(self):
        variance = COVARIANCE[0][0]
        fourth = [(1, (0, 0, 0, 0)), (-6*variance, (0, 0)),
                  (3*variance**2, ())]
        for independent in (FIRST, SECOND, CUBIC):
            self.assertEqual(cross(independent, fourth), 0)
        self.assertEqual(cross(fourth, fourth), 24*variance**4)
        self.assertEqual(cross(SCORE, fourth), COEFFS[0]*24*variance**4)


if __name__ == "__main__":
    unittest.main()
