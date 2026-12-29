# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe

"""Independent exact angular moment calculation for the eight-score orbit."""

from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement
from math import factorial
from unittest import TestCase

import sympy as sp


# Variables are u_1, u_2, v_1, v_2. Frames are in the order
# (1, 2, 4, 8, 5, 6, 9, 10). p is p0/sqrt(2); q is q0.
P0 = [
    (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
    None, None, None, None,
]
Q0 = [
    None, None, None, None,
    (1, 0, 1, 0), (0, 1, 1, 0), (1, 0, 0, 1), (0, 1, 0, 1),
]
PAIRS = tuple(combinations_with_replacement(range(8), 2))


def add_exponents(left, right):
    return tuple(a + b for a, b in zip(left, right))


def angular_forms(row, column):
    """Return p^T Z p-q^T Z q and p0^T Z q0 for one symmetric basis vector."""
    diagonal = defaultdict(int)
    cross = defaultdict(int)
    positions = ((row, column),) if row == column else ((row, column), (column, row))
    for i, j in positions:
        if P0[i] is not None and P0[j] is not None:
            diagonal[add_exponents(P0[i], P0[j])] += sp.Rational(1, 2)
        if Q0[i] is not None and Q0[j] is not None:
            diagonal[add_exponents(Q0[i], Q0[j])] -= 1
        if P0[i] is not None and Q0[j] is not None:
            cross[add_exponents(P0[i], Q0[j])] += 1
    return diagonal, cross


@cache
def circle_moment(x_exponent, y_exponent):
    """Exact monomial average over a uniform circle."""
    if x_exponent % 2 or y_exponent % 2:
        return 0
    a, b = x_exponent // 2, y_exponent // 2
    return sp.Rational(
        factorial(2 * a) * factorial(2 * b),
        4 ** (a + b) * factorial(a) * factorial(b) * factorial(a + b),
    )


def inner_product(first, second):
    value = 0
    for monomial1, coefficient1 in first.items():
        for monomial2, coefficient2 in second.items():
            a, b, c, d = add_exponents(monomial1, monomial2)
            value += coefficient1 * coefficient2 * circle_moment(a, b) * circle_moment(c, d)
    return value


@cache
def moment_matrix():
    forms = [angular_forms(row, col) for row, col in PAIRS]
    return sp.Matrix([
        [
            inner_product(delta1, delta2) + 2 * inner_product(cross1, cross2)
            for delta2, cross2 in forms
        ]
        for delta1, cross1 in forms
    ])


def optimal_basis():
    """Build the 11 predicted null directions in symmetric coordinates."""
    j = sp.Matrix([[0, -1], [1, 0]])
    unit = sp.eye(2)
    basis = []
    for i in (0, 1):
        for local in (
            sp.diag(1, 0),
            sp.diag(0, 1),
            sp.Matrix([[0, 1], [1, 0]]),
        ):
            z = sp.zeros(8)
            z[2 * i:2 * i + 2, 2 * i:2 * i + 2] = local
            product = sp.kronecker_product(unit, local) if i == 0 else sp.kronecker_product(local, unit)
            z[4:, 4:] = product / 2
            basis.append(z)
    z = sp.zeros(8)
    z[4:, 4:] = sp.kronecker_product(j, j)
    basis.append(z)
    for axis in (0, 1):
        e = unit[:, axis].T
        for domain, cross in ((0, sp.kronecker_product(e, j)), (2, sp.kronecker_product(j, e))):
            z = sp.zeros(8)
            z[domain:domain + 2, 4:] = cross
            z[4:, domain:domain + 2] = cross.T
            basis.append(z)
    return sp.Matrix.hstack(*(sp.Matrix([z[i, j] for i, j in PAIRS]) for z in basis))


class EightScoreOptimaTests(TestCase):
    def test_full_kernel_and_moment_spectrum(self):
        gram = moment_matrix()
        frobenius_inverse = sp.diag(*(1 if i == j else sp.Rational(1, 2) for i, j in PAIRS))
        operator = frobenius_inverse * gram
        x = sp.Symbol("x")
        expected = x**11
        for numerator, denominator, count in ((1, 16, 4), (1, 8, 12), (3, 16, 4), (1, 4, 4), (1, 2, 1)):
            expected *= (x - sp.Rational(numerator, denominator))**count
        self.assertEqual(sp.Poly(operator.charpoly(x).as_expr(), x), sp.Poly(expected, x))
        basis = optimal_basis()
        self.assertEqual(basis.rank(), 11)
        self.assertEqual(gram * basis, sp.zeros(36, 11))

    def test_diagonal_optima(self):
        indices = [index for index, (i, j) in enumerate(PAIRS) if i == j]
        diagonal_gram = moment_matrix().extract(indices, indices)
        self.assertEqual(diagonal_gram.rank(), 4)
        z = sp.Matrix([1, 2, 3, 4, 2, sp.Rational(5, 2), sp.Rational(5, 2), 3])
        self.assertEqual(diagonal_gram * z, sp.zeros(8, 1))
        self.assertEqual(
            (z + sp.eye(8)[:, 0]).dot(diagonal_gram * (z + sp.eye(8)[:, 0])),
            sp.Rational(3, 32),
        )


if __name__ == "__main__":
    import unittest

    unittest.main()
