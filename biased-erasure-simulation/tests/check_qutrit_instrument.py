# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact checks for the qutrit Hesse planes and Weyl simulator."""

from fractions import Fraction
from itertools import combinations, product
import unittest


def entry(real=0, imaginary=0):
    return real, imaginary


def multiply_entry(a, b):
    return (a[0] * b[0] - a[1] * b[1],
            a[0] * b[1] + a[1] * b[0] - a[1] * b[1])


def combine(*terms):
    size = len(terms[0][1])
    return tuple(tuple(tuple(sum(scalar * matrix[i][j][part]
                                 for scalar, matrix in terms)
                             for part in range(2))
                       for j in range(size))
                 for i in range(size))


def multiply(left, right):
    rows = []
    for row in left:
        result = []
        for column in zip(*right):
            parts = [multiply_entry(a, b) for a, b in zip(row, column)]
            result.append(tuple(sum(values) for values in zip(*parts)))
        rows.append(tuple(result))
    return tuple(rows)


def trace(matrix):
    return tuple(sum(row[i][part] for i, row in enumerate(matrix)) for part in range(2))


def identity(size):
    return tuple(tuple(entry(int(i == j)) for j in range(size)) for i in range(size))


ROOTS = (entry(1), entry(0, 1), entry(-1, -1))


def scaled_qutrit_projection(slope, label):
    """Three times the position or chirp projector in Z[ω]."""
    if slope is None:
        return tuple(tuple(entry(3 * (x == label == y)) for y in range(3))
                     for x in range(3))
    return tuple(tuple(ROOTS[(slope * (x * x - y * y) + label * (x - y)) % 3]
                       for y in range(3)) for x in range(3))


def qutrit_labels(q, p):
    return q, *((p - 2 * s * q) % 3 for s in range(3))


def qutrit_translate(matrix, q, p):
    """Conjugation by X^q Z^p in the Eisenstein basis."""
    return tuple(tuple(multiply_entry(ROOTS[p * (x - y) % 3],
                                      matrix[(x - q) % 3][(y - q) % 3])
                       for y in range(3)) for x in range(3))


class BiasedErasureChecks(unittest.TestCase):
    def test_qutrit_phase_point_planes_and_pair_balance(self):
        slopes = (None, 0, 1, 2)
        points = tuple(product(range(3), repeat=2))
        labels = [qutrit_labels(q, p) for q, p in points]
        for i, j in combinations(range(4), 2):
            self.assertEqual({(label[i], label[j]) for label in labels},
                             set(product(range(3), repeat=2)))
        parity = tuple(tuple(entry(int(x == -y % 3)) for y in range(3))
                       for x in range(3))
        scaled_plane = combine((3, identity(3)), (3, parity))
        for (q, p), selected in zip(points, labels):
            projections = tuple(scaled_qutrit_projection(s, x)
                                for s, x in zip(slopes, selected))
            plane = qutrit_translate(scaled_plane, q, p)
            self.assertEqual(combine(*((1, proj) for proj in projections)), plane)
            self.assertEqual(multiply(plane, plane), combine((6, plane)))
            self.assertEqual(trace(plane), entry(12))
            for a, b in combinations(projections, 2):
                self.assertEqual(trace(multiply(a, b)), entry(3))

    def test_qutrit_biased_frontier_and_Weyl_instrument(self):
        slopes = (None, 0, 1, 2)
        points = tuple(product(range(3), repeat=2))
        projections = tuple(combine((Fraction(1, 3), scaled_qutrit_projection(s, 0)))
                            for s in slopes)
        plane = combine(*((Fraction(1, 2), p) for p in projections))
        t = combine((Fraction(1, 3), plane), (Fraction(1, 3), projections[0]))
        efficiencies = (Fraction(2, 3), *((Fraction(2, 5),) * 3))
        for a, p in zip(efficiencies, projections):
            residual = combine((1, t), (-a, p))
            tr = trace(residual)[0]
            self.assertGreater(tr, 0)
            # The residual lives in a plane. Trace² = trace(residual²)
            # implies its two real eigenvalues are tr and zero.
            self.assertEqual(trace(multiply(residual, residual)), entry(tr**2))
        self.assertEqual(combine(*((Fraction(1, 3), qutrit_translate(t, q, p))
                                   for q, p in points)), identity(3))
        for setting, slope in enumerate(slopes):
            for label in range(3):
                kept = combine(*((efficiencies[setting] / 3,
                                   qutrit_translate(projections[setting], q, p))
                                  for q, p in points
                                  if qutrit_labels(q, p)[setting] == label))
                expected = combine((efficiencies[setting] / 3,
                                    scaled_qutrit_projection(slope, label)))
                self.assertEqual(kept, expected)


if __name__ == "__main__":
    unittest.main(verbosity=2)
