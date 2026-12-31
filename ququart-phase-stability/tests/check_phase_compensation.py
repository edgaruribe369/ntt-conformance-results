# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Exact Gaussian-rational checks for the perturbed triangle construction."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
import unittest


@dataclass(frozen=True)
class Gaussian:
    real: Fraction = Fraction(0)
    imag: Fraction = Fraction(0)

    def __add__(self, other):
        return Gaussian(self.real + other.real, self.imag + other.imag)

    def __sub__(self, other):
        return self + other.scale(-1)

    def __mul__(self, other):
        return Gaussian(self.real * other.real - self.imag * other.imag,
                        self.real * other.imag + self.imag * other.real)

    def scale(self, scale):
        return Gaussian(scale * self.real, scale * self.imag)

    def conjugate(self):
        return Gaussian(self.real, -self.imag)

    def norm_squared(self):
        return self.real**2 + self.imag**2


ZERO = Gaussian()
ONE = Gaussian(Fraction(1))
ORIENTED_TRIANGLE = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
SIGN_CHANGES = tuple(product((-1, 1), repeat=4))


def vector(entries):
    return tuple(entries.get(index, ZERO) for index in range(4))


def projector(ray):
    squared_norm = sum(entry.norm_squared() for entry in ray)
    return tuple(tuple((row * col.conjugate()).scale(1 / squared_norm) for col in ray)
                 for row in ray)


def conjugate_by_diagonal(matrix, entries):
    return tuple(tuple(a * value * b.conjugate() for value, b in zip(row, entries))
                 for row, a in zip(matrix, entries))


def signed_conjugation(matrix, signs):
    return conjugate_by_diagonal(matrix, tuple(ONE.scale(s) for s in signs))


def add_matrices(*terms):
    return tuple(tuple(sum((matrix[row][col].scale(scale) for scale, matrix in terms), ZERO)
                       for col in range(4)) for row in range(4))


def rational_phase(t):
    """Unit phase (1+it)/(1-it), using the rational tangent half-angle."""
    return Gaussian((1 - t**2) / (1 + t**2), 2 * t / (1 + t**2))


class PhaseCompensationChecks(unittest.TestCase):
    def test_compensation_preserves_encoder_normalization(self):
        plane = tuple(tuple(ONE.scale(Fraction(int(row == col)) - Fraction(1, 3))
                            if row < 3 and col < 3 else ZERO
                            for col in range(4)) for row in range(4))
        for parameter in (Fraction(-1, 25), Fraction(0), Fraction(1, 30)):
            w = rational_phase(parameter)
            U = (ONE, w.conjugate(), (w * w).conjugate(), ONE)
            original_sum = add_matrices(*((Fraction(1, 16), signed_conjugation(plane, signs))
                                          for signs in SIGN_CHANGES))
            dressed_plane = conjugate_by_diagonal(plane, U)
            dressed_sum = add_matrices(*((Fraction(1, 16), signed_conjugation(dressed_plane, signs))
                                         for signs in SIGN_CHANGES))
            self.assertEqual(dressed_sum, original_sum)

    def test_each_compensated_marginal_and_worst_case_error(self):
        eta = Fraction(5, 12)
        for parameter in (Fraction(-1, 25), Fraction(0), Fraction(1, 30)):
            w = rational_phase(parameter)
            self.assertEqual(w.norm_squared(), 1)
            w3 = w * w * w
            U = (ONE, w.conjugate(), (w * w).conjugate(), ONE)
            s = (w - ONE).norm_squared() / 2
            for i, j, k in ORIENTED_TRIANGLE:
                raw = vector({i: ONE, j: w.scale(-1), k: w - ONE})
                self.assertEqual(sum(raw, ZERO), ZERO)
                self.assertEqual(sum(x.norm_squared() for x in raw), 2 * (1 + s))
                physical_phase = w3 if (i, j) == (2, 0) else ONE
                self.assertEqual(w * U[j] * U[i].conjugate(), physical_phase)
                compensated = projector(tuple(x * phase for x, phase in zip(raw, U)))
                leakage_projection = projector(vector({k: ONE}))
                errors_at_k = []
                for parity in (-1, 1):
                    target = projector(vector({i: ONE, j: physical_phase.scale(-parity)}))
                    actual = add_matrices(*(
                        (2 * eta / 16, signed_conjugation(compensated, signs))
                        for signs in SIGN_CHANGES if signs[i] * signs[j] == parity))
                    expected = add_matrices((eta / (1 + s), target),
                                            (eta * s / (1 + s), leakage_projection))
                    self.assertEqual(actual, expected)
                    errors_at_k.append(actual[k][k].real - eta * target[k][k].real)
                # The only other changed outcome is erasure, with opposite total.
                total_variation = (sum(abs(x) for x in errors_at_k)
                                   + abs(sum(errors_at_k))) / 2
                self.assertEqual(total_variation, 2 * eta * s / (1 + s))


if __name__ == "__main__":
    unittest.main(verbosity=2)
