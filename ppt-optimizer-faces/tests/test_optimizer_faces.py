# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Reproduce the model examples and check the dimension by exact elimination."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb
import unittest

import numpy as np


def clip_remainder(populations):
    """Return the invariant residual populations at t=0 for unit matched entries."""
    residual = {}
    for i, j in sorted(populations):
        if i >= j:
            continue
        a, b = populations[i, j], populations[j, i]
        x = min(a, max(F(1), 1 / b))
        residual[i, j], residual[j, i] = x, 1 / x
    return residual


def model(dimension, positive_pairs=None, drop_direction=None):
    """The first three labels form a saturated, frustrated triangle."""
    populations = {}
    for i, j in combinations(range(dimension), 2):
        abundant = positive_pairs is None or (i, j) in positive_pairs
        populations[i, j] = populations[j, i] = F(2 if abundant else 1)
    for i, j in ((0, 1), (1, 2), (2, 0)):
        populations[i, j], populations[j, i] = F(2), F(1, 2)
    if drop_direction:
        i, j = drop_direction
        populations[i, j], populations[j, i] = F(3), F(1, 2)
    residual = clip_remainder(populations)
    budget = {edge: populations[edge] - residual[edge] for edge in populations}
    return populations, residual, budget


def rank_fraction(rows):
    """Sparse Gaussian elimination over the rationals."""
    pivots = {}
    for row in rows:
        while row:
            column = min(row)
            coefficient = row[column]
            if column not in pivots:
                pivots[column] = {key: value / coefficient for key, value in row.items()}
                break
            for key, value in pivots[column].items():
                updated = row.get(key, F(0)) - coefficient * value
                if updated:
                    row[key] = updated
                else:
                    row.pop(key, None)
    return len(pivots)


def kernel_test_dimension(dimension, residual, budget, imaginary):
    """Compute the perturbation dimension using only matrix and kernel constraints."""
    labels = list(product(range(dimension), repeat=2))
    positive = [label for label in labels if budget.get(label, 0) > 0]
    variables = {pair: index for index, pair in enumerate(combinations(positive, 2))}

    def add_partial_transpose(row, left, right, coefficient):
        # Entry of the partial transpose at [(i,j),(k,l)] comes from [(i,l),(k,j)].
        i, j = left
        k, ell = right
        a, b = (i, ell), (k, j)
        if a > b:
            a, b = b, a
            if imaginary:
                coefficient = -coefficient
        index = variables.get((a, b))
        if index is not None:
            updated = row.get(index, F(0)) + coefficient
            if updated:
                row[index] = updated
            else:
                row.pop(index, None)

    rows = []
    # Positivity of the separable part's transpose forces zero rows on zero diagonals.
    for left in labels:
        if budget.get(left, 0) == 0:
            for right in labels:
                row = {}
                add_partial_transpose(row, left, right, F(1))
                if row:
                    rows.append(row)
    # The residual partial transpose must keep each original one-dimensional kernel.
    for i, j in combinations(range(dimension), 2):
        for left in labels:
            row = {}
            add_partial_transpose(row, left, (i, j), F(1))
            add_partial_transpose(row, left, (j, i), -residual[i, j])
            if row:
                rows.append(row)
    return len(variables) - rank_fraction(rows)


def partial_transpose(matrix, dimension):
    return matrix.reshape((dimension,) * 4).transpose(0, 3, 2, 1).reshape(matrix.shape)


def matched_operator(dimension, populations):
    matrix = np.zeros((dimension**2, dimension**2), dtype=complex)
    matched = [i * (dimension + 1) for i in range(dimension)]
    matrix[np.ix_(matched, matched)] = 1
    for (i, j), value in populations.items():
        matrix[i * dimension + j, i * dimension + j] = float(value)
    return matrix


def phase_rectangle(dimension, left, right, coherence):
    """A small positive orbit average with one prescribed off-diagonal entry."""
    a, b = divmod(left, dimension)
    c, d = divmod(right, dimension)
    if len({a, b, c, d}) != 4:
        raise ValueError("The rectangle labels must be distinct")
    budget = 4 * abs(coherence)
    density_coefficient = coherence / budget
    averaged = np.zeros((dimension**2, dimension**2), dtype=complex)
    unit = np.exp(2j * np.pi * np.arange(3) / 3)
    for first, second in product(unit, repeat=2):
        vector = np.zeros(dimension**2, dtype=complex)
        vector[left] = 1
        vector[a * dimension + d] = second
        vector[c * dimension + b] = first
        vector[right] = first * second
        density = 1 + 2 * np.real(density_coefficient * first * second)
        if density < 0:
            raise ValueError("Negative orbit weight")
        averaged += (budget * density / 9) * np.outer(vector, vector.conj())
    return averaged


class OptimizerFaceTests(unittest.TestCase):
    def test_extremal_graph_counts(self):
        for dimension in range(4, 10):
            triangle = {(0, 1), (1, 2), (0, 2)}
            path = {(0, 1), (1, 2), (2, 3)}
            expected = comb(dimension - 3, 4) + 3 * comb(dimension - 3, 3)
            for forbidden in (triangle, path):
                actual = sum(
                    not forbidden.intersection(combinations(vertices, 2))
                    for vertices in combinations(range(dimension), 4)
                )
                self.assertEqual(actual, expected)

    def test_sharp_dimension_examples(self):
        for dimension, complex_modes in ((3, 0), (4, 0), (5, 0), (6, 9), (7, 39)):
            with self.subTest(dimension=dimension):
                _, residual, budget = model(dimension)
                for imaginary in (False, True):
                    nullity = kernel_test_dimension(dimension, residual, budget, imaginary)
                    self.assertEqual(nullity, complex_modes)

    def test_missing_single_direction(self):
        clique = set(combinations((0, 3, 4, 5), 2))
        _, residual, budget = model(6, clique)
        self.assertEqual(kernel_test_dimension(6, residual, budget, False), 3)
        _, residual, budget = model(6, clique, drop_direction=(3, 4))
        self.assertEqual((budget[3, 4], budget[4, 3]), (1, 0))
        for imaginary in (False, True):
            self.assertEqual(kernel_test_dimension(6, residual, budget, imaginary), 0)

    def test_strict_ppt_sharp_example(self):
        dimension = 6
        raw, _, _ = model(dimension)
        a, b = F(6), F(1, 5)
        for i, j in ((0, 1), (1, 2), (2, 0)):
            raw[i, j], raw[j, i] = a, b
        self.assertTrue(all(raw[i, j] * raw[j, i] > 1 for i, j in raw))
        slope = -dimension**2 + 3 * (1 / b - 1)**2
        self.assertEqual(slope, 12)
        residual = clip_remainder(raw)
        budget = {edge: raw[edge] - residual[edge] for edge in raw}
        self.assertEqual(sum(budget.values()) / (dimension + sum(raw.values())), F(45, 121))
        for imaginary in (False, True):
            self.assertEqual(kernel_test_dimension(dimension, residual, budget, imaginary), 9)

    def test_horodecki_coherent_orbit_modes(self):
        dimension = 3
        labels = list(product(range(dimension), repeat=2))
        x, y, r = F(49, 32), F(9, 32), F(21, 32)
        residual = {}
        for i, j in ((0, 1), (1, 2), (2, 0)):
            residual[i, j], residual[j, i] = x, y

        def charge(left, right):
            i, j = left
            k, ell = right
            return tuple((a == i) - (a == j) - (a == k) + (a == ell)
                         for a in range(dimension))

        zero = (0,) * dimension
        characters = {charge(left, right) for left, right in product(labels, repeat=2)}
        for imaginary in (False, True):
            columns = {char: index for index, char in enumerate(sorted(characters))
                       if char > zero}

            def append_entry(row, left, right, coefficient):
                i, j = left
                k, ell = right
                char = charge((i, ell), (k, j))
                if char == zero:
                    return
                if char < zero:
                    char = tuple(-value for value in char)
                    if imaginary:
                        coefficient = -coefficient
                column = columns[char]
                total = row.get(column, F(0)) + coefficient
                if total:
                    row[column] = total
                else:
                    row.pop(column, None)

            equations = []
            for i, j in combinations(range(dimension), 2):
                for left in labels:
                    row = {}
                    append_entry(row, left, (i, j), F(1))
                    append_entry(row, left, (j, i), -residual[i, j] / r)
                    if row:
                        equations.append(row)
            self.assertEqual(len(columns) - rank_fraction(equations), 3)

    def test_explicit_optima_from_rectangles(self):
        dimension = 6
        raw, residual, budget = model(dimension)
        self.assertEqual(sum(budget.values()), 24)
        self.assertEqual(dimension + sum(raw.values()), F(123, 2))
        self.assertEqual(sum(budget.values()) / (dimension + sum(raw.values())), F(16, 41))
        state = matched_operator(dimension, raw)
        r0 = matched_operator(dimension, residual)
        s0 = state - r0
        perturbation_pt = np.zeros_like(state)

        # Turn on every mode in the three tetrahedra, with different complex phases.
        partitions = []
        for inner in (0, 1, 2):
            i, j, k, ell = inner, 3, 4, 5
            partitions.extend((((i, j), (k, ell)), ((i, k), (j, ell)), ((i, ell), (j, k))))
        for index, (first, second) in enumerate(partitions, start=1):
            e = np.zeros(dimension**2, dtype=complex)
            f = np.zeros_like(e)
            for vector, (i, j) in ((e, first), (f, second)):
                vector[i * dimension + j] = float(residual[i, j])
                vector[j * dimension + i] = 1
            coefficient = (index + 1j) * 1e-3
            block = coefficient * np.outer(e, f)
            perturbation_pt += block + block.conj().T
        perturbation = partial_transpose(perturbation_pt, dimension)
        ensembles = np.zeros_like(state)
        for i, j in combinations(range(dimension**2), 2):
            if perturbation[i, j]:
                ensembles += phase_rectangle(dimension, i, j, perturbation[i, j])
        diagonal_filler = np.diag(s0 - ensembles).real
        self.assertGreaterEqual(diagonal_filler.min(), -1e-12)
        sep = ensembles + np.diag(diagonal_filler)
        np.testing.assert_allclose(sep, s0 + perturbation, atol=1e-12)
        self.assertAlmostEqual(np.trace(sep).real, 24)
        self.assertGreater(np.linalg.norm(perturbation), 0.03)
        rem = state - sep
        self.assertGreaterEqual(np.linalg.eigvalsh(rem).min(), -1e-12)
        self.assertGreaterEqual(np.linalg.eigvalsh(partial_transpose(rem, dimension)).min(), -1e-12)


if __name__ == "__main__":
    unittest.main()
