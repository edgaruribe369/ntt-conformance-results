#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Fidelity checks using Horn LPs, explicit channels, and physical target compressions."""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt, sqrt

import numpy as np
from scipy.optimize import linprog


@lru_cache(maxsize=None)
def horn_triples(dimension, subset_size):
    """Generate the classical recursive Horn index triples, using one-based indices."""
    sets = list(combinations(range(1, dimension + 1), subset_size))
    index_offset = subset_size * (subset_size + 1) // 2
    inner = [
        (left, right, output)
        for size in range(1, subset_size)
        for left, right, output in horn_triples(subset_size, size)
    ]
    return tuple(
        (left, right, output)
        for left, right, output in product(sets, repeat=3)
        if sum(left) + sum(right) == sum(output) + index_offset
        and all(
            sum(left[i - 1] for i in first)
            + sum(right[i - 1] for i in second)
            <= sum(output[i - 1] for i in third) + len(first) * (len(first) + 1) // 2
            for first, second, third in inner
        )
    )


class HornProblem:
    def __init__(self):
        self.upper_bounds = []
        self.inequalities = []
        self.equalities = []

    def eigenvalue_list(self, dimension, *, nonzero=None):
        start = len(self.upper_bounds)
        indices = tuple(range(start, start + dimension))
        self.upper_bounds.extend([None] * dimension)
        if nonzero is not None:
            for index in indices[nonzero:]:
                self.upper_bounds[index] = 0
        for previous, next_value in zip(indices, indices[1:]):
            self.inequalities.append(({next_value: 1, previous: -1}, 0))
        return indices

    def add_sum(self, left, right, output):
        dimension = len(left)
        assert len(right) == len(output) == dimension

        def comparison(left_indices, right_indices, output_indices):
            result = {}
            for indices, subset, sign in (
                (left, left_indices, -1), (right, right_indices, -1), (output, output_indices, 1)
            ):
                for index in subset:
                    coordinate = indices[index - 1]
                    result[coordinate] = result.get(coordinate, 0) + sign
            return result

        full = tuple(range(1, dimension + 1))
        self.equalities.append((comparison(full, full, full), 0))
        for subset_size in range(1, dimension):
            for indices in horn_triples(dimension, subset_size):
                self.inequalities.append((comparison(*indices), 0))

    def constrain_many_sum(self, summands, output):
        if len(summands) == 1:
            self.equalities.extend(({left: 1, right: -1}, 0) for left, right in zip(summands[0], output))
            return
        partial = summands[0]
        for index, term in enumerate(summands[1:], start=1):
            total = output if index == len(summands) - 1 else self.eigenvalue_list(len(output))
            self.add_sum(partial, term, total)
            partial = total

    def certify_integer_objective(self, weights):
        # HiGHS selects a rational dual to this integer LP. Reconstruct it
        # and verify the certificate in exact integer/fraction arithmetic.
        size = len(self.upper_bounds)

        def linear_data(rows):
            lhs = np.zeros((len(rows), size))
            rhs = np.zeros(len(rows))
            for index, (terms, value) in enumerate(rows):
                for column, coefficient in terms.items():
                    lhs[index, column] = coefficient
                rhs[index] = value
            return lhs, rhs

        objective = np.array([-weights.get(index, 0) for index in range(size)])
        lhs_ub, rhs_ub = linear_data(self.inequalities)
        lhs_eq, rhs_eq = linear_data(self.equalities)
        result = linprog(
            objective, A_ub=lhs_ub, b_ub=rhs_ub, A_eq=lhs_eq, b_eq=rhs_eq,
            bounds=[(0, upper) for upper in self.upper_bounds], method="highs",
        )
        assert result.success, result.message

        def exact(values):
            return [Fraction(float(value)).limit_denominator(1_000_000) for value in values]

        inequality_multipliers = exact(result.ineqlin.marginals)
        equality_multipliers = exact(result.eqlin.marginals)
        lower_multipliers = exact(result.lower.marginals)
        upper_multipliers = exact(result.upper.marginals)
        assert all(value <= 0 for value in inequality_multipliers)
        assert all(value >= 0 for value in lower_multipliers)
        assert all(
            value <= 0 if upper is not None else value == 0
            for value, upper in zip(upper_multipliers, self.upper_bounds)
        )
        coefficients = [left + right for left, right in zip(lower_multipliers, upper_multipliers)]
        dual_constant = sum(
            multiplier * upper
            for multiplier, upper in zip(upper_multipliers, self.upper_bounds) if upper is not None
        )
        for rows, multipliers in [
            (self.inequalities, inequality_multipliers), (self.equalities, equality_multipliers)
        ]:
            for (terms, bound), multiplier in zip(rows, multipliers):
                if not multiplier:
                    continue
                dual_constant += bound * multiplier
                for index, coefficient in terms.items():
                    coefficients[index] += coefficient * multiplier
        assert coefficients == objective.tolist()
        return -dual_constant


def horn_blocks(source_count, target_count, e, f, multiplicity):
    problem = HornProblem()
    source_lists = [[] for _ in range(source_count)]
    target_lists = [[] for _ in range(target_count)]
    conserved_singular_values = min(e, f)
    for source, target, _ in product(range(source_count), range(target_count), range(multiplicity)):
        source_edge = problem.eigenvalue_list(e, nonzero=conserved_singular_values)
        target_edge = problem.eigenvalue_list(f, nonzero=conserved_singular_values)
        for left, right in zip(source_edge, target_edge):
            problem.equalities.append(({left: 1, right: -1}, 0))
        source_lists[source].append(source_edge)
        target_lists[target].append(target_edge)
    for summands in source_lists:
        ones = problem.eigenvalue_list(e)
        problem.equalities.extend(({index: 1}, 1) for index in ones)
        problem.constrain_many_sum(summands, ones)
    output = []
    for summands in target_lists:
        spectrum = problem.eigenvalue_list(f, nonzero=min(f, source_count * multiplicity * e))
        output.append(spectrum)
        problem.constrain_many_sum(summands, spectrum)
    return problem, output


def certify_concave_optimum(problem, output, target_spectrum):
    # Here the candidate has at most two distinct positive levels, and
    # every zero tail coordinate is rank-forced. The tangent objective
    # equals a constant plus a positive multiple of the weight on the
    # smaller positive level, since total spectral weight is fixed.
    levels = sorted({
        Fraction(float(value)).limit_denominator(1_000_000)
        for values in target_spectrum for value in values if value > 0
    })
    assert 1 <= len(levels) <= 2
    if len(levels) == 1:
        return  # Cauchy--Schwarz on the fixed-rank support.
    smaller = levels[0]
    weights = {}
    for spectrum, values in zip(output, target_spectrum):
        for index, value in zip(spectrum, values):
            if Fraction(float(value)).limit_denominator(1_000_000) == smaller:
                weights[index] = 1
    assert problem.certify_integer_objective(weights) == smaller * len(weights)


def two_by_two(e, f):
    """Construct source-isometric blocks with the optimal two output spectra."""
    assert 1 <= e <= 2 * f
    if e == f:
        matrix = np.tile(np.eye(e) / sqrt(2), (2, 2, 1, 1))
        return matrix
    if e == 2 * f:
        stacked = np.eye(2 * f).reshape(2, f, e)
        return np.repeat(stacked[None], 2, axis=0)

    reduced_e = min(e, 2 * f - e)
    step = f - reduced_e
    eigenvalues = np.zeros(reduced_e)
    for offset in range(step):
        chain = tuple(range(offset, reduced_e, step))
        for position, index in enumerate(chain):
            eigenvalues[index] = (len(chain) - position) / (len(chain) + 1)
    assert np.allclose(eigenvalues, 1 - eigenvalues[::-1])

    reduced = np.zeros((2, 2, f, reduced_e))
    for column, value in enumerate(eigenvalues):
        reduced[0, 0, column, column] = sqrt(value)
        reduced[1, 0, f - 1 - column, column] = sqrt(value)
        reduced[0, 1, reduced_e - 1 - column, column] = sqrt(1 - value)
        reduced[1, 1, f - reduced_e + column, column] = sqrt(1 - value)
    if e <= f:
        return reduced
    return np.asarray([
        np.linalg.qr(stack.reshape(2 * f, reduced_e), mode="complete")[0][:, reduced_e:].reshape(2, f, e)
        for stack in reduced
    ])


def output_spectra(stacks):
    m, k, f, e = stacks.shape
    for stack in stacks:
        flattened = stack.reshape(k * f, e)
        assert np.allclose(flattened.conj().T @ flattened, np.eye(e))
    return np.asarray([
        np.linalg.eigvalsh(sum(a @ a.conj().T for a in stacks[:, output]))[::-1]
        for output in range(k)
    ])


def expected_chains(e, f):
    if e == f:
        return np.ones(f)
    if e == 2 * f:
        return np.full(f, 2)
    reduced_e = min(e, 2 * f - e)
    step = f - reduced_e
    lengths = [len(range(index, reduced_e, step)) for index in range(step)]
    levels = np.array([length / (length + 1) for length in lengths for _ in range(length + 1)])
    if e > f:
        levels = 2 - levels
    return np.sort(levels)[::-1]


def verify_two_by_two():
    comparisons = 0
    rng = np.random.default_rng(4028)
    for f in range(1, 11):
        for e in range(1, 2 * f + 1):
            candidate = two_by_two(e, f)
            eigenvalues = output_spectra(candidate)
            expected = expected_chains(e, f)
            assert np.allclose(eigenvalues, np.tile(expected, (2, 1)))
            for _ in range(12):
                haar = np.asarray([
                    np.linalg.qr(rng.normal(size=(2 * f, e)) + 1j * rng.normal(size=(2 * f, e)))[0]
                    for _ in range(2)
                ]).reshape(2, 2, f, e)
                attained = np.sqrt(np.maximum(output_spectra(haar), 0)).sum()
                assert attained <= 2 * np.sqrt(expected).sum() + 1e-8
                comparisons += 1
    for e, f in [(1, 3), (2, 3), (3, 5), (4, 5), (5, 3), (7, 4)]:
        problem, output = horn_blocks(2, 2, e, f, 1)
        certify_concave_optimum(problem, output, np.tile(expected_chains(e, f), (2, 1)))
    return comparisons


def three_projections(e, f):
    """Explicit direct sums of disjoint/trine triples and their complements."""
    if e == f:
        return np.tile(np.eye(e), (3, 1, 1, 1))
    if 2 * e > f:
        reduced_e = f - e
        original = three_projections(reduced_e, f)
        return np.asarray([
            np.linalg.qr(source[0], mode="complete")[0][:, reduced_e:][None]
            for source in original
        ])
    result = np.zeros((3, 1, f, e))
    if 3 * e <= f:
        for j, column in product(range(3), range(e)):
            result[j, 0, 3 * column + j, column] = 1
        return result
    disjoint_count, trine_count = f - 2 * e, 3 * e - f
    for j in range(3):
        angle = 2 * np.pi * j / 3
        for column in range(disjoint_count):
            result[j, 0, 3 * column + j, column] = 1
        for index in range(trine_count):
            row = 3 * disjoint_count + 2 * index
            result[j, 0, row:row + 2, disjoint_count + index] = [np.cos(angle), np.sin(angle)]
    return result


def expected_three_projections(e, f):
    levels = tuple(map(Fraction, (0, 1, 1.5, 2, 3)))
    mean = Fraction(3 * e, f)
    low, high = next((a, b) for a, b in zip(levels, levels[1:]) if a <= mean <= b)
    upper_count = Fraction(3 * e - f * low, high - low)
    assert upper_count.denominator == 1
    return np.array([float(high)] * int(upper_count) + [float(low)] * (f - int(upper_count)))


def verify_two_projection_and_three_projection_examples():
    for m, e, f, expected in [
        (2, 2, 3, [2, 1, 1]), (2, 3, 5, [2, 1, 1, 1, 1]),
        (3, 2, 5, [1.5, 1.5, 1, 1, 1]), (3, 3, 5, [2, 2, 2, 1.5, 1.5]),
        (3, 4, 5, [3, 3, 2, 2, 2]),
    ]:
        problem, output = horn_blocks(m, 1, e, f, 1)
        certify_concave_optimum(problem, output, [expected])
    for f in range(1, 13):
        for e in range(1, f + 1):
            assert np.allclose(output_spectra(three_projections(e, f))[0], expected_three_projections(e, f))
    value = sum(np.sqrt(output_spectra(three_projections(2, 5))[0])) ** 2 / 30
    assert np.isclose(value, (15 + 6 * sqrt(6)) / 30)


def verify_nonsquare_moment_envelopes():
    # A=3,B=1 (finite root system): combine slopes 1 and 3/2.
    m, k, e, f = 1, 3, 4, 3
    stacks = np.zeros((m, k, f, e))
    for j in range(3):
        stacks[0, j, 0, 0] = 1 / sqrt(3)
        complement = [column for column in range(3) if column != j]
        for row, column in enumerate(complement):
            stacks[0, j, row + 1, column + 1] = 1 / sqrt(2)
    expected = np.tile([1 / 2, 1 / 2, 1 / 3], (k, 1))
    assert np.allclose(output_spectra(stacks), expected)
    problem, output = horn_blocks(m, k, e, f, 1)
    certify_concave_optimum(problem, output, expected)

    # A=3,B=2 (infinite root system): slopes 1/2 and 3/5 are adjacent.
    m, k, e, f = 2, 3, 4, 7
    stacks = np.zeros((m, k, f, e))
    for i, j in product(range(2), range(3)):
        stacks[i, j, i, 0] = 1 / sqrt(3)
    # Construct the 3/5 block by reflecting the target: f'=2*3-5=1.
    # For f'=1 the source stacks can be the same 3x3 identity.
    # Each output's concatenation has one occupied vector in the six
    # input slots; take its orthonormal row-complement of dimension 5.
    for j in range(3):
        row = np.zeros(6)
        row[[j, j + 3]] = 1 / sqrt(2)
        complement = np.linalg.qr(row[:, None], mode="complete")[0][:, 1:].T
        for i in range(2):
            stacks[i, j, 2:, 1:] = complement[:, 3 * i : 3 * (i + 1)] * sqrt(2 / 5)
    expected = np.tile([2 / 5] * 5 + [1 / 3] * 2, (k, 1))
    assert np.allclose(output_spectra(stacks), expected)
    problem, output = horn_blocks(m, k, e, f, 1)
    certify_concave_optimum(problem, output, expected)

    # Worked nonsquare model in the paper: slopes 1/3 and 2/5.
    m, k, e, f = 3, 2, 3, 8
    stacks = np.zeros((m, k, f, e))
    for i, j in product(range(m), range(k)):
        stacks[i, j, i, 0] = 1 / sqrt(2)
    for j in range(k):
        row = np.zeros(6)
        row[np.arange(m) * 2 + j] = 1 / sqrt(3)
        complement = np.linalg.qr(row[:, None], mode="complete")[0][:, 1:].T
        for i in range(m):
            stacks[i, j, 3:, 1:] = complement[:, 2 * i : 2 * (i + 1)] * sqrt(3 / 5)
    expected = np.tile([3 / 5] * 5 + [1 / 2] * 3, (k, 1))
    assert np.allclose(output_spectra(stacks), expected)
    problem, output = horn_blocks(m, k, e, f, 1)
    certify_concave_optimum(problem, output, expected)
    fraction = np.sqrt(expected).sum() ** 2 / (m * k * e * f)
    assert np.isclose(fraction / (m * k), (13 + 2 * sqrt(30)) / 144)


def rank_three_rectangle():
    # Decompose e=4, f=11 into (1,3) and (3,8) using the same environment.
    matrices = np.zeros((3, 11, 4))
    matrices[:, :3, 0] = np.eye(3) / sqrt(3)
    entangled = np.eye(3).reshape(-1) / sqrt(3)
    complement = np.linalg.qr(entangled[:, None], mode="complete")[0][:, 1:]
    matrices[:, 3:, 1:] = complement.T.reshape(8, 3, 3).transpose(2, 0, 1) * sqrt(3 / 8)
    assert np.allclose(sum(x.T @ x for x in matrices), np.eye(4))
    spectrum = np.linalg.eigvalsh(sum(x @ x.T for x in matrices))
    assert np.allclose(spectrum, [1 / 3] * 3 + [3 / 8] * 8)
    assert np.isclose(sum(np.sqrt(spectrum)) ** 2 / 44, (27 + 12 * sqrt(2)) / 44)

    @lru_cache(maxsize=None)
    def level_weights(input_dimension, output_dimension):
        if input_dimension == 0:
            return {()}
        result = set()
        for source, target in product(range(1, input_dimension + 1), range(1, output_dimension + 1)):
            d = gcd(source, target)
            u, v = source // d, target // d
            if u * u + v * v - 3 * u * v <= 1:
                result.update(
                    tuple(sorted((source * target,) + remainder))
                    for remainder in level_weights(input_dimension - source, output_dimension - target)
                )
        return result

    def radical_coefficients(weights):
        coefficients = {}
        for weight in weights:
            square_root = max(
                candidate for candidate in range(1, isqrt(weight) + 1)
                if weight % candidate ** 2 == 0
            )
            square_free = weight // square_root ** 2
            coefficients[square_free] = coefficients.get(square_free, 0) + square_root
        return coefficients

    optimal_weights = (3, 24)
    alternatives = level_weights(4, 11)
    assert optimal_weights in alternatives
    target_coefficients = radical_coefficients(optimal_weights)
    # Compare distinct radical sums by integer intervals only. At scale 10^20
    # the lower endpoint of the winner exceeds all other upper endpoints.
    scale = 10 ** 20
    target_lower_bound = sum(isqrt(weight * scale ** 2) for weight in optimal_weights)
    for weights in alternatives:
        if radical_coefficients(weights) == target_coefficients:
            continue
        upper_bound = sum(1 + isqrt(weight * scale ** 2) for weight in weights)
        assert upper_bound < target_lower_bound


def verify_physical_example():
    # A0,A1,B0,B1,C0,C1,C2,C3. The state is GHZ_2 × Gamma_2 × Phi_3 × I_5/5.
    e, f = 3, 5
    stacks = two_by_two(e, f)
    dims = (2, 2, 2, e, 2, 2, e, f)
    target = np.zeros((2 * f,) + dims)
    for hidden, row, branch, bell in product(range(2), range(f), range(2), range(e)):
        target[hidden * f + row, branch, hidden, branch, bell, branch, hidden, bell, row] = 1 / sqrt(2 * e)
    target = target.reshape(2 * f, -1)
    assert np.allclose(target @ target.T, np.eye(2 * f))
    compressed = np.zeros((2 * f, 2 * f))
    for branch, classical, source in product(range(2), range(2), range(e)):
        vector = np.zeros(dims)
        for hidden, row, bell in product(range(2), range(f), range(e)):
            vector[branch, classical, branch, bell, branch, hidden, bell, row] = (
                stacks[branch, hidden, row, source] / sqrt(e)
            )
        assert np.isclose(np.linalg.norm(vector), 1)
        overlap = target @ vector.reshape(-1)
        compressed += np.outer(overlap, overlap) / (4 * e)
    fidelity = sum(np.sqrt(np.maximum(np.linalg.eigvalsh(compressed), 0) / (2 * f))) ** 2
    assert np.isclose(fidelity, (8 + 4 * sqrt(3)) / 60)
    return fidelity


if __name__ == "__main__":
    checks = verify_two_by_two()
    print(f"Verified two-by-two optimizers and {checks} random isometry checks; six Horn cases with rank or rational LP certificates passed.")
    verify_two_projection_and_three_projection_examples()
    print("Two- and three-projection Horn LP certificates and 78 three-projection constructions passed.")
    verify_nonsquare_moment_envelopes()
    print("Nonsquare finite and infinite moment-envelope Horn certificates passed.")
    rank_three_rectangle()
    print("Rank-three rectangle construction and finite partition optimum verified.")
    print(f"Mixed stabilizer physical one-environment squared fidelity: {verify_physical_example():.12f}.")
