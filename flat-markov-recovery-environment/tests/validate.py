#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Reproduce small balanced channels and an exact stabilizer recovery.

Uses NumPy for orthogonal complements and verification. The interval
transport uses exact integers, and the independent ratio test uses exact
integer inequalities. No external input data are required.
"""

from fractions import Fraction
from math import ceil, gcd, sqrt

import numpy as np


def decide_by_ratio(input_size, output_size, environment_size):
    """Arithmetic comparison with the limiting recurrence root."""
    ratio = Fraction(max(input_size, output_size), min(input_size, output_size))
    if environment_size == 1:
        return ratio == 1
    if ratio > environment_size:
        return False
    polynomial = ratio * ratio - environment_size * ratio + 1
    if polynomial <= 0:
        return True
    # Above the larger root, feasible ratios are successive preimages of r.
    numerator, denominator = environment_size, 1
    while Fraction(numerator, denominator) > ratio:
        numerator, denominator = (
            environment_size * numerator - denominator,
            numerator,
        )
    return Fraction(numerator, denominator) == ratio


def interval_kraus(input_size, output_size, environment_size):
    """Build balanced Kraus operators by coloring nonzero interval overlaps."""
    operators = np.zeros((environment_size, output_size, input_size))
    row_colors = [set() for _ in range(output_size)]
    for source in range(input_size):
        source_start = source * output_size
        source_end = (source + 1) * output_size
        source_colors = set()
        first_target = source_start // input_size
        last_target = (source_end + input_size - 1) // input_size
        for target in range(first_target, last_target):
            target_start = target * input_size
            target_end = (target + 1) * input_size
            overlap = min(source_end, target_end) - max(source_start, target_start)
            color = min(set(range(environment_size)) - source_colors - row_colors[target])
            operators[color, target, source] = sqrt(overlap / output_size)
            source_colors.add(color)
            row_colors[target].add(color)
    return operators


def balanced_kraus(input_size, output_size, environment_size):
    """Construct a channel by support obstruction, swapping, and complement."""
    if input_size == output_size:
        operators = np.zeros((environment_size, output_size, input_size))
        operators[0] = np.eye(input_size)
        return operators
    if input_size > output_size:
        reverse = balanced_kraus(output_size, input_size, environment_size)
        if reverse is None:
            return None
        return reverse.transpose(0, 2, 1) * sqrt(input_size / output_size)
    total_dimension = input_size * environment_size
    if output_size > total_dimension:
        return None
    if output_size == total_dimension or 2 * output_size <= total_dimension:
        return interval_kraus(input_size, output_size, environment_size)

    complement_size = total_dimension - output_size
    small = balanced_kraus(input_size, complement_size, environment_size)
    if small is None:
        return None
    frame = small.transpose(1, 2, 0).reshape(complement_size, total_dimension)
    frame *= sqrt(complement_size / input_size)
    assert np.allclose(frame @ frame.T, np.eye(complement_size), atol=1e-10)
    full_basis, _ = np.linalg.qr(frame.T, mode="complete")
    rows = full_basis[:, complement_size:].T.reshape(output_size, input_size, environment_size)
    return rows.transpose(2, 0, 1) * sqrt(input_size / output_size)


def assert_balanced(operators, input_size, output_size):
    adjoints = operators.transpose(0, 2, 1)
    assert np.allclose((adjoints @ operators).sum(axis=0), np.eye(input_size), atol=1e-10)
    expected_output = np.eye(output_size) * (input_size / output_size)
    assert np.allclose((operators @ adjoints).sum(axis=0), expected_output, atol=1e-10)


def check_rectangles(max_dimension=18):
    cases = 0
    feasible = 0
    for input_size in range(1, max_dimension + 1):
        for output_size in range(1, max_dimension + 1):
            ratio = Fraction(max(input_size, output_size), min(input_size, output_size))
            first_possible = ceil(ratio)
            for environment_size in sorted({max(1, first_possible - 1), first_possible, first_possible + 1}):
                operators = balanced_kraus(input_size, output_size, environment_size)
                expected = decide_by_ratio(input_size, output_size, environment_size)
                common = gcd(input_size, output_size)
                u, v = input_size // common, output_size // common
                quadratic = u * u + v * v - environment_size * u * v
                assert expected == (quadratic <= 1)
                assert (operators is not None) == expected
                assert environment_size != first_possible + 1 or expected
                cases += 1
                if operators is not None:
                    assert_balanced(operators, input_size, output_size)
                    feasible += 1
    assert balanced_kraus(3, 5, 2) is None
    assert balanced_kraus(9, 25, 3) is None
    assert_balanced(balanced_kraus(9, 25, 4), 9, 25)
    return cases, feasible


def check_stabilizer_recovery():
    """Verify two protected Bell blocks can coherently reuse the same environment."""
    rectangular = balanced_kraus(3, 5, 3)
    assert_balanced(rectangular, 3, 5)
    assert np.linalg.matrix_rank(rectangular.reshape(3, -1)) == 3

    # A and B share a classical bit and a Bell qubit. B and C share the
    # same classical bit and a Bell qutrit. C has a maximally mixed quint.
    dim_a, dim_b, dim_c = 4, 12, 30
    kraus = np.zeros((3, dim_b * dim_c, dim_b))
    input_frames = []
    target_frames = []
    for shared in range(2):
        for old_qutrit in range(3):
            frame = np.zeros((dim_a, dim_b))
            for qubit in range(2):
                alice = shared * 2 + qubit
                b_in = (shared * 2 + qubit) * 3 + old_qutrit
                frame[alice, b_in] = 1 / sqrt(2)
                for new_qutrit in range(3):
                    b_out = (shared * 2 + qubit) * 3 + new_qutrit
                    for quint in range(5):
                        c_out = (shared * 3 + new_qutrit) * 5 + quint
                        kraus[:, b_out * dim_c + c_out, b_in] = (
                            rectangular[:, quint, old_qutrit] / sqrt(3)
                        )
            input_frames.append(frame)
        for quint in range(5):
            frame = np.zeros((dim_a, dim_b * dim_c))
            for qubit in range(2):
                alice = shared * 2 + qubit
                for new_qutrit in range(3):
                    b_out = (shared * 2 + qubit) * 3 + new_qutrit
                    c_out = (shared * 3 + new_qutrit) * 5 + quint
                    frame[alice, b_out * dim_c + c_out] = 1 / sqrt(6)
            target_frames.append(frame)

    assert np.allclose(sum(operator.T @ operator for operator in kraus), np.eye(dim_b))
    actual = np.array([(frame @ operator.T).ravel() for frame in input_frames for operator in kraus])
    actual /= sqrt(len(input_frames))
    target = np.array([frame.ravel() for frame in target_frames]) / sqrt(len(target_frames))
    # Compare density operators via small Gram matrices.
    actual_purity = np.sum((actual @ actual.T) ** 2)
    target_purity = np.sum((target @ target.T) ** 2)
    cross_overlap = np.sum((actual @ target.T) ** 2)
    assert np.allclose([actual_purity, target_purity, cross_overlap], [0.1, 0.1, 0.1])
    assert np.linalg.matrix_rank(kraus.reshape(3, -1)) == 3
    return cross_overlap


def root_trace(matrix):
    eigenvalues = np.linalg.eigvalsh(matrix)
    assert eigenvalues.min() > -1e-10
    return np.sqrt(eigenvalues[eigenvalues > 1e-12]).sum()


def check_rank_two_fidelity():
    rng = np.random.default_rng(6713)
    checks = 0
    for e in range(1, 9):
        for t in range(e + 1, 15):
            k = t - e
            lengths = [len(range(j, e, k)) for j in range(k)]
            eigenvalues = np.zeros(e)
            for j, length in enumerate(lengths):
                for a in range(length):
                    eigenvalues[j + a * k] = (length - a) / (length + 1)
            assert np.all(eigenvalues[:-1] >= eigenvalues[1:])
            first = np.pad(np.diag(np.sqrt(eigenvalues)), ((0, k), (0, 0)))
            second = np.pad(np.diag(np.sqrt(1 - eigenvalues)), ((k, 0), (0, 0)))
            output = first @ first.T + second @ second.T
            expected = sum(sqrt(m * (m + 1)) for m in lengths) ** 2 / (e * t)
            actual = root_trace(output) ** 2 / (e * t)
            assert np.isclose(expected, actual, atol=1e-11)
            for _ in range(12):
                random = rng.standard_normal((2 * t, e)) + 1j * rng.standard_normal((2 * t, e))
                maps = np.linalg.qr(random)[0].reshape(2, t, e)
                random_output = sum(operator @ operator.conj().T for operator in maps)
                direct = root_trace(random_output) ** 2 / (e * t)
                assert direct <= expected + 1e-10
                checks += 1
    return checks


def check_bell_protected_fidelity():
    rng = np.random.default_rng(8013)
    a, e, t, r = 2, 3, 5, 2
    expected = (8 + 4 * sqrt(3)) / 15
    lam = np.array([2 / 3, 1 / 2, 1 / 3])
    first = np.pad(np.diag(np.sqrt(lam)), ((0, 2), (0, 0)))
    second = np.pad(np.diag(np.sqrt(1 - lam)), ((2, 0), (0, 0)))
    optimal = np.stack([first, second], axis=1).reshape(t * r, e)
    optimal = np.kron(np.eye(a), optimal)

    def contracted_score(isometry):
        shaped = isometry.reshape(a, t, r, a, e)
        contraction = np.einsum("atjai->tji", shaped) / a
        sigma = np.einsum("tji,sji->ts", contraction, contraction.conj())
        return root_trace(sigma) ** 2 / (t * e)

    assert np.isclose(contracted_score(optimal), expected)
    for _ in range(64):
        raw = rng.standard_normal((a * t * r, a * e)) + 1j * rng.standard_normal((a * t * r, a * e))
        isometry = np.linalg.qr(raw)[0]
        assert contracted_score(isometry) <= expected + 1e-10


def complete_columns(columns, num_columns):
    """Extend a specified orthonormal family inside its ambient dimension."""
    basis, _ = np.linalg.qr(columns, mode="complete")
    return np.concatenate([columns, basis[:, columns.shape[1]:num_columns]], axis=1)


def check_pure_caps():
    rng = np.random.default_rng(4556)
    for d, e in [(2, 3), (3, 2), (4, 4)]:
        dim_a, dim_b, dim_c = d, d * e, d * e
        bc = dim_b * dim_c
        output_vectors = np.zeros((bc, d))
        for j in range(d):
            for new in range(e):
                b = j * e + new
                c = j * e + new
                output_vectors[b * dim_c + c, j] = 1 / sqrt(e)
        target = output_vectors.T / sqrt(d)

        def score(isometry, budget):
            output = isometry.reshape(bc, budget, dim_b)
            direct = 0.0
            for j in range(dim_a):
                for old in range(e):
                    product = target[j].conj() @ output[:, :, j * e + old]
                    direct += np.vdot(product, product).real / (d * e)
            return direct

        for budget in range(1, e + 2):
            columns = []
            column_indices = []
            for j in range(d):
                for old in range(min(e, budget)):
                    env = np.eye(budget)[:, old]
                    columns.append(np.kron(output_vectors[:, j], env))
                    column_indices.append(j * e + old)
            all_columns = complete_columns(np.array(columns).T, dim_b)
            remaining = [i for i in range(dim_b) if i not in column_indices]
            isometry = np.empty_like(all_columns)
            isometry[:, column_indices + remaining] = all_columns
            assert np.allclose(isometry.T @ isometry, np.eye(dim_b))
            expected = min(1, budget / e) / d
            assert np.isclose(score(isometry, budget), expected)
            for _ in range(8):
                random = rng.standard_normal((bc * budget, dim_b))
                arbitrary = np.linalg.qr(random, mode="reduced")[0]
                assert score(arbitrary, budget) <= expected + 1e-10


def check_pure_rectangular_cap():
    # Phi_3(A,C_2) times Phi_5(B,C_1): a nonintegral 5 -> 3 ratio.
    input_size, output_rank = 5, 3
    bc = input_size * input_size * output_rank
    support = np.zeros((bc, output_rank))
    for reshuffled in range(input_size):
        for alice_label in range(output_rank):
            flat = (reshuffled * input_size + reshuffled) * output_rank + alice_label
            support[flat, alice_label] = 1 / sqrt(input_size)

    for budget in [1, 2, 3]:
        frame = np.kron(support, np.eye(budget))[:, :input_size]
        isometry = complete_columns(frame, input_size)
        slices = isometry.reshape(bc, budget, input_size)
        target_by_a = support.T / sqrt(output_rank)
        overlaps = np.einsum("ab,bji->aji", target_by_a, slices)
        fidelity = np.sum(overlaps ** 2) / (output_rank * input_size)
        expected = min(1, budget * output_rank / input_size) / output_rank ** 2
        assert np.isclose(fidelity, expected)


if __name__ == "__main__":
    cases, feasible = check_rectangles()
    print(f"Checked {cases} input/output/environment triples, built {feasible} channels.")
    overlap = check_stabilizer_recovery()
    print(f"Two-block Markov target verified with environment 3; trace overlap {overlap:.12g}.")
    samples = check_rank_two_fidelity()
    print(f"Rank-two fidelity construction and bound checked against {samples} sampled isometries.")
    check_pure_caps()
    print("Pure GHZ-times-Bell recovery caps verified across three dimension pairs.")
    check_pure_rectangular_cap()
    print("Pure 5-to-3 support example attained fidelities 1/15 and 1/9.")
    check_bell_protected_fidelity()
    print("Bell-preserving optimum verified against 64 isometries allowed to alter the protected qubit.")
