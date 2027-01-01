#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Construct and check balanced complete-bipartite block systems."""

from fractions import Fraction
from itertools import product
import math

import numpy as np


def transpose_system(matrices, m, k, e, f):
    return matrices.transpose(1, 0, 2, 4, 3).conj() * math.sqrt(k * f / (m * e))


def interval_system(m, k, e, f, q):
    """Fill each input interval once and round-robin the block labels."""
    matrix = np.zeros((k, m, q, f, e))
    input_index = output_index = 0
    target_length = Fraction(m * e, k * f)
    colors_by_input = {}
    colors_by_output = {}
    while input_index < m * e and output_index < k * f:
        left = max(input_index, output_index * target_length)
        right = min(input_index + 1, (output_index + 1) * target_length)
        input_block, output_block = input_index % m, output_index % k
        left_key = (input_index, output_block)
        right_key = (output_index, input_block)
        occupied_left = colors_by_input.setdefault(left_key, set())
        occupied_right = colors_by_output.setdefault(right_key, set())
        assert right > left and not (occupied_left and occupied_right)
        color = next(i for i in range(q) if i not in occupied_left and i not in occupied_right)
        occupied_left.add(color)
        occupied_right.add(color)
        matrix[output_block, input_block, color, output_index // k, input_index // m] = (
            math.sqrt(right - left)
        )
        if input_index + 1 == right:
            input_index += 1
        if (output_index + 1) * target_length == right:
            output_index += 1
    assert input_index == m * e and output_index == k * f
    return matrix


def tight_frames_system(m, e, f):
    """Spectral-tetris core with one output block and one arrow per pair."""
    row_energy = Fraction(m * e, f)
    assert 2 <= row_energy <= Fraction(m, 2)

    columns = np.zeros((f, m * e))
    index = 0
    prior_energy = Fraction(0)
    for row in range(f):
        remaining = row_energy - prior_energy
        prior_energy = Fraction(0)
        while remaining >= 1:
            columns[row, index] = 1
            remaining -= 1
            index += 1
        if remaining:
            assert row + 1 < f
            prior_energy = 2 - remaining
            columns[row, index : index + 2] = math.sqrt(remaining / 2)
            columns[row + 1, index] = math.sqrt(prior_energy / 2)
            columns[row + 1, index + 1] = -math.sqrt(prior_energy / 2)
            index += 2
    assert index == m * e
    result = np.empty((1, m, 1, f, e))
    for i in range(m):
        result[0, i, 0] = columns[:, i::m]
    return result


def construct(m, k, e, f, q):
    """Complement high ratios and explicitly construct every feasible terminal case."""
    if e > k * q * f or f > m * q * e:
        return None
    if e == f:
        matrices = np.zeros((k, m, q, f, e))
        matrices[:, :, 0] = np.eye(e) / math.sqrt(k)
        return matrices
    if e == k * q * f:
        stack = np.eye(e).reshape(k, q, f, e)
        return np.repeat(stack[:, None], m, axis=1)
    if f == m * q * e:
        reverse_matrices = construct(k, m, f, e, q)
        if reverse_matrices is None:
            return None
        return transpose_system(reverse_matrices, k, m, f, e)
    if 2 * e > k * q * f:
        reduced_e = k * q * f - e
        smaller = construct(m, k, reduced_e, f, q)
        if smaller is None:
            return None
        result = np.zeros((k, m, q, f, e))
        for i in range(m):
            original = smaller[:, i].reshape(k * q * f, reduced_e)
            orthonormal = np.linalg.qr(original, mode="complete")[0]
            result[:, i] = orthonormal[:, reduced_e:].reshape(k, q, f, e)
        return result
    if 2 * f > m * q * e:
        reverse_matrices = construct(k, m, f, e, q)
        if reverse_matrices is None:
            return None
        return transpose_system(reverse_matrices, k, m, f, e)
    if k * q == 1:
        return tight_frames_system(m, e, f)
    if m * q == 1:
        dual = tight_frames_system(k, f, e)
        return transpose_system(dual, k, m, f, e)
    return interval_system(m, k, e, f, q)


def check_system(matrices, m, k, e, f):
    for i in range(m):
        items = matrices[:, i].reshape(-1, f, e)
        accumulated = sum(item.conj().T @ item for item in items)
        assert np.allclose(accumulated, np.eye(e), atol=1e-10, rtol=0)
    for j in range(k):
        items = matrices[j].reshape(-1, f, e)
        accumulated = sum(item @ item.conj().T for item in items)
        assert np.allclose(accumulated, np.eye(f) * (m * e / (k * f)), atol=1e-10, rtol=0)


def validate_primitive_threshold():
    checked = built = 0
    for m, k, e, f, q in product(range(1, 6), range(1, 6), range(1, 9), range(1, 9), range(1, 4)):
        gcd = math.gcd(e, f)
        u, v = e // gcd, f // gcd
        predicts = m * u * u + k * v * v - m * k * q * u * v <= max(m, k)
        matrices = construct(m, k, e, f, q)
        assert (matrices is not None) == predicts, (m, k, e, f, q)
        if matrices is not None:
            check_system(matrices, m, k, e, f)
            built += 1
        checked += 1
    return checked, built


def pure_basis(index, dimension):
    vector = np.zeros(dimension)
    vector[index] = 1
    return vector


def product_vector(*vectors):
    result = np.ones(1)
    for vector in vectors:
        result = np.kron(result, vector)
    return result


def full_recovered_target_compression(matrices):
    """For binary GHZ and binary hidden classical correlation, check physical output."""
    k, m, r, f, e = matrices.shape
    assert m == k == 2
    a_dim = m * k
    bc_dim = m * e * m * k * e * f
    bell = np.eye(e).reshape(-1) / math.sqrt(e)

    target = np.zeros((a_dim, bc_dim, k * f))
    isometry = np.zeros((bc_dim, r, m, e))
    for i, j, t in product(range(m), range(k), range(f)):
        # Physical ordering is A0, A1, B0, (B1, C0), C1, C2, C3.
        # C0 here is the partner of B1 in the e-dimensional Bell pair.
        visible = product_vector(
            pure_basis(i, m), bell, pure_basis(i, m), pure_basis(j, k), pure_basis(t, f)
        )
        target[i * k + j, :, j * f + t] = visible / math.sqrt(m)
        isometry[:, :, i, :] += visible[:, None, None] * matrices[j, i, :, t, :][None, :, :]

    assert np.allclose(target.reshape(a_dim * bc_dim, -1).T @ target.reshape(a_dim * bc_dim, -1),
                       np.eye(k * f))
    flattened = isometry.reshape(bc_dim * r, m * e)
    assert np.allclose(flattened.T @ flattened, np.eye(m * e))
    compressed = np.zeros((k * f, k * f))
    for i, j in product(range(m), range(k)):
        amplitudes = np.einsum("bx,bre->xre", target[i * k + j], isometry[:, :, i])
        flattened = amplitudes.reshape(k * f, r * e)
        compressed += flattened @ flattened.T / (m * k * e)
    return compressed


def verify_mixed_examples():
    pooling = np.zeros((2, 2, 1, 2, 1))
    for i, j in product(range(2), repeat=2):
        pooling[j, i, 0, i, 0] = 1 / math.sqrt(2)
    check_system(pooling, 2, 2, 1, 2)
    compressed = full_recovered_target_compression(pooling)
    assert np.allclose(compressed, np.eye(4) / 16)

    assert construct(2, 2, 3, 5, 1) is None
    obstruction = construct(2, 2, 3, 5, 2)
    check_system(obstruction, 2, 2, 3, 5)
    compressed = full_recovered_target_compression(obstruction)
    assert np.allclose(compressed, np.eye(10) / 40)

    # The same state twice is feasible with one common environment dimension.
    two_copies = construct(4, 4, 9, 25, 1)
    check_system(two_copies, 4, 4, 9, 25)


if __name__ == "__main__":
    checked, built = validate_primitive_threshold()
    print(f"Block threshold and complement recursion agree for {checked} sizes; constructed {built} maps")
    verify_mixed_examples()
    print("GHZ pooling and arithmetic obstruction verified on physical target compressions")
    print("Joint two-copy obstruction disappears: built balanced blocks for dimensions (4, 4, 9, 25)")
