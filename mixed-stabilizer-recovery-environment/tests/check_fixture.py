#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Verify the mixed GHZ/classical/Bell stabilizer fixture in physical coordinates."""

from fractions import Fraction
from itertools import product
from math import gcd, sqrt

import numpy as np


def closed_rank_test(m, k, source, target, multiplicity):
    divisor = gcd(source, target)
    u, v = source // divisor, target // divisor
    form = m * u * u + k * v * v - m * k * multiplicity * u * v
    return form <= max(m, k)


def reflection_test(m, k, source, target, multiplicity):
    while True:
        source_total = k * target * multiplicity
        target_total = m * source * multiplicity
        if source > source_total or target > target_total:
            return False
        if source == source_total or target == target_total:
            return True
        if 2 * source > source_total:
            source = source_total - source
            continue
        if 2 * target > target_total:
            target = target_total - target
            continue
        return True


def check_rank_tests():
    tests = 0
    for m, k, source, target, multiplicity in product(
        range(1, 9), range(1, 9), range(1, 13), range(1, 13), range(1, 5)
    ):
        assert closed_rank_test(m, k, source, target, multiplicity) == reflection_test(
            m, k, source, target, multiplicity
        )
        tests += 1
    return tests


def check_balanced(matrices):
    m, k, tags, target_dimension, source_dimension = matrices.shape
    for block in range(m):
        grams = sum(
            matrix.T @ matrix
            for matrix in matrices[block].reshape(k * tags, target_dimension, source_dimension)
        )
        assert np.allclose(grams, np.eye(source_dimension))
    output_scale = m * source_dimension / (k * target_dimension)
    for sector in range(k):
        grams = sum(
            matrix @ matrix.T
            for matrix in matrices[:, sector].reshape(m * tags, target_dimension, source_dimension)
        )
        assert np.allclose(grams, output_scale * np.eye(target_dimension))


def interval_matrices(m, k, tags, source_dimension, target_dimension):
    source_count, target_count = m * source_dimension, k * target_dimension
    width = Fraction(source_count, target_count)
    matrices = np.zeros((m, k, tags, target_dimension, source_dimension))
    for source in range(source_count):
        source_row, block = divmod(source, m)
        for target in range(target_count):
            target_row, sector = divmod(target, k)
            right = min(Fraction(source + 1), width * (target + 1))
            left = max(Fraction(source), width * target)
            if right <= left:
                continue
            for tag in range(tags):
                matrix = matrices[block, sector, tag]
                if not matrix[target_row, :].any() and not matrix[:, source_row].any():
                    matrix[target_row, source_row] = sqrt(right - left)
                    break
            else:
                raise AssertionError("No available block overlap color")
    check_balanced(matrices)
    return matrices


def check_collective_isometry():
    # For two copies use m=k=4, e=9, f=25, r=s=1. Output complement
    # reduces f=25 to f'=36-25=11, an interval-transport terminal case.
    smaller = interval_matrices(4, 4, 1, 9, 11)
    larger = np.zeros((4, 4, 1, 25, 9))
    for sector in range(4):
        direct = np.concatenate([smaller[block, sector, 0] for block in range(4)], axis=1)
        unitary, _ = np.linalg.qr(direct.T, mode="complete")
        assert np.allclose(unitary[:, 11:].T @ direct.T, 0)
        for block in range(4):
            larger[block, sector, 0] = (3 / 5) * unitary[9 * block:9 * (block + 1), 11:].T
    check_balanced(larger)


def check_physical_fixture():
    # Axes correspond to A0, A1, B0, B1, C0, C1, C2, C3, E.
    dims = (2, 2, 2, 3, 2, 2, 3, 5, 2)
    matrices = interval_matrices(2, 2, 2, 3, 5)
    targets = np.zeros((10,) + dims[:-1])
    for sector, row, branch, bell in product(range(2), range(5), range(2), range(3)):
        index = 5 * sector + row
        targets[index, branch, sector, branch, bell, branch, sector, bell, row] = 1 / sqrt(6)
    targets = targets.reshape(10, -1)
    assert np.allclose(targets @ targets.T, np.eye(10))

    overlap = np.zeros((10, 10))
    for branch, input_sector, source in product(range(2), range(2), range(3)):
        output = np.zeros(dims)
        for sector, row, tag, bell in product(range(2), range(5), range(2), range(3)):
            output[branch, input_sector, branch, bell, branch, sector, bell, row, tag] = (
                matrices[branch, sector, tag, row, source] / sqrt(3)
            )
        assert np.isclose(np.linalg.norm(output), 1)
        amplitudes = targets @ output.reshape(-1, 2)
        overlap += amplitudes @ amplitudes.T / 12
    assert np.allclose(overlap, np.eye(10) / 40)
    fidelity = sum(np.sqrt(np.linalg.eigvalsh(overlap) / 10)) ** 2
    assert np.isclose(fidelity, 1 / 4)
    return fidelity


if __name__ == "__main__":
    print(f"{check_rank_tests()} rank decisions matched.")
    print(f"Physical fixture squared fidelity: {check_physical_fixture():.12g}.")
    check_collective_isometry()
    print("Constructed environment-free two-copy optimizer by output complementation.")
