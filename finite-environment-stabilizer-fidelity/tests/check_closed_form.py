#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independently check rectangle interpolation and the two-source/two-output curve."""

from fractions import Fraction
from math import gcd, sqrt

import numpy as np


def balanced(source, target, env):
    if source == 0:
        return True
    common = gcd(source, target)
    u, v = source // common, target // common
    return u * u + v * v - 1 <= env * u * v


def slopes(source, target, env):
    ratio = Fraction(source, target)
    if balanced(source, target, env):
        return ratio, ratio
    if ratio < Fraction(1, env):
        return Fraction(0), Fraction(1, env)
    assert Fraction(1, env) <= ratio < env
    reciprocal = ratio < 1
    probe = 1 / ratio if reciprocal else ratio
    previous, current = 1, env
    high = Fraction(current, previous)
    while True:
        previous, current = current, env * current - previous
        low = Fraction(current, previous)
        if low < probe:
            return (1 / high, 1 / low) if reciprocal else (low, high)
        high = low


def partition_sums(env, limit):
    best = {(0, 0): 0.0}
    for target in range(1, limit + 1):
        for source in range(min(limit, env * target) + 1):
            candidates = []
            for width in range(1, target + 1):
                for rank in range(min(source, env * width) + 1):
                    before = best.get((source - rank, target - width))
                    if before is not None and balanced(rank, width, env):
                        candidates.append(before + sqrt(rank * width))
            best[source, target] = max(candidates)
    return best


def check_interpolation():
    count = 0
    for env in range(1, 8):
        best = partition_sums(env, 19)
        for (source, target), optimum in best.items():
            if source == 0:
                continue
            lower, upper = slopes(source, target, env)
            if lower == upper:
                closed_form = sqrt(source * target)
            else:
                u0, v0 = lower.numerator, lower.denominator
                u1, v1 = upper.numerator, upper.denominator
                assert u1 * v0 - u0 * v1 == 1
                copies0 = target * u1 - source * v1
                copies1 = source * v0 - target * u0
                assert copies0 >= 0 and copies1 >= 0
                assert source == copies0 * u0 + copies1 * u1
                assert target == copies0 * v0 + copies1 * v1
                closed_form = copies0 * sqrt(u0 * v0) + copies1 * sqrt(u1 * v1)
            assert abs(optimum - closed_form) < 1e-10
            count += 1
    return count


def small_source_isometries(source, target):
    if source == target:
        eigenvalues = np.full(source, 0.5)
        chain_lengths = None
    else:
        step = target - source
        chain_lengths = [len(range(first, source, step)) for first in range(step)]
        eigenvalues = np.zeros(source)
        for first, count in enumerate(chain_lengths):
            indices = list(range(first, source, step))
            eigenvalues[indices] = [(count - step_ix) / (count + 1) for step_ix in range(count)]

    assert np.all(eigenvalues[:-1] >= eigenvalues[1:] - 1e-13)
    assert np.allclose(eigenvalues, 1 - eigenvalues[::-1])
    left = np.zeros((target, source))
    right = np.zeros_like(left)
    positions = np.arange(source)
    left[positions, positions] = np.sqrt(eigenvalues)
    right[source - 1 - positions, positions] = np.sqrt(1 - eigenvalues)
    first = np.vstack((left, right))
    second = np.vstack((left[::-1], right[::-1]))
    return [first, second], chain_lengths


def output_root_sum(isometries):
    target = isometries[0].shape[0] // 2
    value = 0.0
    for index in range(2):
        row_blocks = [matrix[index * target:(index + 1) * target] for matrix in isometries]
        gram = sum(block @ block.conj().T for block in row_blocks)
        value += np.sqrt(np.maximum(0, np.linalg.eigvalsh(gram))).sum()
    return value


def check_two_by_two():
    rng = np.random.default_rng(82)
    count = 0
    for target in range(1, 20):
        for source in range(1, 2 * target + 1):
            complemented = source > target
            reduced = 2 * target - source if complemented else source
            isometries, lengths = small_source_isometries(reduced, target)
            if complemented:
                isometries = [
                    np.linalg.qr(matrix, mode="complete")[0][:, reduced:]
                    for matrix in isometries
                ]
                expected = 2 * sum(sqrt((length + 2) * (length + 1)) for length in lengths)
            elif source == target:
                expected = 2 * target
            else:
                expected = 2 * sum(sqrt(length * (length + 1)) for length in lengths)
            for matrix in isometries:
                assert np.allclose(matrix.conj().T @ matrix, np.eye(source))
            assert abs(output_root_sum(isometries) - expected) < 5e-7
            for _ in range(9):
                arbitrary = [
                    np.linalg.qr(
                        rng.normal(size=(2 * target, source))
                        + 1j * rng.normal(size=(2 * target, source))
                    )[0]
                    for _ in range(2)
                ]
                assert output_root_sum(arbitrary) <= expected + 5e-7
                count += 1
    return count


if __name__ == "__main__":
    print(f"Rectangle interpolation agrees with integer dynamic programming in {check_interpolation()} cases.")
    print(f"Two-by-two construction attains bound in each case and bounds {check_two_by_two()} sampled policies.")
