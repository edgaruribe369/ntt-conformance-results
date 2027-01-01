#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent finite-field phase and support tests for Weyl dilations."""

from itertools import product

import numpy as np


def vectors(prime, dimension):
    return np.array(list(product(range(prime), repeat=dimension)), dtype=int).reshape(
        prime**dimension, dimension
    )


def rank(matrix, prime):
    rows = np.array(matrix, dtype=int).copy() % prime
    active = 0
    for column in range(rows.shape[1]):
        pivots = np.flatnonzero(rows[active:, column])
        if not len(pivots):
            continue
        pivot = active + pivots[0]
        rows[[active, pivot]] = rows[[pivot, active]]
        rows[active] *= pow(int(rows[active, column]), -1, prime)
        rows %= prime
        for other in range(active + 1, len(rows)):
            rows[other] = (rows[other] - rows[other, column] * rows[active]) % prime
        active += 1
        if active == len(rows):
            break
    return active


def basis(span, prime, dimension):
    result = np.empty((0, dimension), dtype=int)
    for vector in span:
        candidate = np.vstack((result, vector))
        if rank(candidate, prime) > len(result):
            result = candidate
    return result


def explicit_dilation(matrix, transform, prime):
    dimension = len(transform)
    inverse_two = pow(2, -1, prime)
    points = vectors(prime, dimension)
    index = {tuple(x): i for i, x in enumerate(points)}
    target = np.zeros_like(matrix)
    for i, j in zip(*np.nonzero(matrix)):
        midpoint = inverse_two * (points[i] + points[j]) % prime
        relative = inverse_two * (points[i] - points[j]) % prime
        new_relative = transform @ relative % prime
        a = index[tuple((midpoint + new_relative) % prime)]
        b = index[tuple((midpoint - new_relative) % prime)]
        target[a, b] = matrix[i, j]
    return target


def check_case(prime, transform, support, quadratic, linear, offset):
    dimension = len(transform)
    support_dimension = len(support)
    coordinates = vectors(prime, support_dimension)
    support_points = coordinates @ support % prime
    preimages = {
        tuple(transform @ point % prime): coord
        for point, coord in zip(support_points, coordinates)
    }
    coordinate_map = {tuple(x): y for x, y in zip(support_points, coordinates)}
    intersection = [x for x in support_points if tuple(x) in preimages]
    intersection_basis = basis(intersection, prime, dimension)
    t = len(intersection_basis)
    if t:
        domain = np.array([coordinate_map[tuple(x)] for x in intersection_basis])
        inverse = np.array([preimages[tuple(x)] for x in intersection_basis])
        form = domain @ quadratic @ inverse.T
        alternating_rank = rank(form - form.T, prime)
    else:
        alternating_rank = 0
    assert alternating_rank % 2 == 0
    norm_exponent = support_dimension - t + alternating_rank // 2

    points = vectors(prime, dimension)
    index = {tuple(x): i for i, x in enumerate(points)}
    phase = (
        pow(2, -1, prime) * np.einsum("ij,jk,ik->i", coordinates, quadratic, coordinates)
        + coordinates @ linear
    ) % prime
    vector = np.zeros(prime**dimension, complex)
    vector[[index[tuple(x)] for x in (offset + support_points) % prime]] = (
        np.exp(2j * np.pi * phase / prime) / np.sqrt(len(coordinates))
    )
    density = np.outer(vector, vector.conj())
    output = explicit_dilation(density, transform, prime)
    spectrum = np.linalg.eigvalsh(output)
    assert np.isclose(np.abs(spectrum).sum(), prime**norm_exponent, atol=1e-9)
    assert np.isclose(np.trace(output), 1)
    assert np.isclose(np.linalg.norm(output, "fro"), 1)
    assert (spectrum[0] >= -1e-9) == (norm_exponent == 0)
    return norm_exponent


def main():
    rng = np.random.default_rng(20670101)
    prime = 5
    transform = np.diag([2, 3])
    swap = np.array([[0, 1], [1, 0]])
    assert check_case(prime, transform, np.eye(2, dtype=int), swap,
                      np.zeros(2, dtype=int), np.zeros(2, dtype=int)) == 1
    assert check_case(prime, transform, np.array([[1, 1]]), np.zeros((1, 1), dtype=int),
                      np.zeros(1, dtype=int), np.zeros(2, dtype=int)) == 1
    assert check_case(prime, transform, np.eye(2, dtype=int), np.eye(2, dtype=int),
                      np.zeros(2, dtype=int), np.zeros(2, dtype=int)) == 0
    counts = [0, 0]
    for prime, dimension in [(3, 2), (3, 3), (5, 2), (5, 3)]:
        identity = np.eye(dimension, dtype=int)
        for _ in range(20):
            transform = rng.integers(prime, size=(dimension, dimension))
            while not all(rank(transform + a * identity, prime) == dimension
                          for a in (0, 1, -1)):
                transform = rng.integers(prime, size=(dimension, dimension))
            support = basis(rng.integers(prime, size=(rng.integers(dimension + 1), dimension)),
                            prime, dimension)
            k = len(support)
            raw = rng.integers(prime, size=(k, k))
            exponent = check_case(prime, transform, support, raw + raw.T,
                                  rng.integers(prime, size=k), rng.integers(prime, size=dimension))
            counts[exponent != 0] += 1
    print(f"Verified three explicit examples and 80 seeded cases ({counts[0]} PPT, {counts[1]} NPT)")


if __name__ == "__main__":
    main()
