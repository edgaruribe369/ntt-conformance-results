"""Check exact Schur–Weyl weights and Gaussian spacing constants."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from math import asinh, factorial, pi, prod, sqrt

from gue_spacing_exact import coefficient


def partitions(total, slots, ceiling):
    if slots == 1:
        if total <= ceiling:
            yield (total,)
        return
    for largest in range(min(ceiling, total), (total + slots - 1) // slots - 1, -1):
        for tail in partitions(total - largest, slots - 1, largest):
            yield (largest,) + tail


def dimensions(partition, factorials):
    dimension = len(partition)
    copies = sum(partition)
    coordinates = [value + dimension - 1 - i for i, value in enumerate(partition)]
    vandermonde = prod(coordinates[i] - coordinates[j]
                       for i in range(dimension) for j in range(i + 1, dimension))
    unitary, remainder_u = divmod(vandermonde, prod(factorials[j] for j in range(1, dimension)))
    symmetric, remainder_s = divmod(factorials[copies] * vandermonde,
                                     prod(factorials[x] for x in coordinates))
    assert unitary > 0 and symmetric > 0 and remainder_u == remainder_s == 0
    return unitary, symmetric


def exact_loss(dimension, copies):
    mass = 0
    weighted = 0
    factorials = [factorial(i) for i in range(copies + dimension)]
    for shape in partitions(copies, dimension, copies):
        unitary, symmetric = dimensions(shape, factorials)
        count = unitary * symmetric
        mass += count
        spacing = sum(shape[i] - shape[j] for i in range(dimension)
                      for j in range(i + 1, dimension))
        weighted += count * spacing
    assert mass == dimension**copies
    return Fraction(dimension * weighted, mass)


def main():
    for dimension in range(2, 8):
        assert exact_loss(dimension, 1) == dimension * (dimension - 1)
    assert 2 * 3 - exact_loss(2, 2) == 3
    assert 2 * 8 - exact_loss(3, 2) == 6
    expected = [(2, Fraction(4)), (3, Fraction(27, 2)), (4, Fraction(475, 16))]
    for dimension, rational in expected:
        assert coefficient(dimension) == rational
        gaussian = float(rational) * sqrt(dimension / pi)
        results = [float(exact_loss(dimension, n)) / sqrt(n) for n in (10, 30, 100)]
        assert abs(results[-1] - gaussian) < abs(results[0] - gaussian)
        print(f"d={dimension}: exact loss/sqrt(n) at n=10,30,100: "
              f"{', '.join(f'{value:.8f}' for value in results)}; Gaussian limit {gaussian:.8f}")
    pauli_half = 4 * sqrt(2/pi) * (.5 + asinh(sqrt(3)) / (4*sqrt(3)))
    print(f"Three-parameter Pauli coefficient at t=1/2: {pauli_half:.8f}.")


if __name__ == "__main__":
    main()
