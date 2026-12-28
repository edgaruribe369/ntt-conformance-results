"""Exact finite Schur–Weyl bounds for the pure readout ancilla."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from math import factorial, gamma, prod


def partitions(total, length, maximum):
    if length == 1:
        if total <= maximum:
            yield (total,)
        return
    minimum = (total + length - 1) // length
    for head in range(minimum, min(total, maximum) + 1):
        for tail in partitions(total - head, length - 1, head):
            yield (head,) + tail


def vandermonde(values):
    return prod(values[i] - values[j]
                for i in range(len(values)) for j in range(i + 1, len(values)))


def half_weight(partition):
    half_partition = [0]
    for left, right in reversed(tuple(zip(partition, partition[1:]))):
        half_partition.append(half_partition[-1] + (left - right) // 2)
    return tuple(reversed(half_partition))


def ancillary_bounds(dimension, copies):
    factorials = [factorial(j) for j in range(copies + dimension)]
    normalization = prod(factorials[:dimension])
    p_total = 0
    n_lower = 0
    n_upper = 0
    root_count = dimension * (dimension - 1) // 2
    for shape in partitions(copies, dimension, copies):
        shifted = [entry + dimension - 1 - i for i, entry in enumerate(shape)]
        half_shape = half_weight(shape)
        half_shifted = [entry + dimension - 1 - i for i, entry in enumerate(half_shape)]
        gaps = vandermonde(shifted)
        half_gaps = vandermonde(half_shifted)
        unitary, remainder = divmod(gaps, normalization)
        assert remainder == 0
        half_unitary, remainder = divmod(half_gaps, normalization)
        assert remainder == 0
        symmetric, remainder = divmod(factorials[copies] * gaps,
                                       prod(factorials[value] for value in shifted))
        assert remainder == 0
        assert half_unitary <= unitary <= (2**root_count) * half_unitary
        p_total += unitary * symmetric
        n_lower += half_unitary**2 * symmetric
        n_upper += unitary**2 * symmetric
    assert p_total == dimension**copies
    return Fraction(n_lower, p_total), Fraction(n_upper, p_total)


def limit_coefficients(dimension):
    root_count = dimension * (dimension - 1) // 2
    num = prod(gamma(1 + 1.5 * j) / gamma(2.5) for j in range(1, dimension + 1))
    den = prod(factorial(j) for j in range(1, dimension + 1))
    local = (dimension**(-root_count / 2) * num / den
             / prod(factorial(j) for j in range(1, dimension)))
    return local / 2**(2 * root_count), local


def main():
    for dimension, lengths in {(2): (20, 80, 200), (3): (20, 80, 200),
                              (4): (12, 30, 60)}.items():
        power = dimension * (dimension - 1) / 4
        limits = limit_coefficients(dimension)
        print(f"d={dimension}: limiting coefficients ({limits[0]:.8f}, {limits[1]:.8f})")
        for copies in lengths:
            lower, upper = ancillary_bounds(dimension, copies)
            print(f"  n={copies}: scaled bounds ({float(lower) / copies**power:.8f}, "
                  f"{float(upper) / copies**power:.8f})")


if __name__ == "__main__":
    main()
