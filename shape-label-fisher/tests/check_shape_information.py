"""Verify exact shape laws, optimal label bins, and erasure losses."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from bisect import bisect_right
from fractions import Fraction
from itertools import product
from math import comb, exp, factorial, pi, prod, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.stats import maxwell


def qubit_gap_law(copies):
    """Distribution of the shape gap 2j from the spin multiplicities."""
    denominator = 2**copies
    law = []
    for lower_row in range(copies // 2, -1, -1):
        gap = copies - 2 * lower_row
        multiplicity = comb(copies, lower_row)
        if lower_row:
            multiplicity -= comb(copies, lower_row - 1)
        law.append((gap, Fraction((gap + 1) * multiplicity, denominator)))
    assert sum(weight for _, weight in law) == 1
    return law


def optimum_scalar_distortion(law, label_count):
    """Minimize exact weighted squared loss over contiguous Voronoi cells."""
    means = [Fraction(0)]
    moments = [Fraction(0)]
    masses = [Fraction(0)]
    for position, weight in law:
        means.append(means[-1] + weight * position)
        moments.append(moments[-1] + weight * position**2)
        masses.append(masses[-1] + weight)

    def interval_loss(left, right):
        mass = masses[right] - masses[left]
        mean = means[right] - means[left]
        return moments[right] - moments[left] - mean**2 / mass

    size = len(law)
    if label_count >= size:
        return Fraction(0)
    costs = [Fraction(0)] + [interval_loss(0, end) for end in range(1, size + 1)]
    for labels in range(2, label_count + 1):
        costs = [Fraction(0)] * labels + [
            min(costs[start] + interval_loss(start, end) for start in range(labels - 1, end))
            for end in range(labels, size + 1)
        ]
    return costs[-1]


def partitions(total, slots, ceiling):
    if slots == 1:
        if total <= ceiling:
            yield (total,)
        return
    average = (total + slots - 1) // slots
    for largest in range(min(ceiling, total), average - 1, -1):
        for tail in partitions(total - largest, slots - 1, largest):
            yield (largest,) + tail


def shape_law(dimension, copies):
    """Exact Schur–Weyl weights from the Weyl and hook formulas."""
    law = []
    beta = factorial(copies)
    gamma = prod(factorial(j) for j in range(dimension))
    for shape in partitions(copies, dimension, copies):
        shifted = [length + dimension - 1 - i for i, length in enumerate(shape)]
        vandermonde = prod(left - right
                           for i, left in enumerate(shifted) for right in shifted[i + 1:])
        weight = Fraction(beta * vandermonde**2,
                          gamma * prod(factorial(z) for z in shifted) * dimension**copies)
        law.append((shape, weight))
    assert sum(weight for _, weight in law) == 1
    return law


def optimum_exact_trace(law, label_count):
    """Exhaustively compare vector-code partitions on a small shape set."""
    dimension = len(law[0][0])
    copies = sum(law[0][0])

    def trace_for_assignment(assignment):
        masses = [Fraction(0)] * label_count
        first = [[Fraction(0)] * dimension for _ in range(label_count)]
        for label, (shape, weight) in zip(assignment, law):
            masses[label] += weight
            for index, coordinate in enumerate(shape):
                first[label][index] += weight * coordinate
        return dimension * sum(sum(value**2 for value in centroid) / mass
                               for centroid, mass in zip(first, masses) if mass) - copies**2

    assignments = product(range(label_count), repeat=len(law) - 1)
    return max(trace_for_assignment((0,) + labels) for labels in assignments)


def exact_qubits():
    copies_checked = 100
    for count in range(1, copies_checked + 1):
        law = qubit_gap_law(count)
        mean = sum(gap * weight for gap, weight in law)
        second = sum(gap**2 * weight for gap, weight in law)
        formula = Fraction((2 * count + 1 + count % 2) * comb(count, count // 2), 2**count) - 1
        assert mean == formula and second == 3 * count - 2 * mean
        assert optimum_scalar_distortion(law, 1) == second - mean**2
    assert optimum_scalar_distortion(qubit_gap_law(2), 1) == Fraction(3, 4)
    assert optimum_scalar_distortion(qubit_gap_law(2), 2) == 0
    for copies in range(1, 12):
        gap_law = qubit_gap_law(copies)
        second = sum(gap**2 * weight for gap, weight in gap_law)
        for labels in (1, 2, 3):
            trace = optimum_exact_trace(shape_law(2, copies), labels)
            assert trace == second - optimum_scalar_distortion(gap_law, labels)
    print(f"{copies_checked} exact qubit laws and 33 exhaustive scalar/vector label checks passed.")
    for count in (2, 25, 100):
        law = qubit_gap_law(count)
        latent = sum(gap**2 * weight for gap, weight in law)
        fractions = [float(latent - optimum_scalar_distortion(law, k)) / (3 * count)
                     for k in (1, 2, 4)]
        print(f"Qubit n={count:3d}: retained fractions for 1, 2, 4 labels: "
              + ", ".join(f"{fraction:.8f}" for fraction in fractions))


def exact_qutrits():
    copies = 4
    law = shape_law(3, copies)
    full = 3 * sum(weight * sum(x*x for x in shape) for shape, weight in law) - copies**2
    values = [optimum_exact_trace(law, labels) for labels in (1, 2, 3, len(law))]
    assert values[-1] == full
    assert all(right > left for left, right in zip(values, values[1:]))
    print(f"Qutrit n={copies}: exact Fisher traces for 1, 2, 3, {len(law)} labels: "
          + ", ".join(map(str, values)))


def maxwell_threshold():
    mean = 2 * sqrt(2 / pi)

    def centroids(threshold):
        mass = maxwell.cdf(threshold)
        upper_moment = mean * (1 + threshold**2 / 2) * exp(-threshold**2 / 2)
        lower = (mean - upper_moment) / mass
        upper = upper_moment / maxwell.sf(threshold)
        return mass, lower, upper

    threshold = brentq(lambda x: 2*x - sum(centroids(x)[1:]), .01, 6.)
    mass, lower, upper = centroids(threshold)
    result = (mass * lower**2 + (1 - mass) * upper**2) / 3
    np.testing.assert_allclose([threshold, result], [1.690807013869, .947364995442], atol=1e-10)
    print(f"Maxwell asymptotic fractions: no label {8/(3*pi):.8f}, "
          f"one bit {result:.8f}; threshold {threshold:.8f}.")


def rsk_shape(word, dimension):
    rows = []
    for value in word:
        for row in rows:
            place = bisect_right(row, value)
            if place == len(row):
                row.append(value)
                break
            row[place], value = value, row[place]
        else:
            rows.append([value])
    assert len(rows) <= dimension
    return np.array([len(row) for row in rows] + [0] * (dimension - len(rows)), dtype=float)


def sampled_erasure(dimension, copies, pairs, seed):
    rng = np.random.default_rng(seed)
    row_pairs = np.empty((pairs, 2, dimension))
    for trial in range(pairs):
        words = rng.integers(dimension, size=(2, copies)).tolist()
        row_pairs[trial] = [rsk_shape(word, dimension) for word in words]
    squared = np.sum((row_pairs[:, 0, :] - row_pairs[:, 1, :])**2, axis=1)
    denominator = copies * (dimension**2 - 1)
    losses = dimension * squared / (2 * denominator)
    tracial_full = dimension * np.sum((row_pairs-copies/dimension)**2, axis=2).mean()
    return tracial_full / denominator, float(losses.mean()), float(losses.std(ddof=1) / sqrt(pairs))


def main():
    exact_qubits()
    exact_qutrits()
    maxwell_threshold()
    penalties = []
    for dimension in (4, 8, 16, 32, 64):
        full, erasure, error = sampled_erasure(dimension, dimension**2, 250, 721800 + dimension)
        penalties.append(erasure)
        print(f"Critical RSK d={dimension:2d}: full fraction {full:.8f}, "
              f"erasure loss {erasure:.8f} +/- {error:.8f} SE (250 pairs).")
    assert all(right < left for left, right in zip(penalties, penalties[1:]))


if __name__ == "__main__":
    main()
