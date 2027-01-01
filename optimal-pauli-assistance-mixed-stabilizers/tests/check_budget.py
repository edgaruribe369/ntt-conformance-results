#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check simultaneous maxima and the exact helper-check budget over F_2."""

from itertools import combinations
from random import Random


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    return len(pivots)


def apply_form(rows, vector):
    result = 0
    while vector:
        bit = vector & -vector
        result ^= rows[bit.bit_length() - 1]
        vector ^= bit
    return result


def gram_rank(rows, basis):
    values = [apply_form(rows, vector) for vector in basis]
    return rank(sum(((value & second).bit_count() % 2) << i
                    for i, second in enumerate(basis))
                for value in values)


def helper_spaces(symplectic_pairs, helper_radical):
    """Return isotropic subspaces by dimension, indexed by their full point sets."""
    helper_dimension = 2 * symplectic_pairs + helper_radical
    helper_rows = [0] * helper_dimension
    for index in range(symplectic_pairs):
        helper_rows[index] = 1 << (index + symplectic_pairs)
        helper_rows[index + symplectic_pairs] = 1 << index
    applied = [apply_form(helper_rows, vector) for vector in range(1 << helper_dimension)]
    layers = [{frozenset({0}): ()}]
    for _ in range(symplectic_pairs + helper_radical):
        next_layer = {}
        for points, basis in layers[-1].items():
            for vector in range(1, 1 << helper_dimension):
                if vector in points or any((applied[vector] & member).bit_count() % 2
                                           for member in basis):
                    continue
                enlarged = points | {member ^ vector for member in points}
                if enlarged not in next_layer:
                    next_layer[enlarged] = basis + (vector,)
        layers.append(next_layer)
    return tuple(tuple(layer.values()) for layer in layers)


def random_form(helper_dimension, fixed_dimension, rng):
    dimension = helper_dimension + fixed_dimension
    form = [0] * dimension
    for left, right in combinations(range(dimension), 2):
        if left < helper_dimension and rng.getrandbits(1):
            form[left] |= 1 << right
            form[right] |= 1 << left
    return form


def check_case(symplectic_pairs, helper_radical, fixed_dimension, count, rng):
    helper_dimension = 2 * symplectic_pairs + helper_radical
    fixed_basis = tuple(1 << index
                        for index in range(helper_dimension, helper_dimension + fixed_dimension))
    fixed_mask = sum(fixed_basis)
    layers = helper_spaces(symplectic_pairs, helper_radical)
    maximal_settings = layers[-1]
    for _ in range(count):
        form = random_form(helper_dimension, fixed_dimension, rng)
        statistics = [
            (rank(apply_form(form, vector) & fixed_mask for vector in measured_basis),
             gram_rank(form, fixed_basis + measured_basis) // 2)
            for measured_basis in maximal_settings
        ]
        largest_cross = max(cross for cross, gain in statistics)
        largest_gain = max(gain for cross, gain in statistics)
        assert (largest_cross, largest_gain) in statistics
        for budget, settings in enumerate(layers):
            observed = max(gram_rank(form, fixed_basis + measured_basis) // 2
                           for measured_basis in settings)
            predicted = min(largest_gain, budget, (budget + largest_cross) // 2)
            assert observed == predicted, (form, budget, observed, predicted)
    return sum(len(layer) for layer in layers)


if __name__ == "__main__":
    random = Random(727921)
    checked = 0
    for n, radical, fixed, cases in [(1, 0, 2, 250), (1, 1, 2, 250), (1, 2, 3, 200),
                                    (2, 0, 2, 250), (2, 1, 2, 180), (2, 2, 3, 100),
                                    (3, 0, 2, 50), (3, 1, 2, 20)]:
        settings = check_case(n, radical, fixed, cases, random)
        checked += cases
        print(f"n={n}, rad={radical}, fixed={fixed}: {cases} forms, {settings} helper settings")
    print(f"Budget and simultaneous maxima passed for {checked} F_2 forms")
