#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check prime-field helper measurements against dense stabilizer projectors."""

from collections import deque
from itertools import product
from random import Random

import numpy as np


def row_reduce(matrix, modulus):
    matrix = np.array(matrix, dtype=int, copy=True) % modulus
    rows, columns = matrix.shape
    pivots = []
    for c in range(columns):
        k = len(pivots)
        candidates = np.flatnonzero(matrix[k:, c])
        if not len(candidates):
            continue
        i = k + candidates[0]
        matrix[[i, k]] = matrix[[k, i]]
        matrix[k] = matrix[k] * pow(int(matrix[k, c]), -1, modulus) % modulus
        multipliers = matrix[:, c].copy()
        multipliers[k] = 0
        matrix = (matrix - multipliers[:, None] * matrix[k]) % modulus
        pivots.append(c)
    return matrix[:len(pivots)], pivots


def rank(matrix, modulus):
    return len(row_reduce(matrix, modulus)[1])


def nullspace(matrix, modulus):
    reduced, pivots = row_reduce(matrix, modulus)
    free = [i for i in range(matrix.shape[1]) if i not in pivots]
    result = np.zeros((len(free), matrix.shape[1]), dtype=int)
    for j, c in enumerate(free):
        result[j, c] = 1
        if pivots:
            result[j, pivots] = -reduced[:, c] % modulus
    return result


def symplectic(n):
    return np.kron(np.eye(n, dtype=int), np.array([[0, 1], [-1, 0]]))


def space_key(basis):
    return tuple(tuple(map(int, row)) for row in basis)


def isotropic_spaces(form, modulus):
    """Enumerate all isotropic subspaces by extension of reduced bases."""
    length = len(form)
    zero = np.zeros((0, length), dtype=int)
    waiting = deque([zero])
    seen = {()}
    vectors = [
        np.array(v, dtype=int) for v in product(range(modulus), repeat=length)
        if any(v) and next(x for x in v if x) == 1
    ]
    while waiting:
        current = waiting.popleft()
        yield current
        for candidate in vectors:
            if np.any(current @ form @ candidate % modulus):
                continue
            child, _ = row_reduce(np.vstack((current, candidate)), modulus)
            key = space_key(child)
            if key not in seen:
                seen.add(key)
                waiting.append(child)


def selected_rows(labels, helper_measurement, helper_sites, modulus):
    helper = labels[:, -2 * helper_sites:]
    annihilator = nullspace(helper_measurement, modulus)
    coefficients = nullspace(annihilator @ helper.T, modulus)
    return coefficients, coefficients @ labels % modulus


def check_rank_decomposition(labels, selection, helper_sites, modulus):
    """Independent elimination of baseline and kernel cross-pair contributions."""
    alpha = labels[:, :2] @ symplectic(1) @ labels[:, :2].T % modulus
    kernel = nullspace(labels[:, -2 * helper_sites:].T, modulus)
    base_form = kernel @ alpha @ kernel.T
    radical = nullspace(base_form, modulus) @ kernel % modulus
    cross_rank = rank(radical @ alpha @ selection.T, modulus)
    orthogonal = nullspace(kernel @ alpha @ selection.T, modulus) @ selection % modulus
    residual_rank = rank(orthogonal @ alpha @ orthogonal.T, modulus)
    direct = rank(selection @ alpha @ selection.T, modulus)
    assert direct == rank(base_form, modulus) + 2 * cross_rank + residual_rank
    return direct // 2


def weyl(label, modulus):
    clock = np.diag(np.exp(2j * np.pi * np.arange(modulus) / modulus))
    shift = np.roll(np.eye(modulus, dtype=complex), 1, axis=0)
    operator = np.ones((1, 1), dtype=complex)
    for x, z in zip(label[::2], label[1::2]):
        if modulus == 2:
            phase = 1j ** (x * z)
        else:
            phase = np.exp(2j * np.pi * (x * z * pow(2, -1, modulus) % modulus) / modulus)
        local = phase * np.linalg.matrix_power(shift, int(x)) @ np.linalg.matrix_power(clock, int(z))
        operator = np.kron(operator, local)
    return operator


def projectors(basis, sites, modulus):
    """Projectors of the independent generator eigenvalues in outcomes lexicographic order."""
    identity = np.eye(modulus ** sites, dtype=complex)
    generators = []
    for row in basis:
        operator = weyl(row, modulus)
        powers = [np.linalg.matrix_power(operator, j) for j in range(modulus)]
        generators.append([
            sum(np.exp(-2j * np.pi * outcome * j / modulus) * powers[j]
                for j in range(modulus)) / modulus
            for outcome in range(modulus)
        ])
    for outcomes in product(range(modulus), repeat=len(generators)):
        projector = identity.copy()
        for menus, outcome in zip(generators, outcomes):
            projector = projector @ menus[outcome]
        yield projector


def random_isotropic(sites, size, modulus, rng):
    form = symplectic(sites)
    labels = np.zeros((0, 2 * sites), dtype=int)
    for _ in range(size):
        kernel = nullspace(labels @ form, modulus)
        while True:
            vector = np.array([rng.randrange(modulus) for _ in kernel]) @ kernel % modulus
            extended, _ = row_reduce(np.vstack((labels, vector)), modulus)
            if len(extended) > len(labels):
                labels = extended
                break
    return labels


def dense_conditional(labels, measurement, helper_sites, modulus):
    sites = 2 + helper_sites
    projector = next(projectors(labels, sites, modulus))
    rho = projector / modulus ** (sites - len(labels))
    probabilities = []
    dense_bell_ranks = []
    dense_ranks = []
    for found in projectors(measurement, helper_sites, modulus):
        lifted = np.kron(np.eye(modulus ** 2, dtype=complex), found)
        merged = (lifted @ rho @ lifted).reshape(modulus**2, modulus**helper_sites,
                                                 modulus**2, modulus**helper_sites)
        survivor = np.trace(merged, axis1=1, axis2=3)
        probability = np.trace(survivor).real
        if probability < 1e-9:
            continue
        survivor /= probability
        probabilities.append(probability)
        dense_ranks.append(np.sum(np.linalg.eigvalsh(survivor) > 1e-8))
        partial_transpose = survivor.reshape((modulus,) * 4).transpose(0, 3, 2, 1)
        eigenvalues = np.linalg.eigvalsh(partial_transpose.reshape(modulus**2, modulus**2))
        dense_bell_ranks.append(np.log(np.abs(eigenvalues).sum()) / np.log(modulus))
    assert np.isclose(sum(probabilities), 1)
    assert np.ptp(probabilities) < 1e-10
    return dense_bell_ranks, dense_ranks


def check_random_projectors():
    rng = Random(25873)
    cases = 0
    for modulus, helper_sites, sample_count in [(2, 1, 16), (2, 2, 20), (3, 1, 16)]:
        measurements = list(isotropic_spaces(symplectic(helper_sites), modulus))
        for _ in range(sample_count):
            labels = random_isotropic(2 + helper_sites, rng.randrange(3 + helper_sites),
                                      modulus, rng)
            previous = -1
            for budget in range(helper_sites + 1):
                best = -1
                for measurement in measurements:
                    if len(measurement) != budget:
                        continue
                    selection, vectors = selected_rows(labels, measurement, helper_sites, modulus)
                    result = check_rank_decomposition(labels, selection, helper_sites, modulus)
                    best = max(best, result)
                    dense_ranks, density_ranks = dense_conditional(labels, measurement, helper_sites,
                                                                  modulus)
                    assert np.allclose(dense_ranks, result, atol=1e-7)
                    assert np.all(np.array(density_ranks) == modulus ** (2 - rank(vectors[:, :4], modulus)))
                    cases += 1
                assert best >= previous
                previous = best
    return cases


def check_transverse_subspace():
    rng = Random(48401)
    checks = 0
    for modulus in (2, 3):
        for dimension, pairs in [(3, 1), (4, 1), (4, 2)]:
            form = np.zeros((dimension, dimension), dtype=int)
            form[:2*pairs, :2*pairs] = symplectic(pairs)
            spaces = list(isotropic_spaces(form, modulus))
            radical = nullspace(form, modulus)
            for _ in range(18):
                linear_map = np.array([[rng.randrange(modulus) for _ in range(3)]
                                       for _ in range(dimension)], dtype=int)
                radical_rank = rank(radical @ linear_map, modulus)
                expected = radical_rank + min(pairs, rank(linear_map, modulus) - radical_rank)
                assert max(rank(space @ linear_map, modulus) for space in spaces) == expected
                checks += 1
    return checks


def ghz_fixture(modulus):
    labels = np.array([[1, 0, 1, 0, 1, 0], [0, 1, 0, -1, 0, 0],
                       [0, 0, 0, 1, 0, -1]], dtype=int) % modulus
    empty = np.zeros((0, 2), dtype=int)
    fourier = np.array([[1, 0]], dtype=int)
    for measurement, expected in [(empty, 0), (fourier, 1)]:
        coefficients, _ = selected_rows(labels, measurement, 1, modulus)
        assert check_rank_decomposition(labels, coefficients, 1, modulus) == expected
        dense, _ = dense_conditional(labels, measurement, 1, modulus)
        assert np.allclose(dense, expected)


def sector_product(slopes, modulus):
    """All parties have len(slopes) sites. Each component is rank modulus."""
    n = len(slopes)
    labels = np.zeros((2 * n, 6 * n), dtype=int)
    for i, slope in enumerate(slopes):
        labels[2 * i, [2 * i, 2 * (n + i), 2 * (2 * n + i)]] = 1
        labels[2 * i + 1, [2 * i + 1, 2 * (n + i) + 1, 2 * (2 * n + i) + 1]] = [
            slope, -1 - slope, 1
        ]
    assert not np.any(labels @ symplectic(3 * n) @ labels.T % modulus)
    return labels % modulus


def check_split_slopes():
    for modulus in (2, 3, 5):
        measurements = list(isotropic_spaces(symplectic(2), modulus))
        for slopes in product(range(modulus), repeat=2):
            labels = sector_product(slopes, modulus)
            expected = [0, 0, int(slopes[0] != slopes[1])]
            actual = [0, 0, 0]
            for measurement in measurements:
                _, selected = selected_rows(labels, measurement, 2, modulus)
                a_factor = selected[:, :4]
                bell = rank(a_factor @ symplectic(2) @ a_factor.T, modulus) // 2
                actual[len(measurement)] = max(actual[len(measurement)], bell)
            assert actual == expected
    for modulus in (3, 5):
        labels = sector_product((1, 2), modulus)
        joint_bell = np.array([[1, 0, 1, 0], [0, 1, 0, -1]], dtype=int)
        _, selected = selected_rows(labels, joint_bell, 2, modulus)
        a_factor = selected[:, :4]
        assert rank(a_factor @ symplectic(2) @ a_factor.T, modulus) == 2
    # Independent tested dense small-prime realization of the two-input Bell swap.
    modulus = 2
    labels = sector_product((0, 1), modulus)
    full_projector = next(projectors(labels, 6, modulus))
    rho = full_projector / 4
    joint_bell = np.array([[1, 0, 1, 0], [0, 1, 0, -1]], dtype=int)
    for detected in projectors(joint_bell, 2, modulus):
        lifted = np.kron(np.eye(16), detected)
        survivor = np.trace((lifted @ rho @ lifted).reshape(16, 4, 16, 4), axis1=1, axis2=3)
        probability = np.trace(survivor).real
        assert np.isclose(probability, 1 / 4)
        pt = (survivor / probability).reshape(4, 4, 4, 4).transpose(0, 3, 2, 1)
        assert np.isclose(np.abs(np.linalg.eigvalsh(pt.reshape(16, 16))).sum(), 2)


def check_joint_budget():
    """Check simultaneous maxima and the piecewise budget law in both characteristics."""
    rng = Random(90571)
    instances = 0
    for modulus, dimension, pairs, sample_count in [(2, 6, 3, 24), (2, 5, 2, 28), (3, 4, 2, 24)]:
        gamma = np.zeros((dimension, dimension), dtype=int)
        gamma[:2*pairs, :2*pairs] = symplectic(pairs)
        all_spaces = list(isotropic_spaces(gamma, modulus))
        maximal_dimension = dimension - pairs
        for _ in range(sample_count):
            beta = np.array([[rng.randrange(modulus) for _ in range(dimension)]
                             for _ in range(dimension)], dtype=int)
            beta = (beta - beta.T) % modulus
            coupling = np.array([[rng.randrange(modulus) for _ in range(3)]
                                 for _ in range(dimension)], dtype=int)
            best = np.zeros(maximal_dimension + 1, dtype=int)
            maxima = []
            for space in all_spaces:
                restricted = space @ coupling % modulus
                surviving = nullspace(restricted.T, modulus) @ space % modulus
                d = rank(restricted, modulus)
                g = d + rank(surviving @ beta @ surviving.T, modulus) // 2
                best[len(space)] = max(best[len(space)], g)
                if len(space) == maximal_dimension:
                    maxima.append((d, g))
            d_max = max(d for d, _ in maxima)
            g_max = max(g for _, g in maxima)
            assert (d_max, g_max) in maxima
            predicted = [min(g_max, budget, (budget + d_max) // 2)
                         for budget in range(maximal_dimension + 1)]
            assert predicted == np.maximum.accumulate(best).tolist()
            instances += 1
    return instances


def check_pencil_formula():
    """Compare the closed pencil formula with exhaustive helper subspaces."""
    rng = Random(903719)
    count = 0
    for modulus, dimension, pairs in [(2, 4, 0), (2, 4, 1), (2, 5, 1), (2, 5, 2),
                                      (2, 6, 2), (2, 6, 3), (3, 4, 1), (3, 4, 2),
                                      (5, 4, 2)]:
        gamma = np.zeros((dimension, dimension), dtype=int)
        gamma[:2 * pairs, :2 * pairs] = symplectic(pairs)
        maximal = [space for space in isotropic_spaces(gamma, modulus)
                   if len(space) == dimension - pairs]
        central = nullspace(gamma, modulus)
        alphas = [scale * gamma for scale in range(modulus)]
        for _ in range(14):
            edges = np.array([[rng.randrange(modulus) for _ in range(dimension)]
                              for _ in range(dimension)], dtype=int)
            alphas.append((edges - edges.T) % modulus)
        for alpha in alphas:
            central_form = central @ alpha @ central.T % modulus
            base = rank(central_form, modulus) // 2
            radical = nullspace(central_form, modulus) @ central % modulus
            cross = rank(radical @ alpha, modulus)
            cap = base + (pairs + min(cross, pairs)) // 2
            pencil = min(rank(alpha - scale * gamma, modulus) // 2 for scale in range(modulus))
            expected = min(cap, pencil)
            assert max(rank(space @ alpha @ space.T, modulus) // 2 for space in maximal) == expected
            count += 1

    # Explicit nonsplit and nonsemisimple regular pencils in characteristic two.
    gamma = symplectic(3)
    matrix = np.array([[0, 0, 1], [1, 0, 1], [0, 1, 0]], dtype=int)
    for matrix in [matrix, np.array([[0, 1, 0], [0, 0, 1], [0, 0, 0]], dtype=int)]:
        alpha = np.zeros((6, 6), dtype=int)
        alpha[::2, 1::2] = matrix
        alpha[1::2, ::2] = -matrix.T
        maximal = [space for space in isotropic_spaces(gamma, 2) if len(space) == 3]
        assert max(rank(space @ alpha @ space.T, 2) // 2 for space in maximal) == 1
        count += 1
    return count


if __name__ == "__main__":
    projection_cases = check_random_projectors()
    transverse_cases = check_transverse_subspace()
    for p in (2, 3):
        ghz_fixture(p)
    check_split_slopes()
    budget_cases = check_joint_budget()
    pencil_cases = check_pencil_formula()
    print(f"Verified {projection_cases} dense helper measurements, all nonzero outcomes")
    print(f"Verified {transverse_cases} random transverse-isotropic ranks")
    print("GHZ one-check gain and two-check mixed slope separation verified")
    print(f"Checked joint maximal ranks and every measurement budget on {budget_cases} random forms")
    print(f"Verified closed alternating-pencil ranks on {pencil_cases} random and structured forms")
