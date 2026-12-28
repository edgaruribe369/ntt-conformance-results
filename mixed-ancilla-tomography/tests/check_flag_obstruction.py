"""Verify coherent flag, directional deficit, and Schur-law ingredients."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import factorial, prod, sqrt

import numpy as np
from scipy.linalg import expm


def partitions(total, length, maximum):
    """Yield nonincreasing nonnegative tuples with this sum."""
    if length == 1:
        if total <= maximum:
            yield (total,)
        return
    lower = (total + length - 1) // length
    for head in range(lower, min(total, maximum) + 1):
        for tail in partitions(total - head, length - 1, head):
            yield (head,) + tail


@lru_cache(maxsize=None)
def schur_sizes(shape):
    """Compute the exact Weyl dimension and the symmetric-group dimension."""
    dimension = len(shape)
    shifts = [part + dimension - 1 - i for i, part in enumerate(shape)]
    vandermonde = prod(shifts[i] - shifts[j]
                       for i, j in combinations(range(dimension), 2))
    degree, remainder = divmod(vandermonde, prod(factorial(j) for j in range(dimension)))
    assert remainder == 0
    mult, remainder = divmod(factorial(sum(shape)) * vandermonde,
                             prod(factorial(value) for value in shifts))
    assert remainder == 0
    return degree, mult


def simple_gaps(shape):
    return tuple(left - right for left, right in zip(shape, shape[1:]))


def lift_shape(gaps):
    """Use the representative with determinant coordinate zero."""
    shape = [0]
    for gap in reversed(gaps):
        shape.append(shape[-1] + gap)
    return tuple(reversed(shape))


def skew_matrix(dimension, rng):
    matrix = rng.normal(size=(dimension, dimension))
    matrix = matrix + 1j * rng.normal(size=matrix.shape)
    skew = matrix - matrix.conj().T
    skew -= np.trace(skew) * np.eye(dimension) / dimension
    return skew / np.linalg.norm(skew)


@lru_cache(maxsize=None)
def wedge_basis(dimension, degree):
    return tuple(combinations(range(dimension), degree))


def wedge_vector(unitary, degree):
    """Coordinates of an orthonormal frame's leading wedge."""
    dimension = len(unitary)
    return np.array([np.linalg.det(unitary[rows, :degree])
                     for rows in wedge_basis(dimension, degree)])


def wedge_generator(operator, degree):
    """Implement the exterior-power Lie action by replacing one factor."""
    dimension = len(operator)
    basis = wedge_basis(dimension, degree)
    indices = {label: idx for idx, label in enumerate(basis)}
    result = np.zeros((len(basis), len(basis)), dtype=complex)
    for col, source in enumerate(basis):
        for at, old in enumerate(source):
            for new in range(dimension):
                target = list(source)
                target[at] = new
                if len(set(target)) < degree:
                    continue
                inversions = sum(target[i] > target[j]
                                 for i, j in combinations(range(degree), 2))
                row = indices[tuple(sorted(target))]
                result[row, col] += (-1)**inversions * operator[new, old]
    return result


def tensor_product(vectors):
    state = np.ones(1, dtype=complex)
    for vector in vectors:
        state = np.kron(state, vector)
    return state


def coherent_state(unitary, gaps):
    return tensor_product(wedge_vector(unitary, degree)
                          for degree, count in enumerate(gaps, 1)
                          for _ in range(count))


def coherent_kernel(flags, gaps):
    result = np.ones((len(flags), len(flags)), dtype=complex)
    for degree, count in enumerate(gaps, 1):
        if count:
            columns = np.column_stack([wedge_vector(flag, degree) for flag in flags])
            result *= (columns.conj().T @ columns)**count
    return result


def multiply_operators(operator_list):
    result = np.ones((1, 1), dtype=complex)
    for operator in operator_list:
        result = np.kron(result, operator)
    return result


def tensor_generator(operator, gaps):
    degrees = tuple(degree for degree, count in enumerate(gaps, 1)
                    for _ in range(count))
    terms = [wedge_generator(operator, degree) for degree in degrees]
    identities = [np.eye(len(term)) for term in terms]
    result = np.zeros((prod(len(term) for term in terms),) * 2, dtype=complex)
    for at, term in enumerate(terms):
        factors = identities.copy()
        factors[at] = term
        result += multiply_operators(factors)
    return result


def score_generators(dimension):
    """Orthogonal traceless Hermitians with squared normalized trace one."""
    for i, j in combinations(range(dimension), 2):
        element = np.zeros((dimension, dimension), dtype=complex)
        element[i, j] = sqrt(dimension / 2)
        yield element + element.conj().T
        yield -1j * (element - element.conj().T)
    for i in range(1, dimension):
        values = np.zeros(dimension)
        values[:i] = 1
        values[i] = -i
        yield np.diag(values) * sqrt(dimension / (i * (i + 1)))


def check_schur_law():
    count = 0
    for dimension in range(2, 6):
        for n in range(0, 35):
            mass, casimir_trace = 0, 0
            for shape in partitions(n, dimension, n):
                degree, mult = schur_sizes(shape)
                shifted_squared_times_d = dimension * sum(x*x for x in shape) - n*n
                coherent_loss = dimension * sum(shape[i] - shape[j]
                                                for i, j in combinations(range(dimension), 2))
                mass += degree * mult
                casimir_trace += degree * mult * (shifted_squared_times_d + coherent_loss)
            assert mass == dimension**n
            assert casimir_trace == n * (dimension**2 - 1) * dimension**n
            count += 1
    return count


def check_dense_irrep(rng):
    configurations = (
        (3, (1, 0)), (3, (0, 1)), (3, (1, 1)), (3, (2, 1)), (3, (0, 3)),
        (4, (1, 0, 0)), (4, (0, 0, 1)), (4, (0, 1, 0)), (4, (1, 1, 1)),
        (4, (0, 2, 0)), (4, (2, 0, 1)), (4, (1, 0, 1)),
    )
    for dimension, gaps in configurations:
        shape = np.array(lift_shape(gaps))
        expected_dimension, _ = schur_sizes(tuple(shape))
        ambient = len(coherent_state(np.eye(dimension), gaps))

        # Construct the Cartan subspace by repeatedly applying Lie generators.
        # SVD is taken only on the new candidate span at each iteration.
        generators = [tensor_generator(operator, gaps)
                      for operator in score_generators(dimension)]
        basis = coherent_state(np.eye(dimension), gaps)[:, None]
        while basis.shape[1] < expected_dimension:
            candidates = np.hstack([basis] + [operator @ basis for operator in generators])
            u, singular, _ = np.linalg.svd(candidates, full_matrices=False)
            new_size = int(np.count_nonzero(singular > 1e-9))
            assert basis.shape[1] < new_size <= expected_dimension
            basis = u[:, :new_size]
        assert basis.shape == (ambient, expected_dimension)
        for operator in generators:
            image = operator @ basis
            np.testing.assert_allclose(image, basis @ (basis.conj().T @ image), atol=3e-11)

        coherent = coherent_state(expm(skew_matrix(dimension, rng)), gaps)
        np.testing.assert_allclose(basis @ (basis.conj().T @ coherent), coherent, atol=2e-12)
        eigenspectrum = rng.uniform(-4, 4, size=dimension)
        eigenspectrum = np.sort(eigenspectrum)[::-1]
        eigenspectrum -= np.mean(eigenspectrum)
        direction = tensor_generator(np.diag(eigenspectrum), gaps)
        values = np.linalg.eigvalsh(basis.conj().T @ direction @ basis)
        expected_top = np.dot(shape, eigenspectrum)
        expected_gap = min(eigenspectrum[idx] - eigenspectrum[idx+1]
                           for idx, gap in enumerate(gaps) if gap)
        np.testing.assert_allclose(values[-1], expected_top, atol=2e-11)
        np.testing.assert_allclose(values[-1] - values[-2], expected_gap, atol=2e-11)

        scores = np.array([np.vdot(coherent, op @ coherent).real for op in generators])
        expected_squared_length = dimension * np.sum((shape - np.mean(shape))**2)
        np.testing.assert_allclose(scores @ scores, expected_squared_length, atol=2e-11)
        casimir = sum(np.linalg.norm(op @ coherent)**2 for op in generators)
        expected_loss = dimension * sum(shape[i] - shape[j]
                                        for i, j in combinations(range(dimension), 2))
        np.testing.assert_allclose(casimir - scores @ scores, expected_loss, atol=2e-11)
    return len(configurations)


def collective_generator(operator, copies):
    """Sum one-site operators on the full-copy tensor product."""
    identity = np.eye(len(operator))
    total = np.zeros((len(operator)**copies,) * 2, dtype=complex)
    for site in range(copies):
        factors = [identity] * copies
        factors[site] = operator
        total += multiply_operators(factors)
    return total


def check_mixed_moments(rng):
    count = 0
    for dimension, copies in ((3, 2), (3, 3), (4, 2), (4, 3)):
        single = list(score_generators(dimension))
        collective = [collective_generator(operator, copies) for operator in single]
        casimir = sum(op @ op for op in collective)
        casimir_values, casimir_vectors = np.linalg.eigh(casimir)
        shapes = list(partitions(copies, dimension, copies))
        sectors = []
        for shape in shapes:
            centered = np.array(shape) - copies / dimension
            weight_size = dimension * (centered @ centered)
            coherent_loss = dimension * sum(shape[i] - shape[j]
                                            for i, j in combinations(range(dimension), 2))
            space = casimir_vectors[:, np.isclose(casimir_values, weight_size + coherent_loss)]
            degree, mult = schur_sizes(shape)
            assert space.shape[1] == degree * mult
            sectors.append((centered, space, mult))
        case_dimension = dimension**copies
        sample = rng.normal(size=(case_dimension, 8)) + 1j*rng.normal(size=(case_dimension, 8))
        for raw in sample.T:
            state = raw / np.linalg.norm(raw)
            scores = np.array([np.vdot(state, op @ state).real for op in collective])
            moment = sum(value * op for value, op in zip(scores, single)) / dimension
            b = np.linalg.eigvalsh(moment)[::-1]
            direction = collective_generator(moment, copies)

            original, radial, directional = 0., 0., 0.
            for highest, space, mult in sectors:
                component = space.conj().T @ state
                mass = np.linalg.norm(component)**2
                top_value = highest @ b
                action = space.conj().T @ direction @ space
                energy = top_value * mass - np.vdot(component, action @ component).real
                assert energy >= -1e-12
                eigenvalues, vectors = np.linalg.eigh(action)
                np.testing.assert_allclose(eigenvalues[-1], top_value, atol=2e-12)
                top = np.isclose(eigenvalues, top_value, atol=1e-11, rtol=0)
                assert np.sum(top) == mult
                if np.any(~top):
                    spectral_gap = np.min(-np.diff(b))
                    assert top_value - eigenvalues[~top][-1] >= spectral_gap - 2e-12
                    distance_squared = np.linalg.norm(vectors[:, ~top].conj().T @ component)**2
                    assert distance_squared <= energy / spectral_gap + 2e-12
                original += mass * (highest @ highest)
                radial += mass * np.linalg.norm(highest - b)**2
                directional += energy
            np.testing.assert_allclose(original - b @ b, radial + 2 * directional, atol=3e-12)
            np.testing.assert_allclose(scores @ scores, dimension * (b @ b), atol=3e-12)
            count += 1
    return count


def nuclear_norm(matrix):
    return np.sum(np.linalg.svd(matrix, compute_uv=False))


def check_coherent_kernels(rng):
    count = 0
    for dimension in (3, 4, 5):
        for _ in range(12):
            reference = tuple(int(value) for value in rng.integers(1, 60, dimension-1))
            residual = tuple(int(value) for value in rng.integers(0, 4, dimension-1))
            degrees = tuple(x + y for x, y in zip(reference, residual))
            radius = 0.7 / sqrt(sum(reference))
            flags = [expm(radius * skew_matrix(dimension, rng)) for _ in range(9)]
            actual = coherent_kernel(flags, degrees)
            coarse = coherent_kernel(flags, reference)
            fine = coherent_kernel(flags, residual)
            np.testing.assert_allclose(actual, coarse * fine, atol=2e-12)

            chart_bounds = []
            residual_overlap = np.ones(len(flags))
            for degree, increment in enumerate(residual, 1):
                wedges = [wedge_vector(unitary, degree) for unitary in flags]
                coords_squared = np.array([np.linalg.norm(wedge[1:] / wedge[0])**2
                                           for wedge in wedges])
                np.testing.assert_allclose(np.abs(np.array(wedges)[:, 0]),
                                           1 / np.sqrt(1 + coords_squared), atol=2e-13)
                residual_overlap *= (1 + coords_squared)**(-increment / 2)
                chart_bounds.append(float(max(coords_squared)))
            assert max(chart_bounds) < 1
            norm_bound = prod(((1 + s)/(1 - s))**h
                              for h, s in zip(reference, chart_bounds))
            probe = rng.normal(size=coarse.shape) + 1j*rng.normal(size=coarse.shape)
            assert nuclear_norm(probe / coarse) <= norm_bound * nuclear_norm(probe) + 1e-11
            distance_squared = 2 * (1 - residual_overlap)
            assert np.all(distance_squared <= sum(h*s for h, s in zip(residual, chart_bounds))
                          + 1e-13)

            # Compare the multiplicative kernel to a direct exterior tensor state.
            small = tuple(int(value) for value in rng.integers(0, 2, dimension-1))
            states = np.column_stack([coherent_state(flag, small) for flag in flags])
            np.testing.assert_allclose(states.conj().T @ states,
                                       coherent_kernel(flags, small), atol=2e-12)
            count += 1
    return count


def print_example(dimension, n):
    mass = 0
    for shape in partitions(n, dimension, n):
        gaps = simple_gaps(shape)
        if 16 * min(gaps)**2 >= n and max(gaps)**2 <= 9 * n:
            degree, mult = schur_sizes(shape)
            mass += degree * mult
    print(f"d={dimension}, n={n}: regular Schur mass {mass / (dimension**n):.9f} "
          "for all gaps in [sqrt(n)/4, 3sqrt(n)].")


def qutrit_certificate():
    """Re-evaluate the explicit regular qutrit cap example in exact rationals."""
    degree, _ = schur_sizes((200, 100, 0))
    assert degree == 101**3
    root_gaps = (100, 100)
    ratio = Fraction(min(root_gaps), sum(root_gaps) * 2)
    assert ratio == Fraction(1, 4)

    # For the symmetric cap, integrate the Haar conditional probability given
    # the first column's squared coordinates. Its lower bound is exact.
    nodes, weights = np.polynomial.legendre.leggauss(24)
    results = []
    for denominator, second_width, symmetric in (
        (80, 4, False), (80, 2, False), (76, 1, True),
    ):
        s = Fraction(1, denominator)
        probability_lower = 2 * s**3 / 3 if symmetric else s**3
        y = (nodes + 1) * float(s) / 2
        probability_integral = float(s) * np.dot(
            weights, (float(s) - y) * (second_width * float(s) - y) / (1 - y)
        )
        assert probability_integral >= float(probability_lower)
        inverse = prod((1 - 2 * width * s)**(-gap)
                      for width, gap in zip((1, second_width), root_gaps))
        assert probability_lower * degree > 1
        excess = ratio * (1 - 1 / (probability_lower * degree))**2 / (2 * inverse**2)
        results.append((denominator, second_width, float(probability_lower), float(excess)))
    return results


def main():
    rng = np.random.default_rng(52028)
    print(f"{check_schur_law()} exact Schur normalization and Casimir checks passed.")
    print(f"{check_dense_irrep(rng)} dense Cartan dimension, "
          "coherent moment, and directional spectral-gap checks passed.")
    print(f"{check_coherent_kernels(rng)} exterior Gram, residual substitution, "
          "and inverse Schur multiplier checks passed.")
    print(f"{check_mixed_moments(rng)} dense mixed-sector excess and "
          "top-space projection checks passed.")
    for dimension in (3, 4):
        for copies in (32, 64, 128):
            print_example(dimension, copies)
    for denominator, width, mass, excess in qutrit_certificate():
        print(f"Qutrit gaps (100,100), cap widths (1,{width})/{denominator}: "
              f"Haar probability >= {mass:.9g}, relative excess >= {excess:.10g}.")


if __name__ == "__main__":
    main()
