"""Check three-score coarse characteristic functions and adaptive pointer bounds."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from itertools import combinations
from math import pi, sqrt

import numpy as np
from numpy.polynomial.hermite import hermgauss


PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
INDICES = tuple(combinations(range(3), 2))


def collective(local, copies):
    dimension = len(local)
    return sum(
        np.kron(np.kron(np.eye(dimension**j), local), np.eye(dimension**(copies-1-j)))
        for j in range(copies)
    )


def trace(matrix):
    return np.trace(matrix) / len(matrix)


def square_norm(matrix):
    return trace(matrix.conj().T @ matrix).real


def commutators(scores):
    return [-1j * (scores[i] @ scores[j] - scores[j] @ scores[i]) for i, j in INDICES]


def spectral_filter(operator, variance):
    values, vectors = np.linalg.eigh(operator)
    gaps = values[:, None] - values[None, :]
    factor = np.exp(-gaps**2 / (8 * variance))
    return vectors, factor


def dephase(matrix, vectors, factor):
    in_basis = vectors.conj().T @ matrix @ vectors
    return vectors @ (factor * in_basis) @ vectors.conj().T


def joint_characteristic(coarse_scores, scale, argument):
    transformed = np.eye(len(coarse_scores[0]), dtype=complex)
    for operator, frequency in zip(reversed(coarse_scores), reversed(argument)):
        values, vectors = np.linalg.eigh(operator)
        gaps = values[:, None] - values[None, :]
        transfer = np.exp(-gaps**2 / (8 * scale**2))
        transfer = transfer * np.exp(1j * frequency * (values[:, None] + values[None, :]) / 2)
        transfer *= np.exp(-scale**2 * frequency**2 / 2)
        transformed = dephase(transformed, vectors, transfer)
    return trace(transformed)


def skew_rotation(coordinates):
    axis = np.array([-coordinates[2], coordinates[1], -coordinates[0]])
    magnitude = np.linalg.norm(axis)
    if magnitude == 0:
        return np.eye(3), 0.
    axis /= magnitude
    perpendicular = np.eye(3)[np.argmin(abs(axis))]
    perpendicular -= np.dot(axis, perpendicular) * axis
    perpendicular /= np.linalg.norm(perpendicular)
    other = np.cross(perpendicular, axis)
    return np.vstack((perpendicular, other, axis)), magnitude


def adaptive_moments(q, scores, coords, floor, copies):
    """Integrate the second-stage pointer error using exact Gaussian moments."""
    rotation, magnitude = skew_rotation(coords)
    rotated = rotation @ scores.reshape(3, -1)
    rotated = rotated.reshape(scores.shape)
    variances = sqrt(copies) * np.array([max(floor, magnitude / 2), floor, floor])
    channels = [spectral_filter(operator, variance)
                for operator, variance in zip(rotated, variances)]
    input_density = q @ q.conj().T
    errors = np.zeros(3)
    coarse = np.zeros(3)
    previous_meter_errors = np.zeros((3, 3))
    for index, (operator, variance) in enumerate(zip(rotated, variances)):
        density = input_density
        mixed = q @ operator @ q.conj().T
        coarse[index] = square_norm(operator @ q - q @ operator)
        for earlier, channel in enumerate(channels[:index]):
            transformed = dephase(operator, *channel)
            noise = dephase(operator @ operator, *channel) + operator @ operator
            noise -= operator @ transformed + transformed @ operator
            previous_meter_errors[index, earlier] = trace(noise @ density).real
            density = dephase(density, *channel)
            mixed = dephase(mixed, *channel)
        errors[index] = variance + trace(operator @ operator @ density).real
        errors[index] += square_norm(q @ operator) - 2 * trace(operator @ mixed).real
    return errors, variances, coarse, previous_meter_errors


def quadrature(scores, copies, epsilon, floor, argument, order):
    ket_dimension = len(scores[0])**copies
    totals = np.array([collective(operator, copies) for operator in scores])
    coarse_scores = [operator / sqrt(copies) for operator in commutators(totals)]
    spectral = [np.linalg.eigh(operator) for operator in coarse_scores]
    nodes, weights = hermgauss(order)
    weights = weights / sqrt(pi)
    characteristic = 0j
    moments = np.zeros(3)
    error = np.zeros(3)
    variance = np.zeros(3)
    coarse_error = np.zeros(3)
    previous_error = np.zeros((3, 3))
    ensemble = np.zeros((ket_dimension, ket_dimension), dtype=complex)
    mean_radius = 0.

    def visit(q, coordinates, mass):
        nonlocal characteristic, mean_radius
        index = len(coordinates)
        if index == len(spectral):
            coords = np.array(coordinates)
            characteristic += mass * np.exp(1j * np.dot(argument, coords))
            mean_radius += mass * np.linalg.norm(coords)
            ensemble[:] += mass * (q @ q.conj().T)
            for score_index, operator in enumerate(coarse_scores):
                moments[score_index] += mass * square_norm(operator @ q - coords[score_index] * q)
            e, imprecision, coarse, preceding = adaptive_moments(q, totals, coords, floor, copies)
            error[:] += mass * e
            variance[:] += mass * imprecision
            coarse_error[:] += mass * coarse
            previous_error[:] += mass * preceding
            return

        values, vectors = spectral[index]
        in_basis = vectors.conj().T @ q
        probabilities = np.sum(abs(in_basis)**2, axis=1) / ket_dimension
        splits = np.flatnonzero(np.diff(values) > 1e-10) + 1
        centers = [part[0] for part in np.split(values, splits)]
        masses = [sum(part) for part in np.split(probabilities, splits)]
        for center, probability in zip(centers, masses):
            for node, weight in zip(nodes, weights):
                value = center + sqrt(2) * epsilon * node
                exponent = -(values - value)**2 / (4 * epsilon**2)
                exponent -= np.max(exponent)
                next_q = (vectors * np.exp(exponent)) @ in_basis
                next_q /= sqrt(square_norm(next_q))
                visit(next_q, coordinates + (value,), mass * probability * weight)

    visit(np.eye(ket_dimension), (), 1.)
    characteristic_formula = joint_characteristic(coarse_scores, epsilon, argument)
    np.testing.assert_allclose(characteristic, characteristic_formula, atol=2e-5)
    np.testing.assert_allclose(ensemble, np.eye(ket_dimension), atol=1e-4)
    for index, operator in enumerate(coarse_scores):
        bound = epsilon + sum(
            sqrt(square_norm(operator @ later - later @ operator)) / (2 * epsilon)
            for later in coarse_scores[index+1:]
        )
        displaced = operator
        for later in coarse_scores[index+1:]:
            displaced = dephase(displaced, *spectral_filter(later, epsilon**2))
        exact_moment = epsilon**2 + 2 * square_norm(operator) - 2 * trace(operator @ displaced).real
        assert sqrt(exact_moment) <= bound + 1e-10
        np.testing.assert_allclose(moments[index], exact_moment, rtol=.015, atol=1e-7)
    assert np.all(error >= 0)
    triangle = np.sqrt(variance) + np.sqrt(np.maximum(coarse_error, 0))
    triangle += np.sum(np.sqrt(np.maximum(previous_error, 0)), axis=1)
    assert np.all(np.sqrt(error) <= triangle + 1e-8)
    # The instrument contribution for the protected score includes zero
    # previous-meter errors for its first member.
    assert np.all(previous_error[0] == 0.)
    return mean_radius, np.sum(error), abs(characteristic_formula-characteristic)


def tensor_characteristic_check(scores):
    comms = commutators(scores)
    t = np.array([.18, -.31, .14])
    summed = sum(t_i * c for t_i, c in zip(t, comms))
    expected = np.exp(-square_norm(summed) / 2)
    deviations = []
    for copies in (10, 100, 10_000):
        approx = np.eye(len(scores[0]), dtype=complex)
        for c, t_i in zip(reversed(comms), reversed(t)):
            values, vectors = np.linalg.eigh(c)
            unitary = (vectors * np.exp(1j * t_i * values / (2 * sqrt(copies)))) @ vectors.conj().T
            approx = unitary @ approx @ unitary
        deviations.append(abs(trace(approx)**copies - expected))
    assert deviations[-1] <= max(1e-6, deviations[0] / 500)
    print(f"Tensor characteristic check: Gaussian value {expected:.8f}, "
          f"error at n=10000 {deviations[-1]:.2e}.")


def main():
    models = [
        (PAULI, 1, 1.2, .65),
        (np.array([.7, 1.08, .91])[:, None, None] * PAULI, 2, 1.8, .73),
    ]
    argument = np.array([.23, -.29, .13])
    for scores, copies, epsilon, floor in models:
        mean_radius, pointer, residual = quadrature(scores, copies, epsilon, floor, argument, order=10)
        print(f"{copies} copies: mean measured skew radius {mean_radius:.6f}, "
              f"adaptive pointer error bound {pointer:.6f}, "
              f"characteristic residual {residual:.2e}.")
    tensor_characteristic_check(models[1][0])


if __name__ == "__main__":
    main()
