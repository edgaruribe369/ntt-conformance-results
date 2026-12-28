"""Numerically check the adaptive Gaussian measurement and Fourier identity."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import comb, pi, sqrt

import numpy as np
from numpy.polynomial.hermite import hermgauss


def copy_sum(operator, copies):
    dimension = len(operator)
    terms = []
    for index in range(copies):
        left = np.eye(dimension**index)
        right = np.eye(dimension**(copies-index-1))
        terms.append(np.kron(np.kron(left, operator), right))
    return sum(terms)


def norm_sq(matrix):
    return float(np.linalg.norm(matrix, "fro")**2)


def stable_filter(eigenvalues, estimate, variance):
    exponent = -(estimate - eigenvalues)**2 / (4 * variance)
    return np.exp(exponent - np.max(exponent))


def lower_bound(losses, a, b, c, copies):
    size = len(c)
    spectral_mean = np.mean(np.abs(np.linalg.eigvalsh(c)))
    scales = np.sqrt(np.array([norm_sq(a @ c - c @ a), norm_sq(b @ c - c @ b)]) / size)
    for width in (spectral_mean / 4, spectral_mean / 2, copies**(3/8)):
        correction = (pi / sqrt(8)) * scales / width
        roots = np.sqrt(np.maximum(losses, 0)) + correction
        assert 2 * np.prod(roots) + 1e-10 >= spectral_mean - width
        assert np.sum(roots**2) + 1e-10 >= spectral_mean - width


def adaptive_quadrature(first, second, copies, nu, height, coefficient, order):
    a = copy_sum(first, copies)
    b = copy_sum(second, copies)
    c = -1j * (a @ b - b @ a)
    size = len(a)
    c_values, c_basis = np.linalg.eigh(c)
    b_values, b_basis = np.linalg.eigh(b)
    a_values, a_basis = np.linalg.eigh(a)
    nodes, weights = hermgauss(order)
    weights /= sqrt(pi)
    information = np.zeros(2)
    errors = np.zeros(2)
    expected_time = 0.
    x_sq_over_time = 0.
    disturbance = 0.
    fourier = 0.

    for center in c_values:
        for node, weight in zip(nodes, weights / size):
            y = center + sqrt(2) * nu * node
            time = max(height, abs(y))
            variance = coefficient * time
            m = (c_basis * stable_filter(c_values, y, nu**2)) @ c_basis.conj().T
            base_norm = norm_sq(m)
            c_squared = norm_sq(c @ m) / base_norm
            expected_time += weight * time
            x_sq_over_time += weight * c_squared / time
            m_in_b = b_basis.conj().T @ m
            probabilities = np.sum(abs(m_in_b)**2, axis=1) / base_norm

            for k_node, k_weight in zip(nodes, weights):
                omega = k_node / sqrt(2 * variance)
                evolved = (b_basis * np.exp(-1j * omega * b_values)) @ m_in_b
                undo = (b_basis * np.exp(1j * omega * b_values)) @ b_basis.conj().T
                difference = undo @ (a @ evolved) - a @ m
                fourier += weight * k_weight * norm_sq(difference) / base_norm

            for b_center, b_probability in zip(b_values, probabilities):
                for z_node, z_weight in zip(nodes, weights):
                    z = b_center + sqrt(2 * variance) * z_node
                    detector = (b_basis * stable_filter(b_values, z, variance)) @ b_basis.conj().T
                    km = detector @ m
                    norm = norm_sq(km)
                    total_weight = weight * b_probability * z_weight
                    rows = a_basis.conj().T @ km
                    row_norms = np.sum(abs(rows)**2, axis=1)
                    score_a = np.sum(rows.conj() * (rows @ a), axis=1).real
                    score_b = np.sum(rows.conj() * (rows @ b), axis=1).real
                    scores = np.zeros((2, len(row_norms)))
                    np.divide([score_a, score_b], row_norms, out=scores, where=row_norms > 0)
                    information += total_weight * (scores**2 @ row_norms) / norm
                    error_a = norm_sq(a_values[:, None] * rows - rows @ a) / norm
                    error_b = norm_sq(z * km - km @ b) / norm
                    errors += total_weight * np.array([error_a, error_b])
                    disturbance += total_weight * norm_sq((a @ detector - detector @ a) @ m) / norm

    losses = np.array([norm_sq(a), norm_sq(b)]) / size - information
    d_a = sqrt(norm_sq(a @ c - c @ a) / size) / (2 * nu)
    d_b = sqrt(norm_sq(b @ c - c @ b) / size) / (2 * nu)
    rem = sqrt(3 * norm_sq(b @ c - c @ b) / size) / (8 * coefficient * height)
    bound_a = (sqrt(x_sq_over_time / (4 * coefficient)) + d_a + rem)**2
    bound_b = (sqrt(coefficient * expected_time) + d_b)**2
    assert np.all(losses <= errors + 1e-8)
    assert errors[0] <= bound_a + 1e-7 and errors[1] <= bound_b + 1e-7
    lower_bound(losses, a, b, c, copies)
    return losses, disturbance, fourier


def spectral_checks():
    for copies in (1, 2, 3, 12, 100, 1000):
        denominator = 2**copies
        mean_abs = sum(2 * abs(2*k-copies) * (comb(copies, k) / denominator)
                       for k in range(copies + 1))
        formula = 2 * copies * (comb(copies-1, (copies-1)//2) / (2**(copies-1)))
        np.testing.assert_allclose(mean_abs, formula, atol=1e-11)
    print("Six Pauli convolution checks matched the exact binomial formula.")
    print(f"At n=100, mean absolute collective commutator = {200*comb(99,49)/2**99:.8f}.")
    print(f"Pauli and qutrit leading coefficients: {2*sqrt(2/pi):.8f}, {sqrt(.0768/pi):.8f}.")


def main():
    pauli_x = np.array([[0, 1], [1, 0]], dtype=complex)
    pauli_z = np.diag([1., -1.])
    # Full qutrit scores that generate transitions across several gaps.
    qutrit_a = np.array([[.4, .6j, .3], [-.6j, -.3, .35], [.3, .35, -.1]])
    qutrit_b = np.diag([1.1, -.7, -.4])
    cases = [
        (pauli_x, pauli_z, 1, .8, 1.02, .4),
        (pauli_x, pauli_z, 2, 1.3, .86, .65),
        (pauli_x + .3 * pauli_z, pauli_z, 2, 1.1, 1.24, .9),
        (qutrit_a, qutrit_b, 1, .75, .69, .55),
        (qutrit_a, qutrit_b, 2, 1.3, 1.15, .85),
    ]
    for index, case in enumerate(cases, 1):
        losses, disturbance, fourier = adaptive_quadrature(*case, order=28)
        np.testing.assert_allclose(disturbance, fourier, rtol=7e-4, atol=3e-6)
        print(f"Adaptive case {index}: FI loss = ({losses[0]:.6f}, {losses[1]:.6f}); "
              f"Parseval difference = {abs(disturbance-fourier):.2g}.")
    spectral_checks()


if __name__ == "__main__":
    main()
