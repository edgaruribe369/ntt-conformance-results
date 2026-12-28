"""Check spin Berezin multipliers and matrix-valued polynomial witnesses."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import comb, factorial, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_legendre, sph_harm_y


def spin_multiplier(power, degree):
    if degree > power:
        return 0.0
    return (factorial(power) * factorial(power + 1)
            / (factorial(power - degree) * factorial(power + degree + 1)))


def test_multipliers():
    total = 0
    for power in (1, 2, 4, 8, 12, 20, 40, 80):
        nodes, weights = leggauss(power + 3)
        kernel = (power + 1) * ((1 + nodes) / 2)**power
        for degree in range(power + 5):
            integrated = (weights * kernel) @ eval_legendre(degree, nodes) / 2
            np.testing.assert_allclose(integrated, spin_multiplier(power, degree), atol=2e-13)
            total += 1
    print(f"{total} spin Berezin multiplier and vanishing high-mode checks passed.")


def harmonic_table(max_degree, polar, azimuth):
    labels = [(ell, m) for ell in range(max_degree + 1) for m in range(-ell, ell + 1)]
    values = np.stack([sqrt(4 * pi) * sph_harm_y(ell, m, polar, azimuth) for ell, m in labels],
                      axis=-1)
    return labels, values


def sphere_quadrature(order):
    latitudes, weights = leggauss(order)
    azimuth = np.arange(2 * order + 1) * (2 * pi / (2 * order + 1))
    coordinates = np.meshgrid(np.arccos(latitudes), azimuth, indexing="ij")
    normalized = np.broadcast_to(weights[:, None] / (2 * len(azimuth)), coordinates[0].shape)
    return coordinates[0].ravel(), coordinates[1].ravel(), normalized.ravel()


def coherent_columns(power, polar, azimuth):
    occupations = np.arange(power + 1)
    coeffs = np.sqrt(np.array([comb(power, r) for r in occupations], dtype=float))
    z0 = np.cos(polar / 2)
    z1 = np.sin(polar / 2) * np.exp(1j * azimuth)
    return (coeffs[:, None] * z0[None, :]**(power - occupations[:, None])
            * z1[None, :]**occupations[:, None])


def test_witness(rng):
    count = 0
    for power, degree, refinement in ((8, 4, 1), (12, 5, 1), (17, 8, 2)):
        for multiplicity in (1, 2, 3):
            dimension = power + 1
            points = refinement * dimension * multiplicity
            theta = np.arccos(rng.uniform(-1, 1, points))
            azimuth = rng.uniform(0, 2 * pi, points)
            eta = rng.normal(size=(points, multiplicity)) + 1j * rng.normal(
                size=(points, multiplicity)
            )
            eta /= np.linalg.norm(eta, axis=1)[:, None]
            _, harmonics = harmonic_table(degree, theta, azimuth)
            polynomial_dimension = (degree + 1)**2
            assert polynomial_dimension >= 2 * refinement * dimension
            evaluation = (harmonics[:, :, None] * eta.conj()[:, None, :]).reshape(points, -1)
            _, singular, vh = np.linalg.svd(evaluation, full_matrices=True)
            rank = np.count_nonzero(singular > 1e-11)
            null = vh[rank:].conj().T
            assert null.shape[1] >= polynomial_dimension * multiplicity / 2
            np.testing.assert_allclose(evaluation @ null, 0, atol=2e-13)

            q_theta, q_azimuth, q_weights = sphere_quadrature(power + 2 * degree + 1)
            _, y_q = harmonic_table(degree, q_theta, q_azimuth)
            f_q = np.einsum("qh,hmk->qmk", y_q, null.reshape(polynomial_dimension, multiplicity, -1))
            a_q = f_q @ np.swapaxes(f_q.conj(), -1, -2)
            assert np.max(np.linalg.eigvalsh(a_q)) <= polynomial_dimension + 1e-10
            np.testing.assert_allclose(
                q_weights @ np.trace(a_q, axis1=1, axis2=2), null.shape[1], atol=3e-11
            )

            # The inverse lift is ill-conditioned near its highest degree.
            # Check a small power/degree combination where it is resolvable.
            if power == 8:
                labels, y_high = harmonic_table(2 * degree, q_theta, q_azimuth)
                coefficients = np.einsum("qh,q,qij->hij", y_high.conj(), q_weights, a_q)
                eigenvalues = np.array([spin_multiplier(power, ell) for ell, _ in labels])
                inverse_a_q = np.einsum(
                    "qh,hij->qij", y_high, coefficients / eigenvalues[:, None, None]
                )
                coherent_q = coherent_columns(power, q_theta, q_azimuth)
                lifted = dimension * np.einsum(
                    "aq,bq,qij,q->aibj", coherent_q, coherent_q.conj(), inverse_a_q, q_weights
                ).reshape(dimension * multiplicity, dimension * multiplicity)
                coherent_i = coherent_columns(power, theta, azimuth)
                product_i = np.einsum("ai,im->ami", coherent_i, eta).reshape(
                    dimension * multiplicity, points
                )
                witness_values = np.einsum("ki,kl,li->i", product_i.conj(), lifted, product_i)
                np.testing.assert_allclose(witness_values, 0, atol=2e-9)
                np.testing.assert_allclose(np.trace(lifted), dimension * null.shape[1], atol=2e-9)
                np.testing.assert_allclose(lifted, lifted.conj().T, atol=2e-9)
            count += 1
    print(f"{count} matrix-valued null polynomial checks, including 3 Berezin lifts, passed.")


if __name__ == "__main__":
    test_multipliers()
    test_witness(np.random.default_rng(28612))
