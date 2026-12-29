# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Edgar Uribe

"""Validate weighted soft endpoint scores for Pauli paths of length 2p."""

import itertools
import math
import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss


def pauli_bracket(left, right, qubits):
    """Return the sign and label of [P_left,P_right]/(2i)."""
    phase = 0
    for position in range(qubits):
        a = (left >> (2 * position)) & 3
        b = (right >> (2 * position)) & 3
        if a and b and a != b:
            phase += 1 if (a, b) in ((1, 2), (2, 3), (3, 1)) else -1
    return (0, 1, 0, -1)[phase % 4], left ^ right


def path_labels(qubits):
    labels = [1, 3]
    for position in range(1, qubits):
        labels.extend([5 << (2 * (position - 1)), 3 << (2 * position)])
    return labels


def beta_rule(order, alpha, beta):
    nodes, weights = leggauss(order)
    nodes = (1 + nodes) / 2
    normalizer = math.exp(
        math.lgamma(alpha + beta) - math.lgamma(alpha) - math.lgamma(beta)
    )
    return nodes, weights * normalizer * nodes ** (alpha - 1) * (1 - nodes) ** (beta - 1) / 2


def tilted_sqrt_det(qubits, order=48):
    """Return E[sqrt(det(S))] under the H-normalized tilt and bracket factor one."""
    if qubits < 3:
        raise ValueError("The shared sector is untilted only for three or more qubits")
    dimension = 4 ** (qubits - 1)
    r, wr = beta_rule(order, dimension, dimension / 2)
    u, wu = beta_rule(order, dimension / 2, dimension / 2)
    v, wv = beta_rule(order, dimension / 4, dimension / 4)
    r = r[:, None, None]
    u = u[None, :, None]
    v = v[None, None, :]
    shared = 1 - r
    determinant = (r * u + shared) * (r * (1 - u) + shared)
    determinant = determinant - shared**2 * (2 * v - 1)**2
    return 3 * dimension * np.einsum("i,j,k,ijk", wr, wu, wv, np.sqrt(determinant))


class PauliPathTests(unittest.TestCase):
    def test_weighted_coefficient_from_direct_svd(self):
        rng = np.random.default_rng(203107)
        for qubits in (2, 3, 4):
            for commutator_scale in (1, 2):
                with self.subTest(qubits=qubits, scale=commutator_scale):
                    labels = path_labels(qubits)
                    omitted = sorted(set(range(1, 4**qubits)) - set(labels))
                    size = len(labels)
                    odd = [labels[i] ^ labels[i + 1] for i in range(0, size - 1, 2)]
                    even = [labels[i] ^ labels[i + 1] for i in range(1, size - 1, 2)]
                    self.assertEqual(len(set(odd + even)), 2 * qubits - 1)
                    g = rng.normal(size=4**qubits)
                    g[odd] = 0
                    g[even] = np.linspace(0.8, 1.4, qubits - 1)

                    def covariance(rows, columns):
                        bracket = [[pauli_bracket(a, b, qubits) for b in columns] for a in rows]
                        signs, noise = np.asarray(bracket).transpose(2, 0, 1)
                        return commutator_scale * signs * g[noise]

                    K = covariance(labels, labels)
                    L = covariance(labels, omitted)
                    expected_K = np.zeros_like(K)
                    for edge in range(1, size - 1, 2):
                        expected_K[edge, edge + 1] = K[edge, edge + 1]
                        expected_K[edge + 1, edge] = -K[edge, edge + 1]
                    np.testing.assert_allclose(K, expected_K)

                    endpoint_frame = np.eye(size)[:, [0, -1]]
                    X = rng.normal(size=(size, size))
                    eigenvalues, eigenvectors = np.linalg.eigh(X.T @ X + np.eye(size))
                    B = (eigenvectors * np.sqrt(eigenvalues)) @ eigenvectors.T
                    W = B @ B
                    R = endpoint_frame.T @ np.linalg.solve(W, endpoint_frame)
                    self.assertGreater(abs(R[0, 1]), 1e-5)
                    S = endpoint_frame.T @ L @ L.T @ endpoint_frame
                    H = commutator_scale ** (qubits - 1) * np.prod(abs(g[even]))

                    singular_vectors, values, _ = np.linalg.svd(B @ K @ B)
                    self.assertLess(max(values[-2:]), 1e-12)
                    H_weighted = np.prod(values[:-2:2])
                    F_weighted = singular_vectors[:, -2:].T @ B @ L
                    cost_direct = H_weighted * np.linalg.norm(F_weighted, ord="nuc") ** 2
                    cost_direct /= np.linalg.det(B)
                    cost_predicted = H * (
                        np.sqrt(np.linalg.det(R)) * np.trace(np.linalg.solve(R, S))
                        + 2 * np.sqrt(np.linalg.det(S))
                    )
                    np.testing.assert_allclose(cost_direct, cost_predicted, rtol=1e-12)

    def test_endpoint_moments_and_shared_involution_exactly(self):
        for qubits in (2, 3, 4, 5):
            with self.subTest(qubits=qubits):
                labels = path_labels(qubits)
                a, b = labels[0], labels[-1]
                odd = {labels[i] ^ labels[i + 1] for i in range(0, len(labels) - 1, 2)}
                even = {labels[i] ^ labels[i + 1] for i in range(1, len(labels) - 1, 2)}
                domains = []
                for endpoint in (a, b):
                    domain = {}
                    for score in set(range(1, 4**qubits)) - set(labels):
                        sign, noise = pauli_bracket(endpoint, score, qubits)
                        if sign:
                            domain[score] = (sign, noise)
                    noise_labels = {noise for sign, noise in domain.values()}
                    self.assertEqual(len(noise_labels - odd), 2 ** (2 * qubits - 1) - 1)
                    self.assertEqual(len(noise_labels & even), 1)
                    domains.append(domain)
                shared_scores = domains[0].keys() & domains[1].keys()
                terms = {}
                for score in shared_scores:
                    sign_a, noise_a = domains[0][score]
                    sign_b, noise_b = domains[1][score]
                    self.assertNotEqual(noise_a, noise_b)
                    terms[noise_a, noise_b] = sign_a * sign_b
                if qubits >= 3:
                    dimension = 4 ** (qubits - 1)
                    self.assertEqual(len(terms), dimension)
                    for (noise_a, noise_b), sign in terms.items():
                        self.assertNotIn(noise_a, odd | even)
                        self.assertEqual(terms[noise_b, noise_a], sign)

    def test_quadrature_converges(self):
        value = tilted_sqrt_det(3, order=48)
        np.testing.assert_allclose(tilted_sqrt_det(3, order=32), value, rtol=1e-12)
        np.testing.assert_allclose(tilted_sqrt_det(3, order=64), value, rtol=1e-12)
        self.assertGreater(value, 30)
        self.assertLess(value, 32)

    def test_two_qubit_moving_kernel_moments(self):
        labels = (1, 2, 4, 5, 6, 8)
        omitted = tuple(sorted(set(range(1, 16)) - set(labels)))
        active_gaussians = (1, 2, 4, 5, 6, 8, 9, 10, 11, 15)

        def covariance(rows, columns, g):
            return np.array([
                [sign * g[index] for sign, index in (pauli_bracket(a, b, 2) for b in columns)]
                for a in rows
            ], dtype=int)

        for face_sign, (h, j), g3 in itertools.product(
            (-1, 1), ((0, 1), (1, 0), (1, 1), (2, -1), (3, 4)), (-3, 1)
        ):
            with self.subTest(face_sign=face_sign, h=h, j=j, g3=g3):
                r_squared = h * h + j * j
                g = np.zeros(16, dtype=int)
                g[3], g[7], g[13], g[14] = g3, face_sign * g3, h, j
                K = covariance(labels, labels, g)
                U_raw = np.array([[0, 0, 1, 0, 0, 0], [
                    face_sign * j, -face_sign * h, 0, -j, h, 0
                ]]).T
                np.testing.assert_array_equal(K @ U_raw, np.zeros((6, 2)))

                hard_product_squared = 0
                for a, b, c, d in itertools.combinations(range(6), 4):
                    minor_pfaffian = K[a, b] * K[c, d] - K[a, c] * K[b, d] + K[a, d] * K[b, c]
                    hard_product_squared += minor_pfaffian**2
                self.assertEqual(hard_product_squared, 2 * g3**2 * r_squared)

                constant = U_raw.T @ covariance(labels, omitted, g)
                moment = constant @ constant.T
                for gaussian_index in active_gaussians:
                    direction = np.eye(16, dtype=int)[gaussian_index]
                    linear_term = U_raw.T @ covariance(labels, omitted, direction)
                    moment += linear_term @ linear_term.T
                np.testing.assert_array_equal(moment, [
                    [r_squared + 5, 0], [0, r_squared * (r_squared + 9)]
                ])

    def test_two_qubit_optimal_weight_against_direct_svd(self):
        rng = np.random.default_rng(1502)
        labels = (1, 2, 4, 5, 6, 8)
        omitted = tuple(sorted(set(range(1, 16)) - set(labels)))
        B = np.diag([1, 1, np.sqrt(3) / 2, 1, 1, 1])
        for face_sign in (-1, 1):
            g = rng.normal(size=16)
            g[7], g[12] = face_sign * g[3], 0
            h, j = g[13:15]
            r_squared = h * h + j * j
            frame = np.array([[0, 0, 1, 0, 0, 0], [
                face_sign * j, -face_sign * h, 0, -j, h, 0
            ]]).T
            frame[:, 1] /= np.sqrt(2 * r_squared)

            def covariance(rows, columns):
                return np.array([
                    [sign * g[index] for sign, index in (pauli_bracket(a, b, 2) for b in columns)]
                    for a in rows
                ])

            K = covariance(labels, labels)
            L = covariance(labels, omitted)
            singular_vectors, values, _ = np.linalg.svd(B @ K @ B)
            np.testing.assert_allclose(values[-2:], 0, atol=1e-12)
            direct = np.prod(values[:4:2]) * np.linalg.norm(
                singular_vectors[:, -2:].T @ B @ L, ord="nuc"
            ) ** 2 / np.linalg.det(B)
            F = frame.T @ L
            S = F @ F.T
            H = abs(g[3]) * np.sqrt(2 * r_squared)
            expected = H * (
                np.sqrt(3 / 4) * S[0, 0]
                + np.sqrt(4 / 3) * S[1, 1]
                + 2 * np.sqrt(np.linalg.det(S))
            )
            np.testing.assert_allclose(direct, expected, rtol=1e-12)


if __name__ == "__main__":
    n = 3
    moment = tilted_sqrt_det(n)
    tilted_mean_H = math.sqrt(2 / math.pi) ** (n - 1)
    phi = (2 * math.pi) ** -0.5
    factor = phi**n / (2 * math.factorial(n))
    unweighted = factor * tilted_mean_H * (4**n + 2 * moment)
    weighted = factor * tilted_mean_H * (2.5 * 2 ** (2 * n - 1) + 2 * moment)
    print(f"p=3: tilted E[sqrt(det(S))] = {moment:.12f}")
    print(f"p=3: A(I) = {unweighted:.12f}")
    print(f"p=3: A(R eigenvalues 1,4) = {weighted:.12f}")
    print(f"p=3: weighted/unweighted = {weighted / unweighted:.12f}", flush=True)
    unittest.main()
