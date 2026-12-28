"""Validate ancillary spectral layers and compression against dense readouts."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np


PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def readout(basis, spectrum):
    density = np.kron(np.eye(2) / 2, np.diag(spectrum))
    derivatives = np.array([np.kron(a / 2, np.diag(spectrum)) for a in PAULI])
    p = np.diag(basis.conj().T @ density @ basis).real
    grad = np.diagonal(basis.conj().T @ derivatives @ basis, axis1=-2, axis2=-1).real
    trace = np.sum(grad[:, p > 0]**2 / p[p > 0])
    return p, grad, trace


def check_readouts():
    rng = np.random.default_rng(17124)
    for dimension in (2, 3, 4, 5):
        for rank in range(1, dimension + 1):
            for _ in range(6):
                raw = rng.normal(size=(2 * dimension, 2 * dimension))
                raw = raw + 1j * rng.normal(size=raw.shape)
                basis = np.linalg.qr(raw)[0]
                values = np.sort(rng.uniform(0.1, 1, size=rank))[::-1]
                values /= values.sum()
                spectrum = np.pad(values, (0, dimension - rank))
                layer_weights = np.arange(1, rank + 1) * (values - np.r_[values[1:], 0])
                np.testing.assert_allclose(layer_weights.sum(), 1.0)
                mixed_p, mixed_grad, mixed_trace = readout(basis, spectrum)
                model_p = np.zeros_like(mixed_p)
                model_grad = np.zeros_like(mixed_grad)
                average_trace = 0.0
                for size, layer_weight in enumerate(layer_weights, 1):
                    flat = np.r_[np.ones(size) / size, np.zeros(dimension - size)]
                    p, grad, trace = readout(basis, flat)
                    model_p += layer_weight * p
                    model_grad += layer_weight * grad
                    average_trace += layer_weight * trace

                    support = [a * dimension + b for a in range(2) for b in range(size)]
                    compressed = basis[support]
                    np.testing.assert_allclose(
                        compressed @ compressed.conj().T, np.eye(2 * size), atol=1e-13
                    )
                    np.testing.assert_allclose(np.sum(abs(compressed)**2, axis=0)/(2*size), p)
                np.testing.assert_allclose(model_p, mixed_p, atol=1e-13)
                np.testing.assert_allclose(model_grad, mixed_grad, atol=1e-13)
                assert mixed_trace <= average_trace + 1e-13


if __name__ == "__main__":
    check_readouts()
    print("84 dense spectral-layer, support-compression, and Fisher convexity checks passed.")
