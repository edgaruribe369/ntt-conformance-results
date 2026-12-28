"""Check unflagged depolarizing reference optimizers by direct matrix metrics."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import math
import numpy as np


def output_tangent(frame, spectrum, survival, population, coherence):
    """Compute the center and tangent by applying the channel maps on both legs."""
    dimension, rank = frame.shape
    probe = (frame * np.sqrt(spectrum)).reshape(-1)
    projector = np.outer(probe, probe.conjugate())
    shaped = projector.reshape(dimension, rank, dimension, rank)
    marginal = np.trace(shaped, axis1=0, axis2=2)
    dephased = shaped * np.eye(dimension)[:, None, :, None]
    input_base = np.einsum("ij,ab->iajb", np.eye(dimension) / dimension, marginal)
    tangent = population * (dephased - input_base) + coherence * (shaped - dephased)
    system_tangent = np.trace(tangent, axis1=1, axis2=3)
    noise_tangent = np.einsum("ij,ab->iajb", system_tangent, np.eye(rank) / rank)
    noisy_tangent = survival * tangent + (1 - survival) * noise_tangent
    center = survival * input_base + (1 - survival) * np.eye(dimension * rank).reshape(
        dimension, rank, dimension, rank
    ) / (dimension * rank)
    return center.reshape(dimension * rank, -1), noisy_tangent.reshape(dimension * rank, -1)


def metric_pair(center, tangent):
    """Evaluate SLD and BKM from the output eigenbasis."""
    spectrum, vectors = np.linalg.eigh(center)
    coordinates = vectors.conjugate().T @ tangent @ vectors
    spectrum = spectrum.clip(0)
    keep = spectrum > 1e-14
    values = spectrum[keep]
    squared = abs(coordinates[np.ix_(keep, keep)])**2
    sums = (values[:, None] + values[None, :]) / 2
    diffs = values[:, None] - values[None, :]
    bkm = np.divide(
        np.log(values[:, None]) - np.log(values[None, :]),
        diffs, out=1 / sums, where=abs(diffs) > 1e-13,
    )
    return np.array([(squared / sums).sum(), (squared * bkm).sum()])


def vertices(d, r, eta):
    """Return population and coherence information at the four optimizers."""
    effective = eta * eta
    return np.array([
        [d - 1, 0],
        [0, d - 1],
        [effective * (d - 1) + (1 - effective) * (d / r - 1),
         effective * d * (r - 1)],
        [effective * (r - 1),
         effective * r * (d - 1) + (1 - effective) * (d / r - 1)],
    ])


def main():
    rng = np.random.default_rng(8413)
    random_cases = 0
    endpoint_cases = 0
    error = 0.0
    for dimension in range(2, 10):
        rows = np.arange(dimension)
        for rank in range(1, dimension + 1):
            coordinate = np.eye(dimension)[:, :rank]
            fourier = np.exp(2j * np.pi * rows[:, None] * np.arange(rank)[None, :] /
                             dimension) / np.sqrt(dimension)
            pure = np.eye(rank)[0]
            flat = np.full(rank, 1 / rank)
            threshold = math.sqrt(dimension / (dimension + rank * (dimension - 1)))
            for eta in (0.0, 0.15, 0.35, threshold, 0.65, 0.85, 0.99, 1.0):
                vertex = vertices(dimension, rank, eta)
                for p, z in [(1, 0), (0, 1), (1, 1), (0.5, -1.2), (-1.7, 0.8)]:
                    predicted = vertex @ np.square([p, z])
                    for design, (frame, spectrum) in enumerate(
                        [(coordinate, pure), (fourier, pure),
                         (coordinate, flat), (fourier, flat)]
                    ):
                        actual = metric_pair(*output_tangent(frame, spectrum, eta, p, z))
                        assert np.max(abs(actual - predicted[design])) < 2e-10
                        endpoint_cases += 1
                    for concentration in (0.1, 0.4, 1, 8):
                        matrix = rng.normal(size=(dimension, rank)) + 1j * rng.normal(
                            size=(dimension, rank)
                        )
                        frame = np.linalg.qr(matrix)[0]
                        spectrum = rng.dirichlet(np.full(rank, concentration))
                        actual = metric_pair(*output_tangent(frame, spectrum, eta, p, z))
                        excess = np.max(actual) - np.max(predicted)
                        assert excess < 2e-8, (dimension, rank, eta, spectrum, p, z, excess)
                        error = max(error, excess)
                        random_cases += 1
    print(f"{random_cases} arbitrary unflagged probes checked against the exact SLD/BKM frontier.")
    print(f"{endpoint_cases} commuting witnesses reproduced. Maximum frontier excess {error:.3g}.")
    for eta in (0.60, 0.70):
        print(f"Qutrit rank 2 coherence at retention {eta:.2f}: "
              f"unflagged optimum {max(vertices(3, 2, eta)[:, 1]):.6g}; "
              f"flagged SLD optimum {max(vertices(3, 2, math.sqrt(eta))[:, 1]):.6g}.")


if __name__ == "__main__":
    main()
