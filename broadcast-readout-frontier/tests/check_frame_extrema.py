"""Model checks for the design extrema, odd frames, and arithmetic bounds."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import gcd

import numpy as np

from check_weighted_readout import (
    check,
    endpoint_loss,
    fourier_frame,
    predictable_loss,
)


def bloch_frame(vectors):
    """Return an isometry from normalized Bloch directions of sum zero."""
    dimension = len(vectors)
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    projectors = (np.eye(2) + np.einsum("ij,jkl->ikl", vectors, pauli)) / 2
    rows = np.sqrt(2 / dimension) * np.linalg.eigh(projectors)[1][:, :, -1]
    np.testing.assert_allclose(rows.conj().T @ rows, np.eye(2), atol=1e-12)
    return rows


def compression_spectrum(frame):
    dimension, rank = frame.shape
    projection = frame @ frame.conj().T
    return np.linalg.eigvalsh(dimension / rank * np.abs(projection)**2)


def arithmetic_examples():
    counts = 0
    for dimension in range(3, 26):
        for rank in range(2, dimension + 1):
            divisor = gcd(dimension, rank)
            block = fourier_frame(dimension // divisor, np.arange(rank // divisor))
            frame = np.kron(np.eye(divisor), block)
            spectrum = compression_spectrum(frame)
            remainder = dimension % rank
            spectral_bound = remainder * (rank - remainder) / dimension
            assert np.sum(spectrum * (1 - spectrum)) + 1e-12 >= spectral_bound
            survival = dimension / (dimension + rank**2)
            alpha = survival * rank
            expected = alpha**2 * (rank - divisor) / (2 * dimension * rank)
            np.testing.assert_allclose(
                endpoint_loss(dimension, rank, survival, spectrum), expected, atol=1e-12
            )
            counts += 1
    return counts


def odd_examples():
    rng = np.random.default_rng(83122)
    compared = 0
    triangle = np.array([[1, 0, 0], [-.5, np.sqrt(3) / 2, 0], [-.5, -np.sqrt(3) / 2, 0]])
    for dimension in range(3, 28, 2):
        x = -1 / (dimension - 1)
        z = np.sqrt(1 - x**2)
        extremizer = np.array([[1, 0, 0]] + [[x, 0, z], [x, 0, -z]] * ((dimension - 1) // 2))
        spectrum = compression_spectrum(bloch_frame(extremizer))
        expected = [1 / (dimension - 1), (dimension - 2) / (dimension - 1), 1]
        np.testing.assert_allclose(spectrum, [0] * (dimension - 3) + expected, atol=1e-12)
        for _ in range(12):
            extras = rng.normal(size=((dimension - 3) // 2, 3))
            extras /= np.linalg.norm(extras, axis=1)[:, None]
            alternate = compression_spectrum(bloch_frame(np.vstack((triangle, extras, -extras))))
            for survival, weights in [(.23, (.32, .68)), (.78, (.99, .01))]:
                attainable = predictable_loss(dimension, 2, survival, spectrum, weights)
                loss = predictable_loss(dimension, 2, survival, alternate, weights)
                assert attainable <= loss + 1e-12
                compared += 1
        if dimension <= 9:
            check(bloch_frame(extremizer), .75, [(.2, .8), (.9, .1)])
    return compared


def design_examples():
    tetrahedron = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)
    octahedron = np.vstack((np.eye(3), -np.eye(3)))
    for label, vectors, zeros in [("tetrahedron", tetrahedron, 0), ("octahedron", octahedron, 2)]:
        frame = bloch_frame(vectors)
        dimension = len(vectors)
        spectrum = compression_spectrum(frame)
        np.testing.assert_allclose(spectrum, [0] * zeros + [1 / 3] * 3 + [1], atol=1e-12)
        check(frame, .75, [(.5, .5), (.8, .2)])
        weighted = predictable_loss(dimension, 2, .75, spectrum, (.5, .5))
        endpoint = endpoint_loss(dimension, 2, .75, spectrum)
        print(f"{label.capitalize()}: equal-weight loss {weighted:.9f}, full-coherence endpoint loss {endpoint:.9f}")


def rotating_endpoint():
    for angle in (0, .001, .01, .1):
        c, s = np.cos(angle), np.sin(angle)
        frame = np.array([[1, 0], [0, 1], [c, s], [-s, c]]) / np.sqrt(2)
        loss = check(frame, .5, [(.5, .5)])[2]
        expected = 0 if angle == 0 else 1 / 16
        np.testing.assert_allclose(loss, expected, atol=1e-10)
    print("Four rotated-frame readouts checked across the endpoint discontinuity")


def main():
    print(f"{arithmetic_examples()} Fourier block examples reached the exact gcd endpoint bound")
    print(f"{odd_examples()} balanced-frame samples checked against the sharp rank-two minimum")
    design_examples()
    rotating_endpoint()


if __name__ == "__main__":
    main()
