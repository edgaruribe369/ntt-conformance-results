"""Check the inverse-Berezin witness pulled back to a mixed-spin band."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import comb, pi, sqrt

import numpy as np

from check_berezin_witness import (
    coherent_columns, harmonic_table, sphere_quadrature, spin_multiplier,
)


def split_spin(reference, leftovers):
    """Embed the highest spin into the tensor product in occupation bases."""
    split = np.zeros((reference + 1, leftovers + 1, reference + leftovers + 1))
    for first in range(reference + 1):
        for last in range(leftovers + 1):
            split[first, last, first + last] = sqrt(
                comb(reference, first) * comb(leftovers, last)
                / comb(reference + leftovers, first + last)
            )
    return split


def build_band(reference, sectors):
    """Combine (tensor-leftover power, multiplicity) blocks into a band."""
    auxiliary = sum((remaining + 1) * copies for remaining, copies in sectors)
    dimension = sum((reference + remaining + 1) * copies for remaining, copies in sectors)
    embed = np.zeros((reference + 1, auxiliary, dimension))
    band_blocks = []
    first = last = 0
    for remaining, copies in sectors:
        for _ in range(copies):
            spin_out = slice(first, first + remaining + 1)
            spin_in = slice(last, last + reference + remaining + 1)
            embed[:, spin_out, spin_in] = split_spin(reference, remaining)
            band_blocks.append((remaining, spin_out, spin_in))
            first = spin_out.stop
            last = spin_in.stop
    matrix = embed.reshape((reference + 1) * auxiliary, dimension)
    np.testing.assert_allclose(matrix.conj().T @ matrix, np.eye(dimension), atol=3e-15)
    return matrix, auxiliary, dimension, band_blocks


def check_case(reference, sectors, degree, constraints, rng):
    embed, auxiliary, dimension, blocks = build_band(reference, sectors)
    theta = np.arccos(rng.uniform(-1, 1, constraints))
    phi = rng.uniform(0, 2*pi, constraints)
    mixing = rng.normal(size=(constraints, len(blocks))) + 1j*rng.normal(
        size=(constraints, len(blocks))
    )
    mixing /= np.linalg.norm(mixing, axis=1)[:, None]
    pooled = np.zeros((constraints, auxiliary), dtype=complex)
    coherent_top = np.zeros((constraints, dimension), dtype=complex)
    for index, (remaining, out_indices, in_indices) in enumerate(blocks):
        pooled[:, out_indices] = (coherent_columns(remaining, theta, phi)
                                  * mixing[:, index]).T
        coherent_top[:, in_indices] = (coherent_columns(reference + remaining, theta, phi)
                                       * mixing[:, index]).T
    reference_top = coherent_columns(reference, theta, phi)
    np.testing.assert_allclose(
        (embed @ coherent_top.T).T,
        np.einsum("an,nb->nab", reference_top, pooled).reshape(constraints, -1),
        atol=2e-13,
    )

    _, harmonics = harmonic_table(degree, theta, phi)
    s = (degree + 1)**2
    evaluation = (harmonics[:, :, None] * pooled.conj()[:, None, :]).reshape(constraints, -1)
    _, sing, vh = np.linalg.svd(evaluation, full_matrices=True)
    null = vh[np.count_nonzero(sing > 1e-11):].conj().T
    np.testing.assert_allclose(evaluation @ null, 0, atol=2e-13)
    q_theta, q_phi, weights = sphere_quadrature(reference + 2*degree + 2)
    _, low = harmonic_table(degree, q_theta, q_phi)
    values = np.einsum("qh,hmk->qmk", low, null.reshape(s, auxiliary, -1))
    q_matrices = values @ np.swapaxes(values.conj(), -1, -2)
    assert np.max(np.linalg.eigvalsh(q_matrices)) <= s + 1e-11
    labels, high = harmonic_table(2*degree, q_theta, q_phi)
    coeff = np.einsum("qh,q,qij->hij", high.conj(), weights, q_matrices)
    factors = np.array([spin_multiplier(reference, rank) for rank, _ in labels])
    symbols = np.einsum("qh,hij->qij", high, coeff / factors[:, None, None])
    states = coherent_columns(reference, q_theta, q_phi)
    full = (reference+1)/s * np.einsum(
        "aq,bq,qij,q->aibj", states, states.conj(), symbols, weights
    ).reshape((reference + 1) * auxiliary, -1)
    local = embed.conj().T @ full @ embed
    np.testing.assert_allclose(
        np.einsum("ni,ij,nj->n", coherent_top.conj(), local, coherent_top), 0, atol=2e-9
    )
    exact_trace = 0
    for remaining, indices, _ in blocks:
        residual_coherent = coherent_columns(remaining, q_theta, q_phi)
        exact_trace += (reference + remaining + 1)/s * np.einsum(
            "aq,qab,bq,q->", residual_coherent.conj(), q_matrices[:, indices, indices],
            residual_coherent, weights,
        )
    np.testing.assert_allclose(np.trace(local), exact_trace, atol=2e-9)
    max_spin_dim = max(reference + remaining + 1 for remaining, _ in sectors)
    assert np.trace(local).real >= dimension - constraints * max_spin_dim / s - 2e-9
    ratio = np.trace(local).real / dimension
    print(f"2j0={reference}, band dimension {dimension}, constraints {constraints}: "
          f"normalized witness trace {ratio:.8f}.")


if __name__ == "__main__":
    rng = np.random.default_rng(51952)
    check_case(6, ((0, 1), (2, 1)), 2, 4, rng)
    check_case(8, ((0, 1), (2, 2)), 3, 10, rng)
    check_case(10, ((0, 2), (2, 1), (4, 1)), 3, 12, rng)
    print("3 mixed-band witness isometry, vanishing-symbol and trace checks passed.")
