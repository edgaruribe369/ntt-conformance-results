"""Reproduce cap-averaged bounds for projective qubit readout."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import exp, log1p, sqrt

import numpy as np

from check_coherent_obstruction import coherent_basis_block, spin_blocks, spin_chart


def sector_bound(power, t):
    """Bound the mean length lost on one spin sector, for t < power."""
    if not 0 < t < power:
        raise ValueError("The cap radius must satisfy 0 < t < 2j.")
    fraction = t / (power + t)
    q_inverse = exp(power * (log1p(-t / power) - log1p(t / power)))
    return 0.5 * max(0, 1 - 1 / ((power + 1) * fraction))**2 * q_inverse**2


def test_caps(rng):
    directions = rng.normal(size=(80, 3))
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    centers = rng.normal(size=(36_000, 3))
    centers /= np.linalg.norm(centers, axis=1)[:, None]
    overlap = (1 + centers @ directions.T) / 2
    for power in (10, 32, 80):
        for t in (1.1, 1.5, 2.0):
            fraction = t / (power + t)
            np.testing.assert_allclose(
                np.mean(overlap >= 1 - fraction), fraction, atol=8e-4, rtol=0
            )

    for power in (10, 32, 80):
        for t in (1.1, 1.5, 2.0):
            z = sqrt(t / power) * rng.uniform(0, 1, 10) * np.exp(
                2j * np.pi * rng.uniform(0, 1, 10)
            )
            for h in (1, 2, 3):
                np.testing.assert_allclose(
                    spin_chart(power + 2*h, z),
                    spin_chart(power, z) * spin_chart(2*h, z), atol=2e-13
                )
                center = np.zeros(2*h + 1)
                center[0] = 1
                squared_distance = np.sum(
                    abs(coherent_basis_block(2*h, z) - center[:, None])**2, axis=0
                )
                assert np.max(squared_distance - 2*h*abs(z)**2) <= 2e-13
    print("9 Haar cap-area and 27 leftover-tensor replacement checks passed.")


def test_mixed_radial_centers(rng):
    count = 0
    for n in range(2, 7):
        ops, sectors = spin_blocks(n)
        dimension = 2**n
        sample = rng.normal(size=(dimension, dimension)) + 1j*rng.normal(
            size=(dimension, dimension)
        )
        basis, _ = np.linalg.qr(sample)
        means = np.array([np.einsum("ki,ki->i", basis.conj(), op @ basis).real
                          for op in ops])
        radii = np.linalg.norm(means, axis=0)
        directions = means / radii
        probabilities = np.array(
            [np.sum(abs(basis[indices])**2, axis=0) for _, _, indices in sectors]
        )
        spins = np.array([j for j, _, _ in sectors])
        decomposition = np.sum(probabilities * (spins[:, None] - radii)**2, axis=0)
        radial_gap = np.zeros(dimension)
        for position, (j, _, indices) in enumerate(sectors):
            spin_means = np.array([
                np.einsum("ki,ki->i", basis[indices].conj(),
                          op[indices, indices] @ basis[indices]).real
                for op in ops
            ])
            radial_gap += probabilities[position]*j - np.sum(
                directions * spin_means, axis=0
            )
        excess = spins**2 @ probabilities - radii**2
        np.testing.assert_allclose(excess, decomposition + 2*radii*radial_gap, atol=2e-13)
        assert np.min(radial_gap) >= -2e-13
        count += dimension
    print(f"{count} mixed-spin loss decompositions with total-score centers passed.")


def examples():
    ratio_constant = exp(-8) / 9216
    t_opt = (1 + sqrt(3)) / 2
    spin_constant = 0.5 * exp(-4*t_opt) * (1 - 1/t_opt)**2
    for power in (16, 64, 256, 1000):
        print(f"2j={power}: integrated-cap spin certificate {sector_bound(power, t_opt):.10g}.")
    print(f"2j=1000, t=4/3: integrated-cap spin certificate {sector_bound(1000, 4/3):.10g}.")
    print(f"Limiting spin certificate (optimized t): {spin_constant:.10g}.")
    print(f"Limiting mixed-spin projective certificate: {ratio_constant:.10g}.")


if __name__ == "__main__":
    generator = np.random.default_rng(91830)
    test_caps(generator)
    test_mixed_radial_centers(generator)
    examples()
