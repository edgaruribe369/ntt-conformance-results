#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check Weyl factorization defects against finite receiver spectra."""

from itertools import product

import numpy as np


TOLERANCE = 3e-10


def field_grid(prime, sites):
    return np.array(tuple(product(range(prime), repeat=sites)), dtype=int)


def projector(amplitudes):
    unit = amplitudes / np.linalg.norm(amplitudes)
    return np.outer(unit, unit.conj())


class Receiver:
    def __init__(self, prime, slope):
        self.prime = prime
        self.slope = np.array(slope)
        self.sites = len(slope)
        self.identity = np.eye(self.sites, dtype=int)
        self.half = pow(2, -1, prime)
        self.plus = (self.identity + self.slope) * self.half % prime
        self.minus = (self.identity - self.slope) * self.half % prime
        self.grid = field_grid(prime, self.sites)
        self.dimension = len(self.grid)
        self.radix = prime ** np.arange(self.sites - 1, -1, -1)
        self.roots = np.exp(2j * np.pi * np.arange(prime) / prime)

        image = np.unique(self.grid @ self.slope.T % prime, axis=0)
        keys = {min(map(tuple, (position + image) % prime)) for position in self.grid}
        self.centers = np.array(sorted(keys))
        self.alice_coordinates = self.grid[:, None, :] @ self.plus.T
        self.bob_coordinates = self.grid[:, None, :] @ self.minus.T
        self.row_grid = self.alice_coordinates - self.bob_coordinates.transpose(1, 0, 2)
        self.column_grid = self.row_grid.transpose(1, 0, 2)

    def indices(self, coordinates):
        return coordinates % self.prime @ self.radix

    def rooted(self, phases):
        return self.roots[phases % self.prime]

    def blocks(self, seed):
        return [
            seed[self.indices(center + self.row_grid), self.indices(center + self.column_grid)]
            for center in self.centers
        ]

    def dense_receiver(self, seed):
        """Apply the relative-position isometric encoding as a permutation."""
        dimension = self.dimension
        gauge_positions = self.grid[None, :, :]
        logical_positions = self.grid[:, None, :]
        alice = self.indices(logical_positions + gauge_positions @ self.plus.T)
        bob = self.indices(logical_positions - gauge_positions @ self.minus.T)
        images = (dimension * alice + bob).ravel()
        receiver = np.zeros((dimension**2, dimension**2), dtype=complex)
        receiver[np.ix_(images, images)] = np.kron(seed.T, np.eye(dimension) / dimension)
        return receiver

    def right_weyl(self, matrix, positions, clocks):
        """Compute a right Weyl multiplication via its monomial columns."""
        shifted = self.indices(self.grid + positions)
        phase = self.rooted((self.grid + self.half * positions) @ clocks)
        return matrix[:, shifted] * phase

    def check(self, seed, *, dense=False, all_labels=True):
        blocks = self.blocks(seed)
        spectra = np.array([np.linalg.eigvalsh(block) for block in blocks])
        negativity = -np.minimum(spectra, 0).sum() / len(blocks)
        impurity = 1 - np.trace(seed @ seed).real
        assert np.max(np.abs(spectra)) <= 1 + TOLERANCE
        if dense:
            dimension = self.dimension
            gamma = self.dense_receiver(seed).reshape((dimension,) * 4)
            gamma = gamma.transpose(0, 3, 2, 1).reshape(dimension**2, dimension**2)
            expected = np.repeat(spectra.ravel() / dimension, dimension // len(blocks))
            np.testing.assert_allclose(np.linalg.eigvalsh(gamma), np.sort(expected), atol=TOLERANCE)
        errors = [block - block @ block for block in blocks]
        direct_norm = np.mean([np.abs(np.linalg.eigvalsh(error)).sum() for error in errors])
        exact_norm = impurity + 2 * (
            (np.maximum(-spectra, 0) + np.maximum(-spectra, 0)**2).sum()
        ) / len(blocks)
        np.testing.assert_allclose(direct_norm, exact_norm, atol=TOLERANCE)
        upper_bound = impurity + 2 * negativity + 2 * min(
            negativity, len(blocks) * negativity**2
        )
        assert direct_norm <= upper_bound + TOLERANCE

        maximum = swap_maximum = defect_square_sum = 0.0
        if all_labels:
            labels = product(self.grid, repeat=2)
        else:
            rng = np.random.default_rng(871)
            labels = (
                (self.grid[i], self.grid[j])
                for i, j in rng.integers(self.dimension, size=(120, 2))
            )
        diameter = 2 * np.cos(np.pi / (2 * self.prime))
        for position, clock in labels:
            chi = np.trace(self.right_weyl(seed, position, clock))
            plus = self.right_weyl(seed, self.plus @ position, self.plus.T @ clock)
            minus = self.right_weyl(seed, self.minus @ position, self.minus.T @ clock)
            product_defect = abs(chi - np.trace(plus) * np.trace(minus))
            swap_defect = chi - np.sum(plus * minus.T)
            transformed = np.mean([
                self.rooted(center @ clock)
                * np.trace(self.right_weyl(error, position, self.slope.T @ clock))
                for center, error in zip(self.centers, errors)
            ])
            np.testing.assert_allclose(swap_defect, transformed, atol=TOLERANCE)
            negative_mass = (direct_norm - impurity) / 2
            assert abs(swap_defect) <= impurity + diameter * negative_mass + TOLERANCE
            assert product_defect <= diameter * (impurity + negative_mass) + TOLERANCE
            assert product_defect <= direct_norm + impurity + TOLERANCE
            maximum = max(maximum, product_defect)
            swap_maximum = max(swap_maximum, abs(swap_defect))
            defect_square_sum += abs(swap_defect)**2
        if all_labels:
            exact_squared_norm = np.mean([np.vdot(error, error).real for error in errors])
            assert exact_squared_norm <= impurity / 4 + 4.5 * negativity + TOLERANCE
            np.testing.assert_allclose(
                defect_square_sum / self.dimension, exact_squared_norm, atol=TOLERANCE
            )
        return negativity, impurity, maximum, swap_maximum


def generic_checks():
    rng = np.random.default_rng(336810)
    for prime, slope in (
        (3, [[0]]),
        (5, [[0, 1], [0, 0]]),
        (3, [[0, 1], [0, 0]]),
        (3, np.diag([0, 1, -1])),
        (5, [[0, 1], [0, 2]]),
        (3, [[0, 1, 0, 0], [0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, -1]]),
    ):
        model = Receiver(prime, slope)
        for rank in (1, 3):
            entries = rng.normal(size=(model.dimension, rank)) + 1j * rng.normal(
                size=(model.dimension, rank)
            )
            seed = entries @ entries.conj().T
            seed /= np.trace(seed).real
            model.check(seed, dense=model.dimension <= 27, all_labels=model.dimension <= 27)
    print("Verified swapped Fourier identity, Parseval, and pure/mixed negativity bounds for 12 seeded states")


def controlled_noise_checks():
    model = Receiver(3, [[0]])
    strange = projector(np.array([0, 1, -1]))
    for remaining in (1, 0.95, 0.8, 2 / 3, 0.5, 0.25, 0):
        seed = remaining * strange + (1 - remaining) * np.eye(3) / 3
        negativity, impurity, product_defect, swap_defect = model.check(seed, dense=True)
        np.testing.assert_allclose(negativity, max((4 * remaining - 1) / 9, 0), atol=TOLERANCE)
        np.testing.assert_allclose(impurity, 2 * (1 - remaining**2) / 3, atol=TOLERANCE)
        np.testing.assert_allclose(
            product_defect, remaining / 2 + remaining**2 / 4, atol=TOLERANCE
        )
        np.testing.assert_allclose(
            swap_defect, max(impurity, remaining / 2 + remaining**2 / 4 - remaining * (1 - remaining) / 3),
            atol=TOLERANCE,
        )
    for prime in (3, 5, 17):
        model = Receiver(prime, [[0]])
        seed = np.zeros((prime, prime))
        seed[0, 0], seed[1, 1] = 0.7, 0.3
        negativity, impurity, product_defect, _ = model.check(seed)
        np.testing.assert_allclose(negativity, 0, atol=TOLERANCE)
        np.testing.assert_allclose(product_defect / impurity, 1 + np.cos(np.pi / prime), atol=TOLERANCE)
    print("Verified exact depolarized qutrit spectra and asymptotically sharp PPT purity correction")


def test_full_gram_and_compatibility():
    rng = np.random.default_rng(99331)
    for slope in ([[0]], [[1]], [[0, 1], [0, 0]], [[0, 0], [0, 1]]):
        model = Receiver(3, slope)
        dimension = model.dimension
        labels = list(product(model.grid, repeat=2))
        label_map = {
            (tuple(position), tuple(clock)): number
            for number, (position, clock) in enumerate(labels)
        }
        seeds = [
            np.eye(dimension) / dimension,
            projector(rng.normal(size=dimension) + 1j * rng.normal(size=dimension)),
        ]
        if len(slope) == 1 and slope[0][0] == 0:
            seeds.append(projector(np.array([0, 1, -1])))
        for seed in seeds:
            defect = []
            for x, z in labels:
                chi = np.trace(model.right_weyl(seed, x, z))
                plus = model.right_weyl(seed, model.plus @ x, model.plus.T @ z)
                minus = model.right_weyl(seed, model.minus @ x, model.minus.T @ z)
                defect.append(chi - np.trace(plus @ minus))
            gram = np.empty((dimension**2, dimension**2), dtype=complex)
            for i, (x, z) in enumerate(labels):
                for j, (y, w) in enumerate(labels):
                    label = (tuple((x - y) % 3), tuple((z - w) % 3))
                    phase = -model.half * (z @ model.slope @ y - w @ model.slope @ x)
                    gram[i, j] = model.rooted(phase) * defect[label_map[label]]
            np.testing.assert_allclose(gram, gram.conj().T, atol=TOLERANCE)
            spectrum, vectors = np.linalg.eigh(gram)
            negativity = -sum(np.minimum(np.linalg.eigvalsh(b), 0).sum()
                              for b in model.blocks(seed)) / len(model.centers)
            assert (spectrum[0] < -TOLERANCE) == (negativity > TOLERANCE)
            assert -spectrum[0] / (2 * np.abs(vectors[:, 0]).sum()**2) <= negativity + TOLERANCE
            if len(slope) == 1 and slope[0][0] == 0 and seed is seeds[-1]:
                np.testing.assert_allclose(np.vdot(defect, defect).real / dimension, 1.5,
                                           atol=TOLERANCE)

    model = Receiver(3, [[0, 1], [0, 0]])
    shifted_line = model.grid[:, 0] == 0
    incompatible = projector(shifted_line.astype(float))
    np.testing.assert_allclose(
        max(np.linalg.norm(block, ord=2) for block in model.blocks(incompatible)),
        1 / 3, atol=TOLERANCE,
    )
    for scale in (0, .001, .01, .1):
        vector = scale * (rng.normal(size=9) + 1j * rng.normal(size=9))
        vector[0] += 1
        psi = projector(vector)
        blocks = model.blocks(psi)
        q = np.mean([np.abs(np.linalg.eigvalsh(block)).sum() for block in blocks])
        np.testing.assert_allclose(
            np.mean([np.trace(block @ reference).real
                     for block, reference in zip(blocks, model.blocks(incompatible))]),
            np.trace(psi @ incompatible).real, atol=TOLERANCE,
        )
        assert np.trace(psi @ incompatible).real <= q / 3 + TOLERANCE
        fourth = np.mean([np.sum(np.linalg.eigvalsh(block)**4) for block in blocks])
        assert fourth + TOLERANCE >= q**-2
    print("Verified full Gram tests, sharp Strange energy, and the singular compatibility overlap bound")


if __name__ == "__main__":
    generic_checks()
    controlled_noise_checks()
    test_full_gram_and_compatibility()
