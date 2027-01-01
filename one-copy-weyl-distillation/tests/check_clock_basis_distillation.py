#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent checks of clock-basis distillation and local flag covariance."""

from itertools import product

import numpy as np


P = 3
OMEGA = np.exp(2j * np.pi / P)
TOL = 8e-10


class Model:
    def __init__(self, slope):
        self.slope = np.asarray(slope)
        self.n = len(slope)
        self.grid = np.array(list(product(range(P), repeat=self.n)), dtype=int)
        self.d = len(self.grid)
        self.radix = P ** np.arange(self.n - 1, -1, -1)
        self.c = 2 * (np.eye(self.n, dtype=int) + self.slope) % P
        self.b = 2 * (np.eye(self.n, dtype=int) - self.slope) % P
        self.m = 2 * (self.slope.T - np.eye(self.n, dtype=int)) % P

    def indices(self, values):
        return (values % P) @ self.radix

    def weyl(self, x, z):
        out = np.zeros((self.d, self.d), complex)
        out[self.indices(self.grid + x), np.arange(self.d)] = (
            OMEGA ** (((self.grid + 2 * x) @ z) % P)
        )
        return out

    def local(self, label, first):
        x, z = label[:self.n], label[self.n:]
        clock = self.m @ z if first else -(np.eye(self.n, dtype=int) + self.m) @ z
        return self.weyl(x, clock)

    def encode(self, vector):
        """Construct sigma from the relative-position isometries, not a Weyl sum."""
        rho = np.zeros((self.d**2, self.d**2), dtype=complex)
        # Each relative-position block contains the transposed seed.
        inner = np.outer(vector.conj(), vector)
        for relative in self.grid:
            a = self.indices(self.grid + self.c @ relative)
            b = self.indices(self.grid - self.b @ relative)
            selected = self.d * a + b
            rho[np.ix_(selected, selected)] += inner / self.d
        return rho

    def flag(self, coordinate, eigenvalue):
        """An isometric basis for the position-shift Fourier flag."""
        representatives = self.grid[self.grid[:, coordinate] == 0]
        values = np.zeros((self.d, len(representatives)), complex)
        for amount in range(P):
            positions = representatives.copy()
            positions[:, coordinate] = amount
            values[self.indices(positions), np.arange(len(representatives))] = (
                OMEGA ** (-eigenvalue * amount) / np.sqrt(P)
            )
        return values

    def partial_transpose(self, density):
        return density.reshape((self.d,) * 4).transpose(0, 3, 2, 1).reshape(density.shape)

    def fourier_coordinates(self, coordinates, pairing):
        transformed = np.zeros((self.d, self.d), complex)
        for row, x in enumerate(self.grid):
            outside = [j for j in range(self.n) if j not in coordinates]
            columns = np.flatnonzero(
                np.all(self.grid[:, outside] == x[outside], axis=1)
            )
            exponents = self.grid[columns][:, coordinates] @ pairing @ x[coordinates]
            transformed[row, columns] = OMEGA ** (exponents % P) / P**(len(coordinates) / 2)
        return transformed


def phase_only_example():
    model = Model(np.diag([1, -1]))
    positions = model.grid
    seed = np.all(positions <= 1, axis=1) * (-1.0) ** np.all(positions == 1, axis=1) / 2
    rho = model.encode(seed)
    gamma = model.partial_transpose(rho)
    diagonal = np.diag(gamma).real
    # No computational principal minor is negative before the Clifford.
    assert np.max(np.abs(gamma)**2 - np.outer(diagonal, diagonal)) < TOL
    tensor = rho.reshape((model.d,) * 4)
    assert np.linalg.matrix_rank(rho, tol=TOL) == 9
    assert np.linalg.matrix_rank(np.trace(tensor, axis1=1, axis2=3), tol=TOL) == 6
    assert np.linalg.matrix_rank(np.trace(tensor, axis1=0, axis2=2), tol=TOL) == 6

    turned = model.fourier_coordinates([1], np.eye(1, dtype=int)) @ seed
    gamma = model.partial_transpose(model.encode(turned))
    x, y = np.array([0, 0]), np.array([1, 1])
    c = model.b @ y
    shift = model.slope @ c  # Here T inverse equals T.
    rows = np.array([shift, y + shift])
    indices = model.d * model.indices(-rows) + model.indices(rows)
    minor = gamma[np.ix_(indices, indices)]
    eigenvalue = np.linalg.eigvalsh(minor)[0]
    expected = -1 / 36
    np.testing.assert_allclose(eigenvalue, expected, atol=TOL)
    print("Verified phase-only qutrit example: ranks 9, 6, 6; rotated minor", eigenvalue)


def intertwiner(model, mapping, flag, first, omitted, rng):
    """Find the unitary of the two restricted Weyl representations by twirling."""
    dimension = flag.shape[1]
    prototype = rng.normal(size=(dimension, dimension)) + 1j * rng.normal(
        size=(dimension, dimension)
    )
    summed = np.zeros_like(prototype)
    usable = [j for j in range(2 * model.n) if j not in omitted]
    for coordinates in product(range(P), repeat=len(usable)):
        label = np.zeros(2 * model.n, dtype=int)
        label[usable] = coordinates
        original = flag.conj().T @ model.local(label, first) @ flag
        turned = flag.conj().T @ model.local(mapping @ label % P, first) @ flag
        summed += turned @ prototype @ original.conj().T
    overlap = np.trace(summed.conj().T @ summed).real / dimension
    assert overlap > TOL
    result = summed / np.sqrt(overlap)
    np.testing.assert_allclose(result.conj().T @ result, np.eye(dimension), atol=TOL)
    return result


def flag_covariance():
    """A plus Jordan Fourier exchanges a kernel label with an active shift."""
    rng = np.random.default_rng(341)
    slope = np.array([[1, 1, 0], [0, 1, 0], [0, 0, -1]])
    model = Model(slope)
    reverse = np.array([[0, 1], [1, 0]])
    mapping = np.eye(6, dtype=int)
    mapping[:2, :2] = 0
    mapping[3:5, 3:5] = 0
    mapping[:2, 3:5] = -reverse
    mapping[3:5, :2] = reverse
    lifted_slope = np.zeros((6, 6), dtype=int)
    lifted_slope[:3, :3], lifted_slope[3:, 3:] = slope, slope.T
    np.testing.assert_array_equal(
        (lifted_slope @ mapping - mapping @ lifted_slope) % P,
        np.zeros((6, 6), dtype=int),
    )
    raw_kernel = np.eye(6, dtype=int)[4]
    np.testing.assert_allclose(model.local(raw_kernel, True), np.eye(model.d), atol=TOL)
    assert np.linalg.norm(model.local(mapping @ raw_kernel, True) - np.eye(model.d)) > 1

    values = rng.normal(size=model.d) + 1j * rng.normal(size=model.d)
    seed = values / np.linalg.norm(values)
    transformed = model.fourier_coordinates([0, 1], reverse) @ seed
    original, turned = model.encode(seed), model.encode(transformed)
    axis_labels = np.eye(6, dtype=int)
    for flag_a, flag_b in ((0, 0), (1, 2)):
        left, right = model.flag(0, flag_a), model.flag(2, flag_b)
        ua = intertwiner(model, mapping, left, True, (0, 4), rng)
        ub = intertwiner(model, mapping, right, False, (2, 5), rng)
        # Determine the combined discrepancy character on the phase-space basis.
        exponents = []
        for v in axis_labels:
            phases = []
            for flag, unitary, first in ((left, ua, True), (right, ub, False)):
                a = flag.conj().T @ model.local(v, first) @ flag
                b = flag.conj().T @ model.local(mapping @ v % P, first) @ flag
                phases.append(np.trace(a.conj().T @ unitary.conj().T @ b @ unitary) / len(a))
            exponents.append(np.argmin(np.abs(OMEGA**np.arange(P) - np.prod(phases))))
        h = np.r_[-np.array(exponents[3:]), np.array(exponents[:3])] % P
        ca = left.conj().T @ model.local(h, True) @ left
        cb = right.conj().T @ model.local(h, False) @ right
        rotation = np.kron(ca @ ua.conj().T, cb @ ub.conj().T)
        frame = np.kron(left, right)
        before, after = [frame.conj().T @ rho @ frame for rho in (original, turned)]
        np.testing.assert_allclose(np.trace(before), 1 / 9, atol=TOL)
        np.testing.assert_allclose(np.trace(after), 1 / 9, atol=TOL)
        np.testing.assert_allclose(rotation @ after @ rotation.conj().T, before, atol=TOL)
    print("Verified local covariance for two flags even though the raw Weyl kernel changes")


if __name__ == "__main__":
    phase_only_example()
    flag_covariance()
