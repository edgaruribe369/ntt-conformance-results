#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent checks of pure Weyl dilations with singular mixing blocks."""

from itertools import product

import numpy as np

TOLERANCE = 1e-8


def grid(prime, sites):
    return np.array(list(product(range(prime), repeat=sites)), dtype=int)


def inverse(matrix, prime):
    dimension = len(matrix)
    work = np.column_stack([matrix % prime, np.eye(dimension, dtype=int)])
    for j in range(dimension):
        pivot = next(i for i in range(j, dimension) if work[i, j] % prime)
        work[[pivot, j]] = work[[j, pivot]]
        work[j] = work[j] * pow(int(work[j, j]), -1, prime) % prime
        for i in range(dimension):
            if i != j:
                work[i] = (work[i] - work[i, j] * work[j]) % prime
    return work[:, dimension:]


class Dilation:
    def __init__(self, prime, transform):
        self.prime = prime
        self.transform = np.asarray(transform)
        self.sites = len(transform)
        self.space = grid(prime, self.sites)
        self.dimension = len(self.space)
        self.radix = prime ** np.arange(self.sites - 1, -1, -1)
        self.roots = np.exp(2j * np.pi * np.arange(prime) / prime)
        left = self.space[:, None, :]
        right = self.space[None, :, :]
        half = pow(2, -1, prime)
        midpoints = half * (left + right)
        differences = half * (left - right) @ self.transform.T
        self.rows = ((midpoints + differences) % prime) @ self.radix
        self.columns = ((midpoints - differences) % prime) @ self.radix
        self.weyl_positions = ((left + right) % prime) @ self.radix
        self.weyl_phases = self.roots[
            np.einsum("xrz,zj->xrj", half * left + right, self.space.T) % prime
        ]

    def output(self, amplitudes):
        vector = np.asarray(amplitudes) / np.linalg.norm(amplitudes)
        matrix = np.empty((self.dimension, self.dimension), dtype=complex)
        matrix[self.rows, self.columns] = np.outer(vector, vector.conj())
        return matrix

    def characteristic(self, amplitudes):
        vector = np.asarray(amplitudes) / np.linalg.norm(amplitudes)
        weighted = vector[self.weyl_positions].conj() * vector[None, :]
        return np.einsum("xr,xrz->xz", weighted, self.weyl_phases)

    def stabilizer_labels(self, amplitudes):
        shifts, clocks = np.nonzero(np.abs(self.characteristic(amplitudes)) > 1 - TOLERANCE)
        return np.column_stack([self.space[shifts], self.space[clocks]])

    def predicts_positivity(self, amplitudes):
        labels = self.stabilizer_labels(amplitudes)
        identity = np.eye(self.sites, dtype=int)
        cayley = inverse(identity + self.transform, self.prime) @ (identity - self.transform)
        positions, clocks = self.space[:, None, :], self.space[None, :, :]
        commutators = (
            np.einsum("xau,gu->xag", positions, labels[:, self.sites:])
            - np.einsum("azu,gu->azg", clocks, labels[:, :self.sites])
        )
        orthogonal = np.nonzero(np.all(commutators % self.prime == 0, axis=2))
        image_positions = (self.space[orthogonal[0]] @ cayley.T) % self.prime
        image_clocks = (self.space[orthogonal[1]] @ cayley) % self.prime
        known = {tuple(label) for label in labels}
        return all(
            tuple(label) in known
            for label in np.column_stack([image_positions, image_clocks])
        )


    def fixed_point(self, amplitudes):
        f = np.abs(self.characteristic(amplitudes)) ** 2
        half = pow(2, -1, self.prime)
        identity = np.eye(self.sites, dtype=int)
        c = half * (identity + self.transform)
        b = half * (identity - self.transform)
        cp = (self.space @ c.T % self.prime) @ self.radix
        cq = (self.space @ c % self.prime) @ self.radix
        bp = (self.space @ b.T % self.prime) @ self.radix
        bq = (self.space @ b % self.prime) @ self.radix
        rhs = f[cp[:, None], cq[None, :]] * f[bp[:, None], bq[None, :]]
        return np.allclose(f, rhs, rtol=0, atol=TOLERANCE)


def positive(matrix):
    return np.linalg.eigvalsh(matrix)[0] >= -TOLERANCE


def check_jordan():
    rng = np.random.default_rng(451)
    for p in (3, 5):
        transform = np.array([[1, 1], [0, 1]])
        plus = Dilation(p, transform)
        minus = Dilation(p, -transform)
        identity = np.eye(p)
        x, y = plus.space.T
        count = cases = 0
        vectors = [
            (y == 0).astype(float),
            (x == 0).astype(float),
            ((x + y) % p == 0).astype(float),
        ]
        for _ in range(30):
            generic = rng.normal(size=p) + 1j * rng.normal(size=p)
            vectors.extend([
                np.kron(np.ones(p), generic),
                np.kron(generic, identity[0]),
                np.kron(generic, generic),
            ])
        for a, b, c in product(range(p), repeat=3):
            phase = (a * x * x + b * x * y + c * y * y) % p
            vectors.append(plus.roots[phase])
        for _ in range(35):
            vector = np.zeros(p**2, dtype=complex)
            active = rng.choice(p**2, rng.integers(2, p**2), replace=False)
            vector[active] = rng.normal(size=len(active)) + 1j * rng.normal(size=len(active))
            vectors.append(vector)

        for vector in vectors:
            expected = plus.predicts_positivity(vector)
            forward = plus.output(vector)
            opposite = minus.output(vector)
            assert np.allclose(forward.T, opposite, atol=TOLERANCE)
            assert positive(forward) == plus.fixed_point(vector) == expected
            count += expected
            cases += 1

        moving = plus.output((x == 0).astype(float))
        assert np.isclose(np.sum(np.abs(np.linalg.eigvalsh(moving))), p)
        print(f"p={p}, ±Jordan: {cases} cases, {count} PSD")


def generic_state(rng, dimension):
    return rng.normal(size=dimension) + 1j * rng.normal(size=dimension)


def partition_rank_one(vector, sizes):
    tensor = np.asarray(vector).reshape(sizes)
    for index, size in enumerate(sizes):
        matrix = np.moveaxis(tensor, index, 0).reshape(size, -1)
        singular = np.linalg.svd(matrix / np.linalg.norm(matrix), compute_uv=False)
        if np.any(singular[1:] > TOLERANCE):
            return False
    return True


def check_partition(prime, transforms, local_cases, seed):
    rng = np.random.default_rng(seed)
    widths = [len(t) for t in transforms]
    sizes = [prime**w for w in widths]
    transform = np.zeros((sum(widths), sum(widths)), dtype=int)
    offset = 0
    for width, block in zip(widths, transforms):
        transform[offset:offset + width, offset:offset + width] = block
        offset += width
    dilation = Dilation(prime, transform)
    tested = 0
    for factors in product(*local_cases):
        vector = np.array([1.0])
        expected = True
        for factor, ppt in factors:
            vector = np.kron(vector, factor)
            expected &= ppt
        assert partition_rank_one(vector, sizes)
        assert positive(dilation.output(vector)) == dilation.fixed_point(vector) == expected
        tested += 1

    # Genuine correlations across the primary components make the output NPT.
    # A seeded nonzero sum of two unrelated product vectors crosses each cut.
    for _ in range(12):
        first = second = np.array([1.0])
        for size in sizes:
            first = np.kron(first, generic_state(rng, size))
            second = np.kron(second, generic_state(rng, size))
        vector = first + second
        assert not partition_rank_one(vector, sizes)
        assert not positive(dilation.output(vector))
        assert not dilation.fixed_point(vector)
        tested += 1

    # Sparse superpositions also fail if the two strings differ on every block.
    vector = np.zeros(np.prod(sizes), dtype=complex)
    vector[0] = 1
    vector[-1] = np.exp(0.41j)
    assert not positive(dilation.output(vector))
    assert not dilation.fixed_point(vector)
    print(f"p={prime}, primary dimensions {widths}: {tested + 1} cases")


def check_separated_components():
    rng = np.random.default_rng(882)
    prime = 5
    scalar_plus = np.array([[1]])
    scalar_minus = np.array([[-1]])
    scalar_regular = np.array([[2]])
    stabilizer = np.exp(2j * np.pi * np.arange(prime)**2 / prime)
    scalar_ppt = [(generic_state(rng, prime), True), (np.eye(prime)[1], True)]
    regular_cases = [
        (stabilizer, True),
        (np.eye(prime)[3], True),
        (generic_state(rng, prime), False),
    ]
    check_partition(
        prime,
        [scalar_plus, scalar_minus, scalar_regular],
        [scalar_ppt, scalar_ppt, regular_cases],
        54,
    )

    prime = 3
    jordan_plus = np.array([[1, 1], [0, 1]])
    jordan_minus = -jordan_plus
    local = [
        (np.kron(np.ones(prime), generic_state(rng, prime)), True),
        (np.kron(generic_state(rng, prime), np.eye(prime)[0]), True),
        (np.kron(np.eye(prime)[0], np.ones(prime)), False),
        (generic_state(rng, prime**2), False),
    ]
    scalar = [(generic_state(rng, prime), True), (np.eye(prime)[1], True)]
    check_partition(prime, [jordan_plus, scalar_minus], [local, scalar], 11)
    check_partition(prime, [scalar_plus, jordan_minus], [scalar, local], 12)
    check_partition(prime, [jordan_plus, jordan_minus], [local, local], 13)


def check_coordinate_changes():
    prime = 3
    rng = np.random.default_rng(884)
    transform = np.array([[1, 1, 0], [0, 1, 0], [0, 0, -1]])
    change = np.array([[1, 0, 2], [1, 1, 1], [0, 1, 1]])
    conjugate = change @ transform @ inverse(change, prime) % prime
    block = Dilation(prime, transform)
    physical = Dilation(prime, conjugate)
    permutation = ((block.space @ change.T % prime) @ block.radix)
    for vector, expected in (
        (np.kron(np.kron(np.ones(prime), generic_state(rng, prime)), generic_state(rng, prime)), True),
        (np.kron(np.kron(np.eye(prime)[0], np.ones(prime)), np.eye(prime)[0]), False),
        (generic_state(rng, prime**3), False),
    ):
        transformed = np.empty_like(vector)
        transformed[permutation] = vector
        direct = physical.output(transformed)
        assert np.allclose(direct[np.ix_(permutation, permutation)], block.output(vector))
        assert positive(direct) == physical.fixed_point(transformed) == expected
    print("Verified non-orthogonal coordinate conjugation on mixed primary blocks")


if __name__ == "__main__":
    check_jordan()
    check_separated_components()
    check_coordinate_changes()
