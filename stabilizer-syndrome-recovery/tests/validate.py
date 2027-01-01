#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independent local tests for ququart syndrome recovery.

Uses Python 3 and NumPy. All dense checks are on explicitly constructed
64-dimensional density matrices, with no external data.
"""

import itertools
import math

import numpy as np


def closure(space, label):
    return frozenset(space | {item ^ label for item in space})


def group_subspaces():
    spaces = {frozenset({0})}
    layer = spaces
    for _ in range(6):
        layer = {
            closure(space, label)
            for space in layer
            for label in range(1, 64)
            if label not in space
        }
        spaces |= layer
    return spaces


def check_label_subspaces():
    # Two bits per party encode the exponents of X squared and Z squared.
    total_syndromes = 0
    nontrivial_fibers = 0
    spaces = group_subspaces()
    assert len(spaces) == 2825
    for full_group in spaces:
        ab_group = {label for label in full_group if not label & 48}
        bc_group = {label for label in full_group if not label & 3}
        b_group = ab_group & bc_group
        joint_group = {left ^ right for left in ab_group for right in bc_group}
        assert len(joint_group) * len(b_group) == len(ab_group) * len(bc_group)
        assert joint_group == {
            label for label in full_group
            if label & 3 in {ab_label & 3 for ab_label in ab_group}
        }

        # Each character obtained explicitly from the ambient binary Walsh pairing.
        full_characters = {
            tuple((vector & label).bit_count() % 2 for label in sorted(full_group))
            for vector in range(64)
        }
        full_indices = {label: index for index, label in enumerate(sorted(full_group))}
        fibers = {}
        for character in full_characters:
            if any(character[full_indices[label]] for label in ab_group):
                continue
            joint_character = tuple(character[full_indices[label]] for label in sorted(joint_group))
            fibers[joint_character] = fibers.get(joint_character, 0) + 1
        assert len(fibers) == len(joint_group) // len(ab_group)
        assert set(fibers.values()) == {len(full_group) // len(joint_group)}
        total_syndromes += len(fibers)
        nontrivial_fibers += sum(size > 1 for size in fibers.values())
    assert total_syndromes > 2825
    assert nontrivial_fibers > 0
    return total_syndromes, nontrivial_fibers


def tensor(*operators):
    result = np.ones((1, 1))
    for operator in operators:
        result = np.kron(result, operator)
    return result


def trace_out_c(matrix, left_dimension):
    return np.trace(matrix.reshape(left_dimension, 4, left_dimension, 4), axis1=1, axis2=3)


def positive_sqrt(matrix):
    eigenvalues, eigenvectors = np.linalg.eigh(matrix)
    assert eigenvalues.min() > -1e-10
    return (eigenvectors * np.sqrt(np.maximum(eigenvalues, 0))) @ eigenvectors.conj().T


def squared_fidelity(first, second):
    root = positive_sqrt(first)
    middle = root @ second @ root
    spectrum = np.linalg.eigvalsh((middle + middle.conj().T) / 2)
    assert spectrum.min() > -1e-10
    # The exact projectors have substantial nullspaces. Remove the numerical
    # eigenvalues at zero before taking a square root.
    return np.sqrt(spectrum[spectrum > 1e-13]).sum() ** 2


def partial_channel(rho_ab, kraus, i4):
    lifted = [tensor(i4, operator) for operator in kraus]
    return sum(operator @ rho_ab @ operator.conj().T for operator in lifted)


def check_dense_example():
    i4 = np.eye(4)
    i16 = np.eye(16)
    i64 = np.eye(64)
    x2 = np.roll(i4, shift=2, axis=0)
    z2 = np.diag([1, -1, 1, -1])
    h = tensor(z2, z2, i4)
    j = tensor(i4, z2, z2)
    g = tensor(x2, x2, x2)
    assert all(np.array_equal(a @ b, b @ a) for a, b in itertools.combinations([h, j, g], 2))
    projectors = {
        (s, t): (i64 + h) @ (i64 + s * j) @ (i64 + t * g) / 8
        for s, t in itertools.product([1, -1], repeat=2)
    }
    for projector in projectors.values():
        assert np.trace(projector) == 8
        assert np.array_equal(projector @ projector, projector)
    assert all(np.all(a @ b == 0) for a, b in itertools.combinations(projectors.values(), 2))

    targets = [
        projectors[1, 1] / 8,
        (projectors[-1, 1] + projectors[-1, -1]) / 16,
    ]
    rho_ab = (i16 + tensor(z2, z2)) / 16
    for target in targets:
        assert np.array_equal(trace_out_c(target, 16), rho_ab)

    sector_outputs = []
    for s in [1, -1]:
        q_j = (i16 + s * tensor(z2, z2)) / 2
        kraus = [q_j @ tensor(i4, vector[:, None]) / math.sqrt(2) for vector in i4]
        assert np.allclose(sum(operator.conj().T @ operator for operator in kraus), i4)
        output = partial_channel(rho_ab, kraus, i4)
        assert np.allclose(output, (projectors[s, 1] + projectors[s, -1]) / 16)
        sector_outputs.append(output)

    for q_plus in np.linspace(0, 1, 65):
        recovered = q_plus * sector_outputs[0] + (1 - q_plus) * sector_outputs[1]
        values = [squared_fidelity(target, recovered) for target in targets]
        assert np.allclose(values, [q_plus / 2, 1 - q_plus], atol=1e-11, rtol=0)
    bayes = [squared_fidelity(target, sector_outputs[1]) for target in targets]
    robust_output = (2 * sector_outputs[0] + sector_outputs[1]) / 3
    robust = [squared_fidelity(target, robust_output) for target in targets]
    assert np.allclose(bayes, [0, 1])
    assert np.allclose(robust, [1 / 3, 1 / 3])

    rng = np.random.default_rng(455)
    labels = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    for _ in range(16):
        # A direct arbitrary CPTP map (via an isometry) checks the universal
        # bound without restricting the competitors to stabilizer operations.
        raw = rng.standard_normal((3 * 16, 4)) + 1j * rng.standard_normal((3 * 16, 4))
        isometry = np.linalg.qr(raw)[0]
        output = partial_channel(rho_ab, isometry.reshape(3, 16, 4), i4)
        weights = [np.trace(projectors[s, t] @ output).real for s, t in labels]
        assert 0 < sum(weights) <= 1 + 1e-13
        assert np.isclose(weights[0], weights[1])
        assert np.isclose(weights[2], weights[3])
        q = np.array([weights[0] + weights[1], weights[2] + weights[3]])
        q_normalized = q / q.sum()
        for _ in range(4):
            p = rng.dirichlet(np.ones(4))
            target = sum(prob * projectors[label] / 8 for prob, label in zip(p, labels))
            ell = np.sqrt(p).reshape(2, 2).sum(axis=1) / math.sqrt(2)
            assert squared_fidelity(target, output) <= (ell @ np.sqrt(q)) ** 2 + 1e-8
            direct = q_normalized[0] * sector_outputs[0] + q_normalized[1] * sector_outputs[1]
            assert np.isclose(squared_fidelity(target, direct), (ell @ np.sqrt(q_normalized)) ** 2)
    return np.mean(bayes), min(robust)


def check_noisy_ququart():
    dimension = 4
    i4 = np.eye(dimension)
    x = np.roll(i4, shift=1, axis=0)
    z = np.diag([1, 1j, -1, -1j])
    h = tensor(z, z.conj(), i4)
    j = tensor(i4, z, z.conj())
    g = tensor(x, x, x)
    assert all(np.array_equal(a @ b, b @ a) for a, b in itertools.combinations([h, j, g], 2))

    projectors = np.zeros((4, 4, 64, 64))
    for a, b, c in itertools.product(range(4), repeat=3):
        label = ((a * 4) + b) * 4 + c
        projectors[(a - b) % 4, (b - c) % 4, label, label] = 1
    for a, b in itertools.product(range(4), repeat=2):
        projector = projectors[a, b]
        assert np.trace(projector) == 4
        for x_syndrome in range(4):
            spectral = sum(
                (1j) ** (-x_syndrome * j_index) * np.linalg.matrix_power(g, j_index)
                for j_index in range(4)
            ) / 4
            assert np.isclose(np.trace(projector @ spectral), 1)

    target_support = projectors[0, 0] + projectors[2, 2]
    target = target_support / 8
    rho_ab = trace_out_c(target, 16)
    assert np.array_equal(rho_ab, np.diag([
        1 / 8 if (a - b) % 2 == 0 else 0 for a, b in itertools.product(range(4), repeat=2)
    ]))

    def measurement_kernel(kraus):
        kernel = np.zeros((4, 4))
        for inp, out_b, out_c in itertools.product(range(4), repeat=3):
            out = out_b * 4 + out_c
            delta = (inp - out_b) % 4
            b = (out_b - out_c) % 4
            kernel[delta, b] += sum(abs(operator[out, inp]) ** 2 for operator in kraus) / 4
        return kernel

    def syndrome_weights(output):
        return np.einsum("abij,ji->ab", projectors, output).real

    recovery_kraus = []
    for b in [0, 2]:
        isometry = np.zeros((16, 4))
        for inp in range(4):
            out = inp * 4 + (inp - b) % 4
            isometry[out, inp] = 1 / math.sqrt(2)
        recovery_kraus.append(isometry)
    assert np.allclose(sum(operator.T @ operator for operator in recovery_kraus), i4)
    recovered = partial_channel(rho_ab, recovery_kraus, i4)
    assert np.isclose(squared_fidelity(target, recovered), 0.5)
    assert np.allclose(syndrome_weights(recovered), np.outer([0.5, 0, 0.5, 0], [0.5, 0, 0.5, 0]))

    rng = np.random.default_rng(304)
    for _ in range(16):
        raw = rng.standard_normal((64, 4)) + 1j * rng.standard_normal((64, 4))
        kraus = np.linalg.qr(raw)[0].reshape(4, 16, 4)
        kernel = measurement_kernel(kraus)
        assert np.isclose(kernel.sum(), 1)
        for u in [np.array([0.5, 0, 0.5, 0]), rng.dirichlet(np.ones(4))]:
            shaped_input = np.diag([
                u[(a - b) % 4] / 4 for a, b in itertools.product(range(4), repeat=2)
            ])
            direct = partial_channel(shaped_input, kraus, i4)
            expected = sum(u[a] * np.roll(kernel, shift=a, axis=0) for a in range(4))
            assert np.allclose(syndrome_weights(direct), expected)
        output = partial_channel(rho_ab, kraus, i4)
        q = syndrome_weights(output)
        assert np.allclose(q, np.roll(q, shift=2, axis=0))
        assert squared_fidelity(target, output) <= np.trace(target_support @ output).real + 1e-10
        assert np.trace(target_support @ output).real <= 0.5 + 1e-10
    asymmetric = np.array([1 / 2, 1 / 6, 1 / 6, 1 / 6])
    asymmetric_target = sum(asymmetric[a] * projectors[a, a] / 4 for a in range(4))
    asymmetric_input = trace_out_c(asymmetric_target, 16)
    for preserve in [False, True]:
        weights = asymmetric if not preserve else asymmetric ** 2 / np.sum(asymmetric ** 2)
        isometries = []
        for b in range(4):
            delta = 0 if preserve else b
            operator = np.zeros((16, 4))
            for inp in range(4):
                out_b = (inp - delta) % 4
                out_c = (out_b - b) % 4
                operator[out_b * 4 + out_c, inp] = math.sqrt(weights[b])
            isometries.append(operator)
        assert np.allclose(sum(operator.T @ operator for operator in isometries), i4)
        asymmetric_output = partial_channel(asymmetric_input, isometries, i4)
        if preserve:
            assert np.allclose(trace_out_c(asymmetric_output, 16), asymmetric_input)
        assert np.isclose(squared_fidelity(asymmetric_target, asymmetric_output), 1 / 3 if preserve else 1 / 2)
    return squared_fidelity(target, recovered)


def check_two_copy_policies():
    """Validate explicit collective strategies on the 16-element group."""
    labels = list(itertools.product(range(4), repeat=2))
    single = np.array([1 / 2, 1 / 6, 1 / 6, 1 / 6])
    prior = np.array([single[i] * single[j] for i, j in labels])
    index = {label: offset for offset, label in enumerate(labels)}
    differences = np.array([
        [index[((a - c) % 4, (b - d) % 4)] for c, d in labels] for a, b in labels
    ])

    unrestricted_q = prior[differences] * prior[np.newaxis, :]
    preserved_q = np.outer(prior, prior ** 2 / (prior @ prior))
    assert np.isclose(unrestricted_q.sum(), 1)
    assert np.isclose(preserved_q.sum(), 1)
    assert np.allclose(preserved_q.sum(axis=1), prior)
    assert np.isclose(np.sqrt(prior * unrestricted_q.diagonal()).sum() ** 2, 1 / 4)
    assert np.isclose(np.sqrt(prior * preserved_q.diagonal()).sum() ** 2, 1 / 9)


def check_local_syndrome_kernel():
    """Validate a nontrivial B-local record and protected A-local record."""
    i4 = np.eye(4)
    x2 = np.roll(i4, shift=2, axis=0)
    z = np.diag([1, 1j, -1, -1j])
    generators = [
        tensor(z @ z, i4, i4),
        tensor(i4, z @ z, i4),
        tensor(z, z.conj(), i4),
        tensor(i4, z, z.conj()),
        tensor(x2, x2, x2),
    ]
    assert all(np.array_equal(a @ b, b @ a) for a, b in itertools.combinations(generators, 2))
    basis_labels = list(itertools.product(range(4), repeat=3))
    for a, d, b in itertools.product(range(4), range(2), range(4)):
        indices = [
            index for index, (i, j, k) in enumerate(basis_labels)
            if (i - j) % 4 == a and j % 2 == d and (j - k) % 4 == b
        ]
        assert len(indices) == 2
        assert all(basis_labels[index][0] % 2 == (a + d) % 2 for index in indices)
        restricted_shift = generators[-1][np.ix_(indices, indices)]
        assert np.allclose(np.linalg.eigvalsh(restricted_shift), [-1, 1])

    def dense_transition_kernel(kraus):
        result = np.zeros((2, 4, 4))
        for inp, out_b, out_c in itertools.product(range(4), repeat=3):
            out = out_b * 4 + out_c
            d = inp % 2
            delta = (inp - out_b) % 4
            b = (out_b - out_c) % 4
            result[d, delta, b] += sum(abs(operator[out, inp]) ** 2 for operator in kraus) / 2
        return result

    def recover_syndromes(prior, kraus):
        rho_ab = np.diag([
            prior[(i - j) % 4, j % 2] / 2 for i, j in itertools.product(range(4), repeat=2)
        ])
        output = partial_channel(rho_ab, kraus, i4)
        result = np.zeros((4, 2, 4))
        for (i, j, k), weight in zip(basis_labels, np.diag(output).real):
            result[(i - j) % 4, j % 2, (j - k) % 4] += weight
        return result

    def convolve(prior, kernel):
        result = np.zeros((4, 2, 4))
        for a, d, delta in itertools.product(range(4), range(2), range(4)):
            result[(a + delta) % 4, (d - delta) % 2, :] += prior[a, d] * kernel[d, delta, :]
        return result

    def construct_channel(kernel):
        kraus = []
        for d, delta, b in itertools.product(range(2), range(4), range(4)):
            operator = np.zeros((16, 4))
            for inp in range(d, 4, 2):
                out_b = (inp - delta) % 4
                out_c = (out_b - b) % 4
                operator[4 * out_b + out_c, inp] = math.sqrt(kernel[d, delta, b])
            kraus.append(operator)
        return kraus

    rng = np.random.default_rng(514)
    for _ in range(16):
        prior = rng.dirichlet(np.ones(8)).reshape(4, 2)
        raw = rng.standard_normal((64, 4)) + 1j * rng.standard_normal((64, 4))
        arbitrary = np.linalg.qr(raw)[0].reshape(4, 16, 4)
        measured_kernel = dense_transition_kernel(arbitrary)
        assert np.allclose(measured_kernel.sum(axis=(1, 2)), 1)
        assert np.allclose(recover_syndromes(prior, arbitrary), convolve(prior, measured_kernel))

        chosen_kernel = rng.dirichlet(np.ones(16), size=2).reshape(2, 4, 4)
        constructed = construct_channel(chosen_kernel)
        assert np.allclose(sum(operator.T @ operator for operator in constructed), i4)
        assert np.allclose(dense_transition_kernel(constructed), chosen_kernel)
        assert np.allclose(recover_syndromes(prior, constructed), convolve(prior, chosen_kernel))


if __name__ == "__main__":
    fibers, nontrivial = check_label_subspaces()
    bayes, robust = check_dense_example()
    print(f"2825 label spaces, {fibers} admissible syndrome fibers, {nontrivial} nontrivial fibers")
    noisy = check_noisy_ququart()
    check_local_syndrome_kernel()
    check_two_copy_policies()
    print(f"Dense ququart validation: Bayes={bayes:.12g}, worst-case={robust:.12g}, noisy={noisy:.12g}")
    print("Validated conditional transition kernels with both A-local and B-local records")
    print("Validated marginal-preserving and unrestricted copying policies on one and two copies")
