#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check finite classical feed-forward recovery with local circuit fixtures."""

from functools import lru_cache
from itertools import combinations, product
from math import comb, sqrt

import numpy as np


def cyclic_cosets(prime, depth):
    """Every coset of every subgroup of Z/(prime**depth)."""
    count = prime**depth
    return [
        frozenset(range(representative, count, modulus))
        for power in range(depth + 1)
        for modulus in [prime**power]
        for representative in range(modulus)
    ]


def brute_amplitude(cosets, count, messages):
    options = [
        np.array([(1 / sqrt(len(coset)) if j in coset else 0) for j in range(count)])
        for coset in cosets
    ]
    best = max(
        np.max(selected, axis=0).sum()
        for selected in combinations(options, messages)
    )
    return best, comb(len(cosets), messages)


def affine_cosets(modulus, copies):
    """Enumerate all subgroups and translates in a small tensor label group."""
    labels = list(product(range(modulus), repeat=copies))
    index = {value: position for position, value in enumerate(labels)}
    addition = [
        [index[tuple((a + b) % modulus for a, b in zip(left, right))] for right in labels]
        for left in labels
    ]
    subgroups = {frozenset({0})}
    pending = list(subgroups)
    while pending:
        subgroup = pending.pop()
        for label in range(1, len(labels)):
            if label in subgroup:
                continue
            extended = set(subgroup)
            translated = set(subgroup)
            for _ in range(modulus - 1):
                translated = {addition[j][label] for j in translated}
                extended.update(translated)
            candidate = frozenset(extended)
            if candidate not in subgroups:
                subgroups.add(candidate)
                pending.append(candidate)
    return {
        frozenset(addition[j][label] for j in subgroup)
        for subgroup in subgroups
        for label in range(len(labels))
    }


def capacity_amplitude(prime, depth, messages):
    count = prime**depth
    sizes = [prime**power for power in range(depth + 1)]

    @lru_cache(None)
    def full(budget, total, maximum):
        if total == 0:
            return 0
        if budget == 0:
            return -np.inf
        return max(
            (sqrt(size) + full(budget - 1, total - size, maximum)
             for size in sizes if size <= min(total, maximum)),
            default=-np.inf,
        )

    return max(
        max(full(messages, total, count) for total in range(count + 1)),
        max(
            full(messages - 1, count - residue, size) + residue / sqrt(size)
            for size in sizes for residue in range(1, size + 1)
        ),
    )


def tree_amplitude(prime, depth, messages):
    @lru_cache(None)
    def score(height, budget, fallback_height):
        budget = min(budget, prime**height)
        fallback = prime**(-fallback_height / 2) if fallback_height >= 0 else 0
        if budget == 0:
            return prime**height * fallback
        if height == 0:
            return 1.0

        @lru_cache(None)
        def split(children, remaining, current_height):
            if children == 0:
                return 0
            return max(
                score(height - 1, allotment, current_height)
                + split(children - 1, remaining - allotment, current_height)
                for allotment in range(min(remaining, prime**(height - 1)) + 1)
            )

        return max(
            split(prime, budget, fallback_height),
            split(prime, budget - 1, height),
        )

    return score(depth, messages, -1)


def envelope(prime, depth, messages):
    count = prime**depth
    base = 1
    while base * prime <= messages:
        base *= prime
    if base == count:
        return 1.0
    upper = base * prime
    ratio = (messages - base) / (upper - base)
    return ((1 - ratio) * sqrt(base / count) + ratio * sqrt(upper / count)) ** 2


def check_partitions():
    sizes = [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (5, 1)]
    cases = 0
    subsets = 0
    for prime, depth in sizes:
        count = prime**depth
        for messages in range(1, count + 1):
            brute, tested = brute_amplitude(cyclic_cosets(prime, depth), count, messages)
            dynamic = tree_amplitude(prime, depth, messages)
            assert np.isclose(brute, dynamic)
            assert np.isclose(capacity_amplitude(prime, depth, messages), brute)
            fidelity = (dynamic / count) ** 2
            bound = envelope(prime, depth, messages)
            assert fidelity <= bound + 1e-12
            if (messages - 1) % (prime - 1) == 0:
                assert np.isclose(fidelity, bound)
            cases += 1
            subsets += tested
    for depth in range(1, 7):
        for messages in range(1, 2**depth + 1):
            fidelity = (tree_amplitude(2, depth, messages) / 2**depth) ** 2
            assert np.isclose(fidelity, envelope(2, depth, messages))
    assert np.isclose((tree_amplitude(3, 1, 2) / 3) ** 2, (1 + 2 / sqrt(3)) ** 2 / 9)
    for prime, depth, copies, max_messages in [(2, 1, 2, 4), (3, 1, 2, 6), (2, 2, 2, 3)]:
        cosets = sorted(affine_cosets(prime**depth, copies), key=lambda group: tuple(sorted(group)))
        count = prime**(depth * copies)
        for messages in range(1, max_messages + 1):
            brute, tested = brute_amplitude(cosets, count, messages)
            assert np.isclose(capacity_amplitude(prime, depth * copies, messages), brute)
            cases += 1
            subsets += tested
    print(f"Capacity optimum checked in {cases} cases over {subsets} selected affine families")


def prepare_coset(dimension, label_count, coset):
    lift = [coordinate for coordinate in range(dimension) if coordinate % label_count in coset]
    vector = np.zeros(dimension)
    vector[lift] = 1 / sqrt(len(lift))
    return vector


def dense_record_fidelity(dimension, label_count, record, cosets):
    """Evaluate the actual channel on all input reference blocks."""
    offset = dimension // label_count
    target = np.zeros((dimension**3, label_count))
    output = np.zeros((dimension**3, dimension**3))
    for label in range(label_count):
        b = offset * label
        a = (-b) % dimension
        start = (a * dimension + b) * dimension
        slot = slice(start, start + dimension)
        target[slot, label] = prepare_coset(dimension, label_count, {label})
        for message, coset in enumerate(cosets):
            prepared = prepare_coset(dimension, label_count, coset)
            output[slot, slot] += record[message, label] * np.outer(prepared, prepared) / label_count
    assert np.isclose(np.trace(output), 1)
    eigenvalues = np.linalg.eigvalsh(target.T @ output @ target)
    return np.sqrt(np.maximum(eigenvalues, 0)).sum() ** 2 / label_count


def check_dense_records():
    # A ternary two-message optimum uses one singleton and the entire group.
    labels = 3
    record = np.array([[1, 0, 0], [0, 1, 1]])
    cosets = [{0}, set(range(labels))]
    expected = (1 + 2 / sqrt(3)) ** 2 / 9
    assert np.isclose(dense_record_fidelity(9, labels, record, cosets), expected)

    # With four labels and three messages use one pair and two singletons.
    labels = 4
    cosets = [{0, 2}, {1}, {3}]
    record = np.array([[int(j in coset) for j in range(labels)] for coset in cosets])
    expected = (sqrt(2) + 2) ** 2 / 16
    assert np.isclose(dense_record_fidelity(8, labels, record, cosets), expected)

    noise = [0.17, 0.61, 0.22]
    labels = len(noise)
    record = np.array([[noise[(m - j) % labels] for j in range(labels)] for m in range(labels)])
    cosets = [{(message - int(np.argmax(noise))) % labels} for message in range(labels)]
    assert np.isclose(dense_record_fidelity(9, labels, record, cosets), max(noise))
    print("Dense ternary, binary, and additive-noise fidelities verified")


def check_steered_prefix():
    """Apply a fixed C Pauli readout, then select one of M shifts."""
    for dimension, labels, copies in [(4, 2, 1), (9, 3, 1), (8, 4, 1), (4, 2, 2)]:
        positions = np.indices((dimension,) * copies)
        label_vectors = list(product(range(labels), repeat=copies))
        plus = np.ones((dimension,) * copies) / sqrt(dimension**copies)
        collapsed = {}
        for outcome in label_vectors:
            mask = np.all(positions % labels == np.array(outcome).reshape(
                (copies,) + (1,) * copies), axis=0)
            collapsed[outcome] = plus * mask
            assert np.isclose(np.linalg.norm(collapsed[outcome]) ** 2, 1 / len(label_vectors))

        for budget in range(1, len(label_vectors) + 1):
            shifts = set(label_vectors[:budget])
            conditional = []
            for record in label_vectors:
                target = collapsed[record] * sqrt(len(label_vectors))
                score = 0
                for outcome, vector in collapsed.items():
                    desired = tuple((j - z) % labels for j, z in zip(record, outcome))
                    applied = desired if desired in shifts else label_vectors[0]
                    shifted = np.roll(vector, shift=applied, axis=tuple(range(copies)))
                    score += np.abs(np.vdot(target, shifted)) ** 2
                conditional.append(score)
            joint_fidelity = np.mean(np.sqrt(conditional)) ** 2
            assert np.isclose(joint_fidelity, budget / len(label_vectors))
    print("Predetermined Pauli readouts attain every steered-prefix message budget")


def apply_gate(state, gate, dimension):
    kind, first, second, coefficient = gate
    if kind == "fourier":
        return np.fft.fft(state, axis=first, norm="ortho")
    if kind == "pauli":
        return np.roll(state, coefficient, axis=first)
    if kind == "phase":
        positions = np.arange(dimension)
        phases = np.exp(1j * np.pi * positions * (positions - dimension) / dimension)
        shape = [1] * state.ndim
        shape[first] = dimension
        return state * phases.reshape(shape)
    source_indices = list(np.indices(state.shape))
    source_indices[second] = (source_indices[second] - coefficient * source_indices[first]) % dimension
    return state[tuple(source_indices)]


def check_native_branches(seed=8521):
    generator = np.random.default_rng(seed)
    tested = 0
    nonconstant = 0
    for dimension, labels, copies in [(4, 2, 1), (8, 4, 1), (9, 3, 1), (4, 2, 2)]:
        all_labels = list(product(range(labels), repeat=copies))
        for discarded in range(2):
            sites = 2 * copies + discarded
            for fixture in range(18):
                gates = []
                for _ in range(16):
                    first, second = generator.choice(sites, size=2, replace=False)
                    operation = generator.choice(["fourier", "sum", "phase", "pauli"])
                    gates.append((operation, first, second, int(generator.integers(dimension))))
                scores = []
                for record in all_labels:
                    b_values = tuple((dimension // labels) * j for j in record)
                    state = np.array(1.0)
                    for b in b_values:
                        state = np.multiply.outer(state, np.eye(dimension)[b])
                    for _ in range(copies + discarded):
                        if fixture % 3 == 0:
                            fresh = np.ones(dimension) / sqrt(dimension)
                        elif fixture % 3 == 1 and int(sqrt(dimension)) ** 2 == dimension:
                            fresh = prepare_coset(dimension, int(sqrt(dimension)), {0})
                        else:
                            fresh = np.eye(dimension)[0]
                        state = np.multiply.outer(state, fresh)
                    for gate in gates:
                        state = apply_gate(state, gate, dimension)

                    projected = state[b_values]
                    for j in record:
                        projected = np.tensordot(
                            prepare_coset(dimension, labels, {j}), projected, axes=(0, 0)
                        )
                    scores.append(float(np.sum(np.abs(projected) ** 2)))

                scores = np.asarray(scores)
                assert scores.sum() <= 1 + 1e-11
                support = [record for record, score in zip(all_labels, scores) if score > 1e-10]
                if support:
                    assert np.allclose(scores[scores > 1e-10], scores.max())
                    center = support[0]
                    differences = {tuple((j - c) % labels for j, c in zip(item, center))
                                   for item in support}
                    for left, right in product(differences, repeat=2):
                        assert tuple((a + b) % labels for a, b in zip(left, right)) in differences
                    nonconstant += int(len(support) < len(all_labels))
                tested += 1
    assert nonconstant > 0
    print(f"Uniform-on-a-coset responses checked on {tested} native circuits")


if __name__ == "__main__":
    check_partitions()
    check_dense_records()
    check_steered_prefix()
    check_native_branches()
