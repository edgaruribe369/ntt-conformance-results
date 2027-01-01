#!/usr/bin/env python3
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Independently check the dilation bound against all 360 two-qutrit stabilizers."""

from itertools import product

import numpy as np

P = 3
D = P**2
LABELS = list(product(range(P), repeat=2))
VALUES = np.array(LABELS)
INDEX = {x: i for i, x in enumerate(LABELS)}
ROOT = np.exp(2j * np.pi / P)


def dilate(projector, transform):
    """Permute matrix positions by preserving midpoint and transforming difference."""
    output = np.zeros_like(projector)
    for i, x in enumerate(VALUES):
        for j, y in enumerate(VALUES):
            center = (x + y) * 2
            difference = transform @ ((x - y) * 2)
            a = INDEX[tuple((center + difference) % P)]
            b = INDEX[tuple((center - difference) % P)]
            output[a, b] = projector[i, j]
    return output


def exact_pure_state_list():
    states = [row for row in np.eye(D, dtype=complex)]
    for direction in [np.array((1, m)) for m in range(P)] + [np.array((0, 1))]:
        transversal = np.array((0, 1)) if direction[0] else np.array((1, 0))
        for line, quadratic, linear in product(range(P), repeat=3):
            amplitudes = np.zeros(D, dtype=complex)
            for t in range(P):
                index = INDEX[tuple((line * transversal + t * direction) % P)]
                amplitudes[index] = ROOT ** ((quadratic * t**2 + linear * t) % P) / np.sqrt(P)
            states.append(amplitudes)
    for xx, xy, yy, lx, ly in product(range(P), repeat=5):
        phases = np.array([(xx*x*x + xy*x*y + yy*y*y + lx*x + ly*y) % P for x, y in LABELS])
        states.append(ROOT ** phases / np.sqrt(D))
    assert len(states) == 360
    return np.array(states)


def main():
    rng = np.random.default_rng(90720)
    states = exact_pure_state_list()
    maps = (np.array([[0, -1], [1, 0]]), np.array([[1, 1], [1, -1]]))
    for transform in maps:
        compatible = []
        for state in states:
            projector = np.outer(state, state.conj())
            matrix = dilate(projector, transform)
            if min(np.linalg.eigvalsh(matrix)) >= -1e-12:
                compatible.append(state)
        compatible = np.array(compatible)
        threshold = (1 - 1 / P) / (2 * P + 1)**2
        certified_examples = 0
        for _ in range(10):
            state = compatible[rng.integers(len(compatible))]
            random_vector = rng.normal(size=D) + 1j * rng.normal(size=D)
            random_vector /= np.linalg.norm(random_vector)
            for epsilon in (0, 1e-5, 1e-4, 1e-3, 1e-2, .1, 1):
                mixture = state + epsilon * random_vector
                mixture /= np.linalg.norm(mixture)
                matrix = dilate(np.outer(mixture, mixture.conj()), transform)
                norm = np.sum(np.abs(np.linalg.eigvalsh(matrix)))
                delta = 1 - 1 / norm**2
                lower_bound = 1 - 4 * P**2 * delta
                assert np.max(np.abs(states.conj() @ mixture)**2) + 1e-11 >= lower_bound
                if delta < threshold:
                    assert np.max(np.abs(compatible.conj() @ mixture)**2) + 1e-11 >= lower_bound
                    certified_examples += 1
        assert certified_examples >= 30
        print(f"{len(compatible)} compatible stabilizers, {certified_examples} certified perturbations")


if __name__ == "__main__":
    main()
