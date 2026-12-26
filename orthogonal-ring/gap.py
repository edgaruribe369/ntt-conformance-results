"""Exact unequal-overlap example and seeded direct tensor checks."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from fractions import Fraction
from math import prod, sqrt

import numpy as np

from graphs import support_projectors, tensor
from orthogonal import cut_indices


def check(condition):
    if not condition:
        raise ArithmeticError("Gap or weighted example check failed")


def gram_entries(cosines_squared):
    first, second, *middle, penultimate, last = cosines_squared
    left_tail = prod([*middle, penultimate, last])
    right_tail = prod([first, second, *middle])
    left = 1 - second * left_tail
    right = 1 - penultimate * right_tail
    a = (1 - second) * left_tail / left
    b = (1 - penultimate) * right_tail / right
    d_squared = (1 - first) * (1 - last) / (left * right)
    return a, b, d_squared


def exact_example():
    a, b, d_squared = gram_entries(
        [Fraction(3, 5)**2, Fraction(4, 5)**2,
         Fraction(5, 13)**2, Fraction(12, 13)**2]
    )
    check((a, b, d_squared) ==
          (Fraction(1296, 26257), Fraction(20736, 102025),
           Fraction(11424400, 107154817)))
    left = Fraction(4, 5) - (1 + a) / 2
    right = Fraction(4, 5) - (1 + b) / 2
    check(left > 0 and left * right > d_squared / 4)

    rotation_squared = Fraction(2 * 14**2, 1250**2)
    leftover = Fraction(1, 10) - rotation_squared
    check(leftover > 0 and leftover**2 > 4 * rotation_squared * Fraction(99, 10))
    print("Exact odd-ring deficit and positive-overlap certificate passed")


def tensor_checks():
    rng = np.random.default_rng(6312)
    for n in (5, 7, 9):
        cuts = cut_indices(n)
        for _ in range(40):
            c = np.r_[0, rng.uniform(0.05, 0.95, n - 1)]
            a, b, d_squared = gram_entries(list(c[1:]**2))
            gram = np.array([[1 + a, sqrt(d_squared)],
                             [sqrt(d_squared), 1 + b]]) / 2
            eps = 1 - np.linalg.eigvalsh(gram)[-1]
            delta = eps - n * eps**2 / 2 if eps < 1/n else 1/(2*n)
            left = np.tile([1., 0.], (n, 1))
            right = np.column_stack([c, np.sqrt(1-c**2)])
            branches = np.stack([tensor(left), tensor(right)], axis=1)
            response = np.zeros_like(branches, dtype=complex)
            for i, indices in enumerate(cuts):
                j = (i + 1) % n
                pair = np.stack([tensor(left[[i, j]]), tensor(right[[i, j]])], axis=1)
                basis = np.linalg.qr(pair, mode="complete")[0]
                raw = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))
                unitary = np.linalg.qr(raw)[0]
                local_map = basis[:, 2:] @ unitary @ basis[:, :2].T
                for branch in range(2):
                    response[indices, branch] += local_map @ branches[indices, branch]
            peak = np.linalg.eigvalsh(response.conj().T @ response)[-1]
            check(peak <= 2*n - delta + 1e-11)
    print("120 odd-ring deficit tensor comparisons passed")


def weighted_example():
    pi = np.array([1/4, 0, 1/4, 0, 1/2])
    t = np.array([1/4, 1/2, 1/2, 1/4, 3/4])
    q = pi + np.roll(pi, -1)
    normalizer = np.sum(t*np.sqrt(q))
    p = t*np.sqrt(q)/normalizer
    m = 1/normalizer
    degrees = t + np.roll(t, 1)
    check(np.all(degrees <= 1) and np.all(degrees[pi > 0] == 1))
    check(abs(np.sum(p*np.sqrt(q)) - m) < 1e-15)
    check(abs(np.sum(p**2/t) - m*m) < 1e-15)
    edges = [(i, (i+1) % 5) for i in range(5)]
    c = np.array([0., 3/5, 4/5, 5/13, 12/13])
    frames = support_projectors(c, edges)
    check(np.linalg.eigvalsh(np.tensordot(t, frames, axes=1))[-1] < 1 + 1e-12)
    print(f"Unequal probability product benchmark {m:.11f} checked")


if __name__ == "__main__":
    exact_example()
    tensor_checks()
    weighted_example()
