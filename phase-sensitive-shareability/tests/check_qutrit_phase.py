# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Full-Hilbert SDP comparison for cyclic qutrit white-noise thresholds."""
from itertools import product
from math import cos, pi, sin, sqrt

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from check_extension_cones import full_extension_blocks, maximally_correlated, threshold


def signal(coherence):
    source = np.eye(3, dtype=complex) / 3
    for i in range(3):
        j = (i + 1) % 3
        source[i, j] = coherence
        source[j, i] = np.conj(coherence)
    assert np.linalg.eigvalsh(source)[0] > -1e-12
    return maximally_correlated(source)


def witness(alpha, theta):
    h = max(3.0, sqrt(2 * alpha))
    cyclic_cosine = cos(3 * theta)
    u = 2 / h
    y = (h * h - 1) / (h - cyclic_cosine)
    w = np.exp(1j * theta) * (-1 - 1j * sin(3 * theta) / (h - cyclic_cosine))
    return u, y, w


def phase_margin(alpha, coherence):
    beta = 3 * alpha * coherence

    def objective(theta):
        u, y, w = witness(alpha, theta)
        return u * alpha + y + 2 * np.real(np.conj(w) * beta)

    angles = np.linspace(0, 2 * pi, 201)
    sampled = [objective(theta) for theta in angles]
    minimum = min(sampled)
    for index in range(len(angles) - 1):
        left = sampled[index - 1 if index else -2]
        if sampled[index] <= min(left, sampled[index + 1]):
            step = angles[1]
            optimum = minimize_scalar(objective, bounds=(angles[index] - step, angles[index] + step),
                                      method="bounded", options={"xatol": 1e-13})
            minimum = min(minimum, optimum.fun)
    return minimum


def analytic_threshold(coherence):
    if abs(phase_margin(3.0, coherence)) <= 1e-10:
        return 0.5
    alpha = brentq(lambda x: phase_margin(x, coherence), 3, 1e5, xtol=1e-11)
    return alpha / (alpha + 3)


def real_threshold(coherence):
    c = abs(coherence)
    sign = 1 if coherence > 0 else -1
    if coherence >= 7 / 27:
        return 2 / (1 + 9 * c)
    q = (sqrt(2) + sqrt(2 + 6 * sign * c)) / (6 * c)
    return q * q / (q * q + 3)


def extension_marginal(occupation, vector):
    amplitude = np.zeros((3, 3, 3, 3), dtype=complex)
    for i, coefficient in enumerate(vector):
        histogram = list(occupation)
        histogram[i] += 1
        strings = [row for row in product(range(3), repeat=3)
                   if all(row.count(j) == histogram[j] for j in range(3))]
        for row in strings:
            amplitude[(i, *row)] = coefficient * sqrt(3 / ((occupation[i] + 1) * len(strings)))
    assert np.allclose(amplitude, amplitude.swapaxes(1, 2))
    assert np.allclose(amplitude, amplitude.swapaxes(2, 3))
    flat = amplitude.reshape(9, 9)
    return flat @ flat.conj().T


def cyclic_extension_marginal(occupation, vector):
    return sum(extension_marginal(np.roll(occupation, shift), np.roll(vector, shift))
               for shift in range(3))


def check_primal():
    pair = [(3*i + i) for i in range(3)]
    unequal = [i for i in range(9) if i not in pair]
    count = 0
    for alpha in (3.0, 3.2, 4.2, 4.5, 6, 20):
        for theta in np.linspace(0, 2*pi, 37)[:-1]:
            u, y, w = witness(alpha, theta)
            alpha_a = max(4.5, alpha)
            vector_a = np.array([sqrt(alpha_a), np.exp(-1j*theta)/sqrt(2),
                                 np.exp(1j*theta)/sqrt(2)])
            candidate_a = cyclic_extension_marginal((2, 0, 0), vector_a)
            if alpha < 4.5:
                b = (3*u + y) / 4
                matrix = np.array([[b, w, w.conjugate()],
                                   [w.conjugate(), b, w],
                                   [w, w.conjugate(), y]])
                eigenvalues, eigenvectors = np.linalg.eigh(matrix)
                assert abs(eigenvalues[0]) < 1e-10
                r = eigenvectors[:, 0]
                reflected = np.conj(r[[1, 0, 2]])
                d = (abs(r[0])**2 + abs(r[1])**2) / 4 + abs(r[2])**2
                candidate_b = (cyclic_extension_marginal((1, 1, 0), r)
                               + cyclic_extension_marginal((1, 1, 0), reflected)) / (2*d)
                alpha_b = candidate_b[0, 0].real - 1
                assert alpha_b <= 3 + 1e-10
                mix = (alpha - alpha_b) / (alpha_a - alpha_b)
                assert -1e-10 < mix <= 1
                state = mix*candidate_a + (1-mix)*candidate_b
            else:
                state = candidate_a
            beta = state[0, 4]
            expected = maximally_correlated(np.eye(3, dtype=complex) * (alpha + 1))
            for i in range(3):
                j = (i + 1) % 3
                expected[pair[i], pair[j]] = beta
                expected[pair[j], pair[i]] = np.conj(beta)
            expected[unequal, unequal] = 1
            assert np.allclose(state, expected, atol=1e-10)
            assert abs(u*alpha + y + 2*np.real(np.conj(w)*beta)) < 1e-10
            count += 1
    print(f"Verified {count} direct partial traces at exposed boundary points")


def check():
    blocks = list(full_extension_blocks(3, 3))
    real = [1/12, 1/6, 7/27, .28, 1/3, -1/12, -1/6]
    complex_values = [.15 * np.exp(1j * phase) for phase in (.2, .4, .6, .8, 1.0)]
    omega = np.exp(2j * pi / 3)
    complex_values.extend([(0.93 + 0.05 * omega + 0.02 * omega**2) / 3,
                           (0.78 + 0.20 * omega + 0.02 * omega**2) / 3,
                           (0.57 + 0.40 * omega + 0.03 * omega**2) / 3])
    for coherence in real + complex_values:
        expected = analytic_threshold(coherence)
        if isinstance(coherence, float):
            assert abs(expected - real_threshold(coherence)) < 2e-9
        lower, upper, iterations = threshold(signal(coherence), 3, blocks, 3)
        assert lower - 2e-8 <= expected <= upper + 2e-8, (coherence, lower, expected, upper)
        print(f"coherence={coherence}, analytic={expected:.10f}, "
              f"full=[{lower:.10f}, {upper:.10f}], cuts={iterations}", flush=True)
    print(f"Verified {len(real + complex_values)} cases")


if __name__ == "__main__":
    check()
    check_primal()
