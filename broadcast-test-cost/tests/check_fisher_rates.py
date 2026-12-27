"""Check exact composite discrimination rates for the qutrit example."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import log1p

import numpy as np
from scipy.optimize import brentq


def lower_facet(k, population):
    """At the signed profile crossover, the lower face is affine."""
    mu = 2 - 2 / (k - 1)
    return mu * (population - (k + 1) / (2 * k)) / 3


def occupation_population(k, occupation):
    """Population of a support maximizer at the signed profile crossover."""
    mu = 2 - 2 / (k - 1)
    root = np.sqrt(occupation)
    _, eigenvectors = np.linalg.eigh(mu * np.diag(occupation) - np.outer(root, root))
    return np.dot(occupation, eigenvectors[:, -1] ** 2) / k


def kl_from_delta(prob, delta):
    """D(prob + delta || prob), evaluated without first-order cancellation."""
    def centered_term(relative_change):
        if abs(relative_change) < 1e-3:
            power = relative_change ** 2
            value = 0.0
            for n in range(2, 9):
                value += (-1) ** n * power / (n * (n - 1))
                power *= relative_change
            return value
        return (1 + relative_change) * log1p(relative_change) - relative_change

    return sum(p * centered_term(h / p) for p, h in zip(prob, delta))


def probability_rows():
    """Affine responses in population and residual coherence (P,Y)."""
    # Basis return, full-uniform return, and 2-coordinate reject.
    binary = np.array(((1.0, 0.0), (0.0, 1.0), (1 / 4, -3 / 4)))
    constants = np.array((0.0, 1 / 3, 1 / 4))
    # Choi Bell sector, remaining matched sector, and mismatched sector.
    choi = np.array(((1 / 3, 1.0), (2 / 3, -1.0), (-1.0, 0.0)))
    choi_constants = np.array((0.0, 0.0, 1.0))
    return binary, constants, choi, choi_constants


def solve_rates(k, ell):
    population = 3 / 4
    y = lower_facet(k, population) - population / 3
    gap = lower_facet(ell, population) - lower_facet(k, population)
    alpha = (1 - 2 / (ell - 1)) / 3
    tangent = np.array([1, alpha])
    binary, binary_constants, choi, choi_constants = probability_rows()
    null_low = occupation_population(ell, np.array(((ell + 2) // 2, (ell + 1) // 2, 1)))
    null_high = occupation_population(ell, np.array((ell, 1, 1)))
    assert null_low < population < null_high

    binary_p = binary_constants + binary @ (population, y)
    choi_p = choi_constants + choi @ (population, y)

    def direction(u):
        return np.array([-u, 1 - alpha * u])

    def binary_values(u):
        delta = gap * (binary @ direction(u))
        return [kl_from_delta((p, 1 - p), (h, -h)) / gap ** 2
                for p, h in zip(binary_p, delta)]

    def binary_derivative(u):
        delta = gap * (binary @ direction(u))
        changes = -(binary @ tangent)
        return np.array([dh * (log1p(h / p) - log1p(-h / (1 - p))) / gap
                         for p, h, dh in zip(binary_p, delta, changes)])

    def match(u):
        v = binary_values(u)
        return v[0] - v[1]

    # The convex maximum is globally minimal at a crossing whose
    # derivatives have opposite signs and whose third term is lower.
    binary_u = brentq(match, 0.0, 1 / alpha, xtol=1e-14)
    binary_costs = binary_values(binary_u)
    d_basis, d_flat, _ = binary_derivative(binary_u)
    assert d_basis > 0 > d_flat
    assert binary_costs[2] < min(binary_costs[0], binary_costs[1])
    mix = -d_flat / (d_basis - d_flat)

    def choi_derivative(u):
        delta = gap * (choi @ direction(u))
        return -np.dot(choi @ tangent, np.log1p(delta / choi_p)) / gap

    # Bell KL is convex and its derivative vanishes at this minimizer.
    choi_u = brentq(choi_derivative, -2, 2, xtol=1e-14)
    choi_cost = kl_from_delta(choi_p, gap * (choi @ direction(choi_u))) / gap ** 2

    # Both halfspace optima lie on the real null-set facet.
    assert all(null_low < population - gap * u < null_high
               for u in (binary_u, choi_u))
    return gap, binary_costs[0], choi_cost, mix


def check_rld():
    """Independent matrix check of the all-POVM directional upper bound."""
    rng = np.random.default_rng(70321)
    samples = np.vstack([np.eye(3), np.ones(3) / 3, rng.dirichlet(np.ones(3), 2000)])
    maximum_error = 0
    for s in samples:
        u = np.sqrt(s)
        block = np.outer(u, u)
        output = (np.eye(3) + 6 * np.diag(s) - block) / 8
        sigma = (np.eye(3) + block) / 4
        derivative = 3 * (output - sigma)
        info = np.trace(derivative @ np.linalg.solve(output, derivative))
        p = s[0] * s[1] + s[1] * s[2] + s[2] * s[0]
        q = np.prod(s)
        expected = 3 - 18 * (p - 9 * q) / (6 + 24 * p + 108 * q)
        maximum_error = max(maximum_error, abs(info - expected))
        assert info <= 3 + 1e-12
        assert abs(info - expected) < 1e-12
    print(f'2,004 independent matrix Fisher bounds checked; max error {maximum_error:.3g}')


def main():
    for k in (16, 64, 256, 1024, 4096):
        for ell in (k + 1, k + 5, 2 * k):
            gap, binary, bell, mix = solve_rates(k, ell)
            assert abs(binary - 1.5) < 4 / k
            assert abs(bell - 3.0) < 11 / k
            assert abs(mix - 0.25) < 2 / k
            print(f'{k:4d} {ell:4d} g={gap:.9g} bin/g²={binary:.8f} '
                  f'Bell/g²={bell:.8f} ratio={bell/binary:.8f} basis={mix:.8f}')
    check_rld()


if __name__ == '__main__':
    main()
