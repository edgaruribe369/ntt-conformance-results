#!/usr/bin/env python3
"""Independently check balanced probes, metric bounds, and finite face rates."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np
from scipy.optimize import brentq


def output(d, population, coherence_score, probe):
    """Output of the axisymmetric channel from its coordinate action."""
    coherence = d * coherence_score / (d - 1)
    off_basis = (1 - population) / (d - 1)
    diagonal = (population - off_basis - coherence) * np.abs(probe) ** 2
    return coherence * np.outer(probe, probe.conj()) + np.diag(diagonal + off_basis)


def tangent(d, probe, dp, dy):
    """Differentiate the independent coordinate action."""
    dc = d * dy / (d - 1)
    db = -dp / (d - 1)
    diagonal = (dp - db - dc) * np.abs(probe) ** 2 + db
    return dc * np.outer(probe, probe.conj()) + np.diag(diagonal)


def weyl_output(d, population, coherence_score, probe):
    """Independently sum the Weyl unitaries with their grouped weights."""
    bell = coherence_score + population / d
    density = np.zeros((d, d), dtype=complex)
    for shift in range(d):
        for phase in range(d):
            if shift:
                weight = (1 - population) / (d * (d - 1))
            elif phase:
                weight = (population - bell) / (d - 1)
            else:
                weight = bell
            state = np.roll(probe * np.exp(2j * np.pi * phase * np.arange(d) / d), shift)
            density += weight * np.outer(state, state.conj())
    return density


def metric_values(state, slope):
    """Compute RLD and BKM from an independent eigenbasis."""
    eigenvalues, eigenvectors = np.linalg.eigh(state)
    entries = eigenvectors.conj().T @ slope @ eigenvectors
    squared = np.abs(entries) ** 2
    left = eigenvalues[:, None]
    right = eigenvalues[None, :]
    relative = (left - right) / right
    multiplier = np.ones_like(relative)
    mask = np.abs(relative) > 1e-8
    multiplier[mask] = np.log1p(relative[mask]) / relative[mask]
    multiplier[~mask] = 1 - relative[~mask] / 2 + relative[~mask] ** 2 / 3
    rld = np.sum(squared / left)
    bkm = np.sum(squared * multiplier / right)
    return float(rld), float(bkm)


def elementaries(s):
    """Elementary symmetric polynomials via multiplication of linear factors."""
    values = np.zeros(len(s) + 1)
    values[0] = 1
    for i, prob in enumerate(s):
        values[1:i + 2] += prob * values[:i + 1]
    return values


def polynomial_rld(d, s):
    """Evaluate the symmetric-polynomial RLD deficit."""
    width = d * (d - 1)
    vals = elementaries(s)
    weighted = vals[2:] * width ** np.arange(1.0, d)
    orders = np.arange(2.0, d + 1)
    numerator = np.sum(weighted * (orders ** 2 - (d + 1 / d) * orders + d - 1))
    ratio = np.sum(s / (1 + width * s))
    normalization = np.prod(1 + width * s) * (1 - ratio)
    return d + d ** 2 * (d + 1) * numerator / ((d - 1) ** 3 * normalization)


def scalar_perspectives(x):
    lp = np.log1p(x)
    return (1 + x) * lp - x, x - lp


def geometric_rates(state, slope, displacement):
    eigs, vecs = np.linalg.eigh(state)
    invroot = (vecs / np.sqrt(eigs)) @ vecs.conj().T
    reference_rates, reference_vecs = np.linalg.eigh(invroot @ slope @ invroot)
    weights = np.real(np.diag(reference_vecs.conj().T @ state @ reference_vecs))
    plus, minus = scalar_perspectives(displacement * reference_rates)
    return np.array((weights @ plus, weights @ minus))


def grouped_kl(q, p):
    return float(p @ scalar_perspectives((q - p) / p)[0])


def signed_face(n, d, population):
    mu = 2 - 2 * (d - 2) / (n - 1)
    return mu * (population - (n + 1) / (2 * n)) / d


def occupancy_endpoint(d, n, balanced):
    mu = 2 - 2 * (d - 2) / (n - 1)
    counts = np.ones(d)
    if balanced:
        counts[:2] = [(n + 2) // 2, (n + 1) // 2]
    else:
        counts[0] = n
    roots = np.sqrt(counts)
    matrix = mu * np.diag(counts) - np.outer(roots, roots)
    _, vectors = np.linalg.eigh(matrix)
    return float(counts @ (vectors[:, -1] ** 2) / n)


def check_balanced_metrics():
    rng = np.random.default_rng(623951)
    metric_error = 0.0
    worst_geometric_excess = 0.0
    count = 0
    displaced_count = 0
    for d in range(3, 19):
        population = d / (d + 1)
        coherence_score = (population - 1) / d
        basis = np.eye(d)[0]
        uniform = np.ones(d) / np.sqrt(d)
        displacements = np.array([-0.08, -0.015, -0.001, 0.001, 0.015, 0.08]) / d
        basis_r = output(d, population, coherence_score, basis)
        basis_slope = tangent(d, basis, population, -population)
        reference = np.array([geometric_rates(basis_r, basis_slope, step)
                              for step in displacements])
        probes = [basis, uniform]
        for concentration in (0.12, 1.0, 14.0):
            draws = rng.dirichlet(np.full(d, concentration), size=24)
            phases = rng.uniform(0, 2 * np.pi, size=(len(draws), d))
            probes.extend(np.sqrt(draws) * np.exp(1j * phases))
        for width in range(2, d):
            partial = np.zeros(d)
            partial[:width] = 1 / np.sqrt(width)
            probes.append(partial)
        for index, probe in enumerate(probes):
            state = output(d, population, coherence_score, probe)
            slope = tangent(d, probe, population, -population)
            if d <= 8 and index < 6:
                assert np.max(np.abs(state - weyl_output(d, population, coherence_score, probe))) < 3e-14
            rld, bkm = metric_values(state, slope)
            check = polynomial_rld(d, np.abs(probe) ** 2)
            metric_error = max(metric_error, abs(rld - check))
            assert abs(rld - check) < 4e-11
            assert bkm <= rld + 4e-12 and rld <= d + 4e-12
            if index < 2:
                assert abs(d - rld) < 4e-12 and abs(d - bkm) < 4e-12
            else:
                assert rld < d
            current = np.array([geometric_rates(state, slope, step) for step in displacements])
            worst_geometric_excess = max(worst_geometric_excess, float(np.max(current - reference)))
            assert np.max(current - reference) < 3e-14
            count += 1
            displaced_count += 2 * len(displacements)
    print(f"{count} phased, sparse, and balanced probes verified in d=3..18.")
    print(f"Direct-eigenbasis versus polynomial RLD maximum deviation: {metric_error:.3g}.")
    print(f"{displaced_count} finite geometric rates checked; largest excess over basis: {worst_geometric_excess:.3g}.")


def logit(p):
    return np.log(p) - np.log1p(-p)


def check_signed_rates():
    count = 0
    worst_limit_error = 0.0
    for d in range(3, 13):
        population = d / (d + 1)
        local_coeff = d / 2
        bell_coeff = d * d * (d + 1) / (2 * (d * d - 2 * d + 3))
        limit = bell_coeff / local_coeff
        for k in (32 * d, 192 * d, 1024 * d):
            for stride in (1, 11, 2 * k):
                ell = k + stride
                initial_f = signed_face(k, d, population)
                later_f = signed_face(ell, d, population)
                gap = later_f - initial_f
                p = np.array((initial_f, population - initial_f, 1 - population))
                lo, hi = [occupancy_endpoint(d, ell, balanced) for balanced in (True, False)]
                assert lo < population - 4 * gap < population + 4 * gap < hi
                mu = 2 - 2 * (d - 2) / (ell - 1)
                derivative = np.array((mu / d, 1 - mu / d, -1))

                def face_q(parameter):
                    f = signed_face(ell, d, parameter)
                    return np.array((f, parameter - f, 1 - parameter))

                def bell_derivative(parameter):
                    return derivative @ np.log1p((face_q(parameter) - p) / p)

                def uniform_prob(parameter):
                    return 1 / d + signed_face(ell, d, parameter) - parameter / d

                local_u = 1 / d + initial_f - population / d
                basis_weight = 1 / (d + 1)

                def binary_derivative(parameter):
                    dp = basis_weight * (logit(parameter) - logit(population))
                    dy = (1 - basis_weight) * (mu - 1) / d
                    return dp + dy * (logit(uniform_prob(parameter)) - logit(local_u))

                domain = (population - 4 * gap, population + 4 * gap)
                bell_argmin = brentq(bell_derivative, *domain, xtol=2e-15)
                bin_argmin = brentq(binary_derivative, *domain, xtol=2e-15)
                q = face_q(bell_argmin)
                bell = grouped_kl(q, p)

                def ber(value, baseline):
                    return grouped_kl(np.array((value, 1 - value)), np.array((baseline, 1 - baseline)))

                local = basis_weight * ber(bin_argmin, population)
                local += (1 - basis_weight) * ber(uniform_prob(bin_argmin), local_u)
                assert abs(bell / (gap ** 2 * bell_coeff) - 1) < 6 * d / k
                assert abs(local / (gap ** 2 * local_coeff) - 1) < 6 * d / k
                assert abs(bell_argmin - population) < 4 * gap
                worst_limit_error = max(worst_limit_error, abs(bell / local - limit))
                count += 1
                if k == 1024 * d and stride == 1 and d in (3, 4, 6, 12):
                    print(f"d={d}: Bell / recorded binary rate {bell / local:.8f}, leading {limit:.8f}.")
    print(f"{count} signed windows independently optimized; largest ratio deviation: {worst_limit_error:.4g}.")


def main():
    check_balanced_metrics()
    check_signed_rates()


if __name__ == "__main__":
    main()
