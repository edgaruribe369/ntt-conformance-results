"""Verify projective Fisher calculations, spin bins, and quadrature models."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from functools import lru_cache
from math import comb, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm


PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def basis_information(basis, scores):
    """Fisher trace of a PVM at the scalar center, in the supplied score units."""
    transformed = basis.conj().T @ scores @ basis
    diagonal = np.diagonal(transformed, axis1=1, axis2=2)
    return float(np.sum(np.abs(diagonal)**2) / basis.shape[0])


def two_copy_check():
    e00, e01, e10, e11 = np.eye(4)
    x = (e11 - e00) / sqrt(2)
    y = 1j * (e11 + e00) / sqrt(2)
    z = (e01 + e10) / sqrt(2)
    singlet = (e01 - e10) / sqrt(2)
    cartesian = np.column_stack((x, y, z, singlet))
    scores = np.array([np.kron(p, np.eye(2)) + np.kron(np.eye(2), p) for p in PAULI])
    coherent_orientation = np.ones(3) / sqrt(3)
    target = np.eye(4, dtype=complex)
    target[:3, :3] += (1j - 1) * np.outer(coherent_orientation, coherent_orientation)
    np.testing.assert_allclose(target.conj().T @ target, np.eye(4), atol=1e-14)
    np.testing.assert_allclose(basis_information(cartesian @ target, scores), 8 / 3, atol=1e-14)

    rng = np.random.default_rng(27866)
    upper_sample = 0.
    for k in range(1024):
        gaussian = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        if k % 2:
            basis = np.linalg.qr(gaussian)[0]
        else:
            scale = 10**rng.uniform(-3, 0)
            basis = target @ expm(scale * (gaussian - gaussian.conj().T))
        triplet = basis[:3]
        probabilities = np.abs(basis[3])**2
        overlap = np.diag(triplet.T @ triplet)
        formula = 2 + np.sum(probabilities**2) - np.sum(np.abs(overlap)**2)
        direct = basis_information(cartesian @ basis, scores)
        np.testing.assert_allclose(formula, direct, atol=2e-13)
        assert direct <= 8 / 3 + 1e-13
        upper_sample = max(upper_sample, direct)
    print(f"Two-copy PVM witness = {8/3:.8f}; "
          f"1,024 direct basis checks passed (largest perturbed value {upper_sample:.8f}).")


def dyadic_bins(twice_spin):
    """Group consecutive magnetic levels by dyadic distance from either pole."""
    index = 0
    while index <= twice_spin:
        side = 2 * index <= twice_spin
        distance = 1 + min(index, twice_spin - index)
        shell = 1 << (distance.bit_length() - 1)
        last = index + 1
        while last <= twice_spin and (2 * last <= twice_spin) == side:
            step_distance = 1 + min(last, twice_spin - last)
            if not shell <= step_distance < 2 * shell:
                break
            last += 1
        limit = int(np.ceil(shell**(2/3)))
        for start in range(index, last, limit):
            yield start, min(start + limit, last)
        index = last


@lru_cache(maxsize=None)
def binned_spin_information(twice_spin):
    dimension = twice_spin + 1
    spin = twice_spin / 2
    weights = np.arange(dimension) - spin
    raising = np.sqrt((spin - weights) * (spin + weights + 1))
    trace = 0.
    for start, stop in dyadic_bins(twice_spin):
        length = stop - start
        mean_z = np.mean(weights[start:stop])
        mean_transverse = np.sum(raising[start:stop-1]) / length
        trace += length * (mean_z**2 + mean_transverse**2)
    return 4 * trace / dimension


def dense_binned_information(twice_spin):
    dimension = twice_spin + 1
    spin = twice_spin / 2
    m = np.arange(dimension) - spin
    raising = np.diag(np.sqrt((spin - m[:-1]) * (spin + m[:-1] + 1)), -1)
    scores = np.array([raising + raising.T, (raising - raising.T) / 1j, 2 * np.diag(m)])
    basis = np.zeros((dimension, dimension), dtype=complex)
    for start, stop in dyadic_bins(twice_spin):
        length = stop - start
        i = np.arange(length)
        basis[start:stop, start:stop] = np.exp(2j*pi*np.outer(i, i)/length) / sqrt(length)
    np.testing.assert_allclose(basis.conj().T @ basis, np.eye(dimension), atol=5e-14)
    return basis_information(basis, scores)


def spin_multiplicities(copies):
    previous = 0
    for ell in range(copies//2 + 1):
        current = comb(copies, ell)
        twice_spin = copies - 2*ell
        yield twice_spin, current - previous
        previous = current


def divide_ceiling(numerator, denominator):
    return (numerator + denominator - 1) // denominator


def check_spin_bins_and_resource_bounds():
    for twice_spin in range(41):
        direct = dense_binned_information(twice_spin)
        np.testing.assert_allclose(binned_spin_information(twice_spin), direct, atol=3e-12)
    print("41 dense spin-sector Fisher calculations match the dyadic Fourier formulas.")

    for copies in (2, 8, 32, 128, 512, 1024):
        decomposition = list(spin_multiplicities(copies))
        dimension = 2**copies
        assert sum((q+1) * multiplicity for q, multiplicity in decomposition) == dimension
        casimir = sum(multiplicity * (q+1) * q * (q+2)
                       for q, multiplicity in decomposition)
        assert casimir == 3 * copies * dimension
        unrestricted = 3 * copies - sum(2*q * ((q+1)*m/dimension) for q, m in decomposition)
        projective = sum(binned_spin_information(q) * ((q+1)*m/dimension)
                         for q, m in decomposition)
        assert projective <= unrestricted + 2e-12
        lower = sum(m * (q//2 + 1)**2 for q, m in decomposition)
        upper = sum(m * (q+1) * divide_ceiling(q+1, 2) for q, m in decomposition)
        k_lower, k_upper = (divide_ceiling(outcomes, dimension) for outcomes in (lower, upper))
        if copies == 2:
            assert k_lower == k_upper == 2
        print(f"n={copies:4d}: dyadic PVM fraction {projective/(3*copies):.8f}; "
              f"POVM fraction {unrestricted/(3*copies):.8f}; "
              f"pure ancillary dimension bounds [{k_lower}, {k_upper}].")


def check_quadrature():
    for twice_spin in range(25):
        q = twice_spin
        dimension = q + 1
        nodes, node_weights = leggauss(divide_ceiling(q + 1, 2))
        phases = 2*pi*np.arange(dimension) / dimension
        powers = np.arange(dimension)
        scales = np.sqrt([comb(q, k) for k in powers])
        moment = np.zeros((dimension, dimension), dtype=complex)
        for node, weight in zip(nodes, node_weights):
            a = sqrt((1 + node) / 2)
            b = sqrt((1 - node) / 2)
            amplitudes = scales * a**(q-powers) * b**powers
            phases_by_power = np.exp(1j*np.outer(powers, phases))
            vectors = amplitudes[:, None] * phases_by_power
            np.testing.assert_allclose(np.sum(np.abs(vectors)**2, axis=0),
                                       np.ones(dimension), atol=2e-13)
            moment += (weight / (2 * dimension)) * vectors @ vectors.conj().T
        np.testing.assert_allclose(dimension * moment, np.eye(dimension), atol=1e-13)
    print("25 weighted coherent-state cubatures match the spin identity to numerical tolerance.")


def main():
    two_copy_check()
    check_spin_bins_and_resource_bounds()
    check_quadrature()


if __name__ == "__main__":
    main()
