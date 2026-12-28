"""Independent checks of compact Gaussian profiles and polar spin readout."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from dataclasses import dataclass
from functools import lru_cache
from math import ceil, comb, floor, fsum, pi, sqrt

import mpmath as mp
import numpy as np


@dataclass(frozen=True)
class Profile:
    radius: int
    variance: float
    coefficient: str
    energy_gap: str
    scale: float


def compact_cutoff(x, radius):
    """Even C² cutoff, with a quintic taper over the outer unit strip."""
    remaining = np.clip(radius - np.abs(x), 0, 1)
    return remaining**3 * (10 - 15 * remaining + 6 * remaining**2)


def before_periodization(x, radius, variance):
    """Return the Gaussian and the cutoff with its first derivative."""
    density = mp.exp(-x*x / (2 * variance)) / mp.sqrt(2 * mp.pi * variance)
    if abs(x) >= radius:
        return density, mp.mpf("0"), mp.mpf("0")
    if abs(x) <= radius - 1:
        return density, mp.mpf("1"), mp.mpf("0")
    remaining = radius - abs(x)
    cutoff = remaining**3 * (10 - 15 * remaining + 6 * remaining**2)
    slope = -30 * mp.sign(x) * remaining**2 * (1 - remaining)**2
    return density, cutoff, slope


@lru_cache(maxsize=None)
def moments(radius):
    """Integrate on one period after splitting the full profile into shifts."""
    if radius < 1:
        raise ValueError("radius must be a positive integer")
    with mp.workdps(max(46, 2*radius + 30)):
        variance = radius / (2 * mp.sqrt(2) * mp.pi)

        @lru_cache(maxsize=None)
        def integrands(t):
            site_data = [(t+k, *before_periodization(t+k, radius, variance))
                         for k in range(-radius, radius)]
            norm = mp.fsum(p * w*w for _, p, w, _ in site_data)
            inner = mp.fsum(p * w * (w1 - x*w/(2*variance)) for x, p, w, w1 in site_data)
            position = mp.fsum(p * (x*w)**2 for x, p, w, _ in site_data) / norm
            kinetic = (
                mp.fsum(p * (w1 - x*w/(2*variance))**2 for x, p, w, w1 in site_data) / norm
                - (inner / norm)**2
            )
            gap = (2 * variance / norm
                   * mp.fsum(p * (w1 - w*inner/norm)**2 for _, p, w, w1 in site_data))
            return kinetic, position, gap

        cuts = [0, mp.mpf("0.5"), 1]
        kinetic, position, energy_gap = [
            mp.quad(lambda x: integrands(x)[i], cuts) for i in range(3)
        ]
        leading = 2 * mp.sqrt(kinetic * position)
        energy_direct = 2*variance*kinetic + position/(2*variance) - 1
        assert leading > 1
        assert abs(energy_direct / energy_gap - 1) < mp.mpf("1e-12")
        return Profile(
            radius, float(variance), mp.nstr(leading, mp.mp.dps - 6),
            mp.nstr(energy_gap, 15), float((position / kinetic)**mp.mpf("0.25")),
        )


def raw_window(x, profile):
    return np.exp(-x**2 / (4 * profile.variance)) * compact_cutoff(x, profile.radius)


def windows(weights, j, profile):
    """Yield consecutive support indices and normalized samples."""
    radius = profile.radius
    chart = profile.scale * sqrt(j + 1) * np.arcsin(weights / (j + 1))
    fractions = chart - np.floor(chart)
    shifts = fractions[:, None] + np.arange(-radius, radius)[None, :]
    denominator = np.sqrt(np.sum(raw_window(shifts, profile)**2, axis=1))
    for center in range(floor(chart[0]) - radius + 1, ceil(chart[-1]) + radius):
        lo = np.searchsorted(chart, center - radius, side="right")
        hi = np.searchsorted(chart, center + radius, side="left")
        if hi > lo:
            piece = slice(lo, hi)
            yield piece, raw_window(chart[piece] - center, profile) / denominator[piece]


def spin_fisher(two_j, profile, dense=False):
    """Return the conditional Fisher diagonal and frame size."""
    j = two_j / 2
    dimension = two_j + 1
    weights = np.arange(dimension) - j
    ladder = np.sqrt((j - weights[:-1]) * (j + weights[:-1] + 1))
    diagonal = np.zeros(3)
    coverage = np.zeros(dimension)
    effects, frame_size = [], 0
    for support, taper in windows(weights, j, profile):
        length = len(taper)
        mass = taper @ taper
        axial_score = taper**2 @ weights[support]
        ladder_score = (taper[1:] * taper[:-1]) @ ladder[support.start:support.stop - 1]
        diagonal[2] += 4 * axial_score**2 / (dimension * mass)
        transverse = 4 * ladder_score**2 / (dimension * mass)
        if length == 2:
            diagonal[0] += transverse
        elif length > 2:
            diagonal[:2] += transverse / 2
        frame_size += length
        coverage[support] += taper**2
        if dense:
            rows = np.arange(length)
            fourier = np.exp(2j * np.pi * np.outer(rows, rows) / length) / sqrt(length)
            block = np.zeros((dimension, length), dtype=complex)
            block[support] = taper[:, None] * fourier
            effects.append(block)
    np.testing.assert_allclose(coverage, 1, atol=5e-15, rtol=0)
    assert frame_size <= 2 * profile.radius * dimension
    assert np.sum(diagonal) <= 4 * j**2 + 2e-11 * dimension
    if dense:
        vectors = np.hstack(effects)
        np.testing.assert_allclose(vectors @ vectors.conj().T, np.eye(dimension), atol=1e-13)
        plus = np.diag(ladder, -1)
        pauli = np.array([plus + plus.T, (plus - plus.T) / 1j, 2 * np.diag(weights)])
        numerators = np.einsum("im,aij,jm->am", vectors.conj(), pauli, vectors).real
        outcome_norms = np.sum(np.abs(vectors)**2, axis=0)
        actual = (numerators / outcome_norms) @ numerators.T / dimension
        np.testing.assert_allclose(actual, np.diag(diagonal), atol=2e-11)
    return diagonal, frame_size


def copies(n, profile):
    """Average over exact Schur multiplicity weights, with a bounded tail."""
    dimension = 2**n
    previous, mass, discarded = 0, 0, 0
    actual, optimum, size = [], [], []
    for k in range(n // 2 + 1):
        two_j = n - 2 * k
        choose = comb(n, k)
        multiplicity = choose - previous
        previous = choose
        weight = (two_j + 1) * multiplicity
        mass += weight
        probability = weight / dimension
        if probability < 1e-24:
            discarded += weight
            continue
        diag, frame_count = spin_fisher(two_j, profile)
        actual.append(probability * (two_j * (two_j + 2) - fsum(diag)))
        optimum.append(probability * 2 * two_j)
        size.append(probability * frame_count / (two_j + 1))
    assert mass == dimension
    assert n * (n + 2) * (discarded / dimension) < 1e-13
    return fsum(actual), fsum(optimum), fsum(size)


def main():
    print("Leading deficit coefficients for C² cutoff Gaussian profiles:")
    profiles = []
    for radius in (1, 2, 4, 8, 16, 32):
        profile = moments(radius)
        profiles.append(profile)
        with mp.workdps(2*radius + 30):
            gap = mp.mpf(profile.coefficient) - 1
            print(f"  R={radius:2}  beta={profile.scale:.8f}  kappa−1={mp.nstr(gap, 10)}"
                  f"  oscillator gap={mp.nstr(mp.mpf(profile.energy_gap), 10)}"
                  f"  rate={float(-mp.log(gap)/radius):.8f}", flush=True)
    with mp.workdps(100):
        assert all(mp.mpf(p.coefficient) > mp.mpf(q.coefficient)
                   for p, q in zip(profiles, profiles[1:]))
    for profile in profiles[:3]:
        for two_j in range(28):
            spin_fisher(two_j, profile, dense=True)
    print("84 dense Parseval, outcome-count and full Fisher-matrix checks passed.")
    for profile in profiles[:4]:
        for two_j in (128, 1024, 8192):
            j = two_j / 2
            diagonal, _ = spin_fisher(two_j, profile)
            ratio = (4 * j * (j + 1) - fsum(diagonal)) / (4 * j)
            print(f"  R={profile.radius:2}  j={j:7.1f}  deficit ratio={ratio:.8f}")
        for n in (128, 1024, 4096):
            actual, optimum, effective_size = copies(n, profile)
            print(f"  R={profile.radius:2}  n={n:4}  deficit ratio={actual/optimum:.8f}"
                  f"  trace fraction={1-actual/(3*n):.8f}  effect ratio={effective_size:.8f}")
    print(f"Predicted large-radius exponential rate: {sqrt(2)*pi:.8f}")


if __name__ == "__main__":
    main()
