"""Finite-spin validation of a compact Gaussian Fourier-frame readout."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from functools import lru_cache
from math import asin, asinh, ceil, comb, floor, fsum, pi, sqrt
import sys
import unittest

import numpy as np


WINDOW_STEP = 1.0
WINDOW_RADIUS = 6.0


def raw_profile(t):
    """A Gaussian multiplied by a compact C¹ taper."""
    radius = np.abs(t)
    taper = np.ones_like(t)
    taper_derivative = np.zeros_like(t)
    transition = (radius > 4.0) & (radius < WINDOW_RADIUS)
    angle = (pi / 4.0) * (radius[transition] - 4.0)
    taper[transition] = np.cos(angle) ** 2
    taper_derivative[transition] = -(pi / 4.0) * np.sin(2.0 * angle) * np.sign(t[transition])
    taper[radius >= WINDOW_RADIUS] = 0.0
    gaussian = np.exp(-t * t / 4.0)
    return gaussian * taper, gaussian * (taper_derivative - t * taper / 2.0)


@lru_cache(maxsize=1)
def normalized_moments():
    t = np.linspace(-WINDOW_RADIUS, WINDOW_RADIUS, 16385)
    raw, derivative = raw_profile(t)
    squared_sum = np.zeros_like(t)
    squared_sum_derivative = np.zeros_like(t)
    n = ceil((2.0 * WINDOW_RADIUS) / WINDOW_STEP)
    for index in range(-n, n + 1):
        translate, translate_derivative = raw_profile(t - index * WINDOW_STEP)
        squared_sum += WINDOW_STEP * translate * translate
        squared_sum_derivative += 2.0 * WINDOW_STEP * translate * translate_derivative
    root = np.sqrt(squared_sum)
    profile = raw / root
    slope = (derivative - 0.5 * raw * squared_sum_derivative / squared_sum) / root
    mass = np.trapezoid(profile * profile, t)
    moment = np.trapezoid(t * t * profile * profile, t)
    energy = np.trapezoid(slope * slope, t)
    return float(mass), float(moment), float(energy)


def limiting_cost(w, z):
    """Evaluate the uniform directional average in closed form."""
    if z == w:
        return w
    if z > w:
        delta = sqrt(w * (z - w))
        return 0.5 * (w + w * z / delta * asin(delta / sqrt(w * z)))
    delta = sqrt(w * (w - z))
    return 0.5 * (w + w * z / delta * asinh(delta / sqrt(w * z)))


def chart_positions(two_j, w, z):
    """Integrate the spin chart in its smooth arcsine coordinate."""
    j = two_j / 2.0
    _, moment, energy = normalized_moments()
    t_sites = np.arcsin(np.arange(-j, j + 1.0) / (j + 1.0))
    t = np.linspace(t_sites[0], t_sites[-1], max(8193, two_j + 1))
    u = np.sin(t)
    beta = ((w * u * u + z * (1.0 - u * u)) * moment / (w * energy)) ** 0.25
    increments = 0.5 * (beta[:-1] + beta[1:]) * np.diff(t)
    chart = sqrt(j + 1.0) * np.r_[0.0, np.cumsum(increments)]
    return np.interp(t_sites, t, chart)


def windows(two_j, w, z):
    """Return compact support intervals and the pointwise normalized amplitudes."""
    chart = chart_positions(two_j, w, z)
    coverage = np.zeros(two_j + 1)
    multiplicity = np.zeros(two_j + 1, dtype=np.int64)
    result = []
    first_center = floor((chart[0] - WINDOW_RADIUS) / WINDOW_STEP)
    last_center = ceil((chart[-1] + WINDOW_RADIUS) / WINDOW_STEP)
    for index in range(first_center, last_center + 1):
        center = index * WINDOW_STEP
        lo = int(np.searchsorted(chart, center - WINDOW_RADIUS, side="right"))
        hi = int(np.searchsorted(chart, center + WINDOW_RADIUS))
        if lo == hi:
            continue
        amplitude, _ = raw_profile(chart[lo:hi] - center)
        result.append((lo, hi, amplitude))
        coverage[lo:hi] += amplitude * amplitude
        multiplicity[lo:hi] += 1
    frames = [(lo, hi, amplitude / np.sqrt(coverage[lo:hi]))
              for lo, hi, amplitude in result]
    return frames, int(multiplicity.max())


def weighted_score(two_j, w, z):
    """Compute the trace deficit over the exact compact Fourier frame."""
    j = two_j / 2.0
    d = two_j + 1
    weights = np.arange(d, dtype=float) - j
    ladder = np.sqrt(np.arange(two_j, 0, -1, dtype=float) * np.arange(1, d))
    frame, overlap = windows(two_j, w, z)
    frame_mass = np.zeros(d)
    weighted_loss = 0.0
    for lo, hi, amplitude in frame:
        squared = amplitude * amplitude
        frame_mass[lo:hi] += squared
        mass = squared.sum()
        positions = weights[lo:hi]
        mean = np.dot(squared, positions) / mass
        axial_variance = np.dot(squared, (positions - mean) ** 2) / mass
        radial_mean = np.dot(ladder[lo:hi - 1], amplitude[:-1] * amplitude[1:]) / mass
        transverse_variance = j * (j + 1.0) - np.dot(squared, positions ** 2) / mass - radial_mean ** 2
        weighted_loss += mass * (w * transverse_variance + z * axial_variance)
    return weighted_loss / (d * j), np.max(np.abs(frame_mass - 1.0)), overlap


def independent_copy_cost(n, w, z):
    """Average spin costs under the exact tracial Schur law."""
    dimension = 2 ** n
    casimir = 0
    mass = 0
    sectors = []
    previous = 0
    for k in range(n // 2 + 1):
        count = comb(n, k)
        two_j = n - 2 * k
        weight = (two_j + 1) * (count - previous)
        mass += weight
        casimir += two_j * (two_j + 2) * weight
        previous = count
        if two_j:
            sectors.append((two_j, weight * two_j))
    assert mass == dimension and casimir == 3 * n * dimension
    weight_sum = sum(weight for _, weight in sectors)
    average = fsum((weight / weight_sum) * weighted_score(two_j, w, z)[0]
                   for two_j, weight in sectors)
    return average


class AxialChecks(unittest.TestCase):
    def test_normalized_profile_and_closed_form_bound(self):
        mass, moment, energy = normalized_moments()
        self.assertAlmostEqual(mass, 1.0, places=13)
        self.assertGreaterEqual(moment * energy, 0.25 - 1e-12)
        self.assertLess(moment * energy, 0.251)
        points, weight = np.polynomial.legendre.leggauss(96)
        for w, z in ((2., 2.), (1., 4.), (4., 1.), (1., 16.)):
            numerical = np.dot(weight, np.sqrt(w * w * points ** 2 + w * z * (1 - points ** 2))) / 2
            self.assertAlmostEqual(limiting_cost(w, z), numerical, places=12)

    def test_dense_frame_and_fisher_loss(self):
        for two_j in (2, 5, 12, 17):
            j = two_j / 2.0
            d = two_j + 1
            w, z = 2.0, 5.0
            windows_here, _ = windows(two_j, w, z)
            resolution = np.zeros((d, d), dtype=complex)
            weighted_loss = 0.0
            h = np.full(d, j * (j + 1) * w) + (z - w) * (np.arange(d) - j) ** 2
            plus = np.diag(np.sqrt(np.arange(two_j, 0, -1) * np.arange(1, d)), -1)
            operators = np.array([(plus + plus.T) / 2., (plus - plus.T) / 2j,
                                  np.diag(np.arange(d) - j)])
            for lo, hi, amplitude in windows_here:
                width = hi - lo
                for mode in range(width):
                    v = np.zeros(d, dtype=complex)
                    v[lo:hi] = amplitude * np.exp(2j * pi * mode * np.arange(width) / width) / sqrt(width)
                    resolution += np.outer(v, v.conjugate())
                    norm_square = np.vdot(v, v).real
                    spin_mean = np.einsum("i,kij,j->k", v.conjugate(), operators, v).real / norm_square
                    weighted_loss += np.dot(np.abs(v) ** 2, h) - norm_square * np.dot([w, w, z], spin_mean ** 2)
            np.testing.assert_allclose(resolution, np.eye(d), atol=6e-13, rtol=0.0)
            result, residual, overlap = weighted_score(two_j, w, z)
            self.assertAlmostEqual(result, weighted_loss / (d * j), places=11)
            self.assertLess(residual, 6e-13)
            self.assertLessEqual(overlap, ceil(2 * WINDOW_RADIUS / WINDOW_STEP))

    def test_bulk_accuracy(self):
        for w, z in ((1., 1.), (1., 4.), (4., 1.), (1., 16.)):
            result, residual, overlap = weighted_score(8192, w, z)
            self.assertLess(residual, 2e-15)
            self.assertLessEqual(overlap, 12)
            self.assertLess(abs(result / limiting_cost(w, z) - 1), 0.015)


    def test_independent_copy_trace_average(self):
        for n in (11, 12):
            self.assertGreaterEqual(independent_copy_cost(n, 1., 1.), 1. - 1e-13)
            self.assertLess(independent_copy_cost(n, 1., 4.), 2.)


def print_examples():
    mass, moment, energy = normalized_moments()
    print(f"Profile mass={mass:.12f}, M={moment:.10f}, Q={energy:.10f}, 2sqrt(MQ)={2*sqrt(moment*energy):.10f}")
    print("  2j   w     z  compact/j    target C  coherent/j    overlap   identity error")
    for two_j in (64, 256, 1024, 4096, 16384):
        for w, z in ((1., 1.), (1., 4.), (4., 1.), (1., 16.)):
            result, residual, overlap = weighted_score(two_j, w, z)
            print(f"{two_j:5d} {w:3.0f} {z:5.0f} {result:10.6f} {limiting_cost(w, z):11.6f}"
                  f" {(2*w+z)/3:11.6f} {overlap:8d} {residual:14.2g}")


    print("Independent-copy model, normalized by 4 E[j]")
    for n in (256, 1024):
        w, z = 1.0, 4.0
        result = independent_copy_cost(n, w, z)
        print(f"n={n}, W=diag(1,1,4): compact={result:.8f}, "
              f"asymptotic target={limiting_cost(w, z):.8f}, coherent=2")


if __name__ == "__main__":
    if sys.argv[1:] == ["--examples"]:
        print_examples()
    else:
        unittest.main()
