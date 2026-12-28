"""Numerical checks for exact chirped spin frames with azimuth filters."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import argparse
from functools import lru_cache
from math import ceil, floor, pi, sqrt
import unittest

import numpy as np


RADIUS = 6.0


def raw_profile(t):
    """Smoothly truncate the approximate Gaussian amplitude."""
    radius = np.abs(t)
    taper = np.ones_like(t)
    derivative = np.zeros_like(t)
    region = (radius > 4) & (radius < RADIUS)
    angle = (pi / 4) * (radius[region] - 4)
    taper[region] = np.cos(angle) ** 2
    derivative[region] = -(pi / 4) * np.sin(2 * angle) * np.sign(t[region])
    taper[radius >= RADIUS] = 0
    gaussian = np.exp(-t * t / 4)
    return gaussian * taper, gaussian * (derivative - 0.5 * t * taper)


@lru_cache(maxsize=1)
def window_moments():
    t = np.linspace(-RADIUS, RADIUS, 16385)
    amplitude, derivative = raw_profile(t)
    mass = np.zeros_like(t)
    slope = np.zeros_like(t)
    for shift in range(-12, 13):
        b, db = raw_profile(t - shift)
        mass += b * b
        slope += 2 * b * db
    g = amplitude / np.sqrt(mass)
    dg = (derivative - 0.5 * amplitude * slope / mass) / np.sqrt(mass)
    return np.trapezoid(t * t * g * g, t), np.trapezoid(dg * dg, t)


def tangent_params(weight, u, azimuth):
    """Width and chirp minimizing the chosen tangent-plane variance."""
    s = np.sqrt(np.maximum(0., 1 - u * u))
    cx, sx = np.cos(azimuth), np.sin(azimuth)
    e_1 = np.stack((-u * cx, u * sx, s), axis=-1)
    e_2 = np.array((-sx, -cx, 0.0))
    a = np.einsum("...i,ij,...j->...", e_1, weight, e_1)
    b = e_1 @ weight @ e_2
    d = e_2 @ weight @ e_2
    m, q = window_moments()
    beta = (m * (a - b * b / d) / (d * q)) ** 0.25
    return beta, -b / d / beta ** 2


def phased_windows(two_j, weight, azimuth, chirped=True):
    """Generate local Fourier rows from a pointwise normalized envelope."""
    j = two_j / 2
    x = np.arcsin((np.arange(two_j + 1) - j) / (j + 1))
    grid = np.linspace(x[0], x[-1], max(8193, two_j + 1))
    beta, _ = tangent_params(weight, np.sin(grid), azimuth)
    integration = (beta[1:] + beta[:-1]) * np.diff(grid) / 2
    chart_grid = sqrt(j + 1) * np.r_[0, np.cumsum(integration)]
    chart = np.interp(x, grid, chart_grid)
    cover = np.zeros(two_j + 1)
    windows = []
    for center in range(floor(chart[0] - RADIUS), ceil(chart[-1] + RADIUS) + 1):
        lo = np.searchsorted(chart, center - RADIUS, side="right")
        hi = np.searchsorted(chart, center + RADIUS)
        if lo == hi:
            continue
        t = chart[lo:hi] - center
        base, _ = raw_profile(t)
        cover[lo:hi] += base * base
        c = np.interp(center, chart_grid, grid)
        _, kappa = tangent_params(weight, np.sin(c), azimuth)
        phase = np.exp(0.5j * kappa * t * t) if chirped else 1.
        windows.append((lo, hi, base * phase))
    assert np.min(cover) > 0
    return [(lo, hi, b / np.sqrt(cover[lo:hi])) for lo, hi, b in windows]


def azimuth_partition(dimension, bins):
    centers = 2 * pi * np.arange(bins) / bins
    grid = 2 * pi * np.arange(dimension) / dimension
    deltas = (grid[None, :] - centers[:, None] + pi) % (2 * pi) - pi
    offsets = deltas / (2 * pi / bins)
    bump = np.zeros_like(offsets)
    mask = np.abs(offsets) < 1
    bump[mask] = np.exp(-1 / (1 - offsets[mask] ** 2))
    return centers, bump / np.sqrt(np.sum(bump * bump, axis=0))


def scan_cap(two_j, cap):
    coordinate = np.abs(2 * np.arange(two_j + 1) / two_j - 1)
    ramp = np.clip((coordinate - (1 - 2 * cap)) / cap, 0, 1)
    smooth = ramp ** 3 * (10 + ramp * (-15 + 6 * ramp))
    angle = pi * smooth / 2
    return np.where(ramp == 1, 0., np.cos(angle)), np.sin(angle)


def generate_rows(two_j, weight, bins=12, cap=0.1, chirped=True):
    """Yield effect vectors in batches without retaining the full frame."""
    d = two_j + 1
    p, q = scan_cap(two_j, cap)
    centers, filters = azimuth_partition(d, bins)
    programs = [(weight, center, spectral_filter, p)
                for center, spectral_filter in zip(centers, filters)]
    programs.append((np.eye(3), 0., None, q))
    for matrix, center, frequency_filter, position_filter in programs:
        buffer = []
        count = 0
        for lo, hi, b in phased_windows(two_j, matrix, center, chirped):
            width = hi - lo
            indices = np.arange(width)
            phases = np.exp(2j * pi / width * np.outer(indices, indices))
            rows = np.zeros((width, d), dtype=complex)
            rows[:, lo:hi] = phases * b[None, :] / sqrt(width)
            buffer.append(rows)
            count += width
            if count >= 192:
                yield filter_rows(np.concatenate(buffer), frequency_filter, position_filter)
                buffer = []
                count = 0
        if buffer:
            yield filter_rows(np.concatenate(buffer), frequency_filter, position_filter)


def filter_rows(rows, frequency_filter, position_filter):
    if frequency_filter is not None:
        rows = np.fft.ifft(np.fft.fft(rows, axis=1) * frequency_filter, axis=1)
    return rows * position_filter


def limiting_cost(weight):
    u, quadrature = np.polynomial.legendre.leggauss(96)
    phi = 2 * pi * np.arange(256) / 256
    s = np.sqrt(1 - u ** 2)
    v = np.stack(np.broadcast_arrays(s[:, None] * np.cos(phi),
                                    s[:, None] * np.sin(phi), u[:, None]), axis=-1)
    directional = np.sqrt(np.linalg.det(weight) * np.einsum(
        "...i,ij,...j->...", v, np.linalg.inv(weight), v))
    return float(quadrature @ directional.mean(axis=1) / 2)


def evaluate(two_j, weight, bins=12, cap=0.1, chirped=True, dense=False):
    """Evaluate spin variance and optionally the measured identity-resolution error."""
    d = two_j + 1
    j = two_j / 2
    ladders = np.sqrt(np.arange(two_j, 0, -1) * np.arange(1, d))
    positions = np.arange(d) - j
    ideal = (np.trace(weight) / 3) * j * (j + 1)
    score = 0.
    resolution = np.zeros((d, d), complex) if dense else None
    rows_count = 0
    for rows in generate_rows(two_j, weight, bins, cap, chirped):
        rows_count += len(rows)
        probability = np.sum(np.abs(rows) ** 2, axis=1)
        populated = probability > 1e-280
        if dense:
            resolution += rows.T @ rows.conjugate()
        rows = rows[populated]
        p = probability[populated]
        plus = np.sum(rows[:, 1:].conjugate() * rows[:, :-1] * ladders, axis=1)
        z = np.sum(np.abs(rows) ** 2 * positions, axis=1)
        a = np.stack((plus.real, plus.imag, z), axis=1)
        score += np.einsum("ni,ij,nj,n->", a, weight, a, 1 / p)
    residual = np.max(np.abs(resolution - np.eye(d))) if dense else None
    return (ideal - score / d) / j, residual, rows_count


class TriaxialChecks(unittest.TestCase):
    def test_exact_sampled_partitions(self):
        for d in (7, 19, 54):
            _, azimuth = azimuth_partition(d, 12)
            p, q = scan_cap(d - 1, 0.1)
            np.testing.assert_allclose(np.sum(azimuth ** 2, axis=0), 1, atol=2e-15, rtol=0)
            np.testing.assert_allclose(p * p + q * q, 1, atol=2e-15, rtol=0)

    def test_dense_resolution_and_score(self):
        w = np.array([[2., .2, .1], [.2, 3., -.3], [.1, -.3, 5.]])
        for two_j in (6, 13, 32):
            d = two_j + 1
            j = two_j / 2
            loss, error, count = evaluate(two_j, w, 6, dense=True)
            self.assertLess(error, 4e-13)
            self.assertLess(count, 12 * (6 + 1) * d)
            plus = np.diag(np.sqrt(np.arange(two_j, 0, -1) * np.arange(1, d)), -1)
            operators = np.array([(plus + plus.T) / 2, (plus - plus.T) / 2j,
                                  np.diag(np.arange(d) - j)])
            spent = 0.
            for rows in generate_rows(two_j, w, 6):
                for v in rows:
                    norm = np.vdot(v, v).real
                    if norm > 1e-280:
                        spin = np.einsum("i,kij,j->k", v.conjugate(), operators, v).real
                        spent += spin @ w @ spin / norm
            direct = (np.trace(w) * j * (j + 1) / 3 - spent / d) / j
            self.assertAlmostEqual(loss, direct, places=10)

    def test_chirp_sign_in_explicit_spin_packet(self):
        two_j = 8192
        j = two_j / 2
        weight = np.diag([.5, 2., 9.])
        u, azimuth = .4, .7
        s = sqrt(1 - u * u)
        beta, kappa = tangent_params(weight, np.array(u), azimuth)
        position = np.arange(two_j + 1) - j
        chart = beta * (position - j * u) / (sqrt(j) * s)
        envelope, _ = raw_profile(chart)
        cover = np.sum([raw_profile(chart - n)[0] ** 2
                        for n in range(-12, 13)], axis=0)
        active = envelope > 0
        envelope[active] /= np.sqrt(cover[active])
        v = envelope * np.exp(1j * (azimuth * position + .5 * kappa * chart * chart))
        v /= np.linalg.norm(v)
        ladder = np.sqrt(np.arange(two_j, 0, -1) * np.arange(1, two_j + 1))
        upper = np.r_[0, ladder * v[:-1]]
        lower = np.r_[ladder * v[1:], 0]
        spin_action = np.array([(upper + lower) / 2, (upper - lower) / 2j, position * v])
        e = np.array([[-u * np.cos(azimuth), u * np.sin(azimuth), s],
                      [-np.sin(azimuth), -np.cos(azimuth), 0.]])
        action = e @ spin_action
        means = action @ v.conjugate()
        residual = action - means[:, None] * v
        covariance = (residual.conjugate() @ residual.T).real / j
        m, q = window_moments()
        expected = np.array([[m / beta ** 2, m * kappa],
                             [m * kappa, beta ** 2 * (q + m * kappa ** 2)]])
        np.testing.assert_allclose(covariance, expected, atol=0.004, rtol=0.005)

    def test_tangent_optimization_and_sphere_integral(self):
        w = np.array([[2., .2, .1], [.2, 3., -.3], [.1, -.3, 5.]])
        m, q = window_moments()
        for u in (-0.8, -0.3, 0., 0.7):
            for azimuth in (0.3, 1.0, 2.7):
                beta, kappa = tangent_params(w, np.array(u), azimuth)
                e = np.array([[-u * np.cos(azimuth), u * np.sin(azimuth), sqrt(1-u*u)],
                              [-np.sin(azimuth), -np.cos(azimuth), 0.]])
                t = e @ w @ e.T
                sigma = np.array([[m / beta ** 2, m * kappa],
                                  [m * kappa, beta ** 2 * (q + m * kappa ** 2)]])
                self.assertAlmostEqual(np.linalg.det(sigma), m * q, places=12)
                self.assertAlmostEqual(np.trace(t @ sigma),
                                       2 * sqrt(m * q * np.linalg.det(t)), places=12)
        diagonal = np.diag([1., 1., 9.])
        self.assertAlmostEqual(limiting_cost(diagonal),
                               .5 + 9/(2*sqrt(8))*np.arcsin(sqrt(8)/3), places=12)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--examples", action="store_true")
    parser.add_argument("--large", action="store_true")
    args, extra = parser.parse_known_args()
    if args.examples or args.large:
        w = np.diag([.5, 2., 9.])
        print(f"W=(.5,2,9), target={limiting_cost(w):.8f}, coherent={np.trace(w)/3:.8f}")
        sizes = (512, 1024, 2048) if args.large else (64, 128, 256, 512)
        for two_j in sizes:
            cost, residual, count = evaluate(two_j, w, dense=two_j <= 128)
            unchirped, _, _ = evaluate(two_j, w, chirped=False)
            print(f"2j={two_j:4}, chirped={cost:.8f}, unchirped={unchirped:.8f}, "
                  f"count/D={count/(two_j+1):.5f}, dense residual={residual}", flush=True)
    else:
        unittest.main(argv=[__file__, *extra])
