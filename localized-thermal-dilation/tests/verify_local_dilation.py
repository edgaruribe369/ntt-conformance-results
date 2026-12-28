"""Numerical checks for block Fourier readouts with local unitary completion."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from dataclasses import dataclass
from heapq import heappop, heappush
from math import ceil, lgamma, log, pi, sqrt
import unittest

import numpy as np


@dataclass(frozen=True)
class Tile:
    color: int
    start: int
    stop: int
    angle: float
    grid_node: int = -1


def fejer_rule(order):
    centers = (np.arange(order) + 0.5) * pi / order
    frequency = 2 * np.arange(1, (order + 1) // 2)
    weights = (1 - np.cos(np.outer(centers, frequency)) @ (
        2 / (frequency ** 2 - 1))) / order
    assert np.min(weights) > 0
    np.testing.assert_allclose(np.sum(weights), 1, atol=2e-15)
    return centers, weights


def group_intervals(centers, first, last):
    """Greedy interval coloring, with overlap measured on discrete sites."""
    occupied = []
    available = []
    plans = []
    for node, (angle, start, stop) in enumerate(zip(centers, first, last)):
        if stop <= start:
            continue
        while occupied and occupied[0][0] <= start:
            _, color = heappop(occupied)
            heappush(available, color)
        if available:
            color = heappop(available)
        else:
            color = len(plans)
            plans.append([])
        heappush(occupied, (stop, color))
        plans[color].append(Tile(color, start, stop, angle, node))
    return plans


def fill_gaps(plans, angles, radius):
    """Extend each color partition using intervals of angular width at most radius."""
    def gap(color, start, stop):
        while start < stop:
            end = min(stop, np.searchsorted(angles, angles[start] + radius, side="right"))
            midpoint = (angles[start] + angles[end - 1]) / 2
            yield Tile(color, start, end, midpoint)
            start = end

    for color, tiles in enumerate(plans):
        cursor = 0
        for tile in tiles:
            yield from gap(color, cursor, tile.start)
            yield tile
            cursor = tile.stop
        yield from gap(color, cursor, len(angles))


def prepare(two_j, epsilon):
    """Construct the good amplitudes, together with the completed block plan."""
    dimension = two_j + 1
    large_log = log(64 * dimension**3 / epsilon)
    order = ceil(sqrt(2 * two_j * large_log))
    radius = 2 * sqrt(large_log / two_j)
    centers, weights = fejer_rule(order)
    sites = np.arange(dimension)
    angles = 2 * np.arcsin(np.sqrt(sites / two_j))
    first = np.searchsorted(angles, centers - radius, side="left")
    last = np.searchsorted(angles, centers + radius, side="right")
    plans = group_intervals(centers, first, last)
    amplitude = np.zeros((dimension, len(plans)))
    log_factors = np.array([lgamma(i + 1) for i in sites])
    log_choose = log_factors[-1] - log_factors - log_factors[::-1]
    for color, tiles in enumerate(plans):
        for t in tiles:
            active = slice(t.start, t.stop)
            x = np.sin(t.angle / 2) ** 2
            r = sites[active]
            log_probability = log_choose[active] + r * log(x) + (two_j - r) * np.log1p(-x)
            amplitude[active, color] = np.sqrt(dimension * weights[t.grid_node]) * np.exp(
                log_probability / 2)
    row_norm = np.linalg.norm(amplitude, axis=1)
    assert min(row_norm) > 0
    amplitude /= row_norm[:, None]
    tiles = list(fill_gaps(plans, angles, radius))
    assert sum(t.stop - t.start for t in tiles) == dimension * amplitude.shape[1]
    return amplitude, tiles, large_log


def local_rows(amplitude, tiles):
    """Yield real spin envelopes after Householder completion, before phase modulation."""
    vector = amplitude.copy()
    vector[:, 0] += 1
    for t in tiles:
        rows = vector[t.start:t.stop]
        h = -rows * (rows[:, t.color] / rows[:, 0])[:, None]
        h[:, t.color] += 1
        h[:, 0] = -amplitude[t.start:t.stop, t.color]
        yield t, h


def coherent_differences(two_j, tile, envelopes):
    """Factor the quadratic form for j minus spin along a tile's direction."""
    x = np.sin(tile.angle / 2)**2
    coordinate = np.arange(tile.start, tile.stop - 1)
    yield (np.sqrt(x * (two_j - coordinate))[:, None] * envelopes[:-1]
           - np.sqrt((1 - x) * (coordinate + 1))[:, None] * envelopes[1:])
    if tile.start > 0:
        yield sqrt((1 - x) * tile.start) * envelopes[0:1]
    if tile.stop <= two_j:
        yield sqrt(x * (two_j - tile.stop + 1)) * envelopes[-1:]


def measurements(two_j, epsilon, mixtures, dense=False):
    """Get the nominal score certificate and true Fisher deficit for mixtures."""
    dimension = two_j + 1
    j = two_j / 2
    amplitude, tiles, large_log = prepare(two_j, epsilon)
    capacity = amplitude.shape[1]
    state_weights = mixtures(capacity)
    z_weights = np.arange(dimension) - j
    ladders = np.sqrt(np.arange(two_j, 0, -1) * np.arange(1, dimension))
    energies = np.zeros(capacity)
    fisher = np.zeros(len(state_weights))
    if dense:
        vectors = np.zeros((capacity * dimension, capacity * dimension), dtype=complex)
        effect = 0
    else:
        vectors = None
    for t, h in local_rows(amplitude, tiles):
        squared = h * h
        norm = np.sum(squared, axis=0)
        z_sum = z_weights[t.start:t.stop] @ squared
        x_sum = ladders[t.start:t.stop - 1] @ (h[1:] * h[:-1])
        # A sum of squares evaluates j minus spin in the nominal direction
        # without subtracting nearly equal numbers on the good input.
        for difference in coherent_differences(two_j, t, h):
            energies += (difference**2).sum(axis=0)
        probability = state_weights @ norm
        dz, dx = state_weights @ z_sum, state_weights @ x_sum
        fisher += np.divide(4 * (dz**2 + dx**2), probability,
                            out=np.zeros_like(probability), where=probability > 0)
        if dense:
            size = t.stop - t.start
            labels = np.arange(size)
            dft = np.exp(2j * pi * np.outer(labels, labels) / size) / sqrt(size)
            for a in range(capacity):
                rows = slice(a * dimension + t.start, a * dimension + t.stop)
                vectors[rows, effect:effect + size] = h[:, a, None] * dft
            effect += size
    certificate = 8 * j / dimension * energies
    deficit = 4 * j**2 - fisher / dimension
    np.testing.assert_array_less(deficit, state_weights @ certificate + 3e-11 * max(1, j**2))
    np.testing.assert_array_less(-2e-12 * max(1, j**2), certificate)
    assert certificate[0] <= epsilon * 4 * j + 2e-12 * max(1, j**2)
    return certificate, deficit, vectors, len(tiles), large_log


def examples(capacity):
    result = np.zeros((4, capacity))
    result[0, 0] = 1
    result[1, :] = 1 / capacity
    result[2, -1] = 1
    result[3, :] = np.arange(1, capacity + 1)
    result[3, :] /= result[3, :].sum()
    return result


class LocalDilationChecks(unittest.TestCase):
    def test_unitarity_and_dense_fisher(self):
        for two_j in (1, 3, 5, 8, 13):
            d = two_j + 1
            _, actual, vectors, _, _ = measurements(two_j, 0.01, examples, dense=True)
            k = len(vectors) // d
            np.testing.assert_allclose(vectors @ vectors.conj().T, np.eye(d * k),
                                       atol=2e-13, rtol=0)
            by_ancilla = vectors.reshape(k, d, -1)
            initial = examples(k)
            masses = initial @ (abs(by_ancilla)**2).sum(axis=1) / d
            j_plus = np.diag(np.sqrt(np.arange(two_j, 0, -1) * np.arange(1, d)), -1)
            moments = np.array([j_plus + j_plus.T, (j_plus - j_plus.T) / 1j,
                                np.diag(2*np.arange(d)-two_j)])
            grad = np.einsum("ba,ane,cnp,ape->bce", initial, by_ancilla.conj(),
                             moments, by_ancilla, optimize=True).real / d
            info = np.divide((grad**2).sum(axis=1), masses,
                             out=np.zeros_like(masses), where=masses > 0).sum(axis=1)
            np.testing.assert_allclose(actual, two_j**2 - info, atol=3e-11, rtol=0)

    def test_zero_good_outcomes_and_mixtures(self):
        for two_j in (32, 64, 127, 256):
            w, tiles, _ = prepare(two_j, 0.003)
            gap_tiles = [t for t in tiles if t.grid_node < 0]
            self.assertTrue(gap_tiles)
            for t in gap_tiles:
                self.assertEqual(np.count_nonzero(w[t.start:t.stop, t.color]), 0)
            measurements(two_j, 0.003, examples)

    def test_random_mixtures(self):
        rng = np.random.default_rng(69337)
        for two_j in (64, 257, 1024):
            def mixtures(k):
                return rng.dirichlet(np.full(k, 0.2), size=30)
            measurements(two_j, 0.01, mixtures)


    def test_constant_complement_rotation(self):
        for two_j in (19, 64, 128):
            amplitude, tiles, _ = prepare(two_j, 0.003)
            complement_dimension = amplitude.shape[1] - 1
            form = np.zeros((complement_dimension, complement_dimension))
            for tile, h in local_rows(amplitude, tiles):
                for difference in coherent_differences(two_j, tile, h[:, 1:]):
                    form += difference.T @ difference
            _, basis = np.linalg.eigh(form)
            modes = np.arange(complement_dimension)
            flat = np.exp(2j * pi * np.outer(modes, modes) / complement_dimension)
            completion = basis @ flat / sqrt(complement_dimension)
            rotated = completion.conj().T @ form @ completion
            np.testing.assert_allclose(np.diag(rotated), form.trace() / complement_dimension,
                                       atol=2e-10)
            reference, _, _, _, _ = measurements(two_j, 0.003, examples)
            np.testing.assert_allclose(np.diag(form) * 4*two_j/(two_j+1), reference[1:],
                                       rtol=2e-14)


def example_table():
    print("  2j  ancilla  tiles   good/ideal max filler/ideal  mean filler/ideal  mixed/ideal max/generic",
          flush=True)
    for two_j in (64, 256, 1024, 4096, 16384):
        cert, actual, _, n_tiles, _ = measurements(two_j, 0.01, examples)
        ideal_deficit = 2*two_j
        worst = max(cert[1:])
        print(f"{two_j:4d} {len(cert):8d} {n_tiles:6d} {cert[0]/ideal_deficit:12.3g}"
              f" {worst/ideal_deficit:15.6f} {np.mean(cert[1:])/ideal_deficit:17.6f}"
              f" {actual[1]/ideal_deficit:12.6f}"
              f" {worst/(4*two_j**2):11.6f}", flush=True)


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--examples"]:
        example_table()
    else:
        unittest.main()
