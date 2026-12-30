"""Seeded local Gaussian and Jacobi checks, with no ambient data arrays."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from argparse import ArgumentParser
from math import sqrt

import numpy as np

from check_growing_cubic import finite_score_constants, score_shift_quadrature


def wishart_bartlett(rng, dimension, rows, batch):
    """Draw Gaussian Gram matrices through their triangular factor."""
    lower = np.tril(rng.normal(size=(batch, dimension, dimension)), -1)
    diagonal = np.arange(dimension)
    lower[:, diagonal, diagonal] = np.sqrt(
        rng.chisquare(rows - diagonal, size=(batch, dimension))
    )
    return lower @ lower.swapaxes(-1, -2)


def jacobi_shapes(rng, ambient, moving, rank, batch):
    first = wishart_bartlett(rng, rank, moving, batch)
    second = wishart_bartlett(rng, rank, ambient - moving, batch)
    factor = np.linalg.cholesky(first + second)
    left = np.linalg.solve(factor, first)
    compression = np.linalg.solve(factor, left.swapaxes(-1, -2)).swapaxes(-1, -2)
    spectrum = np.linalg.eigvalsh(compression)
    return spectrum / spectrum.mean(axis=1, keepdims=True) - 1


def trace_free_goe(rng, rank, batch):
    gaussian = rng.normal(size=(batch, rank, rank))
    goe = (gaussian + gaussian.swapaxes(-1, -2)) / sqrt(2)
    diagonal = np.arange(rank)
    goe[:, diagonal, diagonal] -= goe[:, diagonal, diagonal].mean(axis=1, keepdims=True)
    return goe


def compressed_score_scale(ambient, moving, rank):
    common, _, cubic = finite_score_constants(ambient, moving, rank)
    # D_m E sqrt(T_0) tends to the moving weight; this benchmark uses its
    # exact moving weight as a leading-order proxy rather than gamma ratios.
    return float(1 - common), float(cubic)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=6000)
    parser.add_argument("--seed", type=int, default=2208)
    options = parser.parse_args()
    rng = np.random.default_rng(options.seed)
    print("r m Jacobi_cubic_proxy_sd GOE_cubic_sd paired_quadrature_relative_error")
    for rank in (4, 8, 16, 24, 32):
        ambient = 16 * rank**4
        moving = ambient // 2
        moving_weight, cubic = compressed_score_scale(ambient, moving, rank)
        shape = jacobi_shapes(rng, ambient, moving, rank, options.samples)
        jacobi_proxy = moving_weight * cubic * sqrt(rank) * ambient**1.5 * np.sum(shape**3, axis=1)
        goe = trace_free_goe(rng, rank, options.samples)
        goecubic = np.einsum("sij,sjk,ski->s", goe, goe, goe, optimize=True) / sqrt(6 * rank**3)
        sample = tuple(shape[0] - shape[0].mean())
        comparison = cubic * sum(value**3 for value in sample)
        difference = score_shift_quadrature(ambient, moving, sample) - score_shift_quadrature(
            ambient, moving, tuple(-value for value in sample)
        )
        print(f"{rank} {ambient} {np.std(jacobi_proxy, ddof=1):.6f} "
              f"{np.std(goecubic, ddof=1):.6f} {difference / (2 * comparison) - 1:+.3g}")


if __name__ == "__main__":
    main()
