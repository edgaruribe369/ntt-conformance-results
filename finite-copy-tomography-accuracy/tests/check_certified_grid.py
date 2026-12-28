"""Check the explicit finite-copy Fejér prescription, including pole weights."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import ceil, log, sqrt

import numpy as np
from scipy.special import gammaln, xlog1py, xlogy

from check_fejer_readout import quadrature


def check_grid(two_j, epsilon):
    dimension = two_j + 1
    level = log(64 * dimension**3 / epsilon)
    count = ceil(sqrt(2 * two_j * level))
    width = 2 * sqrt(level / two_j)
    theta, points, weights = quadrature(count)
    r = np.arange(dimension)
    angles = 2 * np.arcsin(np.sqrt(r / two_j))
    mask = abs(theta[:, None] - angles) <= width
    log_choose = gammaln(dimension) - gammaln(r + 1) - gammaln(dimension - r)
    prob = np.exp(log_choose + xlogy(r, points[:, None])
                  + xlog1py(two_j - r, -points[:, None]))
    row = dimension * (weights @ (prob * mask))
    assert np.max(abs(row - 1)) <= 5 * dimension**2 * np.exp(-level) + 2e-11
    assert np.max(np.sum(mask, axis=0)) <= ceil(4 * level)
    assert np.all(np.sum(prob * ~mask, axis=1) <= dimension * np.exp(-level) + 1e-12)

    state = np.sqrt(prob * mask / row)
    mass = np.sum(state**2, axis=1)
    ladder = np.sqrt((two_j - r[:-1]) * (r[:-1] + 1))
    z = (state**2) @ (r - two_j / 2)
    plus = (state[:, :-1] * state[:, 1:]) @ ladder
    excess_score = np.divide(z**2 + plus**2, mass, out=np.zeros_like(mass), where=mass > 0)
    excess = weights @ ((two_j / 2)**2 * mass - excess_score)
    assert -2e-10 <= excess / (two_j / 2) <= epsilon + 2e-10


if __name__ == "__main__":
    for two_j in (1, 2, 3, 4, 10, 32, 64, 128, 256):
        for epsilon in (1, 0.01, 0.0001):
            check_grid(two_j, epsilon)
    print("27 explicit finite-copy grid, pole, and deficit checks passed.")
