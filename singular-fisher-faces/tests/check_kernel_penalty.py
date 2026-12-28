"""Deterministic polar quadrature for the qutrit odd-kernel penalty."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import pi, sqrt

import numpy as np


def polar_quadrature(order=80):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    radial = 5 * (nodes + 1)
    mass = 5 * weights * sqrt(2 / pi) * radial ** 2 * np.exp(-radial ** 2 / 2)
    cosine = (nodes + 1) / 2
    return (sqrt(6) * radial[:, None, None],
            sqrt(1.5) * radial[None, :, None],
            cosine[None, None, :],
            mass[:, None, None] * mass[None, :, None] * weights[None, None, :] / 2)


def costs(t, polar):
    internal, cross, cosine, weight = polar
    mixed = internal * cross * cosine
    increment = t * cross ** 2 + 2 * sqrt(t) * mixed
    paired = np.sqrt(internal ** 2 + increment)
    # Avoid subtractive cancellation in the difference of the two support values.
    gap = np.sum(weight * increment / (paired + internal))
    omitted = np.sum(weight * (cross ** 2 + mixed / sqrt(t)) / (2 * paired))
    return float(gap), float(omitted)


if __name__ == "__main__":
    polar = polar_quadrature()
    target = sqrt(3 / pi)
    print("Odd kernel, independent qutrit off-block spectator")
    print(f"Predicted square-root coefficient: {target:.10f}")
    print(f"Predicted slack times omitted loss: {3/(4*pi):.10f}")
    for t in (1e-2, 1e-4, 1e-6, 1e-8):
        gap, omitted = costs(t, polar)
        slack = gap - t * omitted
        print(f"t={t:.0e}, gap/sqrt(t)={gap/sqrt(t):.8f}, "
              f"omitted={omitted:.7f}, slack*omitted={slack * omitted:.8f}")
    assert abs(gap / sqrt(t) - target) < 1e-4
    assert abs(slack * omitted - 3 / (4 * pi)) < 1e-4
