"""Seeded Jacobi tridiagonal simulation for critical and higher ranks."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from argparse import ArgumentParser
from fractions import Fraction
from math import sqrt

import numpy as np

from check_critical_calibration import finite_coefficients


def jacobi_trace_powers(rng, m, p, r, samples):
    """Sample independent-beta tridiagonals and return F-normalized traces."""
    index = np.arange(1, r + 1)
    u = rng.beta((p - r + index)/2, (m-p-r+index)/2, size=(samples, r))
    v = np.zeros((samples, r))
    v[:, :-1] = rng.beta(index[:-1]/2, (m-2*r+1+index[:-1])/2, size=(samples, r-1))
    next_u = np.column_stack((u[:, 1:], np.zeros(samples)))
    a = u + (1-u-next_u)*v
    trace_average = a.mean(axis=1, keepdims=True)
    gamma = p/m
    dilation = (gamma/trace_average)*sqrt(m/(r*gamma*(1-gamma)))
    a = (a - trace_average)*dilation
    e = u[:, 1:]*(1-u[:, 1:])*(1-v[:, 1:])*v[:, :-1] * dilation**2
    q = np.sum(a*a, axis=1) + 2*np.sum(e, axis=1)
    c = np.sum(a**3, axis=1) + 3*np.sum(e*(a[:, :-1]+a[:, 1:]), axis=1)
    diag_square = a*a
    diag_square[:, :-1] += e
    diag_square[:, 1:] += e
    fourth = np.sum(diag_square**2, axis=1)
    fourth += 2*np.sum(e*(a[:, :-1]+a[:, 1:])**2, axis=1)
    fourth += 2*np.sum(e[:, :-1]*e[:, 1:], axis=1)
    return q, c, fourth


def report(rng, family, r, samples):
    m = r**3 if family == "critical" else 2*int(r**2.25)
    p = m//2
    scale = m**1.5 * sqrt(r)
    q, c, fourth = jacobi_trace_powers(rng, m, p, r, samples)
    shape_scale = r / m
    h2, h3, h4 = shape_scale*q, shape_scale**1.5*c, shape_scale**2*fourth
    sd_results = []
    for delta in (Fraction(0), -Fraction(r, m)):
        _, _, coefficients = finite_coefficients(m, p, r, delta)
        g2, g3, g4, g22 = map(float, coefficients)
        score = scale * (g2*h2 + g3*h3 + g4*h4 + g22*h2*h2)
        sd_results.append(float(np.std(score, ddof=1)))
    return (
        family, r, m, round(r**3/m, 3), round(np.std(q, ddof=1), 4),
        round(np.std(c, ddof=1), 4), round(np.corrcoef(q, c)[0, 1], 4),
        round(np.mean(c), 4), *(round(x, 4) for x in sd_results),
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=448)
    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)
    print("regime r m r^3/m sd_Q sd_C corr_QC mean_C sd_Hessian_proxy sd_compensated_proxy")
    for family in ("critical", "above-critical"):
        for r in (64, 128, 256, 512):
            print(*report(rng, family, r, args.samples))


if __name__ == "__main__":
    main()
