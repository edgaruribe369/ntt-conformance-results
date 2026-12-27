"""Independent checks for the signed-window optimization."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

import numpy as np
from scipy.optimize import minimize_scalar


def winner(d, k, slope):
    balanced = np.ones(d)
    balanced[:2] = ((k + 2) // 2, (k + 1) // 2)
    extreme = np.ones(d)
    extreme[0] = k
    return max(
        np.linalg.eigvalsh(slope * np.diag(n) - np.outer(np.sqrt(n), np.sqrt(n)))[-1]
        for n in (extreme, balanced)
    ) / k


def sep_dual(d, slope):
    a = (slope - 1) / d
    return max(1.0, 1.0 - a, 1.0 + a - (d - 2) / d, abs(a))


def main():
    largest = 0.
    for d in range(3, 11):
        for k in (100, 300, 1000):
            for ell in (k + 1, k + 3, 2 * k, 10 * k):
                mu = 2 - 2 * (d - 2) / (ell - 1)
                mu0 = 2 - 2 * (d - 2) / (k - 1)
                normalization = (d - 1) * (1/k - 1/ell)

                def ratio(slope):
                    return (winner(d, k, slope) - winner(d, ell, slope)) / (
                        normalization * sep_dual(d, slope)
                    )

                target = ratio(mu)
                for lo, hi in zip([0., mu0, mu, 2., d - 1.], [mu0, mu, 2., d - 1., 30.]):
                    if lo == hi:
                        continue
                    optimum = minimize_scalar(
                        lambda slope: -ratio(slope),
                        bounds=(lo, hi), method="bounded",
                        options={"xatol": 1e-10},
                    )
                    largest = max(largest, -optimum.fun - target)
                    assert -optimum.fun <= target + 2e-6, (d, k, ell, mu, optimum.x)
                error = abs(target - (1 - 2 * (d - 2) / k))
                assert error < 12 * d*d/(k*k), (d, k, ell, target, error)
    print(f"96 independently optimized SEP signed windows; largest excess {largest:.2g}")


if __name__ == "__main__":
    main()
