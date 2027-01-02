# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
"""Check dual certificates using sorted integer allocations."""
from math import sqrt
import numpy as np
from scipy.optimize import brentq


def partitions(total, labels, lower=1):
    if labels == 1:
        if total >= lower:
            yield (total,)
        return
    for first in range(lower, total // labels + 1):
        for rest in partitions(total-first, labels-1, first):
            yield (first, *rest)


def verify(d, k, occupations, u, v, x, z):
    q_matrices = [np.ones((d, d)) + np.diag(u - 1 + v * (k / np.array(m) - 1))
                  for m in occupations]
    assert min(np.linalg.eigvalsh(q)[0] for q in q_matrices) > -2e-11
    assert abs(u*x + (d-1)*(v+z)) < 2e-11
    assert z < 0
    assert x + (d-1)*z > -2e-11


def main():
    count = 0
    for d in range(2, 9):
        for k in range(2, 11):
            occupations = tuple(partitions(k+d-1, d))
            for s in np.linspace(.08, 1, 9):
                u = min(1, (d-1)/k) * s
                v = ((d-1)/u - (d-2) - u)/(k-1)
                x = ((d-1) + ((d-1)/u)**2)/(k-1)
                z = (d-2-2*(d-1)/u)/(k-1)
                verify(d, k, occupations, u, v, x, z)
                count += 1
            if k % 2 or d > k:
                continue
            j = k//2
            q_star = (k+1)/2
            occupation = np.array((j+1,j,*([1]*(d-2))))
            def beta(q):
                return -np.sum(occupation/(q-occupation))
            q0 = brentq(beta, j+1e-11, q_star, xtol=1e-14)
            previous_x = 0
            for q in np.linspace(q0, q_star, 13):
                y = occupation / (q-occupation)
                beta_q = beta(q)
                v = beta_q*q/k
                u = 1-beta_q*(1-q/k)
                trace = y @ y
                cost = (y*y) @ (k/occupation-1)
                x = (d-1)*trace/cost
                z = (beta_q**2-trace)/cost
                assert previous_x <= x + 1e-11
                previous_x = x
                verify(d, k, occupations, u, v, x, z)
                count += 1
            assert previous_x <= (d-1+k*k)/(k-1) + 1e-11
    print(f"Checked all histogram spectra and boundary equalities at {count} points.")


if __name__ == "__main__":
    main()
