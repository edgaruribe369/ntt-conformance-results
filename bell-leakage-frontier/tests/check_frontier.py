"""Audit primal/dual broadcast certificates in the full computational basis."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from functools import lru_cache
from math import sqrt

import numpy as np


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def frontier(count, tolerance):
    """Return (F, u, v, A, B, L) for the two endpoint sectors."""
    high = count - 1
    x = min(count*tolerance/high, 1/(count+1))
    if x == 0:
        b = max(float(count), 1+sqrt(count))
    elif x == 1/(count+1):
        b = count+1
    else:
        lower, upper = float(count), float(count+1)
        for _ in range(60):
            b = (lower+upper)/2
            if b == lower or b == upper:
                break
            constraint = count*((1-x)/(b-1)**2+x/(b-count)**2)
            if constraint > 1:
                lower = b
            else:
                upper = b
        b = (lower+upper)/2
    u = (1-x, x)
    v0 = count*u[0]/(b-1)**2
    v = (v0, max(0., 1-v0))
    a = count*b/(b-1)
    lagrange = ((b/(b-count)-a)/high) if b > count else np.inf
    fidelity = (
        count*u[0]+u[1]+v[0]+count*v[1]
        +2*sqrt(count)*(sqrt(u[0]*v[0])+sqrt(u[1]*v[1]))
    )/(4*count)
    return fidelity, u, v, a, b, lagrange


@lru_cache(maxsize=None)
def dicke(count, weight):
    indices = [word for word in range(2**count) if word.bit_count() == weight]
    word = np.zeros(2**count)
    word[indices] = 1/sqrt(len(indices))
    return word


@lru_cache(maxsize=None)
def objective(count):
    """2Σ Phi(R,Bj) on the unnormalized trace-two Choi matrix."""
    size = 2**count
    cost = np.zeros((2*size, 2*size))
    for word in range(size):
        weight = word.bit_count()
        cost[word, word] = count-weight
        cost[size+word, size+word] = weight
        for site in range(count):
            bit = 1 << site
            if not word & bit:
                other = size+word+bit
                cost[word, other] = cost[other, word] = 1.
    return cost


@lru_cache(maxsize=None)
def all_counts(count):
    return np.array([word.bit_count() for word in range(2**count)])


def verify(count, tolerance):
    fidelity, u, v, a, b, lagrange = frontier(count, tolerance)
    size = 2**count
    choi = np.zeros((2*size, 2*size))
    for sector, p0, p1 in zip((0, count-1), u, v):
        vector = np.r_[sqrt(p0)*dicke(count, sector),
                       sqrt(p1)*dicke(count, sector+1)]
        choi += np.outer(vector, vector)

    input_marginal = np.trace(choi.reshape(2, size, 2, size),
                              axis1=1, axis2=3)
    require(np.allclose(input_marginal, np.eye(2), atol=2e-14),
            "Primal Choi matrix is not trace-preserving")
    r0_population = np.diag(choi)[:size]
    for site in range(count):
        leakage = sum(r0_population[word] for word in range(size)
                      if word & (1 << site))
        require(leakage <= tolerance+2e-14, "Reference leakage above budget")

    target = objective(count)
    raw_score = np.sum(target*choi)
    require(abs(raw_score-4*count*fidelity) < 3e-13,
            "Full Choi objective differs from predicted score")
    if not np.isfinite(lagrange):
        # At ℓ=0 positivity restricts R0 to one basis vector.
        keep = np.r_[0, np.arange(size, 2*size)]
        dual_slack = np.diag(np.r_[a, np.full(size, b)])-target[np.ix_(keep, keep)]
        dual_objective = a+b
    else:
        dual_slack = np.diag(np.r_[a+lagrange*all_counts(count),
                                   np.full(size, b)])-target
        dual_objective = a+b+lagrange*count*tolerance
    # A positive diagonal congruence retains semidefiniteness and
    # controls conditioning when the multiplier is large at tiny leakage.
    scale = np.sqrt(np.maximum(np.diag(dual_slack), 1e-12))
    scaled_slack = dual_slack/np.outer(scale, scale)
    require(np.linalg.eigvalsh(scaled_slack)[0] >= -2e-11,
            "Dual slack matrix fails positive semidefiniteness")
    require(abs(raw_score-dual_objective) < 2e-10,
            "Primal and dual scores do not match")
    return fidelity


def main():
    total = 0
    print("k  exact-return  half-threshold  unrestricted  saturation leakage")
    for k in range(2, 8):
        cap = (k-1)/(k*(k+1))
        table = [verify(k, t) for t in
                 (0, 1e-10, cap/20, cap/4, cap/2, cap*.99, cap, cap*1.25, 1.)]
        total += len(table)
        print(f"{k}  {table[0]:.9f}   {table[4]:.9f}      {table[-1]:.9f}     {cap:.9f}")
        if k >= 3:
            coefficient = sqrt((1-k/(k-1)**2)/(k-1))/2
            observed = (table[1]-table[0])/sqrt(1e-10)
        else:
            coefficient = (1+sqrt(2))/4
            observed = (table[1]-table[0])/1e-10
        require(abs(observed-coefficient) < 2e-5,
                "Numerical small-leakage scaling disagrees with coefficient")
    print(f"{total} full-basis primal/dual Choi checks passed")


if __name__ == "__main__":
    main()
