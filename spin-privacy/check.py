"""Independent floating-point checks of exact.csv and the two overlap exponents."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import csv
from math import comb, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize_scalar
from scipy.sparse import coo_matrix
from scipy.special import logsumexp


BIASES = {
    "parallel": (2/3, 0.0),
    "perpendicular": (sqrt(2)/3, sqrt(2)/3),
}


def distance_lp(n, r, s):
    """Compute TV by maximizing overlap without sorting any marginal slopes.

    Symmetrize over permutations of the uses. Relative to uniform axes and
    signs, the replacement likelihood q[k] can depend on the number k of
    first-axis choices. The auxiliary likelihood h[k,j,l] is bounded above
    by both q[k] and the true likelihood, with j and l counting plus signs
    on the respective axes. The expectation of h is the common mass.
    """
    axis_weights = np.array([comb(n, k) / 2**n for k in range(n+1)])
    index, weights, likelihoods = [], [], []
    for k in range(n+1):
        for j in range(k+1):
            for l in range(n-k+1):
                index.append(k)
                weights.append(axis_weights[k] * comb(k, j) * comb(n-k, l) / 2**n)
                likelihoods.append((1+r)**j * (1-r)**(k-j) *
                                   (1+s)**l * (1-s)**(n-k-l))
    weights = np.array(weights)
    likelihoods = np.array(likelihoods)
    np.testing.assert_allclose([weights.sum(), weights @ likelihoods], 1,
                               rtol=0, atol=1e-12)
    m = len(index)
    rows = np.arange(m)
    upper = coo_matrix((np.r_[-np.ones(m), np.ones(m)],
                        (np.r_[rows, rows], np.r_[index, n+1+rows])),
                       shape=(m, n+1+m)).tocsr()
    # Scale the objective to keep even rare cells above solver tolerances.
    cost = np.r_[np.zeros(n+1), -2**n * weights]
    eq = np.r_[axis_weights, np.zeros(m)]
    result = linprog(cost, A_ub=upper, b_ub=np.zeros(m), A_eq=eq[None, :],
                     b_eq=[1.0], bounds=[(0, None)]*(n+1)+[(0, x) for x in likelihoods],
                     method="highs")
    if not result.success:
        raise RuntimeError(result.message)
    q = result.x[:n+1]
    np.testing.assert_allclose(axis_weights @ q, 1, rtol=0, atol=1e-9)
    tv = 0.5 * (weights @ np.abs(likelihoods - q[index]))
    np.testing.assert_allclose(tv, 1+result.fun/2**n, atol=1e-9, rtol=0)
    fixed = 0.5 * (weights @ np.abs(likelihoods - 1))
    return tv, fixed


def exponent(biases):
    """Check the optimized envelope against a fixed-product Chernoff law."""
    r = np.asarray(biases)
    joint = np.column_stack((1+r, 1-r))/4
    logp = np.log(joint)

    def axis_logs(t):
        return logsumexp(t*logp, axis=1) - (1-t)*np.log(2)

    def envelope(t):
        return t*logsumexp(axis_logs(t)/t)

    def minimum(fun):
        out = minimize_scalar(fun, method="bounded", bounds=(1e-6, 1-1e-6),
                              options={"xatol": 1e-12})
        if not out.success or not 0.01 < out.x < 0.99:
            raise RuntimeError("Missing interior optimum")
        return out

    opt = minimum(envelope)
    logq = axis_logs(opt.x)/opt.x
    logq -= logsumexp(logq)
    log_replacement = logq[:, None] - np.log(2)
    fixed = minimum(lambda t: logsumexp(t*logp + (1-t)*log_replacement))
    np.testing.assert_allclose(fixed.fun, opt.fun, atol=1e-11, rtol=0)
    tilted = np.exp(opt.x*logp + (1-opt.x)*log_replacement - opt.fun)
    np.testing.assert_allclose((tilted*(logp-log_replacement)).sum(), 0,
                               atol=1e-7, rtol=0)
    return -opt.fun


def main():
    with Path(__file__).with_name("exact.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if [int(row["n"]) for row in rows[:18]] != list(range(1, 19)):
        raise ValueError("Expected rows for n=1 through n=18")
    errors = []
    for row in rows[:18]:
        for name, biases in BIASES.items():
            distance, fixed = distance_lp(int(row["n"]), *biases)
            errors.append(abs(distance-float(row[name])))
            if name == "parallel":
                errors.append(abs(fixed-float(row["parallel_fixed"])))
    if max(errors) > 5e-8:
        raise ArithmeticError(f"Unexpected distance discrepancy {max(errors)}")
    print(f"36 LPs and 18 fixed comparisons passed. Max decimal error {max(errors):.3g}")
    rates = {name: exponent(biases) for name, biases in BIASES.items()}
    np.testing.assert_allclose([rates["parallel"], rates["perpendicular"]],
                               [0.032918092884, 0.030441457522], rtol=0, atol=1e-10)
    for name, rate in rates.items():
        print(f"{name} exponent {rate:.11f} nats per use")


if __name__ == "__main__":
    main()
