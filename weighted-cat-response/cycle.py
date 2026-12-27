"""Solve the first-order phase loss on odd cycles with positive site masses."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import asin, isfinite, pi, sin
import sys

import numpy as np
from scipy.optimize import minimize

from validate import check, incidence, tensor_mean


def root(increasing_residual):
    """Bisect an increasing residual with a root in [0,1]."""
    left, right = 0., 1.
    for _ in range(56):
        center = (left+right)/2
        if increasing_residual(center) < 0:
            left = center
        else:
            right = center
    return (left+right)/2


def angles(masses):
    """Return a regime label and optimal phase departures."""
    weights = np.array(masses, dtype=float)
    n = len(weights)
    if n < 3 or n % 2 == 0 or any(not isfinite(w) or w <= 0 for w in weights):
        raise ValueError("Expected an odd list of at least three finite positive masses")
    j = int(weights.argmin())
    ratios = weights[j]/weights
    others = [i for i in range(n) if i != j]
    out = np.zeros(n)
    if sum(ratios[others]) <= 1:
        out[j] = pi
        return "concentrated", out
    a = sum(asin(ratios[i]) for i in others)
    if a >= pi/2:
        u = root(lambda v: sum(asin(r*v) for r in ratios)-pi)
        return "all small", np.arcsin(ratios*u)
    u = root(lambda v: 1-sum(asin(ratios[i]*v) for i in others)/asin(v))
    out = np.arcsin(ratios*u)
    out[j] = pi-out[j]
    return "one large", out


def evaluate(masses):
    weights = np.array(masses, dtype=float)
    regime, departure = angles(weights)
    loss = float(np.dot(weights/weights.sum(), np.sin(departure/2)**2))
    return regime, loss, departure


def phase_vector(departure):
    phases = np.ones(len(departure), complex)
    for i in range(1, len(departure)):
        phases[i] = -phases[i-1]*np.exp(1j*departure[i])
    check(abs(phases[0]+phases[-1]*np.exp(1j*departure[0])) < 3e-12,
          "Edge phases do not close")
    return phases


def test():
    rng = np.random.default_rng(1208)
    comparison_count = 0
    tensor_count = 0
    converged = 0
    for n in (3, 5, 7, 9, 15):
        cases = [np.full(n, 1/n)]
        cases += [np.r_[m, np.full(n-1, (1-m)/(n-1))]
                  for m in (1/(n*n), .75/n, .95/n)]
        cases += list(rng.dirichlet(np.ones(n)*2, size=13))
        edges = [(i, (i+1) % n) for i in range(n)]
        matrix = incidence(n, edges)
        for k, weights in enumerate(cases):
            regime, loss, departure = evaluate(weights)
            check(abs(departure.sum()-pi) < 2e-12, "Angle budget failed")
            if k == 0:
                check(abs(loss-sin(pi/(2*n))**2) < 1e-13, "Uniform formula failed")
            if regime != "concentrated":
                stationary = weights*np.sin(departure)
                check(stationary.max()-stationary.min() < 2e-12,
                      "Interior derivatives do not agree")
            phase = phase_vector(departure)
            response = np.sqrt(weights)*(matrix.T @ phase)/2
            check(abs(np.vdot(response, response).real-(1-loss)) < 2e-12,
                  "Dual witness mismatch")

            def objective(delta):
                return float(weights @ np.sin(delta/2)**2), weights*np.sin(delta)/2

            constraint = {"type": "eq", "fun": lambda d: d.sum()-pi,
                          "jac": lambda d: np.ones(n)}
            for initial in rng.dirichlet(np.ones(n), size=6)*pi:
                trial = minimize(objective, initial, jac=True, method="SLSQP",
                                 constraints=constraint, bounds=[(0, pi)]*n,
                                 options={"ftol": 1e-13, "maxiter": 220})
                if trial.success:
                    converged += 1
                    check(trial.fun >= loss-3e-10, "Search beat the scalar solution")
                comparison_count += 1

            if k < 4 and n <= 9:
                law = np.sqrt(abs(matrix) @ weights)
                law /= law.sum()
                product = sum(law*np.sqrt(abs(matrix) @ weights))
                for p in (1e-5, 1e-6):
                    a = np.sqrt((1-p*(1-loss))*weights)
                    b = np.sqrt(p)*response
                    score = tensor_mean(law, edges, a, b, p)
                    check(abs((score/product)**2-(1-p*loss)) < 3*p*p,
                          "Cycle tensor witness slope failed")
                    tensor_count += 1

    for m in (.05, .075, .1, .2):
        regime, score, _ = evaluate([m]+[(1-m)/4]*4)
        print(f"five-cycle m={m:.3f} {regime:12s} loss={score:.10f}")
    print(f"{converged}/{comparison_count} cycle searches converged without exceeding the formula")
    print(f"{tensor_count} direct tensor slope checks passed")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        test()
    else:
        regime, loss, departure = evaluate([float(arg) for arg in sys.argv[1:]])
        print(f"Regime {regime}, first-order loss {loss:.12f}")
        print("Departures in radians", " ".join(f"{angle:.12f}" for angle in departure))
