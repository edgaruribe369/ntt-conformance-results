"""Reproduce the noisy reference calculations for the two flagged qubit devices.

Run with Python 3.10+, NumPy and SciPy. No external data are used.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import sqrt
import numpy as np
from scipy.optimize import minimize_scalar

I, X, Y, Z = np.array([np.eye(2), [[0, 1], [1, 0]], [[0, -1j], [1j, 0]],
                       [[1, 0], [0, -1]]], dtype=complex)
PAULI = (I, X, Y, Z)
LEFT = np.array([np.kron(p, I) for p in PAULI])
RIGHT = np.array([np.kron(I, p) for p in PAULI])
MASS = np.array([1/4, 3/4])
WEIGHTS = {
    'A': np.array([[15/16, 1/48, 1/48, 1/48], [7/16, 3/16, 3/16, 3/16]]),
    'B': np.array([[1, 0, 0, 0], [0, 1/3, 1/3, 1/3]])
}


def check(condition):
    if not condition:
        raise ArithmeticError("noisy memory comparison failed")


def envelope(c, v, r):
    """Twice the maximum normalized branch trace norm for r in [0,1]."""
    t0 = sqrt(max(0, 1-c*c))
    a, b = 1+v*r, 1-v*r
    p = 4*v*v-a*a
    if p <= 0:
        return 2.0
    opt = np.clip(2*v*b/sqrt(p*(p+b*b)), t0, 1)
    return max(2.0, sqrt(4*v*v-p*t0*t0)+abs(r-v),
               sqrt(4*v*v-p*opt*opt)+b*opt)


def prediction(c, v, eps):
    return 5*envelope(c, v, 0)/48, envelope(c, v, min(1, 4*eps))/8


def probe_outputs(ts, visibility, unitary):
    """Prepare a batch of pure probes and apply the memory as a Pauli mixture."""
    x = np.asarray(ts)
    kets = np.stack([np.sqrt((1+x)/2), 0*x, 0*x, np.sqrt((1-x)/2)], axis=-1)
    kets = kets @ unitary.T
    probes = kets[..., :, None] * kets[..., None, :].conj()
    noisy = visibility*probes+(1-visibility)*sum(u@probes@u for u in RIGHT)/4
    marginal = np.trace(noisy.reshape(-1, 2, 2, 2, 2), axis1=1, axis2=3)
    source = np.kron(I/2, marginal)
    images = np.array([u@noisy@u for u in LEFT])
    actual = {device: np.einsum('ia,atjk,i->itjk', rows, images, MASS)
              for device, rows in WEIGHTS.items()}
    return actual, source


def direct(ts, v, unitary, device, shift):
    actual, source = probe_outputs(ts, v, unitary)
    return distances(actual[device], source, shift)


def distances(actual, source, shift):
    law = MASS + np.array([-shift, shift])
    diff = actual-law[:, None, None, None]*source
    return np.abs(np.linalg.eigvalsh(diff)).sum(axis=(0, 2))/2


def optimize(c, v, eps, unitary):
    """Minimize over the simulated law and maximize over the Schmidt parameter.

    Both device matrices use Pauli weights directly. Each inner optimization
    samples a grid and refines local maxima. The outer minimization includes
    opposite-direction moves as well as both extremes and zero.
    """
    ts = np.linspace(sqrt(max(0, 1-c*c)), 1, 65)
    states, source = probe_outputs(ts, v, unitary)

    def maximum(device, shift):
        values = distances(states[device], source, shift)
        best = max(values)
        top = np.nonzero((values[1:-1] > values[:-2]+1e-14) &
                         (values[1:-1] > values[2:]+1e-14))[0]+1
        for idx in top:
            result = minimize_scalar(
                lambda t: -direct([t], v, unitary, device, shift)[0],
                bounds=(ts[idx-1], ts[idx+1]), method='bounded',
                options={'xatol': 1e-10})
            check(result.success)
            best = max(best, -result.fun)
        return best

    def minimum(device):
        if eps == 0:
            return maximum(device, 0)
        lo, hi = max(-eps, -3/4), min(eps, 1/4)
        result = minimize_scalar(lambda x: maximum(device, x),
                                 bounds=(lo, hi), method='bounded',
                                 options={'xatol': 1e-10})
        check(result.success)
        return min(result.fun, *(maximum(device, x) for x in (lo, 0, hi)))

    return minimum('A'), minimum('B')


def haar(rng):
    matrix = rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2))
    q, r = np.linalg.qr(matrix)
    return q @ np.diag(np.diag(r)/np.abs(np.diag(r)))


def main():
    rng = np.random.default_rng(20261226)
    grid = np.linspace(0, 1, 101)
    for r in grid:
        for v in grid:
            check(abs(envelope(1, v, r)-max(2, 3*v-r)) < 1e-12)
    print("10201 full-concurrence envelope comparisons passed")
    for eps in grid:
        r = min(4*eps, 1)
        best_visibility = (2+r)/3
        a, b = prediction(1, best_visibility, eps)
        check(abs(max(a-b, 0)-max(5*r-2, 0)/48) < 1e-12)
    print("101 optimal visibility evaluations passed")
    special = [(0, 1, 1), (1, 0, 1), (1, 1, 0), (1, 1, 1/8),
               (1, 1, 1), (1, 4/5, 1), (1, 17/20, 9/80), (1, 1, 9/80),
               (1, 49/60, 9/80), (3/4, 9/10, 3/20), (3/4, 9/10, 4/25),
               (sqrt(8)/5, 1, 1), (2/3, 19/25, 1/200), (3/5, .995, .22)]
    examples = special + [(rng.uniform(), rng.uniform(), rng.uniform(0, .27))
                          for _ in range(24)]
    for c, v, eps in examples:
        unitary = np.kron(haar(rng), haar(rng))
        observed = np.array(optimize(c, v, eps, unitary))
        theory = np.array(prediction(c, v, eps))
        check(np.max(abs(observed-theory)) < 2e-8)
    print(f"{2*len(examples)} direct matrix minimax comparisons passed (tolerance 2e-8)")
    for c, v, eps in special[6:11]:
        a, b = prediction(c, v, eps)
        print(f"c={c:g}, v={v:.8f}, eps={eps:g}, A={a:.10f}, B={b:.10f}, A-B={a-b:.10f}")
    c, v, eps = 3/4, 9/10, 3/20
    t0 = sqrt(1-c*c)
    opt = minimize_scalar(lambda t: -direct([t], v, np.eye(4), 'B', eps)[0],
                          bounds=(t0, 1), method='bounded', options={'xatol': 1e-13})
    endpoints = direct([t0, 1], v, np.eye(4), 'B', eps)
    a, b = prediction(c, v, eps)
    check(opt.success and max(endpoints) < a < -opt.fun and abs(-opt.fun-b)<1e-12)
    print(f"Interior probe concurrence {sqrt(1-opt.x**2):.6f}, endpoint errors "
          f"{endpoints[0]:.10f} and {endpoints[1]:.10f}")


if __name__ == '__main__':
    main()
