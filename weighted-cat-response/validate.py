"""Check weighted pair slopes using explicit phase witnesses and tensor traces."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import sqrt

import numpy as np
from scipy.optimize import minimize


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def incidence(sites, edges):
    matrix = np.zeros((len(edges), sites))
    for index, (left, right) in enumerate(edges):
        matrix[index, left] = 1
        matrix[index, right] = -1
    return matrix


def tensor_mean(weights, edges, first, second, p):
    sites = len(first)
    tail = (1 << sites) - 1
    reference = np.zeros(1 << sites)
    reference[0], reference[tail] = sqrt(1-p), sqrt(p)
    signal = np.zeros_like(reference, dtype=complex)
    for site, (excitation, hole) in enumerate(zip(first, second)):
        label = 1 << (sites-1-site)
        signal[label] = excitation
        signal[tail ^ label] = hole
    recovered = []
    for left, right in edges:
        ref, sig = [
            np.moveaxis(state.reshape([2]*sites), (left, right), (0, 1)).reshape(4, -1)
            for state in (reference, signal)
        ]
        compressed = (ref @ sig.conj().T)[:, 1:3]
        recovered.append(np.linalg.svd(compressed, compute_uv=False).sum())
    return float(np.dot(weights, recovered))


def triangle(a):
    b = (1-a)/2
    x = min(1, a*a / (b*b+a*a/2))
    g, h = x/2, 1-x
    y = min(1, g/(2*h)) if h else 1
    phase = y + 1j*sqrt(1-y*y)
    phases = np.array([-1, -phase.conjugate(), phase])
    ratio = (1+h+g*g/(2*h))/2 if x < .8 else x
    return np.array([a, b, b]), [(0, 1), (0, 2), (1, 2)], np.array([g,g,h]), phases, ratio


def mixed_graph(q):
    edges = [(0,1), (0,2), (1,2), (3,4), (4,5), (5,6), (3,6)]
    weights = np.r_[np.full(3, 1/6), np.full(4, 1/8)]
    allocation = np.r_[np.full(3, 4/21), (3/7)*np.array([q, .5-q, q, .5-q])]
    delta = .5 + 1j*sqrt(3)/2
    phases = np.array([-1, -delta.conjugate(), delta, 1, -1, 1, 1])
    return weights, edges, allocation, phases, 6/7


def verify(weights, edges, allocation, phases, expected, rng):
    matrix = incidence(len(allocation), edges)
    q = abs(matrix) @ allocation
    product = float(np.sum(weights*np.sqrt(q)))
    deg = abs(matrix).T @ (weights/np.sqrt(q))
    check(np.max(deg) <= product + 2e-11, "product KKT failed")
    check(np.max(abs(deg[allocation>0]-product)) < 2e-11, "support KKT failed")
    local = np.sqrt(allocation)[:, None] * matrix.T * (weights/np.sqrt(q))
    response = local @ phases
    check(abs(np.linalg.norm(response)**2 / product**2 - expected) < 2e-11,
          "exact phase witness mismatch")
    gram = local.T @ local

    def objective(theta):
        z = np.exp(1j*np.r_[0., theta])
        gz = gram @ z
        return -float(np.vdot(z, gz).real), -2*np.imag(z.conj()*gz)[1:]

    best = np.linalg.norm(response)**2
    for start in rng.uniform(-np.pi, np.pi, (12, len(edges)-1)):
        result = minimize(objective, start, jac=True, method="BFGS",
                          options={"gtol": 1e-10, "maxiter": 120})
        best = max(best, -result.fun)
    check(abs(best/product**2-expected) < 3e-9, "numerical dual exceeded formula")
    for p in (1e-4, 1e-5, 1e-6):
        first = sqrt(1-p*expected)*np.sqrt(allocation)
        second = sqrt(p)*response/product
        score = tensor_mean(weights, edges, first, second, p)
        check(abs((score/product)**2 - (1-p*(1-expected))) < 3*p*p,
              "tensor slope mismatch")
    return product


def main():
    rng = np.random.default_rng(2111)
    for a in (.125, .25, 1/3, 1/(sqrt(3)+1), .4, sqrt(2)-1, .55):
        case = triangle(a)
        product = verify(*case, rng)
        print(f"triangle a={a:.8f} product={product:.8f} D^2/M^2={case[-1]:.8f}")
    for q in (0, .07, .25, .42, .5):
        product = verify(*mixed_graph(q), rng)
        check(abs(product**2-7/24) < 2e-11, "mixed product value mismatch")
    print("5 product allocations of the triangle-plus-square graph share slope -1/7")
    print("144 numerical phase starts and 36 direct tensor slope checks passed")


if __name__ == "__main__":
    main()
