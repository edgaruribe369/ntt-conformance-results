"""Independent tensor checks for the cat pair reductions and examples."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from itertools import combinations
from math import pi, sqrt

import numpy as np
from scipy.spatial.distance import pdist

from geometry import fibonacci, polygon_and_center


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def scalar(a, b, p):
    x = sqrt(1-p)*a
    y = sqrt(p)*b
    t = abs(x)**2 + abs(y)**2
    z = x*y
    i, j = np.triu_indices(len(a), 1)
    return np.sqrt(t[i] + t[j] + 2*abs(z[i]-z[j]))


def tensor_scores(a, b, p):
    n = len(a)
    u = np.zeros(1 << n)
    u[0], u[-1] = sqrt(1-p), sqrt(p)
    v = np.zeros(1 << n, complex)
    for site in range(n):
        word = 1 << (n-1-site)
        v[word], v[((1 << n)-1) ^ word] = a[site], b[site]
    scores = []
    for i, j in combinations(range(n), 2):
        ref, sig = [np.moveaxis(state.reshape([2]*n), (i, j), (0, 1)).reshape(4, -1)
                    for state in (u, v)]
        x = (ref @ sig.conj().T)[:, 1:3]
        scores.append(np.linalg.svd(x, compute_uv=False).sum())
    return np.array(scores)


def check_random_tensors():
    rng = np.random.default_rng(6248)
    count = 0
    for n in range(3, 10):
        for _ in range(18):
            signal = rng.normal(size=(2, n)) + 1j*rng.normal(size=(2, n))
            a, b = signal/np.linalg.norm(signal)
            p = rng.uniform(.0001, .9999)
            target = scalar(a, b, p)
            actual = tensor_scores(a, b, p)
            check(np.max(abs(target-actual)) < 1e-12, "Pair formula differs from tensors")
            count += len(actual)
    print(f"{count} trace-norm pair calculations matched direct partial traces")


def check_weighted():
    n = 8
    for p in (.02, .1, .25, .5):
        signs = (-1.)**np.arange(n)
        a = np.full(n, sqrt((1-p)/n))
        b = signs*sqrt(p/n)
        pairs = list(combinations(range(n), 2))
        scores = tensor_scores(a, b, p)
        ring_scores = [s for (i, j), s in zip(pairs, scores) if j-i in (1, n-1)]
        check(np.max(abs(np.array(ring_scores)-sqrt(2/n))) < 1e-12,
              "Even-ring saturation failed")
    print("Four weighted bipartite equality witnesses passed")


def check_geometry():
    count = 0
    for n in (4, 5, 7, 8, 16, 35, 80, 151):
        plane = fibonacci(n)
        w = plane[:, 0] + 1j*plane[:, 1]
        i, j = np.triu_indices(n, 1)
        balanced = (abs(w[i]-w[j])+abs(w[i]+w[j]))/2
        a = b = w/sqrt(2*n)
        check(np.max(abs(scalar(a, b, .5)*sqrt(n)-balanced)) < 1e-12,
              "Balanced distance formula failed")
        finite_upper = pi/sqrt(6)*sqrt((2*n-1)/(2*n-2))
        check(balanced.mean() <= finite_upper + 1e-12, "Projection bound failed")
        for p in (1e-6, 2e-6, 4e-6):
            distance = abs(w[i]-w[j]).mean()
            strength = distance/2
            a = np.full(n, sqrt((1-p*strength**2)/n))
            b = sqrt(p)*strength*w/sqrt(n)
            result = scalar(a, b, p).mean()**2/(2/n)
            approximation = 1+p*(-1+distance**2/4)
            check(abs(result-approximation) < 8*p*p, "Small-branch expansion failed")
            count += 1
    print(f"{count} fixed-geometry small-branch comparisons and 8 balanced reductions passed")


def check_examples():
    n, p, k = 8, .0001, .719
    sample = polygon_and_center(n, 7)
    w = sample[:, 0] + 1j*sample[:, 1]
    a = np.full(n, sqrt((1-p*k*k)/n))
    b = sqrt(p)*k*w/sqrt(n)
    actual = tensor_scores(a, b, p).mean()/sqrt(2/n)
    regular = pdist(polygon_and_center(8, 8)).mean()
    q = 1-p
    upper = sqrt(np.linalg.eigvalsh([[q, sqrt(p*q)*regular/2],
                                    [sqrt(p*q)*regular/2, p]])[-1])
    check(actual > upper, "Eight-site witness did not beat the restricted upper")
    print(f"Eight-site direct tensor gap over restricted upper {actual-upper:.11g}")

    a = np.array([1., 1., 1., 0.])/sqrt(6)
    b = a*np.exp(2j*pi*np.arange(4)/3)
    actual = tensor_scores(a, b, .5).mean()
    check(abs(actual - (1+sqrt(3))/4) < 1e-12, "Balanced four-site witness failed")
    print("Balanced four-site witness passed")


if __name__ == "__main__":
    check_random_tensors()
    check_weighted()
    check_geometry()
    check_examples()
