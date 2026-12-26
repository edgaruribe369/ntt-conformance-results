"""State-level checks of coherent label encodings, finite grids and the penalty."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import product
from math import cos, pi, sqrt
import numpy as np
from certificates import B, certificate

rng = np.random.default_rng(261226)
tol = 3e-9


def arrange(strings, masks, selected):
    """Compress unused product basis labels on the two sides of a cut."""
    parts = []
    for keep in (True, False):
        visible = [k for k, S in enumerate(masks)
                   if (S & selected if keep else S - selected)]
        tuples = [tuple(row[visible]) for row in strings]
        names = dict.fromkeys(tuples)
        index = {a: j for j, a in enumerate(names)}
        parts.append(np.array([index[a] for a in tuples]))
    return parts


def branch(z, p, score, masks, i):
    row, col = arrange(z, masks, masks[i])
    u = np.zeros((1+max(row), 1+max(col)))
    v = np.zeros_like(u)
    u[row, col] = np.sqrt(p)
    v[row, col] = np.sqrt(p)*score
    assert abs(np.linalg.norm(u)-1) < tol and abs(np.linalg.norm(v)-1) < tol
    assert abs(np.vdot(u, v)) < tol
    left, s, _ = np.linalg.svd(u, full_matrices=False)
    assert np.all((s < 1e-12) | (s > 1e-8))
    support = left[:, s > 1e-10]
    Q = np.eye(len(u))-support @ support.T
    eta = np.linalg.svd(u @ v.T @ Q, compute_uv=False).sum()

    # Construct the local operator using only visible controls. Conditioning
    # on extra visible labels does not alter this Markov conditional law.
    groups = {}
    visible = [k for k, S in enumerate(masks) if k != i and S & masks[i]]
    for j, x in enumerate(z):
        groups.setdefault(tuple(x[visible]), []).append(j)
    T = np.zeros_like(Q)
    for indices in groups.values():
        r, first, inv = np.unique(row[indices], return_index=True, return_inverse=True)
        mass = np.bincount(inv.ravel(), weights=p[indices])
        g = np.sqrt(mass/mass.sum())
        vals = z[np.array(indices)[first], i]
        f = g*(vals-g**2 @ vals)
        if np.linalg.norm(f) > tol:
            T[np.ix_(r, r)] = np.outer(f/np.linalg.norm(f), g)
    assert np.linalg.norm(T.T @ u) < tol
    assert np.linalg.norm(T, ord=2) < 1+tol
    witness = np.vdot(v, T@u)
    assert witness <= eta+tol
    return eta, witness, support.shape[1]


def test_pentagon(target):
    z = np.array(list(product(range(4), repeat=5)))
    w = np.array(B, dtype=np.int64)[z, np.roll(z, -1, axis=1)].prod(axis=1)
    z, w = z[w > 0], w[w > 0]
    masks = [{i, (i+1)%5} for i in range(5)]
    p = w/w.sum()
    score = 2*z.sum(axis=1)-15
    score = score / np.sqrt(p @ (score**2))
    for i in range(5):
        eta, witness, rank = branch(z, p, score, masks, i)
        assert rank == 16 and max(abs(eta-target), abs(witness-target)) < tol
    print("Five compressed physical cuts: rank 16, amplitude %.10f" % eta)


def test_gibbs():
    count = 0
    for masks in [[{0}, {1}, {0, 1}], [{0, 1}, {1, 2}, {2, 3}, {3, 0}],
                  [{0}, {0, 1}, {0, 1, 2}, {2}], [{0, 1, 2}, {2}, {3}]]:
        m = len(masks)
        for L in [2, 3, 4]:
            z = np.array(list(product(np.arange(L)-(L-1)/2, repeat=m)))
            A = np.eye(m)*1.1
            for j in range(m):
                for i in range(j):
                    if masks[i] & masks[j]:
                        A[i, j] = A[j, i] = rng.uniform(-.29, .29)
            p = np.exp(-.5*np.sum((z@A)*z, axis=1))
            p /= p.sum()
            h = rng.uniform(.1, 1., m)
            score = z@h
            sigma = np.sqrt(p@(score**2))
            for i in range(m):
                eta, witness, _ = branch(z, p, score/sigma, masks, i)
                rows = np.moveaxis(p.reshape((L,)*m), i, -1).reshape(-1, L)
                x = np.arange(L)
                pred = np.sqrt(rows.sum(1)*(rows @ (x*x))-(rows@x)**2).sum()
                assert abs(pred*h[i]/sigma-witness) < tol
                count += 1
    print(count, "overlapping, disjoint and nested cut checks passed")


def envelope():
    count = 0
    for n in range(4, 102):
        gamma = cos(pi/n) if n%2 else 1.
        B0 = np.roll(np.eye(n), 1, axis=1)
        G = np.eye(n)+(B0+B0.T)/(2*gamma)
        eig = np.linalg.eigvalsh(G)
        assert abs(eig[0]) < tol and np.sum(eig < tol) == (2 if n%2 else 1)
        assert abs(G.mean()-(1+1/gamma)/n) < tol
        count += 1
    print(count, "cyclic Gram spectra passed")


def pentagon_grid(L, delta, spacing):
    # Exact finite sums evaluated numerically by a transfer matrix.
    x = (np.arange(L)-(L-1)/2)*spacing
    a = x[:, None]
    logT = -(1+delta)*(a*a+x*x)/4-a*x/(2*cos(pi/5))
    T = np.exp(logT-logT.max())
    P = [np.linalg.matrix_power(T, j) for j in range(6)]
    Z = np.trace(P[5])
    variance = 5*sum(np.sum(a*x*P[j]*P[5-j].T) for j in range(5))/Z
    # Average conditional standard deviation, using explicit centered squares.
    logfibers = logT[:, :, None]+logT[None, :, :]
    fibers = np.exp(logfibers-logfibers.max(axis=1, keepdims=True))
    weights = fibers.sum(1)
    means = (fibers*x[None, :, None]).sum(1)/weights
    ss = (fibers*(x[None, :, None]-means[:, None, :])**2).sum(1)
    value = (P[3].T*P[2]*np.sqrt(ss/weights)).sum()/Z/sqrt(variance)
    assert 0 < value < 5**(-.25)+tol
    return value


if __name__ == "__main__":
    test_pentagon(certificate())
    test_gibbs()
    envelope()
    for L, delta, spacing in [(5, .15, 1.6), (9, .08, 1.6), (17, .04, 1.4),
                              (33, .02, 1.2), (65, .01, 1.)]:
        print(f"Grid {L:2d}, diagonal shift {delta:.2f}, step {spacing:.1f}: "
              f"{pentagon_grid(L, delta, spacing):.8f}")
