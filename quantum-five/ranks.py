"""Mixed marginal ranks, isolated-edge charges and split-sector inequalities."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import product
import numpy as np

rng = np.random.default_rng(317072)
tol = 1.e-8
patterns = {"same": "23333", "distinct": "23333", "double": "23333",
            "two isolated": "23233", "split": "22323", "split double": "22323"}


def check(test):
    if not test:
        raise ArithmeticError("Mixed-rank check failed")


def random(*dims):
    return rng.normal(size=dims) + 1j*rng.normal(size=dims)


def norm2(v):
    return np.vdot(v, v).real


def anchor(kind):
    u = np.zeros([2]*5, complex)
    if kind.startswith("split"):
        u[0, 0, 0] = random(2, 2)
        if kind == "split":
            u[1, 1, 1, 0, 0] = random()
        else:
            u[1, 0, 0, 0, 0] = u[0, 1, 0, 0, 0] = u[0, 0, 1, 0, 0] = random()
    else:
        # Sites A B R T L. The constraints fix the pair ranks before filtering.
        for a, b, r, t, l in product(range(2), repeat=5):
            if kind == "two isolated":
                accept = a == b and r == t and b*r + t*l + l*a == 0
            elif kind == "double":
                accept = a+b == 0 and t*(r+l) == 0
            else:
                accept = (a == b and t*(r+l) == 0 and (1-b)*r == 0
                          and l*(a == (kind == "distinct")) == 0)
            if accept:
                u[a, b, r, t, l] = random()
        if kind == "double":
            u[1, 0, 0, :, 0] = u[0, 1, 0, :, 0] = random(2)
    # Nonsingular local filters retain the rank pattern and zero directions.
    for i in range(5):
        M = np.eye(2) + .35*np.triu(random(2, 2))
        u = np.moveaxis(np.tensordot(M, u, axes=(1, i)), 0, i)
    return u / np.linalg.norm(u)


def cut(u, i):
    return np.moveaxis(u, (i, (i+1) % 5), (0, 1)).reshape(4, 8)


def trial(kind):
    u = anchor(kind)
    bases, charges, ranks = [], [], []
    for i in range(5):
        U = cut(u, i)
        P, s, _ = np.linalg.svd(U)
        k = int(sum(s > 1.e-10))
        check(s[k-1] > 1.e-7 and s[k] < 1.e-12)
        ranks.append(k)
        bases.append((P[:, k:], P[:, :k].conj().T @ U))
        if k == 3:
            q = P[:, -1].reshape(2, 2)
            charges.append([norm2(q.conj().T @ U.reshape(2, -1)),
                            norm2(q.conj() @ cut(u, (i+1) % 5).reshape(2, -1))])
            check(sum(charges[-1]) <= 1 + tol)
        else:
            charges.append(None)
    check("".join(map(str, ranks)) == patterns[kind])
    v = random(*u.shape)
    v -= np.vdot(u, v)*u
    v /= np.linalg.norm(v)
    for _ in range(6):
        e = []
        for i, (Q, D) in enumerate(bases):
            L, _, R = np.linalg.svd(Q.conj().T @ cut(v, i) @ D.conj().T,
                                    full_matrices=False)
            m = Q @ L @ R @ D
            e.append(np.moveaxis(m.reshape(u.shape), (0, 1), (i, (i+1) % 5)))
        total = sum(e)
        check(norm2(total) <= 10 + tol)
        overlaps = [2*abs(np.vdot(e[i], e[(i+1) % 5])) for i in range(5)]
        for i in range(5):
            j = (i+1) % 5
            if ranks[i] == ranks[j] == 3:
                check(overlaps[i] <= charges[i][0] + charges[j][1] + tol)
            if ranks[i] == 2 and ranks[i-1] == ranks[j] == 3:
                check(overlaps[i-1] + overlaps[i] <= 1 + charges[i-1][0]
                      + charges[j][1] + tol)
        if kind.startswith("split"):
            c2 = norm2(u.reshape(8, 4)[1:, 0])
            # The only shared nonvacuum ABC string of the first two is 010.
            X = sum(norm2(w.reshape(8, 4)[[1, 3, 4, 5, 6, 7], 1:]) for w in e[:2])
            bound = 7-X + 2*np.sqrt(2*(X+c2))
            check(norm2(total) <= bound + tol and bound <= 9 + c2 + tol)
        v = total / np.linalg.norm(total)


if __name__ == "__main__":
    for kind, pattern in patterns.items():
        for _ in range(32):
            trial(kind)
        print(pattern, kind, "passed 32 anchors with six polar updates each")
