"""Translation eigenspaces and a competing two-run phase construction."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import pi, sqrt
import numpy as np

rng = np.random.default_rng(201006)
tol = 1.e-10
P = np.array([[1, 0, 0, 0], [0, 1/sqrt(2), 1/sqrt(2), 0]]).T
Q = np.array([[0, -1/sqrt(2), 1/sqrt(2), 0], [0, 0, 0, 1]]).T


def check(ok):
    if not ok:
        raise ArithmeticError("Translation check failed")


def shift(w):
    return np.moveaxis(w, -1, 0)


def cut(u, i):
    return np.moveaxis(u, (i, (i+1) % u.ndim), (0, 1)).reshape(4, -1)


def score(u, v):
    # Compute every trace norm directly, using the nullspace of the cut.
    out = []
    for i in range(u.ndim):
        A, B = cut(u, i), cut(v, i)
        lam, E = np.linalg.eigh(A @ A.conj().T)
        check(np.count_nonzero(lam < tol) == 2)
        out.append(np.linalg.svd(A @ B.conj().T @ E[:, :2], compute_uv=False).sum())
    return np.array(out)


def witness(u, x, t):
    n = u.ndim
    total = np.zeros_like(u, dtype=complex)
    for i in range(n):
        m = Q @ np.diag([x[i], t[i]]) @ P.T @ cut(u, i)
        total += np.moveaxis(m.reshape(u.shape), (0, 1), (i, (i+1) % n))
    v = total / np.linalg.norm(total)
    check(abs(np.vdot(u, v)) < tol)
    return v, np.linalg.norm(total)/n


def gains(n):
    phi = 2*pi*np.arange(n)/n
    return -(n-2)*np.cos(phi) + 4*np.abs(np.sin(phi))


def modes(n):
    u = np.zeros(2**n)
    u[2**np.arange(n)] = 1/sqrt(n)
    u = u.reshape([2]*n)
    for k, gain in enumerate(gains(n)):
        phase = np.exp(2j*pi*k/n)
        x = phase**np.arange(n)
        # When the diagonal gain is negative an antidiagonal map gives zero gain.
        cap = sqrt((1+max(gain, 0.)/n)/n)
        if gain > 0:
            v, lower = witness(u, x, 1j*x if k*2 <= n else -1j*x)
            check(abs(lower-cap) < tol)
        else:
            v = np.zeros_like(u, dtype=complex)
            for i in range(n):
                m = Q[:, ::-1] @ P.T @ cut(u, i)
                v += x[i]*np.moveaxis(m.reshape(u.shape), (0, 1), (i, (i+1) % n))
            check(abs(np.linalg.norm(v)/n-cap) < tol)
            v /= np.linalg.norm(v)
        check(np.linalg.norm(shift(v)-phase.conjugate()*v) < tol)
        check(abs(np.vdot(u, v)) < tol and max(abs(score(u, v)-cap)) < tol)
        # Independently project a random codeword onto the same momentum.
        w = rng.normal(size=u.shape) + 1j*rng.normal(size=u.shape)
        v = np.zeros_like(w)
        for z in x:
            v += z*w
            w = shift(w)
        v -= np.vdot(u, v)*u
        v /= np.linalg.norm(v)
        check(np.linalg.norm(shift(v)-phase.conjugate()*v) < tol)
        check(max(score(u, v)) <= cap+tol)


def two_runs(n):
    k, w = n-2, pi*(n % 2)
    m = round((n+k*w/4)/2)
    sig = np.where(np.arange(n) < m, 1., -1.)
    d = 2*(sig+np.roll(sig, -1))/k
    d += (w-sum(d))/n
    check(abs(sum(d)-w) < tol)
    value = k*np.cos(d).sum()+4*np.abs(np.sin((d+np.roll(d, 1))/2)).sum()
    eig = max(gains(n))
    if n == 14:
        u = np.zeros(2**n)
        u[2**np.arange(n)] = 1/sqrt(n)
        u = u.reshape([2]*n)
        x = np.r_[1, np.cumprod(-np.exp(1j*d))[:-1]]
        t = np.exp(1j*np.angle(np.roll(x, -1)-np.roll(x, 1)))
        v, lower = witness(u, x, t)
        check(abs(n*lower**2 - (1+value/n**2)) < tol)
        check(abs(np.vdot(v, shift(v))) < 1-tol)
        check(np.mean(score(u, v))+tol >= lower > sqrt((1+eig/n)/n))
    return value-n*eig


if __name__ == "__main__":
    for n in range(5, 11):
        modes(n)
    print("45 momentum sectors checked with full tensors and direct trace norms")
    gap = {n: two_runs(n) for n in range(5, 513)}
    for parity, first in [(0, 14), (1, 29)]:
        wins = [n for n in gap if n % 2 == parity and gap[n] > tol]
        check(wins == list(range(first, 513, 2)))
        print(f"Two-run trial first beats eigenvector cap at n={first} "
              f"for this parity in 5..512, scaled gap {gap[first]:.6f}")
        last = 512-parity
        s = pi if parity else 2*pi
        check(abs(gap[last]-(4-s)**2/2) < .1)
