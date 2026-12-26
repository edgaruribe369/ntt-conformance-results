"""Test vector correction for random complex contractions and the sharp disjoint law."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import numpy as np

rng = np.random.default_rng(51226)
tol = 1.e-10


def apply(T, S, u):
    other = [j for j in range(u.ndim) if j not in S]
    axes = [*S, *other]
    return (T@u.transpose(axes).reshape(len(T), -1)).reshape(u.shape).transpose(
        np.argsort(axes)).reshape(-1)


def cnormal(shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)


def correction(n):
    U, V = np.linalg.qr(cnormal((2**n, 2)))[0].T
    u = U.reshape((2,)*n)
    vectors = []
    for i in range(n):
        mask = [i, (i+1)%n]
        T = cnormal((4, 4))
        T /= np.linalg.norm(T, ord=2)
        T *= np.exp(-1j*np.angle(np.vdot(V, apply(T, mask, u))))
        w, z = apply(T, mask, u), apply(T.conj().T, mask, u)
        b = -np.ones(n)/np.sqrt(n)
        b[mask] += np.sqrt(n)/2
        loss = np.linalg.norm(z)**2
        K = n/2-1
        y = np.r_[w, np.kron(z.conj(), b)]/np.sqrt(1+K*loss)
        assert np.linalg.norm(y) <= 1+tol
        assert np.vdot(V, y[:len(V)]).real >= abs(np.vdot(V, w))-K*loss/2-tol
        for S, x in vectors:
            if set(mask).isdisjoint(S):
                assert abs(np.vdot(y, x)) < tol
        vectors.append((mask, y))
    gamma = 1 if n%2 == 0 else np.cos(np.pi/n)
    assert np.linalg.norm(np.mean([y for _, y in vectors], axis=0)) <= (
        np.sqrt((1+1/gamma)/n)+tol)


def disjoint(m):
    T = np.diag([0., 0., 1., -1.])
    T[1, 0] = 1
    z = np.zeros((4,)*m)
    z[(0,)*m] = 1
    g = np.zeros_like(z)
    g[(2,)*m] = g[(3,)*m] = np.sqrt(.5)
    for a in np.linspace(0, 1, 21):
        u = np.sqrt(1-a)*z+np.sqrt(a)*g
        w = np.mean([apply(T, [i], u) for i in range(m)], axis=0)
        assert abs(np.vdot(u.reshape(-1), w)) < tol
        v = w/np.linalg.norm(w)
        for i in range(m):
            assert abs(np.linalg.norm(apply(T.T, [i], u))**2-a) < tol
            assert abs(np.vdot(v, apply(T, [i], u))-np.sqrt(1/m+(1-1/m)*a)) < tol


if __name__ == "__main__":
    for n in range(4, 9):
        for j in range(20):
            correction(n)
    for m in range(2, 7):
        disjoint(m)
    print("100 complex orthogonal completion checks passed")
    print("105 disjoint-mask equality cases passed")
