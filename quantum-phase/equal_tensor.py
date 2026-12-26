"""Cross-check the equal-angle comparison using full five-site state vectors."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import numpy as np

rng = np.random.default_rng(485902)
tol = 1.e-9


def check(ok):
    if not ok:
        raise ArithmeticError("Equal-angle check failed")


def direct(c):
    t, d = c*c, c**3
    x = np.sqrt((1-c)/(1+c))
    pair = np.array([[1, 0, 0, x*x], [0, x, x, 0]]).T
    out = np.array([[x*x, 0, 0, -1], [0, -x, x, 0]]).T
    pair /= np.linalg.norm(pair, axis=0)
    out /= np.linalg.norm(out, axis=0)
    alpha, beta = np.linalg.qr(rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)))[0][:, 0]

    def modes(n):
        weights = np.array([j.bit_count() for j in range(2**n)])
        v = (x**weights)[:, None]*(weights[:, None] % 2 == np.arange(2))
        return v/np.linalg.norm(v, axis=0)

    u = modes(5) @ [alpha, beta]
    T = pair.T @ u.reshape(4, 8) @ modes(3)
    w = np.array([alpha/np.sqrt(1+t*d), beta/np.sqrt(1-t*d)])
    form = np.array([[w[0], w[1]], [w[1], w[0]]])*np.sqrt(
        np.outer([1+t, 1-t], [1+d, 1-d])/2)
    check(np.linalg.norm(form-T) < tol)
    r = (1-t)/(1+t)
    p, q = r*(1-d)/(1+d), r*(1+d)/(1-d)
    W = np.array([[p, 0, 0, -np.sqrt(q)], [0, q, -np.sqrt(p), 0],
                  [0, np.sqrt(p), -1, 0], [np.sqrt(q), 0, 0, -1]])
    Z = np.eye(2)-T.conj().T @ T
    penalty = np.kron(np.diag([-1, 1]), Z.T)
    for i in range(5):
        B = np.kron(out, modes(3)).reshape([2]*5 + [4])
        C = np.moveaxis(B, 4, 0).reshape(32, 4)
        check(np.linalg.norm(2*B.reshape(32, 4).T @ C - W) < tol)
        U = np.linalg.qr(rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)))[0]
        m = (U @ T).ravel()
        check(abs(np.vdot(m, penalty @ m)) < tol)
        phase = np.exp(2j*np.pi*i/5)
        M = np.eye(4) + t/4*penalty - (phase*W+phase.conjugate()*W.T)/2
        check(np.linalg.eigvalsh(M).min() >= -tol)


if __name__ == "__main__":
    for c in np.linspace(0., .99999, 100):
        direct(c)
    print("100 full tensor comparisons and 500 Fourier and zero-cost checks passed")
