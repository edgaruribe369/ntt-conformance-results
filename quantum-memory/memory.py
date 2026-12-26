"""Finite witnesses on noisy quantum memories and a calibrated rate example."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import comb, log2, sqrt

import numpy as np
from ceiling import channels, eye, proj

rng = np.random.default_rng(83421)
tol = 4e-11


def adj(a):
    return a.conj().T


def random(shape):
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)


def aligned(U, V, rank):
    # U,V hold output by environment amplitudes. P,Q are basis matrices.
    d = len(U)
    basis = np.linalg.svd(U, full_matrices=True)[0]
    P, Q = basis[:, :rank], basis[:, rank:]
    L, s, R = np.linalg.svd(adj(P) @ U @ adj(V) @ Q, full_matrices=True)
    J = np.zeros((2, d, d), complex)
    J[0, :rank, :] = adj(L) @ adj(P)
    J[1, :d-rank, :] = R @ adj(Q)
    T = adj(J[1]) @ J[0]
    assert np.linalg.norm(adj(J[0])@J[0]+adj(J[1])@J[1]-np.eye(d)) < tol
    assert abs(np.trace(T@U@adj(V))-sum(s)) < tol
    return P @ adj(P), T, sum(s), J


def witness(U, V, A, B):
    # Standard basis inputs for the logical channel with dilation U,V.
    rank = np.linalg.matrix_rank(U, tol=1e-10)
    P, T, r, _ = aligned(U, V, rank)
    Q = np.eye(len(U))-P
    assert np.linalg.norm(Q @ U) < tol
    m = np.array([[a@adj(b) for b in (U, V)] for a in (U, V)])
    count = 0
    for c in [.0001, .05, .4, 1.]:
        s = c*c/4
        a, p = 1-s, .96
        marginal = a*m[0, 0]+s*m[1, 1]
        accepted = 0.
        average = [np.zeros_like(eye) for _ in range(2)]
        for j in range(4):
            K, L, f, g = eye[j%2], eye[1-j%2], eye[2+j], eye[j//2]
            J = np.kron(np.outer(L, K), T)
            E = np.kron(proj(f)+proj(K)/2, P)+(np.kron(proj(L), Q)+J+adj(J))/2
            F = np.kron(proj(g), P)
            for h, (ops, effect, weight) in enumerate([(A, E, p), (B, F, 1-p)]):
                eig = np.linalg.eigvalsh(effect)
                assert eig.min() >= -tol and eig.max() <= 1+tol
                # Contract the effect with the source's complete reference state.
                average[h] += np.einsum('irjs,sr->ij', effect.reshape(
                    8, len(P), 8, len(P)), marginal)/4
                signal = np.zeros_like(effect)
                for it, u in enumerate([sqrt(a), sqrt(s)]):
                    for jt, v in enumerate([sqrt(a), sqrt(s)]):
                        y = ops[:, :, 2*j+it].T @ ops[:, :, 2*j+jt].conj()
                        signal += u*v*np.kron(y, m[it, jt])
                assert abs(np.trace(signal)-1) < tol
                accepted += weight*np.trace(signal @ effect).real/4
        best = sum(w*np.linalg.eigvalsh(y).max() for w, y in zip([p, 1-p], average))
        assert accepted-best >= a/2+p*sqrt(a*s/2)*r-s-tol
        count += 1
    return count


def calibrate(U, V, rank):
    P, _, r, J = aligned(U, V, rank)
    Q = np.eye(len(P))-P
    alpha, b = [np.linalg.norm(Q@x)**2 for x in [U, V]]
    assert r*r <= (1-alpha)*b+tol
    m = random((2, 2))
    observed = np.zeros_like(m)
    for j in range(4):
        D = np.diag([1., 1j**j])
        y = np.einsum('rai,rs,sbi->ab', [U, V], D@m@adj(D), np.conj([U, V]))
        observed += adj(D)@np.einsum('iea,ab,jeb->ij', J, y, J.conj())@D/4
    target = np.array([[(1-alpha)*m[0, 0]+(1-b)*m[1, 1], r*m[0, 1]],
                       [r*m[1, 0], alpha*m[0, 0]+b*m[1, 1]]])
    assert np.linalg.norm(observed-target) < tol


def entropy(probs):
    assert abs(sum(probs)-1) < tol and min(probs) >= -tol
    return -sum(p*log2(p) for p in probs if p > 0)


def example():
    # A mixture of amplitude damping channels indexed by survivor count.
    t, noise = .75, .02
    rho = np.zeros((4, 4))
    for j in range(6):
        w = comb(5, j)*t**j*(1-t)**(5-j)
        pair = np.array([1., 0., 0., sqrt(j/5)])
        rho += w*(proj(pair)+(1-j/5)*np.diag([0., 0., 1., 0.]))/2
    rho = (1-noise)*rho+noise*np.eye(4)/4
    out = np.einsum('irij->rj', rho.reshape(2, 2, 2, 2))
    rate = entropy(np.linalg.eigvalsh(out))-entropy(np.linalg.eigvalsh(rho))
    r = .98*sum(comb(5, j)*3**j*sqrt(j/5) for j in range(6))/4**5
    small = np.linalg.eigvalsh(np.array([[.99, r], [r, .745]])/2)
    val = entropy([.3775, .6225])-entropy([.005, .1275, *small])
    assert abs(val-rate) < tol and rate > 0
    print(f"Calibrated example: r = {r:.8f}, coherent information = {rate:.8f} per block")


if __name__ == '__main__':
    A, B = channels()
    count = twirls = 0
    for d in [2, 3, 5, 7]:
        for e in [1, 2, 4, 8]:
            for _ in range(5):
                U, V = np.linalg.qr(random((d*e, 2)))[0].T.reshape(2, d, e)
                count += witness(U, V, A, B)
                for k in range(1, d):
                    calibrate(U, V, k)
                    twirls += 1
    print(count, "noisy witness inequalities passed")
    print(twirls, "calibrated four-phase twirls passed")
    example()
