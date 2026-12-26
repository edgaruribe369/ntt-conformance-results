"""Test the discrete tilt lemma and matched-to-mobile comparison."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction
import numpy as np

N = 96
TOL = 2e-11
theta = np.arange(N)*2*np.pi/N
circle = np.stack([np.cos(theta), np.sin(theta)], axis=1)
rng = np.random.default_rng(180225)
I = np.eye(2, dtype=complex)
sigma = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def require(condition):
    if not condition:
        raise ArithmeticError("quadratic ceiling comparison failed")


def matrices():
    """Include degenerate, nearly rank-deficient and generic cases."""
    k = Fraction(14, 11)-Fraction(44, 7*N**2)
    require(k*k*(k*k-1) > 1)
    samples = 0
    for batch in range(32):
        m = rng.normal(size=(64, 3, 3))
        if batch < 8:
            m = m[:, :, :1]@rng.normal(size=(64, 1, 3))
        elif batch < 16:
            m[:, 1:] *= 1e-7
        m[:, :, 0] *= 10.0**rng.uniform(-3, 3, size=(64, 1))
        m /= np.linalg.norm(m, axis=(1, 2))[:, None, None]
        shifted = np.repeat(m[:, None], N, axis=1)
        shifted[:, :, :, 0] += 2*np.einsum('ijk,nk->inj', m[:, :, 1:], circle)
        mean_norm = np.linalg.norm(shifted, ord=2, axis=(2, 3)).mean(axis=1)
        require(min(mean_norm) >= 1-TOL)
        samples += len(m)
    print(samples, "real matrix tilt inequalities passed")


def rotation():
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    q[:, 0] *= np.sign(np.linalg.det(q))
    return q


def channel():
    a, b, c, d = rng.dirichlet([.4]*4)
    diagonal = np.diag([a+b-c-d, a-b+c-d, a-b-c+d])
    return rotation()@diagonal@rotation()


def norm(T, p, q, directions, r):
    """Direct system-reference matrices via a square-root purification."""
    eigen = np.sqrt(np.maximum(0, (1+np.array([1., -1.])*np.sqrt(1-r*r))/2))
    proj = np.einsum('nj,jkl->nkl', directions, sigma)
    root = (eigen.sum()*I+(eigen[0]-eigen[1])*proj)/2
    marginal = root@root
    diff = (p-q)/2*np.kron(I, marginal.transpose(0, 2, 1))
    for j in range(3):
        signal = np.einsum('i,ijk->jk', T[:, j], sigma)
        ref = (root@sigma[j]@root).transpose(0, 2, 1)
        diff += p/2*np.kron(signal, ref)
    return np.abs(np.linalg.eigvalsh(diff)).sum(axis=1)


def experiments():
    z = np.array([[0., 0., 1.]])
    count = 0
    for r in [0, .0001, .03, .125, .3, .6, .9, .9999]:
        tilt = np.column_stack((2*r*circle, np.full(N, 1-r*r)))/(1+r*r)
        require(np.max(abs((tilt*tilt).sum(axis=1)-1)) < TOL)
        for _ in range(24):
            p, q = rng.dirichlet([1]*4, size=2)
            matched, mobile = 0., np.zeros(N)
            for pi, qi in zip(p, q):
                T = channel()
                m = norm(T, pi, pi, z, r)[0]
                f = np.linalg.norm(T@np.diag([r, r, 1]))
                obs = norm(T, pi, qi, tilt, r)
                cols = (np.sqrt(1-r*r)*(tilt@T.T))[:, :, None]
                anc = np.broadcast_to(r*T, (N, 3, 3))
                lower = np.linalg.norm(np.concatenate([anc, cols], axis=2),
                                       ord=2, axis=(1, 2))
                require(m <= pi*f + TOL)
                require(np.min(obs-pi*lower) >= -TOL)
                require(lower.mean()*(1+r*r) >= (1-r*r)*f-TOL)
                matched += m
                mobile += obs
            require(matched-mobile.mean() <= 2*r*r + TOL)
            count += 1
    print(count, "four-flag probe comparisons at", N, "common azimuths passed")
    print("Absolute tolerance", TOL)


if __name__ == '__main__':
    matrices()
    experiments()
