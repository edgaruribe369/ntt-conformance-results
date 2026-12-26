"""Kraus matrix checks for weak pure probes and a noisy Werner--Holevo branch.

The cap u in this file is the *unscaled* I-concurrence sqrt(2(1-purity)).
The normalized cap is u * sqrt(d/(2(d-1))). No physical data are used.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import sqrt
import numpy as np


def require(condition):
    if not condition:
        raise ArithmeticError("Matrix check failed.")


def kraus(d):
    eye = np.eye(d)
    out = [eye]
    for i in range(d):
        for j in range(i):
            z = np.outer(eye[i], eye[j])
            out.append(z - z.T)
    out = np.array(out) / sqrt(d)
    require(np.linalg.norm(sum(z.T @ z for z in out) - eye) < 1e-12)
    return out


def circular(d, k, u):
    # Solve u^2 = 4s - 2(1+1/k)s^2. There are k equal tail masses.
    s = u*u/(2 + sqrt(4 - 2*(1 + 1/k)*u*u))
    amp = np.zeros((d, k + 1), dtype=complex)
    amp[:2, 0] = np.array([1, 1j]) * sqrt((1-s)/2)
    amp[2:k+2, 1:] = np.eye(k) * sqrt(s/k)
    return amp, s


def blocks(amp, ops):
    # Basis order is reference first, then channel output.
    d = amp.shape[0]
    r = amp.T @ amp.conj()
    neutral = np.kron(r, np.eye(d)/d)
    ket = amp.T.ravel()
    ident = np.outer(ket, ket.conj())
    images = (ops @ amp).transpose((0, 2, 1)).reshape(len(ops), -1)
    noisy = images.T @ images.conj()
    require(abs(np.trace(noisy)-1) < 1e-12)
    return noisy, ident, neutral, r


def distance(H, p, e):
    noisy, ident, neutral, _ = H
    A = p*noisy - (p+e)*neutral
    B = (1-p)*ident - (1-p-e)*neutral
    return sum(abs(np.linalg.eigvalsh(M)).sum()/2 for M in (A, B))


def leading(d, k, p, u, e):
    base = (p + (1-p)*(d-1))/d
    return base + (sqrt((k*e)**2+k*(p*u)**2)-k*e)/(2*d)


def run():
    rng = np.random.default_rng(6824)
    direct = product = compressed = 0
    for d in [3, 4, 5, 8]:
        ops = kraus(d)
        for p in [.35, .65]:
            for _ in range(12):
                x = rng.normal(size=d) + 1j*rng.normal(size=d)
                x /= np.linalg.norm(x)
                H = blocks(x[:, None], ops)
                w = sqrt(max(0., 1-abs(x @ x)**2))
                for e in [0, .07, .29]:
                    predicted = (max(p*w-e, 0)+(d-1)*(1-p)+e)/d
                    require(abs(distance(H, p, e)-predicted) < 2e-12)
                    product += 1
            for k in range(1, d-1):
                for u in [1/32, 1/128, 1/512, 1/2048]:
                    amp, s = circular(d, k, u)
                    H = blocks(amp, ops)
                    require(abs(2*(1-np.trace(H[3] @ H[3]))-u*u) < 1e-12)
                    # Project onto the top reference block's null modes
                    # at zero transfer. The tail can use k separate modes.
                    C = p*(H[0]-H[2])[2:d, d:]
                    singular = np.linalg.svd(C, compute_uv=False)
                    predicted = np.zeros(d-2)
                    predicted[:k] = p/d * sqrt((1-s)*s/k)
                    require(max(abs(singular-predicted)) < 1e-12)
                    compressed += 1
                    for e in [0., u/3, u, .08]:
                        observed = distance(H, p, e)
                        require(abs(observed-leading(d,k,p,u,e)) < 2*u*u)
                        direct += 1
    print(product, "product comparisons passed")
    print(compressed, "compressed singular spectra passed")
    print(direct, "probe comparisons within twice squared unscaled concurrence")
    for d in [3, 4, 5, 8]:
        u, p, k = 1/2048, .5, d-2
        H = blocks(circular(d, k, u)[0], kraus(d))
        g = (distance(H,p,0)-distance(H,p,.08))/u
        print(f"d={d}, fixed-probe gain / u = {g:.7f}, limit = {p*sqrt(k)/(2*d):.7f}")


if __name__ == "__main__":
    run()
