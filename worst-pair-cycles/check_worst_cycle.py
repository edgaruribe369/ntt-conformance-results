"""Validate winding certificates and physical pair amplitudes on odd cycles."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import pi, sqrt

import numpy as np


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def phase_certificates():
    rng = np.random.default_rng(19531)
    count = 0
    for n in (3, 5, 7, 9, 19, 31, 101):
        h = pi / (2*n)
        spectrum = 2/(1 + np.exp(2j*pi*np.arange(n)/n))
        for epsilon in (.01, .35, .43, .5, .79, 1.0):
            log_uniform = -0.5*np.log1p(-epsilon*np.sin(h)**2)
            target = n*np.tanh(log_uniform/2)
            for concentration in (.02, .3, 1, 10, 100):
                for phi in (pi/2*rng.dirichlet(np.full(n, concentration), size=50)):
                    sine = np.sin(phi)
                    if epsilon == 1:
                        log_loss = -np.log(np.cos(phi))
                    else:
                        log_loss = -0.5*np.log1p(-epsilon*sine*sine)
                    y = np.fft.ifft(np.fft.fft(log_loss)*spectrum).real
                    require(np.max(abs(y+np.roll(y,-1)-2*log_loss)) < 8e-12,
                            "Tight dual recurrence")
                    hyperbolic_sum = np.tanh(y/2).sum()
                    require(hyperbolic_sum + 8e-12 >= np.tanh(log_loss.sum()/2),
                            "Signed-sequence comparison")
                    require(hyperbolic_sum + 8e-12 >= target,
                            "Phase dual missed the winding bound")
                    count += 1
    print(f"{count} seeded phase profiles checked against both scalar bounds")


def physical_scores(n, p, alpha, beta):
    cat = np.zeros(2**n)
    signal = np.zeros_like(cat, dtype=complex)
    cat[0], cat[-1] = sqrt(1-p), sqrt(p)
    for i in range(n):
        one = 1 << (n-i-1)
        signal[one] = alpha[i]
        signal[len(cat)-1-one] = beta[i]
    require(abs(np.linalg.norm(signal)-1) < 1e-12, "Encoding normalization")
    labels = np.arange(len(cat)).reshape((2,)*n)
    amplitudes = []
    for i in range(n):
        pair = (i, (i+1)%n)
        cut = np.moveaxis(labels, pair, (0,1)).reshape(4,-1)
        cross = cat[cut] @ signal[cut].conj().T
        block = cross[np.ix_([0,3], [1,2])]
        amplitudes.append(np.linalg.svd(block, compute_uv=False).sum())
    return np.array(amplitudes)


def encoders():
    count = 0
    for n in (3, 5, 7, 9, 11):
        i = np.arange(n)
        h = pi/(2*n)
        m = (n-1)//2
        for epsilon in (.02, .3, 3/7, 4/9, .51, .9, 1):
            r = sqrt(1-epsilon)
            p, q = (1-r)/2, (1+r)/2
            overlap = sqrt(1-epsilon*np.sin(h)**2)
            theta = 2*pi*m*i/n
            alpha = np.full(n, sqrt((1+r/overlap)/(2*n)))
            beta = sqrt((1-r/overlap)/(2*n))*np.exp(1j*theta)
            observed = physical_scores(n, p, alpha, beta)
            require(np.max(abs(observed-sqrt((1+overlap)/n))) < 5e-13,
                    "Uniform physical encoder")
            masses = np.where(i%2, m-i//2, i//2)/(m*(m+1))
            observed = physical_scores(n, p, np.sqrt(q*masses), (-1)**i*np.sqrt(p*masses))
            expected = np.where(i%2, 1/sqrt(m), 1/sqrt(m+1))
            require(np.max(abs(observed-expected)) < 5e-13, "Path physical encoder")
            rotations = np.array([np.roll(observed, j) for j in range(n)])
            require(np.max(abs(rotations.mean(axis=0)-observed.mean())) < 5e-13,
                    "Uniform rotation equalization")
            require(np.min(abs(np.fft.fft(observed)[1:])) > 1e-5,
                    "Alternating profile lost a nonzero Fourier coefficient")
            count += 2
    print(f"{count} constructed encoders checked by full state partial trace")
    print("35 path rotation averages and their nonzero Fourier modes checked")


if __name__ == "__main__":
    phase_certificates()
    encoders()
