"""Independent matrix checks of Weyl-label rank bounds and center optima."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT

from math import sqrt
import numpy as np
from numpy.polynomial.legendre import leggauss


def random_columns(rng, d, m):
    draw = rng.normal(size=(d, m)) + 1j * rng.normal(size=(d, m))
    return np.linalg.qr(draw)[0]


def all_weyl_images(columns, schmidt):
    """Columns hold input Schmidt vectors. Store one column per Weyl label."""
    d, m = columns.shape
    weighted = columns * np.sqrt(schmidt)
    phase = np.exp(2j * np.pi * np.arange(d) / d)
    return np.stack([
        np.roll(phase[:, None] ** t * weighted, r, axis=0).reshape(d * m)
        for r in range(d) for t in range(d)
    ], axis=1)


def individual(d, group):
    match, phase, mismatch = group
    return np.r_[match, np.full(d - 1, phase / (d - 1)),
                 np.full(d * (d - 1), mismatch / (d * (d - 1)))]


def output(images, w):
    return (images * w) @ images.conj().T


def fisher_metrics(r, h):
    eig, frame = np.linalg.eigh(r)
    assert eig.min() > 0, eig
    h_frame = frame.conj().T @ h @ frame
    mag2 = np.abs(h_frame) ** 2
    eig_a, eig_b = np.broadcast_arrays(eig[:, None], eig[None, :])
    diff = eig_a - eig_b
    close = np.isclose(eig_a, eig_b, rtol=1e-10, atol=1e-14)
    bkm = np.empty_like(diff)
    bkm[close] = 2 / (eig_a[close] + eig_b[close])
    bkm[~close] = (np.log(eig_a[~close]) - np.log(eig_b[~close])) / diff[~close]
    return (np.sum(2 * mag2 / (eig_a + eig_b)), np.sum(bkm * mag2),
            np.sum(mag2 / eig[:, None]))


def gram_loss(images, w, scores):
    psi = images * np.sqrt(w)
    eig, frame = np.linalg.eigh(psi.conj().T @ psi)
    eig[eig < 1e-13] = 0
    score_frame = frame.conj().T @ (scores[:, None] * frame)
    denom = eig[:, None] + eig[None, :]
    num = (eig[:, None] - eig[None, :]) ** 2
    terms = np.divide(num, denom, out=np.zeros_like(num), where=denom > 0)
    return np.sum(terms * np.abs(score_frame) ** 2) / 2


def gap_coefficient(d, group, direction):
    w0, wf, wx = individual(d, group)[[0, 1, d]]
    s0, sf, sx = direction / group
    return min(w0 * wf * (s0 - sf) ** 2,
               wx * (w0 * (s0 - sx) ** 2 + (d - 1) * wf * (sf - sx) ** 2))


def check_gram_and_gap(rng):
    largest_equality = 0
    count = 0
    for d in range(2, 10):
        for m in range(1, d + 1):
            for _ in range(12):
                p = rng.dirichlet(np.ones(m) * 1.5)
                u = random_columns(rng, d, m)
                images = all_weyl_images(u, p)
                group = rng.dirichlet(np.ones(3) * 2)
                direction = rng.normal(size=3)
                direction -= direction.mean()
                w, delta = individual(d, group), individual(d, direction)
                scores = delta / w
                j_bell = np.dot(w, scores ** 2)
                sld, bkm, rld = fisher_metrics(output(images, w), output(images, delta))
                loss = gram_loss(images, w, scores)
                tol = 3e-8 * max(1., j_bell)
                assert sld <= bkm + tol and bkm <= rld + tol and rld <= j_bell + tol
                gap = gap_coefficient(d, group, direction) * (d / m - 1)
                assert j_bell - sld >= gap - tol
                assert j_bell - bkm >= 2 * gap / 3 - tol
                assert bkm <= (2 * sld + rld) / 3 + tol
                residual = abs(j_bell - sld - loss)
                assert residual < tol
                largest_equality = max(largest_equality, residual / max(1., j_bell))
                count += 1
    print(f"{count} Gram identity and rank-gap comparisons; max relative discrepancy {largest_equality:.3g}")


def classical_kl(p, q):
    return np.sum(p * np.log(p / q))


def quantum_kl(p, q):
    eig_p, v_p = np.linalg.eigh(p)
    eig_q, v_q = np.linalg.eigh(q)
    tr_p_log_q = np.sum((np.abs(v_q.conj().T @ v_p) ** 2 @ eig_p) * np.log(eig_q))
    return np.sum(eig_p * np.log(eig_p)) - tr_p_log_q


def check_finite(rng):
    nodes, weights = leggauss(96)
    ts, weights = (1 + nodes) / 2, weights / 2
    passed = 0
    for d in range(2, 8):
        for m in range(1, d):
            for _ in range(3):
                images = all_weyl_images(random_columns(rng, d, m),
                                         rng.dirichlet(np.ones(m) * 1.5))
                a, b = rng.dirichlet(np.ones(3) * 2, size=2)
                q_a, q_b = output(images, individual(d, a)), output(images, individual(d, b))
                for p, q, out_p, out_q in ((a, b, q_a, q_b), (b, a, q_b, q_a)):
                    tangent = p - q
                    lower = sum(w * (1 - t) * gap_coefficient(d, q + t * tangent, tangent)
                                for t, w in zip(ts, weights))
                    lower *= (2 / 3) * (d / m - 1)
                    assert lower > 0
                    assert classical_kl(p, q) - quantum_kl(out_p, out_q) >= lower - 1e-10
                    passed += 1

            phase_fraction = rng.uniform(0.1, 0.9)
            basis = all_weyl_images(np.eye(d)[:, :1], np.ones(1))
            p = np.r_[0.8 * phase_fraction, 0.8 * (1 - phase_fraction), 0.2]
            q = np.r_[0.4 * phase_fraction, 0.4 * (1 - phase_fraction), 0.6]
            assert abs(classical_kl(p, q)
                       - quantum_kl(output(basis, individual(d, p)),
                                    output(basis, individual(d, q)))) < 1e-12
    print(f"{passed} finite-pair integrated rank bounds plus commuting basis equalities")


def check_center(rng):
    tested = 0
    for d in range(2, 10):
        phase = 2j * np.pi * np.arange(d) / d
        fourier = np.exp(phase[:, None] * np.arange(d)) / sqrt(d)
        for m in range(1, d + 1):
            for population, coherence in ((0., 1.), (.7, 1.1), (1., 1.), (1.3, .8), (1., 0.)):
                cprime = (d - 1) * population / d
                tangent = np.array([(cprime + (d - 1) * coherence) / d,
                                    (d - 1) * (cprime - coherence) / d, -cprime])
                uniform = individual(d, np.array([1 / d ** 2, (d - 1) / d ** 2, (d - 1) / d]))
                delta = individual(d, tangent)
                coordinate = np.eye(d)[:, :m]
                best = (m * (d - 1) * coherence ** 2 + (m - 1) * population ** 2
                        if abs(coherence) >= abs(population)
                        else d * (m - 1) * coherence ** 2 + (d - 1) * population ** 2)
                winner = fourier[:, :m] if abs(coherence) >= abs(population) else coordinate
                images = all_weyl_images(winner, np.full(m, 1 / m))
                sld, bkm, _ = fisher_metrics(output(images, uniform), output(images, delta))
                assert abs(sld - best) < 2e-10 and abs(bkm - best) < 2e-10
                for _ in range(4):
                    sample = all_weyl_images(random_columns(rng, d, m),
                                              rng.dirichlet(np.ones(m) * 2))
                    sld, bkm, _ = fisher_metrics(output(sample, uniform), output(sample, delta))
                    assert sld <= best + 1e-10 and bkm <= best + 1e-10
                    tested += 1
    print(f"{tested} center random probes and exact Fourier/coordinate witnesses in d=2..9")


if __name__ == "__main__":
    rng = np.random.default_rng(271226)
    check_gram_and_gap(rng)
    check_finite(rng)
    check_center(rng)
