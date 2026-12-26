"""Direct partial traces and erasure recovery for two seven-qubit families."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import combinations
import numpy as np


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)


def hamming(p):
    """The parity-check column of bit k is the binary expansion of k+1."""
    psi = np.zeros(128, complex)
    for word in range(128):
        syndrome = 0
        for k in range(7):
            if (word >> k) & 1:
                syndrome ^= k+1
        if syndrome == 0:
            psi[word] = 1/4
    theta = np.arccos(1-32*p)
    psi[0] *= np.exp(1j*theta)
    return psi


def blocks(p):
    """Use little-endian labels, with the four-site block in bits 0..3."""
    beta = np.arccos((64*p-10)/6)
    alpha = np.arccos(np.sqrt(min(1., 16*p/(2-2*np.cos(beta)))))
    phases = alpha*np.array([1, 1, -1, -1])[:, None] + np.array([0., 0., 0., beta])
    psi = np.zeros(128, complex)
    for i in range(4):
        for j, triple in enumerate((1, 2, 4, 7)):
            k = (1 << i) | (triple << 4)
            psi[k] = (-1)**((i & j).bit_count()) / np.sqrt(32)
            psi[k ^ 127] = psi[k] * np.exp(1j*phases[i, j])
    return psi


def check_seed(psi, p):
    """Trace out the complementary qubits directly in all 63 cuts."""
    excess = []
    for k in (1, 2, 3):
        total = 0.
        for subset in combinations(range(7), k):
            x = np.moveaxis(psi.reshape([2]*7), subset, range(k)).reshape(2**k, -1)
            rho = x @ x.conj().T
            total += 2**k * np.linalg.norm(rho - np.eye(2**k)/2**k)**2
        excess.append(total)
    close(excess, [0, 0, 7-28*p])


def recovery(K):
    """Construct trace-preserving Kraus operators by polar decomposition."""
    ops = []
    leftover = np.eye(64, dtype=complex)
    for a in K:
        eig, Q = np.linalg.eigh(a.conj().T @ a)
        if eig.min() <= 0:
            raise ValueError("Non-invertible Gram matrix")
        U = a @ Q @ np.diag(1/np.sqrt(eig)) @ Q.conj().T
        ops.append(U.conj().T)
        leftover -= U @ U.conj().T
    for row in leftover:
        ops.append(np.stack((row, np.zeros_like(row))))
    return np.stack(ops)


def check(psi, p):
    check_seed(psi, p)
    flip = np.array([[1]])
    for _ in range(7):
        flip = np.kron(flip, [[0, 1], [-1, 0]])
    V = np.column_stack((psi, flip @ psi.conj()))
    close(V.conj().T @ V, np.eye(2))
    bell = np.eye(2).reshape(-1) / np.sqrt(2)
    ideal = np.outer(bell, bell)
    F = (1+np.sqrt(1-p))/2
    for i in range(7):
        K = np.moveaxis(V.reshape([2]*8), 6-i, 0).reshape(2, 64, 2)
        close(K[0].conj().T @ K[1], np.zeros((2, 2)))
        close(sum(a.conj().T @ a for a in K), np.eye(2))
        c = 2 * (K[0].conj().T @ K[0])[0, 1]
        close(abs(c)**2, p)
        R = recovery(K)
        close(np.einsum('sai,saj->ij', R.conj(), R), np.eye(64))
        # Apply the recovered channel to half of a normalized Bell state.
        composite = (R[:, None] @ K[None]).reshape(-1, 2, 2)
        vectors = composite.transpose(0, 2, 1).reshape(-1, 4) / np.sqrt(2)
        out = vectors.T @ vectors.conj()
        close(out.trace(), 1)
        close(np.trace(ideal @ out), F)
        if p > 0:
            axis = np.array([[0, c], [c.conjugate(), 0]]) / np.sqrt(p)
            flipped = np.kron(np.eye(2), axis) @ bell
            close(out, F*ideal + (1-F)*np.outer(flipped, flipped.conj()))
        else:
            close(out, ideal)


if __name__ == '__main__':
    for j in range(50):
        check(hamming(j/784), j/784)
    for j in range(49, 113):
        check(blocks(j/784), j/784)
    print("Verified both families at p=1/16 and 112 other parameter values.")
    print("7182 partial traces and 798 erasure channels passed.")
