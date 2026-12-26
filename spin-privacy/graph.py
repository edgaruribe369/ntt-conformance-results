"""Seven-qubit witnesses for the star and 3+4 phase classes.

Each constructor returns a state, its common strength p, and the seven complex
spin transitions. Site j (1 through 7) occupies bit j-1 of an amplitude index.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import numpy as np


def _phase(z):
    return z / abs(z)


def hamming(p, star):
    """Balanced witnesses on complementary Hamming words."""
    n = 20 if star else 8
    if not 0 <= p <= 1/n:
        raise ValueError("strength outside the construction interval")
    delta = np.sqrt(1 - n*p)
    if star:
        z = np.array([1, -1, 1, -1, 1, -1, -1j])
        constant = 2 - 3j
    else:
        # Normalize the Walsh coefficients to unit modulus.
        z = np.array([(1+1j)**(3-j.bit_count()) * (1-1j)**j.bit_count()
                      for j in range(1, 8)]) / np.sqrt(8)
        constant = (1+1j)**3 / np.sqrt(8)
    psi = np.zeros(128, complex)
    for u in range(8):
        signs = np.array([(-1)**((u & j).bit_count()) for j in range(1, 8)])
        w = (constant + signs @ z) / np.sqrt(n)
        np.testing.assert_allclose(abs(w), 1, atol=1e-13, rtol=0)
        word = sum(1 << i for i, s in enumerate(signs) if s < 0)
        psi[word] = np.sqrt(1 + delta)/4
        psi[word ^ 127] = w.conjugate() * np.sqrt(1 - delta)/4
    return psi, p, np.sqrt(p)*z


def weighted_star(t):
    """Factor the prescribed entrywise product into two unitaries."""
    if not -3/4 <= t <= 9/20:
        raise ValueError("t outside the construction interval")
    a = (4*t*t-t+7)/10
    ell = -a + 0.25j
    m = a - 0.5 - 1j*(t+0.25)
    n = a - 1.5 + 1j*(t-0.25)
    p = 1/(16*abs(n)**2)
    d = np.sqrt(1/16 - p*abs(ell)**2)
    A, X = np.sqrt(0.25+d), np.sqrt(0.25-d)
    B, Y = np.sqrt(0.25-2*d), np.sqrt(0.25+2*d)
    C = 0.5
    top = np.array([ell, ell, m, n])
    bottom = -top[[0, 1, 3, 2]].conj()
    P = np.sqrt(p)*np.array([top, top, bottom, bottom])
    T0 = _phase(ell*n.conjugate()/(ell.conjugate()*m))
    z = (B-T0*Y)/(Y-T0*B)
    D, E = B*Y*z+C*C, C*(Y*z-B)
    w = 1j*_phase(E/D)
    k = T0/w
    u, v = -(D+E/w)/(2*A*X), -(D-E/w)/(2*A*X)
    U = np.array([[A, A, B, C],
                  [X*u, X*v, Y*z, C],
                  [X*u, -X*v, C*k*z, -Y*k],
                  [A, -A, C*w, -B*w]])
    V = P/U
    for matrix in (U, V):
        np.testing.assert_allclose(matrix @ matrix.conj().T, np.eye(4),
                                   atol=1e-12, rtol=0)
    np.testing.assert_allclose(abs(U)**2 + abs(V)**2, 0.5, atol=1e-12, rtol=0)
    psi = np.zeros(128, complex)
    for i in range(4):
        for j, b in enumerate((1, 2, 4, 7)):
            word = (1 << i) | (b << 4)
            psi[word] = U[i, j].conjugate()/np.sqrt(8)
            psi[word ^ 127] = V[i, j].conjugate()/np.sqrt(8)
    return psi, p, np.sqrt(p)*np.array([1, 1, -1, -1, 1, 1, 1j])


def cases():
    """Yield 61 weighted stars, 21 Hamming stars and 51 Hamming 3+4 seeds."""
    for t in np.linspace(-3/4, 9/20, 61):
        yield weighted_star(t)
    for j in range(21):
        yield hamming(j/400, star=True)
    for j in range(51):
        yield hamming(j/400, star=False)


if __name__ == "__main__":
    errors = []
    for psi, p, c in cases():
        flipped = psi[::-1].conj()*[(-1)**j.bit_count() for j in range(128)]
        signs = 1-2*((np.arange(128)[None, :] >> np.arange(7)[:, None]) & 1)
        observed = signs @ (psi.conj()*flipped)
        np.testing.assert_allclose(observed, c, atol=1e-12, rtol=0)
        np.testing.assert_allclose(abs(c)**2, p, atol=1e-12, rtol=0)
        errors.append(max(abs(observed-c)))
    print(len(errors), "graph witnesses passed, maximum transition error", max(errors))
