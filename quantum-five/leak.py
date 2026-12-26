"""Verify the small-error decoder on all cuts and both complex-conjugate modes."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import cos, pi, sin, sqrt
import numpy as np

theta = pi / 5
h0 = sqrt((1 + (3*cos(theta) + 4*sin(theta))/5)/5)
a, b = sqrt(3/5), sqrt(2/5)
J = (2*b*cos(theta)/sqrt(6) - a*sin(theta)/3)/(5*h0)
K = a*J/b
e00, e01, e10, e11 = np.eye(4)
s, r = (e10 + e01)/sqrt(2), (e10 - e01)/sqrt(2)
support = np.column_stack((e00, s))
outside = np.eye(8)[[1, 2, 4]].sum(axis=0) / sqrt(3)
u = np.eye(32)[2**np.arange(5)].sum(axis=0) / sqrt(5)


def check(cond):
    if not cond:
        raise ArithmeticError("Small-error decoder check failed")


def cut(w, i):
    return np.moveaxis(w.reshape([2]*5), (i, (i+1) % 5), (0, 1)).reshape(4, 8)


def witness(x, t):
    # Build the second codeword directly from two-occupation coordinates.
    w = np.zeros(32, complex)
    for i in range(5):
        j = (i+1) % 5
        w[2**(4-i) + 2**(4-j)] += b*t[i]
        for k in set(range(5)) - {i, j}:
            w[2**(4-i) + 2**(4-k)] += a*x[i]/sqrt(6)
            w[2**(4-j) + 2**(4-k)] -= a*x[i]/sqrt(6)
    v = w / (5*h0)
    check(abs(np.vdot(u, v)) < 1.e-13 and abs(np.vdot(v, v)-1) < 1.e-13)
    return v


def retuning_vector(z, v):
    terms = []
    for i in range(5):
        g = np.outer(s, outside).reshape([2]*5)
        terms.append(np.moveaxis(g, (0, 1), (i, (i+1) % 5)).ravel())
    G = np.array(terms)
    check(np.allclose(G @ G.T, np.array([np.roll([1, .5, 2/3, 2/3, .5], i)
                                         for i in range(5)]), atol=1.e-13, rtol=0))
    w = a * (z @ G) / 5
    check(abs(np.vdot(w, w)-D) < 1.e-13 and D > (a*J)**2)
    check(abs(np.vdot(v, w)-a*J) < 1.e-13 and abs(np.vdot(u, w)) < 1.e-13)
    return w


def trial(i, v, w, x, t, z, error):
    U, W = cut(u, i), cut(v, i)
    check(abs(np.vdot(np.outer(s, outside), W)-z*J) < 1.e-13)
    sn = sqrt(error)/b
    cs = sqrt(max(0., 1-sn*sn))
    images = np.column_stack((e00, cs*e01+z.conjugate()*sn*e10,
                              x.conjugate()*(cs*e10-z*sn*e01), t.conjugate()*e11))
    V = images @ np.column_stack((e00, s, r, e11)).T
    check(np.linalg.norm(V.conj().T @ V - np.eye(4)) < 1.e-13)

    # Rows of each reshaped state label the recovered qubit. Contracting
    # columns traces out both the decoder environment and the lost sites.
    zero = (V @ U).reshape(2, 16)
    one = (V @ W).reshape(2, 16)
    density = zero @ zero.conj().T
    response = zero @ one.conj().T
    check(abs(np.trace(response)) < 1.e-13)
    check(abs(density[1, 1]-error) < 1.e-13)
    q = response[0, 1]
    check(abs(q-(h0*cs + K*sqrt(error))) < 1.e-13)
    check(abs(q) <= h0 + sqrt(error)/b + 1.e-13)

    # Also test the decomposition into terms in the support and its complement.
    P = support @ support.T
    A = V[2:].conj().T @ V[:2]
    check(abs(np.vdot(W, P @ A @ U)-a*J*sn) < 1.e-13)
    check(abs(np.vdot(W, (np.eye(4)-P) @ A @ U)-h0*cs) < 1.e-13)
    # The row/column bounds in the fixed-code optimum are attained here.
    check(np.linalg.norm(A.conj().T @ A + A @ A.conj().T - np.eye(4)) < 1.e-13)
    check(abs(abs(np.vdot(s, A @ e00))-sn) < 1.e-13)
    check(abs(abs(np.vdot(r, A @ e00))-cs) < 1.e-13)
    check(abs(abs(np.vdot(e11, A @ s))-cs) < 1.e-13)

    # Retune the second codeword and apply the same physical isometry.
    target = sqrt((h0*cs + a*J*sn)**2 + (D-(a*J)**2)*sn**2)
    adapted = (h0*cs*v + sn*w)/target
    check(abs(np.vdot(adapted, adapted)-1) < 1.e-13)
    check(abs(np.vdot(u, adapted)) < 1.e-13)
    new_one = (V @ cut(adapted, i)).reshape(2, 16)
    new_q = (zero @ new_one.conj().T)[0, 1]
    check(abs(new_q-target) < 1.e-13)
    if error >= 1.e-10:
        check(new_q.real > q.real)
    return q.real


if __name__ == "__main__":
    budget = [0., b*b, .2, .05, .01, 1.e-4, 1.e-6, 1.e-8, 1.e-10, 1.e-12, 1.e-14]
    D = a*a/5 * (1-cos(theta) + 4*cos(2*theta)/3)
    fixed = sqrt(h0*h0 + (a*J)**2)
    eps_fixed = (b*a*J/fixed)**2
    eig, Q = np.linalg.eigh([[h0*h0, h0*a*J], [h0*a*J, D]])
    retuned = sqrt(eig[1])
    eps_retuned = (b*Q[1, 1])**2
    check(abs(fixed - 0.628863767148) < 1.e-12)
    check(abs(retuned - 0.629578499235) < 1.e-12)
    check(abs(eps_fixed - 0.004391697897) < 1.e-12)
    check(abs(eps_retuned - 0.006367696242) < 1.e-12)
    count = 0
    for sign in (1, -1):
        x = np.exp(sign*4j*pi*np.arange(5)/5)
        t, z = sign*1j*x, -sign*1j*x
        v = witness(x, t)
        w = retuning_vector(z, v)
        for i in range(5):
            scores = [trial(i, v, w, x[i], t[i], z[i], eps) for eps in budget]
            q = trial(i, v, w, x[i], t[i], z[i], eps_fixed)
            check(abs(q-fixed) < 1.e-13)
            q = trial(i, v, w, x[i], t[i], z[i], eps_retuned)
            check(abs(q*q + (D-(a*J)**2)*eps_retuned/(b*b) - retuned**2) < 1.e-13)
            count += len(scores)+2
            slopes = (np.array(scores[-6:])-scores[0])/np.sqrt(budget[-6:])
            check(np.all(np.diff(slopes) > 0) and abs(slopes[-1]-K) < 1.e-7)
    print(count, "isometry checks passed on five cuts and both conjugate modes")
    print(f"Analytic slope {K:.11f}, witness slope at error 1e-14 {slopes[-1]:.6f}")
    print(f"Fixed-code peak {fixed:.11f}, retuned witness {retuned:.11f}")
