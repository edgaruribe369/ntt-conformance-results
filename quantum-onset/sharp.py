"""Direct trace-norm and expansion checks for the sharp qubit coefficient."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from math import sqrt
from fractions import Fraction as F
import numpy as np

I = np.eye(2, dtype=complex)
X, Y, Z = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
SIGMA = np.array([X, Y, Z])
EYE = np.eye(3)
rng = np.random.default_rng(20261226)


def check(x):
    if not x:
        raise ArithmeticError("sharp qubit check failed")


def pauli(x):
    return np.einsum("i,ijk->jk", x, SIGMA)


def trace_norm(a):
    return np.abs(np.linalg.eigvalsh(a)).sum()


def rotate():
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    q[:, 0] *= np.sign(np.linalg.det(q))
    return q


def sample_channel(i):
    if i % 6 == 0:
        return rotate()
    if i % 6 == 1:
        return np.diag([0., 0., 1.])
    if i % 6 == 2:
        s = 10.**rng.uniform(-4., -.52)
        return np.diag([(1-s)/2, (1-s)/2, s])
    p = rng.dirichlet([.22]*4)
    return rotate() @ np.diag(2*(p[0]+p[1:])-1) @ rotate()


def norms(T, r, w, shifts):
    # Build a square-root purification in fixed laboratory axes.
    rho = (I+sqrt(1-r*r)*pauli(w))/2
    root = (rho+(r/2)*I)/sqrt(1+r)
    D = sum(np.kron(pauli(T[:, j]), (root@SIGMA[j]@root).T)/2 for j in range(3))
    translated = D + np.array(shifts)[:, None, None]*np.kron(I/2, rho.T)
    return np.abs(np.linalg.eigvalsh(translated)).sum(axis=1)


def matched_expansion(T):
    a = T[:, 2]
    S, C = pauli(a), pauli(T[:, 0]+1j*T[:, 1])
    s = np.linalg.norm(a)
    H = -S-C.conj().T@S@C/(s*s)
    eig, vec = np.linalg.eigh(H)
    E = (vec*(eig > 0))@vec.conj().T
    plus = (I+S/s)/2
    U = np.linalg.norm(plus@C@(I-E))**2
    V = np.linalg.norm((I-plus)@C@E)**2
    L = np.trace((2*E-I)@(-S)).real/2
    check(eig[0] < 0)
    formula = (-s+L+(U+V)/s)/4
    other = (-s+np.linalg.norm(C)**2/(2*s)+trace_norm(H)/2)/4
    check(abs(formula-other) < 1e-12)
    return formula


def upper_checks():
    tests, expansion_count = 0, 0
    z = EYE[:, 2]
    for i in range(768):
        T = sample_channel(i)
        a = T[:, 2]
        s, M = np.linalg.norm(a), np.linalg.norm(T, ord=2)
        r = .0005
        shifts = np.array([-2., -1., -s, -.5*s, 0., .5*s, s, 1., rng.uniform(-1., 1.)])
        matched = norms(T, r, z, [0])[0]
        tilt = []
        for theta in [EYE[0], EYE[1], -EYE[0], -EYE[1]]:
            w = z*sqrt(1-r*r)+r*theta
            h = norms(T, r, w, shifts)
            local = sqrt((1-r*r)*np.linalg.norm(T@w)**2+r*r*M*M)
            check(min(h) > local-1.e-12)
            tilt.append(h)
        diff = (matched-np.mean(tilt, axis=0))/r**2
        if s <= .5:
            check(max(diff) < s + r + 1.e-7)
        else:
            formula = matched_expansion(T)
            check(abs((matched-s)/r**2-formula) < 5.e-6)
            expansion_count += 1
        limit = .5+(np.maximum(0, shifts)-np.maximum(0, -shifts-1))/4
        # A finite-grid check with slack. The lemma is asymptotic.
        check(max(diff-limit) < .002)
        tests += len(shifts)
    print(tests, "branch comparisons at four common tilts, r=0.0005")
    print(expansion_count, "matched spectral expansions for s>1/2")


def lower_checks():
    count = 0
    for x in [F(1,20), F(1,4), F(9,20), F(49,100)]:
        for s in [F(1,400), F(1,4000), F(1,40000)]:
            t = (1-s)/2
            p = (1-x)*(1-s)*s/(2*(t*t+s-s*s))
            a = 1-x-2*p
            check(a-x > 2*p*(t-s))
            check(a > 2*p*(t*t-s*s)/s)
            check(x+p*s < F(1,2))
            coeff = 3*x/8+p*(t*t/(2*s)+s/4)
            target = F(1,4)+x/8
            check(0 < target-coeff < 2*s)
            T = [EYE, np.diag([0.,0.,1.]), np.diag([float(t),float(t),float(s)]),
                 np.diag([float(t),float(t),-float(s)])]
            delta = [1., -float(x/a), float(s), -float(s)]
            masses = [float(w) for w in (x,a,p,p)]
            check(abs(np.dot(masses, delta)) < 1e-13)

            def actual(r, w):
                return sum(pi*norms(A, r, w, [0, di]) for A, pi, di in zip(T, masses, delta))

            c = .1*float(s)
            aligned = actual(c, EYE[2])
            ss, tt = float(s), float(t)
            d = float(x/a)
            for _ in range(64):
                r = c*rng.random()
                w = rotate()[:, 0]
                m = abs(w[2])*sqrt(1-r*r)
                hd = sum(sqrt((m+u)**2+r*r*(1-d*d))/2 for u in (d,-d))
                predicted = float(x)+float(a)*hd+2*float(p)*sqrt(ss**2*m*m+tt**2*(1-m*m))
                value = actual(r, w)[1]
                check(abs(value-predicted) < 1.e-12)
                check(value < aligned[1] + 1.e-12)
                count += 1
            # Rationalized formula avoids subtracting two near-equal square roots.
            A = sqrt(ss**2+(4*tt**2-ss**2)*c*c)
            B = sqrt(ss**2+(tt**2-ss**2)*c*c)
            scaled = (float(x)*.75/(sqrt(1+3*c*c)+1)
                      +float(p)/2*((4*tt**2-ss**2)/(A+ss)-2*(tt**2-ss**2)/(B+ss)))
            check(abs((aligned[0]-aligned[1])/2-c*c*scaled) < 1.e-12)
            check(abs(scaled-float(coeff)) < .002)
    print(count, "independent shifted probe comparisons for 12 four-branch families")
    print("Rational lower-coefficient and strict feasibility inequalities passed")


if __name__ == "__main__":
    upper_checks()
    lower_checks()
