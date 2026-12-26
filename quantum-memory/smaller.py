"""Independent numerical checks of the shared-tail construction."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import numpy as np
from math import sqrt, sin, cos, pi

rng = np.random.default_rng(261403)
tol = 1.e-11


def check(statement):
    if not statement:
        raise ArithmeticError("shared-tail check failed")


def proj(x):
    return np.outer(x, x.conj())


def output(ops, X):
    Y = (ops @ X).transpose(0, 2, 1).reshape(len(ops), -1)
    return Y.T @ Y.conj()


def validate(n, m, alpha, F, coefficient):
    d = n + m
    basis = np.eye(d)
    P = proj(basis[0]) + proj(basis[1])
    data, A, B = [], [], []
    for j in range(n):
        x = basis[j]
        f = basis[j+2]
        K = cos(pi*j/n) * basis[0] + sin(pi*j/n) * basis[1]
        L = -sin(pi*j/n) * basis[0] + cos(pi*j/n) * basis[1]
        v = basis[j+n] if n == m else np.roll(K, n) * sqrt(2/3)
        y = v * sqrt(n/m)
        A.extend([np.outer(f, x)/sqrt(2),
                  np.outer(K, x)/sqrt(2) + np.outer(L, v)])
        B.extend([np.outer(K, x), np.outer(K, v)])
        data.append((x, y, f, K, L))
    A, B = np.array(A), np.array(B)
    for W in [A, B]:
        check(np.linalg.norm(sum(T.T @ T for T in W)-basis) < tol)
    for x, y, f, K, L in data:
        C = sum(T @ np.outer(x, y) @ T.T for T in A)
        check(np.linalg.norm(C - sqrt(m/(2*n))*np.outer(K, L)) < tol)
    matched, shifted = 0, 0
    for p, e in [(.4,.19), (.8,.13), (.97,.03)]:
        for c in [0., .2, .01, .001, .00001]:
            s = c*c/4
            a = 1 - s
            H, G = np.zeros((d,d)), np.zeros((d,d))
            score = 0.
            for x, y, f, K, L in data:
                r = np.zeros_like(x)
                U = proj(np.r_[f,r]) + proj(np.r_[sqrt(F)*K,sqrt(1-F)*L])
                V = proj(np.r_[K,r])
                X = np.column_stack([sqrt(a)*x, sqrt(s)*y])
                for w, T, Z in [(alpha/n, U, X),
                                ((1-alpha)/n, proj(np.r_[L,r]), np.column_stack([y,r]))]:
                    score += w*np.trace(p*T@output(A,Z)+(1-p)*V@output(B,Z))
                    H += w*(np.kron(Z.T@Z,basis)@T).reshape(2,d,2,d).trace(axis1=0,axis2=2)
                    G += w*(np.kron(Z.T@Z,basis)@V).reshape(2,d,2,d).trace(axis1=0,axis2=2)
            gap = score - p*np.linalg.eigvalsh(H)[-1] - (1-p)*np.linalg.eigvalsh(G)[-1]
            check(gap >= .5-2*s+p*c*sqrt(a)*coefficient-tol)
            if not c:
                check(abs(gap-.5)<tol)
            else:
                check(abs(gap-(.5+p*c*sqrt(a)*coefficient)) < 2*s+tol)
            matched += 1
            for j in range(12):
                k = 2 + j % (d-1)
                Z = rng.normal(size=(d,k)) + 1j*rng.normal(size=(d,k))
                x = Z[:,0]
                x = x/np.linalg.norm(x)
                tail = (basis-proj(x))@Z[:,1:]
                psi = np.column_stack([sqrt(a)*x,sqrt(s)*tail/np.linalg.norm(tail)])
                M = np.kron(psi.T@psi.conj(), P/2)
                D = sum(np.abs(np.linalg.eigvalsh(w*output(W,psi)-q*M)).sum()/2
                        for W,w,q in [(A,p,p-e), (B,1-p,1-p+e)])
                check(D <= .5+(8/e+1)*c*c/2+tol)
                shifted += 1
    print("n=%d, m=%d, linear certificate %.9f, %d matched and %d shifted checks passed"
          % (n, m, coefficient, matched, shifted))


if __name__ == "__main__":
    validate(2, 2, .75, 2/3, .25)
    validate(3, 2, 1., 2/3, sqrt(2/3)/3)
    validate(3, 3, 1., 2/3, 1/3)
    validate(4, 4, 1., .5, 1/sqrt(8))
