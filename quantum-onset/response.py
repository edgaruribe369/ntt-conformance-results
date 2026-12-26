"""Check feasible effect extensions and local first variations. No optimizer required."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import numpy as np
from math import sqrt

rng = np.random.default_rng(97521)


def random_matrix(d, n):
    return rng.normal(size=(d,n)) + 1j*rng.normal(size=(d,n))


def qr(d, n):
    return np.linalg.qr(random_matrix(d, n))[0]


def require(ok):
    if not ok:
        raise ArithmeticError("Response check failed")


def run():
    records = 0
    for d in (2, 3, 4, 6):
        for k in range(2, d+1):
            for j in range(32):
                basis = qr(d, d)
                x, W = basis[:,0], basis[:,1:]
                Y = random_matrix(d-1, k-1)
                Y /= np.linalg.norm(Y)
                tail = W @ Y
                Q = qr(d, d)
                vals = rng.random(d)
                if j % 2:
                    vals[0], vals[-1] = 0, 1
                T = (Q*vals) @ Q.conj().T
                S = (Q*np.sqrt(vals*(1-vals))) @ Q.conj().T
                A = qr(3*d, d).reshape(3, d, d)
                def channel(h):
                    return sum(a @ h @ a.conj().T for a in A)
                def row(z):
                    return np.stack([channel(np.outer(x, y.conj())) for y in z.T])
                C = np.concatenate(row(tail), axis=1)
                U, sig, Vh = np.linalg.svd(S@C, full_matrices=False)
                L = sum(sig)
                V = Vh.conj().T @ U.conj().T
                E = np.block([[T, S@V.conj().T], [V@S, V@(np.eye(d)-T)@V.conj().T]])
                eig = np.linalg.eigvalsh(E)
                require(eig.min() >= -1e-12 and eig.max() <= 1+1e-12)
                require(abs(np.trace(V@S@C)-L) < 1e-12 and L <= .5+1e-12)
                R = Y @ Y.conj().T
                M = row(W)
                gram = np.einsum("ba,aij,blj->il", R, M, M.conj())
                require(np.linalg.norm(gram-C@C.conj().T)<1e-12)
                root = (U*sig) @ U.conj().T
                block = np.block([[S@gram@S,root],[root,np.eye(d)]])
                require(np.linalg.eigvalsh(block).min() >= -1e-12)
                require(abs(np.trace(root)-L)<1e-12)
                omega = qr(d,1)
                omega = omega @ omega.conj().T
                base = np.trace(T@(channel(np.outer(x,x.conj()))-omega))
                for c in [.0005,.02,.25,.9]:
                    amp = np.column_stack([sqrt(1-c*c/4)*x,c/2*tail])
                    ref = amp.T@amp.conj()
                    require(2*(1-np.trace(ref@ref).real) <= c*c+1e-12)
                    actual = sum(np.outer((a@amp).T.ravel(),(a@amp).T.ravel().conj()) for a in A)
                    score = np.trace(E@(actual-np.kron(ref,omega)))
                    require(abs(score-base-c*L) <= c*c+1e-12)
                records += 1
    print(records, "effect extensions, Gram identities and block constraints passed")
    print(4*records, "full output comparisons within the quadratic error bound")


if __name__ == "__main__":
    run()
