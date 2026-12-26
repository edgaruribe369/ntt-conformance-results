"""Finite numerical checks for the odd-cycle qubit arguments."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import numpy as np

rng = np.random.default_rng(261218)
tol = 3e-9


def need(test):
    if not test:
        raise ArithmeticError("Cycle check failed")


def rand(shape):
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)


def unit(x):
    return x/np.linalg.norm(x)


def pair_matrix(u, i):
    return np.moveaxis(u, (i, (i+1) % u.ndim), (0, 1)).reshape(4, -1)


def restore(m, i, n):
    return np.moveaxis(m.reshape((2,)*n), (0, 1), (i, (i+1) % n))


def evaluate(u, v, rank):
    n = u.ndim
    eta, excitations, reductions, contractions = [], [], [], []
    for i in range(n):
        U, V = pair_matrix(u, i), pair_matrix(v, i)
        left, s, _ = np.linalg.svd(U, full_matrices=False)
        need((s > 1e-10).sum() == rank)
        P = left[:, :rank] @ left[:, :rank].conj().T
        Q = np.eye(4)-P
        W, sig, Z = np.linalg.svd(U @ V.conj().T @ Q)
        A = Q @ Z.conj().T @ W.conj().T @ P
        e = restore(A @ U, i, n)
        need(abs(np.vdot(v, e)-sig.sum()) < tol)
        eta.append(sig.sum())
        excitations.append(e.ravel())
        if rank == 3:
            q = left[:, 3].reshape(2, 2)
            ell, rr = q@q.conj().T, q.T@q.conj()
            D = np.kron(ell, np.eye(2))+np.kron(np.eye(2), rr)
            need(np.linalg.eigvalsh(P@D@P)[-1] <= 1+tol)
            reductions.append((np.trace(U.conj().T@np.kron(ell, np.eye(2))@U).real,
                               np.trace(U.conj().T@np.kron(np.eye(2), rr)@U).real))
            contractions.append(A)
    E = np.array(excitations)
    G = E.conj() @ E.T
    B = np.trace(G).real
    C = 0.
    for i in range(n):
        j = (i+1) % n
        C += 2*G[i,j].real
        if rank == 3:
            need(2*abs(G[i,j]) <= reductions[i][0]+reductions[j][1]+tol)
        for k in range(i+2, i+n-1):
            need(abs(G[i, k % n]) < tol)
    z = np.exp(2j*np.pi*(n//2)/n)
    R = sum(np.linalg.norm(z**(sign*np.arange(n)) @ E)**2/2 for sign in [-1,1])
    need(abs(R - (B+C*z.real)) < tol)
    need(np.mean(eta)**2*n*n <= B+C+tol)
    need(B+C <= (1-1/z.real)*B+tol)
    if rank == 3:
        need(C <= n+tol)
    return np.mean(eta)


def samples(n):
    N = 2**n
    shape = (2,)*n
    states = np.arange(N)
    weights = np.array([i.bit_count() for i in range(N)])
    vacuum = (weights == 0).reshape(shape).astype(complex)
    single = unit((weights == 1).reshape(shape).astype(complex))
    need(abs(evaluate(vacuum, single, 1)-np.sqrt(2/n)) < tol)
    if n % 2:
        z = np.exp(2j*np.pi*(n//2)/n)
        need(min(abs(z**(2*k)-1) for k in range(1,n)) > .01)
        need(np.linalg.matrix_rank(np.eye(n)+np.roll(np.eye(n),2,axis=1)) == n)
        for i in range(n):
            triple = {i,(i+1)%n,(i+3)%n}
            need(sum({j,(j+1)%n}<=triple for j in range(n)) == 1)
        need(not np.any((weights <= 2) & (weights >= n-2)))
    independent = ((states & ((states << 1) | (states >> (n-1)))) == 0)
    totals = [0,0]
    for _ in range(18):
        for rank, raw in [(2,rand(N)*((weights == 0) | (weights == n))),
                          (2,rand(N)*(weights <= 1)),
                          (3,rand(n+1)[weights]),
                          (3,rand(N)*independent)]:
            u = raw.reshape(shape)
            for i in range(n):
                A = np.linalg.qr(rand((2,2)))[0] @ (np.eye(2)+.08*rand((2,2)))
                u = np.moveaxis(np.tensordot(A,u,axes=(1,i)),0,i)
            u = unit(u)
            v = rand(shape)
            v = unit(v-u*np.vdot(u,v))
            evaluate(u,v,rank)
            totals[rank-2] += 1
    print("n=%d: vacuum, %d rank-two and %d rank-three checks passed"%(n,*totals))


if __name__ == "__main__":
    for size in [5,6,7,8,9]:
        samples(size)
