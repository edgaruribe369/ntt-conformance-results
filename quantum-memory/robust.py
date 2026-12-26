"""Local contractions on every survival pattern, including nonzero support loss."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import combinations
from math import comb
import numpy as np

EPS = 3e-10
rng = np.random.default_rng(80523)


def check(ok):
    if not ok:
        raise ArithmeticError("Penalized erasure inequality failed")


def random_matrix(rows, cols):
    return rng.normal(size=(rows, cols)) + 1j*rng.normal(size=(rows, cols))


def vectors(n, S, u, v, mode):
    order = S + tuple(i for i in range(n) if i not in S)
    d = 2**len(S)
    A, B = (z.reshape([2]*n).transpose(order).reshape(d, -1) for z in (u,v))
    X = A @ B.conj().T
    if mode == "random":
        T = random_matrix(d,d)
        T /= np.linalg.norm(T, ord=2)
    elif mode == "polar":
        L, _, R = np.linalg.svd(X)
        T = R.conj().T @ L.conj().T
    elif mode == "cat":
        # Any nonempty set can reverse the relative phase, with unit loss.
        T = np.diag(np.repeat([1.,-1.], d//2)) if S else np.zeros((1,1))
    else:
        T = np.zeros((d,d))
        if S:
            T[2**np.arange(len(S)),0] = 1/np.sqrt(len(S))
    T = T*np.exp(2j*np.pi*rng.random())
    check(np.linalg.norm(T, ord=2) <= 1+EPS)
    T *= np.exp(-1j*np.angle(np.trace(T @ X)))

    def apply(D):
        return (D @ A).reshape([2]*n).transpose(np.argsort(order)).ravel()
    w, z = apply(T), apply(T.conj().T)
    m, delta = abs(np.vdot(v,w)), np.vdot(z,z).real
    check(abs(np.vdot(v,w)-m) < EPS)
    check(abs(delta-np.trace(A @ A.conj().T @ T @ T.conj().T)) < EPS)
    return w, z, m, delta


def examine(n, mode):
    u, v = np.linalg.qr(random_matrix(2**n,2))[0].T
    if mode in ("cat", "single"):
        u, v = np.zeros_like(u), np.zeros_like(v)
        if mode == "cat":
            u[0],u[-1] = 1/np.sqrt(2), 1j/np.sqrt(2)
            v = u.conj()
        else:
            u[0], v[2**np.arange(n)] = 1, 1/np.sqrt(n)
    rows, M, loss = {}, np.zeros(n+1), np.zeros(n+1)
    for j in range(n+1):
        level = list(combinations(range(n),j))
        for S in level:
            rows[S] = vectors(n,S,u,v,mode)
        W, Z, m, delta = (np.array(a) for a in zip(*(rows[S] for S in level)))
        M[j], loss[j] = m.mean(), delta.mean()
        if 0 < j <= n/2:
            edges = [(a,b) for a,S in enumerate(level) for b,T in enumerate(level)
                     if set(S).isdisjoint(T)]
            a, b = np.array(edges).T
            gram = np.sum(W[a].conj()*W[b], axis=1)
            check(np.max(abs(gram-np.sum(Z[b].conj()*Z[a], axis=1))) < EPS)
            rhs = j/n*np.mean(np.sum(abs(W)**2, axis=1))+(1-j/n)*gram.real.mean()
            check(np.linalg.norm(W.mean(axis=0))**2 <= rhs+EPS)
            check(M[j]**2 <= j/n+(1-j/n)*loss[j]+EPS)
    for S,(w,z,m,delta) in rows.items():
        y, _, q, r = rows[tuple(i for i in range(n) if i not in S)]
        check(m*m+q*q <= 1+abs(np.vdot(w,y))+EPS)
        check(abs(np.vdot(w,y)) <= (delta+r)/2+EPS)
    check(np.all(M*M+M[::-1]**2 <= 1+(loss+loss[::-1])/2+EPS))
    clipped = M.copy()
    root = np.sqrt(np.arange(n+1)/n)
    for j in range(n//2+1):
        clipped[j] = min(M[j], root[j])
        if 2*j < n:
            clipped[n-j] = min(M[n-j], np.sqrt(1-clipped[j]**2))
    if mode == "single":
        check(max(abs(M-root)) < EPS and max(loss) < EPS)
    if mode == "cat":
        check(min(M[1:]) > 1-EPS and min(loss[1:]) > 1-EPS)
    count = 0
    for t in (0., .03, .2, .37, .499, .5):
        p = np.array([comb(n,j)*t**j*(1-t)**(n-j) for j in range(n+1)])
        Wn, cost = p @ root, p @ loss
        check(p @ clipped <= Wn+EPS)
        check(p @ (M-clipped)**2 <= cost+EPS)
        check(p @ M <= Wn+np.sqrt(cost)+EPS)
        if mode == "cat" and n >= 2 and t == .5:
            check(p @ M > Wn+EPS)  # The unpenalized benchmark can be exceeded.
        check(p @ (M-np.sqrt(n)/2*loss) <= Wn+EPS)
        for lam in (.125, .25, .5, 1., 4., 32., 256.):
            check(p @ (M-lam*loss) <= Wn+1/(4*lam)+EPS)
            count += 1
    return len(rows), count


if __name__ == "__main__":
    trials = [examine(n,mode) for n in range(1,7)
              for mode in ["random","polar"]*4+["cat","single"]]
    print(len(trials), "code and contraction families passed")
    print(sum(a for a,b in trials), "patterns passed disjoint and complementary checks")
    print(6*len(trials), "cutoff checks at lambda = sqrt(n)/2 passed")
    print(sum(b for a,b in trials), "penalized bounds with remainder 1/(4 lambda) passed")
