"""Enumerate heralded losses and evaluate the support-restricted cross norm."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import combinations, product
from math import comb, sqrt
from fractions import Fraction
import numpy as np

TOL = 3e-10


def check(test):
    if not test:
        raise ArithmeticError("Erasure check failed.")


def number_sites(u):
    n = len(u).bit_length()-1
    check(2**n == len(u))
    return n


def unfold(state, keep):
    n = number_sites(state)
    axes = keep + tuple(i for i in range(n) if i not in keep)
    return state.reshape([2]*n).transpose(axes).reshape(2**len(keep), -1), axes


def branch(u, v, keep):
    A, axes = unfold(u, keep)
    B, _ = unfold(v, keep)
    left, val, right = np.linalg.svd(A, full_matrices=False)
    # Artificial test states have well-separated numerical support.
    check(np.all((val < 1e-12) | (val > 1e-8)))
    pos = val > 1e-10
    Q = np.eye(len(A))-left[:, pos] @ left[:, pos].conj().T
    other = right[pos].conj().T @ right[pos]  # transpose in coefficient array
    w = Q @ B @ other
    w = w.reshape([2]*len(axes)).transpose(np.argsort(axes)).ravel()
    cross = A @ B.conj().T
    eta = sum(np.linalg.svd(cross @ Q, compute_uv=False))
    check(abs(np.vdot(v, w)-np.vdot(w, w)) < TOL)
    check(eta**2 <= np.vdot(w, w).real+TOL)
    return eta, w


def single(n):
    u = np.eye(1, 2**n).ravel()
    v = np.zeros_like(u)
    v[2**np.arange(n)] = 1/sqrt(n)
    return u, v


def perfect():
    I, X, Z = np.eye(2), np.array([[0,1],[1,0]]), np.diag([1,-1])
    pauli = {"I": I, "X": X, "Z": Z}
    generators = ["XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"]
    syndromes = [sum(2**(3-j) for j, g in enumerate(generators)
                     if g[i] not in ("I",op)) for op in "XZY" for i in range(5)]
    check(syndromes == [1,8,12,6,3, 10,5,2,9,4, 11,13,14,15,7])
    check(sorted(syndromes) == list(range(1,16)))
    P = np.eye(32)
    for g in generators:
        M = np.ones((1,1))
        for letter in g:
            M = np.kron(M,pauli[letter])
        P = (P+M@P)/2
    check(np.linalg.norm(P@P-P) < TOL and abs(P.trace()-2) < TOL)
    u = P[:,0]/np.linalg.norm(P[:,0])
    v = u[::-1]
    check(np.linalg.norm(P@v-v) < TOL)
    for erased in range(3):
        for lost in combinations(range(5), erased):
            keep = tuple(i for i in range(5) if i not in lost)
            A = np.column_stack([unfold(z,keep)[0] for z in (u,v)])
            check(np.linalg.norm(A.conj().T@A*2**erased - np.eye(2**(erased+1))) < TOL)
    return u, v


def weight(n, t, j):
    return comb(n,j)*t**j*(1-t)**(n-j)


def w_value(n, t):
    return sum(weight(n,t,j)*sqrt(j/n) for j in range(n+1))


def test_profile(u, v, family):
    n = number_sites(u)
    basis = np.column_stack([u,v])
    check(np.linalg.norm(basis.conj().T@basis-np.eye(2)) < TOL)
    rows = {}
    avg, sq = [], []
    for j in range(n+1):
        level, proj = [], []
        for S in combinations(range(n), j):
            eta, w = branch(u,v,S)
            if family == "perfect":
                check(abs(eta-int(j >= 3)) < TOL)
            if family == "single":
                check(abs(eta-sqrt(j/n)) < TOL)
            rows[frozenset(S)] = w
            level.append(eta)
            proj.append(np.vdot(w,w).real)
        avg.append(np.mean(level))
        sq.append(np.mean(proj))
        if 2*j <= n:
            check(sq[j] <= j/n+TOL)
    for S,T in product(rows, repeat=2):
        if S.isdisjoint(T):
            check(abs(np.vdot(rows[S],rows[T])) < TOL)
    for j in range(n+1):
        check(sq[j]+sq[n-j] <= 1+TOL)
    for t in [0,.125,.25,.4,.5,.501,.7,1]:
        score = sum(weight(n,t,j)*avg[j] for j in range(n+1))
        if family == "perfect":
            check(abs(score-(10*t**3-15*t**4+6*t**5)) < TOL)
        if all(weight(n,t,j) >= weight(n,t,n-j)*sqrt(j/(n-j))
               for j in range(1,(n+1)//2)):
            check(score <= w_value(n,t)+TOL)
    return len(rows)


def test_graph():
    count = 0
    for n in range(2,10):
        for j in range(1,n//2+1):
            labels = list(map(set,combinations(range(n),j)))
            A = np.array([[S.isdisjoint(T) for T in labels] for S in labels], float)
            A /= comb(n-j,j)
            check(abs(np.linalg.eigvalsh(A)[0]+j/(n-j)) < TOL)
            slack = np.eye(len(A))*j/n + (1-j/n)*A - 1/len(A)
            check(np.linalg.eigvalsh(slack)[0] > -TOL)
            count += 1
    return count


def run():
    rng = np.random.default_rng(27189)
    def rand(shape):
        return rng.normal(size=shape)+1j*rng.normal(size=shape)
    check(test_profile(*perfect(),"perfect")==32)
    print("5-qubit code: 15 syndromes, 16 recovery isometries, 32 survival patterns passed")
    print(sum(test_profile(*single(n),"single") for n in range(1,8)),
          "single-excitation patterns passed")
    count = 0
    for n in range(2,7):
        for j in range(12):
            Q,_ = np.linalg.qr(rand((2**n,2)))
            u,v = Q.T
            if j%3 == 1:
                u = np.ones(1)
                for _ in range(n):
                    b = rand(2)
                    u = np.kron(u,b/np.linalg.norm(b))
            if j%3 == 2:
                u = np.zeros(2**n,dtype=complex)
                u[0],u[-1] = np.sqrt(.35),1j*np.sqrt(.65)
            v = v-u*np.vdot(u,v)
            count += test_profile(u,v/np.linalg.norm(v),"random")
    print(count,"randomized pattern checks and all disjoint-pair tests passed")
    print(test_graph(),"normalized Kneser spectral bounds passed")
    for j in range(1,100):
        t = Fraction(j,100)
        check(sum(weight(5,t,k) for k in range(3,6))-t ==
              t*(1-t)*(2*t-1)*(1+3*t-3*t*t))
    print("99 rational checks of the concatenation polynomial passed")
    for t in [.25,.5,.75]:
        f = 10*t**3-15*t**4+6*t**5
        print(f"Retention {t:.2f}   single(5) {w_value(5,t):.8f}   perfect(5) {f:.8f}")


if __name__ == "__main__":
    run()
