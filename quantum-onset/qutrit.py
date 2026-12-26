"""Finite-c checks and a fully enumerated randomized joint measurement."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from fractions import Fraction as F
from itertools import permutations, product
from math import sqrt, log
import numpy as np
from orthogonal import kraus, require, blocks, distance, leading

rng = np.random.default_rng(453848)


def proj(x):
    return np.outer(x, x.conj())


def rand(m, n):
    return rng.normal(size=(m,n))+1j*rng.normal(size=(m,n))


def joint():
    c, eps = .01, .01
    s, a = c*c/4, 1-c*c/4
    x = np.array([1, 1j, 0])/sqrt(2)
    y = np.array([0., 0., 1.])
    T = proj(np.r_[x, np.zeros(3)])
    H = T+proj(np.r_[y, -x.conj()]/sqrt(2))
    emitted = []
    actual = []
    for order in permutations(range(3)):
        for signs in product([-1, 1], repeat=3):
            O = np.eye(3)[list(order)]*np.array(signs)
            U = np.kron(np.eye(2), O)
            A, B, _, ref = blocks(O@np.column_stack([sqrt(a)*x,sqrt(s)*y]), kraus(3))
            E, G = U@H@U.T, U@T@U.T
            require(np.linalg.norm(E@E-E)+np.linalg.norm(G@G-G) < 1e-12)
            actual.append(np.trace(E@A+G@B).real/2)
            emitted.append([E,G])
    z = (a+.25)/3
    require(np.max(np.abs(np.array(actual)-z-a/2-sqrt(a*s)/6)) < 1e-12)
    E, G = np.mean(emitted, axis=0)
    for i in range(100):
        A, B = (rand(3, 1+i%3) for _ in range(2))
        def source(M):
            return np.kron(ref, M@M.conj().T)/np.linalg.norm(M)**2
        require(abs(np.trace(E@source(A)+G@source(B))/2-z)<1e-12)
    # Strict decimal bounds verified with rationals, including squaring signs.
    a0, s0 = F(39999,40000), F(1,40000)
    L, U = F(5008208,10**7), F(5004301,10**7)
    require(0 < 6*(L-a0/2) and (6*(L-a0/2))**2 < a0*s0)
    v = 6*(U-F(1,2)-F(7,30000))+F(1,100)
    require(v>0 and v*v > F(5,40000))
    require(sqrt(log(20)/(2*40000000)) < .000194)
    print("48 signed permutations and 100 independent source pairs passed")
    print("Calculated acceptance %.8f, matched baseline %.8f" % (np.mean(actual), z))
    print("Rationally certified gain above %.7f" % float(L-U))


def stress():
    n = 0
    for d in [3,4,5,7]:
        K = kraus(d)
        for k in range(2, d+1):
            m = min(k-1,d-2)
            for j in range(96):
                p = [.1,.5,.9][j%3]
                eps = [0.,.0001,.01,.4][(j//3)%4]
                e = min(eps,min(p,1-p)/4)
                c = [1e-4,.01,.15,.95][(j//12)%4]
                x = rand(d,1) if j%2 else rand(d,1).real
                if j%5 == 0:
                    x = np.eye(d)[:,0:1]+1j*np.eye(d)[:,1:2]
                x = x/np.linalg.norm(x)
                Y = rand(d,k-1)
                Y -= x@(x.conj().T@Y)
                s = c*c/4
                amp = np.column_stack([sqrt(1-s)*x, sqrt(s)*Y/np.linalg.norm(Y)])
                state = blocks(amp,K)
                dist = distance(state,p,e)
                lim = leading(d,m,p,c,e)+(16*p/d+2*(1-p)+1)*s
                require(dist <= lim+2e-12)
                n += 1
    print(n, "finite upper checks on real, complex and circular leading axes passed")


if __name__ == "__main__":
    joint()
    stress()
