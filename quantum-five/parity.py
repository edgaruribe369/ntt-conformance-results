"""Numerical consistency checks of the cyclic parity reduction."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import numpy as np

rng = np.random.default_rng(261231)
tol = 2.e-10


def require(cond):
    if not cond:
        raise ArithmeticError("parity calculation failed")


def verify(x, p, equal, diagonal):
    n = len(x)
    c = (1-x*x)/(1+x*x)
    s = 2*x/(1+x*x)
    C = c.prod()
    D = np.roll(s,1)*np.roll(s,-1)
    E = D*np.array([np.prod(np.delete(c,[(i-1)%n,(i+1)%n])) for i in range(n)])
    require(np.max(D+np.roll(E,1)) <= 1-C+tol)
    require(np.max(D+np.roll(E,-1)) <= 1-C+tol)
    u = np.ones(1)
    for y in x:
        u = np.kron(u, [1,y])
    tags = np.array([(-1)**j.bit_count() for j in range(2**n)])
    u[tags != p] = 0
    u = (u/np.linalg.norm(u)).reshape((2,)*n)
    ds, fs, es, Rs = [], [], [], []
    for i, a in enumerate(x):
        b = x[(i+1)%n]
        g = np.array([[1,0,0,a*b],[0,b,a,0]])
        q = np.array([[a*b,0,0,-1],[0,-a,b,0]])
        norms = np.linalg.norm(g,axis=1)
        P, Q = (g.T/norms).T, (q.T/norms).T
        U = np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]
        if diagonal:
            U = np.diag(np.exp(2j*np.pi*rng.random(2)))
        ds.append(np.diagonal(U))
        fs.append(np.diagonal(U[:,::-1]))
        Rs.append(np.diag(norms[::-1]/norms))
        T = Q.T@U@P
        psi = np.moveaxis(u,(i,(i+1)%n),(0,1)).reshape(4,-1)
        require(np.linalg.norm(T.T.conj()@psi) < tol)
        e = np.moveaxis((T@psi).reshape(u.shape),(0,1),(i,(i+1)%n))
        require(abs(np.linalg.norm(e)-1)<tol)
        es.append(e)
    total1 = total2 = 0.
    for i in range(n):
        def M(r):
            a, b = D[i], r*E[i]
            return np.array([[a-b,-a-b],[a+b,-a+b]])/(2*(1+p*C))
        F = Rs[i-1]@M(-p)@Rs[i]
        t1 = np.vdot(ds[i-1],M(p)@ds[i])
        t2 = np.vdot(fs[i-1],F@fs[i])
        require(abs(t1+t2-2*np.vdot(es[i-1],es[i]))<tol)
        total1 += t1.real
        total2 += t2.real
        if equal:
            require(np.linalg.norm(F,ord="nuc") <= 1+tol)
    require(total1 <= sum(abs(z[0])**2 for z in ds)+tol)
    if diagonal or equal:
        require(total2 <= sum(abs(z[0])**2 for z in fs)+tol)
        require(np.linalg.norm(sum(es))**2<=2*n+tol)


if __name__ == "__main__":
    for n in range(5,10):
        count = 0
        for p in [-1,1]:
            for z in np.linspace(.01,1.,20):
                verify(np.full(n,z),p,True,False)
                x = rng.uniform(.01,1.,n)
                verify(x,p,False,True)
                verify(x,p,False,False)
                count += 3
        print("n=%d: %d direct pair contractions matched the parity formulas"%(n,n*count))
