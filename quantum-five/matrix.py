"""Two-column reduction, including a constant-rank path to a weighted W anchor."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
import numpy as np

rng = np.random.default_rng(126303)
N = 5
bits = (np.arange(32)[:,None] >> np.arange(4,-1,-1)) & 1


def check(b):
    if not b:
        raise ArithmeticError("two-column reduction check failed")


def unit(x):
    return x / np.linalg.norm(x)


def cut(u,i):
    return np.moveaxis(u.reshape((2,)*N),(i,(i+1)%N),(0,1)).reshape(4,-1)


def apply(u,ops):
    out = np.zeros_like(u,dtype=complex)
    for i,op in enumerate(ops):
        f = (op@cut(u,i)).reshape((2,)*N)
        out += np.moveaxis(f,(0,1),(i,(i+1)%N)).flatten()
    return out


def trial(x):
    h = np.prod(x**bits,axis=1)
    roots = np.stack([unit(h*((bits.sum(1)%2)==r)) for r in [0,1]],axis=1)
    ops = []
    for i,(s,t) in enumerate(zip(x,np.roll(x,-1))):
        p = np.array([unit(np.array([1,0,0,s*t])),unit(np.array([0,t,s,0]))])
        q = np.array([unit(np.array([s*t,0,0,-1])),unit(np.array([0,-s,t,0]))])
        U = np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]
        A = q.T@U@p
        for u in roots.T:
            check(np.linalg.norm(A.conj().T@cut(u,i))<1.e-11)
        ops.append(A)
    F = np.column_stack([apply(u,ops) for u in roots.T])
    lam,V = np.linalg.eigh(F.conj().T@F)
    d = V[:,1]
    u = roots@d
    v = unit(F@d)
    check(abs(np.vdot(u,v))<1.e-10)
    check(abs(np.vdot(v,apply(u,ops))-np.sqrt(lam[1]))<1.e-10)
    score = 0
    for i in range(N):
        R = cut(u,i)
        G,S,_ = np.linalg.svd(R,full_matrices=False)
        check(S[1]>1.e-7 and S[2]<1.e-12)
        score += np.linalg.svd(R@cut(v,i).conj().T@G[:,2:],compute_uv=False).sum()
    check(score+1.e-9>=np.sqrt(lam[1]))
    # Check other combinations against the same two-column operator.
    for _ in range(4):
        a = unit(rng.normal(size=2)+1j*rng.normal(size=2))
        check(np.linalg.norm(apply(roots@a,ops))**2 <= lam[1]+1.e-10)


def tangent():
    b = rng.uniform(.35,1.,N)
    a = rng.normal()+1j*rng.normal()
    w = np.zeros(32,complex)
    w[0],w[2**np.arange(4,-1,-1)] = a,b
    error = 10
    for t in 10.**(-np.arange(1,7)):
        z = np.prod((t*b)**bits,axis=1).astype(complex)/t
        z[0] = a
        def proj(U):
            M,sv,_ = np.linalg.svd(U,full_matrices=False)
            check(sv[1]>1.e-7 and sv[2]<1.e-10)
            return M[:,:2]@M[:,:2].conj().T
        d = max(np.linalg.norm(proj(cut(z,i))-proj(cut(w,i))) for i in range(N))
        check(d<error and d<2*t)
        error = d


if __name__ == '__main__':
    for _ in range(120):
        trial(rng.uniform(.04,1.,N))
        tangent()
    print("120 two-column tests and 120 constant-rank paths passed")
