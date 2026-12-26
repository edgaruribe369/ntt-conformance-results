"""Rebuild the physical examples and verify their channels, including recovery.

Site 1 is the least significant bit. Runs offline, no device data.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import combinations, product
import numpy as np

def two_five(p):
    if not 0 <= p <= 1/9:
        raise ValueError("p outside constructive interval")
    state = np.zeros(128, complex)
    for i, j in product(range(4), repeat=2):
        x = (1 << i) | ((1, 2, 4, 7)[j] << 4)
        z = (3, 3, 1+2j, 1-2j)[j]
        h = (-1)**((i & j).bit_count()) / np.sqrt(32)
        d = (-1)**(i+j) * np.sqrt(1-p*(9 if j<2 else 5))
        state[x] = h*np.sqrt(1+d)
        state[127-x] = h*np.sqrt(1-d)*np.conj(z)/abs(z)
    return state, p, np.sqrt(p)*np.array([1,1,1,1,1j,1j,1])

def dagger(x):
    return x.conj().swapaxes(-2,-1)

def close(x,y):
    e = np.max(np.abs(x-y))
    if not e < 2e-11:
        raise AssertionError(e)
    return e

def spin(x):
    iy = np.array([[0,1],[-1,0]])
    for k in range(7):
        x = np.tensordot(iy,x,axes=(1,k))
        x = np.moveaxis(x,0,k)
    return x.conj()

def check(state,p,c):
    x = state.reshape([2]*7)
    enc = np.stack([x,spin(x)],axis=-1)
    close(dagger(enc.reshape(128,2)) @ enc.reshape(128,2), np.eye(2))
    close(abs(c)**2,p)
    worst = 0
    for m in [1,2]:
        h = 2**m
        dim = 128//h
        for lost in combinations(range(7),m):
            axes = [6-i for i in lost]
            K = np.moveaxis(enc,axes,range(m)).reshape(h,dim,2)
            G = dagger(K[:,None]) @ K[None,:]
            expected = np.zeros_like(G)
            for b, signs in enumerate(product([1,-1],repeat=m)):
                z = np.dot(signs,c[list(lost)])
                expected[b,b] = np.array([[1,z],[z.conjugate(),1]])/h
            worst = max(worst,close(G,expected))
            # Recover on orthogonal subspaces and reset the orthogonal complement.
            u,s,vh = np.linalg.svd(K, full_matrices=False)
            R = dagger(u@vh)
            rest = np.eye(dim)-np.sum(dagger(R)@R,axis=0)
            R = np.concatenate([R,np.stack((rest,np.zeros_like(rest)),axis=1)])
            close(np.sum(dagger(R)@R,axis=0),np.eye(dim))
            y = (R[:,None] @ K[None,:]).reshape(-1,4)/np.sqrt(2)
            rho = y.T @ y.conj()
            bell = np.eye(2).ravel()/np.sqrt(2)
            f = .5 + sum(np.sqrt(1-abs(h*g[0,1])**2)
                         for g in expected[range(h),range(h)])/(2*h)
            worst = max(worst,close(rho @ bell,f*bell))
            close(np.sum(s.sum(axis=1)**2)/4, f)
            if m==2 and abs((c[lost[0]]*c[lost[1]].conjugate()).real)<1e-12:
                close(f,(1+np.sqrt(1-2*p))/2)
    return worst

def samples():
    import graph
    for p in np.linspace(0,1/9,101):
        yield two_five(p)
    yield from graph.cases()

if __name__=="__main__":
    errors = [check(*case) for case in samples()]
    n = len(errors)
    print(f"{n} seeds, {7*n} single and {21*n} pair erasures, max Gram/Bell residual {max(errors):.3g}")
