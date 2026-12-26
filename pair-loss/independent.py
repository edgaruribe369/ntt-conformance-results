"""Reproduce flagged pair erasure recovery on the one-erasure extremizers.
The sibling audit.py comes from the companion spin-erasure project.
"""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import combinations, permutations
import numpy as np
from audit import blocks, hamming

def sharp(p):
    a = hamming(0)
    for u in range(8):
        mask = sum((((u & i).bit_count()) % 2) << (i-1) for i in range(1,8))
        a[mask] = (1j)**u.bit_count()/4
    delta = np.sqrt(1-8*p)
    return a*np.sqrt(1+delta*np.array([(-1)**j.bit_count() for j in range(128)]))


def encoding(x):
    t = np.array([(-1)**j.bit_count() * np.conjugate(x[127-j]) for j in range(128)])
    c = np.array([np.vdot(x,t*(1-2*((np.arange(128)>>k)&1))) for k in range(7)])
    return np.column_stack((x,t)), c


def direct(V,i,j):
    # Partition computational words by their two lost bits.
    cols = [[s for s in range(128) if ((s>>i)&1)+2*((s>>j)&1)==b] for b in range(4)]
    K = V[np.array(cols)]
    U,d,W = np.linalg.svd(K, full_matrices=False)
    assert np.min(d)>1e-5
    polar = U@W
    # Recover separately on the four orthogonal syndrome subspaces.
    R0 = polar.conj().transpose(0,2,1)
    residue = np.eye(32) - sum(polar@R0)
    R = np.concatenate((R0,np.stack([residue,np.zeros_like(residue)],axis=1)),axis=0)
    TP = sum(R.conj().transpose(0,2,1)@R)
    assert np.max(abs(TP-np.eye(32)))<1e-12
    prod = R[:,None] @ K[None,:]
    # Choi state and exact SVD upper bound
    y = prod.reshape(-1,4)/np.sqrt(2)
    J = y.T@y.conj()
    bell = np.array([1,0,0,1])/np.sqrt(2)
    f = (bell@J@bell).real
    assert np.max(abs(J@bell-f*bell))<1e-12
    assert abs(f-sum(d.sum(axis=1)**2)/4)<1e-12
    return f


def check(x):
    V,c = encoding(x)
    scores = np.zeros((7,7))
    worst = 0.
    for i,j in combinations(range(7),2):
        f = direct(V,i,j)
        theory = .5 + sum(np.sqrt(1-abs(c[i]+sgn*c[j])**2) for sgn in [-1,1])/4
        worst = max(worst, abs(theory-f))
        scores[i,j] = scores[j,i] = f
    assert worst<1e-12
    return worst,scores,c


def path(f):
    ranking = []
    for order in permutations(range(7)):
        score = sum(f[i,j] for i,j in zip(order,order[1:]))/6
        ranking.append((round(score,14),order))
    return min(ranking),max(ranking)


if __name__=='__main__':
    err = []
    for ctor, start, end in [(hamming,0,49),(blocks,49,112),(sharp,0,98)]:
        for j in range(start,end+1):
            worst,f,c = check(ctor(j/784))
            err.append(worst)
            p=j/784
            assert np.max(abs(abs(c)**2-p))<1e-12
            if ctor==sharp:
                for i,jj in combinations(range(7),2):
                    crossing = ((i+1).bit_count()+(jj+1).bit_count())%2
                    target = ((1+np.sqrt(1-2*p))/2 if crossing
                              else (3+np.sqrt(1-4*p))/4)
                    assert abs(f[i,jj]-target)<1e-12
            if j in [0,49,98,112]:
                print(ctor.__name__,j,'layout min max',path(f),'mean',f.sum()/42)
                print('angle/pi', np.round((np.angle(c)/np.pi)%1,5))
                print('pair values',np.unique(np.round(f[np.triu_indices(7,k=1)],12),return_counts=True))
    print('max residual over',len(err)*21,'erasures',max(err))
