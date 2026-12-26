"""Numerical checks of commuting supports and shift/parity-restricted examples."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import combinations
import numpy as np

N=5
D=2**N
ix=np.arange(D)
digits=(ix[:,None]>>np.arange(N-1,-1,-1))&1
perm=[np.moveaxis(ix.reshape((2,)*N),(i,(i+1)%N),(0,1)).ravel() for i in range(N)]
rng=np.random.default_rng(251225)

def check(cond):
    if not cond:
        raise ArithmeticError('Symmetry check failed.')

def cut(u,i):
    return u[perm[i]].reshape(4,-1)

def inspect(u,v):
    Ps=[]
    eta=[]
    ranks=[]
    for i in range(N):
        U,V=cut(u,i),cut(v,i)
        e,s,_=np.linalg.svd(U,full_matrices=True)
        rank=int(sum(s>1e-10))
        P=e[:,:rank]@e[:,:rank].conj().T
        ranks.append(rank)
        inv=np.argsort(perm[i])
        Ps.append(np.kron(P,np.eye(D//4))[inv][:,inv])
        eta.append(np.linalg.svd(U@V.conj().T@(np.eye(4)-P),compute_uv=False).sum())
    return np.array(Ps),np.array(eta),ranks

def tail(u):
    v=rng.normal(size=D)+1j*rng.normal(size=D)
    v-=u*np.vdot(u,v)
    return v/np.linalg.norm(v)

def graph_states():
    pairs=list(combinations(range(N),2))
    z=np.stack([digits[:,i]*digits[:,j] for i,j in pairs])
    for mask in range(2**len(pairs)):
        sign=((mask>>np.arange(len(pairs)))&1)@z
        u=(-1.)**sign/np.sqrt(D)
        v=tail(u)
        Ps,eta,_=inspect(u,v)
        for P,Q in combinations(Ps,2):
            check(np.linalg.norm(P@Q-Q@P)<1e-9)
        # Construct the spectral sectors via successive orthogonal splits.
        vecs={():v}
        for P in Ps:
            new={}
            for label,w in vecs.items():
                a=P@w
                if np.linalg.norm(a)>1.e-10:
                    new[label+(1,)]=a
                if np.linalg.norm(w-a)>1.e-10:
                    new[label+(0,)]=w-a
            vecs=new
        weights=np.zeros(N)
        for label,w in vecs.items():
            candidates=set(range(N))
            for i in range(N):
                if not label[i] and label[(i+2)%N] and label[(i+3)%N]:
                    candidates&={i,(i+1)%N}
            check(bool(candidates))
            weights[min(candidates)]+=np.vdot(w,w).real
        check(abs(sum(weights)-1)<1.e-10)
        check(np.max(eta**2-weights-np.roll(weights,-1))<1.e-10)
    print('Commuting supports and edge bounds verified for 1024 labeled graph states.')

def symmetric():
    shift=np.arange(D).reshape((2,)*N).transpose(np.roll(np.arange(N),1)).ravel()
    parity=(-1.)**digits.sum(axis=1)
    count=0
    for k in range(N):
        phase=np.exp(2j*np.pi*k/N)
        for p in (-1,1):
            for _ in range(20):
                x=rng.normal(size=D)+1j*rng.normal(size=D)
                x[parity!=p]=0.
                u=np.zeros_like(x)
                for j in range(N):
                    u+=x*phase**(-j)
                    x=x[shift]
                u/=np.linalg.norm(u)
                check(np.linalg.norm(u[shift]-phase*u)<1e-9)
                check(np.linalg.norm(parity*u-p*u)<1e-9)
                _,eta,r=inspect(u,tail(u))
                check(len(set(r))==1 and np.mean(eta)<np.sqrt(2/N)+1e-10)
                count+=1
    for p in (-1,1):
        for x in np.arange(1,21)/20:
            u=x**digits.sum(axis=1)*(parity==p)
            u/=np.linalg.norm(u)
            _,eta,r=inspect(u,tail(u))
            check(set(r)=={2} and np.mean(eta)<np.sqrt(2/N)+1e-10)
            count+=1
    print(count,'shift/parity eigenstate checks passed, including both rank-two parity families.')
    vacuum=(ix==0).astype(float)
    for _ in range(30):
        w=rng.dirichlet(np.ones(N))
        v=digits@np.sqrt(w)*(digits.sum(axis=1)==1)
        _,eta,_=inspect(vacuum,v)
        check(np.max(abs(eta**2-w-np.roll(w,-1)))<1e-10)
    v=(digits.sum(axis=1)==1)/np.sqrt(N)
    check(abs(np.mean(inspect(vacuum,v)[1])-np.sqrt(2/N))<1e-10)
    print('Single-excitation constructions attained all 30 weighted profiles and the uniform target.')

if __name__=='__main__':
    graph_states()
    symmetric()
