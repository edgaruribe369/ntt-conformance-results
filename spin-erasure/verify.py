"""Independent checks of the converse, Fano obstruction and Bell decoder."""
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
from itertools import product, combinations
from math import comb
import numpy as np
from audit import close, blocks, hamming

def exact():
    # Rows are [1,A1,A2,A3] coefficients. Compare complementary purities.
    rows = [[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],
            [35,10,0,-2],[42,3,-2,0],[28,-10,-1,2],[22,-4,2,-1]]
    for col in zip(*rows):
        v = [sum(comb(7-j,k-j)*col[j] for j in range(k+1)) for k in range(8)]
        for k in range(4):
            assert v[7-k] == (1<<(7-2*k))*v[k]
    assert [sum((-1)**j*(21-4*j)*a for j,a in enumerate(col))
            for col in zip(*rows)] == [224,32,32,-32]
    # Ordered disjoint pairings in the fourth moment.
    pts = range(1,8)
    lines = [set(t) for t in combinations(pts,3) if t[0]^t[1]^t[2]==0]
    pairs = [(sorted(a-b),sorted(b-a)) for a in lines for b in lines if a!=b]
    assert sorted(pairs) == sorted(([a,b],[c,d]) for a,b in combinations(pts,2)
        for c,d in combinations(pts,2) if len({a,b,c,d})==4 and a^b^c^d==0)
    H = np.array([[(-1)**((x&j).bit_count()) for j in pts] for x in range(8)])
    for t in product([1,1j,-1,-1j],repeat=6):
        z = np.array([1,*t])
        val = sum(np.prod(z[np.array(sorted(L))-1]) for L in lines)
        sq = lambda v: v.real**2 + v.imag**2
        assert sum(sq(H@z)**2)==8*(56+sq(sum(z*z))+4*sq(val))
    print('Complement, spin, Fano pairings and 4096 phase cases passed.')

def bell():
    P = np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])])
    # Matrix indices (erased, helper, recovered, input)
    terms = np.einsum('aei,abc->aebci', P, P.conj())/np.sqrt(2)
    for a,b,c in product(range(11),repeat=3):
        if a+b+c>10: continue
        w = np.sqrt(np.array([a,b,c,10-a-b-c])/10)
        K = np.einsum('a,aebci->ebci',w,terms).reshape(4,2,2)
        close(sum(k.conj().T@k for k in K),np.eye(2))
        close(sum(abs(np.trace(k))**2 for k in K)/4,w.sum()**2/4)
        co = np.einsum('dij,eji->de',P,K)/2
        m = co@co.conj().T
        close(m,np.diag(m.diagonal()))
    print('286 Pauli channel decoders passed.')

def converse(psi):
    T = psi[::-1].conj()*[(-1)**k.bit_count() for k in range(128)]
    V = np.column_stack((psi,T))
    close(V.conj().T@V,np.eye(2))
    pur = []
    for k in range(1,4):
        total = 0.
        for s in combinations(range(7),k):
            a = np.moveaxis(psi.reshape([2]*7),s,range(k)).reshape(2**k,-1)
            total += np.linalg.norm(a@a.conj().T)**2
        pur.append(total)
    A = 2*pur[0]-7
    B = 4*pur[1]-21-6*A
    W = 8*pur[2]
    F, Q = [], []
    for i in range(7):
        m = np.moveaxis(V.reshape([2]*8),(7,i),(0,1)).reshape(4,64)
        J = m@m.conj().T/2
        e = np.linalg.eigvalsh(J)
        f = sum(np.sqrt(np.maximum(e,0)))**2/4
        q = 4*sum(e**2)-1
        local = 2*np.linalg.norm(2*J[:2,:2])**2-1
        assert q<=4*f*(1-f)+3*local+1e-11
        F.append(f)
        Q.append(q)
    close(4*sum(Q),42-W+20*A+6*B)
    assert 112*np.mean(F)*(1-np.mean(F))>=42-W+8*A+6*B+112*np.var(F)-1e-10

if __name__=='__main__':
    if not __debug__: raise SystemExit("Enable Python assertions")
    exact()
    bell()
    rng = np.random.default_rng(1977)
    for size in [1,2,4,8,16,32,64,128]:
        for _ in range(12):
            psi = np.zeros(128,complex)
            psi[rng.choice(128,size,replace=False)] = rng.normal(size=size)+1j*rng.normal(size=size)
            converse(psi/np.linalg.norm(psi))
    for v in [hamming(0),hamming(1/16),blocks(1/16),blocks(1/7)]: converse(v)
    print('Converse passed on 96 seeded states and 4 boundary examples.')
